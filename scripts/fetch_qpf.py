#!/usr/bin/env python3
"""
fetch_qpf.py - ensemble 24-hour QPF at points from ECMWF ENS and NOAA GEFS open data.

Only the precipitation GRIB messages are downloaded (HTTP byte ranges looked up in each
file's index), the point values are pulled out with ecCodes, and the results are written
as small JSON files for docs/index.html plus CSV copies.

Examples
    python scripts/fetch_qpf.py --model ecmwf                 # newest complete run
    python scripts/fetch_qpf.py --model gefs --init 2026120312 --force
    python scripts/fetch_qpf.py --model gefs --max-hours 120 -v   # quick test

Output (per site in config.json)
    docs/data/<SITE>/<model>_<YYYYMMDDHH>.json   (read by the web page)
    docs/data/<SITE>/<model>_<YYYYMMDDHH>.csv    (member x forecast hour table)
    docs/data/manifest.json                      (list of available runs)
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import logging
import re
import sys
import threading
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

log = logging.getLogger("fetch_qpf")
ROOT = Path(__file__).resolve().parent.parent
UTC = dt.timezone.utc
M_TO_IN = 39.37007874
MM_TO_IN = 1 / 25.4
MODEL_ORDER = {"ecmwf": 0, "aifs": 1, "gefs": 2}
RETRY_PAUSE = 30  # seconds before the second attempt at failed downloads


# --------------------------------------------------------------------------- HTTP
class Http:
    """requests session with retries, existence checks and coalesced byte-range reads."""
    BACKOFF = 1.5  # seconds; waits grow 1.5, 3, 6, 12 (capped at 20) and honour Retry-After

    def __init__(self, workers: int, timeout: int = 90):
        self.timeout = timeout
        self.s = requests.Session()
        retry = Retry(total=5, backoff_factor=self.BACKOFF, backoff_max=20,
                      status_forcelist=(429, 500, 502, 503, 504),
                      allowed_methods=("GET", "HEAD"), respect_retry_after_header=True)
        adapter = HTTPAdapter(max_retries=retry, pool_connections=workers * 2, pool_maxsize=workers * 2)
        self.s.mount("https://", adapter)
        self.s.mount("http://", adapter)
        self.s.headers["User-Agent"] = "ensemble-qpf-chiclets/1.0"

    def exists(self, url: str) -> bool:
        try:
            return self.s.head(url, timeout=self.timeout, allow_redirects=True).status_code == 200
        except requests.RequestException:
            return False

    def text(self, url: str) -> str | None:
        r = self.s.get(url, timeout=self.timeout)
        if r.status_code in (403, 404):  # S3 answers 403 for missing keys in some buckets
            return None
        r.raise_for_status()
        return r.text

    def ranges(self, url: str, spans, max_gap: int = 512 * 1024) -> dict:
        """spans: iterable of (key, start, end_inclusive_or_None). Nearby spans are fetched
        in one request (gaps up to max_gap bytes) to keep the request count low."""
        spans = sorted(spans, key=lambda x: x[1])
        groups: list[list] = []
        for sp in spans:
            prev_end = groups[-1][-1][2] if groups else None
            if groups and prev_end is not None and sp[1] - prev_end - 1 <= max_gap:
                groups[-1].append(sp)
            else:
                groups.append([sp])
        out = {}
        for g in groups:
            start, end = g[0][1], max((x[2] for x in g if x[2] is not None), default=None)
            if any(x[2] is None for x in g):
                end = None
            hdr = f"bytes={start}-" + ("" if end is None else str(end))
            r = self.s.get(url, headers={"Range": hdr}, timeout=self.timeout)
            r.raise_for_status()
            buf, base = r.content, (0 if r.status_code == 200 else start)  # 200 = Range ignored
            for key, s0, e0 in g:
                msg = buf[s0 - base: None if e0 is None else e0 - base + 1]
                if not msg.startswith(b"GRIB"):
                    raise ValueError(f"bytes {s0}-{e0} of {url} are not a GRIB message")
                out[key] = msg
        return out


# --------------------------------------------------------------------------- GRIB decode
_ec_lock = threading.Lock()  # ecCodes calls are serialized; downloads stay parallel


def point_values(msg: bytes, sites: list[dict], method: str) -> list[tuple]:
    """Return [(value_or_None, grid_lat, grid_lon), ...] for each site from one GRIB message.
    method: 'nearest' grid point, or 'idw4' (inverse-distance weight of the 4 nearest)."""
    import eccodes

    out = []
    with _ec_lock:
        gid = eccodes.codes_new_from_message(msg)
        try:
            missing = eccodes.codes_get(gid, "missingValue")
            npts = 4 if method == "idw4" else 1
            for s in sites:
                pts = eccodes.codes_grib_find_nearest(gid, s["lat"], s["lon"], False, npts)
                p0 = min(pts, key=lambda p: p.distance)
                if npts == 1 or p0.distance < 1e-6:
                    v = p0.value
                else:
                    good = [p for p in pts if p.value != missing]
                    w = [1 / p.distance for p in good]
                    v = sum(wi * p.value for wi, p in zip(w, good)) / sum(w) if good else missing
                out.append((None if v == missing else float(v), float(p0.lat), float(p0.lon)))
        finally:
            eccodes.codes_release(gid)
    return out


def message_meta(msg: bytes) -> tuple[int, int, str]:
    """(start_step_h, end_step_h, units) of a GRIB message, read from the message itself."""
    import eccodes

    with _ec_lock:
        gid = eccodes.codes_new_from_message(msg)
        try:
            eccodes.codes_set(gid, "stepUnits", "h")
            return (int(eccodes.codes_get(gid, "startStep")), int(eccodes.codes_get(gid, "endStep")),
                    str(eccodes.codes_get(gid, "units")))
        finally:
            eccodes.codes_release(gid)


def to_inches(v: float, units: str) -> float:
    u = units.replace(" ", "").lower()
    if u == "m":
        return v * M_TO_IN
    if u in ("kgm**-2", "kgm-2", "kg/m2", "mm"):
        return v * MM_TO_IN
    raise ValueError(f"unexpected precipitation units {units!r}")


# --------------------------------------------------------------------------- models
class _Model:
    def fetch(self, http, init, task, sites, method):
        """Try each mirror in turn; a throttled or failing mirror falls through to the next."""
        last = None
        for base in self.bases:
            try:
                recs = self._fetch_from(http, base, init, task, sites, method)
                if recs is not None:
                    return recs
            except Exception as e:  # noqa: BLE001
                last = e
                log.debug("%s %s from %s failed: %s", self.name, task, base, e)
        raise last or FileNotFoundError(f"{self.name} {task} not found on any source")


class Ecmwf(_Model):
    """ECMWF IFS ENS open data: one file per step holding all 51 members; tp is metres
    accumulated from the start of the run."""
    key, name = "ecmwf", "ECMWF ENS"
    attribution = "Based on data and products of the ECMWF (CC-BY-4.0)."

    def __init__(self, cfg: dict):
        self.res = cfg.get("resolution", "0p25")
        self.cycles = cfg.get("cycles", [0, 12])
        self.workers = int(cfg.get("workers", 6))  # occasional 503s are retried / sent to the other mirror
        self.bases = cfg.get("bases", ["https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com",
                                       "https://data.ecmwf.int/forecasts"])
        self.res_label = self.res.replace("p", ".") + "°"
        self._warned_ctrl = self._logged_types = False

    def max_hours(self, init, cap):
        return min(cap, 360 if init.hour in (0, 12) else 144)

    def _path(self, init, step):
        return f"{init:%Y%m%d}/{init:%H}z/ifs/{self.res}/enfo/{init:%Y%m%d%H}0000-{step}h-enfo-ef"

    def sentinel_urls(self, init, max_h):
        return [f"{b}/{self._path(init, max_h)}.index" for b in self.bases]

    def tasks(self, init, max_h):
        return list(range(6, max_h + 1, 6))

    def extra_tasks(self, bins, max_h):
        return []

    def _fetch_from(self, http, base, init, step, sites, method):
        url = f"{base}/{self._path(init, step)}"
        idx = http.text(url + ".index")
        if idx is None:
            return None
        spans, types = [], {}
        for line in idx.splitlines():
            if not line.strip():
                continue
            j = json.loads(line)
            if j.get("param") != "tp":
                continue
            typ, num = j.get("type"), j.get("number")
            types[typ] = types.get(typ, 0) + 1
            if typ == "pf" and num not in (None, "0"):
                mem = int(num)
            elif typ in ("cf", "fc") or (typ == "pf" and num == "0"):
                # control: "cf" in older docs; labelled "fc" in some newer cycles (as for waves)
                mem = 0
            else:
                continue
            off, length = int(j["_offset"]), int(j["_length"])
            spans.append((mem, off, off + length - 1))
        if not spans:
            raise RuntimeError(f"no tp messages listed in {url}.index")
        if not any(sp[0] == 0 for sp in spans) and not self._warned_ctrl:
            self._warned_ctrl = True
            log.warning("no control member found in %s.index; tp entries by type: %s", url, types)
        elif not self._logged_types:
            self._logged_types = True
            log.info("tp entries by type in %s.index: %s", url.rsplit("/", 1)[-1], types)
        recs = []
        for mem, msg in http.ranges(url + ".grib2", spans).items():
            for si, (v, glat, glon) in enumerate(point_values(msg, sites, method)):
                recs.append((mem, si, 0, step, None if v is None else v * M_TO_IN, glat, glon))
        return recs


class Gefs(_Model):
    """NOAA GEFS on AWS (NODD): one file per member per forecast hour. APCP comes in
    accumulation buckets whose window is read from each .idx line."""
    key, name = "gefs", "GEFS"
    attribution = "Data: NOAA/NCEP GEFS via the NOAA Open Data Dissemination Program."

    def __init__(self, cfg: dict):
        self.cycles = cfg.get("cycles", [0, 6, 12, 18])
        self.members = int(cfg.get("members", 31))
        self.workers = int(cfg.get("workers", 8))
        self.bases = cfg.get("bases", ["https://noaa-gefs-pds.s3.amazonaws.com",
                                       "https://nomads.ncep.noaa.gov/pub/data/nccf/com/gens/prod"])
        self.res_label = "0.25° (0.5° after 240 h)"

    def max_hours(self, init, cap):
        return min(cap, 384)

    def _path(self, init, mem, f):
        d, n = ("pgrb2sp25", "pgrb2s.0p25") if f <= 240 else ("pgrb2ap5", "pgrb2a.0p50")
        p = "gec00" if mem == 0 else f"gep{mem:02d}"
        return f"gefs.{init:%Y%m%d}/{init:%H}/atmos/{d}/{p}.t{init:%H}z.{n}.f{f:03d}"

    def sentinel_urls(self, init, max_h):
        return [f"{b}/{self._path(init, self.members - 1, max_h)}.idx" for b in self.bases]

    def tasks(self, init, max_h):
        return [(m, f) for f in range(6, max_h + 1, 6) for m in range(self.members)]

    def extra_tasks(self, bins, max_h):
        # if a 6-hourly file only holds a 3-h bucket, also pull the 3-hourly file before it
        need = set()
        for (mem, _si), b in bins.items():
            for h, v in b.items():
                if v is None and h <= 240:
                    need.add((mem, h - 3))
        return sorted(need, key=lambda t: (t[1], t[0]))

    def _fetch_from(self, http, base, init, task, sites, method):
        mem, f = task
        url = f"{base}/{self._path(init, mem, f)}"
        idx = http.text(url + ".idx")
        if idx is None:
            return None
        lines = [ln for ln in idx.splitlines() if ln.strip()]
        spans, windows = [], {}
        for i, ln in enumerate(lines):
            if ":APCP:surface:" not in ln:
                continue
            m = re.search(r"(\d+)-(\d+) hour acc", ln)
            if not m:
                log.warning("cannot read accumulation window: %s", ln)
                continue
            start = int(ln.split(":")[1])
            end = int(lines[i + 1].split(":")[1]) - 1 if i + 1 < len(lines) else None
            spans.append((i, start, end))
            windows[i] = (int(m.group(1)), int(m.group(2)))
        if not spans:
            raise RuntimeError(f"no APCP in {url}.idx")
        recs = []
        for key, msg in http.ranges(url, spans).items():
            a, b = windows[key]
            for si, (v, glat, glon) in enumerate(point_values(msg, sites, method)):
                recs.append((mem, si, a, b, None if v is None else v * MM_TO_IN, glat, glon))
        return recs


class Aifs(_Model):
    """ECMWF AIFS ENS (machine-learning ensemble) open data: per step, the control and the
    50 perturbed members are in separate files (...-enfo-cf.grib2 / ...-enfo-pf.grib2).
    Units and accumulation window are read from each GRIB message."""
    key, name = "aifs", "AIFS ENS"
    attribution = "Based on data and products of the ECMWF (CC-BY-4.0)."

    def __init__(self, cfg: dict):
        self.cycles = cfg.get("cycles", [0, 6, 12, 18])
        self.workers = int(cfg.get("workers", 6))
        self.bases = cfg.get("bases", ["https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com",
                                       "https://data.ecmwf.int/forecasts"])
        self.res_label = "0.25°"
        self._logged = False

    def max_hours(self, init, cap):
        return min(cap, 360)

    def _path(self, init, step, kind):
        return f"{init:%Y%m%d}/{init:%H}z/aifs-ens/0p25/enfo/{init:%Y%m%d%H}0000-{step}h-enfo-{kind}"

    def sentinel_urls(self, init, max_h):
        return [f"{b}/{self._path(init, max_h, 'pf')}.index" for b in self.bases]

    def tasks(self, init, max_h):
        return list(range(6, max_h + 1, 6))

    def extra_tasks(self, bins, max_h):
        return []

    def _fetch_from(self, http, base, init, step, sites, method):
        recs = []
        for kind in ("cf", "pf"):
            url = f"{base}/{self._path(init, step, kind)}"
            idx = http.text(url + ".index")
            if idx is None:
                if kind == "pf":
                    return None
                log.debug("no AIFS control file for step %s", step)
                continue
            spans = []
            for line in idx.splitlines():
                if not line.strip():
                    continue
                j = json.loads(line)
                if j.get("param") != "tp":
                    continue
                mem = 0 if kind == "cf" else int(j.get("number") or 0)
                if kind == "pf" and mem == 0:
                    continue
                off, length = int(j["_offset"]), int(j["_length"])
                spans.append((mem, off, off + length - 1))
            if not spans:
                continue
            for mem, msg in http.ranges(url + ".grib2", spans).items():
                a, b, units = message_meta(msg)
                if not self._logged:
                    self._logged = True
                    log.info("AIFS tp: units %r, window %d-%d h at step %d", units, a, b, step)
                for si, (v, glat, glon) in enumerate(point_values(msg, sites, method)):
                    recs.append((mem, si, a, b, None if v is None else to_inches(v, units), glat, glon))
        if not recs:
            raise RuntimeError(f"no tp messages for AIFS step {step}")
        return recs


MODELS = {"ecmwf": Ecmwf, "aifs": Aifs, "gefs": Gefs}


# --------------------------------------------------------------------------- accumulation math
def six_hour_bins(acc: dict, max_h: int) -> dict:
    """acc: {(start_h, end_h): inches}. Returns {end_h: 6-h total or None} for 6..max_h."""
    bins = {}
    for h in range(6, max_h + 1, 6):
        v = acc.get((h - 6, h))
        if v is None:  # running total from a common start: difference of two
            for (a, b), tot in acc.items():
                if b == h and (a, h - 6) in acc:
                    v = tot - acc[(a, h - 6)]
                    break
        if v is None and (h - 6, h - 3) in acc and (h - 3, h) in acc:  # two 3-h buckets
            v = acc[(h - 6, h - 3)] + acc[(h - 3, h)]
        bins[h] = None if v is None else max(0.0, v)
    return bins


def qpf24(bins: dict, fhours: list[int]) -> list:
    out = []
    for f in fhours:
        parts = [bins.get(f - k) for k in (18, 12, 6, 0)]
        out.append(None if any(p is None for p in parts) else round(sum(parts), 2))
    return out


# --------------------------------------------------------------------------- run
def pick_init(model, http, now, cap, lookback_h=72):
    """Newest cycle whose last needed file is published."""
    t = now.replace(minute=0, second=0, microsecond=0)
    t -= dt.timedelta(hours=t.hour % 6)
    for k in range(lookback_h // 6 + 1):
        c = t - dt.timedelta(hours=6 * k)
        if c.hour not in model.cycles:
            continue
        if any(http.exists(u) for u in model.sentinel_urls(c, model.max_hours(c, cap))):
            return c
        log.info("%s %s not complete yet", model.name, f"{c:%Y%m%d%H}")
    return None


def extract(model, http, init, sites, method, max_h, workers):
    acc = defaultdict(dict)  # (member, site_index) -> {(a, b): inches}
    grid = {}
    failed, missing = [], []

    def execute(tasks, nworkers=workers):
        with ThreadPoolExecutor(nworkers) as ex:
            futs = {ex.submit(model.fetch, http, init, t, sites, method): t for t in tasks}
            for k, fu in enumerate(as_completed(futs), 1):
                t = futs[fu]
                try:
                    recs = fu.result()
                except FileNotFoundError as e:  # not published: retrying will not help
                    log.warning("%s: %s", model.name, e)
                    missing.append(t)
                    continue
                except Exception as e:  # keep going; gaps show up as blank cells
                    log.warning("%s task %s failed: %s", model.name, t, e)
                    failed.append(t)
                    continue
                for mem, si, a, b, v, glat, glon in recs:
                    if v is not None:
                        acc[(mem, si)][(a, b)] = v
                    grid[si] = (glat, glon - 360 if glon > 180 else glon)
                if k % max(1, len(tasks) // 10) == 0 or k == len(tasks):
                    log.info("%s: %d/%d files", model.name, k, len(tasks))

    execute(model.tasks(init, max_h))
    if failed:
        retry, failed[:] = list(failed), []
        log.info("retrying %d failed downloads in %d s with fewer connections", len(retry), RETRY_PAUSE)
        time.sleep(RETRY_PAUSE)
        execute(retry, max(1, workers // 2))
    bins = {key: six_hour_bins(a, max_h) for key, a in acc.items()}
    extra = model.extra_tasks(bins, max_h)
    if extra:
        log.info("fetching %d extra files to fill accumulation gaps", len(extra))
        execute(extra)
        bins = {key: six_hour_bins(a, max_h) for key, a in acc.items()}
    return bins, grid, failed + missing


def write_outputs(model, init, sites, bins, grid, method, max_h, out_dir: Path):
    fhours = list(range(24, max_h + 1, 6))
    members = sorted({m for m, _ in bins})
    gen = dt.datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    written = []
    for si, site in enumerate(sites):
        rows = []
        for mem in members:
            q = qpf24(bins.get((mem, si), {}), fhours)
            if all(v is None for v in q):
                continue
            rows.append({"id": "c00" if mem == 0 else f"{mem:02d}", "qpf24": q})
        if not rows:
            log.error("no usable data for %s", site["id"])
            continue
        gaps = sum(v is None for r in rows for v in r["qpf24"])
        if gaps:
            log.warning("%s: %d missing 24-h values (shown blank)", site["id"], gaps)
        glat, glon = grid.get(si, (None, None))
        doc = {
            "model": model.name, "key": model.key, "resolution": model.res_label,
            "init": init.strftime("%Y-%m-%dT%H:%M:%SZ"), "generated": gen, "units": "in",
            "site": site,
            "grid": {"lat": glat, "lon": glon, "method": method},
            "fhours": fhours, "members": rows, "attribution": model.attribution,
        }
        d = out_dir / site["id"]
        d.mkdir(parents=True, exist_ok=True)
        stem = f"{model.key}_{init:%Y%m%d%H}"
        (d / f"{stem}.json").write_text(json.dumps(doc, separators=(",", ":")))
        with open(d / f"{stem}.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["member"] + [f"24h_ending_F{f:03d}" for f in fhours])
            for r in rows:
                w.writerow([r["id"]] + ["" if v is None else f"{v:.2f}" for v in r["qpf24"]])
        written.append(d / f"{stem}.json")
    return written


def write_manifest(out_dir: Path, sites, keep_days: float):
    cutoff = dt.datetime.now(UTC) - dt.timedelta(days=keep_days)
    runs = {}
    for s in sites:
        lst = []
        for p in sorted((out_dir / s["id"]).glob("*_??????????.json")):
            m = re.match(r"([a-z0-9]+)_(\d{10})\.json$", p.name)
            if not m:
                continue
            init = dt.datetime.strptime(m.group(2), "%Y%m%d%H").replace(tzinfo=UTC)
            if init < cutoff:
                p.unlink()
                p.with_suffix(".csv").unlink(missing_ok=True)
                continue
            meta = json.loads(p.read_text())
            lst.append({"model": meta["model"], "key": m.group(1), "init": meta["init"],
                        "file": f"data/{s['id']}/{p.name}", "csv": f"data/{s['id']}/{p.stem}.csv"})
        lst.sort(key=lambda r: r["init"], reverse=True)
        lst.sort(key=lambda r: MODEL_ORDER.get(r["key"], 9))
        runs[s["id"]] = lst
    manifest = {"updated": dt.datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "sites": [{"id": s["id"], "name": s["name"]} for s in sites], "runs": runs}
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", choices=sorted(MODELS))
    ap.add_argument("--manifest-only", action="store_true",
                    help="only rebuild docs/data/manifest.json (and prune old runs)")
    ap.add_argument("--init", help="run to process, YYYYMMDDHH (default: newest complete run)")
    ap.add_argument("--force", action="store_true", help="reprocess even if output exists")
    ap.add_argument("--config", default=str(ROOT / "config.json"))
    ap.add_argument("--out", default=str(ROOT / "docs" / "data"))
    ap.add_argument("--workers", type=int, help="parallel downloads (default: per model, ECMWF 2, GEFS 8)")
    ap.add_argument("--max-hours", type=int, help="override forecast length (multiple of 6)")
    ap.add_argument("--method", choices=["nearest", "idw4"], help="override config point method")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if a.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
    if not a.verbose:
        logging.getLogger("urllib3").setLevel(logging.WARNING)

    if a.manifest_only:
        cfg = json.loads(Path(a.config).read_text())
        write_manifest(Path(a.out), cfg["sites"], cfg.get("keep_days", 5))
        log.info("manifest rebuilt")
        return 0
    if not a.model:
        ap.error("--model is required")
    try:
        import eccodes  # noqa: F401
    except Exception as e:
        log.error("ecCodes is not available (%s). Run: pip install -r requirements.txt", e)
        return 2

    cfg = json.loads(Path(a.config).read_text())
    sites, method = cfg["sites"], a.method or cfg.get("method", "nearest")
    cap = a.max_hours or int(cfg.get("max_hours", 360))
    model = MODELS[a.model](cfg.get("models", {}).get(a.model, {}))
    out_dir = Path(a.out)
    workers = a.workers or model.workers
    http = Http(workers)

    if a.init:
        init = dt.datetime.strptime(a.init, "%Y%m%d%H").replace(tzinfo=UTC)
    else:
        init = pick_init(model, http, dt.datetime.now(UTC), cap)
        if init is None:
            log.info("no complete %s run found", model.name)
            return 0
    max_h = model.max_hours(init, cap)
    stem = f"{model.key}_{init:%Y%m%d%H}.json"
    if not a.force and all((out_dir / s["id"] / stem).exists() for s in sites):
        log.info("%s %s already processed", model.name, f"{init:%Y%m%d%H}")
        write_manifest(out_dir, sites, cfg.get("keep_days", 5))
        return 0

    log.info("%s %s: extracting %d sites to F%03d (%s)", model.name, f"{init:%Y%m%d%H}",
             len(sites), max_h, method)
    bins, grid, failed = extract(model, http, init, sites, method, max_h, workers)
    if not bins:
        log.error("nothing downloaded")
        return 1
    written = write_outputs(model, init, sites, bins, grid, method, max_h, out_dir)
    write_manifest(out_dir, sites, cfg.get("keep_days", 5))
    for p in written:
        log.info("wrote %s", p.relative_to(out_dir.parent) if out_dir.parent in p.parents else p)
    log.info("%s finished", model.name)
    if failed:
        log.warning("%d downloads failed", len(failed))
    return 0 if written else 1


if __name__ == "__main__":
    sys.exit(main())
