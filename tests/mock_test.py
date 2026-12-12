#!/usr/bin/env python3
"""
Offline end-to-end test of scripts/fetch_qpf.py (no internet, no ecCodes needed).

It builds fake ECMWF-open-data and GEFS directory trees (real index formats, fake GRIB
payloads), serves them from a local HTTP server that honours Range requests, runs the
script against them, and checks every 24-h value against the known truth. GRIB decoding
is the one piece swapped out: the fake messages carry their value as JSON.

    python tests/mock_test.py            # exits non-zero on any mismatch
    python tests/mock_test.py --keep     # also leave the output in tests/_out for the page
"""
import datetime as dt
import functools
import http.server
import json
import random
import shutil
import sys
import tempfile
import threading
import types
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
sys.modules.setdefault("eccodes", types.ModuleType("eccodes"))  # satisfied by the fake decoder
import fetch_qpf as fq  # noqa: E402

INIT = dt.datetime(2026, 12, 3, 0, tzinfo=dt.timezone.utc)
SITES = [{"id": "KRDU", "name": "Raleigh Durham Int'l Airport", "lat": 35.8776, "lon": -78.7875, "elev_ft": 435},
         {"id": "KGSO", "name": "Piedmont Triad Int'l Airport", "lat": 36.0978, "lon": -79.9373, "elev_ft": 925}]
MAXH = 360
rng = random.Random(42)


def truth_3h(members):
    """Per member/site: 3-hourly precip p (inches), snow water w (inches) and snow depth D
    (inches, at every 3-h point from F000), with a snowy, a mixed and a rainy event."""
    t = {}
    for m in range(members):
        for si in range(len(SITES)):
            p, w = [], []
            for k in range(MAXH // 3):
                h = 3 * k + 1.5
                v, snow = 0.0, 0.0
                for c, wd, a, frac in ((100, 12, 0.08, 1.0), (185, 15, 0.15, 0.5), (320, 20, 0.12, 0.0)):
                    x = a * max(0, 1 - abs(h - c) / wd)
                    v += x
                    snow += x * frac
                scale = rng.uniform(0.3, 1.8) * (1 + 0.2 * si) if rng.random() > 0.15 else 0.0
                p.append(round(v * scale, 4))
                w.append(round(snow * scale, 4))
            d = [round(rng.uniform(0, 2), 3)]
            for k in range(MAXH // 3):
                melt = 0.15 if w[k] == 0 else 0.0
                d.append(round(max(0.0, d[-1] + 10 * w[k] - melt), 4))
            t[(m, si)] = {"p": p, "w": w, "D": d}
    return t


def msg(values, meta=None):  # fake GRIB message: per-site values (+ step window, units) as JSON
    body = b"GRIB" + json.dumps({"v": values, "m": meta}).encode()
    return body + b" " * rng.randint(0, 40)


def fake_point_values(m, sites, method):
    vals = json.loads(m[4:].decode())["v"]
    return [(v, 35.75, 281.25) for v in vals]  # 0-360 longitude on purpose


def fake_message_meta(m):
    return tuple(json.loads(m[4:].decode())["m"])


class RangeHandler(http.server.SimpleHTTPRequestHandler):
    """Serves files with Range support. /throttled/... mirrors /ecmwf/... but answers every
    GRIB read with 503 (like a throttling mirror); /ecmwf/ GRIB reads fail 20% of the time."""

    def log_message(self, *a):
        pass

    def send_head(self):
        url = self.path
        if url.startswith("/throttled/"):
            if url.endswith(".grib2"):
                self.send_error(503)
                return None
            url = "/ecmwf/" + url[len("/throttled/"):]
        elif url.startswith("/ecmwf/") and url.endswith(".grib2") and random.random() < 0.2:
            self.send_error(503)
            return None
        path = Path(self.translate_path(url))
        if not path.is_file():
            self.send_error(404)
            return None
        data = path.read_bytes()
        rh = self.headers.get("Range")
        if rh:
            s, e = rh.split("=")[1].split("-")
            s, e = int(s), (int(e) if e else len(data) - 1)
            chunk = data[s:e + 1]
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {s}-{e}/{len(data)}")
        else:
            chunk = data
            self.send_response(200)
        self.send_header("Content-Length", str(len(chunk)))
        self.end_headers()
        import io
        return io.BytesIO(chunk)


RSN = 100.0  # fake snow density (kg m-3) for ECMWF: depth_m = sd_m * 1000 / RSN


def cumsum(x):
    out = [0.0]
    for v in x:
        out.append(out[-1] + v)
    return out


def build_ecmwf(root: Path, truth):
    cp = {k: cumsum(v["p"]) for k, v in truth.items()}
    cw = {k: cumsum(v["w"]) for k, v in truth.items()}
    for step in range(0, MAXH + 1, 6):
        parts, lines, off = [], [], 0
        entries = []
        k = step // 3
        for m in range(51):
            base = {"type": "fc"} if m == 0 else {"type": "pf", "number": str(m)}  # control as "fc"
            sd = [truth[(m, si)]["D"][k] / fq.M_TO_IN * RSN / 1000.0 for si in range(len(SITES))]
            entries.append(({**base, "param": "sd"}, msg(sd)))
            entries.append(({**base, "param": "rsn"}, msg([RSN] * len(SITES))))
            if step > 0:
                entries.append(({**base, "param": "tp"}, msg([cp[(m, si)][k] / fq.M_TO_IN for si in range(len(SITES))])))
                entries.append(({**base, "param": "sf"}, msg([cw[(m, si)][k] / fq.M_TO_IN for si in range(len(SITES))])))
            entries.append(({**base, "param": "2t"}, msg([280.0] * len(SITES))))
        entries.append(({"type": "em", "param": "tp"}, msg([9.9] * len(SITES))))
        rng.shuffle(entries)
        for meta, b in entries:
            lines.append(json.dumps({"domain": "g", "date": f"{INIT:%Y%m%d}", "time": "0000", "stream": "enfo",
                                     "step": str(step), "levtype": "sfc", **meta, "_offset": off, "_length": len(b)}))
            parts.append(b)
            off += len(b)
        d = root / "ecmwf" / f"{INIT:%Y%m%d}/{INIT:%H}z/ifs/0p25/enfo"
        d.mkdir(parents=True, exist_ok=True)
        stem = f"{INIT:%Y%m%d%H}0000-{step}h-enfo-ef"
        (d / f"{stem}.grib2").write_bytes(b"".join(parts))
        (d / f"{stem}.index").write_text("\n".join(lines) + "\n")


def build_aifs(root: Path, truth):
    """AIFS layout: separate cf / pf files per step, tp and sf in kg m**-2 as 6-h buckets."""
    for step in range(6, MAXH + 1, 6):
        for kind in ("cf", "pf"):
            members = [0] if kind == "cf" else range(1, 51)
            entries = []
            for m in members:
                meta = {"type": kind, **({"number": str(m)} if kind == "pf" else {})}
                for par, key in (("tp", "p"), ("sf", "w")):
                    vals = [sum(truth[(m, si)][key][(step - 6) // 3: step // 3]) / fq.MM_TO_IN for si in range(len(SITES))]
                    entries.append(({**meta, "param": par}, msg(vals, [step - 6, step, "kg m**-2"])))
                entries.append(({**meta, "param": "2t"}, msg([280.0] * len(SITES), [step, step, "K"])))
            rng.shuffle(entries)
            parts, lines, off = [], [], 0
            for meta, b in entries:
                lines.append(json.dumps({"date": f"{INIT:%Y%m%d}", "time": "0000", "stream": "enfo", "step": str(step),
                                         **meta, "_offset": off, "_length": len(b)}))
                parts.append(b)
                off += len(b)
            d = root / "ecmwf" / f"{INIT:%Y%m%d}/{INIT:%H}z/aifs-ens/0p25/enfo"
            d.mkdir(parents=True, exist_ok=True)
            stem = f"{INIT:%Y%m%d%H}0000-{step}h-enfo-{kind}"
            (d / f"{stem}.grib2").write_bytes(b"".join(parts))
            (d / f"{stem}.index").write_text("\n".join(lines) + "\n")


def build_gefs(root: Path, truth, missing):
    g = fq.Gefs({})
    for m in range(31):
        three_hourly_buckets = m >= 25  # exercises the extra-download path
        hours = [0] + list(range(3, 241, 3)) + list(range(246, MAXH + 1, 6))
        for f in hours:
            if (m, f) in missing:
                continue
            tr = [truth[(m, si)] for si in range(len(SITES))]
            snod = [x["D"][f // 3] / fq.M_TO_IN for x in tr]
            recs = [("TMP:2 m above ground", f"{f} hour fcst", msg([280.0] * len(SITES))),
                    ("SNOD:surface", "anl" if f == 0 else f"{f} hour fcst", msg(snod))]
            if f > 0:
                if f > 240:
                    a = f - 6
                elif three_hourly_buckets:
                    a = f - 3
                else:
                    a = f - (3 if f % 6 == 3 else 6)
                ap = [sum(x["p"][a // 3: f // 3]) for x in tr]
                sw = [sum(x["w"][a // 3: f // 3]) for x in tr]
                cs = [w / p if p > 0 else 0.0 for p, w in zip(ap, sw)]
                recs += [("APCP:surface", f"{a}-{f} hour acc fcst", msg([v / fq.MM_TO_IN for v in ap])),
                         ("CSNOW:surface", f"{a}-{f} hour ave fcst", msg(cs))]
            recs.append(("UGRD:10 m above ground", f"{f} hour fcst", msg([1.0] * len(SITES))))
            data, lines, off = b"", [], 0
            for i, (var, fc, b) in enumerate(recs, 1):
                lines.append(f"{i}:{off}:d={INIT:%Y%m%d%H}:{var}:{fc}:ENS=+{m}")
                data += b
                off += len(b)
            p = root / "gefs" / g._path(INIT, m, f)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data)
            Path(str(p) + ".idx").write_text("\n".join(lines) + "\n")


def expected(truth, m, si, f, prod):
    t = truth[(m, si)]
    if prod == "qpf24":
        return round(sum(t["p"][(f - 24) // 3: f // 3]), 2)
    if prod == "snow10":
        return round(10 * sum(t["w"][(f - 24) // 3: f // 3]), 1)
    return round(max(0.0, t["D"][f // 3] - t["D"][(f - 24) // 3]), 1)


def check(out: Path, key, truth, members, prods, skip=None):
    skip = skip or {}
    bad = n = 0
    for si, s in enumerate(SITES):
        doc = json.loads((out / s["id"] / f"{key}_{INIT:%Y%m%d%H}.json").read_text())
        assert doc["grid"]["lon"] == -78.75, doc["grid"]
        assert [r["id"] for r in doc["members"]][:2] == ["c00", "01"]
        assert len(doc["members"]) == members, len(doc["members"])
        want = ["qpf"] + [p for p in ("snow10", "sdchg") if p in prods]
        assert doc["products"] == want, (key, doc["products"], want)
        for r in doc["members"]:
            m = 0 if r["id"] == "c00" else int(r["id"])
            for prod in ["qpf24"] + [p for p in prods]:
                tol = 0.011 if prod == "qpf24" else 0.101  # one rounding step at 0.1"
                for f, v in zip(doc["fhours"], r[prod]):
                    n += 1
                    if (m, f) in skip.get(prod, set()):
                        if v is not None:
                            bad += 1
                            print("expected gap", key, prod, s["id"], m, f, v)
                        continue
                    e = expected(truth, m, si, f, prod)
                    if v is None or abs(v - e) > tol:
                        bad += 1
                        if bad < 10:
                            print("MISMATCH", key, prod, s["id"], r["id"], f, v, e)
    print(f"{key}: checked {n} values ({', '.join(['qpf24'] + list(prods))}), {bad} bad")
    return bad


def main():
    keep = "--keep" in sys.argv
    tmp = Path(tempfile.mkdtemp())
    try:
        t_ec, t_ge, t_ai = truth_3h(51), truth_3h(31), truth_3h(51)
        build_ecmwf(tmp, t_ec)
        build_aifs(tmp, t_ai)
        missing = {(5, 120)}  # one absent GEFS file -> windows ending F120..F138 blank for m05
        build_gefs(tmp, t_ge, missing)

        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(RangeHandler, directory=str(tmp)))
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        base = f"http://127.0.0.1:{srv.server_address[1]}"
        cfg = {"sites": SITES, "method": "nearest", "max_hours": MAXH, "keep_days": 100000,
               "models": {"ecmwf": {"bases": [base + "/nope", base + "/throttled", base + "/ecmwf"]},  # 404, 503, ok
                          "aifs": {"bases": [base + "/throttled", base + "/ecmwf"]},
                          "gefs": {"bases": [base + "/gefs"]}}}
        (tmp / "config.json").write_text(json.dumps(cfg))
        out = (HERE / "_out" / "data") if keep else (tmp / "out")
        if out.exists():
            shutil.rmtree(out)
        fq.point_values = fake_point_values
        fq.message_meta = fake_message_meta
        fq.Http.BACKOFF = 0.01  # keep retry waits short in the test
        fq.RETRY_PAUSE = 0

        # newest-complete-run detection: 12Z not published, so 00Z should be picked
        ec = fq.Ecmwf(cfg["models"]["ecmwf"])
        picked = fq.pick_init(ec, fq.Http(2), INIT + dt.timedelta(hours=15), MAXH)
        assert picked == INIT, picked
        print("pick_init OK:", picked)

        bad = 0
        for model in ("ecmwf", "aifs", "gefs"):
            rc = fq.main(["--model", model, "--init", f"{INIT:%Y%m%d%H}", "--config", str(tmp / "config.json"),
                          "--out", str(out)])
            assert rc == 0, (model, rc)
        bad += check(out, "ecmwf", t_ec, 51, ("snow10", "sdchg"))
        bad += check(out, "aifs", t_ai, 51, ("snow10",))
        gap = {(5, f) for f in range(120, 144, 6)}  # missing m05 F120 file
        bad += check(out, "gefs", t_ge, 31, ("snow10", "sdchg"),
                     skip={"qpf24": gap, "snow10": gap, "sdchg": {(5, 120), (5, 144)}})

        man = json.loads((out / "manifest.json").read_text())
        assert [r["key"] for r in man["runs"]["KRDU"]] == ["ecmwf", "aifs", "gefs"], man
        # second call should skip as already processed
        assert fq.main(["--model", "gefs", "--init", f"{INIT:%Y%m%d%H}", "--config", str(tmp / "config.json"),
                        "--out", str(out)]) == 0
        srv.shutdown()
        print("ALL PASSED" if not bad else f"FAILED ({bad})")
        return 1 if bad else 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())

