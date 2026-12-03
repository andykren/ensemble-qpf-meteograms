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
    """3-hourly precip (inches) per member/site, with a few events."""
    t = {}
    for m in range(members):
        for si in range(len(SITES)):
            p = []
            for k in range(MAXH // 3):
                h = 3 * k + 1.5
                v = sum(a * max(0, 1 - abs(h - c) / w) for c, w, a in ((100, 12, 0.08), (185, 15, 0.15), (320, 20, 0.12)))
                v *= rng.uniform(0.3, 1.8) * (1 + 0.2 * si)
                p.append(round(v, 4) if rng.random() > 0.15 else 0.0)
            t[(m, si)] = p
    return t


def msg(values):  # fake GRIB message: per-site values as JSON
    body = b"GRIB" + json.dumps(values).encode()
    return body + b" " * rng.randint(0, 40)


def fake_point_values(m, sites, method):
    vals = json.loads(m[4:].decode())
    return [(v, 35.75, 281.25) for v in vals]  # 0-360 longitude on purpose


class RangeHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def send_head(self):
        path = Path(self.translate_path(self.path))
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


def build_ecmwf(root: Path, truth):
    cum = {k: [0.0] for k in truth}
    for k, p in truth.items():
        for v in p:
            cum[k].append(cum[k][-1] + v)
    for step in range(6, MAXH + 1, 6):
        parts, lines, off = [], [], 0
        entries = []
        for m in range(51):
            vals = [cum[(m, si)][step // 3] / fq.M_TO_IN for si in range(len(SITES))]
            base = {"type": "cf"} if m == 0 else {"type": "pf", "number": str(m)}
            entries.append(({**base, "param": "tp"}, msg(vals)))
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


def build_gefs(root: Path, truth, missing):
    g = fq.Gefs({})
    for m in range(31):
        three_hourly_buckets = m >= 25  # exercises the extra-download path
        hours = list(range(3, 241, 3)) + list(range(246, MAXH + 1, 6))
        for f in hours:
            if (m, f) in missing:
                continue
            if f > 240:
                a = f - 6
            elif three_hourly_buckets:
                a = f - 3
            else:
                a = f - (3 if f % 6 == 3 else 6)
            vals = [sum(truth[(m, si)][a // 3: f // 3]) / fq.MM_TO_IN for si in range(len(SITES))]
            recs = [("TMP:2 m above ground", f"{f} hour fcst", msg([280.0] * len(SITES))),
                    ("APCP:surface", f"{a}-{f} hour acc fcst", msg(vals)),
                    ("UGRD:10 m above ground", f"{f} hour fcst", msg([1.0] * len(SITES)))]
            data, lines, off = b"", [], 0
            for i, (var, fc, b) in enumerate(recs, 1):
                lines.append(f"{i}:{off}:d={INIT:%Y%m%d%H}:{var}:{fc}:ENS=+{m}")
                data += b
                off += len(b)
            p = root / "gefs" / g._path(INIT, m, f)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data)
            Path(str(p) + ".idx").write_text("\n".join(lines) + "\n")


def expected(truth, m, si, f):
    return round(sum(truth[(m, si)][(f - 24) // 3: f // 3]), 2)


def check(out: Path, key, truth, members, skip=set()):
    bad = n = 0
    for si, s in enumerate(SITES):
        doc = json.loads((out / s["id"] / f"{key}_{INIT:%Y%m%d%H}.json").read_text())
        assert doc["grid"]["lon"] == -78.75, doc["grid"]
        assert [r["id"] for r in doc["members"]][:2] == ["c00", "01"]
        assert len(doc["members"]) == members, len(doc["members"])
        for r in doc["members"]:
            m = 0 if r["id"] == "c00" else int(r["id"])
            for f, v in zip(doc["fhours"], r["qpf24"]):
                n += 1
                if (m, f) in skip:
                    if v is not None:
                        bad += 1
                        print("expected gap", key, s["id"], m, f, v)
                    continue
                e = expected(truth, m, si, f)
                if v is None or abs(v - e) > 0.011:
                    bad += 1
                    if bad < 10:
                        print("MISMATCH", key, s["id"], r["id"], f, v, e)
    print(f"{key}: checked {n} values, {bad} bad")
    return bad


def main():
    keep = "--keep" in sys.argv
    tmp = Path(tempfile.mkdtemp())
    try:
        t_ec, t_ge = truth_3h(51), truth_3h(31)
        build_ecmwf(tmp, t_ec)
        missing = {(5, 120)}  # one absent GEFS file -> windows ending F120..F138 blank for m05
        build_gefs(tmp, t_ge, missing)

        srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(RangeHandler, directory=str(tmp)))
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        base = f"http://127.0.0.1:{srv.server_address[1]}"
        cfg = {"sites": SITES, "method": "nearest", "max_hours": MAXH, "keep_days": 100000,
               "models": {"ecmwf": {"bases": [base + "/nope", base + "/ecmwf"]},  # first base 404s -> fallback
                          "gefs": {"bases": [base + "/gefs"]}}}
        (tmp / "config.json").write_text(json.dumps(cfg))
        out = (HERE / "_out" / "data") if keep else (tmp / "out")
        if out.exists():
            shutil.rmtree(out)
        fq.point_values = fake_point_values

        # newest-complete-run detection: 12Z not published, so 00Z should be picked
        ec = fq.Ecmwf(cfg["models"]["ecmwf"])
        picked = fq.pick_init(ec, fq.Http(2), INIT + dt.timedelta(hours=15), MAXH)
        assert picked == INIT, picked
        print("pick_init OK:", picked)

        bad = 0
        for model in ("ecmwf", "gefs"):
            rc = fq.main(["--model", model, "--init", f"{INIT:%Y%m%d%H}", "--config", str(tmp / "config.json"),
                          "--out", str(out), "--workers", "8"])
            assert rc == 0, (model, rc)
        bad += check(out, "ecmwf", t_ec, 51)
        gap = {(5, f) for f in range(120, 144, 6)}
        bad += check(out, "gefs", t_ge, 31, skip=gap)

        man = json.loads((out / "manifest.json").read_text())
        assert [r["key"] for r in man["runs"]["KRDU"]] == ["ecmwf", "gefs"], man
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
