# Ensemble 24-hr QPF Chiclets — NWS Raleigh (experimental)

An interactive chiclet chart and box-and-whisker meteogram of 24-hour QPF from the
**ECMWF ENS** (51 members) and **GEFS** (31 members). It covers KRDU, KGSO and KFAY.
More sites can be added in `config.json`.

- `scripts/fetch_qpf.py` gets the precipitation fields only, using HTTP byte ranges read
  from each GRIB file's index. It takes the grid-point values with ecCodes and writes small
  JSON and CSV files. A full ECMWF run is a few hundred MB of short downloads that are
  thrown away right after the point values are taken; nothing large is stored.
- `docs/index.html` is a static page with no outside libraries. Hover any cell or column
  for details, click a member row to draw it on the meteogram, and switch site and run
  from the menus.
- `.github/workflows/update-qpf.yml` runs the script every 3 hours and commits new data to
  `docs/data/`. GitHub Pages then serves the page.

```
config.json                     sites, point method, model sources, data retention
scripts/fetch_qpf.py            download + extraction
docs/index.html                 the web page (GitHub Pages serves /docs)
docs/img/                       NOAA / NWS logos
docs/data/<SITE>/*.json|csv     output, one file per model run
docs/data/manifest.json         list of available runs (the page reads this)
tests/mock_test.py              offline end-to-end test (no internet needed)
```

## Run it locally

```bash
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python scripts/fetch_qpf.py --model gefs --max-hours 120 -v   # quick first test
python scripts/fetch_qpf.py --model gefs                      # full 15-day run
python scripts/fetch_qpf.py --model ecmwf
python -m http.server -d docs 8000      # then open http://localhost:8000
```

The page has to be served over HTTP, as above, to read `data/`. If you open the file
straight from disk, it shows built-in **synthetic** data, marked with a badge.

Options: `--init YYYYMMDDHH` processes a specific run, and `--force` reprocesses it.
`--method idw4` uses an inverse-distance average of the 4 nearest grid points instead of
the nearest one. `--workers N` sets how many downloads run in parallel (default 6).

## Put it on GitHub

1. Create a repository and push this folder to its `main` branch.
2. Go to **Settings → Actions → General → Workflow permissions** and choose
   **Read and write permissions**, so the workflow can commit data.
3. Go to **Settings → Pages**, choose **Deploy from a branch**, then `main` and `/docs`.
4. Go to **Actions → Update ensemble QPF → Run workflow** to fill the first data now
   instead of waiting for the schedule.

Things to know:
- Scheduled workflows can start late, sometimes 10–30 minutes.
- GitHub turns schedules off in a repository after 60 days with no activity. If updates
  stop, re-enable the workflow on the Actions tab.
- Free minutes are unlimited for public repositories. Each run takes a few minutes when
  there is a new cycle and seconds when there isn't.

**Running on an office Linux box instead:** clone the repo, install the requirements, and
add a cron entry like the one below. Then point the web server at `docs/`.

```
17 */3 * * *  cd /path/to/repo && .venv/bin/python scripts/fetch_qpf.py --model ecmwf && .venv/bin/python scripts/fetch_qpf.py --model gefs
```

## Data details

| | ECMWF ENS | GEFS |
|---|---|---|
| Source | ECMWF open data (AWS mirror first, then data.ecmwf.int) | NOAA NODD AWS bucket `noaa-gefs-pds` (NOMADS fallback) |
| Members | control + 50 | control + 30 |
| Grid | 0.25° | 0.25° to 240 h, then 0.5° (`pgrb2ap5`) |
| Cycles used | 00Z, 12Z (06Z/18Z only reach 144 h) | 00Z, 06Z, 12Z, 18Z |
| Precip field | `tp`, metres, running total from the start of the run | `APCP`, mm, in buckets |
| Ready (approx.) | ~8–9 h after the run starts | ~5–6 h after the run starts |

- **24-h totals** are built from 6-hour amounts: running totals are subtracted, and
  bucket amounts are added up. The script reads each GEFS bucket's time window from its
  `.idx` line, so it doesn't depend on the bucket layout. If a 6-hourly file holds only a
  3-hour bucket, the script also downloads the 3-hourly file before it. Each value on the
  page is the total for the 24 hours ending at that column's time.
- **A newer run is used only once it's complete.** The script checks that the run's last
  file has been published before using it.
- **Missing files** leave blank cells and a warning in the log. The rest of the run is
  still written.
- **Attribution:** ECMWF data is CC-BY-4.0, and the page credits it automatically.
- **ECMWF 0.1° open data:** ECMWF now publishes 0.1° data about two hours after the 0.25°
  data. To try it, check the directory name on the open-data portal and set
  `"resolution"` in `config.json` to match.
- **Old runs** are deleted after `keep_days` (default 5). The page's run menu lists every
  run that is kept, so you can compare runs.

## Adding a site

Add an entry to `sites` in `config.json` with `id`, `name`, `lat`, `lon` and `elev_ft`.
Check the coordinates first. Extra sites add almost no run time, because the same
downloaded messages are used for every site.

## Testing

`python tests/mock_test.py` builds fake ECMWF and GEFS file trees in the real index
formats, including a missing file, 3-hour buckets and a mirror that returns 404s. It
serves them locally, runs the script, and checks every 24-hour value against the known
answer. The only part it doesn't test is ecCodes decoding real GRIB files, so for that
do the quick `--max-hours 120` run above.
