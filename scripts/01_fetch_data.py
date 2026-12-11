#!/usr/bin/env python
"""
Phase 0, step 1: collect public drug-response data onto /data/drp/data.

Two sources are fetched automatically because they have stable programmatic
endpoints:

  1. IMPROVE benchmark archive (Zenodo record 15258451) -- CCLE, CTRPv2, GDSC1,
     GDSC2, gCSI already harmonised, with cross-validation splits included.
     Fetched through the Zenodo REST API, so no file URL is hard-coded.
  2. DrEvalPy's own datasets -- downloaded by the harness itself on first use
     (TOYv1, TOYv2 and the full studies). We only probe which names it accepts.

DepMap omics and the GDSC bulk tables are behind portal download pages whose
file paths change every release, so this script does NOT guess URLs for them:
it prints exactly what to download and where to put it. Record the release
version in data/VERSIONS.txt -- the whole project depends on it being pinned.

Usage:
    python 01_fetch_data.py                  # fetch everything available
    python 01_fetch_data.py --list           # show Zenodo contents, download nothing
    python 01_fetch_data.py --skip-zenodo
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(os.environ.get("DRP_ROOT", "/data/drp"))
DATA = ROOT / "data"
ZENODO_RECORD = "15258451"
ZENODO_API = f"https://zenodo.org/api/records/{ZENODO_RECORD}"
CHUNK = 1 << 22  # 4 MiB


def _get_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "drp-fetch/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)


def _md5(path: Path) -> str:
    h = hashlib.md5()  # noqa: S324 - Zenodo publishes md5, not our choice
    with path.open("rb") as f:
        for block in iter(lambda: f.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str, dest: Path, expect_md5: str | None, size: int | None) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and expect_md5 and _md5(dest) == expect_md5:
        print(f"  [have]  {dest.name}")
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    human = f"{size / 1e9:.2f} GB" if size else "?"
    print(f"  [get ]  {dest.name}  ({human})", flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "drp-fetch/1.0"})
    done = 0
    with urllib.request.urlopen(req, timeout=120) as r, tmp.open("wb") as f:
        while True:
            block = r.read(CHUNK)
            if not block:
                break
            f.write(block)
            done += len(block)
            if size:
                pct = 100.0 * done / size
                print(f"\r          {pct:5.1f}%", end="", flush=True)
    print()
    if expect_md5:
        got = _md5(tmp)
        if got != expect_md5:
            tmp.unlink(missing_ok=True)
            raise RuntimeError(f"checksum mismatch for {dest.name}: {got} != {expect_md5}")
    tmp.rename(dest)


def fetch_zenodo(list_only: bool) -> None:
    print(f"=== IMPROVE benchmark archive (Zenodo {ZENODO_RECORD}) ===")
    try:
        rec = _get_json(ZENODO_API)
    except Exception as exc:  # network, 404, rate limit
        print(f"  FAILED to reach Zenodo API: {exc}")
        print(f"  Open https://zenodo.org/records/{ZENODO_RECORD} and download manually "
              f"into {DATA / 'improve'}")
        return

    meta = rec.get("metadata", {})
    print(f"  title   : {meta.get('title', '?')}")
    print(f"  version : {meta.get('version', '?')}   published: {meta.get('publication_date', '?')}")
    files = rec.get("files", [])
    total = sum(f.get("size") or 0 for f in files)
    print(f"  files   : {len(files)}  ({total / 1e9:.2f} GB total)")
    for f in files:
        print(f"            - {f.get('key')}  {(f.get('size') or 0) / 1e9:.2f} GB")
    if list_only:
        return

    out = DATA / "improve"
    for f in files:
        key = f.get("key")
        link = (f.get("links") or {}).get("self")
        if not key or not link:
            continue
        checksum = (f.get("checksum") or "")
        md5 = checksum.split(":", 1)[1] if checksum.startswith("md5:") else None
        download(link, out / key, md5, f.get("size"))

    (DATA / "VERSIONS.txt").open("a").write(
        f"improve_zenodo_record={ZENODO_RECORD} version={meta.get('version','?')} "
        f"published={meta.get('publication_date','?')}\n"
    )
    print(f"  -> {out}")

    archives = [p for p in out.iterdir() if p.suffix in {".gz", ".zip", ".tgz", ".tar"}]
    if archives:
        print("  NOTE: archives were downloaded but NOT extracted. Extract each into its own")
        print("        empty directory before use, e.g.")
        for p in archives[:3]:
            print(f"          mkdir -p {out / p.stem} && tar -xzf {p} -C {out / p.stem}")


def probe_drevalpy() -> None:
    print("\n=== DrEvalPy datasets ===")
    try:
        import drevalpy  # noqa: F401
    except ImportError:
        print("  drevalpy not installed -- run 00_setup_env.sh first")
        return
    r = subprocess.run([sys.executable, "-m", "drevalpy.utils", "--help"],
                       capture_output=True, text=True)
    out = (r.stdout or "") + (r.stderr or "")
    if "dataset_name" not in out:
        r = subprocess.run(["drevalpy", "--help"], capture_output=True, text=True)
        out = (r.stdout or "") + (r.stderr or "")
    for line in out.splitlines():
        if "dataset_name" in line or "TOYv" in line or "GDSC" in line or "CTRP" in line:
            print("  " + line.strip())
    print("  DrEvalPy downloads a dataset on first use into its own data directory;")
    print("  02_baselines.sh points that at $DRP_ROOT/data/drevalpy.")


MANUAL = f"""
=== Manual downloads (portal paths change per release -- do not script them blindly) ===

1. DepMap omics  ->  {DATA / 'depmap'}
   https://depmap.org/portal/data_page/?tab=allData
   Take from ONE release and write that release name into data/VERSIONS.txt:
     - OmicsExpressionProteinCodingGenesTPMLogp1.csv   (the main feature set)
     - OmicsSomaticMutationsMatrixHotspot.csv          (ablation)
     - OmicsCNGene.csv                                 (ablation)
     - CRISPRGeneEffect.csv                            (ablation)
     - Model.csv                                       (cell line -> tissue/OncotreeLineage)
   Release cadence is roughly twice a year; check the forum announcements:
   https://forum.depmap.org/t/depmap-quarterly-release-notes/3560

2. PRISM Repurposing  ->  {DATA / 'raw'}/prism
   Same DepMap data page, "PRISM Repurposing Public" dataset.
   This is what makes the LDO (unseen drug) experiment possible -- thousands of
   compounds instead of the few hundred in GDSC/CTRP. Do not skip it.

3. GDSC bulk tables  ->  {DATA / 'raw'}/gdsc
   https://www.cancerrxgene.org/downloads/bulk_download
     - GDSC1_fitted_dose_response_*.xlsx
     - GDSC2_fitted_dose_response_*.xlsx
     - screened_compounds_rel_*.csv   (drug -> PubChem CID, for SMILES lookup)
   Only needed if you want to re-derive labels yourself; the Zenodo archive
   above already contains harmonised GDSC1/GDSC2.

4. SMILES for compounds without one
   Map drug -> PubChem CID (GDSC screened_compounds table carries CIDs), then
   fetch canonical SMILES from PubChem PUG-REST and standardise with the ChEMBL
   Structure Pipeline. Keep the mapping table under data/processed/.

REMINDER: labels. Use AUC/AAC as the primary target. GDSC ln(IC50) is frequently
extrapolated beyond the tested concentration range, which breaks comparability
across platforms; keep IC50 as a secondary head only.
"""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true", help="show Zenodo contents only")
    ap.add_argument("--skip-zenodo", action="store_true")
    args = ap.parse_args()

    for sub in ("raw", "improve", "depmap", "processed", "drevalpy"):
        (DATA / sub).mkdir(parents=True, exist_ok=True)

    if not args.skip_zenodo:
        fetch_zenodo(args.list)
    probe_drevalpy()
    print(MANUAL)
    print(f"VERSIONS log: {DATA / 'VERSIONS.txt'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
