"""Step 0 - download public data into data/raw/<cohort>/.

Usage:
    python scripts/00_download.py                       # discovery + Hugo + Riaz
    python scripts/00_download.py --cohorts sade_feldman
    python scripts/00_download.py --cohorts gide liu    # optional, larger

GEO supplementary folders are listed and every file in them is fetched,
so we never depend on hard-coded file names. Files already present with
the same size are skipped, so the script is safe to re-run.
"""
from __future__ import annotations

import argparse
import re
import shutil
import sys
import urllib.request
from pathlib import Path

from common import get_logger, load_config

log = get_logger("00_download")
DEFAULT = ["sade_feldman", "hugo", "riaz"]


def _remote_size(url: str) -> int | None:
    try:
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=60) as r:
            return int(r.headers.get("Content-Length", 0)) or None
    except Exception:
        return None


def fetch(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    size = _remote_size(url)
    if dest.exists() and size and dest.stat().st_size == size:
        log.info("skip (already complete): %s", dest.name)
        return
    log.info("downloading %s (%s MB)", dest.name, f"{size/1e6:.1f}" if size else "?")
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url, timeout=300) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh, length=1 << 20)
    tmp.replace(dest)


def geo_suppl_files(suppl_url: str) -> list[str]:
    """Parse the HTML index of a GEO suppl/ folder and return file URLs."""
    with urllib.request.urlopen(suppl_url, timeout=60) as r:
        html = r.read().decode("utf-8", "replace")
    names = sorted(set(re.findall(r'href="([^"?/][^"]*\.(?:gz|txt|csv|tsv|xlsx|xls|tar))"', html)))
    return [suppl_url + n for n in names]


def main() -> int:
    cfg = load_config()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cohorts", nargs="+", default=DEFAULT, choices=list(cfg["cohorts"]))
    args = ap.parse_args()

    failed = []
    for name in args.cohorts:
        c = cfg["cohorts"][name]
        out = cfg["paths"]["raw"] / name
        try:
            if "suppl_url" in c:
                urls = geo_suppl_files(c["suppl_url"])
                if not urls:
                    raise RuntimeError("no files found in " + c["suppl_url"])
                for u in urls:
                    fetch(u, out / u.rsplit("/", 1)[-1])
            elif name == "liu":
                fetch(c["url"], out / c["url"].rsplit("/", 1)[-1])
            elif name == "gide":
                log.warning("Gide: download the processed matrix manually from %s "
                            "into %s (raw FASTQ handled in step 5).", c["zenodo_record"], out)
                out.mkdir(parents=True, exist_ok=True)
            log.info("%s: done -> %s", name, out)
        except Exception as e:  # keep going so one cohort can't block the rest
            log.error("%s: FAILED (%s)", name, e)
            failed.append(name)

    if failed:
        log.error("failed cohorts: %s", ", ".join(failed))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
