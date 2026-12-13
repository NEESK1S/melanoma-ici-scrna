"""Verify revision 4 inputs and fetch missing public files with curl. Use --check offline."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "scripts/bulk_validation_extensions/sources.json"
GIDE = "data/raw/gide/cancercell_normalized_counts_genenames.txt"
USER_AGENT = ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
              "(KHTML, like Gecko) Chrome/131.0.0.0 Safari/537.36")
TPM = "GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz"
SINGLE_CELL = {
    "path": "data/raw/sade_feldman/" + TPM,
    "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120575/suppl/" + TPM,
    "bytes": 126721504,
    "sha256": "43fa3d50acd151be89aa8e94ac83cc730dbbf7623473339c5534b77c16d48e3f",
}


def verify(stream, size, record):
    if size != record["bytes"] or hashlib.file_digest(stream, "sha256").hexdigest() != record["sha256"]:
        raise ValueError(f"Size or SHA-256 mismatch for {record['path']}. Check the source before replacing it.")


def prepare(record, check):
    path = ROOT / record["path"]
    if check or path.exists():
        with path.open("rb") as stream:
            verify(stream, path.stat().st_size, record)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
            pending = Path(tmp) / path.name
            args = ["curl", "-q", "--fail", "--location", "--proto", "=https",
                    "--proto-redir", "=https", "--retry", "2", "--show-error", "--silent"]
            if path.parent.name == "gide":
                args += ["--user-agent", USER_AGENT]
            print(f"Fetching {record['path']}", flush=True)
            subprocess.run([*args, "--output", str(pending), record["url"]], check=True)
            with pending.open("rb") as stream:
                verify(stream, pending.stat().st_size, record)
            os.link(pending, path)  # Publish only verified data, never replace a cached file.
    print(f"Verified {record['path']}")


def prepare_gide_archive(record, check):
    """Step 6 reads normalized_counts_genenames.txt from a Gide_Quek*.zip archive."""
    counts = ROOT / record["path"]
    archives = sorted(counts.parent.glob("Gide_Quek*.zip"))
    if not archives:
        if check:
            raise FileNotFoundError("Missing data/raw/gide/Gide_Quek*.zip")
        target = counts.parent / "Gide_Quek_verification.zip"
        with tempfile.TemporaryDirectory(dir=counts.parent) as tmp:
            pending = Path(tmp) / target.name
            with zipfile.ZipFile(pending, "w") as archive:
                archive.write(counts, counts.name)
            os.link(pending, target)
        archives = [target]
    for path in archives:
        with zipfile.ZipFile(path) as archive:
            matches = [m for m in archive.infolist() if m.filename.endswith("normalized_counts_genenames.txt")]
            if len(matches) != 1:
                raise ValueError(f"Expected one Gide expression matrix in {path}")
            with archive.open(matches[0]) as stream:
                verify(stream, matches[0].file_size, record)
        print(f"Verified {path.name} expression matrix")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify only, without downloads or writes")
    args = parser.parse_args()
    records = json.loads(MANIFEST.read_text(encoding="utf-8"))
    by_path = {r["path"]: r for r in records}
    if len(records) != 9 or len(by_path) != 9 or GIDE not in by_path:
        raise ValueError("Expected nine distinct bulk inputs including the Gide counts")
    for record in records + [SINGLE_CELL]:
        prepare(record, args.check)
    prepare_gide_archive(by_path[GIDE], args.check)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError, zipfile.BadZipFile) as error:
        raise SystemExit(f"Input preparation failed: {error}") from error
