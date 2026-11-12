"""Retrieve the six published Gide Kallisto archives, validating Zenodo checksums."""
import hashlib
import json
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from common import load_config


def main():
    root = load_config()["paths"]["raw"] / "gide"
    record = json.loads((root / "zenodo_record_6968597.json").read_text())

    def download(f):
        dest = root / f["key"]
        def valid():
            return dest.exists() and dest.stat().st_size == f["size"] and hashlib.md5(dest.read_bytes()).hexdigest() == f["checksum"].split(":")[1]
        if not valid():
            for attempt in range(3):
                tmp = dest.with_suffix(".zip.part")
                try:
                    print("Downloading", f["key"], flush=True)
                    with urllib.request.urlopen(f["links"]["self"], timeout=120) as r, tmp.open("wb") as out:
                        for block in iter(lambda:r.read(1 << 20), b""):
                            out.write(block)
                    tmp.replace(dest)
                    if not valid():
                        raise ValueError("Zenodo size/checksum mismatch")
                    break
                except Exception:
                    if attempt == 2:
                        raise
                    time.sleep(2)
        print("Verified", f["key"], flush=True)
        return {"file": f["key"], "url": f["links"]["self"], "bytes": f["size"], "md5": f["checksum"], "sha256": hashlib.sha256(dest.read_bytes()).hexdigest()}

    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(download, sorted(record["files"], key=lambda f:f["key"])))
    (root / "archive_manifest.json").write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
