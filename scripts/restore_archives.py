#!/usr/bin/env python3
"""Reconstruct byte-identical analysis ZIPs from committed archive parts."""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "original_archives"

def verify(path, size, digest):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    if path.stat().st_size != size or h.hexdigest() != digest:
        raise ValueError(f"Integrity check failed: {path}")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=ROOT / "restored_archives")
    p.add_argument("--extract", action="store_true", help="Extract each verified ZIP into its own directory")
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((SOURCE / "manifest.json").read_text())
    for a in manifest:
        target = args.output / a["filename"]
        temporary = target.with_suffix(".zip.tmp")
        parts = a["parts"] or [{"path": a["filename"], "size": a["size"], "sha256": a["sha256"]}]
        try:
            with temporary.open("wb") as out:
                for part in parts:
                    src = SOURCE / part["path"]
                    verify(src, part["size"], part["sha256"])
                    with src.open("rb") as f:
                        for block in iter(lambda: f.read(1024 * 1024), b""):
                            out.write(block)
            verify(temporary, a["size"], a["sha256"])
            with zipfile.ZipFile(temporary) as z:
                bad = z.testzip()
                if bad is not None:
                    raise ValueError(f"Corrupt ZIP member: {bad}")
            temporary.replace(target)
        finally:
            temporary.unlink(missing_ok=True)
        print(f"Verified {target} ({a['size']} bytes)")
        if args.extract:
            dest = args.output / target.stem
            dest.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(target) as z:
                for member in z.infolist():
                    if not (dest / member.filename).resolve().is_relative_to(dest.resolve()):
                        raise ValueError(f"Unsafe ZIP member: {member.filename}")
                z.extractall(dest)
if __name__ == "__main__":
    main()
