"""SHA-256 and size of every downloaded ATLAS file, as a manifest.

Local only: it opens the files under data/09-arxiv-closure/atlas/*/raw/ and writes
atlas_download_manifest.json beside them. It reads the bytes and never executes
anything in them, and it makes no network request.

Run it after the download step, before extract_frames.py, so that what was extracted
can be traced to the exact bytes that arrived.

  .venvs/ensembits-eval/bin/python -I .../atlas_prep/hash_downloads.py
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[3]
ATLAS = PROJECT / "data" / "09-arxiv-closure" / "atlas"
OUT = ATLAS / "atlas_download_manifest.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    rows, total = [], 0
    for chain_dir in sorted(p for p in ATLAS.glob("*") if (p / "raw").is_dir()):
        for path in sorted(p for p in (chain_dir / "raw").rglob("*") if p.is_file()):
            size = path.stat().st_size
            total += size
            rows.append({"chain": chain_dir.name,
                         "path": str(path.relative_to(ATLAS)),
                         "bytes": size, "sha256": sha256(path)})
            print(f"  {rows[-1]['path']}  {size / 1e6:9.2f} MB  {rows[-1]['sha256'][:16]}...")
    if not rows:
        print(f"no files under {ATLAS}/*/raw/ -- nothing has been downloaded yet")
    payload = {"files": rows, "file_count": len(rows), "total_bytes": total,
               "total_gb": round(total / 1e9, 3),
               "chains": sorted({row["chain"] for row in rows})}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, indent=1))
    print(f"{len(rows)} files, {total / 1e9:.3f} GB in all -> {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
