#!/usr/bin/env python3
"""Create a deterministic minimal arXiv source archive from the compiled manuscript.

The archive contains only the files needed by arXiv's LaTeX/BibTeX build:
main.tex, refs.bib, main.bbl, sections/*.tex, tables/*.tex, and figs/*.pdf.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def collect(src: Path) -> list[Path]:
    files = [src / "main.tex", src / "refs.bib", src / "main.bbl"]
    files += sorted((src / "sections").glob("*.tex"))
    files += sorted((src / "tables").glob("*.tex"))
    files += sorted((src / "figs").glob("*.pdf"))
    missing = [str(p.relative_to(ROOT)) for p in files if not p.is_file()]
    if missing:
        raise SystemExit("missing arXiv inputs: " + ", ".join(missing))
    return files


def add_bytes(tf: tarfile.TarFile, arcname: str, data: bytes) -> None:
    info = tarfile.TarInfo(arcname)
    info.size = len(data)
    info.mtime = 0
    info.mode = 0o644
    info.uid = 0
    info.gid = 0
    info.uname = ""
    info.gname = ""
    tf.addfile(info, io.BytesIO(data))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "dist" / "arxiv_source.tar.gz")
    args = parser.parse_args()
    src = HERE
    files = collect(src)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=9, mtime=0) as gz:
            with tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as tf:
                for path in files:
                    arcname = path.relative_to(src).as_posix()
                    add_bytes(tf, arcname, path.read_bytes())
    digest = hashlib.sha256(args.out.read_bytes()).hexdigest()
    print(json.dumps({
        "archive": str(args.out),
        "bytes": args.out.stat().st_size,
        "sha256": digest,
        "file_count": len(files),
        "files": [p.relative_to(src).as_posix() for p in files],
    }, indent=2))


if __name__ == "__main__":
    main()
