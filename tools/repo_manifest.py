"""Manifest of a lattice repository (relative path, size, SHA-256), to compare two copies of the
same cloud folder on different machines.

usage: python3 tools/repo_manifest.py write <folder> <manifest.tsv>
       python3 tools/repo_manifest.py compare <folder> <manifest.tsv>   (or two manifests)
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path


def manifest(folder: Path) -> dict[str, tuple[int, str]]:
    out = {}
    for f in sorted(folder.rglob("*")):
        if f.is_file():
            h = hashlib.sha256(f.read_bytes()).hexdigest()
            out[f.relative_to(folder).as_posix()] = (f.stat().st_size, h)
    return out


def read(path: Path) -> dict[str, tuple[int, str]]:
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        rel, size, h = line.split("\t")
        out[rel] = (int(size), h)
    return out


def load(arg: str):
    p = Path(arg)
    return manifest(p) if p.is_dir() else read(p)


def main(argv):
    if len(argv) == 4 and argv[1] == "write":
        m = manifest(Path(argv[2]))
        lines = [f"# {argv[2]}: {len(m)} files (path, size, sha256)"]
        lines += [f"{k}\t{s}\t{h}" for k, (s, h) in m.items()]
        Path(argv[3]).write_text("\n".join(lines) + "\n")
        print(len(m), "files")
        return 0
    if len(argv) == 4 and argv[1] == "compare":
        a, b = load(argv[2]), load(argv[3])
        only_a = sorted(set(a) - set(b))
        only_b = sorted(set(b) - set(a))
        diff = sorted(k for k in set(a) & set(b) if a[k] != b[k])
        print(f"{len(a)} vs {len(b)} files; only first {len(only_a)}, only second {len(only_b)}, "
              f"different content {len(diff)}")
        for tag, lst in (("only first", only_a), ("only second", only_b), ("differ", diff)):
            for k in lst:
                print(f"  {tag}: {k}")
        return 0 if not (only_a or only_b or diff) else 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
