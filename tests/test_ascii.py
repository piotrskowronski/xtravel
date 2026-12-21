"""Markdown files and source code of the repository are plain ASCII (user rule, see CLAUDE.md)."""
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEXT = (".md", ".py", ".h", ".c", ".sh", ".toml", ".txt", ".patch", ".f90", ".cfg", ".yml", ".yaml")


def test_tracked_text_files_are_ascii():
    files = subprocess.run(["git", "-C", str(ROOT), "ls-files"], capture_output=True, text=True,
                           check=True).stdout.split()
    bad = []
    for f in files:
        if f.endswith(TEXT) or f in ("LICENSE", "CLAUDE.md"):
            data = (ROOT / f).read_bytes()
            for n, line in enumerate(data.split(b"\n"), 1):
                if any(b > 127 for b in line):
                    bad.append(f"{f}:{n}")
    assert not bad, "non-ASCII characters in: " + ", ".join(bad[:20])
