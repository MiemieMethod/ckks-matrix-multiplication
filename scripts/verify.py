"""Verify all files declared in the release manifest using the standard library."""

from hashlib import sha256
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def verify():
    entries = (ROOT / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    seen = set()
    for entry in entries:
        expected, name = entry.split("  ", 1)
        f = ROOT / name
        if (
            not re.fullmatch("[0-9a-f]{64}", expected)
            or name in seen
            or not f.is_file()
            or f.is_symlink()
            or not f.resolve().is_relative_to(ROOT)
            or name == "SHA256SUMS"
        ):
            raise ValueError("Missing, invalid or repeated entry: " + name)
        if sha256(f.read_bytes()).hexdigest() != expected:
            raise ValueError("Content changed: " + name)
        seen.add(name)
    if (
        not {"README.md", "LICENSE", "Makefile", "data/primary/plan.json", "scripts/rebuild.py"}
        <= seen
    ):
        raise ValueError("Missing required manifest entries")
    print(f"SHA256SUMS   {len(seen)} files verified")


if __name__ == "__main__":
    verify()
