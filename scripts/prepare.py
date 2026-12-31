"""Reconstruct the exact per-target include trees without repeated headers."""

import json
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
TREE = BASE / "build/tree/source"


def main():
    files = json.loads((BASE / "scripts/sources.json").read_text(encoding="utf8"))
    for relative, public in files.items():
        src, dst = BASE / public, TREE / relative
        if (
            not src.resolve().is_relative_to(BASE)
            or not dst.resolve().is_relative_to(TREE.resolve())
            or not TREE.resolve().is_relative_to(BASE)
            or src.suffix not in {".hpp", ".cpp"}
            or src.suffix != dst.suffix
        ):
            raise ValueError(f"invalid source mapping {relative}")
        blob = src.read_bytes()
        if dst.exists() and dst.read_bytes() == blob:
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(blob)
    print(f"Prepared {len(files)} compiler inputs from {len(set(files.values()))} unique files")


if __name__ == "__main__":
    main()
