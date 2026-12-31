"""Single-threaded execution environment for the pinned Linux x86-64 workers."""

import hashlib
import os
from pathlib import Path
import platform
import sys

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = {
    "libflint-6839011d.so.24.0.0": "871a4132fd1e9f3638391b2208e07088f8e3e72a10e41d45f58b150a60c2a1a9",
    "libgmp-e0c82b6b.so.10.5.0": "33d24e675b10f8b1ab93a8ad3fa2ed5012e1b0d89dcdb97273877c6c6b9450d8",
    "libmpfr-be332c05.so.6.2.2": "c4dfcfc7c5c7ab71d427e15f2f9fae4ace88592a81d4596a918dcc02eadfc6e3",
}


def environment():
    if not sys.platform.startswith("linux") or platform.machine() != "x86_64":
        raise SystemExit(
            "Native workers require Linux x86-64. Use scripts/rebuild.py for portable analysis."
        )
    flint = next(iter(EXPECTED))
    path = Path(
        os.environ.get("R2_FLINT") or ROOT / ".deps" / "python_flint.libs" / flint
    ).resolve()
    if path.name != flint:
        raise SystemExit(f"Expected {flint}. See docs/build.md.")
    for name, sig in EXPECTED.items():
        f = path.parent / name
        if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest() != sig:
            raise SystemExit(f"Required dependency missing or changed: {name}. See docs/build.md.")
    env = os.environ.copy()
    env.update(
        {
            "LC_ALL": "C",
            "R2_FLINT": str(path),
            "OMP_DYNAMIC": "false",
            **{
                key: "1"
                for key in (
                    "BLIS_NUM_THREADS",
                    "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS",
                    "OMP_NUM_THREADS",
                    "OMP_THREAD_LIMIT",
                    "OPENBLAS_NUM_THREADS",
                )
            },
        }
    )
    return env


def available_cpu(wanted=None):
    ids = sorted(os.sched_getaffinity(0))
    cpu = (2 if 2 in ids else ids[0]) if wanted is None else wanted
    if cpu not in ids:
        raise SystemExit(f"CPU {cpu} is outside the allowed affinity set.")
    return cpu
