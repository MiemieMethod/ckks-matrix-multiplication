# Build and reproduction guide

## Two ways to use the repository

1. **Check the recorded measurements.** From the repository root, run `python3 -B scripts/rebuild.py` using Python 3.11 or 3.12. The offline analysis checks integrity, numerical gates, pair identities and derived tables. It writes to `build/replay/`. No native code runs.
2. **Exercise the implementation.** Use the Linux instructions below for the 21-case smoke test. The full primary schedule is an optional, much longer operation.

## Dependencies

The recorded environment used a 64-bit Ubuntu 24.04.5 LTS guest under WSL2, Linux 5.15.167.4, GCC 13.3.0 and CPython 3.12.3. Native builds require a Linux x86-64 CPU, a C++17 compiler with OpenMP, GNU Make, GNU core utilities, `taskset`, OpenSSL development headers, GMP and MPFR. The C++ implementation loads a particular FLINT build at runtime.

On Ubuntu 24.04, with ordinary package installation privileges, install the development packages. Keep the remaining steps inside the checkout.

```sh
sudo apt-get update
sudo apt-get install build-essential libssl-dev libgmp-dev libmpfr-dev python3 python3-venv util-linux
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install --target .deps --only-binary=:all: --no-deps --require-hashes -r requirements-linux.txt
make smoke
make -j4 all
```

The first command that uses pip downloads the pinned wheel. The command uses its native shared libraries. The offline analysis has no pip requirements. Use a clean destination for the wheel. A different wheel, even one with the same version, can carry a different shared library.

- [python-flint 0.9.0](https://pypi.org/project/python-flint/0.9.0/) supplies [FLINT 3.6.0](https://flintlib.org/), with bundled [GMP 6.3.0](https://gmplib.org/) and [MPFR 4.2.2](https://www.mpfr.org/). The CPython 3.10 stable-ABI manylinux2014 wheel is usable with CPython 3.11 and 3.12. The [requirements file](../requirements-linux.txt) pins its SHA-256.
- The [runtime check](../scripts/runtime.py) verifies all three shared-library hashes. An existing compatible installation may be selected with `R2_FLINT` pointing to the exact FLINT library file alongside its two companion libraries.
- Chain workers also use system GMP 6.3.0 and MPFR 4.2.1. The compiler must find their headers. Set `CHAIN_CPPFLAGS` to additional include flags when the development headers are outside the compiler search path.
- [OpenSSL](https://openssl-library.org/) supplies the digest functions used in the instrumentation. These dependencies and the operating system have their own licenses. This repository contains no dependency binaries or vendored library source.

## Build targets

| Command | Effect |
| --- | --- |
| `make verify` | Check the release manifest |
| `make tables` | Recompute the full analysis offline |
| `make theory` | Run the exact slot and fixed-width allocation checks |
| `make smoke` | Build and run the order-128 correctness suite on one CPU |
| `make -j4 primary` | Compile five executables for the 20-block schedule |
| `make -j4 supplementary` | Compile the separate alignment and coefficient-packing workers |
| `make -j4 all` | Compile the primary, supplementary and smoke-test targets |
| `make check` | Verify, replay and run the native smoke test |

The smoke test calls the same 21 panel cases as the order-128 section of the original test binary. The [entry point](../extras/tests/smoke_main.cpp) accepts a single CPU from the current affinity set, including containers without CPU 0. On the reference workstation compilation plus the test took about two minutes. Slower machines may take longer. No benchmark samples are added.

The [Makefile](../Makefile) uses `-std=c++17 -O3 -march=native -fopenmp -fno-fast-math -fno-unsafe-math-optimizations -Wall -Wextra`. [prepare.py](../scripts/prepare.py) restores the per-target include paths from [sources.json](../scripts/sources.json). This leaves one tracked copy of each distinct C++ input. The mapping has 118 compiler input paths and 54 distinct file contents, including the original unit test. The separate test entry point lives in `extras/tests/`.

The original executable hashes in the plans identify a particular compiler, machine and library environment. Rebuild on the CPU where the code will run. Changing CPU features or tools can change a binary hash. Use a fresh checkout when changing the compiler or flags.

## Optional new measurements

The default command only prints a schedule preview. It does not start a worker.

```sh
python3 -B scripts/run.py
python3 -B scripts/run.py --point c8 --block 0
```

To collect a fresh complete run after building the primary targets, use a new output name.

```sh
python3 -B scripts/run.py --execute --name local-20-blocks
```

The driver executes the ordered argument vectors in [plan.json](../data/primary/plan.json) serially, with one process, one warm-up and one timed request per job. Each process runs on logical CPU 2 if available, or the first permitted CPU. The `--cpu` option selects a permitted CPU explicitly. Library parallelism is limited to one thread.

The primary run lasted nearly 12 hours on the reference workstation. Check [per-cell memory measurements](../supplementary/resources/C3.csv) before starting. Per-process timeouts are part of the plan. If a slower computer requires a longer limit, use `--timeout-factor` and report the change. `--point` and `--block` select a subset and cannot reproduce the complete rankings. This driver covers the primary schedule only. The other plans document their independent experiments.

Fresh output goes into a new `build/runs/NAME/` directory with a configuration record, worker output, standard error, a per-request CSV and a local summary. Existing run names are refused. A failed check stops the run and leaves preceding files available for inspection. The driver checks entries, seeds, numerical thresholds and within-block input identity. It does not recreate the original host-side telemetry. The official tables always derive from the distributed records.

## Rebuild the supplement

The supplement is self-contained and uses a full TeX Live distribution with pdfLaTeX, TikZ, Latin Modern, microtype and the standard article packages. From the repository root, write intermediate files outside the tracked tree.

```sh
mkdir -p build/supplement
for pass in 1 2 3; do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error \
    -output-directory=build/supplement supplementary/resources/CKKS_Supplement.tex
done
```

The distributed PDF was produced with TeX Live 2024. PDF bytes can vary with font installation, engine version and metadata. For numerical comparison use the CSV and TeX rows under [tables](../tables/).
