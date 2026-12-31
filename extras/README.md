# Additional correctness tests

[The original C++ test suite](tests/r2_unit_tests.cpp) contains an order-128 panel suite. [The smoke entry point](tests/smoke_main.cpp) calls exactly those 21 cases on a single permitted CPU. It checks the proposed layouts and baseline implementations, including real and complex data.

From the repository root, follow the [build guide](../docs/build.md) and run `make smoke`. A successful run prints one pass message per case followed by `TOTAL_PASS 21`. The larger optional test binary can be compiled with `make unit`. Its original entry point expects permission to pin CPU 0. Only the 21 panel checks are used as the release smoke test.

The native tests are optional for offline table generation.
