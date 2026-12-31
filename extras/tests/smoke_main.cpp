// Keep the recorded tests untouched. Run their 21 panel checks on one
// allowed CPU, even inside a container where logical CPU 0 is unavailable.
#define main original_test_entry
#include "source/c3/r2_unit_tests.cpp"
#undef main

int main() {
    try {
        cpu_set_t mask;
        CPU_ZERO(&mask);
        require(sched_getaffinity(0, sizeof(mask), &mask) == 0 &&
                CPU_COUNT(&mask) == 1, "single CPU required");
        omp_set_dynamic(0);
        omp_set_num_threads(1);
        omp_set_max_active_levels(1);
        backend_mode();
        Flint fl(flint_path);
        panel_tests(fl);
        require(passed == 21, "incomplete order-128 suite");
        std::cout << "TOTAL_PASS " << passed << std::endl;
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "FAIL after " << passed << " tests: " << error.what() << '\n';
        return 1;
    }
}
