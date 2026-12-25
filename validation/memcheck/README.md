# Memory and undefined-behaviour check of the C++ core

`memcheck_capi.cpp` calls the model entry points of the C API (`core/include/survcore/survcore.h`) on random
data of many sizes (ties, delayed entry, strata, clusters, interval-censored times, every baseline
and family, invalid input). `memcheck_support.cpp` does the same for the summary entry points of `core/src/capi_support.cpp`
(distributions, quantiles, intervals, frailty, adjusted risks, Turnbull summaries, prediction
measures, tests of proportional hazards, time-varying effects, data expansions); build it with the
same commands, replacing the file name. Both need only a C++17 compiler; R is not involved. From the root of the repository
(in the public copy, `python/core_vendor` takes the place of `core`), on Linux or macOS:

```sh
# AddressSanitizer + UndefinedBehaviorSanitizer (any report stops the run)
g++ -std=c++17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined \
    -fno-sanitize-recover=undefined -Icore/include validation/memcheck/memcheck_capi.cpp \
    core/src/*.cpp -o memcheck && ./memcheck

# UndefinedBehaviorSanitizer with clang, trap mode (no sanitizer runtime needed)
clang++ -std=c++17 -O1 -g -fsanitize=undefined -fsanitize-trap=undefined -Icore/include \
    validation/memcheck/memcheck_capi.cpp core/src/*.cpp -o memcheck_ub && ./memcheck_ub

# valgrind (fewer repetitions, it is slow)
g++ -std=c++17 -O2 -g -DREPS=9 -Icore/include validation/memcheck/memcheck_capi.cpp \
    core/src/*.cpp -o memcheck_vg
valgrind --error-exitcode=9 --leak-check=full --track-origins=yes ./memcheck_vg
```

`memcheck_capi` takes minutes to hours in one process. Its parts can run as separate processes: `./memcheck k` runs only repetition
`k` (0 to 35), `./memcheck fixed` only the invalid input and the random forests, for example

```sh
{ echo fixed; seq 0 35; } | xargs -P "$(nproc)" -I{} ./memcheck {}
```

The exit status is 1 if an invalid input was accepted.

A clean run prints the number of calls and `invalid inputs refused 1194 of 1194` (`memcheck_capi`) or `113 of 113` (`memcheck_support`), with no sanitizer
report and, for valgrind, `ERROR SUMMARY: 0 errors` and no leaks. Non-zero return codes in the
count are expected: they are invalid combinations (for example an AFT form of a family that has
none) refused by the core. Last run (2026-12-22, gcc, ASan + UBSan):
`memcheck_capi.cpp`, its 36 repetitions as separate processes with one seed each, and `memcheck_support.cpp` (10398 calls): no
report. Last run under clang UBSan and valgrind: 2026-11-23, no report. The workflow `.github/workflows/memcheck.yaml`
runs the same checks on every push.
