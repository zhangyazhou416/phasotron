#pragma once
//
// Minimal check macros shared by the smoke tests until Catch2 is vendored in Phase 0.
//

#include <cstdio>

namespace testkit {

inline int failures = 0;

//! Announce a group of checks.
inline void section(const char* name) {
    std::printf("-- %s\n", name);
}

//! Print the verdict and return the process exit code.
inline int report(const char* name) {
    if (failures != 0) {
        std::fprintf(stderr, "%d check(s) failed\n", failures);
        return 1;
    }
    std::printf("%s passed\n", name);
    return 0;
}

} // namespace testkit

#define CHECK(...)                                                                       \
    do {                                                                                 \
        if (!(__VA_ARGS__)) {                                                            \
            std::fprintf(stderr, "CHECK failed at %s:%d: %s\n", __FILE__, __LINE__,       \
                         #__VA_ARGS__);                                                  \
            ++testkit::failures;                                                         \
        }                                                                                \
    } while (0)
