// Checks isFiniteValue (src/utils/finite.cpp) under the production compiler flags:
// `make check-finite`. Inputs are parsed at run time so the compiler cannot fold them.
#include <cstdio>
#include <string>

#include "utils/finite.hpp"

static int n_fail = 0;

static void check(double x, bool expected, const char* text, const char* path) {
    const bool ok = isFiniteValue(x) == expected;
    if (!ok) ++n_fail;
    std::printf("%s  %-6s via %-6s -> %s\n", ok ? "PASS" : "FAIL", text, path,
                expected ? "finite" : "not finite");
}

int main() {
    struct Case { const char* text; bool finite; };

    // Parameter CSV cells are read with std::stod
    const Case doubles[] = {{"nan", false}, {"-nan", false}, {"inf", false}, {"-inf", false},
                            {"0", true}, {"-0.035", true}, {"0.035", true}, {"-9999", true},
                            {"1e308", true}};
    for (const Case& c : doubles) check(std::stod(c.text), c.finite, c.text, "double");

    // Supply values are float and widened to double
    const Case floats[] = {{"nan", false}, {"-nan", false}, {"inf", false}, {"-inf", false},
                           {"0", true}, {"-1", true}, {"0.005", true}, {"3e38", true}};
    for (const Case& c : floats) check(static_cast<double>(std::stof(c.text)), c.finite, c.text, "float");

    std::printf("%s: %d failure(s)\n", n_fail ? "FAILED" : "OK", n_fail);
    return n_fail ? 1 : 0;
}
