#pragma once

/**
 * @brief True unless x is NaN or +-inf.
 *
 * Tests the exponent bits instead of calling std::isfinite. The production flags (-ffast-math;
 * -fp-model fast=2 on Intel) may let the compiler assume that no value is NaN or inf and fold
 * std::isnan and std::isinf to false. Defined out of line, in its own file, so that assumption
 * cannot be applied to the test at the call site. `make check-finite` tests it under those flags.
 */
bool isFiniteValue(double x);
