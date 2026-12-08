// qa/main_tests.cpp
// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "TestRunner.h"

/// \brief Entry point for the MPM-Geomechanics unit test runner.
int main() {
    return mpm_test::runAll();
}