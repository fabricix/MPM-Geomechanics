// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef TESTRUNNER_H_
#define TESTRUNNER_H_

#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

/// \namespace mpm_test
/// \brief Lightweight C++17 unit testing framework for MPM-Geomechanics.
///
/// Provides zero-dependency test registration and floating-point assertions
/// tailored for numerical verification. See \ref unit_testing_guide for usage.
namespace mpm_test {

/// \struct TestCase
/// \brief Stores metadata and the executable callable for a single unit test.
struct TestCase {
    std::string suite;         ///< Name of the test suite
    std::string name;          ///< Name of the individual test case
    std::function<void()> fn;  ///< Test function body
};

/// \brief Returns the global registry of all registered test cases.
/// \return Reference to the static vector of TestCase objects.
inline std::vector<TestCase>& registry() {
    static std::vector<TestCase> tests;
    return tests;
}

/// \struct Registrar
/// \brief Helper struct that registers a test case automatically before main().
struct Registrar {
    /// \brief Registers a test function into the global registry.
    /// \param[in] suite Test suite identifier.
    /// \param[in] name Test case identifier.
    /// \param[in] fn Callable test body.
    Registrar(const std::string& suite, const std::string& name, std::function<void()> fn) {
        registry().push_back({suite, name, std::move(fn)});
    }
};

/// \brief Throws a formatted std::runtime_error when an assertion fails.
/// \param[in] msg Description of the assertion failure.
/// \param[in] file Source file name where the failure occurred.
/// \param[in] line Line number where the failure occurred.
inline void fail(const std::string& msg, const char* file, int line) {
    std::ostringstream oss;
    oss << file << ":" << line << " -> " << msg;
    throw std::runtime_error(oss.str());
}

/// \brief Verifies that two floating-point values are equal within an absolute tolerance.
///
/// Checks \f$|a - b| \le \text{tol}\f$ and rejects \c NaN results.
/// \param[in] actual Computed value.
/// \param[in] expected Reference analytical value.
/// \param[in] tol Maximum allowed absolute error.
/// \param[in] exprA Stringified expression for the actual value.
/// \param[in] exprE Stringified expression for the expected value.
/// \param[in] file Source file name.
/// \param[in] line Line number.
inline void expectNear(double actual, double expected, double tol,
                       const char* exprA, const char* exprE, const char* file, int line) {
    if (std::isnan(actual) || std::abs(actual - expected) > tol) {
        std::ostringstream oss;
        oss << "Expected |" << exprA << " - " << exprE << "| <= " << tol
            << " (actual: " << std::scientific << actual << ", expected: " << expected << ")";
        fail(oss.str(), file, line);
    }
}

/// \brief Verifies that a boolean condition evaluates to true.
/// \param[in] cond Boolean expression result.
/// \param[in] expr Stringified boolean expression.
/// \param[in] file Source file name.
/// \param[in] line Line number.
inline void expectTrue(bool cond, const char* expr, const char* file, int line) {
    if (!cond) {
        fail(std::string("Condition failed: ") + expr, file, line);
    }
}

/// \brief Executes all registered unit tests and prints a formatted summary.
/// \return \c 0 if all tests pass, \c 1 if at least one test fails.
inline int runAll() {
    int passed = 0;
    int failed = 0;

    std::cout << "\n[Test Suite]\n";
    for (const auto& t : registry()) {
        try {
            t.fn();
            ++passed;
            std::cout << "  [ PASS ] " << t.suite << "." << t.name << "\n";
        } catch (const std::exception& e) {
            ++failed;
            std::cout << "  [ FAIL ] " << t.suite << "." << t.name << "\n"
                      << "           " << e.what() << "\n";
        }
    }

    std::cout << "\n[Summary]\n"
              << "    Passed : " << passed << "\n"
              << "    Failed : " << failed << "\n"
              << "     Total : " << (passed + failed) << "\n\n";

    return (failed == 0) ? 0 : 1;
}

} // namespace mpm_test

/// \def TEST_CASE(suite, name)
/// \brief Defines and auto-registers a unit test function.
#define TEST_CASE(suite, name) \
    static void suite##_##name(); \
    static mpm_test::Registrar reg_##suite##_##name(#suite, #name, suite##_##name); \
    static void suite##_##name()

/// \def EXPECT_TRUE(cond)
/// \brief Asserts that \p cond evaluates to \c true.
#define EXPECT_TRUE(cond) \
    mpm_test::expectTrue(static_cast<bool>(cond), #cond, __FILE__, __LINE__)

/// \def EXPECT_EQ(a, b)
/// \brief Asserts exact equality \f$a == b\f$.
#define EXPECT_EQ(a, b) \
    mpm_test::expectTrue((a) == (b), #a " == " #b, __FILE__, __LINE__)

/// \def EXPECT_NEAR(actual, expected, tol)
/// \brief Asserts floating-point proximity \f$|\text{actual} - \text{expected}| \le \text{tol}\f$.
#define EXPECT_NEAR(actual, expected, tol) \
    mpm_test::expectNear((actual), (expected), (tol), #actual, #expected, __FILE__, __LINE__)

#endif /* TESTRUNNER_H_ */