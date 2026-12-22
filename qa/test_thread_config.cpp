// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "Input.h"
#include "TestRunner.h"

namespace {

void setEnvVar(const std::string& name, const std::string& value) {
#if defined(_WIN32)
    _putenv_s(name.c_str(), value.c_str());
#else
    setenv(name.c_str(), value.c_str(), 1);
#endif
}

void unsetEnvVar(const std::string& name) {
#if defined(_WIN32)
    _putenv_s(name.c_str(), "");
#else
    unsetenv(name.c_str());
#endif
}

struct ScopedEnvVar {
    std::string name;
    bool hadValue = false;
    std::string oldValue;

    explicit ScopedEnvVar(const std::string& varName) : name(varName) {
        if (const char* current = std::getenv(name.c_str())) {
            hadValue = true;
            oldValue = current;
        }
    }

    ~ScopedEnvVar() {
        if (hadValue) {
            setEnvVar(name, oldValue);
        } else {
            unsetEnvVar(name);
        }
    }
};

struct ScopedThreadOverride {
    unsigned prev;
    ScopedThreadOverride() : prev(Input::getNumThreadsOverride()) {}
    ~ScopedThreadOverride() { Input::setNumThreadsOverride(prev); }
};

struct ScopedCerrCapture {
    std::ostringstream buffer;
    std::streambuf* prevBuf;

    ScopedCerrCapture() : prevBuf(std::cerr.rdbuf(buffer.rdbuf())) {}
    ~ScopedCerrCapture() { std::cerr.rdbuf(prevBuf); }
    std::string str() const { return buffer.str(); }
};

struct TempJsonFile {
    std::filesystem::path path;

    TempJsonFile(const std::string& filename, const std::string& content)
        : path(std::filesystem::temp_directory_path() / filename) {
        std::ofstream out(path, std::ios::out | std::ios::trunc);
        out << content;
    }

    ~TempJsonFile() {
        std::error_code ec;
        std::filesystem::remove(path, ec);
    }
};

} // namespace

TEST_CASE(ThreadConfig, CliOverridesAllSources) {
    ScopedEnvVar omp("OMP_NUM_THREADS");
    ScopedEnvVar slurm("SLURM_CPUS_PER_TASK");
    ScopedThreadOverride cli;

    TempJsonFile json("mpm_thread_test_cli.json", R"({ "n_threads": 4 })");
    Input::readInputFile(json.path.string());

    setEnvVar("OMP_NUM_THREADS", "12");
    setEnvVar("SLURM_CPUS_PER_TASK", "16");
    Input::setNumThreadsOverride(7);

    EXPECT_EQ(Input::getNumThreads(), 7u);
    EXPECT_EQ(Input::getNumThreadsSource(), std::string("CLI"));
}

TEST_CASE(ThreadConfig, OmpEnvOverridesLegacyJsonAndSlurm) {
    ScopedEnvVar omp("OMP_NUM_THREADS");
    ScopedEnvVar slurm("SLURM_CPUS_PER_TASK");
    ScopedThreadOverride cli;

    TempJsonFile json("mpm_thread_test_omp.json", R"({ "n_threads": 4 })");
    Input::readInputFile(json.path.string());

    Input::setNumThreadsOverride(0);
    setEnvVar("OMP_NUM_THREADS", "6,2");
    setEnvVar("SLURM_CPUS_PER_TASK", "16");

    EXPECT_EQ(Input::getNumThreads(), 6u);
    EXPECT_EQ(Input::getNumThreadsSource(), std::string("OMP_NUM_THREADS"));
}

TEST_CASE(ThreadConfig, LegacyJsonWorksWithoutCliOrOmpEnv) {
    ScopedEnvVar omp("OMP_NUM_THREADS");
    ScopedEnvVar slurm("SLURM_CPUS_PER_TASK");
    ScopedThreadOverride cli;

    TempJsonFile json("mpm_thread_test_json.json", R"({ "n_threads": 5 })");
    Input::readInputFile(json.path.string());

    Input::setNumThreadsOverride(0);
    unsetEnvVar("OMP_NUM_THREADS");
    setEnvVar("SLURM_CPUS_PER_TASK", "16");

    EXPECT_EQ(Input::getNumThreads(), 5u);
    EXPECT_EQ(Input::getNumThreadsSource(), std::string("input JSON"));
}

TEST_CASE(ThreadConfig, SlurmFallbackWhenUnsetInJsonAndOmp) {
    ScopedEnvVar omp("OMP_NUM_THREADS");
    ScopedEnvVar slurm("SLURM_CPUS_PER_TASK");
    ScopedThreadOverride cli;

    TempJsonFile json("mpm_thread_test_slurm.json", R"({ "time": 1.0 })");
    Input::readInputFile(json.path.string());

    Input::setNumThreadsOverride(0);
    unsetEnvVar("OMP_NUM_THREADS");
    setEnvVar("SLURM_CPUS_PER_TASK", "9");

    EXPECT_EQ(Input::getNumThreads(), 9u);
    EXPECT_EQ(Input::getNumThreadsSource(), std::string("SLURM_CPUS_PER_TASK"));
}

TEST_CASE(ThreadConfig, InvalidOmpEnvFallsBackToJson) {
    ScopedEnvVar omp("OMP_NUM_THREADS");
    ScopedEnvVar slurm("SLURM_CPUS_PER_TASK");
    ScopedThreadOverride cli;

    TempJsonFile json("mpm_thread_test_invalid.json", R"({ "n_threads": 3 })");
    Input::readInputFile(json.path.string());

    Input::setNumThreadsOverride(0);
    setEnvVar("OMP_NUM_THREADS", "not_a_number");
    unsetEnvVar("SLURM_CPUS_PER_TASK");

    ScopedCerrCapture cerrCapture;
    EXPECT_EQ(Input::getNumThreads(), 3u);
    EXPECT_EQ(Input::getNumThreadsSource(), std::string("input JSON"));
    EXPECT_TRUE(cerrCapture.str().find("Invalid OMP_NUM_THREADS") != std::string::npos);
}
