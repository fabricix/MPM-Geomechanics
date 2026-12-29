// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Logger.h"
#include "Output.h"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>

#if defined(_WIN32)
    #include <io.h>
    #define ISATTY _isatty
    #define FILENO _fileno
#else
    #include <unistd.h>
    #define ISATTY isatty
    #define FILENO fileno
#endif

namespace Logger {

    namespace {
        std::ofstream logFile;
        bool useColorStdout = false;
        bool useColorStderr = false;
        std::size_t warningCount = 0;
        std::size_t errorCount = 0;

        bool detectColorSupport(FILE* stream) {
            if (std::getenv("NO_COLOR") != nullptr) {
                return false;
            }
            return ISATTY(FILENO(stream)) != 0;
        }

        std::string colorCode(Level level, bool enabled) {
            if (!enabled) return "";
            switch (level) {
                case Level::WARNING: return "\033[1;33m"; // Bold Yellow
                case Level::ERROR:   return "\033[1;31m"; // Bold Red
                default:             return "";
            }
        }

        std::string resetCode(bool enabled) {
            return enabled ? "\033[0m" : "";
        }

        std::string fileTag(Level level) {
            switch (level) {
                case Level::INFO:    return "[INFO]";
                case Level::WARNING: return "[WARNING]";
                case Level::ERROR:   return "[ERROR]";
            }
            return "[INFO]";
        }
    }

    void init(const std::string& logFilePath) {
        useColorStdout = detectColorSupport(stdout);
        useColorStderr = detectColorSupport(stderr);
        warningCount = 0;
        errorCount = 0;

        if (!logFilePath.empty()) {
            logFile.open(logFilePath, std::ios::out | std::ios::trunc);
        }
    }

    void close() {
        if (logFile.is_open()) {
            logFile.close();
        }
    }

    void info(const std::string& message) {
        std::cout << message << "\n";
        if (logFile.is_open()) {
            logFile << fileTag(Level::INFO) << " " << message << "\n";
        }
    }

    void log(const std::string& message) {
        if (logFile.is_open()) {
            logFile << fileTag(Level::INFO) << " " << message << "\n";
        }
    }

    void warning(const std::string& message) {
        ++warningCount;

        if (useColorStderr) {
            std::cerr << colorCode(Level::WARNING, true)
                      << std::right << std::setw(10) << "Warning"
                      << resetCode(true) << " : " << message << "\n";
        } else {
            std::cerr << fileTag(Level::WARNING) << " " << message << "\n";
        }

        if (logFile.is_open()) {
            logFile << fileTag(Level::WARNING) << " " << message << "\n";
            logFile.flush();
        }
    }

    void error(const std::string& message, bool fatal) {
        ++errorCount;

        if (useColorStderr) {
            std::cerr << colorCode(Level::ERROR, true)
                      << std::right << std::setw(10) << "Error"
                      << resetCode(true) << " : " << message << "\n";
        } else {
            std::cerr << fileTag(Level::ERROR) << " " << message << "\n";
        }

        if (logFile.is_open()) {
            logFile << fileTag(Level::ERROR) << " " << message << "\n";
            logFile.flush();
        }

        if (fatal) {
                Output::farewellScreen();
                close();
                std::exit(EXIT_FAILURE);
        }
    }

    std::size_t getWarningCount() { return warningCount; }
    std::size_t getErrorCount()   { return errorCount; }
}