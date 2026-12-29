// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef INC_LOGGER_H_
#define INC_LOGGER_H_

#include <cstddef>
#include <string>

/// \namespace Logger
/// \brief Centralized terminal and file logging with automatic TTY color detection.
namespace Logger {

    enum class Level {
        INFO,
        WARNING,
        ERROR
    };

    /// \brief Initializes optional log file and detects interactive terminal color support.
    void init(const std::string& logFilePath = "");

    /// \brief Flushes and closes the log file if open.
    void close();

    /// \brief Prints an informational message.
    void info(const std::string& message);

    /// \brief Writes an informational message only to the log file (if open).
    void log(const std::string& message);

    /// \brief Prints a warning message to stderr and logs it cleanly without ANSI codes.
    void warning(const std::string& message);

    /// \brief Prints an error message to stderr, logs it, and exits with EXIT_FAILURE if fatal.
    void error(const std::string& message, bool fatal = true);

    /// \brief Returns total number of warnings emitted since init().
    std::size_t getWarningCount();

    /// \brief Returns total number of errors emitted since init().
    std::size_t getErrorCount();
}

#endif /* INC_LOGGER_H_ */