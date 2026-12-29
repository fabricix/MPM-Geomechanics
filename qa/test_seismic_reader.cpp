// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>

#include "TestRunner.h"
#include "Input.h"
#include "Model.h"
#include "Seismic.h"

namespace {

std::string resolveExamplePath(const std::string& filename) {
    const std::string candidates[] = {
        "examples/verification/read-earthquake/" + filename,
        "../../examples/verification/read-earthquake/" + filename,
        "../../../examples/verification/read-earthquake/" + filename
    };
    for (const auto& path : candidates) {
        if (std::filesystem::exists(path)) {
            return path;
        }
    }
    return candidates[0];
}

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

TEST_CASE(SeismicReader, LegacyBaseAccelerationCsv) {
    const std::string csvPath = resolveExamplePath("base_acceleration.csv");
    SeismicData data = Input::readSeismicData(csvPath, /*hasHeader=*/true);

    EXPECT_EQ(data.time.size(), 1000u);
    EXPECT_EQ(data.acceleration.size(), 1000u);
    EXPECT_NEAR(data.time.front(), 0.0, 1e-12);
    EXPECT_NEAR(data.time.back(), 9.99, 1e-12);
    EXPECT_NEAR(data.acceleration.front().x(), 0.1, 1e-12);
    EXPECT_NEAR(data.acceleration.front().y(), 0.0, 1e-12);
    EXPECT_NEAR(data.acceleration.front().z(), 0.0, 1e-12);
}

TEST_CASE(SeismicReader, CommentedTxtAutoDetectsGUnits) {
    SeismicAnalysis cfg;
    cfg.isActive = true;
    cfg.filename = resolveExamplePath("NL_Virgini1_PGA_0p150g.txt");

    SeismicData data = Input::readSeismicData(cfg);
    EXPECT_EQ(data.time.size(), 8192u);
    EXPECT_NEAR(data.time.front(), 0.0, 1e-12);
    EXPECT_NEAR(data.time[1], 0.005, 1e-12);
    EXPECT_NEAR(data.time.back(), 40.955, 1e-9);

    // First sample in file is 1.32275132e-03 g
    EXPECT_NEAR(data.acceleration.front().x(), 1.32275132e-03 * 9.81, 1e-9);
    EXPECT_NEAR(data.acceleration.front().y(), 0.0, 1e-12);
    EXPECT_NEAR(data.acceleration.front().z(), 0.0, 1e-12);

    double pga = 0.0;
    for (const auto& a : data.acceleration) {
        pga = std::max(pga, std::abs(a.x()));
    }
    EXPECT_NEAR(pga, 0.150 * 9.81, 5e-3);
}

TEST_CASE(SeismicReader, FlacAccMatchesTxtAndSupportsDirectionAndScale) {
    SeismicAnalysis cfgAcc;
    cfgAcc.isActive = true;
    cfgAcc.filename = resolveExamplePath("NL_Virgini1_PGA_0p150g.acc");

    SeismicAnalysis cfgTxt;
    cfgTxt.isActive = true;
    cfgTxt.filename = resolveExamplePath("NL_Virgini1_PGA_0p150g.txt");

    SeismicData accData = Input::readSeismicData(cfgAcc);
    SeismicData txtData = Input::readSeismicData(cfgTxt);

    EXPECT_EQ(accData.time.size(), 8192u);
    EXPECT_NEAR(accData.time.front(), 0.0, 1e-12);
    EXPECT_NEAR(accData.time[1], 0.005, 1e-12);
    EXPECT_NEAR(accData.time.back(), 40.955, 1e-9);

    // .acc stores values rounded to 6 decimal places in g => max diff ~ 5e-7 * 9.81 < 1e-5 m/s^2
    double maxDiff = 0.0;
    for (size_t i = 0; i < accData.time.size(); ++i) {
        maxDiff = std::max(maxDiff, (accData.acceleration[i] - txtData.acceleration[i]).norm());
    }
    EXPECT_TRUE(maxDiff < 1.5e-5);

    // Verify arbitrary 3D direction normalization and scaling factor
    cfgAcc.direction = Eigen::Vector3d(3.0, 4.0, 0.0);
    cfgAcc.scaleFactor = 2.0;
    SeismicData scaled = Input::readSeismicData(cfgAcc);
    const double a0 = 0.001323 * 9.81 * 2.0;
    EXPECT_NEAR(scaled.acceleration.front().x(), a0 * 0.6, 1e-9);
    EXPECT_NEAR(scaled.acceleration.front().y(), a0 * 0.8, 1e-9);
    EXPECT_NEAR(scaled.acceleration.front().z(), 0.0, 1e-12);
}

TEST_CASE(SeismicReader, JsonEarthquakeConfigParsing) {
    TempJsonFile json("mpm_eq_cfg.json", R"({
        "earthquake": {
            "active": true,
            "file": "record.acc",
            "format": "acc",
            "header": true,
            "skip_lines": 7,
            "dt": 0.005,
            "units": "g",
            "direction": [0.0, 1.0, 0.0],
            "scale_factor": -1.5
        }
    })");

    Input::readInputFile(json.path.string());
    const SeismicAnalysis info = Input::getSeismicAnalysisInfo();

    EXPECT_TRUE(info.isActive);
    EXPECT_EQ(info.filename, std::string("record.acc"));
    EXPECT_EQ(info.format, std::string("flac_acc"));
    EXPECT_TRUE(info.hasHeader);
    EXPECT_EQ(info.skipLines, 7);
    EXPECT_NEAR(info.dt, 0.005, 1e-12);
    EXPECT_EQ(info.units, std::string("g"));
    EXPECT_NEAR(info.direction.y(), 1.0, 1e-12);
    EXPECT_NEAR(info.scaleFactor, -1.5, 1e-12);
}

TEST_CASE(SeismicReader, TrapezoidalVelocityIntegrationExactForLinearAccel) {
    // a(t) = 2 * t on [0, 3] => exact integral v(t) = t^2 (evaluate up to t = 2.0 < times.back())
    SeismicData record;
    record.time = {0.0, 1.0, 3.0};
    record.acceleration = {
        Eigen::Vector3d(0.0, 0.0, 0.0),
        Eigen::Vector3d(2.0, 0.0, 0.0),
        Eigen::Vector3d(6.0, 0.0, 0.0)
    };

    Seismic::disableSeismicAnalysis();
    SeismicAnalysis info;
    info.isActive = true;
    info.filename = resolveExamplePath("base_acceleration.csv");
    Seismic::setSeismicAnalysis(info);
    ModelSetup::setSeismicAnalysisActive(true);
    Seismic::setSeismicData();

    // Replace loaded record with analytical linear profile via getSeismicData()
    SeismicData& active = Seismic::getSeismicData();
    active = record;

    const double dt = 0.25;
    Seismic::updateSeismicVectors(0.0, dt); // a(0) = 0 => v = 0
    for (int step = 1; step <= 8; ++step) {
        Seismic::updateSeismicVectors(step * dt, dt);
    }

    // At t = 2.0 s, exact v = t^2 = 4.0 m/s
    EXPECT_NEAR(Seismic::getAccumulatedVelocity().x(), 4.0, 1e-12);
    EXPECT_NEAR(Seismic::getAccumulatedVelocity().y(), 0.0, 1e-12);
    EXPECT_NEAR(Seismic::getAccumulatedVelocity().z(), 0.0, 1e-12);

    Seismic::disableSeismicAnalysis();
}
