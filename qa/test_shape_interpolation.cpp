// qa/test_shape_interpolation.cpp
// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "TestRunner.h"
#include "Interpolation.h"
#include "Shape/ShapeLinear.h"
#include "Shape/ShapeGimp.h"

#include <vector>

/// \test Verifies partition of unity and zero-sum gradients for 3D linear shape functions.
TEST_CASE(ShapeLinearTest, PartitionOfUnity3D) {
    ShapeLinear shape;
    const Vector3d cell_dim(1.0, 1.0, 1.0);
    const Vector3d p_size(0.5, 0.5, 0.5);
    const Vector3d p_pos(0.25, 0.40, 0.75);

    double sum_shape = 0.0;
    Vector3d sum_grad = Vector3d::Zero();

    for (int ix = 0; ix <= 1; ++ix) {
        for (int iy = 0; iy <= 1; ++iy) {
            for (int iz = 0; iz <= 1; ++iz) {
                Vector3d node_pos(static_cast<double>(ix),
                                  static_cast<double>(iy),
                                  static_cast<double>(iz));
                shape.update(p_pos, node_pos, cell_dim, p_size);
                sum_shape += shape.getShape().prod();
                sum_grad  += shape.getDerivate();
            }
        }
    }

    EXPECT_NEAR(sum_shape, 1.0, 1e-12);
    EXPECT_NEAR(sum_grad.x(), 0.0, 1e-12);
    EXPECT_NEAR(sum_grad.y(), 0.0, 1e-12);
    EXPECT_NEAR(sum_grad.z(), 0.0, 1e-12);
}

/// \test Verifies analytical GIMP shape function value and derivatives at cell center.
TEST_CASE(ShapeGimpTest, AnalyticalCenterEvaluation) {
    ShapeGimp shape;
    const Vector3d cell_dim(1.0, 1.0, 1.0);
    const Vector3d p_size(0.5, 0.5, 0.5); // Half-size lp = 0.25
    const Vector3d node_pos(0.0, 0.0, 0.0);
    const Vector3d p_pos(0.5, 0.0, 0.0);    // Relative distance: xpi = (0.5, 0.0, 0.0)

    shape.update(p_pos, node_pos, cell_dim, p_size);

    // For L = 1.0, lp = 0.25:
    // S_x(0.5) = 1 - 0.5/1.0 = 0.5
    // S_y(0.0) = S_z(0.0) = 1 - lp/(2*L) = 0.875
    // S = S_x * S_y * S_z = 0.5 * 0.875 * 0.875 = 0.3828125
    EXPECT_NEAR(shape.getShape().prod(), 0.3828125, 1e-12);
    EXPECT_NEAR(shape.getDerivate().x(), -1.0, 1e-12);
    EXPECT_NEAR(shape.getDerivate().y(),  0.0, 1e-12);
    EXPECT_NEAR(shape.getDerivate().z(),  0.0, 1e-12);
}

/// \test Verifies linear time interpolation of a 3D vector in Interpolation::interpolateVector.
TEST_CASE(InterpolationTest, LinearTimeVectorInterpolation) {
    std::vector<double> times = {0.0, 2.0, 4.0};
    std::vector<Eigen::Vector3d> values = {
        Eigen::Vector3d(0.0, 10.0, -4.0),
        Eigen::Vector3d(4.0, 20.0,  0.0),
        Eigen::Vector3d(8.0, 30.0,  4.0)
    };

    Eigen::Vector3d result = Interpolation::interpolateVector(times, values, 1.0);

    EXPECT_NEAR(result.x(), 2.0, 1e-12);
    EXPECT_NEAR(result.y(), 15.0, 1e-12);
    EXPECT_NEAR(result.z(), -2.0, 1e-12);
}