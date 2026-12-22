// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2025 MPM-Geomechanics Development Team
#ifndef SHAPEGIMPMULTILEVEL_H_
#define SHAPEGIMPMULTILEVEL_H_

#include "Shape/Shape.h"
#include "Mesh/Cell.h"
#include <stdexcept>

// Integral over one cell. Contributions from all intersected cells must be
// accumulated and hanging-node constraints applied before use by a particle.
class ShapeGimpMultiLevel : public Shape {
public:
    void setCellAndNode(const Cell& cell, std::size_t localNode);
    void update(const Vector3d& particlePosition, const Vector3d& nodePosition,
                const Vector3d& cellDimension, const Vector3d& particleSize) override;
    double getWeight() const override { return weight; }
    Vector3d getGradient() const override { return gradient; }
    const Vector3d& getShape() const override { throw std::logic_error("Use getWeight"); }
    const Vector3d& getDerivate() const override { throw std::logic_error("Use getGradient"); }
private:
    double computeShape(double, double, double) override { throw std::logic_error("Not separable"); }
    double computeGradient(double, double, double) override { throw std::logic_error("Not separable"); }
    const Cell* currentCell = nullptr;
    std::size_t currentNode = 0;
    double weight = 0.0;
    Vector3d gradient = Vector3d::Zero();
};
#endif
