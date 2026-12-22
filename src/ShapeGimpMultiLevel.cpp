// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2025 MPM-Geomechanics Development Team
#include "Shape/ShapeGimpMultiLevel.h"
#include <algorithm>
#include <cmath>

void ShapeGimpMultiLevel::setCellAndNode(const Cell& cell, std::size_t node) {
    if (node >= 8 || cell.getNodes().size() != 8)
        throw std::invalid_argument("Expected a hexahedral cell and a corner node");
    currentCell = &cell;
    currentNode = node;
}

void ShapeGimpMultiLevel::update(const Vector3d& position, const Vector3d&,
                                 const Vector3d&, const Vector3d& size) {
    if (!currentCell) throw std::logic_error("Cell and node context not set");
    const auto corners = currentCell->getNodes();
    if (!corners[0] || !corners[7]) throw std::invalid_argument("Invalid cell corners");
    const Vector3d low = corners[0]->getCoordinates();
    const Vector3d high = corners[7]->getCoordinates();
    double integral[3], derivative[3];
    for (int axis = 0; axis < 3; ++axis) {
        const double length = high[axis] - low[axis];
        if (!std::isfinite(length) || length <= 0 || !std::isfinite(size[axis]) || size[axis] <= 0 || !std::isfinite(position[axis]))
            throw std::invalid_argument("Invalid cell or particle dimensions");
        const double a = std::max(low[axis], position[axis] - size[axis]/2);
        const double b = std::min(high[axis], position[axis] + size[axis]/2);
        if (b <= a) { weight = 0; gradient.setZero(); return; }
        const bool upper = (currentNode & (std::size_t(1) << axis)) != 0;
        const double midpoint = (a-low[axis] + b-low[axis])/(2*length);
        integral[axis] = (b-a) * (upper ? midpoint : 1-midpoint) / size[axis];
        derivative[axis] = (upper ? 1.0 : -1.0) * (b-a) / (length*size[axis]);
    }
    weight = integral[0]*integral[1]*integral[2];
    gradient = Vector3d(derivative[0]*integral[1]*integral[2],
                        integral[0]*derivative[1]*integral[2],
                        integral[0]*integral[1]*derivative[2]);
}
