// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "TestRunner.h"
#include "Input.h"
#include "Loads.h"
#include "Update.h"
#include "Mesh/Mesh.h"
#include "Mesh/NodeMixture.h"
#include "Particle/Particle.h"
#include "Shape/ShapeGimp.h"
#include "Shape/ShapeGimpMultiLevel.h"
#include "Shape/ShapeLinear.h"
#include "Shape/ShapeLinearMultiLevel.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <vector>

namespace {

constexpr double tolerance = 1e-10;

struct RefinedGrid {
    Mesh mesh;

    explicit RefinedGrid(unsigned level, bool uniform = false) {
        const Vector3d origin = level == 1 ? Vector3d(0, 0, 0)
                                          : Vector3d(0.13, -0.27, 0.41);
        const Vector3d h(0.5, 0.75, 0.625);
        mesh.setOrigin(origin);
        mesh.setCellDimension(h);
        mesh.setNumCells(uniform ? 2 : 6, 2, uniform ? 2 : 8);
        mesh.createGrid();
        // A serpentine surface visits every base cell in the uniform reference
        // case. Other tests retain coarse/fine transitions around one segment.
        const std::vector<Vector3d> surface = uniform
            ? std::vector<Vector3d>{origin + Vector3d(0, 0, 0.5*h.z()),
                                    origin + Vector3d(2*h.x(), 0, 0.5*h.z()),
                                    origin + Vector3d(2*h.x(), 0, 1.5*h.z()),
                                    origin + Vector3d(0, 0, 1.5*h.z())}
            : std::vector<Vector3d>{origin + Vector3d(1.2*h.x(), 0, 3.25*h.z()),
                                    origin + Vector3d(4.8*h.x(), 0, 3.25*h.z())};
        mesh.refineSurface(surface, 1, 2*h.y(), level, 0);
    }

    RefinedGrid(const RefinedGrid&) = delete;
    RefinedGrid& operator=(const RefinedGrid&) = delete;

    ~RefinedGrid() {
        // Mesh currently stores non-owning raw pointers and does not delete them.
        for (Cell* cell : *mesh.getCells()) delete cell;
        for (Node* node : *mesh.getNodes()) delete node;
    }
};

struct Sample {
    Vector3d position;
    Vector3d size;
};

Vector3d dimensions(const Cell& cell) {
    const auto nodes = cell.getNodes();
    return nodes[7]->getCoordinates() - nodes[0]->getCoordinates();
}

std::vector<Sample> samples(Mesh& mesh, bool requireTransitions = true) {
    std::vector<Sample> result;
    std::set<int> transitionSizes;
    std::set<int> cellSizes;
    for (Cell* cell : *mesh.getCells()) {
        const Vector3d low = cell->getNodes()[0]->getCoordinates();
        const Vector3d h = dimensions(*cell);
        const Vector3d center = low + 0.5*h;
        if (mesh.getContainingCell(center) != cell) continue; // Exclude exterior cells.
        result.push_back({center, 0.5*h});
        result.push_back({low + Vector3d(0, 0.5*h.y(), 0.5*h.z()), 0.5*h});
        cellSizes.insert(static_cast<int>(std::lround(std::log2(0.5/h.x()))));
        if (cell->getContributionNodes().size() > 8 && transitionSizes.insert(static_cast<int>(std::lround(std::log2(0.5/h.x())))).second) {
            // Interior, face, edge, vertex, and both sides of a shared face.
            for (const Vector3d& local : std::vector<Vector3d>{
                    {0.23, 0.37, 0.61}, {0, 0.5, 0.5}, {0, 0, 0.5}, {0, 0, 0},
                    {1e-6, 0.5, 0.5}, {1-1e-6, 0.5, 0.5}, {1, 0.5, 0.5},
                    {0.5, 0, 0.5}, {0.5, 1, 0.5}, {0.5, 0.5, 0}, {0.5, 0.5, 1}})
                result.push_back({low + h.cwiseProduct(local), 0.5*h});
        }
    }
    if (requireTransitions) {
        EXPECT_TRUE(cellSizes.size() >= 2);
        EXPECT_TRUE(!transitionSizes.empty());
    }
    return result;
}

std::vector<Contribution> contributions(Mesh& mesh, const Sample& sample, bool gimp) {
    ShapeLinearMultiLevel linear;
    ShapeGimpMultiLevel averaged;
    Particle particle(sample.position, nullptr, sample.size);
    particle.setShape(gimp ? static_cast<Shape*>(&averaged) : static_cast<Shape*>(&linear));
    particle.updateContributionNodes(&mesh);
    EXPECT_TRUE(particle.getActive());
    EXPECT_TRUE(!particle.getContributionNodes()->empty());
    return *particle.getContributionNodes();
}

void expectVector(const Vector3d& actual, const Vector3d& expected) {
    for (int axis = 0; axis < 3; ++axis)
        EXPECT_NEAR(actual[axis], expected[axis], tolerance);
}

bool independent(Mesh& mesh, int id) {
    const auto& terms = mesh.getIndependentNodes(id);
    return terms.size() == 1 && terms[0].first == id && terms[0].second == 1.0;
}

} // namespace

/// \test Constant fields are preserved by linear and GIMP multilevel interpolation.
TEST_CASE(MultilevelInterpolation, PartitionOfUnityAcrossLevels) {
    for (unsigned level : {1u, 2u}) {
        RefinedGrid grid(level);
        int crossingDomains = 0;
        for (const auto& sample : samples(grid.mesh)) {
            std::set<int> widths;
            for (Cell* cell : grid.mesh.getIntersectingCells(
                    sample.position - sample.size/2, sample.position + sample.size/2))
                widths.insert(static_cast<int>(std::lround(std::log2(0.5/dimensions(*cell).x()))));
            if (widths.size() > 1) ++crossingDomains;
            for (bool gimp : {false, true}) {
                double sum = 0;
                for (const auto& c : contributions(grid.mesh, sample, gimp)) {
                    EXPECT_TRUE(std::isfinite(c.getWeight()));
                    sum += c.getWeight();
                }
                EXPECT_NEAR(sum, 1.0, tolerance);
            }
        }
        EXPECT_TRUE(crossingDomains > 0);
    }
}

/// \test GIMP weights remain nonnegative after integration and hanging-node reduction.
TEST_CASE(MultilevelInterpolation, GimpNonnegativeWeightsAcrossLevels) {
    constexpr double roundoffTolerance = 1e-12;
    for (unsigned level : {1u, 2u}) {
        RefinedGrid grid(level);
        for (const auto& sample : samples(grid.mesh)) {
            // Sample domains smaller than, equal to, and crossing cell dimensions.
            // The default sample size is half the containing cell dimensions.
            for (double factor : {0.5, 1.0, 2.0, 4.0}) {
                const Sample varied{sample.position, factor*sample.size};
                for (const auto& c : contributions(grid.mesh, varied, true)) {
                    EXPECT_TRUE(std::isfinite(c.getWeight()));
                    EXPECT_TRUE(c.getWeight() >= -roundoffTolerance);
                }
            }
        }
    }
}

/// \test A constant nodal field has zero interpolated gradient at level transitions.
TEST_CASE(MultilevelInterpolation, ZeroSumGradientsAcrossLevels) {
    for (unsigned level : {1u, 2u}) {
        RefinedGrid grid(level);
        for (const auto& sample : samples(grid.mesh))
            for (bool gimp : {false, true}) {
                Vector3d sum = Vector3d::Zero();
                for (const auto& c : contributions(grid.mesh, sample, gimp)) {
                    EXPECT_TRUE(c.getGradients().allFinite());
                    sum += c.getGradients();
                }
                expectVector(sum, Vector3d::Zero());
            }
    }
}

/// \test Nodal affine fields reproduce their analytical particle value and gradient.
TEST_CASE(MultilevelInterpolation, AffineFieldReproductionAcrossLevels) {
    const Vector3d slope(1.3, -0.7, 2.1);
    const double intercept = -0.4;
    for (unsigned level : {1u, 2u}) {
        RefinedGrid grid(level);
        for (const auto& sample : samples(grid.mesh))
            for (bool gimp : {false, true}) {
                double value = 0;
                Vector3d gradient = Vector3d::Zero();
                // Also check each coordinate field separately, avoiding cancellation
                // between incorrect components of a single chosen affine field.
                Vector3d position = Vector3d::Zero();
                Matrix3d coordinateGradient = Matrix3d::Zero();
                for (const auto& c : contributions(grid.mesh, sample, gimp)) {
                    const Vector3d x = grid.mesh.getNodes()->at(c.getNodeId())->getCoordinates();
                    const double nodal = intercept + slope.dot(x);
                    value += c.getWeight()*nodal;
                    gradient += c.getGradients()*nodal;
                    position += c.getWeight()*x;
                    coordinateGradient += x*c.getGradients().transpose();
                }
                EXPECT_NEAR(value, intercept + slope.dot(sample.position), tolerance);
                expectVector(gradient, slope);
                expectVector(position, sample.position);
                for (int i = 0; i < 3; ++i)
                    expectVector(coordinateGradient.col(i), Vector3d::Unit(i));
            }
    }
}

/// \test Verify equivalence between multilevel and uniform-grid interpolation.
TEST_CASE(MultilevelInterpolation, UniformGridEquivalence) {
    for (unsigned level : {1u, 2u}) {
        // Isolate the uniform-limit property from the transition tests above.
        RefinedGrid grid(level, true);
        for (bool gimp : {false, true}) {
            std::set<int> checkedLevels;
            int crossingDomains = 0;
            for (const auto& sample : samples(grid.mesh, false)) {
                Cell* containing = grid.mesh.getContainingCell(sample.position);
                const Vector3d h = dimensions(*containing);
                const int depth = static_cast<int>(std::lround(std::log2(0.5/h.x())));
                if (checkedLevels.count(depth)) continue;
                const auto support = gimp ? grid.mesh.getIntersectingCells(
                    sample.position-sample.size/2, sample.position+sample.size/2)
                    : std::vector<Cell*>{containing};
                if (gimp && support.size() < 2) continue;
                bool uniform = true;
                for (Cell* cell : support) {
                    uniform = uniform && dimensions(*cell).isApprox(h, tolerance)
                              && cell->getContributionNodes().size() == 8;
                    for (Node* node : cell->getNodes())
                        uniform = uniform && independent(grid.mesh, node->getId());
                }
                if (!uniform) continue;
                std::map<int, Contribution> actual;
                for (const auto& c : contributions(grid.mesh, sample, gimp))
                    EXPECT_TRUE(actual.emplace(c.getNodeId(), c).second);
                ShapeLinear linear;
                ShapeGimp averaged;
                Shape& reference = gimp ? static_cast<Shape&>(averaged) : static_cast<Shape&>(linear);
                // GIMP is evaluated on the surrounding uniform stencil, including
                // nodes absent from the assembled contribution list (expected zero).
                const auto nodes = gimp ? *grid.mesh.getNodes() : containing->getNodes();
                for (Node* node : nodes) {
                    reference.update(sample.position, node->getCoordinates(), h, sample.size);
                    const auto found = actual.find(node->getId());
                    const double weight = found == actual.end() ? 0.0 : found->second.getWeight();
                    const Vector3d gradient = found == actual.end() ? Vector3d::Zero().eval()
                                                                   : found->second.getGradients();
                    EXPECT_NEAR(weight, reference.getWeight(), tolerance);
                    expectVector(gradient, reference.getGradient());
                }
                if (support.size() > 1) ++crossingDomains;
                checkedLevels.insert(depth);
            }
            EXPECT_TRUE(checkedLevels.count(static_cast<int>(level)) == 1);
            // Crossing a uniform cell face must also exercise GIMP averaging.
            if (gimp) EXPECT_TRUE(crossingDomains > 0);
        }
    }
}

/// \test Hanging-node constraints preserve affine values and contain only unique masters.
TEST_CASE(MultilevelInterpolation, HangingNodeConstraints) {
    for (unsigned level : {1u, 2u}) {
        RefinedGrid grid(level);
        int dependentNodes = 0;
        for (Node* node : *grid.mesh.getNodes()) {
            const int id = node->getId();
            const auto& terms = grid.mesh.getIndependentNodes(id);
            EXPECT_TRUE(!terms.empty());
            if (independent(grid.mesh, id)) continue;
            ++dependentNodes;
            double sum = 0;
            Vector3d position = Vector3d::Zero();
            std::set<int> masters;
            for (const auto& term : terms) {
                EXPECT_TRUE(masters.insert(term.first).second);
                EXPECT_TRUE(std::isfinite(term.second) && term.second > 0);
                EXPECT_TRUE(independent(grid.mesh, term.first));
                sum += term.second;
                position += term.second*grid.mesh.getNodes()->at(term.first)->getCoordinates();
            }
            EXPECT_NEAR(sum, 1.0, tolerance);
            expectVector(position, node->getCoordinates());
        }
        EXPECT_TRUE(dependentNodes > 0);
        for (const auto& sample : samples(grid.mesh))
            for (bool gimp : {false, true}) {
                std::set<int> ids;
                for (const auto& c : contributions(grid.mesh, sample, gimp)) {
                    EXPECT_TRUE(ids.insert(c.getNodeId()).second);
                    // Linear transition functions explicitly include face/edge
                    // nodes; GIMP must reduce all terms to independent masters.
                    if (gimp) EXPECT_TRUE(independent(grid.mesh, c.getNodeId()));
                }
            }
    }
}

/// \test mesh.refinement.preview_only defaults to false and honors explicit true.
TEST_CASE(MultilevelInterpolation, PreviewOnlyDefaultsToFalse) {
    const auto tempDefault = std::filesystem::temp_directory_path() / "mpm_test_refinement_default.json";
    const auto tempTrue = std::filesystem::temp_directory_path() / "mpm_test_refinement_preview_true.json";
    {
        std::ofstream out(tempDefault);
        out << R"({
            "mesh": {
                "refinement": {
                    "level": 1,
                    "same_level_layers": 0,
                    "surface": {
                        "points": [[0.5, 0.0, 0.0], [0.5, 0.0, 1.0]],
                        "extrude_direction": "y",
                        "extrude_displacement": 1.0
                    }
                }
            }
        })";
    }
    {
        std::ofstream out(tempTrue);
        out << R"({
            "mesh": {
                "refinement": {
                    "level": 1,
                    "same_level_layers": 0,
                    "preview_only": true,
                    "surface": {
                        "points": [[0.5, 0.0, 0.0], [0.5, 0.0, 1.0]],
                        "extrude_direction": "y",
                        "extrude_displacement": 1.0
                    }
                }
            }
        })";
    }

    Input::readInputFile(tempDefault.string());
    const Input::MeshRefinement defCfg = Input::getMeshRefinement();
    EXPECT_TRUE(defCfg.enabled);
    EXPECT_TRUE(!defCfg.previewOnly);

    Input::readInputFile(tempTrue.string());
    const Input::MeshRefinement trueCfg = Input::getMeshRefinement();
    EXPECT_TRUE(trueCfg.enabled);
    EXPECT_TRUE(trueCfg.previewOnly);

    std::error_code ec;
    std::filesystem::remove(tempDefault, ec);
    std::filesystem::remove(tempTrue, ec);
}

/// \test refineSurface preserves two-phase node types and refreshes boundary registries.
TEST_CASE(MultilevelInterpolation, BoundaryRegistryAndTwoPhaseSync) {
    Mesh mesh;
    mesh.setOrigin(Vector3d(0.0, 0.0, 0.0));
    mesh.setCellDimension(Vector3d(0.5, 0.5, 0.5));
    mesh.setNumCells(2, 2, 2);
    mesh.createGrid(true);

    // Configure solid and fluid boundary restrictions BEFORE refinement.
    const std::vector<Boundary::BoundaryType> bcs = {
        Boundary::SLIDING, Boundary::SLIDING, Boundary::FIXED,
        Boundary::SLIDING, Boundary::SLIDING, Boundary::FREE
    };
    mesh.setBoundaryRestrictions(bcs);
    mesh.setBoundaryRestrictionsFluid(bcs);

    const size_t initialNodeCount = mesh.getNodes()->size();
    const std::vector<Vector3d> surface = {
        Vector3d(0.0, 0.0, 0.0),
        Vector3d(1.0, 0.0, 0.0)
    };
    // Omit optional twoPhase argument: refineSurface must inherit two-phase mode from createGrid(true).
    mesh.refineSurface(surface, 1, 1.0, 1, 0);

    EXPECT_TRUE(mesh.getNodes()->size() > initialNodeCount);

    int refinedZ0Nodes = 0;
    for (size_t i = initialNodeCount; i < mesh.getNodes()->size(); ++i) {
        Node* node = mesh.getNodes()->at(i);
        auto* mixtureNode = dynamic_cast<NodeMixture*>(node);
        EXPECT_TRUE(mixtureNode != nullptr);
        if (node->getCoordinates().z() <= 0.0 + 1e-12) {
            ++refinedZ0Nodes;
            EXPECT_TRUE(node->getBoundaryType(2) == Boundary::FIXED);
            EXPECT_TRUE(mixtureNode->getFluidBoundaryType(2) == Boundary::FIXED);
        }
    }
    EXPECT_TRUE(refinedZ0Nodes > 0);

    for (Cell* cell : *mesh.getCells()) delete cell;
    for (Node* node : *mesh.getNodes()) delete node;
}

/// \test Prescribed nodal velocity constrains only active axes and records reactions under -ffast-math.
TEST_CASE(MultilevelInterpolation, PrescribedVelocityNodesWorksUnderFastMath) {
    RefinedGrid grid(1);
    ShapeGimpMultiLevel shape;
    Particle particle(Vector3d(1.5, 0.75, 2.0), nullptr, Vector3d(0.25, 0.375, 0.3125));
    particle.setShape(&shape);
    particle.updateContributionNodes(&grid.mesh);
    EXPECT_TRUE(!particle.getContributionNodes()->empty());

    // Initialize nodal masses, momenta, and total forces on contributing nodes.
    for (const auto& c : *particle.getContributionNodes()) {
        Node* node = grid.mesh.getNodes()->at(c.getNodeId());
        node->resetValues();
        node->addMass(2.0);
        node->setMomentum(Vector3d(10.0, 20.0, 30.0));
        node->setTotalForce(Vector3d(5.0, -7.0, 12.0));
    }

    auto& conditions = Loads::getPrescribedVelocities();
    conditions.clear();
    conditions.emplace_back();
    Loads::PrescribedVelocity& cond = conditions.back();
    cond.particles.push_back(&particle);
    cond.constrained[0] = false;
    cond.constrained[1] = false;
    cond.constrained[2] = true;
    cond.velocity = Vector3d(0.0, 0.0, -0.5);

    // Constrain momentum (z only) and force (z only) without triggering NaN sentinel failures.
    Update::prescribedVelocityNodes(&grid.mesh, false);
    Update::prescribedVelocityNodes(&grid.mesh, true);

    int checked = 0;
    for (const auto& c : *particle.getContributionNodes()) {
        if (c.getWeight() <= 1e-12) continue;
        ++checked;
        Node* node = grid.mesh.getNodes()->at(c.getNodeId());
        EXPECT_NEAR(node->getMomentum().x(), 10.0, tolerance);
        EXPECT_NEAR(node->getMomentum().y(), 20.0, tolerance);
        EXPECT_NEAR(node->getMomentum().z(), 2.0 * (-0.5), tolerance);
        EXPECT_NEAR(node->getTotalForce().x(), 5.0, tolerance);
        EXPECT_NEAR(node->getTotalForce().y(), -7.0, tolerance);
        EXPECT_NEAR(node->getTotalForce().z(), 0.0, tolerance);
        const auto it = conditions[0].nodalReactionForces.find(c.getNodeId());
        EXPECT_TRUE(it != conditions[0].nodalReactionForces.end());
        EXPECT_NEAR(it->second.z(), -12.0, tolerance);
    }
    EXPECT_TRUE(checked > 0);
    conditions.clear();
}
