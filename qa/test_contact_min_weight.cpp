// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TestRunner.h"
#include "Contact.h"
#include "ContactManager.h"
#include "Input.h"
#include "Materials/Elastic.h"
#include "Mesh/Mesh.h"
#include "Particle/Particle.h"

namespace {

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

struct ScopedCerrCapture {
    std::ostringstream buffer;
    std::streambuf* prevBuf;

    ScopedCerrCapture() : prevBuf(std::cerr.rdbuf(buffer.rdbuf())) {}
    ~ScopedCerrCapture() { std::cerr.rdbuf(prevBuf); }
    std::string str() const { return buffer.str(); }
};

class StubBody : public Body {
public:
    StubBody(int bodyId) : matId(bodyId) { setId(bodyId); }
    void create(Mesh&, Material*) override {}
    void setMaterialId(int material_id) override { matId = material_id; }
    int getMaterialId() const override { return matId; }
private:
    int matId;
};

Contribution makeContrib(int nodeId, double weight) {
    Contribution c;
    c.setNodeId(nodeId);
    c.setWeight(weight);
    return c;
}

void buildTwoBodyTailScenario(Mesh& mesh,
                              Elastic& mat,
                              Particle& p1,
                              Particle& p2,
                              StubBody& b1,
                              StubBody& b2,
                              std::vector<Body*>& bodies) {
    mesh.setOrigin(0.0, 0.0, 0.0);
    mesh.setCellDimension(0.004, 0.004, 0.004);
    mesh.setNumCells(1, 1, 2);
    mesh.setNumGhosts(2);
    mesh.createGrid(false);

    // Node 0 represents an interior plane in body 1 (full weight from b1, tiny GIMP tail from b2).
    // Node 4 represents the true interface plane (significant weight from both bodies).
    p1.setActive(true);
    p1.setBodyId(1);
    p2.setActive(true);
    p2.setBodyId(2);

    p1.getContributionNodes()->clear();
    p1.getContributionNodes()->push_back(makeContrib(0, 0.60));
    p1.getContributionNodes()->push_back(makeContrib(4, 0.45));

    p2.getContributionNodes()->clear();
    p2.getContributionNodes()->push_back(makeContrib(0, 0.00044)); // GIMP tail near L + lp
    p2.getContributionNodes()->push_back(makeContrib(4, 0.45));

    b1.setParticles({&p1});
    b2.setParticles({&p2});
    bodies = {&b1, &b2};
}

} // namespace

TEST_CASE(ContactMinWeight, JsonParsingDefaultValueAndValidation) {
    {
        TempJsonFile f("mpm_contact_min_w_default.json", R"({
            "material_contact": { "active": true, "pairs": [] }
        })");
        Input::readInputFile(f.path.string());
        EXPECT_NEAR(Input::getMinContactWeight(), 0.0, 1e-12);
    }
    {
        TempJsonFile f("mpm_contact_min_w_value.json", R"({
            "material_contact": { "active": true, "min_contact_weight": 0.005, "pairs": [] }
        })");
        Input::readInputFile(f.path.string());
        EXPECT_NEAR(Input::getMinContactWeight(), 0.005, 1e-12);
    }
    {
        TempJsonFile f("mpm_contact_min_w_negative.json", R"({
            "material_contact": { "active": true, "min_contact_weight": -0.1, "pairs": [] }
        })");
        ScopedCerrCapture capture;
        Input::readInputFile(f.path.string());
        EXPECT_NEAR(Input::getMinContactWeight(), 0.0, 1e-12);
        EXPECT_TRUE(capture.str().find("min_contact_weight") != std::string::npos);
    }
}

TEST_CASE(ContactMinWeight, DefaultPreservesTinyGimpTailContactNode) {
    Mesh mesh;
    Elastic mat(1, 2600.0, 2.0e7, 0.25);
    Particle p1(Vector3d(0.002, 0.002, 0.003), &mat, Vector3d::Constant(0.002));
    Particle p2(Vector3d(0.002, 0.002, 0.005), &mat, Vector3d::Constant(0.002));
    StubBody b1(1), b2(2);
    std::vector<Body*> bodies;
    buildTwoBodyTailScenario(mesh, mat, p1, p2, b1, b2, bodies);

    Contact contact(1, 0.3, 1, 2, Contact::COLLINEAR);
    ContactManager manager({&contact}, -1.0); // default min_contact_weight = 0.0
    manager.contactNodalDetection(&mesh, &bodies);

    const auto& contactNodes = mesh.getContactNodes();
    EXPECT_TRUE(contactNodes.find(0) != contactNodes.end());
    EXPECT_TRUE(contactNodes.find(4) != contactNodes.end());
}

TEST_CASE(ContactMinWeight, FiltersTinyGimpTailAndKeepsInterfaceNode) {
    Mesh mesh;
    Elastic mat(1, 2600.0, 2.0e7, 0.25);
    Particle p1(Vector3d(0.002, 0.002, 0.003), &mat, Vector3d::Constant(0.002));
    Particle p2(Vector3d(0.002, 0.002, 0.005), &mat, Vector3d::Constant(0.002));
    StubBody b1(1), b2(2);
    std::vector<Body*> bodies;
    buildTwoBodyTailScenario(mesh, mat, p1, p2, b1, b2, bodies);

    Contact contact(1, 0.3, 1, 2, Contact::COLLINEAR);
    ContactManager manager({&contact}, -1.0, 0.005);
    manager.contactNodalDetection(&mesh, &bodies);

    const auto& contactNodes = mesh.getContactNodes();
    EXPECT_TRUE(contactNodes.find(0) == contactNodes.end());
    EXPECT_TRUE(contactNodes.find(4) != contactNodes.end());
}
