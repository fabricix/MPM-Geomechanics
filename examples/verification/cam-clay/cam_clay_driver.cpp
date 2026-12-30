// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team
//
// Single-material-point verification driver for Modified Cam-Clay (CamClay)
// and Original Cam-Clay (OriginalCamClay):
//   1) Isotropic compression / unloading / reloading (p vs. specific volume v)
//   2) Drained triaxial compression (NC OCR=1 and OC OCR=5, sigma_r = const)
//   3) Undrained triaxial compression (NC OCR=1 and OC OCR=5, d_eps_v = 0)
//
// Note: MPM-Geomechanics uses tension-positive convention internally; this
// driver converts output CSV values to standard geomechanics compression-positive.

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include "Materials/CamClay.h"
#include "Materials/OriginalCamClay.h"
#include "Particle/Particle.h"

namespace {

constexpr double kSqrt3 = 1.73205080756887729352;

// Shared critical-state soil parameters (typical normally-to-lightly-OC clay)
constexpr double kDensity = 2650.0;
constexpr double kPoisson = 0.30;
constexpr double kLambda = 0.15;
constexpr double kKappa = 0.03;
constexpr double kM = 1.20;
constexpr double kNu0 = 2.00;
constexpr double kP0Init = 100.0e3; // Pa

struct PQ {
    double p;
    double q;
};

PQ getCompressivePQ(const Particle& particle) {
    const Matrix3d sGeo = -particle.getStress();
    const double p = sGeo.trace() / 3.0;
    const Matrix3d dev = sGeo - p * Matrix3d::Identity();
    const double J = std::sqrt(0.5 * dev.squaredNorm());
    const double sign = (sGeo(0, 0) >= sGeo(1, 1)) ? 1.0 : -1.0;
    return {p, sign * kSqrt3 * J};
}

template <typename MatType>
void runIsotropic(const std::string& label, const std::string& outPath) {
    MatType mat(1, kDensity, kPoisson, kLambda, kKappa, kM, kM, kNu0, kP0Init);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-kP0Init * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    std::ofstream out(outPath);
    out << std::setprecision(10);
    out << "phase,eps_v,p_kPa,q_kPa,p0_kPa,v_spec\n";

    double epsV = 0.0;
    double vSpec = kNu0;
    auto writeRow = [&](const char* phase) {
        const PQ pq = getCompressivePQ(pt);
        out << phase << "," << epsV << "," << pq.p * 1e-3 << "," << pq.q * 1e-3 << ","
            << mat.getParticleP0(&pt) * 1e-3 << "," << vSpec << "\n";
    };

    auto applyVolStep = [&](double dEv, const char* phase) {
        pt.setStrainIncrement(-(dEv / 3.0) * Matrix3d::Identity());
        mat.updateStress(&pt);
        epsV += dEv;
        vSpec = kNu0 * (1.0 - epsV);
        writeRow(phase);
    };

    writeRow("init");

    // 1) Normal consolidation: 100 kPa -> ~400 kPa (ln(4) * lambda / nu0)
    const double dEvLoad = (kLambda / kNu0) * std::log(4.0);
    for (int i = 0; i < 60; ++i) applyVolStep(dEvLoad / 60.0, "load_ncl");

    // 2) Unloading / swelling: 400 kPa -> ~100 kPa (elastic URL: -ln(4) * kappa / nu0)
    const double dEvUnload = -(kKappa / kNu0) * std::log(4.0);
    for (int i = 0; i < 40; ++i) applyVolStep(dEvUnload / 40.0, "unload_url");

    // 3) Reloading: 100 kPa -> 400 kPa (URL) then further compression to ~600 kPa (NCL)
    for (int i = 0; i < 40; ++i) applyVolStep(-dEvUnload / 40.0, "reload_url");
    const double dEvReloadNcl = (kLambda / kNu0) * std::log(1.5);
    for (int i = 0; i < 40; ++i) applyVolStep(dEvReloadNcl / 40.0, "reload_ncl");
}

template <typename MatType>
void runUndrainedTriaxial(const std::string& outPath, double pStart, double maxEpsA, int nSteps) {
    MatType mat(1, kDensity, kPoisson, kLambda, kKappa, kM, kM, kNu0, kP0Init);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-pStart * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    std::ofstream out(outPath);
    out << std::setprecision(10);
    out << "eps_a,eps_v,p_kPa,q_kPa,du_kPa,p0_kPa\n";

    const double dEa = maxEpsA / nSteps;
    Matrix3d deGeo = Matrix3d::Zero();
    deGeo(0, 0) = dEa;
    deGeo(1, 1) = -0.5 * dEa;
    deGeo(2, 2) = -0.5 * dEa;

    double epsA = 0.0;
    auto writeRow = [&]() {
        const PQ pq = getCompressivePQ(pt);
        // Total stress path for constant radial total stress: p_tot = pStart + q / 3
        const double pTot = pStart + pq.q / 3.0;
        const double du = pTot - pq.p;
        out << epsA << "," << 0.0 << "," << pq.p * 1e-3 << "," << pq.q * 1e-3 << ","
            << du * 1e-3 << "," << mat.getParticleP0(&pt) * 1e-3 << "\n";
    };

    writeRow();
    for (int i = 0; i < nSteps; ++i) {
        pt.setStrainIncrement(-deGeo);
        mat.updateStress(&pt);
        epsA += dEa;
        writeRow();
    }
}

template <typename MatType>
void runDrainedTriaxial(const std::string& outPath, double pStart, double maxEpsA, int nSteps) {
    MatType mat(1, kDensity, kPoisson, kLambda, kKappa, kM, kM, kNu0, kP0Init);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-pStart * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    std::ofstream out(outPath);
    out << std::setprecision(10);
    out << "eps_a,eps_v,p_kPa,q_kPa,p0_kPa\n";

    const double sigmaRTarget = pStart; // compression-positive constant cell pressure
    const double dEa = maxEpsA / nSteps;
    double epsA = 0.0;
    double epsV = 0.0;

    auto writeRow = [&]() {
        const PQ pq = getCompressivePQ(pt);
        out << epsA << "," << epsV << "," << pq.p * 1e-3 << "," << pq.q * 1e-3 << ","
            << mat.getParticleP0(&pt) * 1e-3 << "\n";
    };

    writeRow();

    for (int i = 0; i < nSteps; ++i) {
        const Matrix3d stress0 = pt.getStress();
        const double p0Old = mat.getParticleP0(&pt);

        auto evalSigmaR = [&](double dEr) -> double {
            pt.setStress(stress0);
            pt.setInternalVariable(0, p0Old);
            Matrix3d deGeo = Matrix3d::Zero();
            deGeo(0, 0) = dEa;
            deGeo(1, 1) = dEr;
            deGeo(2, 2) = dEr;
            pt.setStrainIncrement(-deGeo);
            mat.updateStress(&pt);
            return -pt.getStress()(1, 1);
        };

        // Secant solve for lateral strain dEr enforcing sigma_r = sigmaRTarget
        double er0 = -kPoisson * dEa;
        double er1 = er0 - 0.1 * dEa;
        double f0 = evalSigmaR(er0) - sigmaRTarget;
        double f1 = evalSigmaR(er1) - sigmaRTarget;

        double erBest = er0;
        double fBest = std::abs(f0);
        if (std::abs(f1) < fBest) {
            erBest = er1;
            fBest = std::abs(f1);
        }

        for (int it = 0; it < 20; ++it) {
            if (fBest <= 1.0e-5 * sigmaRTarget) break;
            const double df = f1 - f0;
            if (std::abs(df) < 1.0e-12 * sigmaRTarget) break;
            double erNext = er1 - f1 * (er1 - er0) / df;
            // Keep step reasonable
            erNext = std::clamp(erNext, -5.0 * dEa, 5.0 * dEa);
            const double fNext = evalSigmaR(erNext) - sigmaRTarget;
            if (std::abs(fNext) < fBest) {
                erBest = erNext;
                fBest = std::abs(fNext);
            }
            er0 = er1; f0 = f1;
            er1 = erNext; f1 = fNext;
        }

        // Apply converged radial strain cleanly from step start
        (void)evalSigmaR(erBest);
        epsA += dEa;
        epsV += dEa + 2.0 * erBest;
        writeRow();
    }
}

} // namespace

int main() {
    const std::filesystem::path outDir = "results";
    std::filesystem::create_directories(outDir);

    std::cout << "Running Cam-Clay single-point verifications...\n";

    // 1) Isotropic compression / unloading / reloading
    runIsotropic<CamClay>("MCC", (outDir / "mcc_isotropic.csv").string());
    runIsotropic<OriginalCamClay>("OCC", (outDir / "occ_isotropic.csv").string());

    // 2) Drained triaxial compression (NC: OCR=1, OC: OCR=5)
    runDrainedTriaxial<CamClay>((outDir / "mcc_drained_nc.csv").string(), 100.0e3, 0.25, 250);
    runDrainedTriaxial<CamClay>((outDir / "mcc_drained_oc.csv").string(), 20.0e3, 0.20, 250);
    runDrainedTriaxial<OriginalCamClay>((outDir / "occ_drained_nc.csv").string(), 100.0e3, 0.25, 250);
    runDrainedTriaxial<OriginalCamClay>((outDir / "occ_drained_oc.csv").string(), 20.0e3, 0.20, 250);

    // 3) Undrained triaxial compression (NC: OCR=1, OC: OCR=5)
    runUndrainedTriaxial<CamClay>((outDir / "mcc_undrained_nc.csv").string(), 100.0e3, 0.25, 250);
    runUndrainedTriaxial<CamClay>((outDir / "mcc_undrained_oc.csv").string(), 20.0e3, 0.20, 250);
    runUndrainedTriaxial<OriginalCamClay>((outDir / "occ_undrained_nc.csv").string(), 100.0e3, 0.25, 250);
    runUndrainedTriaxial<OriginalCamClay>((outDir / "occ_undrained_oc.csv").string(), 20.0e3, 0.20, 250);

    std::cout << "Done. CSV files written to examples/verification/cam-clay/results/\n";
    return 0;
}
