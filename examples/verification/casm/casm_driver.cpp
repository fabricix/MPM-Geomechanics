// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team
//
// Single-material-point verification driver for CASM (Yu, 1998):
//   1) Same verification suite as Cam-Clay (isotropic NCL/URL, drained NC/OC,
//      undrained NC/OC) comparing CASM (r=3.0, n=2.0) and CASM-OCC (r=e, n=1.0)
//   2) Yu (1998) paper benchmarks:
//      - London clay (Figs. 8-9): drained & undrained across OCR = 1, 2, 4, 16
//      - Very loose Ottawa sand (Fig. 20): undrained static liquefaction

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include "Materials/CASM.h"
#include "Particle/Particle.h"

namespace {

constexpr double kSqrt3 = 1.73205080756887729352;
constexpr double kDensity = 2650.0;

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

void runIsotropic(const std::string& outPath, double nu, double lambda, double kappa,
                  double M, double nu0, double p0Init, double r, double n) {
    CASM mat(1, kDensity, nu, lambda, kappa, M, M, nu0, p0Init, r, n);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-p0Init * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    std::ofstream out(outPath);
    out << std::setprecision(10) << "phase,eps_v,p_kPa,q_kPa,p0_kPa,v_spec\n";

    double epsV = 0.0;
    auto writeRow = [&](const char* phase) {
        const PQ pq = getCompressivePQ(pt);
        const double vSpec = nu0 * (1.0 - epsV);
        out << phase << "," << epsV << "," << pq.p * 1e-3 << "," << pq.q * 1e-3 << ","
            << mat.getParticleP0(&pt) * 1e-3 << "," << vSpec << "\n";
    };

    auto applyVolStep = [&](double dEv, const char* phase) {
        pt.setStrainIncrement(-(dEv / 3.0) * Matrix3d::Identity());
        mat.updateStress(&pt);
        epsV += dEv;
        writeRow(phase);
    };

    writeRow("init");
    const double dEvLoad = (lambda / nu0) * std::log(4.0);
    for (int i = 0; i < 60; ++i) applyVolStep(dEvLoad / 60.0, "load_ncl");
    const double dEvUnload = -(kappa / nu0) * std::log(4.0);
    for (int i = 0; i < 40; ++i) applyVolStep(dEvUnload / 40.0, "unload_url");
    for (int i = 0; i < 40; ++i) applyVolStep(-dEvUnload / 40.0, "reload_url");
    const double dEvReloadNcl = (lambda / nu0) * std::log(1.5);
    for (int i = 0; i < 40; ++i) applyVolStep(dEvReloadNcl / 40.0, "reload_ncl");
}

void runUndrainedTriaxial(const std::string& outPath, double nu, double lambda, double kappa,
                          double M, double nu0, double p0Init, double r, double n,
                          double pStart, double maxEpsA, int nSteps) {
    CASM mat(1, kDensity, nu, lambda, kappa, M, M, nu0, p0Init, r, n);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-pStart * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    std::ofstream out(outPath);
    out << std::setprecision(10) << "eps_a,eps_v,p_kPa,q_kPa,du_kPa,p0_kPa\n";

    const double dEa = maxEpsA / nSteps;
    Matrix3d deGeo = Matrix3d::Zero();
    deGeo(0, 0) = dEa;
    deGeo(1, 1) = -0.5 * dEa;
    deGeo(2, 2) = -0.5 * dEa;

    double epsA = 0.0;
    auto writeRow = [&]() {
        const PQ pq = getCompressivePQ(pt);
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

void runDrainedTriaxial(const std::string& outPath, double nu, double lambda, double kappa,
                        double M, double nu0, double p0Init, double r, double n,
                        double pStart, double maxEpsA, int nSteps) {
    CASM mat(1, kDensity, nu, lambda, kappa, M, M, nu0, p0Init, r, n);
    Particle pt(Vector3d::Zero(), &mat, Vector3d::Constant(0.5));
    pt.setStress(-pStart * Matrix3d::Identity());
    mat.initializeParticle(&pt);

    std::ofstream out(outPath);
    out << std::setprecision(10) << "eps_a,eps_v,p_kPa,q_kPa,p0_kPa\n";

    const double sigmaRTarget = pStart;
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

        double er0 = -nu * dEa;
        double er1 = er0 - 0.1 * dEa;
        double f0 = evalSigmaR(er0) - sigmaRTarget;
        double f1 = evalSigmaR(er1) - sigmaRTarget;

        double erBest = er0;
        double fBest = std::abs(f0);
        if (std::abs(f1) < fBest) { erBest = er1; fBest = std::abs(f1); }

        for (int it = 0; it < 20; ++it) {
            if (fBest <= 1.0e-5 * sigmaRTarget) break;
            const double df = f1 - f0;
            if (std::abs(df) < 1.0e-12 * sigmaRTarget) break;
            double erNext = std::clamp(er1 - f1 * (er1 - er0) / df, -5.0 * dEa, 5.0 * dEa);
            const double fNext = evalSigmaR(erNext) - sigmaRTarget;
            if (std::abs(fNext) < fBest) { erBest = erNext; fBest = std::abs(fNext); }
            er0 = er1; f0 = f1;
            er1 = erNext; f1 = fNext;
        }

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

    std::cout << "Running CASM single-point verifications...\n";

    // 1) Shared Cam-Clay comparison parameters (nu=0.30, lambda=0.15, kappa=0.03, M=1.20, nu0=2.00, p0=100 kPa)
    const double nu = 0.30, lam = 0.15, kap = 0.03, M = 1.20, nu0 = 2.00, p0 = 100.0e3;

    // CASM with r=3.0, n=2.0
    runIsotropic((outDir / "casm_isotropic.csv").string(), nu, lam, kap, M, nu0, p0, 3.0, 2.0);
    runDrainedTriaxial((outDir / "casm_drained_nc.csv").string(), nu, lam, kap, M, nu0, p0, 3.0, 2.0, 100.0e3, 0.25, 250);
    runDrainedTriaxial((outDir / "casm_drained_oc.csv").string(), nu, lam, kap, M, nu0, p0, 3.0, 2.0, 20.0e3, 0.20, 250);
    runUndrainedTriaxial((outDir / "casm_undrained_nc.csv").string(), nu, lam, kap, M, nu0, p0, 3.0, 2.0, 100.0e3, 0.25, 250);
    runUndrainedTriaxial((outDir / "casm_undrained_oc.csv").string(), nu, lam, kap, M, nu0, p0, 3.0, 2.0, 20.0e3, 0.20, 250);

    // CASM with r=e, n=1.0 (exact OCC yield surface recovery)
    const double e = std::exp(1.0);
    runUndrainedTriaxial((outDir / "casm_occ_undrained_nc.csv").string(), nu, lam, kap, M, nu0, p0, e, 1.0, 100.0e3, 0.25, 250);

    // 2) Yu (1998) London clay benchmark (Figs. 8-9): lambda=0.161, kappa=0.062, nu=0.3, M=0.888, r=3.0, n=2.0
    const double lcLam = 0.161, lcKap = 0.062, lcM = 0.888, lcNu0 = 2.0, lcP0 = 1000.0e3;
    for (int ocr : {1, 2, 4, 16}) {
        const double pStart = lcP0 / static_cast<double>(ocr);
        runDrainedTriaxial((outDir / ("london_drained_ocr" + std::to_string(ocr) + ".csv")).string(),
                           0.3, lcLam, lcKap, lcM, lcNu0, lcP0, 3.0, 2.0, pStart, 0.15, 200);
        runUndrainedTriaxial((outDir / ("london_undrained_ocr" + std::to_string(ocr) + ".csv")).string(),
                             0.3, lcLam, lcKap, lcM, lcNu0, lcP0, 3.0, 2.0, pStart, 0.15, 200);
    }

    // 3) Yu (1998) very loose Ottawa sand (Fig. 20): nu0=1.793, p=475 kPa, Gamma=1.864, xi_R=xi_0, n=3.0
    const double osLam = 0.0168, osKap = 0.005, osM = 1.19, osNu0 = 1.793, osGamma = 1.864, osP = 475.0e3;
    const double osXi0 = osNu0 + osLam * std::log(osP * 1e-3) - osGamma;
    const double osR = std::exp(osXi0 / (osLam - osKap));
    runUndrainedTriaxial((outDir / "ottawa_fig20.csv").string(),
                         0.3, osLam, osKap, osM, osNu0, osP, osR, 3.0, osP, 0.05, 250);

    // 4) Yu (1998) remoulded Weald clay (Figs. 13-16, Bishop & Henkel 1957):
    //    lambda=0.093, kappa=0.025, nu=0.3, M=0.9, xi_R=0.0679 (r=2.714), n=4.5
    //    Also compute Original Cam-Clay baseline (r=e, n=1.0) matching Yu (1998) Figs. 13-16.
    const double wcLam = 0.093, wcKap = 0.025, wcM = 0.9, wcR = std::exp(0.0679 / (wcLam - wcKap)), wcN = 4.5;
    // NC (OCR=1): nu0=1.632, p'0=207 kPa
    runDrainedTriaxial((outDir / "weald_casm_nc_drained.csv").string(),
                       0.3, wcLam, wcKap, wcM, 1.632, 207.0e3, wcR, wcN, 207.0e3, 0.20, 250);
    runDrainedTriaxial((outDir / "weald_occ_nc_drained.csv").string(),
                       0.3, wcLam, wcKap, wcM, 1.632, 207.0e3, e, 1.0, 207.0e3, 0.20, 250);
    runUndrainedTriaxial((outDir / "weald_casm_nc_undrained.csv").string(),
                         0.3, wcLam, wcKap, wcM, 1.632, 207.0e3, wcR, wcN, 207.0e3, 0.20, 250);
    runUndrainedTriaxial((outDir / "weald_occ_nc_undrained.csv").string(),
                         0.3, wcLam, wcKap, wcM, 1.632, 207.0e3, e, 1.0, 207.0e3, 0.20, 250);
    // Heavily OC (nominal OCR=24): nu0=1.617, p'0=34.5 kPa, Gamma=2.06
    // Yu (1998) derives preconsolidation pressure from the measured state parameter xi0:
    //   xi0 = nu0 + lambda * ln(p'[kPa]) - Gamma = -0.1137  =>  p0 ~ 498 kPa
    const double wcGamma = 2.06, wcNu0Oc = 1.617, wcPOc = 34.5e3;
    const double wcXi0Oc = wcNu0Oc + wcLam * std::log(wcPOc * 1e-3) - wcGamma;
    const double wcP0CasmOc = CASM::preconsolidationFromStateParameter(wcPOc, wcXi0Oc, wcLam, wcKap, wcR);
    const double wcP0OccOc = CASM::preconsolidationFromStateParameter(wcPOc, wcXi0Oc, wcLam, wcKap, e);
    runDrainedTriaxial((outDir / "weald_casm_oc_drained.csv").string(),
                       0.3, wcLam, wcKap, wcM, wcNu0Oc, wcP0CasmOc, wcR, wcN, wcPOc, 0.20, 250);
    runDrainedTriaxial((outDir / "weald_occ_oc_drained.csv").string(),
                       0.3, wcLam, wcKap, wcM, wcNu0Oc, wcP0OccOc, e, 1.0, wcPOc, 0.20, 250);
    runUndrainedTriaxial((outDir / "weald_casm_oc_undrained.csv").string(),
                         0.3, wcLam, wcKap, wcM, wcNu0Oc, wcP0CasmOc, wcR, wcN, wcPOc, 0.20, 250);
    runUndrainedTriaxial((outDir / "weald_occ_oc_undrained.csv").string(),
                         0.3, wcLam, wcKap, wcM, wcNu0Oc, wcP0OccOc, e, 1.0, wcPOc, 0.20, 250);

    std::cout << "Done. CSV files written to examples/verification/casm/results/\n";
    return 0;
}
