// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Materials/CASM.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include "Eigen/LU"

using Eigen::Matrix3d;

namespace {
constexpr double kSqrt3 = 1.73205080756887729352;
}

CASM::CASM(int id,
           double density,
           double poisson_,
           double lambda_,
           double kappa_,
           double Mc_,
           double Me_,
           double nu0_,
           double initialp0_,
           double r_,
           double n_)
    : Material(id, density, 0.0, Material::MaterialType::CASM),
      poisson(poisson_),
      lambda(lambda_),
      kappa(kappa_),
      Mc(Mc_),
      Me(Me_),
      nu0(nu0_),
      initialp0(initialp0_),
      spacingRatio(r_),
      stressStateExponent(n_) {
    if (this->Mc <= 0.0) { throw std::invalid_argument("CASM: Mc must be positive."); }
    if (this->Me <= 0.0) { throw std::invalid_argument("CASM: Me must be positive."); }
    if (this->lambda <= 0.0) { throw std::invalid_argument("CASM: lambda must be positive."); }
    if (this->kappa <= 0.0) { throw std::invalid_argument("CASM: kappa must be positive."); }
    if (this->lambda <= this->kappa) { throw std::invalid_argument("CASM requires lambda > kappa."); }
    if (this->poisson < 0.0 || this->poisson >= 0.5) {
        throw std::invalid_argument("CASM: Poisson's ratio must satisfy 0 <= nu < 0.5.");
    }
    if (this->nu0 <= 1.0) { throw std::invalid_argument("CASM: initial specific volume nu0 must be greater than 1."); }
    if (this->initialp0 <= 0.0) { throw std::invalid_argument("CASM: initial preconsolidation pressure p0 must be positive."); }
    if (this->spacingRatio <= 1.0) { throw std::invalid_argument("CASM: spacing ratio r must be greater than 1."); }
    if (this->stressStateExponent <= 0.0) { throw std::invalid_argument("CASM: stress-state coefficient n must be positive."); }

    this->Kbar0 = this->nu0 / this->kappa;
    this->Gbar0 = 3.0 * (1.0 - 2.0 * this->poisson) * this->Kbar0 / (2.0 * (1.0 + this->poisson));
    this->C1 = this->nu0 / (this->lambda - this->kappa);
    this->lnR = std::log(this->spacingRatio);
    this->xiR = (this->lambda - this->kappa) * this->lnR;
    this->lodeRatio = this->Me / this->Mc;
    this->isotropicMeridian = (std::abs(this->Me - this->Mc) <= 1.0e-12 * this->Mc);

    this->zeroTolerance = 1.0e-10;
    this->isotropicPathTolerance = 1.0e-8;
    this->tolStress = 1.0e-10;
    this->tolP0 = 1.0e-10;
    this->tolPhi = 1.0e-10;
    this->maxNewtonIter = 60;
    this->maxSubStepLevel = 12;
}

CASM::~CASM() {}

double CASM::preconsolidationFromStateParameter(double p,
                                                double xi0,
                                                double lambda,
                                                double kappa,
                                                double r) {
    if (p <= 0.0 || lambda <= kappa || r <= 1.0) {
        throw std::invalid_argument("CASM: invalid arguments for preconsolidationFromStateParameter.");
    }
    const double lnR = std::log(r);
    const double xiR = (lambda - kappa) * lnR;
    return p * std::exp((1.0 - xi0 / xiR) * lnR);
}

double CASM::computeAverageShearModulus(double pOld, double x) const {
    return Gbar0 * pOld * ((std::abs(x) < 1.0e-14) ? (1.0 + 0.5 * x) : (std::expm1(x) / x));
}

CASM::StressState CASM::computeStressState(const Matrix3d& stress) const {
    StressState state;
    state.stress = stress;
    state.p = stress.trace() / 3.0;
    state.stressDev = stress - state.p * Matrix3d::Identity();
    state.J = std::sqrt(0.5 * state.stressDev.squaredNorm());
    state.q = kSqrt3 * state.J;
    state.eta = (state.p > 0.0) ? (state.q / state.p) : 0.0;
    state.hydrostatic = (state.J <= zeroTolerance * std::max(1.0, std::abs(state.p)));

    state.sin3Alpha = 0.0;
    if (!state.hydrostatic) {
        const double s3 = (state.stressDev * state.stressDev * state.stressDev).trace() / 3.0;
        const double J3 = state.J * state.J * state.J;
        state.sin3Alpha = std::clamp(1.5 * kSqrt3 * s3 / J3, -1.0, 1.0);
    }
    const double denG = 1.0 + lodeRatio - (1.0 - lodeRatio) * state.sin3Alpha;
    const double g = isotropicMeridian ? 1.0 : (2.0 * lodeRatio / denG);
    state.M = g * Mc;
    return state;
}

double CASM::computeYieldFunction(const StressState& state, double p0) const {
    if (state.p <= 0.0 || p0 <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double ratio = std::max(0.0, state.q / (state.M * state.p));
    // Yu (1998) Eqs. 12 & 26: (eta / M)^n + ln(p / p0) / ln(r) = 0
    return std::pow(ratio, stressStateExponent) + std::log(state.p / p0) / lnR;
}

double CASM::computeDilatancy(double eta, double M) const {
    // Rowe's stress-dilatancy relation (Yu 1998 Eq. 27):
    //   d = 9 * (M - eta) / (9 + 3*M - 2*M*eta)
    const double denom = 9.0 + 3.0 * M - 2.0 * M * eta;
    if (denom <= 1.0e-8) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return 9.0 * (M - eta) / denom;
}

CASM::IntegrationResult CASM::solveIsotropicPlasticStep(const StressState& oldState,
                                                        const Matrix3d& de,
                                                        double p0Old) const {
    const double deVol = de.trace();
    const double deVolPlastic = (std::log(oldState.p / p0Old) + Kbar0 * deVol) / (Kbar0 + C1);
    const double p0New = p0Old * std::exp(C1 * deVolPlastic);
    return {p0New * Matrix3d::Identity(), p0New, deVolPlastic, true};
}

bool CASM::solveReturnMappingIsotropicM(const StressState& oldState,
                                        const Matrix3d& de,
                                        double p0Old,
                                        const StressState& trialState,
                                        IntegrationResult& result) const {
    const double deVol = de.trace();
    const Matrix3d deDev = de - (deVol / 3.0) * Matrix3d::Identity();
    const double pOld = oldState.p;
    const double M = Mc;
    const double lnP0Old = std::log(p0Old);

    auto evalResiduals = [&](double p, double q, double dl, double& p0Out,
                             Matrix3d& sStarOut, double& qStarOut) -> Eigen::Vector3d {
        const double eta = q / p;
        const double d = computeDilatancy(eta, M);
        if (!std::isfinite(d)) {
            return Eigen::Vector3d::Constant(std::numeric_limits<double>::quiet_NaN());
        }
        const double p0 = p0Old * std::exp(C1 * dl * d);
        p0Out = p0;

        const double x = Kbar0 * (deVol - dl * d);
        if (std::abs(x) > 50.0 || std::abs(C1 * dl * d) > 50.0) {
            return Eigen::Vector3d::Constant(std::numeric_limits<double>::quiet_NaN());
        }
        const double pEl = pOld * std::exp(x);
        const double Gave = computeAverageShearModulus(pOld, x);
        sStarOut = oldState.stressDev + 2.0 * Gave * deDev;
        qStarOut = kSqrt3 * std::sqrt(0.5 * sStarOut.squaredNorm());

        const double ratio = std::max(0.0, eta / M);
        const double Rp = p - pEl;
        const double Rq = q - (qStarOut - 3.0 * Gave * dl);
        const double Rf = std::pow(ratio, stressStateExponent) + (std::log(p) - (lnP0Old + C1 * dl * d)) / lnR;
        return Eigen::Vector3d(Rp, Rq, Rf);
    };

    // Reference stress scale keeps Jacobian well-conditioned across clay/sand regimes
    const double pRef = std::max(p0Old, oldState.p);
    double p = std::max(trialState.p, zeroTolerance * pRef);
    double q = std::max(trialState.q, zeroTolerance * pRef);
    double dl = 0.0;

    const Eigen::Vector3d rowScale(1.0 / pRef, 1.0 / pRef, 1.0);
    const double colScale[3] = {pRef, pRef, 1.0};

    for (int iter = 0; iter < maxNewtonIter; ++iter) {
        if (!(p > 0.0) || !(q >= 0.0)) {
            return false;
        }
        double p0 = p0Old, qStar = 0.0;
        Matrix3d sStar = Matrix3d::Zero();
        const Eigen::Vector3d R = evalResiduals(p, q, dl, p0, sStar, qStar);
        if (!R.allFinite()) {
            return false;
        }

        const bool converged =
            std::abs(R(0)) <= tolStress * std::max(p, pRef) &&
            std::abs(R(1)) <= tolStress * std::max(std::max(q, qStar), pRef) &&
            std::abs(R(2)) <= tolPhi;

        if (converged) {
            if (dl < -zeroTolerance || q < -tolStress * pRef) {
                return false;
            }
            Matrix3d sNew = Matrix3d::Zero();
            if (q > 0.0 && qStar > zeroTolerance * pRef) {
                sNew = (q / qStar) * sStar;
            }
            result = {sNew + p * Matrix3d::Identity(), p0, std::max(0.0, dl), true};
            return true;
        }

        // Dimensionless Jacobian via central differences on (p/pRef, q/pRef, dl)
        Eigen::Matrix3d J = Eigen::Matrix3d::Zero();
        const double vals[3] = {p, q, dl};
        for (int col = 0; col < 3; ++col) {
            const double h = 1.0e-7 * std::max(1.0, std::abs(vals[col] / colScale[col])) * colScale[col];
            double vp[3] = {vals[0], vals[1], vals[2]};
            double vm[3] = {vals[0], vals[1], vals[2]};
            vp[col] += h;
            vm[col] -= h;
            if (vp[0] <= 0.0 || vm[0] <= 0.0 || vm[1] < 0.0) {
                // One-sided forward difference when q is near 0
                if (col == 1 && vm[1] < 0.0) {
                    double tp0, tqs;
                    Matrix3d tss;
                    const Eigen::Vector3d RpVec = evalResiduals(vp[0], vp[1], vp[2], tp0, tss, tqs);
                    if (!RpVec.allFinite()) { return false; }
                    J.col(col) = rowScale.cwiseProduct((RpVec - R) / h) * colScale[col];
                    continue;
                }
                return false;
            }
            double tp0, tqs;
            Matrix3d tss;
            const Eigen::Vector3d RpVec = evalResiduals(vp[0], vp[1], vp[2], tp0, tss, tqs);
            const Eigen::Vector3d RmVec = evalResiduals(vm[0], vm[1], vm[2], tp0, tss, tqs);
            if (!RpVec.allFinite() || !RmVec.allFinite()) {
                return false;
            }
            J.col(col) = rowScale.cwiseProduct((RpVec - RmVec) / (2.0 * h)) * colScale[col];
        }

        const Eigen::FullPivLU<Eigen::Matrix3d> lu(J);
        if (!lu.isInvertible()) {
            return false;
        }
        const Eigen::Vector3d dScaled = lu.solve(-rowScale.cwiseProduct(R));
        if (!dScaled.allFinite()) {
            return false;
        }

        double step = 1.0;
        const double dp = dScaled(0) * colScale[0];
        const double dq = dScaled(1) * colScale[1];
        const double ddl = dScaled(2) * colScale[2];
        while (step > 1.0e-4) {
            const double pCand = p + step * dp;
            const double qCand = std::max(0.0, q + step * dq);
            if (pCand > 1.0e-12 * pRef && std::isfinite(computeDilatancy(qCand / pCand, M))) {
                break;
            }
            step *= 0.5;
        }
        p += step * dp;
        q = std::max(0.0, q + step * dq);
        dl += step * ddl;
    }
    return false;
}

bool CASM::solveReturnMappingGeneral(const StressState& oldState,
                                     const Matrix3d& de,
                                     double p0Old,
                                     const StressState& trialState,
                                     IntegrationResult& result) const {
    const double deVol = de.trace();
    const Matrix3d deDev = de - (deVol / 3.0) * Matrix3d::Identity();
    const Matrix3d I = Matrix3d::Identity();
    const double pRef = std::max(p0Old, oldState.p);

    auto evalResiduals = [&](const Vector8d& x) -> Vector8d {
        const Matrix3d stress = vectorToTensor(x.head<6>());
        const double p0 = x(6);
        const double dl = x(7);
        const StressState st = computeStressState(stress);
        if (st.p <= 0.0 || p0 <= 0.0) {
            return Vector8d::Constant(std::numeric_limits<double>::quiet_NaN());
        }
        const double d = computeDilatancy(st.eta, st.M);
        if (!std::isfinite(d)) {
            return Vector8d::Constant(std::numeric_limits<double>::quiet_NaN());
        }
        // Non-associated Rowe plastic potential direction in 3D:
        //   r_p = d, r_d = (3 / (2 q)) * s
        Matrix3d rDev = Matrix3d::Zero();
        if (!st.hydrostatic && st.q > zeroTolerance * pRef) {
            rDev = (1.5 / st.q) * st.stressDev;
        }
        const double volEx = Kbar0 * (deVol - dl * d);
        const double Gave = computeAverageShearModulus(oldState.p, volEx);
        const Matrix3d stressEl = oldState.stressDev + 2.0 * Gave * (deDev - dl * rDev)
                                  + oldState.p * std::exp(volEx) * I;
        const double p0Hard = p0Old * std::exp(C1 * dl * d);
        const double fVal = computeYieldFunction(st, p0);

        Vector8d res;
        res << tensorToVector(stress - stressEl), (p0 - p0Hard), fVal;
        return res;
    };

    Vector8d x;
    x << tensorToVector(trialState.stress), p0Old, 0.0;

    const Vector8d rowScale = (Vector8d() << Vector6d::Constant(1.0 / pRef), 1.0 / pRef, 1.0).finished();
    const Vector8d colScale = (Vector8d() << Vector6d::Constant(pRef), pRef, 1.0).finished();

    for (int iter = 0; iter < maxNewtonIter; ++iter) {
        const Vector8d R = evalResiduals(x);
        if (!R.allFinite()) {
            return false;
        }
        const Matrix3d stress = vectorToTensor(x.head<6>());
        const double p0 = x(6);
        const double dl = x(7);
        const bool converged =
            vectorToTensor(R.head<6>()).norm() <= tolStress * std::max(stress.norm(), pRef) &&
            std::abs(R(6)) <= tolP0 * std::max(p0, pRef) &&
            std::abs(R(7)) <= tolPhi;

        if (converged) {
            if (dl < -zeroTolerance) {
                return false;
            }
            result = {stress, p0, std::max(0.0, dl), true};
            return true;
        }

        Matrix8d J = Matrix8d::Zero();
        for (int col = 0; col < 8; ++col) {
            const double h = 1.0e-7 * std::max(1.0, std::abs(x(col) / colScale(col))) * colScale(col);
            Vector8d xp = x;
            Vector8d xm = x;
            xp(col) += h;
            xm(col) -= h;
            const Vector8d Rp = evalResiduals(xp);
            const Vector8d Rm = evalResiduals(xm);
            if (!Rp.allFinite() || !Rm.allFinite()) {
                return false;
            }
            J.col(col) = rowScale.cwiseProduct((Rp - Rm) / (2.0 * h)) * colScale(col);
        }

        const Eigen::FullPivLU<Matrix8d> lu(J);
        if (!lu.isInvertible()) {
            return false;
        }
        const Vector8d dxScaled = lu.solve(-rowScale.cwiseProduct(R));
        if (!dxScaled.allFinite()) {
            return false;
        }

        const Vector8d dx = colScale.cwiseProduct(dxScaled);
        double step = 1.0;
        while (step > 1.0e-4) {
            const Vector8d cand = x + step * dx;
            const Matrix3d cs = vectorToTensor(cand.head<6>());
            if (cs.trace() > 0.0 && cand(6) > 0.0) {
                break;
            }
            step *= 0.5;
        }
        x += step * dx;
    }
    return false;
}

CASM::IntegrationResult CASM::integrateStep(const Matrix3d& stressOld,
                                            const Matrix3d& de,
                                            double p0Old,
                                            int subStepLevel) const {
    const StressState oldState = computeStressState(stressOld);
    if (!(oldState.p > 0.0)) {
        throw std::invalid_argument("CASM requires strictly compressive mean effective stress (p > 0).");
    }

    // Exact nonlinear hypoelastic predictor
    const double deVol = de.trace();
    const Matrix3d deDev = de - (deVol / 3.0) * Matrix3d::Identity();
    const double x = Kbar0 * deVol;
    const double Gave = computeAverageShearModulus(oldState.p, x);
    const Matrix3d trialStress = oldState.stressDev + 2.0 * Gave * deDev
                                 + oldState.p * std::exp(x) * Matrix3d::Identity();
    const StressState trialState = computeStressState(trialStress);
    const double fTrial = computeYieldFunction(trialState, p0Old);

    if (fTrial <= tolPhi) {
        return {trialStress, p0Old, 0.0, false};
    }

    // Exact closed-form isotropic plastic loading path (q = 0)
    const double deDevNorm = std::sqrt(0.5 * deDev.squaredNorm());
    const bool isotropicPath = oldState.hydrostatic &&
                               (deDevNorm <= isotropicPathTolerance * std::max(1.0, std::abs(deVol)));
    if (isotropicPath && trialState.p > p0Old) {
        return solveIsotropicPlasticStep(oldState, de, p0Old);
    }

    IntegrationResult result;
    const bool ok = isotropicMeridian
        ? solveReturnMappingIsotropicM(oldState, de, p0Old, trialState, result)
        : solveReturnMappingGeneral(oldState, de, p0Old, trialState, result);
    if (ok) {
        return result;
    }

    if (subStepLevel >= maxSubStepLevel) {
        throw std::runtime_error("CASM return mapping failed to converge after maximum substepping.");
    }
    const Matrix3d halfDe = 0.5 * de;
    const IntegrationResult r1 = integrateStep(stressOld, halfDe, p0Old, subStepLevel + 1);
    const IntegrationResult r2 = integrateStep(r1.stress, halfDe, r1.p0, subStepLevel + 1);
    return {r2.stress, r2.p0, r1.deltaLambda + r2.deltaLambda, r1.plastic || r2.plastic};
}

void CASM::initializeParticle(Particle* particle) const {
    if (particle == nullptr) {
        throw std::invalid_argument("CASM: particle pointer is null.");
    }
    particle->initializeInternalVariables(index(InternalVariable::count));
    particle->setInternalVariable(index(InternalVariable::p0), initialp0);

    const StressState state0 = computeStressState(-particle->getStress());
    if (state0.p > 0.0 && computeYieldFunction(state0, initialp0) > zeroTolerance) {
        throw std::invalid_argument("CASM: initial stress state lies outside the yield surface.");
    }
}

void CASM::updateStress(Particle* particle) const {
    if (particle == nullptr) {
        throw std::invalid_argument("CASM: particle pointer is null.");
    }
    if (particle->getNumberOfInternalVariables() <= index(InternalVariable::p0)) {
        particle->initializeInternalVariables(index(InternalVariable::count));
        particle->setInternalVariable(index(InternalVariable::p0), initialp0);
    }

    // MPM-Geomechanics uses tension-positive; CASM uses compression-positive
    const Matrix3d stressOld = -particle->getStress();
    const Matrix3d de = -particle->getStrainIncrement();
    const double p0Old = particle->getInternalVariable(index(InternalVariable::p0));

    const IntegrationResult res = integrateStep(stressOld, de, p0Old);

    particle->setStress(-res.stress);
    particle->setInternalVariable(index(InternalVariable::p0), res.p0);
}

double CASM::getSoundSpeed() const {
    const double KRef = Kbar0 * initialp0;
    const double GRef = Gbar0 * initialp0;
    return std::sqrt((KRef + 4.0 * GRef / 3.0) / density);
}

CASM::Vector6d CASM::tensorToVector(const Matrix3d& t) {
    Vector6d v;
    v << t(0, 0), t(1, 1), t(2, 2), t(0, 1), t(1, 2), t(0, 2);
    return v;
}

Matrix3d CASM::vectorToTensor(const Vector6d& v) {
    Matrix3d t;
    t << v(0), v(3), v(5),
         v(3), v(1), v(4),
         v(5), v(4), v(2);
    return t;
}
