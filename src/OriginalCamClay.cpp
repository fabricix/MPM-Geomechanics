// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include "Materials/OriginalCamClay.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include "Eigen/LU"

using Eigen::Matrix3d;

namespace {
constexpr double kSqrt3 = 1.73205080756887729352;
}

OriginalCamClay::OriginalCamClay(int id,
                                 double density,
                                 double poisson_,
                                 double lambda_,
                                 double kappa_,
                                 double Mc_,
                                 double Me_,
                                 double nu0_,
                                 double initialp0_)
    : Material(id, density, 0.0, Material::MaterialType::ORIGINALCAMCLAY),
      poisson(poisson_),
      lambda(lambda_),
      kappa(kappa_),
      Mc(Mc_),
      Me(Me_),
      nu0(nu0_),
      initialp0(initialp0_) {
    if (this->Mc <= 0.0) { throw std::invalid_argument("Mc must be positive."); }
    if (this->Me <= 0.0) { throw std::invalid_argument("Me must be positive."); }
    if (this->lambda <= 0.0) { throw std::invalid_argument("Lambda must be positive."); }
    if (this->kappa <= 0.0) { throw std::invalid_argument("Kappa must be positive."); }
    if (this->lambda <= this->kappa) { throw std::invalid_argument("Original Cam-Clay requires lambda > kappa."); }
    if (this->poisson < 0.0 || this->poisson >= 0.5) {
        throw std::invalid_argument("Poisson's ratio must satisfy 0 <= nu < 0.5.");
    }
    if (this->nu0 <= 1.0) { throw std::invalid_argument("The initial specific volume must be greater than 1."); }
    if (this->initialp0 <= 0.0) { throw std::invalid_argument("The initial preconsolidation pressure must be positive."); }

    this->Kbar0 = this->nu0 / this->kappa;
    this->Gbar0 = 3.0 * (1.0 - 2.0 * this->poisson) * this->Kbar0 / (2.0 * (1.0 + this->poisson));
    this->C1 = this->nu0 / (this->lambda - this->kappa);
    this->n = this->Me / this->Mc;
    this->isotropicMeridian = (std::abs(this->Me - this->Mc) <= 1.0e-12 * this->Mc);

    this->zeroTolerance = 1.0e-10;
    this->isotropicPathTolerance = 1.0e-8;
    this->tolStress = 1.0e-10;
    this->tolP0 = 1.0e-10;
    this->tolPhi = 1.0e-10;
    this->maxNewtonIter = 50;
    this->maxSubStepLevel = 10;
}

OriginalCamClay::~OriginalCamClay() {}

double OriginalCamClay::computeAverageShearModulus(double pOld, double x) const {
    return Gbar0 * pOld * ((std::abs(x) < 1.0e-14) ? (1.0 + 0.5 * x) : (std::expm1(x) / x));
}

OriginalCamClay::StressState OriginalCamClay::computeStressState(const Matrix3d& stress) const {
    StressState state;
    state.stress = stress;
    state.p = stress.trace() / 3.0;
    state.stressDev = stress - state.p * Matrix3d::Identity();
    state.J = std::sqrt(0.5 * state.stressDev.squaredNorm());
    state.q = kSqrt3 * state.J;
    state.hydrostatic = (state.J <= zeroTolerance * std::max(1.0, std::abs(state.p)));

    state.sin3Alpha = 0.0;
    if (!state.hydrostatic) {
        const double s3 = (state.stressDev * state.stressDev * state.stressDev).trace() / 3.0;
        const double J3 = state.J * state.J * state.J;
        state.sin3Alpha = std::clamp(1.5 * kSqrt3 * s3 / J3, -1.0, 1.0);
    }
    state.cos3Alpha = std::sqrt(std::max(0.0, 1.0 - state.sin3Alpha * state.sin3Alpha));
    state.denG = 1.0 + n - (1.0 - n) * state.sin3Alpha;
    const double g = isotropicMeridian ? 1.0 : (2.0 * n / state.denG);
    state.M = g * Mc;
    return state;
}

double OriginalCamClay::computeMFromStress(const Matrix3d& stress) const {
    return isotropicMeridian ? Mc : computeStressState(stress).M;
}

double OriginalCamClay::computeYieldFunction(const StressState& state, double p0) const {
    if (state.p <= 0.0 || p0 <= 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return state.q / state.M + state.p * std::log(state.p / p0);
}

Matrix3d OriginalCamClay::computeYieldGradient(const StressState& state, double p0) const {
    const Matrix3d I = Matrix3d::Identity();
    const double rp = 1.0 + std::log(state.p / p0);
    if (state.hydrostatic) {
        return (rp / 3.0) * I;
    }

    // Exact derivative of f = q / M(alpha) + p * ln(p / p0)
    const double invM = 1.0 / state.M;
    const double invJ = 1.0 / state.J;
    const Matrix3d dq_ds = (kSqrt3 * 0.5 * invJ) * state.stressDev;
    Matrix3d r = (rp / 3.0) * I + invM * dq_ds;

    if (!isotropicMeridian && state.cos3Alpha > 1.0e-12) {
        // d(1/M)/d(sin3alpha) = -(1 - n) / (2 * n * Mc)
        const double dInvM_dSin3a = -(1.0 - n) / (2.0 * n * Mc);
        const double J2 = state.J * state.J;
        const double J3 = J2 * state.J;
        // d(sin3alpha)/ds = (3*sqrt(3)/2) * [ (s^2 - (2/3)J^2 I)/J^3 - (3 S3 / J^5) s ]
        const Matrix3d sSqDev = state.stressDev * state.stressDev - (2.0 / 3.0) * J2 * I;
        const Matrix3d dSin3a_ds = (1.5 * kSqrt3 / J3) * sSqDev - (3.0 * state.sin3Alpha / J2) * state.stressDev;
        r += (state.q * dInvM_dSin3a) * dSin3a_ds;
    }

    return r;
}

OriginalCamClay::IntegrationResult OriginalCamClay::solveIsotropicPlasticStep(
    const StressState& oldState,
    const Matrix3d& de,
    double p0Old) const {
    const double deVol = de.trace();
    const double deVolPlastic = (std::log(oldState.p / p0Old) + Kbar0 * deVol) / (Kbar0 + C1);
    const double p0New = p0Old * std::exp(C1 * deVolPlastic);
    const double pNew = p0New;
    // At isotropic apex (q = 0, p = p0), r_p = 1 + ln(1) = 1
    return {pNew * Matrix3d::Identity(), p0New, deVolPlastic, true};
}

bool OriginalCamClay::solveReturnMappingIsotropicM(const StressState& oldState,
                                                   const Matrix3d& de,
                                                   double p0Old,
                                                   const StressState& trialState,
                                                   IntegrationResult& result) const {
    const double deVol = de.trace();
    const Matrix3d deDev = de - (deVol / 3.0) * Matrix3d::Identity();
    const double pOld = oldState.p;
    const double M = Mc;
    const double lnP0Old = std::log(p0Old);

    auto evalResiduals = [&](double p, double q, double dl, double& p0Out, double& rpOut,
                             Matrix3d& sStarOut, double& qStarOut) -> Eigen::Vector3d {
        const double denom = 1.0 + C1 * dl;
        const double lnP = std::log(p);
        const double lnP0 = (lnP0Old + C1 * dl * (1.0 + lnP)) / denom;
        p0Out = std::exp(lnP0);
        rpOut = 1.0 + lnP - lnP0;

        const double x = Kbar0 * (deVol - dl * rpOut);
        const double pEl = pOld * std::exp(x);
        const double Gave = computeAverageShearModulus(pOld, x);
        sStarOut = oldState.stressDev + 2.0 * Gave * deDev;
        qStarOut = kSqrt3 * std::sqrt(0.5 * sStarOut.squaredNorm());

        const double Rp = p - pEl;
        const double Rq = q - (qStarOut - 3.0 * Gave * dl / M);
        const double Rf = q / M + p * (lnP - lnP0);
        return Eigen::Vector3d(Rp, Rq, Rf);
    };

    // Initial guess from trial state (clamped away from p <= 0 / q <= 0 apex)
    double p = std::max(trialState.p, 0.2 * p0Old);
    double q = std::max(trialState.q, zeroTolerance * p0Old);
    double dl = 0.0;

    for (int iter = 0; iter < maxNewtonIter; ++iter) {
        if (!(p > 0.0) || !(1.0 + C1 * dl > 1.0e-12)) {
            return false;
        }
        double p0 = p0Old, rp = 0.0, qStar = 0.0;
        Matrix3d sStar = Matrix3d::Zero();
        const Eigen::Vector3d R = evalResiduals(p, q, dl, p0, rp, sStar, qStar);

        if (!R.allFinite()) {
            return false;
        }

        const bool converged =
            std::abs(R(0)) <= tolStress * std::max(p, p0Old) &&
            std::abs(R(1)) <= tolStress * std::max(std::max(q, qStar), p0Old) &&
            std::abs(R(2)) <= tolPhi * p0;

        if (converged) {
            if (dl < -zeroTolerance || q < -tolStress * p0Old) {
                return false;
            }
            Matrix3d sNew = Matrix3d::Zero();
            if (q > 0.0 && qStar > zeroTolerance * p0Old) {
                sNew = (q / qStar) * sStar;
            }
            result = {sNew + p * Matrix3d::Identity(), p0, std::max(0.0, dl), true};
            return true;
        }

        // Dimensionless Jacobian via central differences on (p/p0Old, q/p0Old, dl)
        Eigen::Matrix3d J = Eigen::Matrix3d::Zero();
        const double scale[3] = {p0Old, p0Old, 1.0};
        const double vals[3] = {p, q, dl};
        const Eigen::Vector3d rowScale(1.0 / p0Old, 1.0 / p0Old, 1.0 / p0Old);

        for (int col = 0; col < 3; ++col) {
            const double h = 1.0e-7 * std::max(1.0, std::abs(vals[col] / scale[col])) * scale[col];
            double vp[3] = {vals[0], vals[1], vals[2]};
            double vm[3] = {vals[0], vals[1], vals[2]};
            vp[col] += h;
            vm[col] -= h;
            if (vp[0] <= 0.0 || vm[0] <= 0.0 || 1.0 + C1 * vm[2] <= 1.0e-12) {
                return false;
            }
            double tp0, trp, tqs;
            Matrix3d tss;
            const Eigen::Vector3d RpVec = evalResiduals(vp[0], vp[1], vp[2], tp0, trp, tss, tqs);
            const Eigen::Vector3d RmVec = evalResiduals(vm[0], vm[1], vm[2], tp0, trp, tss, tqs);
            J.col(col) = rowScale.cwiseProduct((RpVec - RmVec) / (2.0 * h)) * scale[col];
        }

        const Eigen::FullPivLU<Eigen::Matrix3d> lu(J);
        if (!lu.isInvertible()) {
            return false;
        }
        const Eigen::Vector3d dScaled = lu.solve(-rowScale.cwiseProduct(R));
        if (!dScaled.allFinite()) {
            return false;
        }

        // Damped update to keep p > 0 and 1 + C1 * dl > 0
        double step = 1.0;
        const double dp = dScaled(0) * scale[0];
        const double dq = dScaled(1) * scale[1];
        const double ddl = dScaled(2) * scale[2];
        while (step > 1.0e-4 && (p + step * dp <= 1.0e-12 * p0Old || 1.0 + C1 * (dl + step * ddl) <= 1.0e-8)) {
            step *= 0.5;
        }
        p += step * dp;
        q += step * dq;
        dl += step * ddl;
        if (q < 0.0) {
            q = 0.0;
        }
    }
    return false;
}

bool OriginalCamClay::solveReturnMappingGeneral(const StressState& oldState,
                                                const Matrix3d& de,
                                                double p0Old,
                                                const StressState& trialState,
                                                IntegrationResult& result) const {
    const double deVol = de.trace();
    const Matrix3d deDev = de - (deVol / 3.0) * Matrix3d::Identity();
    const Matrix3d I = Matrix3d::Identity();

    auto evalResiduals = [&](const Vector8d& x) -> Vector8d {
        const Matrix3d stress = vectorToTensor(x.head<6>());
        const double p0 = x(6);
        const double dl = x(7);
        const StressState st = computeStressState(stress);
        if (st.p <= 0.0 || p0 <= 0.0) {
            return Vector8d::Constant(std::numeric_limits<double>::quiet_NaN());
        }
        const Matrix3d r = computeYieldGradient(st, p0);
        const double rkk = r.trace();
        const Matrix3d rDev = r - (rkk / 3.0) * I;
        const double volEx = Kbar0 * (deVol - dl * rkk);
        const double Gave = computeAverageShearModulus(oldState.p, volEx);
        const Matrix3d stressEl = oldState.stressDev + 2.0 * Gave * (deDev - dl * rDev)
                                  + oldState.p * std::exp(volEx) * I;
        const double p0Hard = p0Old * std::exp(C1 * dl * rkk);
        const double fVal = computeYieldFunction(st, p0);

        Vector8d res;
        res << tensorToVector(stress - stressEl), (p0 - p0Hard), fVal;
        return res;
    };

    Vector8d x;
    x << tensorToVector(trialState.stress), p0Old, 0.0;

    const Vector8d rowScale = (Vector8d() << Vector6d::Constant(1.0 / p0Old), 1.0 / p0Old, 1.0 / p0Old).finished();
    const Vector8d colScale = (Vector8d() << Vector6d::Constant(p0Old), p0Old, 1.0).finished();

    for (int iter = 0; iter < maxNewtonIter; ++iter) {
        const Vector8d R = evalResiduals(x);
        if (!R.allFinite()) {
            return false;
        }
        const Matrix3d stress = vectorToTensor(x.head<6>());
        const double p0 = x(6);
        const double dl = x(7);
        const bool converged =
            vectorToTensor(R.head<6>()).norm() <= tolStress * std::max(stress.norm(), p0Old) &&
            std::abs(R(6)) <= tolP0 * p0 &&
            std::abs(R(7)) <= tolPhi * p0;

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

OriginalCamClay::IntegrationResult OriginalCamClay::integrateStep(const Matrix3d& stressOld,
                                                                  const Matrix3d& de,
                                                                  double p0Old,
                                                                  int subStepLevel) const {
    const StressState oldState = computeStressState(stressOld);
    if (!(oldState.p > 0.0)) {
        throw std::invalid_argument("Original Cam-Clay requires strictly compressive mean effective stress (p > 0).");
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

    if (fTrial <= tolPhi * p0Old) {
        return {trialStress, p0Old, 0.0, false};
    }

    // Exact closed-form isotropic plastic loading path (q = 0)
    const double deDevNorm = std::sqrt(0.5 * deDev.squaredNorm());
    const bool isotropicPath = oldState.hydrostatic &&
                               (deDevNorm <= isotropicPathTolerance * std::max(1.0, std::abs(deVol)));
    if (isotropicPath && trialState.p > p0Old) {
        return solveIsotropicPlasticStep(oldState, de, p0Old);
    }

    // Plastic return mapping
    IntegrationResult result;
    const bool ok = isotropicMeridian
        ? solveReturnMappingIsotropicM(oldState, de, p0Old, trialState, result)
        : solveReturnMappingGeneral(oldState, de, p0Old, trialState, result);
    if (ok) {
        return result;
    }

    // Recursive strain-increment bisection fallback
    if (subStepLevel >= maxSubStepLevel) {
        throw std::runtime_error("Original Cam-Clay return mapping failed to converge after maximum substepping.");
    }
    const Matrix3d halfDe = 0.5 * de;
    const IntegrationResult r1 = integrateStep(stressOld, halfDe, p0Old, subStepLevel + 1);
    const IntegrationResult r2 = integrateStep(r1.stress, halfDe, r1.p0, subStepLevel + 1);
    return {r2.stress, r2.p0, r1.deltaLambda + r2.deltaLambda, r1.plastic || r2.plastic};
}

void OriginalCamClay::initializeParticle(Particle* particle) const {
    if (particle == nullptr) {
        throw std::invalid_argument("The material-particle pointer is null.");
    }
    particle->initializeInternalVariables(index(InternalVariable::count));
    particle->setInternalVariable(index(InternalVariable::p0), initialp0);

    // MPM-Geomechanics uses tension-positive; OCC uses compression-positive
    const StressState state0 = computeStressState(-particle->getStress());
    if (state0.p > 0.0 && computeYieldFunction(state0, initialp0) > zeroTolerance * initialp0) {
        throw std::invalid_argument("Initial Original Cam-Clay stress state lies outside the yield surface.");
    }
}

void OriginalCamClay::updateStress(Particle* particle) const {
    if (particle == nullptr) {
        throw std::invalid_argument("The material-particle pointer is null.");
    }
    if (particle->getNumberOfInternalVariables() <= index(InternalVariable::p0)) {
        particle->initializeInternalVariables(index(InternalVariable::count));
        particle->setInternalVariable(index(InternalVariable::p0), initialp0);
    }

    // Convert tension-positive MPM convention -> compression-positive OCC convention
    const Matrix3d stressOld = -particle->getStress();
    const Matrix3d de = -particle->getStrainIncrement();
    const double p0Old = particle->getInternalVariable(index(InternalVariable::p0));

    const IntegrationResult res = integrateStep(stressOld, de, p0Old);

    // Convert back to MPM convention
    particle->setStress(-res.stress);
    particle->setInternalVariable(index(InternalVariable::p0), res.p0);
}

double OriginalCamClay::getSoundSpeed() const {
    const double KRef = Kbar0 * initialp0;
    const double GRef = Gbar0 * initialp0;
    return std::sqrt((KRef + 4.0 * GRef / 3.0) / density);
}

OriginalCamClay::Vector6d OriginalCamClay::tensorToVector(const Matrix3d& t) {
    Vector6d v;
    v << t(0, 0), t(1, 1), t(2, 2), t(0, 1), t(1, 2), t(0, 2);
    return v;
}

Matrix3d OriginalCamClay::vectorToTensor(const Vector6d& v) {
    Matrix3d t;
    t << v(0), v(3), v(5),
         v(3), v(1), v(4),
         v(5), v(4), v(2);
    return t;
}
