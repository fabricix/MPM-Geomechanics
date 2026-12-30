// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef INC_MATERIALS_CASM_H_
#define INC_MATERIALS_CASM_H_

#include "Materials/Material.h"
#include "Particle/Particle.h"

#include "Eigen/Core"

#include <cstddef>

/// \class CASM
/// \brief Clay And Sand Model (CASM) — unified state-parameter critical-state model (Yu, 1998).
///
/// Reference:
///   H. S. Yu (1998), "CASM: A unified state parameter model for clay and sand",
///   Int. J. Numer. Anal. Meth. Geomech., 22, 621-653.
///
/// Internally uses compression-positive geomechanics convention (p = sigma_kk/3 > 0,
/// q = sqrt(3 J2), eta = q/p):
///   - Yield function (Yu Eqs. 12, 26):
///       f(p, q, p0) = (q / (M(alpha) * p))^n + ln(p / p0) / ln(r) = 0
///     with xi / xi_R = 1 + ln(p / p0) / ln(r), xi_R = (lambda - kappa) * ln(r).
///     Note: n = 1 and r = e recovers Original Cam-Clay exactly.
///   - Non-associated plastic potential from Rowe's stress-dilatancy relation (Yu Eqs. 27-28):
///       d = d(eps_p^p) / d(eps_q^p) = 9 (M - eta) / (9 + 3M - 2M eta)
///   - Nonlinear hypoelasticity (Yu Eqs. 24-25):
///       K = (nu0 / kappa) * p, constant Poisson's ratio.
///   - Isotropic volumetric hardening (Yu Eq. 29):
///       dp0 / p0 = (nu0 / (lambda - kappa)) * d(eps_p^p)
class CASM : public Material {
public:
    /// \brief Create a CASM elasto-plastic material
    /// \param[in] id Material identification
    /// \param[in] density Material density (solid grain density in two-phase runs)
    /// \param[in] poisson_ Poisson's ratio (0 <= nu < 0.5)
    /// \param[in] lambda_ Slope of NCL/CSL in v-ln(p') space
    /// \param[in] kappa_ Slope of swelling/recompression line in v-ln(p') space (kappa < lambda)
    /// \param[in] Mc_ Critical-state slope in triaxial compression
    /// \param[in] Me_ Critical-state slope in triaxial extension
    /// \param[in] nu0_ Initial specific volume (nu0 = 1 + e0 > 1)
    /// \param[in] initialp0_ Initial isotropic preconsolidation pressure (p0 > 0)
    /// \param[in] r_ Spacing ratio (r > 1; xi_R = (lambda - kappa) * ln(r))
    /// \param[in] n_ Stress-state coefficient (n > 0; typically 1.0 - 5.0)
    CASM(int id,
         double density,
         double poisson_,
         double lambda_,
         double kappa_,
         double Mc_,
         double Me_,
         double nu0_,
         double initialp0_,
         double r_,
         double n_);

    /// \brief Default destructor
    virtual ~CASM();

    /// \brief Initialize particle internal variable p0 and validate initial stress state
    void initializeParticle(Particle* particle) const;

    /// \brief Update particle effective stress and preconsolidation pressure
    virtual void updateStress(Particle* particle) const override;

    /// \brief Reference P-wave speed evaluated at initialp0 for CFL estimation
    virtual double getSoundSpeed() const override;

    inline double getPoisson() const { return poisson; }
    inline double getLambda() const { return lambda; }
    inline double getKappa() const { return kappa; }
    inline double getMc() const { return Mc; }
    inline double getMe() const { return Me; }
    inline double getNu0() const { return nu0; }
    inline double getInitialP0() const { return initialp0; }
    inline double getSpacingRatio() const { return spacingRatio; }
    inline double getStressStateExponent() const { return stressStateExponent; }
    inline double getReferenceStateParameter() const { return xiR; }

    inline double getParticleP0(const Particle* particle) const {
        return particle->getNumberOfInternalVariables() > index(InternalVariable::p0)
            ? particle->getInternalVariable(index(InternalVariable::p0))
            : initialp0;
    }

    /// \brief Helper to compute initial p0 from state parameter xi0 (Yu Eq. 11)
    ///        p0 = p * exp((1 - xi0 / xi_R) * ln(r))
    static double preconsolidationFromStateParameter(double p,
                                                     double xi0,
                                                     double lambda,
                                                     double kappa,
                                                     double r);

protected:
    double poisson;
    double lambda;
    double kappa;
    double Mc;
    double Me;
    double nu0;
    double initialp0;
    double spacingRatio;        //!< r in Yu (1998)
    double stressStateExponent; //!< n in Yu (1998)

    enum class InternalVariable : std::size_t { p0 = 0, count };
    static constexpr std::size_t index(InternalVariable variable) {
        return static_cast<std::size_t>(variable);
    }

    // Precomputed constants
    double Kbar0;      //!< nu0 / kappa
    double Gbar0;      //!< 3(1 - 2*nu) * Kbar0 / (2(1 + nu))
    double C1;         //!< nu0 / (lambda - kappa)
    double lnR;        //!< ln(r)
    double xiR;        //!< (lambda - kappa) * ln(r)
    double lodeRatio;  //!< Me / Mc
    bool isotropicMeridian;

    // Numerical tolerances
    double zeroTolerance;
    double isotropicPathTolerance;
    double tolStress;
    double tolP0;
    double tolPhi;
    int maxNewtonIter;
    int maxSubStepLevel;

    using Vector6d = Eigen::Matrix<double, 6, 1>;
    using Vector8d = Eigen::Matrix<double, 8, 1>;
    using Matrix8d = Eigen::Matrix<double, 8, 8>;

    struct StressState {
        Eigen::Matrix3d stress;
        Eigen::Matrix3d stressDev;
        double p;
        double J;
        double q;
        double eta;
        double sin3Alpha;
        double M;
        bool hydrostatic;
    };

    struct IntegrationResult {
        Eigen::Matrix3d stress;
        double p0;
        double deltaLambda;
        bool plastic;
    };

    StressState computeStressState(const Eigen::Matrix3d& stress) const;
    double computeYieldFunction(const StressState& state, double p0) const;
    double computeDilatancy(double eta, double M) const;
    double computeAverageShearModulus(double pOld, double x) const;

    IntegrationResult integrateStep(const Eigen::Matrix3d& stressOld,
                                    const Eigen::Matrix3d& de,
                                    double p0Old,
                                    int subStepLevel = 0) const;

    IntegrationResult solveIsotropicPlasticStep(const StressState& oldState,
                                                const Eigen::Matrix3d& de,
                                                double p0Old) const;

    bool solveReturnMappingIsotropicM(const StressState& oldState,
                                      const Eigen::Matrix3d& de,
                                      double p0Old,
                                      const StressState& trialState,
                                      IntegrationResult& result) const;

    bool solveReturnMappingGeneral(const StressState& oldState,
                                   const Eigen::Matrix3d& de,
                                   double p0Old,
                                   const StressState& trialState,
                                   IntegrationResult& result) const;

    static Vector6d tensorToVector(const Eigen::Matrix3d& tensor);
    static Eigen::Matrix3d vectorToTensor(const Vector6d& vec);
};

#endif /* INC_MATERIALS_CASM_H_ */
