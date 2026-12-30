// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef INC_MATERIALS_ORIGINALCAMCLAY_H_
#define INC_MATERIALS_ORIGINALCAMCLAY_H_

#include "Materials/Material.h"
#include "Particle/Particle.h"

#include "Eigen/Core"

#include <cstddef>

/// \class OriginalCamClay
/// \brief Represents an elasto-plastic critical-state soil using the Original Cam-Clay model (Roscoe & Schofield, 1963)
///
/// Internally uses compression-positive geomechanics convention (\f$p = \sigma_{kk}/3 > 0\f$, \f$q = \sqrt{3 J_2}\f$):
/// \f[ f(p, q, p_0) = \frac{q}{M(\alpha)} + p \ln\!\left(\frac{p}{p_0}\right) = 0 \f]
/// with nonlinear hypoelasticity (\f$K = \frac{\nu_0}{\kappa} p\f$, constant \f$\nu\f$), associated flow,
/// isotropic hardening \f$\dot{p}_0 = \frac{\nu_0}{\lambda - \kappa} p_0 \dot{\varepsilon}_v^p\f$,
/// and optional Lode-angle interpolation between \f$M_c\f$ (triaxial compression) and \f$M_e\f$ (extension).
/// The critical state occurs at \f$q = M(\alpha) p\f$ with \f$p_{\mathrm{cs}} = p_0 / e\f$.
class OriginalCamClay : public Material {
public:
    /// \brief Create an Original Cam-Clay elasto-plastic material
    /// \param[in] id Material identification
    /// \param[in] density Material density \f$\rho\f$
    /// \param[in] poisson_ Poisson's ratio \f$\nu \in [0, 0.5)\f$
    /// \param[in] lambda_ Compression index \f$\lambda\f$
    /// \param[in] kappa_ Swelling/recompression index \f$\kappa < \lambda\f$
    /// \param[in] Mc_ Critical-state slope in triaxial compression \f$M_c\f$
    /// \param[in] Me_ Critical-state slope in triaxial extension \f$M_e\f$
    /// \param[in] nu0_ Initial specific volume \f$\nu_0 = 1 + e_0 > 1\f$
    /// \param[in] initialp0_ Initial isotropic preconsolidation pressure \f$p_0 > 0\f$
    OriginalCamClay(int id,
                    double density,
                    double poisson_,
                    double lambda_,
                    double kappa_,
                    double Mc_,
                    double Me_,
                    double nu0_,
                    double initialp0_);

    /// \brief Default destructor
    virtual ~OriginalCamClay();

    /// \brief Initializes internal variables and validates the initial stress state
    /// \param[in] particle Particle pointer
    void initializeParticle(Particle* particle) const;

    /// \brief Update particle effective stress and preconsolidation pressure
    /// \param[in] particle Particle pointer
    virtual void updateStress(Particle* particle) const override;

    /// \brief Return reference P-wave speed evaluated at \f$p_0\f$ for CFL estimation
    virtual double getSoundSpeed() const override;

    inline double getPoisson() const { return poisson; }
    inline double getLambda() const { return lambda; }
    inline double getKappa() const { return kappa; }
    inline double getMc() const { return Mc; }
    inline double getMe() const { return Me; }
    inline double getNu0() const { return nu0; }
    inline double getInitialP0() const { return initialp0; }
    inline double getParticleP0(const Particle* particle) const {
        return particle->getNumberOfInternalVariables() > index(InternalVariable::p0)
            ? particle->getInternalVariable(index(InternalVariable::p0))
            : initialp0;
    }

protected:
    double poisson;
    double lambda;
    double kappa;
    double Mc;
    double Me;
    double nu0;
    double initialp0;

    enum class InternalVariable : std::size_t { p0 = 0, count };
    static constexpr std::size_t index(InternalVariable variable) {
        return static_cast<std::size_t>(variable);
    }

    // Precomputed constants
    double Kbar0; //!< nu0 / kappa
    double Gbar0; //!< 3(1 - 2*nu) * Kbar0 / (2(1 + nu))
    double C1;    //!< nu0 / (lambda - kappa)
    double n;     //!< Me / Mc
    bool isotropicMeridian; //!< True when Me == Mc

    // Numerical tolerances
    double zeroTolerance;
    double isotropicPathTolerance;
    double tolStress;
    double tolP0;
    double tolPhi;
    int maxNewtonIter;
    int maxSubStepLevel;

    using Vector6d = Eigen::Matrix<double, 6, 1>;
    using Matrix6d = Eigen::Matrix<double, 6, 6>;
    using Vector8d = Eigen::Matrix<double, 8, 1>;
    using Matrix8d = Eigen::Matrix<double, 8, 8>;

    struct StressState {
        Eigen::Matrix3d stress;
        Eigen::Matrix3d stressDev;
        double p;
        double J;
        double q;
        double sin3Alpha;
        double cos3Alpha;
        double denG;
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
    double computeMFromStress(const Eigen::Matrix3d& stress) const;
    double computeAverageShearModulus(double pOld, double x) const;
    Eigen::Matrix3d computeYieldGradient(const StressState& state, double p0) const;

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

#endif /* INC_MATERIALS_ORIGINALCAMCLAY_H_ */
