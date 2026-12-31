// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#ifndef CONTACT_MANAGER_H_
#define CONTACT_MANAGER_H_

#include "Eigen/Core"
using Eigen::Vector3d;

#include "Mesh/Node.h"
#include "Mesh/Mesh.h"
#include "Body/Body.h"
#include "Contact.h"

#include <unordered_map>
#include <vector>
using std::vector;

/// \class ContactManager
/// \brief Manages Slave-Master contact method data and operations using two velocity fields.
class ContactManager {
public:
    /// @brief  Constructor
    /// @param contact_list list
    /// @param real_distance_correction_coefficient Real distance correction coefficient (0 to disable)
    /// @param min_contact_weight Minimum shape weight to flag a split contact node (0 to keep legacy weight > 0)
    ContactManager(vector<Contact*> contact_list,
                   double real_distance_correction_coefficient,
                   double min_contact_weight = 0.0);

    /// \brief Compute nodal contact for sticking and for non sticking contact.
	/// \param [in] mesh Comtational mesh
    /// \param[in] time_step Time step
    void computeContactForces(Mesh* mesh, double time_step);

    /// \brief Calculate the nodal normal mass vector \f$ n_I = \frac{\sum_p m_p N_{Ip}}{\left| \sum_p m_p N_{Ip} \right|} \f$
    /// \param[in] mesh Mesh reference
    /// \param[in] bodies A list of Bodies
    void nodalUnitNormal(Mesh* mesh, vector<Body*>* bodies);

    /// \brief Check if nodes are in contact
    /// \param[in] mesh Mesh reference
    /// \param[in] bodies A list of Bodies
    void contactNodalDetection(Mesh* mesh, vector<Body*>* bodies);

    /// \brief Check normal approach using trial nodal momenta.
    /// \param[in] mesh Mesh reference
    void checkContactApproach(Mesh* mesh);

    /// \brief Applies the "real distance correction" method for contact detection.
    ///  \f$ D^{ MS }_I = - X_I ^ M n_I ^ M - X_I ^ S n_I ^ S \leq \lambda \, d_c\f$
    /// \param[in] mesh Mesh reference
    /// \param[in] bodies A list of Bodies
    void realDistanceCorrection(Mesh* mesh, vector<Body*>* bodies);

    /// \brief Update the nodal momentum after contact forces calculation  \f$ p^{ b,k + \frac{1}{2}}_{\, iI} = \bar{ p } ^ { b,k + \frac{1}{2} }_{\, iI} + \Delta t^k f^{ b,c,k }_{\, iI}\f$
    /// \param[in] mesh Mesh reference
    /// \param[in] time_step Time step
    void nodalMomentumContactUpdate(Mesh* mesh, double time_step);

    /// \brief Return if the real distance correction is active
    /// \return real distance correction active
    inline bool getRealDistanceCorrectionFlag() const { return this->realDistanceCorrectionActive; }

    /// \brief Return if contact detection has occurred
    /// \return contact detection flag
    inline bool getContactDetectionFlag() const { return this->contactDetection; };

    /// @brief Apply multi field velocity contact correction
    /// @param mesh 
    /// @param bodies 
    /// @param dt 
    void applyVelocityContactCorrection(Mesh* mesh, vector<Body*>* bodies, double dt);

    private:

    bool contactDetection = false; //!<variable for contact detection
    vector<Contact*> contactList; 
    double realDistanceCorrectionCoefficient = 0.0; //!< Real distance correction coefficient \f$\lambda\f$
    bool realDistanceCorrectionActive = false; //!< Real distance correction active
    double minContactWeight = 0.0; //!< Minimum shape weight to flag a split contact node (0 = legacy)
};

#endif /* CONTACT_MANAGER_H_ */
