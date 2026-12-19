/*This file is part of the FEBio source code and is licensed under the MIT license
listed below.

See Copyright-FEBio.txt for details.

Copyright (c) 2021 University of Utah, The Trustees of Columbia University in
the City of New York, and others.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.*/

#pragma once
#include <FECore/FENLConstraint.h>
#include "febiomech_api.h"

//-----------------------------------------------------------------------------
class FERigidBody;

//-----------------------------------------------------------------------------
//! This is a virtual class for all rigid connectors, including
//! spherical, revolute, prismatic and cylindrical joints, as well
//! as springs and dampers that connect rigid bodies.

class FEBIOMECH_API FERigidConnector : public FENLConstraint
{
    FECORE_BASE_CLASS(FERigidConnector)

public:
    //! constructor
    FERigidConnector(FEModel* pfem);
    
    //! destructor
    virtual ~FERigidConnector();

	//! initialization
	bool Init() override;
    
    int GetConnectorID() { return m_nID; }

	//! build connectivity for matrix profile
	void BuildMatrixProfile(FEGlobalMatrix& M) override;

	//! serialization
	void Serialize(DumpStream& ar) override;
    
    //! evaluate relative translation
    virtual vec3d RelativeTranslation(const bool global = false) { return vec3d(0,0,0); }
    
    //! evaluate relative rotation
    virtual vec3d RelativeRotation(const bool global = false) { return vec3d(0,0,0); }
    
public:
    int	m_nRBa;		//!< rigid body A that the connector connects
    int	m_nRBb;		//!< rigid body B that the connector connects
    
    vec3d	m_F;	//! constraining force
    vec3d	m_M;	//! constraining moment
    
protected:
    int		m_nID;		//!< ID of rigid connector
	bool	m_binit;	//!< initialization flag

	FERigidBody*	m_rbA;
	FERigidBody*	m_rbB;
    
protected:
    //! Augmented Lagrangian multipliers are stored with components in the
    //! frame of body A, so that they convect with body A (frame indifference).
    //! Map such a vector to the spatial frame at n+alpha.
    vec3d MultiplierToSpatial(const vec3d& v, double alpha) const;
    //! Map a spatial vector at n+alpha to the frame of body A.
    vec3d MultiplierToBodyA(const vec3d& v, double alpha) const;
    //! Assemble the stiffness due to the convection of the multipliers Lc, Uc
    //! (components in body A's frame), whose spatial values act on body A at za
    //! and (with opposite sign) on body B at zb.
    void MultiplierStiffness(FELinearSystem& LS, const vec3d& Lc, const vec3d& Uc, const vec3d& za, const vec3d& zb, double alpha);

public:
    // return the helical axis of Body b relative to Body a
    void InstantaneousHelicalAxis(vec3d& omega, vec3d& s, double& tdot);
    void FiniteHelicalAxis(vec3d& omega, vec3d& s, double& tdot);

    DECLARE_FECORE_CLASS();
};
