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
#include <FECore/FEMaterial.h>
#include <FECore/FESolidDomain.h>
#include "FEBioFluid/FEFluidDomain.h"
#include "FEThermoFluid.h"
#include "FEFluidHeatSupply.h"
#include "febiothermofluid_api.h"
//-----------------------------------------------------------------------------
//! domain described by 3D volumetric elements
//!
class FEBIOTHERMOFLUID_API FEThermoFluidDomain3D : public virtual FESolidDomain, public FEFluidDomain
{
public:
    //! constructor
    FEThermoFluidDomain3D(FEModel* pfem);
    ~FEThermoFluidDomain3D() {}
    
    //! assignment operator
    FEThermoFluidDomain3D& operator = (FEThermoFluidDomain3D& d);
    
    //! initialize
    bool Init() override;
    
    //! serialize
    void Serialize(DumpStream& ar) override;
    
    //! initialize elements
    void PreSolveUpdate(const FETimeInfo& timeInfo) override;
    
public: // overrides from FEDomain
    
    //! get the material
    FEMaterial* GetMaterial() override { return m_pMat; }
    
    //! set the material
    void SetMaterial(FEMaterial* pm) override;

    // get total dof list
    const FEDofList& GetDOFList() const override;
    
public: // overrides from FEElasticDomain
    
    // update stresses
    void Update(const FETimeInfo& tp) override;
    
    // update the element stress
    void UpdateElementStress(int iel, const FETimeInfo& tp);

    //! pressure and its strain and temperature derivatives at the element nodes (for the nodal pressure gradient)
    void NodalPressures(FESolidElement& el, double alphaf, double* p, double* pJ, double* pT);
    
    //! internal stress forces
    void InternalForces(FEGlobalVector& R) override;
    
    //! body forces
    void BodyForce(FEGlobalVector& R, FEBodyForce& BF) override;
    
    //! Calculate the heat supply
    void HeatSupply(FEGlobalVector& R, FEFluidHeatSupply& r);

    //! inertial forces for dynamic problems
    void InertialForces(FEGlobalVector& R) override;
    
    //! calculates the global stiffness matrix for this domain
    void StiffnessMatrix(FELinearSystem& LS) override;
    
    //! Calculate stiffness contribution of heat supplies
    void HeatSupplyStiffness(FELinearSystem& LS, FEFluidHeatSupply& bf);
    
    //! calculates inertial stiffness
    void MassMatrix(FELinearSystem& LS) override;
    
    //! body force stiffness
    void BodyForceStiffness(FELinearSystem& LS, FEBodyForce& bf) override;
    
public:
    // --- S T I F F N E S S ---
    
    //! calculates the solid element stiffness matrix
    void ElementStiffness(FESolidElement& el, matrix& ke);
    
    //! calculates the solid element mass matrix
    void ElementMassMatrix(FESolidElement& el, matrix& ke);
    
    //! calculates the stiffness matrix due to body forces
    void ElementBodyForceStiffness(FEBodyForce& bf, FESolidElement& el, matrix& ke);
    
    //! calculates the stiffness matrix due to heat supplies
    void ElementHeatSupplyStiffness(FEFluidHeatSupply& bf, FESolidElement& el, matrix& ke);
    
    // --- R E S I D U A L ---
    
    //! Calculates the internal stress vector for solid elements
    void ElementInternalForce(FESolidElement& el, vector<double>& fe);
    
    //! Calculates external body forces for solid elements
    void ElementBodyForce(FEBodyForce& BF, FESolidElement& elem, vector<double>& fe);
    
    //! Calculates external supplies for solid elements
    void ElementHeatSupply(FEFluidHeatSupply& BF, FESolidElement& elem, vector<double>& fe);
    
    //! Calculates the inertial force vector for solid elements
    void ElementInertialForce(FESolidElement& el, vector<double>& fe);
    
protected:
    FEThermoFluid*  m_pMat;
    double          m_Tr;       // referential absolute temperature

protected:
    FEDofList   m_dofW;
    FEDofList   m_dofAW;
    FEDofList   m_dof;
    int         m_dofEF;
    int         m_dofAEF;
    int         m_dofT;
    int         m_dofAT;
};
