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
#include "FEViscousFluid.h"
#include <FECore/FEFunction1D.h>

//-----------------------------------------------------------------------------
// This class evaluates the viscous stress in a Newtonian fluid

class FEBIOFLUID_API FENewtonianFluid :	public FEViscousFluid
{
public:
    //! constructor
    FENewtonianFluid(FEModel* pfem);
    
    //! initialization
    bool Init() override;
    
    //! Serialization
    void Serialize(DumpStream& ar) override;

    //! viscous stress
    mat3ds Stress(FEMaterialPoint& pt) override;
    
    //! tangent of stress with respect to strain J
    mat3ds Tangent_Strain(FEMaterialPoint& mp) override;
    
    //! tangent of stress with respect to rate of deformation tensor D
    tens4ds Tangent_RateOfDeformation(FEMaterialPoint& mp) override;
    
    //! dynamic viscosity
    double ShearViscosity(FEMaterialPoint& mp) override;

	//! derivative of shear viscosity w.r.t. strain rate
	double Tangent_ShearViscosity_StrainRate(FEMaterialPoint& mp) override;

    //! bulk viscosity
    double BulkViscosity(FEMaterialPoint& mp) override;

    //! artificial (shock-capturing) bulk viscosity and its derivatives with respect to
    //! the compression rate s = -tr(D) and the volume ratio J
    double ArtificialBulkViscosity(FEMaterialPoint& mp, double* dk_ds = nullptr, double* dk_dJ = nullptr);

    //! element length along the local flow direction (used by the artificial bulk viscosity)
    static double FlowElementLength(FEMaterialPoint& mp);

public:
    double	m_kappa;	//!< bulk viscosity
    double	m_mu;		//!< shear viscosity
    double  m_Cq;       //!< quadratic (von Neumann-Richtmyer) artificial bulk viscosity coefficient
    double  m_Cl;       //!< linear (Landshoff) artificial bulk viscosity coefficient

public:
    FEViscosity*    m_kappahat; //!< normalized bulk viscosity
    FEViscosity*    m_muhat;    //!< normalized shear vicosity

    // declare parameter list
    DECLARE_FECORE_CLASS();
};
