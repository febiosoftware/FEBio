/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2020 University of Utah, The Trustees of Columbia University in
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
#include "FEThermoElasticFluid.h"
#include "FEThermoFluid.h"
#include <FECore/FEFunction1D.h>
#include "febiothermofluid_api.h"

//-----------------------------------------------------------------------------
//! Real liquid, with the gauge pressure given by a virial expansion in the
//! volumetric strain e = J - 1,
//!     p(T,J) = Pr * sum_{k=0}^{n} C_k(That) e^k ,   That = (Tr + T)/Tr ,
//! and the specific free energy
//!     a(T,J) = (Pr/rhor) * [ a0(That) - sum_{k=0}^{n} C_k(That) e^(k+1)/(k+1) ] ,
//! from which the entropy, internal energy and heat capacities follow.
//! All functions are non-dimensional functions of That. C0(1) = 0 ensures that
//! p = 0 in the reference configuration (T = 0, J = 1).
//!
class FEBIOTHERMOFLUID_API FERealLiquid : public FEThermoElasticFluid
{
public:
    enum { MAX_NVC = 10 };
    
public:
    FERealLiquid(FEModel* pfem);
    ~FERealLiquid() {}
    
    //! initialization
    bool Init() override;
    
    //! Serialization
    void Serialize(DumpStream& ar) override;

    //! gauge pressure
    double Pressure(FEMaterialPoint& pt) override;
    
    //! tangent of pressure with respect to strain J
    double Tangent_Strain(FEMaterialPoint& mp) override;
    
    //! 2nd tangent of pressure with respect to strain J
    double Tangent_Strain_Strain(FEMaterialPoint& mp) override;
    
    //! tangent of pressure with respect to temperature T
    double Tangent_Temperature(FEMaterialPoint& mp) override;
    
    //! 2nd tangent of pressure with respect to temperature T
    double Tangent_Temperature_Temperature(FEMaterialPoint& mp) override;
    
    //! tangent of pressure with respect to strain J and temperature T
    double Tangent_Strain_Temperature(FEMaterialPoint& mp) override;
    
    //! specific free energy
    double SpecificFreeEnergy(FEMaterialPoint& mp) override;
    
    //! specific entropy
    double SpecificEntropy(FEMaterialPoint& mp) override;
    
    //! specific strain energy
    double SpecificStrainEnergy(FEMaterialPoint& mp) override;
    
    //! isochoric specific heat capacity
    double IsochoricSpecificHeatCapacity(FEMaterialPoint& mp) override;
    
    //! tangent of isochoric specific heat capacity with respect to strain J
    double Tangent_cv_Strain(FEMaterialPoint& mp) override;
    
    //! tangent of isochoric specific heat capacity with respect to temperature T
    double Tangent_cv_Temperature(FEMaterialPoint& mp) override;
    
    //! isobaric specific heat capacity
    double IsobaricSpecificHeatCapacity(FEMaterialPoint& mp) override;
    
    //! dilatation from temperature and pressure
    bool Dilatation(const double T, const double p, double& e) override;
    
    //! fluid pressure from state variables
    double Pressure(const double ef, const double T);

private:
    //! normalized pressure p/Pr and its derivatives with respect to e (n) and That (m)
    double phat(double That, double e, int n, int m) const;

    //! sum_k C_k^(m)(That) e^(k+1)/(k+1), where ^(m) is the m-th derivative with respect to That
    double gsum(double That, double e, int m) const;

    //! m-th derivative of a function with respect to That (m <= 3; m = 3 exact for Chebyshev, else central difference)
    static double deriv(const FEFunction1D* f, double x, int m);

public:
    double      m_R;        //!< universal gas constant
    double      m_Pr;       //!< referential absolute pressure
    double      m_Tr;       //!< referential absolute temperature
    double      m_rhor;     //!< referential mass density
    FEFunction1D*   m_a0;           //!< normalized specific free energy at J = 1 (multiply by m_Pr/m_rhor to get actual value)
    FEFunction1D*   m_C[MAX_NVC+1]; //!< non-dimensional virial coefficients C0..Cn of the pressure

    FEThermoFluid*  m_pMat; //!< parent thermo-fluid material

private:
    int             m_nvc;          //!< highest power n in the pressure virial expansion

    // declare parameter list
    DECLARE_FECORE_CLASS();
    
};
