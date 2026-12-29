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


#include "FERealLiquid.h"
#include <FEBioFluid/FEFluidMaterialPoint.h>
#include "FEThermoFluidMaterialPoint.h"
#include <FECore/log.h>
#include <FECore/FEChebyshevFunction.h>

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FERealLiquid, FEThermoElasticFluid)

// all properties are entered in non-dimensional form as functions of That = T/Tr (absolute temperatures)
ADD_PROPERTY(m_a0, "a0")->SetLongName("free energy at J=1 normalized");  // normalized (divide) by Pr/rhor
ADD_PROPERTY(m_C[0], "C0")->SetLongName("C0 pressure virial coefficient");
ADD_PROPERTY(m_C[1], "C1")->SetLongName("C1 pressure virial coefficient");
ADD_PROPERTY(m_C[2], "C2", FEProperty::Optional)->SetLongName("C2 pressure virial coefficient");
ADD_PROPERTY(m_C[3], "C3", FEProperty::Optional)->SetLongName("C3 pressure virial coefficient");
ADD_PROPERTY(m_C[4], "C4", FEProperty::Optional)->SetLongName("C4 pressure virial coefficient");
ADD_PROPERTY(m_C[5], "C5", FEProperty::Optional)->SetLongName("C5 pressure virial coefficient");
ADD_PROPERTY(m_C[6], "C6", FEProperty::Optional)->SetLongName("C6 pressure virial coefficient");
ADD_PROPERTY(m_C[7], "C7", FEProperty::Optional)->SetLongName("C7 pressure virial coefficient");
ADD_PROPERTY(m_C[8], "C8", FEProperty::Optional)->SetLongName("C8 pressure virial coefficient");
ADD_PROPERTY(m_C[9], "C9", FEProperty::Optional)->SetLongName("C9 pressure virial coefficient");
ADD_PROPERTY(m_C[10], "C10", FEProperty::Optional)->SetLongName("C10 pressure virial coefficient");

END_FECORE_CLASS();

FERealLiquid::FERealLiquid(FEModel* pfem) : FEThermoElasticFluid(pfem)
{
    m_nvc = 0;
    m_R = m_Pr = m_Tr = m_rhor = 0;
    m_a0 = nullptr;
    for (int k=0; k<=MAX_NVC; ++k) m_C[k] = nullptr;
    m_pMat = nullptr;
}

//-----------------------------------------------------------------------------
//! initialization
bool FERealLiquid::Init()
{
    m_R  = GetGlobalConstant("R");
    m_Tr = GetGlobalConstant("T");
    m_Pr = GetGlobalConstant("P");
    
    if (m_Tr <= 0) { feLogError("A positive referential absolute temperature T must be defined in Globals section"); return false; }
    if (m_Pr <= 0) { feLogError("A positive referential absolute pressure P must be defined in Globals section"); return false; }

    m_pMat = dynamic_cast<FEThermoFluid*>(GetParent());
    if (m_pMat == nullptr) { feLogError("real liquid must be the elastic component of a thermo-fluid material"); return false; }
    m_rhor = m_pMat->ReferentialDensity();
    
    // the expansion is C0 + C1 e + ... + Cn e^n, with no gaps
    m_nvc = 0;
    for (int k=1; k<=MAX_NVC; ++k) if (m_C[k]) m_nvc = k;
    for (int k=0; k<=m_nvc; ++k)
        if (m_C[k] == nullptr) { feLogError("pressure virial coefficient C%d is missing (highest is C%d)", k, m_nvc); return false; }

    if (!m_a0->Init()) return false;
    for (int k=0; k<=m_nvc; ++k) if (!m_C[k]->Init()) return false;

    double c0 = m_C[0]->value(1.0);
    if (fabs(c0) > 1e-6*fabs(m_C[1]->value(1.0)))
        feLogWarning("C0(1) = %g: the gauge pressure does not vanish in the reference configuration", c0);
    if (m_C[1]->value(1.0) >= 0) { feLogError("C1(1) must be negative (-C1 is the normalized bulk modulus)"); return false; }

    return true;
}

//-----------------------------------------------------------------------------
void FERealLiquid::Serialize(DumpStream& ar)
{
	FEThermoElasticFluid::Serialize(ar);
    
    if (ar.IsShallow()) return;
    ar & m_pMat;
    ar & m_R & m_Pr & m_Tr & m_rhor & m_nvc;
}

//-----------------------------------------------------------------------------
double FERealLiquid::deriv(const FEFunction1D* f, double x, int m)
{
    switch (m) {
        case 0: return f->value(x);
        case 1: return f->derive(x);
        case 2: return f->deriv2(x);
        default:
        {
            // exact third derivative for Chebyshev series, central difference otherwise
            const FEChebyshevFunction* fc = dynamic_cast<const FEChebyshevFunction*>(f);
            if (fc) return fc->deriv3(x);
            const double h = 1e-5;
            return (f->deriv2(x+h) - f->deriv2(x-h))/(2*h);
        }
    }
}

//-----------------------------------------------------------------------------
//! normalized pressure p/Pr and its derivatives: d^(n+m) phat/(de^n dThat^m)
double FERealLiquid::phat(double That, double e, int n, int m) const
{
    double p = 0;
    for (int k=n; k<=m_nvc; ++k) {
        double f = 1;
        for (int i=0; i<n; ++i) f *= (k - i);
        p += f*deriv(m_C[k], That, m)*pow(e, k-n);
    }
    return p;
}

//-----------------------------------------------------------------------------
double FERealLiquid::gsum(double That, double e, int m) const
{
    double g = 0;
    for (int k=0; k<=m_nvc; ++k) g += deriv(m_C[k], That, m)*pow(e, k+1)/(k+1);
    return g;
}

//-----------------------------------------------------------------------------
//! gauge pressure
double FERealLiquid::Pressure(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    return m_Pr*phat(That, fp.m_ef, 0, 0);
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to strain J
double FERealLiquid::Tangent_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    return m_Pr*phat(That, fp.m_ef, 1, 0);
}

//-----------------------------------------------------------------------------
//! 2nd tangent of pressure with respect to strain J
double FERealLiquid::Tangent_Strain_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    return m_Pr*phat(That, fp.m_ef, 2, 0);
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to temperature T
double FERealLiquid::Tangent_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    return m_Pr/m_Tr*phat(That, fp.m_ef, 0, 1);
}

//-----------------------------------------------------------------------------
//! 2nd tangent of pressure with respect to temperature T
double FERealLiquid::Tangent_Temperature_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    return m_Pr/(m_Tr*m_Tr)*phat(That, fp.m_ef, 0, 2);
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to strain J and temperature T
double FERealLiquid::Tangent_Strain_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    return m_Pr/m_Tr*phat(That, fp.m_ef, 1, 1);
}

//-----------------------------------------------------------------------------
//! specific free energy
double FERealLiquid::SpecificFreeEnergy(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    double a = m_a0->value(That) - gsum(That, fp.m_ef, 0);
    return a*m_Pr/m_rhor;
}

//-----------------------------------------------------------------------------
//! specific entropy
double FERealLiquid::SpecificEntropy(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    double s = -m_a0->derive(That) + gsum(That, fp.m_ef, 1);
    return s*m_Pr/(m_rhor*m_Tr);
}

//-----------------------------------------------------------------------------
//! specific strain energy
double FERealLiquid::SpecificStrainEnergy(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    // the specific strain energy is the part of the free energy that varies with J
    return -gsum(That, fp.m_ef, 0)*m_Pr/m_rhor;
}

//-----------------------------------------------------------------------------
//! isochoric specific heat capacity
double FERealLiquid::IsochoricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    double cv = That*(-m_a0->deriv2(That) + gsum(That, fp.m_ef, 2));
    return cv*m_Pr/(m_rhor*m_Tr);
}

//-----------------------------------------------------------------------------
//! tangent of isochoric specific heat capacity with respect to strain J
double FERealLiquid::Tangent_cv_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    // dcv/dJ = T (d^2p/dT^2)/rhor
    double dcvJ = That*phat(That, fp.m_ef, 0, 2);
    return dcvJ*m_Pr/(m_rhor*m_Tr);
}

//-----------------------------------------------------------------------------
//! tangent of isochoric specific heat capacity with respect to temperature T
double FERealLiquid::Tangent_cv_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double That = (m_Tr+tf.m_T)/m_Tr;
    double e = fp.m_ef;
    double dcvT = (-m_a0->deriv2(That) + gsum(That, e, 2))
                + That*(-deriv(m_a0, That, 3) + gsum(That, e, 3));
    return dcvT*m_Pr/(m_rhor*m_Tr*m_Tr);
}

//-----------------------------------------------------------------------------
//! isobaric specific heat capacity
double FERealLiquid::IsobaricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double cv = IsochoricSpecificHeatCapacity(mp);
    double dpT = Tangent_Temperature(mp);
    double dpJ = Tangent_Strain(mp);
    return cv - (m_Tr + tf.m_T)*dpT*dpT/(m_rhor*dpJ);
}

//-----------------------------------------------------------------------------
//! dilatation from temperature and pressure
bool FERealLiquid::Dilatation(const double T, const double p, double& e)
{
    const double That = (T+m_Tr)/m_Tr;
    const double ph = p/m_Pr;
    const double C1 = m_C[1]->value(That);
    if (C1 >= 0) return false;
    const double C0 = m_C[0]->value(That);

    // linear model is exact; otherwise use it as the initial guess for Newton's method
    e = (ph - C0)/C1;
    if (m_nvc == 1) return true;

    const double errrel = 1e-12;
    const int maxiter = 100;
    for (int iter=0; iter<maxiter; ++iter) {
        double f = phat(That, e, 0, 0) - ph;
        double df = phat(That, e, 1, 0);
        if (df >= 0) return false;      // outside the range where the liquid is mechanically stable
        double de = -f/df;
        // keep J = 1 + e positive
        while (1 + e + de <= 0) de *= 0.5;
        e += de;
        if (fabs(de) <= errrel*(1 + fabs(e))) return true;
    }
    return false;
}

//-----------------------------------------------------------------------------
//! pressure from state variables
double FERealLiquid::Pressure(const double ef, const double T)
{
    const double That = (m_Tr+T)/m_Tr;
    return m_Pr*phat(That, ef, 0, 0);
}
