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


#include "FERealGas.h"
#include <FECore/log.h>
#include <FECore/FEFunction1D.h>
#include <FEBioFluid/FEFluidMaterialPoint.h>
#include "FEThermoFluidMaterialPoint.h"

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FERealGas, FEThermoElasticFluid)

// material parameters
ADD_PARAMETER(m_nva  , FE_RANGE_GREATER_OR_EQUAL(0), "nva")->setLongName("no. of p virial coeffs");
ADD_PARAMETER(m_nvc  , FE_RANGE_GREATER_OR_EQUAL(0), "nvc")->setLongName("no. of cv virial coeffs");

ADD_PROPERTY(m_a0  , "a0")->SetLongName("normalized specific free energy 0");
ADD_PROPERTY(m_Ap0 , "A0", FEProperty::Optional)->SetLongName("0th p virial coeff");
ADD_PROPERTY(m_A[0], "A1", FEProperty::Optional)->SetLongName("1st p virial coeff");
ADD_PROPERTY(m_A[1], "A2", FEProperty::Optional)->SetLongName("2nd p virial coeff");
ADD_PROPERTY(m_A[2], "A3", FEProperty::Optional)->SetLongName("3rd p virial coeff");
ADD_PROPERTY(m_A[3], "A4", FEProperty::Optional)->SetLongName("4th p virial coeff");
ADD_PROPERTY(m_A[4], "A5", FEProperty::Optional)->SetLongName("5th p virial coeff");
ADD_PROPERTY(m_A[5], "A6", FEProperty::Optional)->SetLongName("6th p virial coeff");
ADD_PROPERTY(m_A[6], "A7", FEProperty::Optional)->SetLongName("7th p virial coeff");
ADD_PROPERTY(m_A[7], "A8", FEProperty::Optional)->SetLongName("8th p virial coeff");
ADD_PROPERTY(m_A[8], "A9", FEProperty::Optional)->SetLongName("9th p virial coeff");
ADD_PROPERTY(m_A[9], "A10", FEProperty::Optional)->SetLongName("10th p virial coeff");


ADD_PROPERTY(m_C[0], "C0")->SetLongName("1st cv virial coeff");
ADD_PROPERTY(m_C[1], "C1", FEProperty::Optional)->SetLongName("2nd cv virial coeff");
ADD_PROPERTY(m_C[2], "C2", FEProperty::Optional)->SetLongName("3rd cv virial coeff");
ADD_PROPERTY(m_C[3], "C3", FEProperty::Optional)->SetLongName("4th cv virial coeff");
ADD_PROPERTY(m_C[4], "C4", FEProperty::Optional)->SetLongName("5th cv virial coeff");

END_FECORE_CLASS();

FERealGas::FERealGas(FEModel* pfem) : FEThermoElasticFluid(pfem)
{
    m_nva = 0;
    m_nvc = 1;
    m_R = m_Pr = m_Tr = 0;
    m_a0 = nullptr;
    m_Ap0 = nullptr;
    for (int k=0; k<MAX_NVA; ++k) m_A[k] = nullptr;
    m_C[0] = m_C[1] = m_C[2] = m_C[3] = m_C[4] = nullptr;
}

//-----------------------------------------------------------------------------
//! initialization
bool FERealGas::Init()
{
    m_R  = GetGlobalConstant("R");
    m_Tr = GetGlobalConstant("T");
    m_Pr = GetGlobalConstant("P");
    
    if (m_R  <= 0) { feLogError("A positive universal gas constant R must be defined in Globals section");    return false; }
    if (m_Tr <= 0) { feLogError("A positive referential absolute temperature T must be defined in Globals section"); return false; }
    if (m_Pr <= 0) { feLogError("A positive referential absolute pressure P must be defined in Globals section"); return false; }

    m_pMat = dynamic_cast<FEThermoFluid*>(GetParent());
    m_rhor = m_pMat->ReferentialDensity();

    // nva = 0: take the number of pressure virial coefficients from those defined;
    // if none is defined, assume an ideal gas (A1 = 1)
    if (m_nva == 0) {
        for (int k=0; k<MAX_NVA; ++k) if (m_A[k]) m_nva = k+1;
        if (m_nva == 0) {
            m_A[0] = fecore_alloc(FEConstFunction, GetFEModel());
            m_A[0]->SetParameter("value", 1.0);
            m_nva = 1;
        }
    }
    else {
        for (int k=m_nva; k<MAX_NVA; ++k)
            if (m_A[k]) feLogWarning("pressure virial coefficient A%d is ignored (nva = %d)", k+1, m_nva);
    }
    if (m_nva > MAX_NVA) { feLogError("nva cannot exceed %d", MAX_NVA); return false; }
    if ((m_nvc < 1) || (m_nvc > MAX_NVC)) { feLogError("nvc must be between 1 and %d", MAX_NVC); return false; }
    for (int k=0; k<m_nvc; ++k)
        if (m_C[k] == nullptr) { feLogError("cv virial coefficient C%d is missing (nvc = %d)", k, m_nvc); return false; }
    for (int k=0; k<m_nva; ++k)
        if (m_A[k] == nullptr) { feLogError("pressure virial coefficient A%d is missing (nva = %d)", k+1, m_nva); return false; }
    m_a0->Init();
    if (m_Ap0) {
        m_Ap0->Init();
        if (fabs(m_Ap0->value(1.0)) > 1e-10)
            feLogWarning("A0(1) = %lg: the gauge pressure in the referential state is not zero", m_Ap0->value(1.0));
    }
    for (int k=0; k<m_nva; ++k)
        if (m_A[k]) m_A[k]->Init();
    for (int k=0; k<m_nvc; ++k)
        if (m_C[k]) m_C[k]->Init();

    return true;
}

//-----------------------------------------------------------------------------
void FERealGas::Serialize(DumpStream& ar)
{
	FEThermoElasticFluid::Serialize(ar);

    if (ar.IsShallow()) return;
    ar & m_pMat;
    ar & m_R & m_Pr & m_Tr & m_rhor;
}

//-----------------------------------------------------------------------------
// pressure coefficients A_k(That), k = 0..nva (A_0 is the optional property A0)
double FERealGas::Ak(int k, double That) const
{
    if (k == 0) return (m_Ap0 ? m_Ap0->value(That) : 0.0);
    return m_A[k-1]->value(That);
}
double FERealGas::dAk(int k, double That) const
{
    if (k == 0) return (m_Ap0 ? m_Ap0->derive(That) : 0.0);
    return m_A[k-1]->derive(That);
}
double FERealGas::d2Ak(int k, double That) const
{
    if (k == 0) return (m_Ap0 ? m_Ap0->deriv2(That) : 0.0);
    return m_A[k-1]->deriv2(That);
}

//-----------------------------------------------------------------------------
//! phi_n(x) = int_1^x (u-1)^n/u^2 du, from the binomial expansion of (u-1)^n
double FERealGas::Phi(int n, double x)
{
    double phi = 0, c = 1;  // c = binomial(n,i)
    for (int i=0; i<=n; ++i) {
        double s = ((n - i) % 2 == 0) ? c : -c;
        phi += (i == 1) ? s*log(x) : s*(pow(x, i-1) - 1)/(i-1);
        c = c*(n - i)/(i + 1);
    }
    return phi;
}

//-----------------------------------------------------------------------------
//! gauge pressure, p = Pr sum_{k=0}^{nva} A_k(That) y^k, y = That/J - 1
double FERealGas::Pressure(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double That = (tf.m_T + m_Tr)/m_Tr;
    double y = That/J - 1;
    double p = 0, yk = 1;
    for (int k=0; k<=m_nva; ++k, yk *= y)
        p += Ak(k, That)*yk;
    
    return p*m_Pr;
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to strain J
double FERealGas::Tangent_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double That = (tf.m_T + m_Tr)/m_Tr;
    double y = That/J - 1;
    double S1 = 0, yk = 1;      // S1 = sum k A_k y^(k-1)
    for (int k=1; k<=m_nva; ++k, yk *= y)
        S1 += k*Ak(k, That)*yk;

    return -S1*m_Pr*That/pow(J,2);
}

//-----------------------------------------------------------------------------
//! 2nd tangent of pressure with respect to strain J
double FERealGas::Tangent_Strain_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double That = (tf.m_T + m_Tr)/m_Tr;
    double y = That/J - 1;
    double S1 = 0, S2 = 0, yk = 1;  // S2 = sum k(k-1) A_k y^(k-2)
    for (int k=1; k<=m_nva; ++k, yk *= y)
        S1 += k*Ak(k, That)*yk;
    yk = 1;
    for (int k=2; k<=m_nva; ++k, yk *= y)
        S2 += k*(k-1)*Ak(k, That)*yk;

    return (2*S1 + That/J*S2)*m_Pr*That/pow(J,3);
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to temperature T
double FERealGas::Tangent_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double That = (tf.m_T + m_Tr)/m_Tr;
    double y = That/J - 1;
    double dpT = 0, yk = 1;
    for (int k=0; k<=m_nva; ++k, yk *= y)
        dpT += dAk(k, That)*yk;
    yk = 1;
    for (int k=1; k<=m_nva; ++k, yk *= y)
        dpT += k/J*Ak(k, That)*yk;

    return dpT*m_Pr/m_Tr;
}

//-----------------------------------------------------------------------------
//! 2nd tangent of pressure with respect to temperature T
double FERealGas::Tangent_Temperature_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double That = (tf.m_T + m_Tr)/m_Tr;
    double y = That/J - 1;
    double dpT2 = 0, yk = 1;
    for (int k=0; k<=m_nva; ++k, yk *= y)
        dpT2 += d2Ak(k, That)*yk;
    yk = 1;
    for (int k=1; k<=m_nva; ++k, yk *= y)
        dpT2 += 2*k/J*dAk(k, That)*yk;
    yk = 1;
    for (int k=2; k<=m_nva; ++k, yk *= y)
        dpT2 += k*(k-1)/pow(J,2)*Ak(k, That)*yk;

    return dpT2*m_Pr/pow(m_Tr,2);
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to strain J and temperature T
double FERealGas::Tangent_Strain_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double That = (tf.m_T + m_Tr)/m_Tr;
    double y = That/J - 1;
    // dp/dJ = -Pr (That/J^2) S1, S1 = sum k A_k y^(k-1)
    double S1 = 0, dS1 = 0, yk = 1;
    for (int k=1; k<=m_nva; ++k, yk *= y) {
        S1 += k*Ak(k, That)*yk;
        dS1 += k*dAk(k, That)*yk;
    }
    yk = 1;
    for (int k=2; k<=m_nva; ++k, yk *= y)
        dS1 += k*(k-1)/J*Ak(k, That)*yk;

    return -(S1 + That*dS1)*m_Pr/(m_Tr*pow(J, 2));
}

//-----------------------------------------------------------------------------
//! specific free energy
//! a = (Pr/rhor)[a0(That) + A0(That)(That - J) + That sum_{k>=1} A_k(That) phi_k(x)], x = That/J
double FERealGas::SpecificFreeEnergy(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double That = (tf.m_T + m_Tr)/m_Tr;
    double x = That/J;
    double a = m_a0->value(That) + Ak(0, That)*(That - J);
    for (int k=1; k<=m_nva; ++k)
        a += That*Ak(k, That)*Phi(k, x);

    return a*m_Pr/m_rhor;
}

//-----------------------------------------------------------------------------
//! specific entropy
double FERealGas::SpecificEntropy(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double That = (tf.m_T + m_Tr)/m_Tr;
    double x = That/J;
    double y = x - 1;
    // da/dThat at constant J, using dphi_k/dx = (x-1)^k/x^2 and dx/dThat = 1/J
    double dadT = m_a0->derive(That) + dAk(0, That)*(That - J) + Ak(0, That);
    double yk = y;
    for (int k=1; k<=m_nva; ++k, yk *= y)
        dadT += (Ak(k, That) + That*dAk(k, That))*Phi(k, x) + Ak(k, That)*yk/x;

    return -dadT*m_Pr/(m_Tr*m_rhor);
}

//-----------------------------------------------------------------------------
//! specific strain energy
double FERealGas::SpecificStrainEnergy(FEMaterialPoint& mp)
{
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    // get the specific free energy
    double a = SpecificFreeEnergy(mp);
    double T = tf.m_T + m_Tr;
    double That = T/m_Tr;
    double a0 = m_a0->value(That)*m_Pr/m_rhor;
    
    // the specific strain energy is the difference between these two values
    return a - a0;
}

//-----------------------------------------------------------------------------
//! isochoric specific heat capacity
double FERealGas::IsochoricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();

    double J = 1 + fp.m_ef;
    double T = tf.m_T + m_Tr;
    double That = T/m_Tr;
    double y = That/J - 1;
    double cv = m_C[0]->value(That);
    for (int k=1; k<m_nvc; ++k)
        cv += m_C[k]->value(That)*pow(y,k);

    return cv*m_Pr/(m_Tr*m_rhor);
}

//-----------------------------------------------------------------------------
//! tangent of isochoric specific heat capacity with respect to strain J
double FERealGas::Tangent_cv_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double T = tf.m_T + m_Tr;
    double That = T/m_Tr;
    double x = That/J;
    double y = x - 1;
    double dcvJ = 0;
    for (int k=1; k<m_nvc; ++k)
        dcvJ -= k*m_C[k]->value(That)*pow(y,k-1);
    return dcvJ*m_Pr/(m_Tr*m_rhor)*x/J;
}

//-----------------------------------------------------------------------------
//! tangent of isochoric specific heat capacity with respect to temperature T
double FERealGas::Tangent_cv_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double J = 1 + fp.m_ef;
    double T = tf.m_T + m_Tr;
    double That = T/m_Tr;
    double x = That/J;
    double y = x - 1;
    double dcvT = m_C[0]->derive(That);
    for (int k=1; k<m_nvc; ++k)
        dcvT += (m_C[k]->derive(That)*y+k/J*m_C[k]->value(That))*pow(y,k-1);
    return dcvT*m_Pr/(pow(m_Tr,2)*m_rhor);
}

//-----------------------------------------------------------------------------
//! isobaric specific heat capacity
double FERealGas::IsobaricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    double cv = IsochoricSpecificHeatCapacity(mp);
    double dpT = Tangent_Temperature(mp);
    double dpJ = Tangent_Strain(mp);
    // exact thermodynamic relation: cp = cv - T (dp/dT)^2/(rhor dp/dJ)
    double cp = cv - (m_Tr + tf.m_T)*dpT*dpT/(m_rhor*dpJ);
    return cp;
}

//-----------------------------------------------------------------------------
//! dilatation from temperature and pressure
bool FERealGas::Dilatation(const double T, const double p, double& e)
{
    double errrel = 1e-6;
    double errabs = 1e-6;
    int maxiter = 100;
    switch (m_nva) {
        case 0:
            return false;
            break;
        case 1:
        {
            double That = 1 + T/m_Tr;
            double y = (p/m_Pr - Ak(0, That))/Ak(1, That);
            e = That/(y+1) - 1;
            return true;
        }
            break;
        case 2:
        {
            double That = 1 + T/m_Tr;
            double A1 = Ak(1, That);
            double A2 = Ak(2, That);
            double q = p/m_Pr - Ak(0, That);
            if (A2 == 0) {
                double y = q/A1;
                e = That/(y+1) - 1;
                return true;
            }
            double det = A1*A1 + 4*A2*q;
            if (det < 0) return false;
            det = sqrt(det);
            // only one root of this quadratic equation is valid.
            double y = (-A1+det)/(2*A2);
            e = That/(y+1) - 1;
            return true;
        }
            break;
            
        default:
        {
            // Newton iterations on ln(J), starting from the ideal gas estimate J = That/(1 + p/Pr)
            double That = 1 + T/m_Tr;
            double Phat = 1 + p/m_Pr;
            if ((That <= 0) || (Phat <= 0)) return false;
            FEFluidMaterialPoint* fp = new FEFluidMaterialPoint();
            FEThermoFluidMaterialPoint* ft = new FEThermoFluidMaterialPoint(fp);
            ft->m_T = T;
            FEMaterialPoint mp(ft);     // takes ownership of ft
            double lnJ = log(That/Phat);
            bool convgd = false;
            for (int iter=0; iter<maxiter; ++iter) {
                double J = exp(lnJ);
                fp->m_ef = J - 1;
                double f = Pressure(mp) - p;
                double dpJ = Tangent_Strain(mp);
                if (dpJ >= 0) break;    // mechanically unstable state: no valid solution
                double dl = -f/(J*dpJ);
                if (dl > 1) dl = 1; else if (dl < -1) dl = -1;
                lnJ += dl;
                if (fabs(dl) < 1e-10) { convgd = true; break; }
            }
            e = exp(lnJ) - 1;
            return convgd;
        }
        break;
    }
    return false;
}
