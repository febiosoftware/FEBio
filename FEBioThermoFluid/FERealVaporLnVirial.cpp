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



#include "FERealVaporLnVirial.h"
#include <FECore/FEModel.h>
#include <FECore/log.h>
#include <FECore/FEChebyshevFunction.h>
#include <FEBioFluid/FEFluidMaterialPoint.h>
#include "FEThermoFluidMaterialPoint.h"
#include <cmath>

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FERealVaporLnVirial, FEThermoElasticFluid)

    // material parameters
    ADD_PARAMETER(m_ar, "ar")->setLongName("normalized referential specific free energy");
    ADD_PARAMETER(m_coefFile, "coefficients")->setLongName("coefficient file");

    // dimensionless coefficients C_k(T/Tr)
    ADD_PROPERTY(m_C[ 0], "C0" , FEProperty::Optional)->SetLongName("C0");
    ADD_PROPERTY(m_C[ 1], "C1" , FEProperty::Optional)->SetLongName("C1");
    ADD_PROPERTY(m_C[ 2], "C2" , FEProperty::Optional)->SetLongName("C2");
    ADD_PROPERTY(m_C[ 3], "C3" , FEProperty::Optional)->SetLongName("C3");
    ADD_PROPERTY(m_C[ 4], "C4" , FEProperty::Optional)->SetLongName("C4");
    ADD_PROPERTY(m_C[ 5], "C5" , FEProperty::Optional)->SetLongName("C5");
    ADD_PROPERTY(m_C[ 6], "C6" , FEProperty::Optional)->SetLongName("C6");
    ADD_PROPERTY(m_C[ 7], "C7" , FEProperty::Optional)->SetLongName("C7");
    ADD_PROPERTY(m_C[ 8], "C8" , FEProperty::Optional)->SetLongName("C8");
    ADD_PROPERTY(m_C[ 9], "C9" , FEProperty::Optional)->SetLongName("C9");
    ADD_PROPERTY(m_C[10], "C10", FEProperty::Optional)->SetLongName("C10");
    ADD_PROPERTY(m_C[11], "C11", FEProperty::Optional)->SetLongName("C11");
    ADD_PROPERTY(m_C[12], "C12", FEProperty::Optional)->SetLongName("C12");
    ADD_PROPERTY(m_C[13], "C13", FEProperty::Optional)->SetLongName("C13");
    ADD_PROPERTY(m_C[14], "C14", FEProperty::Optional)->SetLongName("C14");
    ADD_PROPERTY(m_C[15], "C15", FEProperty::Optional)->SetLongName("C15");
    ADD_PROPERTY(m_C[16], "C16", FEProperty::Optional)->SetLongName("C16");
    ADD_PROPERTY(m_C[17], "C17", FEProperty::Optional)->SetLongName("C17");
    ADD_PROPERTY(m_C[18], "C18", FEProperty::Optional)->SetLongName("C18");
    ADD_PROPERTY(m_C[19], "C19", FEProperty::Optional)->SetLongName("C19");
    ADD_PROPERTY(m_C[20], "C20", FEProperty::Optional)->SetLongName("C20");
    ADD_PROPERTY(m_C[21], "C21", FEProperty::Optional)->SetLongName("C21");
    ADD_PROPERTY(m_C[22], "C22", FEProperty::Optional)->SetLongName("C22");
    ADD_PROPERTY(m_C[23], "C23", FEProperty::Optional)->SetLongName("C23");
    ADD_PROPERTY(m_C[24], "C24", FEProperty::Optional)->SetLongName("C24");
    ADD_PROPERTY(m_C[25], "C25", FEProperty::Optional)->SetLongName("C25");
    ADD_PROPERTY(m_C[26], "C26", FEProperty::Optional)->SetLongName("C26");
    ADD_PROPERTY(m_C[27], "C27", FEProperty::Optional)->SetLongName("C27");
    ADD_PROPERTY(m_C[28], "C28", FEProperty::Optional)->SetLongName("C28");
    ADD_PROPERTY(m_C[29], "C29", FEProperty::Optional)->SetLongName("C29");
    ADD_PROPERTY(m_C[30], "C30", FEProperty::Optional)->SetLongName("C30");
    ADD_PROPERTY(m_C[31], "C31", FEProperty::Optional)->SetLongName("C31");
    ADD_PROPERTY(m_C[32], "C32", FEProperty::Optional)->SetLongName("C32");
    ADD_PROPERTY(m_C[33], "C33", FEProperty::Optional)->SetLongName("C33");
    ADD_PROPERTY(m_C[34], "C34", FEProperty::Optional)->SetLongName("C34");
    ADD_PROPERTY(m_C[35], "C35", FEProperty::Optional)->SetLongName("C35");
    ADD_PROPERTY(m_C[36], "C36", FEProperty::Optional)->SetLongName("C36");
    ADD_PROPERTY(m_C[37], "C37", FEProperty::Optional)->SetLongName("C37");
    ADD_PROPERTY(m_C[38], "C38", FEProperty::Optional)->SetLongName("C38");
    ADD_PROPERTY(m_C[39], "C39", FEProperty::Optional)->SetLongName("C39");
    ADD_PROPERTY(m_C[40], "C40", FEProperty::Optional)->SetLongName("C40");
    ADD_PROPERTY(m_C[41], "C41", FEProperty::Optional)->SetLongName("C41");
    ADD_PROPERTY(m_C[42], "C42", FEProperty::Optional)->SetLongName("C42");
    ADD_PROPERTY(m_C[43], "C43", FEProperty::Optional)->SetLongName("C43");
    ADD_PROPERTY(m_C[44], "C44", FEProperty::Optional)->SetLongName("C44");
    ADD_PROPERTY(m_C[45], "C45", FEProperty::Optional)->SetLongName("C45");
    ADD_PROPERTY(m_C[46], "C46", FEProperty::Optional)->SetLongName("C46");
    ADD_PROPERTY(m_C[47], "C47", FEProperty::Optional)->SetLongName("C47");

END_FECORE_CLASS();

//-----------------------------------------------------------------------------
FERealVaporLnVirial::FERealVaporLnVirial(FEModel* pfem) : FEThermoElasticFluid(pfem)
{
    m_ar = 0;
    m_Pr = m_Tr = m_rhor = 0;
    m_nc = 0;
    for (int k=0; k<MAX_NC; ++k) { m_C[k] = nullptr; m_f[k] = nullptr; }
}

//-----------------------------------------------------------------------------
FERealVaporLnVirial::~FERealVaporLnVirial()
{
    ClearFileCoefficients();
}

//-----------------------------------------------------------------------------
void FERealVaporLnVirial::ClearFileCoefficients()
{
    for (auto& f : m_Cfile) { delete f; f = nullptr; }
    m_Cfile.clear();
}

//-----------------------------------------------------------------------------
//! Point m_f at the coefficient functions, reading them from the coefficient file
//! if one is given, and count the coefficients.
bool FERealVaporLnVirial::SetupCoefficients()
{
    ClearFileCoefficients();
    for (int k=0; k<MAX_NC; ++k) m_f[k] = nullptr;

    if (m_coefFile.empty() == false)
    {
        for (int k=0; k<MAX_NC; ++k)
            if (m_C[k]) { feLogError("Coefficients C%d and a coefficient file cannot both be defined", k); return false; }

        double ar = 0; bool har = false;
        std::string err;
        if (ReadChebyshevCoefficientFile(GetFEModel(), m_coefPath.c_str(), MAX_NC, m_Cfile, ar, har, err) == false)
        {
            feLogError("%s", err.c_str());
            return false;
        }
        if (har) m_ar = ar;
        for (int k=0; k<MAX_NC; ++k) m_f[k] = m_Cfile[k];
    }
    else
    {
        for (int k=0; k<MAX_NC; ++k) m_f[k] = m_C[k];
    }

    // the coefficients C0, C1, ... C(m) need not all be given; missing ones are zero
    m_nc = 0;
    for (int k=0; k<MAX_NC; ++k) if (m_f[k]) m_nc = k+1;
    if ((m_nc < 2) || (m_f[1] == nullptr)) { feLogError("The coefficient C1 must be defined"); return false; }
    return true;
}

//-----------------------------------------------------------------------------
//! initialization
bool FERealVaporLnVirial::Init()
{
    m_Tr = GetGlobalConstant("T");
    m_Pr = GetGlobalConstant("P");

    if (m_Tr <= 0) { feLogError("A positive referential absolute temperature T must be defined in Globals section"); return false; }
    if (m_Pr <= 0) { feLogError("A positive referential absolute pressure P must be defined in Globals section"); return false; }

    FEThermoFluid* pMat = dynamic_cast<FEThermoFluid*>(GetParent());
    if (pMat == nullptr) { feLogError("The real vapor ln-virial material must be the elastic property of a thermo-fluid material"); return false; }
    m_rhor = pMat->ReferentialDensity();
    if (m_rhor <= 0) { feLogError("A positive referential density must be defined for the thermo-fluid material"); return false; }

    // inline coefficient functions
    for (int k=0; k<MAX_NC; ++k) {
        if (m_C[k] && (m_C[k]->Init() == false)) { feLogError("Failed to initialize coefficient C%d", k); return false; }
    }
    m_coefPath = GetFEModel()->ResolveInputPath(m_coefFile);
    if (SetupCoefficients() == false) return false;
    if (m_coefFile.empty() == false)
        feLog("real vapor ln-virial: read ar and %d coefficients from %s\n", m_nc, m_coefPath.c_str());

    // check the reference conditions C0(1) = C1(1) = 0
    double c0 = (m_f[0] ? m_f[0]->value(1.0) : 0.0);
    double c1 = m_f[1]->value(1.0);
    if ((fabs(c0) > 1e-6) || (fabs(c1) > 1e-6))
        feLogWarning("Reference conditions require C0(1) = C1(1) = 0; found C0(1) = %lg, C1(1) = %lg", c0, c1);

    return FEThermoElasticFluid::Init();
}

//-----------------------------------------------------------------------------
void FERealVaporLnVirial::Serialize(DumpStream& ar)
{
    FEThermoElasticFluid::Serialize(ar);
    if (ar.IsShallow()) return;
    ar & m_Pr & m_Tr & m_rhor & m_nc;
    ar & m_coefPath;
    if (ar.IsLoading()) {
        // the parameters (including ar) are restored before this; keep the saved ar
        double arsave = m_ar;
        SetupCoefficients();
        m_ar = arsave;
    }
}

//-----------------------------------------------------------------------------
void FERealVaporLnVirial::State(FEMaterialPoint& mp, double& That, double& J) const
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    That = (m_Tr + tf.m_T)/m_Tr;
    J = 1 + fp.m_ef;
}

//-----------------------------------------------------------------------------
void FERealVaporLnVirial::Sums(double That, double J, int nq, double G[4][4]) const
{
    for (int q=0; q<4; ++q)
        for (int r=0; r<4; ++r) G[q][r] = 0;

    const double L = log(That/J);
    double Lp[MAX_NC];
    Lp[0] = 1;
    for (int i=1; i<m_nc; ++i) Lp[i] = Lp[i-1]*L;

    for (int k=0; k<m_nc; ++k) {
        FEFunction1D* f = m_f[k];
        if (f == nullptr) continue;
        double c[4] = { 0, 0, 0, 0 };
        c[0] = f->value(That);
        if (nq > 0) c[1] = f->derive(That);
        if (nq > 1) c[2] = f->deriv2(That);
        if (nq > 2) {
            FEChebyshevFunction* fc = dynamic_cast<FEChebyshevFunction*>(f);
            if (fc) c[3] = fc->deriv3(That);
            else {
                const double h = 1e-5;
                c[3] = (f->deriv2(That + h) - f->deriv2(That - h))/(2*h);
            }
        }
        // falling factorials k!/(k-r)!
        double ff = 1;
        for (int r=0; (r<4) && (r<=k); ++r) {
            const double w = ff*Lp[k-r];
            for (int q=0; q<=nq; ++q) G[q][r] += w*c[q];
            ff *= (k - r);
        }
    }
}

//-----------------------------------------------------------------------------
//! gauge pressure
double FERealVaporLnVirial::Pressure(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 0, G);
    return m_Pr*G[0][1]/J;
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to strain J
double FERealVaporLnVirial::Tangent_Strain(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 0, G);
    return -m_Pr*(G[0][1] + G[0][2])/(J*J);
}

//-----------------------------------------------------------------------------
//! 2nd tangent of pressure with respect to strain J
double FERealVaporLnVirial::Tangent_Strain_Strain(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 0, G);
    return m_Pr*(2*G[0][1] + 3*G[0][2] + G[0][3])/(J*J*J);
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to temperature T
double FERealVaporLnVirial::Tangent_Temperature(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 1, G);
    return m_Pr/(J*m_Tr)*(G[1][1] + G[0][2]/That);
}

//-----------------------------------------------------------------------------
//! 2nd tangent of pressure with respect to temperature T
double FERealVaporLnVirial::Tangent_Temperature_Temperature(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 2, G);
    return m_Pr/(J*m_Tr*m_Tr)*(G[2][1] + 2*G[1][2]/That + (G[0][3] - G[0][2])/(That*That));
}

//-----------------------------------------------------------------------------
//! tangent of pressure with respect to strain J and temperature T
double FERealVaporLnVirial::Tangent_Strain_Temperature(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 1, G);
    return -m_Pr/(J*J*m_Tr)*(G[1][1] + G[1][2] + (G[0][2] + G[0][3])/That);
}

//-----------------------------------------------------------------------------
//! specific free energy
double FERealVaporLnVirial::SpecificFreeEnergy(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 0, G);
    return m_Pr/m_rhor*(m_ar + G[0][0]);
}

//-----------------------------------------------------------------------------
//! specific entropy
double FERealVaporLnVirial::SpecificEntropy(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 1, G);
    return -m_Pr/(m_rhor*m_Tr)*(G[1][0] + G[0][1]/That);
}

//-----------------------------------------------------------------------------
//! specific strain energy: a(T,J) - a(T,1)
double FERealVaporLnVirial::SpecificStrainEnergy(FEMaterialPoint& mp)
{
    double That, J, G[4][4], G1[4][4];
    State(mp, That, J);
    Sums(That, J, 0, G);
    Sums(That, 1, 0, G1);
    return m_Pr/m_rhor*(G[0][0] - G1[0][0]);
}

//-----------------------------------------------------------------------------
//! isochoric specific heat capacity
double FERealVaporLnVirial::IsochoricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 2, G);
    double cv = -That*G[2][0] - 2*G[1][1] + (G[0][1] - G[0][2])/That;
    return m_Pr/(m_rhor*m_Tr)*cv;
}

//-----------------------------------------------------------------------------
//! tangent of isochoric specific heat capacity with respect to strain J
double FERealVaporLnVirial::Tangent_cv_Strain(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 2, G);
    double dcv = (That*G[2][1] + 2*G[1][2] + (G[0][3] - G[0][2])/That)/J;
    return m_Pr/(m_rhor*m_Tr)*dcv;
}

//-----------------------------------------------------------------------------
//! tangent of isochoric specific heat capacity with respect to temperature T
double FERealVaporLnVirial::Tangent_cv_Temperature(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 3, G);
    double dcv = -G[2][0] - That*G[3][0] - 3*G[2][1] + (G[1][1] - 3*G[1][2])/That
               + (2*G[0][2] - G[0][3] - G[0][1])/(That*That);
    return m_Pr/(m_rhor*m_Tr*m_Tr)*dcv;
}

//-----------------------------------------------------------------------------
//! isobaric specific heat capacity, cp = cv - T (dp/dT)^2 / (rhor dp/dJ)
double FERealVaporLnVirial::IsobaricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    double That, J, G[4][4];
    State(mp, That, J);
    Sums(That, J, 2, G);
    double cv = m_Pr/(m_rhor*m_Tr)*(-That*G[2][0] - 2*G[1][1] + (G[0][1] - G[0][2])/That);
    double dpT = m_Pr/(J*m_Tr)*(G[1][1] + G[0][2]/That);
    double dpJ = -m_Pr*(G[0][1] + G[0][2])/(J*J);
    return cv - That*m_Tr*dpT*dpT/(m_rhor*dpJ);
}

//-----------------------------------------------------------------------------
//! dilatation from temperature T (relative to Tr) and gauge pressure p
bool FERealVaporLnVirial::Dilatation(const double T, const double p, double& e)
{
    const double That = (T + m_Tr)/m_Tr;
    const double Phat = 1 + p/m_Pr;
    if ((That <= 0) || (Phat <= 0)) return false;

    // initial guess from the ideal gas law, then Newton iterations on x = ln(J)
    double x = log(That/Phat);
    double G[4][4];
    for (int i=0; i<100; ++i) {
        double J = exp(x);
        Sums(That, J, 0, G);
        double f = G[0][1]/J - p/m_Pr;
        double df = -(G[0][1] + G[0][2])/J;
        if (df >= 0) return false;      // not in a mechanically stable region
        double dx = -f/df;
        if (dx >  0.5) dx =  0.5;
        if (dx < -0.5) dx = -0.5;
        x += dx;
        if (fabs(dx) < 1e-12) {
            e = exp(x) - 1;
            return true;
        }
    }
    return false;
}
