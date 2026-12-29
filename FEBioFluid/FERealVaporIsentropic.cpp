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



#include <limits>
#include "FERealVaporIsentropic.h"
#include <FECore/FEModel.h>
#include "FEFluidMaterialPoint.h"
#include "FEFluidMaterial.h"
#include <FECore/FEChebyshevFunction.h>
#include <FECore/log.h>
#include <cmath>

BEGIN_FECORE_CLASS(FERealVaporIsentropic, FEElasticFluid)
    ADD_PARAMETER(m_ar  , "ar"  )->setLongName("normalized referential specific free energy");
    ADD_PARAMETER(m_coefFile, "coefficients")->setLongName("coefficient file");
    ADD_PARAMETER(m_Tr  , FE_RANGE_GREATER(0.0), "Tr"  )->setLongName("fit reference temperature")->setUnits(UNIT_TEMPERATURE);
    ADD_PARAMETER(m_Pr  , FE_RANGE_GREATER(0.0), "Pr"  )->setLongName("fit reference pressure")->setUnits(UNIT_PRESSURE);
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
FERealVaporIsentropic::FERealVaporIsentropic(FEModel* pfem) : FEElasticFluid(pfem)
{
    m_ar = 0; m_Tr = m_Pr = m_rhor = 0;
    m_nc = 0;
    m_T0 = m_P0 = m_rho0 = m_c = m_s0 = m_u0 = 0;
    m_gam0 = 1.4;
    for (int k=0; k<MAX_NC; ++k) { m_C[k] = nullptr; m_f[k] = nullptr; }
}

//-----------------------------------------------------------------------------
FERealVaporIsentropic::~FERealVaporIsentropic()
{
    ClearFileCoefficients();
}

//-----------------------------------------------------------------------------
void FERealVaporIsentropic::ClearFileCoefficients()
{
    for (auto& f : m_Cfile) { delete f; f = nullptr; }
    m_Cfile.clear();
}

//-----------------------------------------------------------------------------
//! Point m_f at the coefficient functions, reading them from the coefficient file
//! if one is given, and count the coefficients.
bool FERealVaporIsentropic::SetupCoefficients()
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

    m_nc = 0;
    for (int k=0; k<MAX_NC; ++k) if (m_f[k]) m_nc = k+1;
    if ((m_nc < 2) || (m_f[1] == nullptr)) { feLogError("The coefficient C1 must be defined"); return false; }
    return true;
}

//-----------------------------------------------------------------------------
bool FERealVaporIsentropic::Init()
{
    m_T0 = GetGlobalConstant("T");
    m_P0 = GetGlobalConstant("P");
    if (m_T0 <= 0) { feLogError("A positive ambient absolute temperature T must be defined in Globals section"); return false; }
    if (m_P0 <= 0) { feLogError("A positive ambient absolute pressure P must be defined in Globals section"); return false; }

    for (int k=0; k<MAX_NC; ++k) {
        if (m_C[k] && (m_C[k]->Init() == false)) { feLogError("Failed to initialize coefficient C%d", k); return false; }
    }
    m_coefPath = GetFEModel()->ResolveInputPath(m_coefFile);
    if (SetupCoefficients() == false) return false;
    if (m_coefFile.empty() == false)
        feLog("real vapor isentropic: read ar and %d coefficients from %s\n", m_nc, m_coefPath.c_str());

    // ambient density from the equation of state at (T0, P0)
    const double That0 = m_T0/m_Tr;
    double x = log(That0*m_Pr/m_P0), G[4][4];
    bool bok = false;
    for (int i=0; i<100; ++i) {
        double Jv = exp(x);
        Sums(That0, Jv, 0, G);
        double f = G[0][1]/Jv - (m_P0 - m_Pr)/m_Pr;
        double df = -(G[0][1] + G[0][2])/Jv;
        if (df >= 0) break;
        double dx = -f/df;
        if (dx > 0.5) dx = 0.5; else if (dx < -0.5) dx = -0.5;
        x += dx;
        if (fabs(dx) < 1e-13) { bok = true; break; }
    }
    if (!bok) { feLogError("Could not evaluate the ambient density of the real vapor"); return false; }

    // The fit depends on its reference density only through c = rhor/rho0, which is the
    // fit's volume ratio Jv0 at the ambient state (T0, P0). The fluid density is the ambient
    // density rho0, from which the reference density of the fit follows.
    m_rho0 = (m_pFluid ? m_pFluid->ReferentialDensity() : 0);
    if (m_rho0 <= 0) { feLogError("A positive density must be defined for the fluid material (the vapor density at the ambient T and P)"); return false; }
    m_c = exp(x);
    m_rhor = m_c*m_rho0;

    // ambient entropy, internal energy and heat capacity ratio
    const double Jv0 = m_c;
    m_s0 = Entropy(That0, Jv0);
    m_u0 = InternalEnergy(That0, Jv0);
    Sums(That0, Jv0, 2, G);
    double cv = -That0*G[2][0] - 2*G[1][1] + (G[0][1] - G[0][2])/That0;
    double pT = G[1][1] + G[0][2]/That0;
    double pJ = -(G[0][1] + G[0][2])/Jv0;
    double cp = cv - That0*pT*pT/(Jv0*pJ);
    m_gam0 = ((cv > 0) && (cp > cv)) ? cp/cv : 1.4;

    return FEElasticFluid::Init();
}

//-----------------------------------------------------------------------------
void FERealVaporIsentropic::Serialize(DumpStream& ar)
{
    FEElasticFluid::Serialize(ar);
    if (ar.IsShallow()) return;
    ar & m_nc & m_T0 & m_P0 & m_rho0 & m_c & m_rhor & m_s0 & m_u0 & m_gam0;
    ar & m_coefPath;
    if (ar.IsLoading()) {
        double arsave = m_ar;
        SetupCoefficients();
        m_ar = arsave;
    }
}

//-----------------------------------------------------------------------------
//! G[q][r] = sum_k k!/(k-r)! C_k^(q)(That) L^(k-r), with L = ln(That/Jv)
void FERealVaporIsentropic::Sums(double That, double Jv, int nq, double G[4][4]) const
{
    for (int q=0; q<4; ++q)
        for (int r=0; r<4; ++r) G[q][r] = 0;

    const double L = log(That/Jv);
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
        double ff = 1;
        for (int r=0; (r<4) && (r<=k); ++r) {
            const double w = ff*Lp[k-r];
            for (int q=0; q<=nq; ++q) G[q][r] += w*c[q];
            ff *= (k - r);
        }
    }
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::Entropy(double That, double Jv) const
{
    double G[4][4];
    Sums(That, Jv, 1, G);
    return -m_Pr/(m_rhor*m_Tr)*(G[1][0] + G[0][1]/That);
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::InternalEnergy(double That, double Jv) const
{
    double G[4][4];
    Sums(That, Jv, 1, G);
    // u = a + T s = (Pr/rhor)[ar + G00 - That G10 - G01]
    return m_Pr/m_rhor*(m_ar + G[0][0] - That*G[1][0] - G[0][1]);
}

//-----------------------------------------------------------------------------
//! solve s(That, Jv) = s0 for That (Newton on ln That, with ds/dln(T) = cv)
bool FERealVaporIsentropic::SolveTemperature(double Jv, double& That) const
{
    const double Jv0 = m_c;
    double y = log(m_T0/m_Tr) + (1 - m_gam0)*log(Jv/Jv0);
    const double sc = m_Pr/(m_rhor*m_Tr);
    double G[4][4];
    for (int i=0; i<100; ++i) {
        double Th = exp(y);
        Sums(Th, Jv, 2, G);
        double s = -sc*(G[1][0] + G[0][1]/Th);
        double cv = sc*(-Th*G[2][0] - 2*G[1][1] + (G[0][1] - G[0][2])/Th);
        if (cv <= 0) { That = Th; return false; }
        double dy = -(s - m_s0)/cv;
        if (dy > 0.5) dy = 0.5; else if (dy < -0.5) dy = -0.5;
        y += dy;
        if (fabs(dy) < 1e-14) { That = exp(y); return true; }
    }
    That = exp(y);
    return false;
}

//-----------------------------------------------------------------------------
bool FERealVaporIsentropic::IsentropicState(double J, double& T, double& p, double& dp, double& d2p) const
{
    const double Jv = m_c*J;
    double That;
    if (SolveTemperature(Jv, That) == false) {
        // no isentropic state: return NaN so that the solver rejects the iterate and cuts back
        T = p = dp = d2p = std::numeric_limits<double>::quiet_NaN();
        return false;
    }

    double G[4][4];
    Sums(That, Jv, 3, G);
    const double Pr = m_Pr, Tr = m_Tr, rr = m_rhor;
    const double J2 = Jv*Jv, J3 = J2*Jv, Th2 = That*That;
    T = That*Tr;

    // partial derivatives of p(T,Jv) and cv(T,Jv)
    const double pv   = Pr*G[0][1]/Jv;
    const double pJ   = -Pr*(G[0][1] + G[0][2])/J2;
    const double pJJ  = Pr*(2*G[0][1] + 3*G[0][2] + G[0][3])/J3;
    const double pT   = Pr/(Jv*Tr)*(G[1][1] + G[0][2]/That);
    const double pTT  = Pr/(Jv*Tr*Tr)*(G[2][1] + 2*G[1][2]/That + (G[0][3] - G[0][2])/Th2);
    const double pJT  = -Pr/(J2*Tr)*(G[1][1] + G[1][2] + (G[0][2] + G[0][3])/That);
    const double cv   = Pr/(rr*Tr)*(-That*G[2][0] - 2*G[1][1] + (G[0][1] - G[0][2])/That);
    const double cvJ  = Pr/(rr*Tr)*(That*G[2][1] + 2*G[1][2] + (G[0][3] - G[0][2])/That)/Jv;
    const double cvT  = Pr/(rr*Tr*Tr)*(-G[2][0] - That*G[3][0] - 3*G[2][1] + (G[1][1] - 3*G[1][2])/That
                      + (2*G[0][2] - G[0][3] - G[0][1])/Th2);

    // isentrope: dT/dJv = -T pT/(rhor cv)
    const double T1 = -T*pT/(rr*cv);
    const double T2 = -((T1*pT + T*(pJT + pTT*T1))/cv - T*pT*(cvJ + cvT*T1)/(cv*cv))/rr;

    const double dpv  = pJ + pT*T1;
    const double d2pv = pJJ + 2*pJT*T1 + pTT*T1*T1 + pT*T2;

    p   = Pr + pv - m_P0;
    dp  = m_c*dpv;
    d2p = m_c*m_c*d2pv;
    return true;
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::FluidJ(FEMaterialPoint& mp) const
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    return 1 + fp.m_ef;
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::Pressure(FEMaterialPoint& mp)
{
    double T, p, dp, d2p;
    IsentropicState(FluidJ(mp), T, p, dp, d2p);
    return p;
}

//-----------------------------------------------------------------------------
//! gauge temperature (relative to the ambient temperature)
double FERealVaporIsentropic::Temperature(FEMaterialPoint& mp)
{
    double T, p, dp, d2p;
    IsentropicState(FluidJ(mp), T, p, dp, d2p);
    return T - m_T0;
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::Tangent_Strain(FEMaterialPoint& mp)
{
    double T, p, dp, d2p;
    IsentropicState(FluidJ(mp), T, p, dp, d2p);
    return dp;
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::Tangent_Strain_Strain(FEMaterialPoint& mp)
{
    double T, p, dp, d2p;
    IsentropicState(FluidJ(mp), T, p, dp, d2p);
    return d2p;
}

//-----------------------------------------------------------------------------
//! specific strain energy of the gauge pressure: -int_1^J p/rho0 dJ = (u - u0) + (P0 - Pr)/rho0 (J - 1),
//! since along the isentrope du = -pv dJ/rho0, where pv = P - Pr is the gauge pressure of the fit
double FERealVaporIsentropic::SpecificFreeEnergy(FEMaterialPoint& mp)
{
    const double J = FluidJ(mp), Jv = m_c*J;
    double That;
    if (SolveTemperature(Jv, That) == false) return std::numeric_limits<double>::quiet_NaN();
    return InternalEnergy(That, Jv) - m_u0 + (m_P0 - m_Pr)/m_rho0*(J - 1);
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::SpecificStrainEnergy(FEMaterialPoint& mp)
{
    return SpecificFreeEnergy(mp);
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::IsochoricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    const double Jv = m_c*FluidJ(mp);
    double That, G[4][4];
    if (SolveTemperature(Jv, That) == false) return std::numeric_limits<double>::quiet_NaN();
    Sums(That, Jv, 2, G);
    return m_Pr/(m_rhor*m_Tr)*(-That*G[2][0] - 2*G[1][1] + (G[0][1] - G[0][2])/That);
}

//-----------------------------------------------------------------------------
double FERealVaporIsentropic::IsobaricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    const double Jv = m_c*FluidJ(mp);
    double That, G[4][4];
    if (SolveTemperature(Jv, That) == false) return std::numeric_limits<double>::quiet_NaN();
    Sums(That, Jv, 2, G);
    double cv = m_Pr/(m_rhor*m_Tr)*(-That*G[2][0] - 2*G[1][1] + (G[0][1] - G[0][2])/That);
    double pT = m_Pr/(Jv*m_Tr)*(G[1][1] + G[0][2]/That);
    double pJ = -m_Pr*(G[0][1] + G[0][2])/(Jv*Jv);
    return cv - That*m_Tr*pT*pT/(m_rhor*pJ);
}

//-----------------------------------------------------------------------------
//! dilatation along the isentrope for a given gauge pressure (T is ignored)
bool FERealVaporIsentropic::Dilatation(const double T, const double p, double& e)
{
    const double Phat = 1 + p/m_P0;
    if (Phat <= 0) return false;
    double x = -log(Phat)/m_gam0;   // ideal-gas isentrope as initial guess, x = ln J
    for (int i=0; i<100; ++i) {
        double J = exp(x), Tk, pk, dp, d2p;
        if (IsentropicState(J, Tk, pk, dp, d2p) == false) return false;
        if (dp >= 0) return false;
        double dx = -(pk - p)/(J*dp);
        if (dx > 0.5) dx = 0.5; else if (dx < -0.5) dx = -0.5;
        x += dx;
        if (fabs(dx) < 1e-12) { e = exp(x) - 1; return true; }
    }
    return false;
}
