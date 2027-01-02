/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2027 University of Utah, The Trustees of Columbia University in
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
#include "FEHelmholtzFluid.h"
#include "HelmholtzEOSReader.h"
#include <FEBioFluid/FEFluidMaterialPoint.h>
#include "FEThermoFluidMaterialPoint.h"
#include <FECore/FEModel.h>
#include <FECore/log.h>
#include <limits>

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FEHelmholtzFluid, FEThermoElasticFluid)
    ADD_PARAMETER(m_coefFile, "coefficients")->setLongName("coefficient file")->SetFlags(FE_PARAM_FILE);
    ADD_PARAMETER(m_phase, "phase", 0, "auto\0liquid\0vapor\0");
END_FECORE_CLASS();

FEHelmholtzFluid::FEHelmholtzFluid(FEModel* pfem) : FEThermoElasticFluid(pfem)
{
    m_Pr = m_Tr = m_rhor = 0;
    m_Df = m_Pf = m_Ef = 1;
    m_bliq = true;
    m_phase = PHASE_AUTO;
    m_eos = nullptr;
}

//-----------------------------------------------------------------------------
bool FEHelmholtzFluid::SetupEOS()
{
    if (m_coefFile.empty()) { feLogError("Helmholtz: a coefficient file must be given"); return false; }
    m_eosFile.reset(new HelmholtzEOS);
    std::string err;
    if (ReadHelmholtzEOSFile(m_coefPath.c_str(), *m_eosFile, err) == false) { feLogError("%s", err.c_str()); m_eosFile.reset(); return false; }
    m_eos = m_eosFile.get();
    feLog("Helmholtz: read the equation of state of %s from %s\n", m_eos->name.c_str(), m_coefPath.c_str());
    return true;
}

//-----------------------------------------------------------------------------
const HelmholtzEOS* FEHelmholtzFluid::GetEOS()
{
    if (m_eos == nullptr) {
        m_coefPath = GetFEModel()->ResolveInputPath(m_coefFile);
        if (SetupEOS() == false) return nullptr;
    }
    return m_eos;
}

//-----------------------------------------------------------------------------
bool FEHelmholtzFluid::Init()
{
    m_Tr = GetGlobalConstant("T");
    m_Pr = GetGlobalConstant("P");
    if (m_Tr <= 0) { feLogError("A positive referential absolute temperature T must be defined in Globals section"); return false; }
    if (m_Pr <= 0) { feLogError("A positive referential absolute pressure P must be defined in Globals section"); return false; }

    FEThermoFluid* pMat = dynamic_cast<FEThermoFluid*>(GetParent());
    if (pMat == nullptr) { feLogError("The Helmholtz fluid must be the elastic component of a thermo-fluid material"); return false; }
    m_rhor = pMat->ReferentialDensity();

    if (GetEOS() == nullptr) return false;
    const char* szname = m_eos->name.c_str();

    const char* szunits = GetFEModel()->GetUnits();
    double L, M, t;
    if (!HelmholtzUnitScales(szunits, L, M, t)) { feLogError("%s: unit system \"%s\" is not recognized", szname, szunits); return false; }
    m_Df = M/(L*L*L);
    m_Pf = M/(L*t*t);
    m_Ef = L*L/(t*t);

    // the branch is the one given by phase, or else the one of the referential density;
    // check that the referential density matches the referential state
    const double rhoSI = m_rhor*m_Df;
    if (m_phase == PHASE_LIQUID) m_bliq = true;
    else if (m_phase == PHASE_VAPOR) m_bliq = false;
    else m_bliq = (rhoSI > m_eos->rhoc);
    double rho0;
    if (!m_eos->Density(m_Tr, m_Pr*m_Pf, m_bliq, rho0)) {
        feLogError("%s: no %s state exists at the referential temperature and pressure", szname, (m_bliq ? "liquid" : "vapor"));
        return false;
    }
    if ((m_eos->Tmin > 0) && (m_Tr < m_eos->Tmin))
        feLogWarning("%s: the referential temperature is below the lower limit of the equation of state (%lg K)", szname, m_eos->Tmin);
    if ((m_eos->Tmax > 0) && (m_Tr > m_eos->Tmax))
        feLogWarning("%s: the referential temperature is above the upper limit of the equation of state (%lg K)", szname, m_eos->Tmax);
    if ((m_eos->pmax > 0) && (m_Pr*m_Pf > m_eos->pmax))
        feLogWarning("%s: the referential pressure is above the upper limit of the equation of state (%lg Pa)", szname, m_eos->pmax);
    if (fabs(rhoSI - rho0) > 1e-6*rho0)
        feLogWarning("%s: the referential density should be %.12g for zero gauge pressure at the referential state (it is %.12g)", szname, rho0/m_Df, m_rhor);

    return true;
}

//-----------------------------------------------------------------------------
void FEHelmholtzFluid::Serialize(DumpStream& ar)
{
    FEThermoElasticFluid::Serialize(ar);
    if (ar.IsShallow()) return;
    ar & m_Pr & m_Tr & m_rhor & m_Df & m_Pf & m_Ef & m_bliq & m_phase;
    ar & m_coefPath;
    if (ar.IsLoading()) SetupEOS();
}

//-----------------------------------------------------------------------------
void FEHelmholtzFluid::SIState(FEMaterialPoint& mp, double& rho, double& T)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    rho = m_rhor*m_Df/(1 + fp.m_ef);
    T = m_Tr + tf.m_T;
}

HelmholtzState FEHelmholtzFluid::State(FEMaterialPoint& mp)
{
    double rho, T;
    SIState(mp, rho, T);
    HelmholtzState st;
    if (!m_eos->Evaluate(rho, T, st)) {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        st.rho = rho; st.T = T;
        st.p = st.p_rho = st.p_T = st.p_rhorho = st.p_rhoT = st.p_TT = nan;
        st.a = st.s = st.u = st.h = st.cv = st.cp = st.w = st.cv_rho = st.cv_T = nan;
    }
    return st;
}

//-----------------------------------------------------------------------------
// with rho = rhor/J: drho/dJ = -rho/J, d2rho/dJ2 = 2 rho/J^2
double FEHelmholtzFluid::Pressure(FEMaterialPoint& mp)
{
    HelmholtzState st = State(mp);
    return st.p/m_Pf - m_Pr;
}

double FEHelmholtzFluid::Tangent_Strain(FEMaterialPoint& mp)
{
    HelmholtzState st = State(mp);
    const double J = m_rhor*m_Df/st.rho;
    return -st.rho/J*st.p_rho/m_Pf;
}

double FEHelmholtzFluid::Tangent_Strain_Strain(FEMaterialPoint& mp)
{
    HelmholtzState st = State(mp);
    const double J = m_rhor*m_Df/st.rho;
    return (st.rho*st.rho*st.p_rhorho + 2*st.rho*st.p_rho)/(J*J)/m_Pf;
}

double FEHelmholtzFluid::Tangent_Temperature(FEMaterialPoint& mp)
{
    HelmholtzState st = State(mp);
    return st.p_T/m_Pf;
}

double FEHelmholtzFluid::Tangent_Temperature_Temperature(FEMaterialPoint& mp)
{
    HelmholtzState st = State(mp);
    return st.p_TT/m_Pf;
}

double FEHelmholtzFluid::Tangent_Strain_Temperature(FEMaterialPoint& mp)
{
    HelmholtzState st = State(mp);
    const double J = m_rhor*m_Df/st.rho;
    return -st.rho/J*st.p_rhoT/m_Pf;
}

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// The equation of state gives the free energy a_abs whose density derivative is the
// absolute pressure, P = rho^2 da_abs/drho. The model uses the gauge pressure
// p = P - Pr, so its free energy is a = a_abs + Pr/rho (rho^2 d(Pr/rho)/drho = -Pr).
// Then u = a + T s = h - p/rho and h = u + p/rho equals the tabulated (NIST) enthalpy,
// while s is unchanged.
double FEHelmholtzFluid::SpecificFreeEnergy(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    const double J = 1 + fp.m_ef;
    return State(mp).a/m_Ef + m_Pr*J/m_rhor;
}

double FEHelmholtzFluid::SpecificEntropy(FEMaterialPoint& mp)
{
    return State(mp).s/m_Ef;
}

double FEHelmholtzFluid::SpecificStrainEnergy(FEMaterialPoint& mp)
{
    // part of the (gauge) free energy that varies with J: a(rho,T) - a(rhor,T)
    double rho, T;
    SIState(mp, rho, T);
    HelmholtzState st, sr;
    if (!m_eos->Evaluate(rho, T, st) || !m_eos->Evaluate(m_rhor*m_Df, T, sr)) return std::numeric_limits<double>::quiet_NaN();
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    const double J = 1 + fp.m_ef;
    return (st.a - sr.a)/m_Ef + m_Pr*(J - 1)/m_rhor;
}

double FEHelmholtzFluid::IsochoricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    return State(mp).cv/m_Ef;
}

double FEHelmholtzFluid::Tangent_cv_Strain(FEMaterialPoint& mp)
{
    HelmholtzState st = State(mp);
    const double J = m_rhor*m_Df/st.rho;
    return -st.rho/J*st.cv_rho/m_Ef;
}

double FEHelmholtzFluid::Tangent_cv_Temperature(FEMaterialPoint& mp)
{
    return State(mp).cv_T/m_Ef;
}

double FEHelmholtzFluid::IsobaricSpecificHeatCapacity(FEMaterialPoint& mp)
{
    return State(mp).cp/m_Ef;
}

//-----------------------------------------------------------------------------
//! dilatation e = J - 1 from the gauge temperature T and gauge pressure p
bool FEHelmholtzFluid::Dilatation(const double T, const double p, double& e)
{
    double rho;
    if (!m_eos->Density(m_Tr + T, (p + m_Pr)*m_Pf, m_bliq, rho)) return false;
    e = m_rhor*m_Df/rho - 1;
    return true;
}
