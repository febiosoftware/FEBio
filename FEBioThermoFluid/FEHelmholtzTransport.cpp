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
#include "FEHelmholtzTransport.h"
#include "FEHelmholtzFluid.h"
#include "FEThermoFluid.h"
#include "FEThermoFluidMaterialPoint.h"
#include "HelmholtzEOS.h"
#include "HelmholtzTransport.h"
#include <FEBioFluid/FEFluidMaterialPoint.h>
#include <FECore/FEModel.h>
#include <FECore/log.h>

//-----------------------------------------------------------------------------
FEHelmholtzTransport::FEHelmholtzTransport(FEModel* pfem, const char* szparent) : FEThermoFluidProperty(pfem)
{
    m_szparent = szparent;
    m_Tr = m_rhorSI = 0;
    m_ref = 1;
}

//-----------------------------------------------------------------------------
const HelmholtzEOS* FEHelmholtzTransport::FindEOS() const
{
    if (m_eos) return m_eos;
    FEThermoFluid* pMat = nullptr;
    for (FECoreBase* p = const_cast<FEHelmholtzTransport*>(this)->GetParent(); p && (pMat == nullptr); p = p->GetParent()) pMat = dynamic_cast<FEThermoFluid*>(p);
    FEHelmholtzFluid* pHF = (pMat ? dynamic_cast<FEHelmholtzFluid*>(pMat->GetElastic()) : nullptr);
    m_eos = (pHF ? pHF->GetEOS() : nullptr);
    return m_eos;
}

//-----------------------------------------------------------------------------
bool FEHelmholtzTransport::Init()
{
    const HelmholtzEOS* eos = FindEOS();
    if (eos == nullptr) { feLogError("%s requires a thermo-fluid with a Helmholtz elastic response", PropertyName()); return false; }
    if (!Available(*eos)) { feLogError("%s: the coefficient file of %s has no such correlation", PropertyName(), eos->name.c_str()); return false; }
    const HelmholtzTransport& tr = *eos->transport;
    const std::string& ref = (dynamic_cast<FEHelmholtzViscosity*>(this) ? tr.viscosityReference : tr.conductivityReference);
    if (!ref.empty()) feLog("%s of %s: %s\n", PropertyName(), eos->name.c_str(), ref.c_str());

    m_Tr = GetGlobalConstant("T");
    if (m_Tr <= 0) { feLogError("A positive referential absolute temperature T must be defined in Globals section"); return false; }

    // the thermo-fluid material is an ancestor of this property
    FEThermoFluid* pMat = nullptr;
    for (FECoreBase* p = GetParent(); p && (pMat == nullptr); p = p->GetParent()) pMat = dynamic_cast<FEThermoFluid*>(p);
    if (pMat == nullptr) { feLogError("%s must belong to a thermo-fluid material", PropertyName()); return false; }

    const char* szunits = GetFEModel()->GetUnits();
    double L, M, t;
    if (!HelmholtzUnitScales(szunits, L, M, t)) { feLogError("%s: unit system \"%s\" is not recognized", PropertyName(), szunits); return false; }
    m_rhorSI = pMat->ReferentialDensity()*M/(L*L*L);
    double fr, fT;
    SIValue(m_rhorSI, m_Tr, m_ref, fr, fT);
    if (!(m_ref > 0)) { feLogError("%s: invalid value at the referential state", PropertyName()); return false; }

    // the parent's referential property should be the value at the referential state
    const double refval = m_ref/SIUnit(L, M, t);
    FEParam* pp = (GetParent() ? GetParent()->FindParameter(ParamString(m_szparent)) : nullptr);
    if (pp && (pp->type() == FE_PARAM_DOUBLE)) {
        double v = pp->value<double>();
        if (fabs(v - refval) > 1e-6*refval)
            feLogWarning("%s is normalized by its referential value: %s should be %.12g (it is %.12g)", PropertyName(), m_szparent, refval, v);
    }
    return true;
}

//-----------------------------------------------------------------------------
void FEHelmholtzTransport::Serialize(DumpStream& ar)
{
    FEThermoFluidProperty::Serialize(ar);
    if (ar.IsShallow()) return;
    ar & m_Tr & m_rhorSI & m_ref;
}

//-----------------------------------------------------------------------------
void FEHelmholtzTransport::Transport(double rho, double T, double& mu, double& mu_rho, double& mu_T,
                                     double& lam, double& lam_rho, double& lam_T) const
{
    const HelmholtzEOS& eos = *FindEOS();
    eos.transport->Evaluate(eos, rho, T, mu, mu_rho, mu_T, lam, lam_rho, lam_T);
}

//-----------------------------------------------------------------------------
void FEHelmholtzTransport::Value(FEMaterialPoint& mp, double& f, double& f_J, double& f_T)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    const double J = 1 + fp.m_ef;
    const double rho = m_rhorSI/J;
    double f_rho;
    SIValue(rho, m_Tr + tf.m_T, f, f_rho, f_T);
    f /= m_ref;
    f_J = -rho/J*f_rho/m_ref;       // rho = rhor/J
    f_T /= m_ref;
}

double FEHelmholtzTransport::NormalizedProperty(FEMaterialPoint& mp)
{
    double f, fJ, fT;
    Value(mp, f, fJ, fT);
    return f;
}

double FEHelmholtzTransport::Tangent_NormalizedProperty_Temperature(FEMaterialPoint& mp)
{
    double f, fJ, fT;
    Value(mp, f, fJ, fT);
    return fT;
}

double FEHelmholtzTransport::Tangent_NormalizedProperty_Strain(FEMaterialPoint& mp)
{
    double f, fJ, fT;
    Value(mp, f, fJ, fT);
    return fJ;
}

//=============================================================================
BEGIN_FECORE_CLASS(FEHelmholtzViscosity, FEThermoFluidProperty)
END_FECORE_CLASS();

bool FEHelmholtzViscosity::Available(const HelmholtzEOS& eos) const
{
    return (eos.transport && eos.transport->HasViscosity());
}

void FEHelmholtzViscosity::SIValue(double rho, double T, double& f, double& f_rho, double& f_T) const
{
    double l, lr, lT;
    Transport(rho, T, f, f_rho, f_T, l, lr, lT);
}

//=============================================================================
BEGIN_FECORE_CLASS(FEHelmholtzThermalConductivity, FEThermoFluidProperty)
END_FECORE_CLASS();

bool FEHelmholtzThermalConductivity::Available(const HelmholtzEOS& eos) const
{
    return (eos.transport && eos.transport->HasConductivity());
}

void FEHelmholtzThermalConductivity::SIValue(double rho, double T, double& f, double& f_rho, double& f_T) const
{
    double m, mr, mT;
    Transport(rho, T, m, mr, mT, f, f_rho, f_T);
}
