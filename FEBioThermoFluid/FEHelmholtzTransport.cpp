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
#include "HelmholtzTransport.h"
#include "IAPWS95.h"
#include <FECore/log.h>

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
    if (eos == nullptr) { feLogError("%s requires a thermo-fluid with a Helmholtz or IAPWS-95 elastic response", PropertyName()); return false; }
    if (!Available(*eos)) { feLogError("%s: the coefficient file of %s has no such correlation", PropertyName(), eos->name.c_str()); return false; }
    if (eos->transport) {
        const HelmholtzTransport& tr = *eos->transport;
        const std::string& ref = (dynamic_cast<FEHelmholtzViscosity*>(this) ? tr.viscosityReference : tr.conductivityReference);
        if (!ref.empty()) feLog("%s of %s: %s\n", PropertyName(), eos->name.c_str(), ref.c_str());
    }
    return FEIAPWSTransport::Init();
}

//-----------------------------------------------------------------------------
void FEHelmholtzTransport::Transport(double rho, double T, double& mu, double& mu_rho, double& mu_T,
                                     double& lam, double& lam_rho, double& lam_T) const
{
    const HelmholtzEOS& eos = *FindEOS();
    if (eos.transport) eos.transport->Evaluate(eos, rho, T, mu, mu_rho, mu_T, lam, lam_rho, lam_T);
    else {
        // IAPWS-95 water
        IAPWS95::Viscosity(rho, T, mu, mu_rho, mu_T);
        IAPWS95::ThermalConductivity(rho, T, lam, lam_rho, lam_T);
    }
}

//=============================================================================
BEGIN_FECORE_CLASS(FEHelmholtzViscosity, FEThermoFluidProperty)
END_FECORE_CLASS();

bool FEHelmholtzViscosity::Available(const HelmholtzEOS& eos) const
{
    return (eos.transport ? eos.transport->HasViscosity() : (&eos == &IAPWS95::Water()));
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
    return (eos.transport ? eos.transport->HasConductivity() : (&eos == &IAPWS95::Water()));
}

void FEHelmholtzThermalConductivity::SIValue(double rho, double T, double& f, double& f_rho, double& f_T) const
{
    double m, mr, mT;
    Transport(rho, T, m, mr, mT, f, f_rho, f_T);
}
