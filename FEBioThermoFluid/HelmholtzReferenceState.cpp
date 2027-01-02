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
#include "HelmholtzReferenceState.h"
#include "HelmholtzEOS.h"
#include "HelmholtzEOSReader.h"
#include "HelmholtzTransport.h"
#include "IAPWS95.h"
#include <cstdio>

bool HelmholtzReferenceState(const char* szfile, const char* szunits, double T, double P,
                             int phase, HelmholtzReference& ref, std::string& err)
{
    ref = HelmholtzReference();
    err.clear();

    // the equation of state
    HelmholtzEOS fileEOS;
    const HelmholtzEOS* eos = nullptr;
    const bool bwater = ((szfile == nullptr) || (szfile[0] == 0));
    if (bwater) eos = &IAPWS95::Water();
    else {
        if (ReadHelmholtzEOSFile(szfile, fileEOS, err) == false) return false;
        eos = &fileEOS;
    }
    ref.name = eos->name;

    double L, M, t;
    if (!HelmholtzUnitScales(szunits, L, M, t)) { err = std::string("unit system \"") + (szunits ? szunits : "") + "\" is not recognized"; return false; }
    const double Df = M/(L*L*L);    // SI value of the model units of density
    const double Pf = M/(L*t*t);    // pressure
    const double Vf = M/(L*t);      // viscosity
    const double Kf = M*L/(t*t*t);  // thermal conductivity

    if (!(T > 0)) { err = "the referential temperature T must be positive"; return false; }
    if (!(P > 0)) { err = "the referential pressure P must be positive"; return false; }
    const double pSI = P*Pf;

    // the branch
    bool bliq = false;
    if (T >= eos->Tc) ref.phase = HelmholtzReference::SUPERCRITICAL;
    else {
        const double psat = eos->SaturationPressure(T);
        ref.Psat = psat/Pf;
        if (phase == HelmholtzReference::LIQUID) bliq = true;
        else if (phase == HelmholtzReference::VAPOR) bliq = false;
        else bliq = (pSI > psat);
        ref.phase = (bliq ? HelmholtzReference::LIQUID : HelmholtzReference::VAPOR);
    }

    double rho;
    if (!eos->Density(T, pSI, bliq, rho)) {
        err = "no " + std::string(ref.phase == HelmholtzReference::SUPERCRITICAL ? "supercritical" : (bliq ? "liquid" : "vapor")) +
              " state of " + eos->name + " exists at the referential temperature and pressure";
        return false;
    }
    ref.rho = rho/Df;

    // range of validity
    char sz[256];
    if ((eos->Tmin > 0) && (T < eos->Tmin)) { snprintf(sz, sizeof(sz), "T is below the lower limit of the equation of state (%g K). ", eos->Tmin); ref.warning += sz; }
    if ((eos->Tmax > 0) && (T > eos->Tmax)) { snprintf(sz, sizeof(sz), "T is above the upper limit of the equation of state (%g K). ", eos->Tmax); ref.warning += sz; }
    if ((eos->pmax > 0) && (pSI > eos->pmax)) { snprintf(sz, sizeof(sz), "P is above the upper limit of the equation of state (%g Pa). ", eos->pmax); ref.warning += sz; }

    // transport properties
    double mu = 0, mu_r, mu_T, lam = 0, lam_r, lam_T;
    if (bwater) {
        IAPWS95::Viscosity(rho, T, mu, mu_r, mu_T);
        IAPWS95::ThermalConductivity(rho, T, lam, lam_r, lam_T);
        ref.bmu = ref.bK = true;
    }
    else if (eos->transport) {
        eos->transport->Evaluate(*eos, rho, T, mu, mu_r, mu_T, lam, lam_r, lam_T);
        ref.bmu = eos->transport->HasViscosity();
        ref.bK = eos->transport->HasConductivity();
    }
    if (ref.bmu) ref.mu = mu/Vf;
    if (ref.bK) ref.K = lam/Kf;

    return true;
}
