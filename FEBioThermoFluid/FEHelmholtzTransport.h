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
#pragma once
#include "FEIAPWSTransport.h"

class HelmholtzEOS;

//-----------------------------------------------------------------------------
//! Base class for the transport properties of a fluid described by the Helmholtz or IAPWS-95
//! elastic response. The correlations are those of the coefficient file of the Helmholtz fluid
//! (or the IAPWS correlations for IAPWS-95 water). As for the IAPWS properties, the property is
//! normalized by its value at the referential state, so the referential viscosity mu or
//! conductivity Kr of the parent material should be set to that value.
//!
class FEBIOTHERMOFLUID_API FEHelmholtzTransport : public FEIAPWSTransport
{
public:
    FEHelmholtzTransport(FEModel* pfem, const char* szparent) : FEIAPWSTransport(pfem, szparent) {}

    bool Init() override;

protected:
    //! equation of state of the Helmholtz fluid of the parent thermo-fluid
    const HelmholtzEOS* FindEOS() const;

    //! viscosity (Pa s) and conductivity (W/(m K)) with their derivatives
    void Transport(double rho, double T, double& mu, double& mu_rho, double& mu_T,
                   double& lam, double& lam_rho, double& lam_T) const;

    //! true if the fluid has a correlation for this property
    virtual bool Available(const HelmholtzEOS& eos) const = 0;

private:
    mutable const HelmholtzEOS* m_eos = nullptr;
};

//-----------------------------------------------------------------------------
//! shear viscosity of a Helmholtz fluid, normalized (for muhat)
class FEBIOTHERMOFLUID_API FEHelmholtzViscosity : public FEHelmholtzTransport
{
public:
    FEHelmholtzViscosity(FEModel* pfem) : FEHelmholtzTransport(pfem, "mu") {}
protected:
    void SIValue(double rho, double T, double& f, double& f_rho, double& f_T) const override;
    double SIUnit(double L, double M, double t) const override { return M/(L*t); }
    const char* PropertyName() const override { return "Helmholtz viscosity"; }
    bool Available(const HelmholtzEOS& eos) const override;
    DECLARE_FECORE_CLASS();
};

//-----------------------------------------------------------------------------
//! thermal conductivity of a Helmholtz fluid, normalized (for Khat)
class FEBIOTHERMOFLUID_API FEHelmholtzThermalConductivity : public FEHelmholtzTransport
{
public:
    FEHelmholtzThermalConductivity(FEModel* pfem) : FEHelmholtzTransport(pfem, "Kr") {}
protected:
    void SIValue(double rho, double T, double& f, double& f_rho, double& f_T) const override;
    double SIUnit(double L, double M, double t) const override { return M*L/(t*t*t); }
    const char* PropertyName() const override { return "Helmholtz thermal conductivity"; }
    bool Available(const HelmholtzEOS& eos) const override;
    DECLARE_FECORE_CLASS();
};
