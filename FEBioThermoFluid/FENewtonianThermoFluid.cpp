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
#include "FENewtonianThermoFluid.h"
#include "FEThermoFluid.h"
#include "FEThermalPropConst.h"
#include <FEBioFluid/FEFluid.h>
#include <FEBioFluid/FEBiphasicFSI.h>
#include <FECore/log.h>
#include <FECore/FEModel.h>
#include <FECore/FECoreKernel.h>

// define the material parameters
BEGIN_FECORE_CLASS(FENewtonianThermoFluid, FEThermoViscousFluid)
    ADD_PARAMETER(m_kappa, FE_RANGE_GREATER_OR_EQUAL(0.0), "kappa")->setUnits(UNIT_VISCOSITY)->setLongName("referential bulk viscosity");
    ADD_PARAMETER(m_mu   , FE_RANGE_GREATER_OR_EQUAL(0.0), "mu"   )->setUnits(UNIT_VISCOSITY)->setLongName("referential shear viscosity");

// Optional artificial bulk viscosity for shock capturing (active in compression only)
    ADD_PARAMETER(m_Cq   , FE_RANGE_GREATER_OR_EQUAL(0.0), "Cq"   )->setLongName("quadratic artificial bulk viscosity coefficient");
    ADD_PARAMETER(m_Cl   , FE_RANGE_GREATER_OR_EQUAL(0.0), "Cl"   )->setLongName("linear artificial bulk viscosity coefficient");

// Optionally add strain-dependent normalized viscosity relations
    ADD_PROPERTY(m_kappahat, "kappahat", FEProperty::Optional)->SetLongName("normalized bulk viscosity");
    ADD_PROPERTY(m_muhat, "muhat", FEProperty::Optional)->SetLongName("normalized shear viscosity");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! Constructor.
FENewtonianThermoFluid::FENewtonianThermoFluid(FEModel* pfem) : FEThermoViscousFluid(pfem)
{
    m_kappa = 0;
    m_mu = 0;
    m_Cq = 0;
    m_Cl = 0;
    m_kappahat = nullptr;
    m_muhat = nullptr;
}

//-----------------------------------------------------------------------------
//! initialization
bool FENewtonianThermoFluid::Init()
{
    FEModel* pfem = GetFEModel();
    if (m_kappahat == nullptr) {
        m_kappahat = fecore_alloc(FEThermalPropConst, pfem);
    }
    m_kappahat->Init();
    if (m_muhat == nullptr) {
        m_muhat = fecore_alloc(FEThermalPropConst, pfem);
    }
    m_muhat->Init();
    m_Tr = GetFEModel()->GetGlobalConstant("T");
    if (m_Tr <= 0) { feLogError("A positive absolute temperature T must be defined in Globals section");     return false; }
    if (((m_Cq > 0) || (m_Cl > 0)) && (dynamic_cast<FEThermoFluid*>(GetParent()) == nullptr)) {
        feLogError("Artificial bulk viscosity (Cq, Cl) requires a thermo-fluid material as the parent of the viscous material.");
        return false;
    }

    return FEViscousFluid::Init();
}

//-----------------------------------------------------------------------------
//! viscous stress
mat3ds FENewtonianThermoFluid::Stress(FEMaterialPoint& pt)
{
    FEFluidMaterialPoint& vt = *pt.ExtractData<FEFluidMaterialPoint>();
    
    mat3ds D = vt.RateOfDeformation();
    
    double mu = ShearViscosity(pt);
    double kappa = BulkViscosity(pt);
    
    mat3ds s = mat3dd(1.0)*(D.tr()*(kappa - 2.*mu/3.)) + D*(2*mu);
        
    return s;
}

//-----------------------------------------------------------------------------
//! tangent of stress with respect to strain J
mat3ds FENewtonianThermoFluid::Tangent_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& vt = *mp.ExtractData<FEFluidMaterialPoint>();
    
    mat3ds D = vt.RateOfDeformation();
    
    double dmudJ = TangentShearViscosityStrain(mp);
    double dkappadJ = TangentBulkViscosityStrain(mp);
    if ((m_Cq > 0) || (m_Cl > 0)) {
        double dkads, dkadJ;
        ArtificialBulkViscosity(mp, &dkads, &dkadJ);
        dkappadJ += dkadJ;
    }
    
    mat3ds dsdJ = mat3dd(1.0)*(D.tr()*(dkappadJ - 2.*dmudJ/3.)) + D*(2*dmudJ);
        
    return dsdJ;
}

//-----------------------------------------------------------------------------
//! tangent of stress with respect to rate of deformation tensor D
tens4ds FENewtonianThermoFluid::Tangent_RateOfDeformation(FEMaterialPoint& mp)
{
    mat3dd I(1.0);
    double mu = ShearViscosity(mp);
    double kappa = BulkViscosity(mp);
    
    // the artificial bulk viscosity depends on tr(D), so d(kappa*trD)/d(trD) = kappa + trD*dkappa/dtrD
    if ((m_Cq > 0) || (m_Cl > 0)) {
        FEFluidMaterialPoint& vt = *mp.ExtractData<FEFluidMaterialPoint>();
        double trD = vt.RateOfDeformation().tr();
        double dkads;
        ArtificialBulkViscosity(mp, &dkads);
        kappa -= trD*dkads;    // s = -trD
    }
    
    tens4ds c = dyad1s(I)*(kappa - 2.*mu/3.) + dyad4s(I)*(2*mu);
    
    return c;
}

//-----------------------------------------------------------------------------
//! tangent of stress with respect to temperature T
mat3ds FENewtonianThermoFluid::Tangent_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& vt = *mp.ExtractData<FEFluidMaterialPoint>();
    
    mat3ds D = vt.RateOfDeformation();
    
    double dkappa = TangentBulkViscosityTemperature(mp);
    double dmu = TangentShearViscosityTemperature(mp);
    if ((m_Cq > 0) || (m_Cl > 0)) {
        double dkadT;
        ArtificialBulkViscosity(mp, nullptr, nullptr, &dkadT);
        dkappa += dkadT;
    }
    
    mat3ds ds = mat3dd(1.0)*(D.tr()*(dkappa - 2.*dmu/3.)) + D*(2*dmu);
        
    return ds;
}

//-----------------------------------------------------------------------------
//! calculate viscosities
double FENewtonianThermoFluid::ShearViscosity(FEMaterialPoint& mp) {
    return m_mu*m_muhat->NormalizedProperty(mp);
}

double FENewtonianThermoFluid::TangentShearViscosityTemperature(FEMaterialPoint& mp) {
    return m_mu*m_muhat->Tangent_NormalizedProperty_Temperature(mp);
}

double FENewtonianThermoFluid::TangentShearViscosityStrain(FEMaterialPoint& mp) {
    return m_mu*m_muhat->Tangent_NormalizedProperty_Strain(mp);
}

//! bulk viscosity (including the artificial bulk viscosity, when active)
double FENewtonianThermoFluid::BulkViscosity(FEMaterialPoint& mp) {
    double kappa = m_kappa*m_kappahat->NormalizedProperty(mp);
    if ((m_Cq > 0) || (m_Cl > 0)) kappa += ArtificialBulkViscosity(mp);
    return kappa;
}

//! temperature tangent of the physical bulk viscosity (excludes the artificial part)
double FENewtonianThermoFluid::TangentBulkViscosityTemperature(FEMaterialPoint& mp) {
    return m_kappa*m_kappahat->Tangent_NormalizedProperty_Temperature(mp);
}

//! strain tangent of the physical bulk viscosity (excludes the artificial part)
double FENewtonianThermoFluid::TangentBulkViscosityStrain(FEMaterialPoint& mp) {
    return m_kappa*m_kappahat->Tangent_NormalizedProperty_Strain(mp);
}

//-----------------------------------------------------------------------------
//! Artificial bulk viscosity for shock capturing (von Neumann-Richtmyer + Landshoff),
//! as in FENewtonianFluid:
//!
//!   kappa_a = rho*h*(Cq*h*phi(s) + Cl*c*w(s)),   s = -tr(D) (compression rate)
//!
//! where h is the element length along the local flow direction, c the isothermal
//! acoustic speed, rho*c = sqrt(-rhor*dp/dJ), w(s) a smoothed Heaviside step and
//! phi(s) a smoothed max(s,0). The smoothing width is eps = 0.01*c/h; its dependence on
//! J and T (through c) is included in the tangents. kappa_a is not scaled by kappahat.
double FENewtonianThermoFluid::ArtificialBulkViscosity(FEMaterialPoint& mp, double* dk_ds, double* dk_dJ, double* dk_dT)
{
    if (dk_ds) *dk_ds = 0;
    if (dk_dJ) *dk_dJ = 0;
    if (dk_dT) *dk_dT = 0;
    if ((m_Cq <= 0) && (m_Cl <= 0)) return 0;
    
    FEThermoFluid* fluid = dynamic_cast<FEThermoFluid*>(GetParent());
    if ((fluid == nullptr) || (mp.m_elem == nullptr)) return 0;
    FEThermoElasticFluid* elastic = fluid->GetElastic();
    if (elastic == nullptr) return 0;
    
    FEFluidMaterialPoint& vt = *mp.ExtractData<FEFluidMaterialPoint>();
    double J = 1.0 + vt.m_ef;
    double s = -vt.RateOfDeformation().tr();
    
    // element length along the flow direction
    double h = FENewtonianFluid::FlowElementLength(mp);
    if (h <= 0) return 0;
    
    // density and acoustic impedance: rho*c = sqrt(-rhor*dp/dJ)
    double rhor = fluid->ReferentialDensity();
    double rho = rhor/J;
    double dpJ = elastic->Tangent_Strain(mp);
    double rc2 = -rhor*dpJ;
    double rhoc = (rc2 > 0) ? sqrt(rc2) : 0;
    double c = (rho > 0) ? rhoc/rho : 0;
    
    // smoothed switches
    double eps = 0.01*c/h;
    bool beps = (eps > 0);
    if (!beps) eps = 1e-12;
    double r = sqrt(s*s + eps*eps);
    double w = 0.5*(1.0 + s/r);     // smoothed Heaviside(s)
    double phi = 0.5*(s + r);       // smoothed max(s,0), phi' = w
    double dw = 0.5*eps*eps/(r*r*r);
    // derivatives with respect to the smoothing width eps (which depends on J and T through c)
    double dphie = beps ? 0.5*eps/r : 0;
    double dwe = beps ? -0.5*s*eps/(r*r*r) : 0;
    
    double ka = m_Cq*rho*h*h*phi + m_Cl*rhoc*h*w;
    
    if (dk_ds) *dk_ds = m_Cq*rho*h*h*w + m_Cl*rhoc*h*dw;
    if (dk_dJ) {
        double drho = -rho/J;
        double drhoc = (rhoc > 0) ? -rhor*elastic->Tangent_Strain_Strain(mp)/(2*rhoc) : 0;
        double deps = (rho > 0) ? 0.01*(drhoc - c*drho)/(rho*h) : 0;
        *dk_dJ = m_Cq*h*h*(phi*drho + rho*dphie*deps) + m_Cl*h*(w*drhoc + rhoc*dwe*deps);
    }
    if (dk_dT) {
        // rho does not depend on T; only the acoustic impedance does
        double drhoc = (rhoc > 0) ? -rhor*elastic->Tangent_Strain_Temperature(mp)/(2*rhoc) : 0;
        double deps = (rho > 0) ? 0.01*drhoc/(rho*h) : 0;
        *dk_dT = m_Cq*h*h*rho*dphie*deps + m_Cl*h*(w*drhoc + rhoc*dwe*deps);
    }
    return ka;
}
