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



#include "stdafx.h"
#include "FENewtonianFluid.h"
#include "FEFluid.h"
#include "FEViscConst.h"
#include "FEFluidMaterial.h"
#include <FECore/FEModel.h>
#include <FECore/FECoreKernel.h>
#include <FECore/FEMesh.h>
#include <FECore/FEElement.h>
#include <FECore/FESolidDomain.h>
#include <FECore/log.h>
#include <math.h>

// define the material parameters
BEGIN_FECORE_CLASS(FENewtonianFluid, FEViscousFluid)
    ADD_PARAMETER(m_kappa, FE_RANGE_GREATER_OR_EQUAL(0.0), "kappa")->setUnits(UNIT_VISCOSITY)->setLongName("bulk viscosity");
    ADD_PARAMETER(m_mu   , FE_RANGE_GREATER_OR_EQUAL(0.0), "mu"   )->setUnits(UNIT_VISCOSITY)->setLongName("shear viscosity");

// Optional artificial bulk viscosity for shock capturing (active in compression only)
    ADD_PARAMETER(m_Cq   , FE_RANGE_GREATER_OR_EQUAL(0.0), "Cq"   )->setLongName("quadratic artificial bulk viscosity coefficient");
    ADD_PARAMETER(m_Cl   , FE_RANGE_GREATER_OR_EQUAL(0.0), "Cl"   )->setLongName("linear artificial bulk viscosity coefficient");

// Optionally add strain-dependent normalized viscosity relations
    ADD_PROPERTY(m_kappahat, "kappahat", FEProperty::Optional)->SetLongName("normal. bulk viscosity vs strain");
    ADD_PROPERTY(m_muhat, "muhat", FEProperty::Optional)->SetLongName("normal. bulk viscosity vs strain");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! Constructor.
FENewtonianFluid::FENewtonianFluid(FEModel* pfem) : FEViscousFluid(pfem)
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
bool FENewtonianFluid::Init()
{
    FEModel* pfem = GetFEModel();
    if (m_kappahat == nullptr) {
        m_kappahat = fecore_alloc(FEViscConst, pfem);
    }
    m_kappahat->Init();
    if (m_muhat == nullptr) {
        m_muhat = fecore_alloc(FEViscConst, pfem);
    }
    m_muhat->Init();
    if (((m_Cq > 0) || (m_Cl > 0)) && (dynamic_cast<FEFluidMaterial*>(GetParent()) == nullptr)) {
        feLogError("Artificial bulk viscosity (Cq, Cl) requires a fluid material as the parent of the viscous material.");
        return false;
    }
    return FEViscousFluid::Init();
}

//-----------------------------------------------------------------------------
void FENewtonianFluid::Serialize(DumpStream& ar)
{
    FEViscousFluid::Serialize(ar);
    
    if (ar.IsShallow()) return;
    
}

//-----------------------------------------------------------------------------
//! viscous stress
mat3ds FENewtonianFluid::Stress(FEMaterialPoint& pt)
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
mat3ds FENewtonianFluid::Tangent_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& vt = *mp.ExtractData<FEFluidMaterialPoint>();
    
    mat3ds D = vt.RateOfDeformation();
    
    double dmudJ = m_mu*m_muhat->Tangent_NormalizedViscosity_Strain(mp);
    double dkappadJ = m_kappa*m_kappahat->Tangent_NormalizedViscosity_Strain(mp);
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
tens4ds FENewtonianFluid::Tangent_RateOfDeformation(FEMaterialPoint& mp)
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
//! dynamic shear viscosity
double FENewtonianFluid::ShearViscosity(FEMaterialPoint& mp)
{
    return m_mu*m_muhat->NormalizedViscosity(mp);
}

//! derivative of shear viscosity w.r.t. strain rate
double FENewtonianFluid::Tangent_ShearViscosity_StrainRate(FEMaterialPoint& mp)
{
	return 0.0;
}

//-----------------------------------------------------------------------------
//! bulk viscosity
double FENewtonianFluid::BulkViscosity(FEMaterialPoint& mp)
{
    double kappa = m_kappa*m_kappahat->NormalizedViscosity(mp);
    if ((m_Cq > 0) || (m_Cl > 0)) kappa += ArtificialBulkViscosity(mp);
    return kappa;
}

//-----------------------------------------------------------------------------
//! Element length along the local flow direction d = v/|v| at an integration point,
//!
//!   h = 2 / sum_a |d . grad N_a|
//!
//! (as in SUPG-type methods). For a parallelepiped element aligned with d this is the
//! edge length along d, so the length scale follows mesh grading in the flow direction
//! and ignores the element size across the flow (or the depth of a one-element-thick
//! planar mesh). Falls back to the cube root of the element volume when the velocity is
//! zero or the element is not a solid element. h is treated as independent of v in the
//! tangents.
double FENewtonianFluid::FlowElementLength(FEMaterialPoint& mp)
{
    FEElement* pe = mp.m_elem;
    if (pe == nullptr) return 0;

    FEFluidMaterialPoint& vt = *mp.ExtractData<FEFluidMaterialPoint>();
    double vn = vt.m_vft.norm();
    if ((pe->Class() == FE_ELEM_SOLID) && (vn > 0)) {
        FESolidElement& el = static_cast<FESolidElement&>(*pe);
        FESolidDomain* dom = dynamic_cast<FESolidDomain*>(el.GetMeshPartition());
        int n = mp.m_index;
        if (dom && (n >= 0) && (n < el.GaussPoints())) {
            vec3d d = vt.m_vft/vn;
            double Ji[3][3];
            dom->invjact(el, Ji, n);
            vec3d g1(Ji[0][0],Ji[0][1],Ji[0][2]);
            vec3d g2(Ji[1][0],Ji[1][1],Ji[1][2]);
            vec3d g3(Ji[2][0],Ji[2][1],Ji[2][2]);
            double* Gr = el.Gr(n);
            double* Gs = el.Gs(n);
            double* Gt = el.Gt(n);
            double sum = 0;
            for (int a = 0; a < el.Nodes(); ++a) {
                vec3d gradN = g1*Gr[a] + g2*Gs[a] + g3*Gt[a];
                sum += fabs(d*gradN);
            }
            if (sum > 0) return 2.0/sum;
        }
    }

    FEMeshPartition* part = pe->GetMeshPartition();
    FEMesh* mesh = (part ? part->GetMesh() : nullptr);
    double V = (mesh ? mesh->CurrentElementVolume(*pe) : 0);
    return (V > 0) ? cbrt(V) : 0;
}

//-----------------------------------------------------------------------------
//! Artificial bulk viscosity for shock capturing (von Neumann-Richtmyer + Landshoff):
//!
//!   kappa_a = rho*h*(Cq*h*phi(s) + Cl*c*w(s)),   s = -tr(D) (compression rate)
//!
//! where h is the element length along the local flow direction, c the acoustic
//! speed, w(s) a smoothed Heaviside step and phi(s) a smoothed max(s,0), so that the
//! viscosity vanishes in expansion and in uniform flow. The smoothing width is
//! eps = 0.01*c/h; its dependence on J (through c) is included in the tangent.
double FENewtonianFluid::ArtificialBulkViscosity(FEMaterialPoint& mp, double* dk_ds, double* dk_dJ)
{
    if (dk_ds) *dk_ds = 0;
    if (dk_dJ) *dk_dJ = 0;
    if ((m_Cq <= 0) && (m_Cl <= 0)) return 0;

    FEFluidMaterial* fluid = dynamic_cast<FEFluidMaterial*>(GetParent());
    if ((fluid == nullptr) || (mp.m_elem == nullptr)) return 0;

    FEFluidMaterialPoint& vt = *mp.ExtractData<FEFluidMaterialPoint>();
    double J = 1.0 + vt.m_ef;
    double s = -vt.RateOfDeformation().tr();

    // element length along the flow direction
    double h = FlowElementLength(mp);
    if (h <= 0) return 0;

    // density and acoustic impedance: rho*c = sqrt(rho*K) = sqrt(-rhor*dp/dJ)
    double rho = fluid->Density(mp);
    double rhor = fluid->ReferentialDensity();
    double dpJ = fluid->Tangent_Pressure_Strain(mp);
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
    // derivatives with respect to the smoothing width eps (which depends on J through c)
    double dphie = beps ? 0.5*eps/r : 0;
    double dwe = beps ? -0.5*s*eps/(r*r*r) : 0;

    double ka = m_Cq*rho*h*h*phi + m_Cl*rhoc*h*w;

    if (dk_ds) *dk_ds = m_Cq*rho*h*h*w + m_Cl*rhoc*h*dw;
    if (dk_dJ) {
        double drho = -rho/J;
        double drhoc = (rhoc > 0) ? -rhor*fluid->Tangent_Pressure_Strain_Strain(mp)/(2*rhoc) : 0;
        double deps = (rho > 0) ? 0.01*(drhoc - c*drho)/(rho*h) : 0;
        *dk_dJ = m_Cq*h*h*(phi*drho + rho*dphie*deps) + m_Cl*h*(w*drhoc + rhoc*dwe*deps);
    }
    return ka;
}
