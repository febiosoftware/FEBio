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
#include "FEDamageCriterion.h"
#include "FEDamageMaterial.h"
#include <algorithm>
#include <limits>

#ifndef SQR
#define SQR(x) ((x)*(x))
#endif

//-----------------------------------------------------------------------------
// Simo's damage criterion uses sqrt(2*strain energy density)
double FEDamageCriterionSimo::DamageCriterion(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
	FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    double sed = m_pBase->StrainEnergyDensity(pt);
    
    // clean up round-off errors
    if (sed < 0) sed = 0;
    
    return sqrt(2*sed);
}

//-----------------------------------------------------------------------------
// Strain energy density damage criterion
double FEDamageCriterionSED::DamageCriterion(FEMaterialPoint& pt)
{
	FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
	FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
	double sed = m_pBase->StrainEnergyDensity(pt);
    
    return sed;
}

//-----------------------------------------------------------------------------
// Specific strain energy damage criterion
double FEDamageCriterionSSE::DamageCriterion(FEMaterialPoint& pt)
{
	FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
	FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
	double sed = m_pBase->StrainEnergyDensity(pt);
    
    return sed/ m_pBase->Density(pt);
}

//-----------------------------------------------------------------------------
// von Mises stress damage criterion
double FEDamageCriterionVMS::DamageCriterion(FEMaterialPoint& pt)
{
	FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
	FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
	mat3ds s = m_pBase->Stress(pt);
    
    double vms = sqrt((SQR(s.xx()-s.yy()) + SQR(s.yy()-s.zz()) + SQR(s.zz()-s.xx())
                       + 6*(SQR(s.xy()) + SQR(s.yz()) + SQR(s.xz())))/2);
    
    return vms;
}


//-----------------------------------------------------------------------------
//! criterion tangent with respect to stress
mat3ds FEDamageCriterionVMS::CriterionStressTangent(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    double vms = DamageCriterion(pt);
    mat3ds dPhi = (vms > std::numeric_limits<double>::epsilon()) ? s.dev()*(1.5/vms) : mat3dd(1);
    return dPhi;
}

//-----------------------------------------------------------------------------
// Drucker yield criterion
BEGIN_FECORE_CLASS(FEDamageCriterionDrucker, FEDamageCriterion)
    ADD_PARAMETER(m_c, FE_RANGE_CLOSED(-27.0/8.0,9.0/4.0), "c");
END_FECORE_CLASS();

double FEDamageCriterionDrucker::DamageCriterion(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    mat3ds sdev = s.dev();
    double J2 = (sdev*sdev).trace()/2;
    double J3 = sdev.det();
    double c = m_c(pt);
    double tau = pow(pow(J2,3) - c*pow(J3,2),1./6.);
    
    return tau;
}

//-----------------------------------------------------------------------------
//! criterion tangent with respect to stress
mat3ds FEDamageCriterionDrucker::CriterionStressTangent(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    mat3ds sdev = s.dev();
    double J2 = (sdev*sdev).trace()/2;
    double J3 = sdev.det();
    double c = m_c(pt);
    double tau = pow(pow(J2,3) - c*pow(J3,2),1./6.);
    return (s.dev()*(pow(J2,2)/2) - (sdev.inverse()).dev()*(pow(J3, 2)*c/3))/pow(tau, 5);
}

//-----------------------------------------------------------------------------
// max shear stress damage criterion
double FEDamageCriterionMSS::DamageCriterion(FEMaterialPoint& pt)
{
    // evaluate stress tensor
	FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
	FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
	mat3ds s = m_pBase->Stress(pt);
    
    // evaluate principal normal stresses
    double ps[3];
    s.eigen2(ps);   // sorted in ascending order
    
    // evaluate max shear stresses
    double mss = (ps[2] - ps[0])/2;
    
    return mss;
}

//-----------------------------------------------------------------------------
//! criterion tangent with respect to stress
mat3ds FEDamageCriterionMSS::CriterionStressTangent(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    // evaluate principal normal stresses
    double ps[3];
    vec3d v[3];
    s.eigen2(ps,v); // sorted in ascending order
    // clean up small differences
    const double eps = 1e-6;
    if (fabs(ps[2] - ps[0]) <= eps*fabs(ps[2])) ps[0] = ps[2];
    if (fabs(ps[2] - ps[1]) <= eps*fabs(ps[2])) ps[1] = ps[2];
    
    // return tangent
    mat3ds N;
    if (ps[2] > ps[1]) {
        if (ps[1] > ps[0])
            N = (dyad(v[2])-dyad(v[0]))/2;
        else
            N = (dyad(v[2])-(dyad(v[1]) + dyad(v[0]))/2)/2;
    }
    else if (ps[1] > ps[0])
        N = ((dyad(v[2]) + dyad(v[1]))/2 - dyad(v[0]))/2;
    else N.zero();
    
    return N;
}

//-----------------------------------------------------------------------------
// max normal stress damage criterion
double FEDamageCriterionMNS::DamageCriterion(FEMaterialPoint& pt)
{
    // evaluate stress tensor
	FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
	FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
	mat3ds s = m_pBase->Stress(pt);
    
    // evaluate principal normal stresses
    double ps[3];
    s.eigen2(ps);   // sorted in ascending order
    
    return ps[2];
}

//-----------------------------------------------------------------------------
//! criterion tangent with respect to stress
mat3ds FEDamageCriterionMNS::CriterionStressTangent(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    // evaluate principal normal stresses
    double ps[3];
    vec3d v[3];
    s.eigen2(ps,v); // sorted in ascending order
    
    // clean up small differences
    const double eps = 1e-6;
    if (fabs(ps[2] - ps[0]) <= eps*fabs(ps[2])) ps[0] = ps[2];
    if (fabs(ps[2] - ps[1]) <= eps*fabs(ps[2])) ps[1] = ps[2];
    
    // return tangent
    mat3ds N;
    if (ps[2] > ps[1]) N = dyad(v[2]);
    else if (ps[2] > ps[0]) N = dyad(v[2]) + dyad(v[1]);
    else N = mat3dd(1);
    
    return N;
}

//-----------------------------------------------------------------------------
// max normal Lagrange strain damage criterion
double FEDamageCriterionMNLS::DamageCriterion(FEMaterialPoint& mp)
{
    // evaluate strain tensor
	FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();
    mat3ds E = pt.Strain();
    
    // evaluate principal normal strains
    double ps[3];
    E.eigen2(ps);
    
    // evaluate max normal Lagrange strain
    double mnls = max(max(ps[0],ps[1]),ps[2]);
    
    return mnls;
}

//-----------------------------------------------------------------------------
// octahedral shear strain damage criterion
double FEDamageCriterionOSS::DamageCriterion(FEMaterialPoint& mp)
{
    // evaluate strain tensor
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();
    mat3ds E = pt.Strain();
    
    mat3ds devE = E.dev();
    double oss = sqrt(devE.dotdot(devE)*(2./3.));

    return oss;
}

//-----------------------------------------------------------------------------
// octahedral natural shear strain damage criterion
double FEDamageCriterionONS::DamageCriterion(FEMaterialPoint& mp)
{
    // evaluate strain tensor
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();
    mat3ds h = pt.LeftHencky();
    
    mat3ds devh = h.dev();
    double ons = sqrt(devh.dotdot(devh)*(2./3.));
    
    return ons;
}

//-----------------------------------------------------------------------------
// Drucker-Prager yield criterion
BEGIN_FECORE_CLASS(FEDamageCriterionDruckerPrager, FEDamageCriterion)
    ADD_PARAMETER(m_b, "b");
END_FECORE_CLASS();

double FEDamageCriterionDruckerPrager::DamageCriterion(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    double se = sqrt((SQR(s.xx()-s.yy()) + SQR(s.yy()-s.zz()) + SQR(s.zz()-s.xx())
                       + 6*(SQR(s.xy()) + SQR(s.yz()) + SQR(s.xz())))/2);
    double sm = s.tr()/3;
    double b = m_b(pt);
    double Phi = se - b*sm;
    
    return Phi;
}

//-----------------------------------------------------------------------------
//! criterion tangent with respect to stress
mat3ds FEDamageCriterionDruckerPrager::CriterionStressTangent(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    double se = sqrt((SQR(s.xx()-s.yy()) + SQR(s.yy()-s.zz()) + SQR(s.zz()-s.xx())
                       + 6*(SQR(s.xy()) + SQR(s.yz()) + SQR(s.xz())))/2);
    double sm = s.tr()/3;
    double b = m_b(pt);
    mat3dd I(1);
    return s.dev()*(1.5/se) - I*b/(3*sqrt(3));
}

//-----------------------------------------------------------------------------
// Deshpande-Fleck yield criterion
BEGIN_FECORE_CLASS(FEDamageCriterionDeshpandeFleck, FEDamageCriterion)
    ADD_PARAMETER(m_beta, "beta");
END_FECORE_CLASS();

double FEDamageCriterionDeshpandeFleck::DamageCriterion(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    double se = sqrt((SQR(s.xx()-s.yy()) + SQR(s.yy()-s.zz()) + SQR(s.zz()-s.xx())
                      + 6*(SQR(s.xy()) + SQR(s.yz()) + SQR(s.xz())))/2);
    double sm = s.tr()/3;
    double beta = m_beta(pt);
    double Phi = sqrt((se*se+pow(3*beta*sm,2))/(1+beta*beta));

    return Phi;
}

//-----------------------------------------------------------------------------
//! Deshpande-Fleck criterion tangent with respect to stress
mat3ds FEDamageCriterionDeshpandeFleck::CriterionStressTangent(FEMaterialPoint& pt)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    mat3ds s = m_pBase->Stress(pt);
    double se = sqrt((SQR(s.xx()-s.yy()) + SQR(s.yy()-s.zz()) + SQR(s.zz()-s.xx())
                      + 6*(SQR(s.xy()) + SQR(s.yz()) + SQR(s.xz())))/2);
    double sm = s.tr()/3;
    double beta = m_beta(pt);
    mat3dd I(1);
    return (s.dev()/2+I*(beta*beta*sm))*(3/(sqrt(se*se+pow(3*beta*sm,2))*sqrt(1+beta*beta)));
}

//=============================================================================
// Deformation tangents M of criteria that are not functions of the Cauchy stress,
// such that dPhi = M : L, where L = dF*F^-1 is evaluated with the deformation gradient
// F of the material point (e.g., the elastic deformation gradient of a bond generation).
//=============================================================================

//-----------------------------------------------------------------------------
// strain energy density W of the elastic material, for which dW = J*s : L
static mat3d StrainEnergyDensityTangent(FEDamageCriterion* pc, FEMaterialPoint& mp)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(pc->GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();
    mat3ds s = m_pBase->Stress(mp);
    return mat3d(s*pt.m_J);
}

//-----------------------------------------------------------------------------
// Phi = sqrt(2*W) => dPhi = dW/Phi
bool FEDamageCriterionSimo::CriterionDeformationTangent(FEMaterialPoint& mp, mat3d& M)
{
    double Phi = DamageCriterion(mp);
    M = (Phi > 0) ? StrainEnergyDensityTangent(this, mp)/Phi : mat3d(mat3ds(0));
    return true;
}

//-----------------------------------------------------------------------------
// Phi = W => dPhi = J*s : L
bool FEDamageCriterionSED::CriterionDeformationTangent(FEMaterialPoint& mp, mat3d& M)
{
    M = StrainEnergyDensityTangent(this, mp);
    return true;
}

//-----------------------------------------------------------------------------
// Phi = W/rho_r, where the referential density rho_r is constant
bool FEDamageCriterionSSE::CriterionDeformationTangent(FEMaterialPoint& mp, mat3d& M)
{
    FEElasticMaterial* m_pMat = dynamic_cast<FEElasticMaterial*>(GetParent());
    FEElasticMaterial* m_pBase = m_pMat->GetElasticMaterial();
    M = StrainEnergyDensityTangent(this, mp)/m_pBase->Density(mp);
    return true;
}

//-----------------------------------------------------------------------------
// Phi = max eigenvalue of E, with dE = F^T*D*F => dPhi = (F*n)x(F*n) : L, where n is the
// associated principal direction (averaged over repeated eigenvalues)
bool FEDamageCriterionMNLS::CriterionDeformationTangent(FEMaterialPoint& mp, mat3d& M)
{
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();
    mat3ds E = pt.Strain();
    double d[3]; vec3d n[3];
    E.eigen2(d, n);
    double dmax = max(max(d[0], d[1]), d[2]);
    double tol = 1e-10*max(1.0, fabs(dmax));
    mat3ds Ms; Ms.zero();
    int k = 0;
    for (int i=0; i<3; ++i) {
        if (dmax - d[i] <= tol) {
            vec3d Fn = pt.m_F*n[i];
            Ms += dyad(Fn);
            ++k;
        }
    }
    M = mat3d(Ms/k);
    return true;
}

//-----------------------------------------------------------------------------
// Phi = sqrt(2/3 devE:devE) => dPhi = 2/(3*Phi) devE : dE = 2/(3*Phi) F*devE*F^T : L
bool FEDamageCriterionOSS::CriterionDeformationTangent(FEMaterialPoint& mp, mat3d& M)
{
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();
    mat3ds devE = pt.Strain().dev();
    double Phi = sqrt(devE.dotdot(devE)*(2./3.));
    if (Phi > 0) {
        mat3d F = pt.m_F;
        M = F*devE*F.transpose()*(2./(3.*Phi));
    }
    else M = mat3d(mat3ds(0));
    return true;
}

//-----------------------------------------------------------------------------
// Phi = sqrt(2/3 devh:devh), with h = ln(b)/2. Since devh is coaxial with b,
// devh : dh = devh : D, so that dPhi = 2/(3*Phi) devh : L
bool FEDamageCriterionONS::CriterionDeformationTangent(FEMaterialPoint& mp, mat3d& M)
{
    FEElasticMaterialPoint& pt = *mp.ExtractData<FEElasticMaterialPoint>();
    mat3ds devh = pt.LeftHencky().dev();
    double Phi = sqrt(devh.dotdot(devh)*(2./3.));
    M = (Phi > 0) ? mat3d(devh*(2./(3.*Phi))) : mat3d(mat3ds(0));
    return true;
}
