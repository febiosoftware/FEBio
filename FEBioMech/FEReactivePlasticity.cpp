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
#include <cmath>
#include "FEReactivePlasticity.h"
#include "FEReactivePlasticReturnMap.h"
#include "FEDamageCriterion.h"
#include "FEElasticMaterial.h"
#include "FEUncoupledMaterial.h"
#include "FECore/FECoreKernel.h"
#include <FECore/FEMesh.h>
#include <FECore/log.h>
#include <FECore/matrix.h>

//////////////////////// PLASTICITY MATERIAL  /////////////////////////////////
// define the material parameters
BEGIN_FECORE_CLASS(FEReactivePlasticity, FEElasticMaterial)
// set material properties
ADD_PROPERTY(m_pBase, "elastic");
ADD_PROPERTY(m_pCrit, "yield_criterion");
ADD_PROPERTY(m_pFlow, "flow_curve");

ADD_PARAMETER(m_isochrc, "isochoric");
ADD_PARAMETER(m_rtol   , FE_RANGE_GREATER_OR_EQUAL(0.0), "rtol");
ADD_PARAMETER(m_secant_tangent, "secant_tangent");
ADD_PARAMETER(m_formulation, "formulation")->setEnums("original\0symmetric\0");
ADD_PARAMETER(m_mandel, "mandel_normal");

END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! Constructor.
FEReactivePlasticity::FEReactivePlasticity(FEModel* pfem) : FEElasticMaterial(pfem)
{
    m_isochrc = true;
    m_rtol = 1e-4;
    m_pBase = nullptr;
    m_pCrit = nullptr;
    m_pFlow = nullptr;
    m_secant_tangent = true;
    m_formulation = 0;
    m_mandel = false;
}

//-----------------------------------------------------------------------------
//! Initialization.
bool FEReactivePlasticity::Init()
{
    // missing required properties are reported by the base class
    if (!m_pBase || !m_pCrit || !m_pFlow) return FEElasticMaterial::Init();

    if (m_pCrit->HasStressTangent() == false) {
        feLogError("The yield criterion of a reactive plasticity material must define a derivative with respect to stress to provide a flow direction. "
                   "Strain- and energy-based criteria (e.g., Simo, SED, SSE, MNLS, OSS, ONS) are not supported.");
        return false;
    }

    if (m_pFlow->Init() == false) return false;
    if (m_mandel && (m_formulation != 1)) {
        feLogError("mandel_normal requires formulation = symmetric");
        return false;
    }
    
    return FEElasticMaterial::Init();
}

//-----------------------------------------------------------------------------
//! serialiation
void FEReactivePlasticity::Serialize(DumpStream& ar)
{
    FEElasticMaterial::Serialize(ar);
    ar & m_isochrc & m_rtol & m_formulation & m_mandel;
}

//-----------------------------------------------------------------------------
//! Create material point data for this material
FEMaterialPointData* FEReactivePlasticity::CreateMaterialPointData()
{
    // the required properties are validated during initialization, which may happen after
    // material points are allocated (e.g., while reading the mesh domains), so fall back to
    // generic point data when a property is missing, to allow a diagnostic instead of a crash
    FEMaterialPointData* ep = (m_pBase ? m_pBase->CreateMaterialPointData() : new FEElasticMaterialPoint);
    FEMaterialPointData* fp = (m_pFlow ? m_pFlow->CreateMaterialPointData() : new FEPlasticFlowCurveMaterialPoint(new FEMaterialPointData()));
    fp->SetNext(ep);
    return new FEReactivePlasticityMaterialPoint(fp, this);
}

//-----------------------------------------------------------------------------
//! evaluate elastic deformation gradient
void FEReactivePlasticity::ElasticDeformationGradient(FEMaterialPoint& pt)
{
    // initialize flow curve (if not done yet)
    if (m_pFlow->InitFlowCurve(pt)) {
        FEReactivePlasticityMaterialPoint& pp = *pt.ExtractData<FEReactivePlasticityMaterialPoint>();
        pp.InitPlasticity();    // preserves the kinematics of the elastic point
    }
    int n = (int)m_pFlow->BondFamilies(pt);
    
    // extract total deformation gradient
    FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();
    // extract inverse of plastic deformation gradient and evaluate elastic deformation gradient
    FEReactivePlasticityMaterialPoint& pp = *pt.ExtractData<FEReactivePlasticityMaterialPoint>();
    FEPlasticFlowCurveMaterialPoint& fp = *pt.ExtractData<FEPlasticFlowCurveMaterialPoint>();
    
    for (int i=0; i<n; ++i) {
        // total deformation gradient (for EAS and ANS shells, the shell domain sets
        // pe.m_F to the right stretch tensor of the enhanced strain before calling
        // this material, see FESolidMaterial::PK2Stress and MaterialTangent)
        mat3d Fs = pe.m_F;
        mat3d Fe = Fs*pp.m_Fusi[i];
        
        // store safe copy of total deformation gradient
        mat3d Ftmp = pe.m_F;
        double Jtmp = pe.m_J;
        pe.m_F = Fe; pe.m_J = Fe.det();
        
        // evaluate yield measure
        pp.m_Kv[i] = m_pCrit->DamageCriterion(pt);
        
        // restore total deformation gradient
        pe.m_F = Ftmp; pe.m_J = Jtmp;
        
        // if there is no yielding, we're done
        double phi = pp.m_Kv[i] - fp.m_Ky[i];
        if (phi <= m_rtol*fp.m_Ky[i]) {
            pp.m_Fvsi[i] = pp.m_Fusi[i];
            // an elastic trial (no yielding at this instant) cannot carry yielded mass unless the
            // family had already yielded at a previous time; this clears mass assigned by a prior
            // trial (e.g., a rejected line-search or Newton iterate) that is no longer yielding
            if (!pp.m_byld[i]) pp.m_w[i] = 0;
            continue;
        }
        
        // check if i-th bond family is yielding
        if ((pp.m_Kv[i] > pp.m_Ku[i]) && (pp.m_Ku[i] < fp.m_Ky[i]*(1+m_rtol)))
            pp.m_w[i] = fp.m_w[i];
        
        // find Fv
        FEReactivePlasticReturnMap rm(m_pBase, m_pCrit, m_isochrc, m_rtol);
        FEReactivePlasticReturnMap::Result r = (m_formulation == 1) ?
            rm.Symmetric(pt, Fs, pp.m_Fusi[i], fp.m_Ky[i], m_mandel) :
            rm.Original(pt, Fs, pp.m_Fusi[i], fp.m_Ky[i]);
        if (!r.conv)
            feLogWarning("Plasticity iterations did not converge for bond family %d (phi/Ky = %lg)!\n",i,r.phi/fp.m_Ky[i]);
        // m_Kv holds the actual yield measure evaluated at the final Fv
        pp.m_Kv[i] = r.Kv;
        pp.m_Fvsi[i] = r.Fvsi;
    }
    
    // evaluate octahedral plastic strain
    OctahedralPlasticStrain(pt);
    ReactiveHeatSupplyDensity(pt);
    
    return;
}

//-----------------------------------------------------------------------------
//! calculate stress at material point
mat3ds FEReactivePlasticity::Stress(FEMaterialPoint& pt)
{
    ElasticDeformationGradient(pt);
    int n = (int)m_pFlow->BondFamilies(pt);
    
    // extract elastic material point
    FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();
    // extract plastic material point
    FEReactivePlasticityMaterialPoint& pp = *pt.ExtractData<FEReactivePlasticityMaterialPoint>();
    
    mat3ds s = m_pBase->Stress(pt)*(1 - pp.YieldedBonds());
    
    for (int i=0; i<n; ++i) {
        if (pp.m_w[i] > 0) {
            // get the elastic deformation gradient
            mat3d Fv = pe.m_F*pp.m_Fvsi[i];
            
            // store safe copy of total deformation gradient
            mat3d Fs = pe.m_F; double Js = pe.m_J;
            pe.m_F = Fv; pe.m_J = Fv.det();
            
            // evaluate the stress using the elastic deformation gradient
            s += m_pBase->Stress(pt)*pp.m_w[i];
            
            // restore the original deformation gradient
            pe.m_F = Fs; pe.m_J = Js;
        }
    }
    
    // return the stress
    return s;
}

//-----------------------------------------------------------------------------
//! calculate tangent stiffness at material point
tens4ds FEReactivePlasticity::Tangent(FEMaterialPoint& pt)
{
    // The weighted sum of elastic tangents (below) omits the change of the returned plastic
    // deformation gradient with the trial deformation, so it is not the derivative of the
    // stress during plastic flow. When the secant tangent option is on, differentiate the
    // stress numerically. Domains that call SolidTangent do this themselves through
    // UseSecantTangent, but other callers (e.g., UDG hexes, mixtures, reactive viscoelastic
    // bonds) call Tangent directly.
    if (m_secant_tangent) {
        tens4ds c = SecantTangent(pt, false).supersymm();
        // the numerical differentiation leaves the point at the last perturbation, so
        // restore the plastic trial state at the actual deformation gradient
        ElasticDeformationGradient(pt);
        return c;
    }
    
    ElasticDeformationGradient(pt);
    int n = (int)m_pFlow->BondFamilies(pt);
    
    // extract elastic material point
    FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();
    // extract plastic material point
    FEReactivePlasticityMaterialPoint& pp = *pt.ExtractData<FEReactivePlasticityMaterialPoint>();
    
    tens4ds c = m_pBase->Tangent(pt)*(1 - pp.YieldedBonds());
    
    for (int i=0; i<n; ++i) {
        if (pp.m_w[i] > 0) {
            // get the elastic deformation gradient
            mat3d Fv = pe.m_F*pp.m_Fvsi[i];
            
            // store safe copy of total deformation gradient
            mat3d Fs = pe.m_F; double Js = pe.m_J;
            pe.m_F = Fv; pe.m_J = Fv.det();
            
            // evaluate the tangent using the elastic deformation gradient
            c += m_pBase->Tangent(pt)*pp.m_w[i];
            
            // restore the original deformation gradient
            pe.m_F = Fs; pe.m_J = Js;
        }
    }
    
    // return the tangent
    return c;
}

//-----------------------------------------------------------------------------
//! calculate the secant stress at material point
mat3ds FEReactivePlasticity::SecantStress(FEMaterialPoint& pt, bool PK2)
{
    // The base class differentiates the strain energy density. For this material the
    // energy reruns the plastic return at every perturbation and does not include the
    // dissipated work, so the finite difference does not equal the stress. Use the
    // stress directly.
    mat3ds s = Stress(pt);
    if (PK2) {
        FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();
        return pe.pull_back(s);
    }
    return s;
}

//-----------------------------------------------------------------------------
//! calculate strain energy density at material point
double FEReactivePlasticity::StrainEnergyDensity(FEMaterialPoint& pt)
{
    ElasticDeformationGradient(pt);
    int n = (int)m_pFlow->BondFamilies(pt);
    
    // extract elastic material point
    FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();
    // extract plastic material point
    FEReactivePlasticityMaterialPoint& pp = *pt.ExtractData<FEReactivePlasticityMaterialPoint>();
    
    double sed = m_pBase->StrainEnergyDensity(pt)*(1 - pp.YieldedBonds());
    
    for (int i=0; i<n; ++i) {
        if (pp.m_w[i] > 0) {
            // get the elastic deformation gradient
            mat3d Fv = pe.m_F*pp.m_Fvsi[i];
            double Jvsi = m_isochrc ? 1 : pp.m_Fvsi[i].det();
            
            // store safe copy of total deformation gradient
            mat3d Fs = pe.m_F; double Js = pe.m_J;
            pe.m_F = Fv; pe.m_J = Fv.det();
            
            // evaluate the tangent using the elastic deformation gradient
            sed += m_pBase->StrainEnergyDensity(pt)*pp.m_w[i]/Jvsi;
            
            // restore the original deformation gradient
            pe.m_F = Fs; pe.m_J = Js;
        }
    }
    
    // return the sed
    return sed;
}

//-----------------------------------------------------------------------------
// get the yield surface normal
mat3ds FEReactivePlasticity::YieldSurfaceNormal(FEMaterialPoint& mp)
{
    FEReactivePlasticReturnMap rm(m_pBase, m_pCrit, m_isochrc, m_rtol);
    return rm.YieldSurfaceNormal(mp);
}

//-----------------------------------------------------------------------------
//! calculate stress at material point
void FEReactivePlasticity::OctahedralPlasticStrain(FEMaterialPoint& pt)
{
    int n = (int)m_pFlow->BondFamilies(pt);
    // extract plastic material point
    FEReactivePlasticityMaterialPoint& pp = *pt.ExtractData<FEReactivePlasticityMaterialPoint>();
    
    for (int i=0; i<n; ++i) {
        // effective plastic strain sqrt(2/3 devE:devE), where E is the Lagrange strain
        // of the plastic deformation gradient Fvs (Zimmerman et al., JMPS 2021, Eq. 5.10);
        // this is the same measure as the "DC octahedral shear strain" criterion
        mat3d Fvs = pp.m_Fvsi[i].inverse();
        mat3ds Evs = ((Fvs.transpose()*Fvs).sym() - mat3dd(1))*0.5;
        mat3ds devE = Evs.dev();
        pp.m_gp[i] = sqrt(devE.dotdot(devE)*(2./3.));
    }
}

//-----------------------------------------------------------------------------
//! evaluate reactive heat supply at material point
void FEReactivePlasticity::ReactiveHeatSupplyDensity(FEMaterialPoint& pt)
{
    double Rhat = 0;
    
    double dt = CurrentTimeIncrement();
    
    // extract elastic material point
    FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();
    // extract plastic material point
    FEReactivePlasticityMaterialPoint& pp = *pt.ExtractData<FEReactivePlasticityMaterialPoint>();
    
    if (dt == 0) {
        pp.m_Rhat = 0;
        return;
    }
    
    // store safe copy of total deformation gradient
    mat3d Fs = pe.m_F; double Js = pe.m_J;
    
    int n = (int)m_pFlow->BondFamilies(pt);
    
    for (int i=0; i<n; ++i) {
        if (pp.m_w[i] > 0) {
            // get the elastic deformation gradients
            mat3d Fu = Fs*pp.m_Fusi[i];
            
            // evaluate strain energy density in the absence of yielding
            pe.m_F = Fu; pe.m_J = Fu.det();
            
            // convert the energy per relaxed bond reference volume to energy per mixture
            // reference volume (same conversion as in StrainEnergyDensity)
            double Jusi = m_isochrc ? 1 : pp.m_Fusi[i].det();
            double Jvsi = m_isochrc ? 1 : pp.m_Fvsi[i].det();
            
            // energy before the return (previous plastic state)
            Rhat += m_pBase->StrainEnergyDensity(pt)*pp.m_w[i]/Jusi;
            
            mat3d Fv = Fs*pp.m_Fvsi[i];
            
            // evaluate strain energy density after the return (current plastic state)
            pe.m_F = Fv; pe.m_J = Fv.det();
            
            Rhat -= m_pBase->StrainEnergyDensity(pt)*pp.m_w[i]/Jvsi;
        }
    }
    
    // get rate
    Rhat /= dt;
    
    // restore the original deformation gradient
    pe.m_F = Fs; pe.m_J = Js;
    
    // return the reactive heat supply
    pp.m_Rhat = Rhat;
}

//-----------------------------------------------------------------------------
// update plasticity material point at each iteration
void FEReactivePlasticity::UpdateSpecializedMaterialPoints(FEMaterialPoint& pt, const FETimeInfo& tp)
{
    // initialize flow curve (if not done yet)
    if (m_pFlow->InitFlowCurve(pt)) {
        FEReactivePlasticityMaterialPoint& pp = *pt.ExtractData<FEReactivePlasticityMaterialPoint>();
        pp.InitPlasticity();    // preserves the kinematics of the elastic point
    }
}
