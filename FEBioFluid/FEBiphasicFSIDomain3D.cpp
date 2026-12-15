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
#include <FECore/FEObjectiveKinematics.h>
#include "FEBiphasicFSIDomain3D.h"
#include <FECore/log.h>
#include <FECore/FEModel.h>
#include "FEBioFSI.h"
#include "FEFluidFSI.h"
#include <FECore/FELinearSystem.h>

//-----------------------------------------------------------------------------
//! constructor
//! Some derived classes will pass 0 to the pmat, since the pmat variable will be
//! to initialize another material. These derived classes will set the m_pMat variable as well.
FEBiphasicFSIDomain3D::FEBiphasicFSIDomain3D(FEModel* pfem) : FESolidDomain(pfem), FEBiphasicFSIDomain(pfem), m_dofU(pfem), m_dofV(pfem), m_dofW(pfem), m_dofAW(pfem), m_dofSU(pfem), m_dofR(pfem), m_dof(pfem)
{
    m_pMat = 0;
    m_btrans = true;
    m_sseps = 0;
    
    // TODO: Can this be done in Init, since  there is no error checking
    if (pfem)
    {
        m_dofU.AddVariable(FEBioFSI::GetVariableName(FEBioFSI::DISPLACEMENT));
        m_dofV.AddVariable(FEBioFSI::GetVariableName(FEBioFSI::VELOCITY));
        m_dofW.AddVariable(FEBioFSI::GetVariableName(FEBioFSI::RELATIVE_FLUID_VELOCITY));
        m_dofAW.AddVariable(FEBioFSI::GetVariableName(FEBioFSI::RELATIVE_FLUID_ACCELERATION));
        m_dofSU.AddVariable(FEBioFSI::GetVariableName(FEBioFSI::SHELL_DISPLACEMENT));
        m_dofR.AddVariable(FEBioFSI::GetVariableName(FEBioFSI::RIGID_ROTATION));
        m_dofEF = pfem->GetDOFIndex(FEBioFSI::GetVariableName(FEBioFSI::FLUID_DILATATION), 0);
        m_dofAEF = pfem->GetDOFIndex(FEBioFSI::GetVariableName(FEBioFSI::FLUID_DILATATION_TDERIV), 0);
    }
}

//-----------------------------------------------------------------------------
// \todo I don't think this is being used
FEBiphasicFSIDomain3D& FEBiphasicFSIDomain3D::operator = (FEBiphasicFSIDomain3D& d)
{
    m_Elem = d.m_Elem;
    m_pMesh = d.m_pMesh;
    return (*this);
}

//-----------------------------------------------------------------------------
// get the total dof
const FEDofList& FEBiphasicFSIDomain3D::GetDOFList() const
{
    return m_dof;
}

//-----------------------------------------------------------------------------
//! Assign material
void FEBiphasicFSIDomain3D::SetMaterial(FEMaterial* pmat)
{
    FEDomain::SetMaterial(pmat);
    if (pmat)
    {
        m_pMat = dynamic_cast<FEBiphasicFSI*>(pmat);
        assert(m_pMat);
    }
    else m_pMat = 0;
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::Activate()
{
    for (int i=0; i<Nodes(); ++i)
    {
        FENode& node = Node(i);
        if (node.HasFlags(FENode::EXCLUDE) == false)
        {
            if (node.m_rid < 0)
            {
                node.set_active(m_dofU[0]);
                node.set_active(m_dofU[1]);
                node.set_active(m_dofU[2]);
            }
            node.set_active(m_dofW[0]);
            node.set_active(m_dofW[1]);
            node.set_active(m_dofW[2]);
            node.set_active(m_dofEF);
        }
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::Reset()
{
    // reset base class data
    FESolidDomain::Reset();
    
    // initialize all element data
    ForEachMaterialPoint([=](FEMaterialPoint& mp) {
        FEBiphasicFSIMaterialPoint& pt = *(mp.ExtractData<FEBiphasicFSIMaterialPoint>());
        
        // initialize referential solid volume fraction
        pt.m_phi0 = m_pMat->m_phi0(mp);
    });
}

//-----------------------------------------------------------------------------
//! Initialize element data
void FEBiphasicFSIDomain3D::PreSolveUpdate(const FETimeInfo& timeInfo)
{
    const int NE = FEElement::MAX_NODES;
    vec3d x0[NE], xt[NE], r0, rt, v;
    FEMesh& m = *GetMesh();
    for (size_t i=0; i<m_Elem.size(); ++i)
    {
        FESolidElement& el = m_Elem[i];
        if (el.isActive())
        {
            int neln = el.Nodes();
            for (int i=0; i<neln; ++i)
            {
                x0[i] = m.Node(el.m_node[i]).m_r0;
                xt[i] = m.Node(el.m_node[i]).m_rt;
            }
            
            int n = el.GaussPoints();
            for (int j=0; j<n; ++j)
            {
                r0 = el.Evaluate(x0, j);
                rt = el.Evaluate(xt, j);
                
                FEMaterialPoint& mp = *el.GetMaterialPoint(j);
                FEElasticMaterialPoint& et = *mp.ExtractData<FEElasticMaterialPoint>();
                FEFluidMaterialPoint& pt = *mp.ExtractData<FEFluidMaterialPoint>();
                et.m_Wp = et.m_Wt;
                
                if ((pt.m_ef <= -1) || (et.m_J <= 0)) {
                    throw NegativeJacobianDetected();
                }
                
                mp.Update(timeInfo);
            }
        }
    }
}

//-----------------------------------------------------------------------------
//! Unpack the element LM data.
void FEBiphasicFSIDomain3D::UnpackLM(FEElement& el, vector<int>& lm)
{
    int N = el.Nodes();
    lm.resize(N*10);
    for (int i=0; i<N; ++i)
    {
        FENode& node = m_pMesh->Node(el.m_node[i]);
        vector<int>& id = node.m_ID;
        
        // first the displacement dofs
        lm[7*i  ] = id[m_dofU[0]];
        lm[7*i+1] = id[m_dofU[1]];
        lm[7*i+2] = id[m_dofU[2]];
        lm[7*i+3] = id[m_dofW[0]];
        lm[7*i+4] = id[m_dofW[1]];
        lm[7*i+5] = id[m_dofW[2]];
        lm[7*i+6] = id[m_dofEF];
        
        // rigid rotational dofs
        lm[7*N + 3*i  ] = id[m_dofR[0]];
        lm[7*N + 3*i+1] = id[m_dofR[1]];
        lm[7*N + 3*i+2] = id[m_dofR[2]];
    }
    
    // substitute interface dofs for solid-shell interfaces
    FESolidElement& sel = static_cast<FESolidElement&>(el);
    for (int i = 0; i<sel.m_bitfc.size(); ++i)
    {
        if (sel.m_bitfc[i]) {
            FENode& node = m_pMesh->Node(el.m_node[i]);
            vector<int>& id = node.m_ID;
            
            // first the displacement dofs
            lm[7*i  ] = id[m_dofSU[0]];
            lm[7*i+1] = id[m_dofSU[1]];
            lm[7*i+2] = id[m_dofSU[2]];
        }
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::InternalForces(FEGlobalVector& R)
{
    int NE = (int)m_Elem.size();
#pragma omp parallel for shared (NE)
    for (int i=0; i<NE; ++i)
    {
        // element force vector
        vector<double> fe;
        vector<int> lm;
        
        // get the element
        FESolidElement& el = m_Elem[i];
        
        if (el.isActive()) {
            // get the element force vector and initialize it to zero
            int ndof = 7*el.Nodes();
            fe.assign(ndof, 0);
            
            // calculate internal force vector
            ElementInternalForce(el, fe);
            
            // get the element's LM vector
            UnpackLM(el, lm);
            
            // assemble element 'fe'-vector into global R vector
            R.Assemble(el.m_node, lm, fe);
        }
    }
}

//-----------------------------------------------------------------------------
//! calculates the internal equivalent nodal forces for solid elements

void FEBiphasicFSIDomain3D::ElementInternalForce(FESolidElement& el, vector<double>& fe)
{
    const FETimeInfo& tp = GetFEModel()->GetTime();
    int i, n;
    
    // jacobian matrix, inverse jacobian matrix and determinants
    double Ji[3][3], detJ;
    
    mat3ds sv, se, pi;
    vec3d gradp, divTe;
    mat3ds km1;
    
    const double *H, *Gr, *Gs, *Gt;
    
    int nint = el.GaussPoints();
    int neln = el.Nodes();
    
    // gradient of shape functions
    vector<vec3d> gradN(neln);
    
    double*    gw = el.GaussWeights();
    
    // repeat for all integration points
    for (n=0; n<nint; ++n)
    {
        FEMaterialPoint& mp = *el.GetMaterialPoint(n);
        FEFluidMaterialPoint& pt = *(mp.ExtractData<FEFluidMaterialPoint>());
        FEElasticMaterialPoint& et = *(mp.ExtractData<FEElasticMaterialPoint>());
        FEFSIMaterialPoint& ft = *(mp.ExtractData<FEFSIMaterialPoint>());
        FEBiphasicFSIMaterialPoint& bt = *(mp.ExtractData<FEBiphasicFSIMaterialPoint>());
        
        // calculate the jacobian
        detJ = invjact(el, Ji, n, tp.alphaf)*gw[n];
        
        vec3d g1(Ji[0][0],Ji[0][1],Ji[0][2]);
        vec3d g2(Ji[1][0],Ji[1][1],Ji[1][2]);
        vec3d g3(Ji[2][0],Ji[2][1],Ji[2][2]);
        
        // get the viscous stress tensor for this integration point
        sv = m_pMat->Fluid()->GetViscous()->Stress(mp);
        se = m_pMat->Solid()->Stress(mp);
        // get the gradient of the elastic pressure
        gradp = pt.m_gradef*m_pMat->Fluid()->Tangent_Pressure_Strain(mp);
        // get inverse of permeability tensor
        km1 = m_pMat->InvPermeability(mp);
        //get pI
        pi = mat3dd(m_pMat->Fluid()->Pressure(mp));
        // get fluid supply (if present)
        double phifhat = 0;
        if (m_pMat->FluidSupply()) phifhat = m_pMat->FluidSupply()->Supply(mp);
        H = el.H(n);
        Gr = el.Gr(n);
        Gs = el.Gs(n);
        Gt = el.Gt(n);
        
        // evaluate spatial gradient of shape functions
        for (i=0; i<neln; ++i)
        {
            gradN[i] = g1*Gr[i] + g2*Gs[i] + g3*Gt[i];
        }
        
        // Jfdot wrt fluid
        double phif = m_pMat->Porosity(mp);
        double phis = m_pMat->SolidVolumeFrac(mp);
        double dJfdotf = pt.m_efdot + pt.m_gradef*ft.m_w/phif;
        double Jf = 1 + pt.m_ef;
        // Jsdot/Js
        double dJsoJ = ft.m_Jdot/et.m_J;
        
        for (i=0; i<neln; ++i)
        {
            vec3d fs = ((se-sv*phis)*gradN[i] + (sv*bt.m_gradJ/(phif*et.m_J)*phis - km1*ft.m_w)*H[i])*detJ;
            vec3d ff = (sv*gradN[i] + (gradp + km1*ft.m_w - sv*bt.m_gradJ*phis/(phif*et.m_J))*H[i])*detJ;
            double fJ = (H[i]*(dJfdotf*phif/Jf - dJsoJ + phifhat) + gradN[i]*ft.m_w)*detJ;
            
            // calculate internal force
            // the '-' sign is so that the internal forces get subtracted
            // from the global residual vector
            fe[7*i  ] -= fs.x;
            fe[7*i+1] -= fs.y;
            fe[7*i+2] -= fs.z;
            fe[7*i+3] -= ff.x;
            fe[7*i+4] -= ff.y;
            fe[7*i+5] -= ff.z;
            fe[7*i+6] -= fJ;
        }
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::BodyForce(FEGlobalVector& R, FEBodyForce& BF)
{
    int NE = (int)m_Elem.size();
    for (int i=0; i<NE; ++i)
    {
        // get the element
        FESolidElement& el = m_Elem[i];
        
        if (el.isActive()) {
            vector<double> fe;
            vector<int> lm;
            
            // get the element force vector and initialize it to zero
            int ndof = 7*el.Nodes();
            fe.assign(ndof, 0);
            
            // apply body forces
            ElementBodyForce(BF, el, fe);
            
            // get the element's LM vector
            UnpackLM(el, lm);
            
            // assemble element 'fe'-vector into global R vector
            R.Assemble(el.m_node, lm, fe);
        }
    }
}

//-----------------------------------------------------------------------------
//! calculates the body forces

void FEBiphasicFSIDomain3D::ElementBodyForce(FEBodyForce& BF, FESolidElement& el, vector<double>& fe)
{
    const FETimeInfo& tp = GetFEModel()->GetTime();
    // jacobian
    double detJ;
    double *H;
    double* gw = el.GaussWeights();
    vec3d ff, f;
    
    // number of nodes
    int neln = el.Nodes();
    
    // loop over integration points
    int nint = el.GaussPoints();
    for (int n=0; n<nint; ++n)
    {
        FEMaterialPoint& mp = *el.GetMaterialPoint(n);
        double densTs = m_pMat->TrueSolidDensity(mp);
        double densTf = m_pMat->TrueFluidDensity(mp);
        
        detJ = detJt(el, n, tp.alphaf)*gw[n];
        
        // get the force
        double phis = m_pMat->SolidVolumeFrac(mp);
        f = BF.force(mp)*((-densTf+densTs)*phis*detJ);
        ff = BF.force(mp)*(densTf*detJ);
        
        H = el.H(n);
        
        for (int i=0; i<neln; ++i)
        {
            fe[7*i+0] -= H[i]*f.x;
            fe[7*i+1] -= H[i]*f.y;
            fe[7*i+2] -= H[i]*f.z;
            fe[7*i+3] -= H[i]*ff.x;
            fe[7*i+4] -= H[i]*ff.y;
            fe[7*i+5] -= H[i]*ff.z;
        }
    }
}

//-----------------------------------------------------------------------------
//! This function calculates the stiffness due to body forces
//! For now, we assume that the body force is constant
void FEBiphasicFSIDomain3D::ElementBodyForceStiffness(FEBodyForce& BF, FESolidElement &el, matrix &ke)
{
    const FETimeInfo& tp = GetFEModel()->GetTime();
    int neln = el.Nodes();
    int ndof = ke.columns()/neln;
    
    // jacobian
    double Ji[3][3], detJ;
    double *H, *Gr, *Gs, *Gt;
    double* gw = el.GaussWeights();
    vec3d f, ff, fs, ffs, kwJ, kuJ;
    mat3d Kwu, Kuu;
    
    // gradient of shape functions
    vector<vec3d> gradN(neln);
    
    // loop over integration points
    int nint = el.GaussPoints();
    for (int n=0; n<nint; ++n)
    {
        FEMaterialPoint& mp = *el.GetMaterialPoint(n);
        FEFluidMaterialPoint& pt = *mp.ExtractData<FEFluidMaterialPoint>();
        double Jf = 1 + pt.m_ef;
        
        // calculate the jacobian
        detJ = invjact(el, Ji, n, tp.alphaf)*gw[n]*tp.alphaf;
        
        vec3d g1(Ji[0][0],Ji[0][1],Ji[0][2]);
        vec3d g2(Ji[1][0],Ji[1][1],Ji[1][2]);
        vec3d g3(Ji[2][0],Ji[2][1],Ji[2][2]);
        
        H = el.H(n);
        
        double densf = m_pMat->FluidDensity(mp);
        double densTf = m_pMat->TrueFluidDensity(mp);
        double denss = m_pMat->SolidDensity(mp);
        double densTs = m_pMat->TrueSolidDensity(mp);
        
        // get the force
        ff = BF.force(mp)*(densTf*detJ);
        f = BF.force(mp)*(densf*detJ);
        fs = BF.force(mp)*(densTs*detJ);
        double phif = m_pMat->Porosity(mp);
        double phis = m_pMat->SolidVolumeFrac(mp);
        ffs = BF.force(mp)*((phis/phif*(densf+denss) - densTf*phis + denss)*detJ);
        
        H = el.H(n);
        Gr = el.Gr(n);
        Gs = el.Gs(n);
        Gt = el.Gt(n);
        
        // evaluate spatial gradient of shape functions
        for (int i=0; i<neln; ++i)
            gradN[i] = g1*Gr[i] + g2*Gs[i] + g3*Gt[i];
        
        for (int i=0; i<neln; ++i) {
            for (int j=0; j<neln; ++j)
            {
                kwJ = ff*(-H[i]*H[j]/Jf);
                kuJ = ff*(H[i]*H[j]*phis/Jf);
                Kwu = (ff & gradN[j])*H[i];
                Kuu = mat3d(0.0);
                
                ke[ndof*i+0][ndof*j  ] += Kuu(0,0); ke[ndof*i+0][ndof*j+1] += Kuu(0,1); ke[ndof*i+0][ndof*j+2] += Kuu(0,2);
                ke[ndof*i+1][ndof*j  ] += Kuu(1,0); ke[ndof*i+1][ndof*j+1] += Kuu(1,1); ke[ndof*i+1][ndof*j+2] += Kuu(1,2);
                ke[ndof*i+2][ndof*j  ] += Kuu(2,0); ke[ndof*i+2][ndof*j+1] += Kuu(2,1); ke[ndof*i+2][ndof*j+2] += Kuu(2,2);
                ke[ndof*i+3][ndof*j  ] += Kwu(0,0); ke[ndof*i+3][ndof*j+1] += Kwu(0,1); ke[ndof*i+3][ndof*j+2] += Kwu(0,2);
                ke[ndof*i+4][ndof*j  ] += Kwu(1,0); ke[ndof*i+4][ndof*j+1] += Kwu(1,1); ke[ndof*i+4][ndof*j+2] += Kwu(1,2);
                ke[ndof*i+5][ndof*j  ] += Kwu(2,0); ke[ndof*i+5][ndof*j+1] += Kwu(2,1); ke[ndof*i+5][ndof*j+2] += Kwu(2,2);
                ke[ndof*i+0][ndof*j+6] += kuJ.x;
                ke[ndof*i+1][ndof*j+6] += kuJ.y;
                ke[ndof*i+2][ndof*j+6] += kuJ.z;
                ke[ndof*i+3][ndof*j+6] += kwJ.x;
                ke[ndof*i+4][ndof*j+6] += kwJ.y;
                ke[ndof*i+5][ndof*j+6] += kwJ.z;
            }
        }
    }
}

//-----------------------------------------------------------------------------
//! Calculates element material stiffness element matrix

void FEBiphasicFSIDomain3D::ElementStiffness(FESolidElement &el, matrix &ke)
{
    const FETimeInfo& tp = GetFEModel()->GetTime();
    int i, i7, j, j7, n;
    
    // Get the current element's data
    const int nint = el.GaussPoints();
    const int neln = el.Nodes();
    
    // gradient of shape functions
    vector<vec3d> gradN(neln);
    vector<mat3d> gradgradN(neln);
    
    double dt = tp.timeIncrement;
    double c = tp.alpham/(tp.alphaf*tp.gamma*dt);
    
    double dtrans = m_btrans ? 1 : m_sseps;
    
    double *H, *Gr, *Gs, *Gt;
    vec3d g[3], dg[3][3];
    
    // jacobian
    double Ji[3][3], detJ;
    
    // weights at gauss points
    const double *gw = el.GaussWeights();
    
    // calculate element stiffness matrix
    for (n=0; n<nint; ++n)
    {
        // calculate jacobian
        detJ = invjact(el, Ji, n, tp.alphaf)*gw[n]*tp.alphaf;
        
        ContraBaseVectors(el, n, g, tp.alphaf);
        ContraBaseVectorDerivatives(el, n, dg, tp.alphaf);
        
        vec3d g1(Ji[0][0],Ji[0][1],Ji[0][2]);
        vec3d g2(Ji[1][0],Ji[1][1],Ji[1][2]);
        vec3d g3(Ji[2][0],Ji[2][1],Ji[2][2]);
        
        H = el.H(n);
        Gr = el.Gr(n);
        Gs = el.Gs(n);
        Gt = el.Gt(n);
        
        // get the shape function derivatives
        double* Grr = el.Grr(n); double* Grs = el.Grs(n); double* Grt = el.Grt(n);
        double* Gsr = el.Gsr(n); double* Gss = el.Gss(n); double* Gst = el.Gst(n);
        double* Gtr = el.Gtr(n); double* Gts = el.Gts(n); double* Gtt = el.Gtt(n);
        
        // setup the material point
        // NOTE: deformation gradient and determinant have already been evaluated in the stress routine
        FEMaterialPoint& mp = *el.GetMaterialPoint(n);
        FEElasticMaterialPoint& et = *(mp.ExtractData<FEElasticMaterialPoint>());
        FEFluidMaterialPoint& pt = *(mp.ExtractData<FEFluidMaterialPoint>());
        FEFSIMaterialPoint& fpt = *(mp.ExtractData<FEFSIMaterialPoint>());
        FEBiphasicFSIMaterialPoint& bpt = *(mp.ExtractData<FEBiphasicFSIMaterialPoint>());
        double Jf = 1 + pt.m_ef;

        // get the tangents
        mat3ds svJ = m_pMat->Fluid()->GetViscous()->Tangent_Strain(mp);
        tens4ds cv = m_pMat->Fluid()->Tangent_RateOfDeformation(mp);
        double dp = m_pMat->Fluid()->Tangent_Pressure_Strain(mp);
        double d2p = m_pMat->Fluid()->Tangent_Pressure_Strain_Strain(mp);
        mat3ds km1 = m_pMat->InvPermeability(mp);
        
        
        // include contributions from fluid supply (if present)
        double phifhat = 0;
        mat3d dphifhatdE(mat3dd(0));
        double dphifhatdef = 0;
        mat3ds dphifhatdD(0);
        if (m_pMat->FluidSupply()) {
            phifhat = m_pMat->FluidSupply()->Supply(mp);
            dphifhatdE = m_pMat->FluidSupply()->Tangent_Supply_Strain(mp);
            dphifhatdef = m_pMat->FluidSupply()->Tangent_Supply_Dilatation(mp);
            dphifhatdD = m_pMat->FluidSupply()->Tangent_Supply_RateOfDeformation(mp);
        }
        
        // evaluate spatial gradient of shape functions
        for (i=0; i<neln; ++i)
            gradN[i] = g1*Gr[i] + g2*Gs[i] + g3*Gt[i];
        
        // evaluate spatial gradgrad of shape functions
        for (i=0; i<neln; ++i) {
            gradgradN[i] = (((dg[0][0] & g[0]) + (dg[0][1] & g[1]) + (dg[0][2] & g[2]))*Gr[i]
                            + ((dg[1][0] & g[0]) + (dg[1][1] & g[1]) + (dg[1][2] & g[2]))*Gs[i]
                            + ((dg[2][0] & g[0]) + (dg[2][1] & g[1]) + (dg[2][2] & g[2]))*Gt[i]
                            + (g[0] & g[0])*Grr[i] + (g[0] & g[1])*Gsr[i] + (g[0] & g[2])*Gtr[i]
                            + (g[1] & g[0])*Grs[i] + (g[1] & g[1])*Gss[i] + (g[1] & g[2] )*Gts[i]
                            + (g[2] & g[0])*Grt[i] + (g[2] & g[1])*Gst[i] + (g[2] & g[2])*Gtt[i]);
        }

        double phif = m_pMat->Porosity(mp);
        double phis = m_pMat->SolidVolumeFrac(mp);
        vec3d gradphif = m_pMat->gradPorosity(mp);

        // evaluate stiffness matrix
        for (i=0, i7=0; i<neln; ++i, i7 += 7)
        {
            for (j=0, j7 = 0; j<neln; ++j, j7 += 7)
            {
                
                
                mat3d Kuw = (vdotTdotv(gradN[i], cv, (gradphif*H[j]/phif-gradN[j]))*phis/phif + vdotTdotv(bpt.m_gradJ, cv, (-gradphif*H[j]/phif + gradN[j]))*H[i]*phis/(phif*phif*et.m_J) - km1*H[i]*H[j])*detJ; //mixture 3 adjusted stress
                
                vec3d kuJ = ((-svJ*gradN[i])*H[j]*phis + svJ*bpt.m_gradJ*H[j]*H[i]*phis/(phif*et.m_J))*detJ; //mixture 3 adjusted stress
                
                
                mat3d Kww = ((vdotTdotv(bpt.m_gradJ, cv, (gradphif*H[j]/phif-gradN[j]))*phis/(phif*phif*et.m_J) + km1*H[j])*H[i] + vdotTdotv(gradN[i], cv, (-gradphif*H[j]/phif+gradN[j]))/phif)*detJ; //fluid adjusted visc stress
                
                vec3d kwJ = ((svJ*gradN[i])*H[j] +(gradN[j]*dp+(pt.m_gradef*d2p - svJ*bpt.m_gradJ*phis/(phif*et.m_J))*H[j])*H[i])*detJ; //fluid adjusted visc stress
                vec3d kJw = ((pt.m_gradef*(H[i]/Jf) + gradN[i])*H[j] + dphifhatdD*(gradN[j]-gradphif*(H[j]/phif))*(H[i]/phif))*detJ;
                double kJJ = (((c*phif*dtrans - (pt.m_efdot*phif + pt.m_gradef*fpt.m_w)/Jf)*H[j] + gradN[j]*fpt.m_w)*H[i]/Jf
                              +H[i]*H[j]*dphifhatdef)*detJ;

                
                ke[i7  ][j7+3] += Kuw(0,0); ke[i7  ][j7+4] += Kuw(0,1); ke[i7  ][j7+5] += Kuw(0,2);
                ke[i7+1][j7+3] += Kuw(1,0); ke[i7+1][j7+4] += Kuw(1,1); ke[i7+1][j7+5] += Kuw(1,2);
                ke[i7+2][j7+3] += Kuw(2,0); ke[i7+2][j7+4] += Kuw(2,1); ke[i7+2][j7+5] += Kuw(2,2);
                
                
                ke[i7+3][j7+3] += Kww(0,0); ke[i7+3][j7+4] += Kww(0,1); ke[i7+3][j7+5] += Kww(0,2);
                ke[i7+4][j7+3] += Kww(1,0); ke[i7+4][j7+4] += Kww(1,1); ke[i7+4][j7+5] += Kww(1,2);
                ke[i7+5][j7+3] += Kww(2,0); ke[i7+5][j7+4] += Kww(2,1); ke[i7+5][j7+5] += Kww(2,2);
                
                ke[i7+0][j7+6] += kuJ.x;
                ke[i7+1][j7+6] += kuJ.y;
                ke[i7+2][j7+6] += kuJ.z;
                
                ke[i7+3][j7+6] += kwJ.x;
                ke[i7+4][j7+6] += kwJ.y;
                ke[i7+5][j7+6] += kwJ.z;
                
                
                ke[i7+6][j7+3] += kJw.x;
                ke[i7+6][j7+4] += kJw.y;
                ke[i7+6][j7+5] += kJw.z;
                
                ke[i7+6][j7+6] += kJJ;
            }
        }
    }

    // stiffness with respect to the solid displacement (internal and inertial forces)
    // (replaces the previous closed-form expressions for Kuu, Kwu, and kJu)
    ElementStiffnessDisplacement(el, ke);
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::StiffnessMatrix(FELinearSystem& LS)
{
    // repeat over all solid elements
    int NE = (int)m_Elem.size();
    
#pragma omp parallel for shared (NE)
    for (int iel=0; iel<NE; ++iel)
    {
        FESolidElement& el = m_Elem[iel];
        
        if (el.isActive()) {
            // element stiffness matrix
            FEElementMatrix ke(el);
            
            // create the element's stiffness matrix
            int ndof = 7*el.Nodes();
            ke.resize(ndof, ndof);
            ke.zero();
            
            // calculate material stiffness
            ElementStiffness(el, ke);
            
            // get the element's LM vector
            vector<int> lm;
            UnpackLM(el, lm);
            ke.SetIndices(lm);
            
            // assemble element matrix in global stiffness matrix
            LS.Assemble(ke);
        }
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::MassMatrix(FELinearSystem& LS)
{
    // repeat over all solid elements
    int NE = (int)m_Elem.size();
    
#pragma omp parallel for shared (NE)
    for (int iel=0; iel<NE; ++iel)
    {
        FESolidElement& el = m_Elem[iel];
        
        if (el.isActive()) {
            
            FEElementMatrix ke(el);
            
            // create the element's stiffness matrix
            int ndof = 7*el.Nodes();
            ke.resize(ndof, ndof);
            ke.zero();
            
            // calculate inertial stiffness
            ElementMassMatrix(el, ke);
            
            // get the element's LM vector
            vector<int> lm;
            UnpackLM(el, lm);
            ke.SetIndices(lm);
            
            // assemble element matrix in global stiffness matrix
            LS.Assemble(ke);
        }
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::BodyForceStiffness(FELinearSystem& LS, FEBodyForce& bf)
{
    FEBiphasicFSI* pme = dynamic_cast<FEBiphasicFSI*>(GetMaterial()); assert(pme);
    
    // repeat over all solid elements
    int NE = (int)m_Elem.size();
    for (int iel=0; iel<NE; ++iel)
    {
        FESolidElement& el = m_Elem[iel];
        
        if (el.isActive()) {
            
            // element stiffness matrix
            FEElementMatrix ke(el);
            
            // create the element's stiffness matrix
            int ndof = 7*el.Nodes();
            ke.resize(ndof, ndof);
            ke.zero();
            
            // calculate inertial stiffness
            ElementBodyForceStiffness(bf, el, ke);
            
            // get the element's LM vector
            vector<int> lm;
            UnpackLM(el, lm);
            ke.SetIndices(lm);
            
            // assemble element matrix in global stiffness matrix
            LS.Assemble(ke);
        }
    }
}

//-----------------------------------------------------------------------------
//! calculates element inertial stiffness matrix
void FEBiphasicFSIDomain3D::ElementMassMatrix(FESolidElement& el, matrix& ke)
{
    const FETimeInfo& tp = GetFEModel()->GetTime();
    int i, i7, j, j7, n;
    
    // Get the current element's data
    const int nint = el.GaussPoints();
    const int neln = el.Nodes();
    
    double dtrans = m_btrans ? 1 : m_sseps;
    
    // gradient of shape functions
    vector<vec3d> gradN(neln);
    vector<mat3d> gradgradN(neln);
    
    double *H;
    double *Gr, *Gs, *Gt;
    vec3d g[3], dg[3][3];
    
    // jacobian
    double Ji[3][3], detJ;
    
    // weights at gauss points
    const double *gw = el.GaussWeights();
    
    double dt = tp.timeIncrement;
    double c = tp.alpham/(tp.alphaf*tp.gamma*dt);
    
    // calculate element stiffness matrix
    for (n=0; n<nint; ++n)
    {
        // calculate jacobian
        detJ = invjact(el, Ji, n, tp.alphaf)*gw[n]*tp.alphaf;
        
        ContraBaseVectors(el, n, g, tp.alphaf);
        ContraBaseVectorDerivatives(el, n, dg, tp.alphaf);
        
        vec3d g1(Ji[0][0],Ji[0][1],Ji[0][2]);
        vec3d g2(Ji[1][0],Ji[1][1],Ji[1][2]);
        vec3d g3(Ji[2][0],Ji[2][1],Ji[2][2]);
        
        H = el.H(n);
        
        Gr = el.Gr(n);
        Gs = el.Gs(n);
        Gt = el.Gt(n);
        
        // get the shape function derivatives
        double* Grr = el.Grr(n); double* Grs = el.Grs(n); double* Grt = el.Grt(n);
        double* Gsr = el.Gsr(n); double* Gss = el.Gss(n); double* Gst = el.Gst(n);
        double* Gtr = el.Gtr(n); double* Gts = el.Gts(n); double* Gtt = el.Gtt(n);
        
        // setup the material point
        // NOTE: deformation gradient and determinant have already been evaluated in the stress routine
        FEMaterialPoint& mp = *el.GetMaterialPoint(n);
        FEElasticMaterialPoint& et = *(mp.ExtractData<FEElasticMaterialPoint>());
        FEFluidMaterialPoint& pt = *(mp.ExtractData<FEFluidMaterialPoint>());
        FEFSIMaterialPoint& fpt = *(mp.ExtractData<FEFSIMaterialPoint>());
        double Jf = 1 + pt.m_ef;

        double densTf = m_pMat->TrueFluidDensity(mp);
        
        // Jsdot/Js = div(vs)
        double dJsoJ = fpt.m_Jdot/et.m_J;
        
        // evaluate spatial gradient of shape functions
        for (i=0; i<neln; ++i)
            gradN[i] = g1*Gr[i] + g2*Gs[i] + g3*Gt[i];
        
        // evaluate spatial gradgrad of shape functions
        for (i=0; i<neln; ++i) {
            gradgradN[i] = (((dg[0][0] & g[0]) + (dg[0][1] & g[1]) + (dg[0][2] & g[2]))*Gr[i]
                            + ((dg[1][0] & g[0]) + (dg[1][1] & g[1]) + (dg[1][2] & g[2]))*Gs[i]
                            + ((dg[2][0] & g[0]) + (dg[2][1] & g[1]) + (dg[2][2] & g[2]))*Gt[i]
                            + (g[0] & g[0])*Grr[i] + (g[0] & g[1])*Gsr[i] + (g[0] & g[2])*Gtr[i]
                            + (g[1] & g[0])*Grs[i] + (g[1] & g[1])*Gss[i] + (g[1] & g[2] )*Gts[i]
                            + (g[2] & g[0])*Grt[i] + (g[2] & g[1])*Gst[i] + (g[2] & g[2])*Gtt[i]);
        }

        double phif = m_pMat->Porosity(mp);
        double phis = m_pMat->SolidVolumeFrac(mp);
        vec3d gradphif = m_pMat->gradPorosity(mp);

        // evaluate stiffness matrix
        for (i=0, i7=0; i<neln; ++i, i7 += 7)
        {
            for (j=0, j7 = 0; j<neln; ++j, j7 += 7)
            {
                
                
                mat3d Kuw = ((mat3dd(c*dtrans-phis/phif*dJsoJ-(gradphif*fpt.m_w)/(phif*phif))+pt.m_Lf)*H[j] + mat3dd(gradN[j]*fpt.m_w)/phif)*(-H[i]*densTf/phif*phis*detJ); //mixture 2
                
                vec3d kuJ = pt.m_aft*(densTf/Jf*H[i]*H[j]*phis*detJ); //mixture 2
                mat3d Kww = ((mat3dd(c*dtrans-phis/phif*dJsoJ-(gradphif*fpt.m_w)/(phif*phif))+pt.m_Lf)*H[j] + mat3dd(gradN[j]*fpt.m_w)/phif)*(H[i]*densTf/phif*detJ);
                vec3d kwJ = pt.m_aft*(-densTf/Jf*H[i]*H[j]*detJ);

                
                ke[i7+0][j7+3] += Kuw(0,0); ke[i7+0][j7+4] += Kuw(0,1); ke[i7+0][j7+5] += Kuw(0,2);
                ke[i7+1][j7+3] += Kuw(1,0); ke[i7+1][j7+4] += Kuw(1,1); ke[i7+1][j7+5] += Kuw(1,2);
                ke[i7+2][j7+3] += Kuw(2,0); ke[i7+2][j7+4] += Kuw(2,1); ke[i7+2][j7+5] += Kuw(2,2);
                
                
                ke[i7+3][j7+3] += Kww(0,0); ke[i7+3][j7+4] += Kww(0,1); ke[i7+3][j7+5] += Kww(0,2);
                ke[i7+4][j7+3] += Kww(1,0); ke[i7+4][j7+4] += Kww(1,1); ke[i7+4][j7+5] += Kww(1,2);
                ke[i7+5][j7+3] += Kww(2,0); ke[i7+5][j7+4] += Kww(2,1); ke[i7+5][j7+5] += Kww(2,2);
                
                ke[i7+0][j7+6] += kuJ.x;
                ke[i7+1][j7+6] += kuJ.y;
                ke[i7+2][j7+6] += kuJ.z;
                ke[i7+3][j7+6] += kwJ.x;
                ke[i7+4][j7+6] += kwJ.y;
                ke[i7+5][j7+6] += kwJ.z;
            }
        }
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::Update(const FETimeInfo& tp)
{
    bool berr = false;
    int NE = (int) m_Elem.size();
#pragma omp parallel for shared(NE, berr)
    for (int i=0; i<NE; ++i)
    {
        try
        {
            FESolidElement& el = Element(i);
            if (el.isActive())
            {
                UpdateElementStress(i, tp);
            }
        }
        catch (NegativeJacobian e)
        {
#pragma omp critical
            {
                // reset the logfile mode
                berr = true;
                if (e.DoOutput()) feLogError(e.what());
            }
        }
    }
    
    if (berr) throw NegativeJacobianDetected();
}

//-----------------------------------------------------------------------------
//! Update element state data (mostly stresses, but some other stuff as well)
void FEBiphasicFSIDomain3D::UpdateElementStress(int iel, const FETimeInfo& tp)
{
    double alphaf = tp.alphaf;
    double alpham = tp.alpham;
    double dt = GetFEModel()->GetTime().timeIncrement;
    
    double dtrans = m_btrans ? 1 : m_sseps;
    
    // get the solid element
    FESolidElement& el = m_Elem[iel];
    
    // get the number of integration points
    int nint = el.GaussPoints();
    
    // number of nodes
    int neln = el.Nodes();
    
    // nodal coordinates
    const int NELN = FEElement::MAX_NODES;
    vec3d r0[NELN], r[NELN];
    vec3d vs[NELN];
    vec3d a[NELN];
    vec3d w[NELN];
    vec3d aw[NELN];
    double e[NELN];
    double ae[NELN];
    for (int j=0; j<neln; ++j) {
        FENode& node = m_pMesh->Node(el.m_node[j]);
        r0[j] = node.m_r0;
        r[j]  = node.m_rt*alphaf + node.m_rp*(1-alphaf);
        vs[j] = node.get_vec3d(m_dofV[0], m_dofV[1], m_dofV[2])*alphaf + node.m_vp*(1-alphaf);
        w[j]  = node.get_vec3d(m_dofW[0], m_dofW[1], m_dofW[2])*alphaf + node.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2])*(1-alphaf);
        e[j]  = node.get(m_dofEF)*alphaf + node.get_prev(m_dofEF)*(1-alphaf);
        a[j]  = node.m_at*alpham + node.m_ap*(1-alpham);
        aw[j] = node.get_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2])*alpham + node.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2])*(1-alpham);
        ae[j] = node.get(m_dofAEF)*alpham + node.get_prev(m_dofAEF)*(1-alpham);
    }
    
    // loop over the integration points and update
    // velocity, velocity gradient, acceleration
    // stress and pressure at the integration point
    for (int n=0; n<nint; ++n)
    {
        FEMaterialPoint& mp = *el.GetMaterialPoint(n);
        FEFluidMaterialPoint& pt = *(mp.ExtractData<FEFluidMaterialPoint>());
        FEElasticMaterialPoint& ept = *(mp.ExtractData<FEElasticMaterialPoint>());
        FEFSIMaterialPoint& ft = *(mp.ExtractData<FEFSIMaterialPoint>());
        FEBiphasicFSIMaterialPoint& bt = *(mp.ExtractData<FEBiphasicFSIMaterialPoint>());

        // elastic material point data
        mp.m_r0 = el.Evaluate(r0, n);
        mp.m_rt = el.Evaluate(r, n);
        mat3d Ft, Fp;
        double Jt, Jp;
        Jt = defgrad(el, Ft, n);
        Jp = defgradp(el, Fp, n);
        // incrementally objective kinematics at t_(n+alphaf) (see FEObjectiveKinematics.h):
        // rotation and stretch are interpolated separately, and the velocity gradient
        // is evaluated on the midpoint configuration, so that a rigid-body increment
        // produces neither strain nor rate of deformation
        ept.m_F = FEObjectiveInterpolateF(Fp, Ft, alphaf);
        ept.m_J = ept.m_F.det();
        mat3d Fi = ept.m_F.inverse();
        ept.m_L = FEMidpointVelocityGradient(Fp, Ft, dt)*dtrans;
        ept.m_v = m_btrans ? el.Evaluate(vs, n) : vec3d(0, 0, 0);
        ept.m_a = m_btrans ? el.Evaluate(a, n) : vec3d(0, 0, 0);
        //NOTE: Made these new function. Converts from GradJ to gradJ
        vec3d GradJ = FESolidDomain::GradJ(el,n);
        vec3d GradJp = FESolidDomain::GradJp(el, n);
        
        //calculate gradJ gradphif
        bt.m_gradJ = Fi.transpose()*(GradJ*alphaf + GradJp*(1-alphaf));
        
        // FSI material point data
        ft.m_w = el.Evaluate(w, n);
        ft.m_Jdot = (Jt - Jp) / dt*dtrans;
        ft.m_aw = el.Evaluate(aw, n)*dtrans;
        
        // fluid material point data
        bt.m_phi0 = m_pMat->SolidReferentialVolumeFraction(mp);
        double phif = m_pMat->Porosity(mp);
        double phis = m_pMat->SolidVolumeFrac(mp);
        vec3d gradphif = m_pMat->gradPorosity(mp);
        pt.m_efdot = el.Evaluate(ae, n)*dtrans;
        pt.m_vft = ept.m_v + ft.m_w/phif;
        mat3d Gradw = Gradient(el, w, n);
        bt.m_Lw = Gradw*Fi;
        pt.m_Lf = ept.m_L + bt.m_Lw/phif - (ft.m_w & gradphif)/(phif*phif);
        pt.m_ef = el.Evaluate(e, n);
        vec3d GradJf = Gradient(el, e, n);
        pt.m_gradef = Fi.transpose()*GradJf;
        
        // fluid acceleration
        pt.m_aft = (ft.m_aw + ept.m_a*phif - ft.m_w*ft.m_Jdot*phis/phif/ept.m_J + pt.m_Lf*ft.m_w)/phif;
        
        // calculate the fluid stress at this material point
        pt.m_sf = m_pMat->Fluid()->Stress(mp);
        
        // calculate the solid stress at this material point
        ft.m_ss = m_pMat->Solid()->Stress(mp) - m_pMat->Fluid()->GetViscous()->Stress(mp)*phis;

        // calculate the mixture stress at this material point
        ept.m_s = ft.m_ss + pt.m_sf;

        // calculate the fluid pressure and temperature
        pt.m_pf = m_pMat->Fluid()->Pressure(mp);
        pt.m_Tf = m_pMat->Fluid()->GetElastic()->Temperature(mp);
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::InertialForces(FEGlobalVector& R)
{
    int NE = (int)m_Elem.size();
#pragma omp parallel for shared (NE)
    for (int i=0; i<NE; ++i)
    {
        // get the element
        FESolidElement& el = m_Elem[i];
        
        if (el.isActive()) {
            // element force vector
            vector<double> fe;
            vector<int> lm;
            
            // get the element force vector and initialize it to zero
            int ndof = 7*el.Nodes();
            fe.assign(ndof, 0);
            
            // calculate internal force vector
            ElementInertialForce(el, fe);
            
            // get the element's LM vector
            UnpackLM(el, lm);
            
            // assemble element 'fe'-vector into global R vector
            R.Assemble(el.m_node, lm, fe);
        }
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::ElementInertialForce(FESolidElement& el, vector<double>& fe)
{
    const FETimeInfo& tp = GetFEModel()->GetTime();
    int i, n;
    
    // jacobian determinant
    double detJ;
    
    const double* H;
    
    int nint = el.GaussPoints();
    int neln = el.Nodes();
    
    double*    gw = el.GaussWeights();
    
    // repeat for all integration points
    for (n=0; n<nint; ++n)
    {
        FEMaterialPoint& mp = *el.GetMaterialPoint(n);
        FEFluidMaterialPoint& pt = *(mp.ExtractData<FEFluidMaterialPoint>());
        FEElasticMaterialPoint& ept = *(mp.ExtractData<FEElasticMaterialPoint>());
        double densTf = m_pMat->TrueFluidDensity(mp);
        double densTs = m_pMat->TrueSolidDensity(mp);
        double phis = m_pMat->SolidVolumeFrac(mp);
        
        // calculate the jacobian
        detJ = detJt(el, n, tp.alphaf)*gw[n];
        
        H = el.H(n);
        
        for (i=0; i<neln; ++i)
        {
            vec3d f = pt.m_aft*(densTf*H[i]*detJ);
            
            vec3d fs = (-pt.m_aft*densTf + ept.m_a*densTs)*H[i]*phis*detJ; //mixture 2
            
            // calculate internal force
            // the '-' sign is so that the internal forces get subtracted
            // from the global residual vector
            fe[7*i+0] -= fs.x;
            fe[7*i+1] -= fs.y;
            fe[7*i+2] -= fs.z;
            fe[7*i+3] -= f.x;
            fe[7*i+4] -= f.y;
            fe[7*i+5] -= f.z;
        }
    }
}

//-----------------------------------------------------------------------------
void FEBiphasicFSIDomain3D::Serialize(DumpStream& ar)
{
    FESolidDomain::Serialize(ar);
    ar & m_sseps & m_btrans;
}

//-----------------------------------------------------------------------------
//! Stiffness of the internal and inertial forces with respect to the solid displacement.
//! The columns of the element stiffness matrix associated with the displacement DOFs
//! are evaluated as directional derivatives of the residual terms in ElementInternalForce
//! and ElementInertialForce, consistent with the kinematics evaluated in UpdateElementStress
//! (the velocity gradient L and the rate dJ/dt of the solid volume ratio are evaluated with a
//! backward difference, whereas the solid velocity and acceleration use the Newmark/generalized-alpha
//! update of the solver). The relative fluid flux w is a nodal DOF and does not change when the
//! displacement is perturbed.
void FEBiphasicFSIDomain3D::ElementStiffnessDisplacement(FESolidElement& el, matrix& ke)
{
    const FETimeInfo& tp = GetFEModel()->GetTime();
    const int nint = el.GaussPoints();
    const int neln = el.Nodes();
    const int ndpn = 7;

    const double dt = tp.timeIncrement;
    const double af = tp.alphaf;
    const double am = tp.alpham;
    const double dtrans = m_btrans ? 1 : m_sseps;
    const double atrans = m_btrans ? 1 : 0;
    // derivative of the nodal solid acceleration with respect to the nodal position
    const double bacc = (tp.beta > 0) ? 1.0/(tp.beta*dt*dt) : 0;

    vector<vec3d> gradN(neln);
    vector<mat3d> gradgradN(neln);
    vec3d g[3], dg[3][3];
    double Ji[3][3];
    const double* gw = el.GaussWeights();
    const vec3d e[3] = { vec3d(1,0,0), vec3d(0,1,0), vec3d(0,0,1) };

    for (int n=0; n<nint; ++n)
    {
        // current (intermediate) volume element
        double dv = invjact(el, Ji, n, af)*gw[n];

        ContraBaseVectors(el, n, g, af);
        ContraBaseVectorDerivatives(el, n, dg, af);
        vec3d g1(Ji[0][0],Ji[0][1],Ji[0][2]);
        vec3d g2(Ji[1][0],Ji[1][1],Ji[1][2]);
        vec3d g3(Ji[2][0],Ji[2][1],Ji[2][2]);
        double* H = el.H(n);
        double* Gr = el.Gr(n); double* Gs = el.Gs(n); double* Gt = el.Gt(n);
        double* Grr = el.Grr(n); double* Grs = el.Grs(n); double* Grt = el.Grt(n);
        double* Gsr = el.Gsr(n); double* Gss = el.Gss(n); double* Gst = el.Gst(n);
        double* Gtr = el.Gtr(n); double* Gts = el.Gts(n); double* Gtt = el.Gtt(n);
        for (int i=0; i<neln; ++i) {
            gradN[i] = g1*Gr[i] + g2*Gs[i] + g3*Gt[i];
            gradgradN[i] = (((dg[0][0] & g[0]) + (dg[0][1] & g[1]) + (dg[0][2] & g[2]))*Gr[i]
                            + ((dg[1][0] & g[0]) + (dg[1][1] & g[1]) + (dg[1][2] & g[2]))*Gs[i]
                            + ((dg[2][0] & g[0]) + (dg[2][1] & g[1]) + (dg[2][2] & g[2]))*Gt[i]
                            + (g[0] & g[0])*Grr[i] + (g[0] & g[1])*Gsr[i] + (g[0] & g[2])*Gtr[i]
                            + (g[1] & g[0])*Grs[i] + (g[1] & g[1])*Gss[i] + (g[1] & g[2] )*Gts[i]
                            + (g[2] & g[0])*Grt[i] + (g[2] & g[1])*Gst[i] + (g[2] & g[2])*Gtt[i]);
        }

        FEMaterialPoint& mp = *el.GetMaterialPoint(n);
        FEElasticMaterialPoint& et = *(mp.ExtractData<FEElasticMaterialPoint>());
        FEFluidMaterialPoint& pt = *(mp.ExtractData<FEFluidMaterialPoint>());
        FEFSIMaterialPoint& fpt = *(mp.ExtractData<FEFSIMaterialPoint>());
        FEBiphasicFSIMaterialPoint& bpt = *(mp.ExtractData<FEBiphasicFSIMaterialPoint>());

        // kinematics
        mat3d Ft; double Jt = defgrad(el, Ft, n);
        mat3d Fp; defgradp(el, Fp, n);
        // incrementally objective interpolation of the deformation gradient at the
        // intermediate time, and its derivative with respect to F_{n+1}
        FEObjectiveInterpolation oi;
        oi.Init(Fp, Ft, af);
        mat3d Fai = oi.F().inverse();
        // reference gradients of the shape functions
        const mat3d& J0i = el.m_J0i[n];
        vector<vec3d> GradN0(neln);
        for (int i=0; i<neln; ++i)
            GradN0[i] = vec3d(J0i(0,0)*Gr[i] + J0i(1,0)*Gs[i] + J0i(2,0)*Gt[i],
                              J0i(0,1)*Gr[i] + J0i(1,1)*Gs[i] + J0i(2,1)*Gt[i],
                              J0i(0,2)*Gr[i] + J0i(1,2)*Gs[i] + J0i(2,2)*Gt[i]);
        mat3d G = et.m_F*Ft.inverse();
        // quantities in the configuration at time t (needed for the derivative of grad J when alpha_f < 1)
        mat3d Fti = Ft.inverse();
        mat3d Fit = et.m_F.inverse().transpose();
        vec3d GradJt = FESolidDomain::GradJ(el, n);
        vec3d gt[3], dgt[3][3];
        ContraBaseVectors(el, n, gt, 1.0);
        ContraBaseVectorDerivatives(el, n, dgt, 1.0);
        const double J = et.m_J;
        const double Jf = 1 + pt.m_ef;
        const mat3d& L = et.m_L;
        const mat3d& Lw = bpt.m_Lw;
        const vec3d& w = fpt.m_w;
        const vec3d& gradJ = bpt.m_gradJ;
        const double Jdot = fpt.m_Jdot;
        const vec3d& as = et.m_a;
        const vec3d& aft = pt.m_aft;
        const double phi0 = bpt.m_phi0;

        // material response
        mat3ds se = m_pMat->Solid()->Stress(mp);
        tens4ds cs = m_pMat->Solid()->Tangent(mp);
        mat3ds sv = m_pMat->Fluid()->GetViscous()->Stress(mp);
        tens4ds cv = m_pMat->Fluid()->Tangent_RateOfDeformation(mp);
        double dp = m_pMat->Fluid()->Tangent_Pressure_Strain(mp);
        vec3d gradp = pt.m_gradef*dp;
        mat3ds km1 = m_pMat->InvPermeability(mp);
        mat3ds kp = m_pMat->Permeability(mp);
        tens4dmm Kt = m_pMat->Permeability_Tangent(mp);
        double densTf = m_pMat->TrueFluidDensity(mp);
        double densTs = m_pMat->TrueSolidDensity(mp);
        double phif = m_pMat->Porosity(mp);
        double phis = m_pMat->SolidVolumeFrac(mp);
        vec3d gradphif = m_pMat->gradPorosity(mp);
        double c1 = phis/(phif*J);

        // fluid supply (if present)
        double phifhat = 0;
        mat3d dphifhatdE(mat3dd(0));
        mat3ds dphifhatdD(0);
        if (m_pMat->FluidSupply()) {
            phifhat = m_pMat->FluidSupply()->Supply(mp);
            dphifhatdE = m_pMat->FluidSupply()->Tangent_Supply_Strain(mp);
            dphifhatdD = m_pMat->FluidSupply()->Tangent_Supply_RateOfDeformation(mp);
        }

        // unperturbed quantities used in the derivatives
        double Q = (pt.m_efdot*phif + pt.m_gradef*w)/Jf - Jdot/J + phifhat;
        vec3d I0 = -aft*densTf + as*densTs;
        vec3d kw = km1*w;
        vec3d svgJ = sv*gradJ;

        for (int j=0; j<neln; ++j)
        {
            const vec3d& gj = gradN[j];
            for (int k=0; k<3; ++k)
            {
                const vec3d& s = e[k];
                // perturbation of the (intermediate) configuration
                // perturbation of F_{n+1} and of the (intermediate) configuration:
                // A = dF_a.F_a^-1, where dF_a is the derivative of the objective
                // interpolation (for af = 1, A = grad(du))
                mat3d dFt = s & GradN0[j];
                mat3d A = oi.dF(dFt)*Fai;
                double div = A.trace();         // div(du)
                mat3d At = A.transpose();

                double dphis = -phis*div;
                double dphif = phis*div;
                // grad J = F^-T (af*GradJt + (1-af)*GradJp): perturbation of F^-T and of GradJt
                vec3d gtj = Fti.transpose()*(et.m_F.transpose()*gj);   // grad N_j in configuration at time t
                mat3d HessT = (((dgt[0][0] & gt[0]) + (dgt[0][1] & gt[1]) + (dgt[0][2] & gt[2]))*Gr[j]
                            + ((dgt[1][0] & gt[0]) + (dgt[1][1] & gt[1]) + (dgt[1][2] & gt[2]))*Gs[j]
                            + ((dgt[2][0] & gt[0]) + (dgt[2][1] & gt[1]) + (dgt[2][2] & gt[2]))*Gt[j]
                            + (gt[0] & gt[0])*Grr[j] + (gt[0] & gt[1])*Gsr[j] + (gt[0] & gt[2])*Gtr[j]
                            + (gt[1] & gt[0])*Grs[j] + (gt[1] & gt[1])*Gss[j] + (gt[1] & gt[2] )*Gts[j]
                            + (gt[2] & gt[0])*Grt[j] + (gt[2] & gt[1])*Gst[j] + (gt[2] & gt[2])*Gtt[j]);
                vec3d dGradJt = GradJt*(gtj*s) + Ft.transpose()*(HessT*s)*Jt;
                vec3d dgradJ = -(At*gradJ) + Fit*dGradJt*af;
                vec3d dgradphif = -gradphif*(2*div) + dgradJ*(phi0/(J*J));
                double dc1 = -c1*div*(2 + phis/phif);
                // derivative of the midpoint velocity gradient
                mat3d dL = FEMidpointVelocityGradientDerivative(Fp, Ft, dt, dFt)*dtrans;
                double dJdot = (Jt/dt)*((G.transpose()*gj)*s)*dtrans;
                mat3d dLw = -(Lw*A);
                mat3d dLf = dL + dLw/phif - Lw*(dphif/(phif*phif)) - (w & dgradphif)/(phif*phif) + (w & gradphif)*(2*dphif/(phif*phif*phif));
                mat3ds dsv = cv.dot(dLf.sym());
                // full double contraction Kt:A (tens4dmm::dot does not account for both shear components)
                mat3d KtA; KtA.zero();
                for (int p=0; p<3; ++p) for (int q=0; q<3; ++q) {
                    double v = 0;
                    for (int r=0; r<3; ++r) for (int t=0; t<3; ++t) v += Kt(p,q,r,t)*A(r,t);
                    KtA(p,q) = v;
                }
                mat3d dk = KtA - mat3d(kp)*div + A*kp + mat3d(kp)*At;
                mat3d dkm1 = -(mat3d(km1)*dk*km1);
                vec3d das = s*(am*bacc*H[j]*atrans);
                double dJsoJ = dJdot/J - (Jdot/J)*div;
                vec3d dN = das*phif + as*dphif - w*((Jdot/J)*(-phis*div/(phif*phif)) + (phis/phif)*dJsoJ) + dLf*w;
                vec3d daf = dN/phif - aft*(dphif/phif);
                vec3d dgradp = -(At*gradp);
                vec3d dgradef = -(At*pt.m_gradef);
                double dphifhat = 0;
                for (int a=0; a<3; ++a) for (int b=0; b<3; ++b) dphifhat += dphifhatdE(a,b)*A(a,b);
                dphifhat += dphifhatdD.dotdot(dLf.sym());
                double dQ = (pt.m_efdot*dphif + dgradef*w)/Jf - dJsoJ + dphifhat;
                vec3d dkw = dkm1*w;
                vec3d dsvgJ = dsv*gradJ + sv*dgradJ;

                for (int i=0; i<neln; ++i)
                {
                    const vec3d& gi = gradN[i];
                    vec3d dgi = -(At*gi);

                    // solid momentum
                    vec3d dFs = cs.dot(A.sym())*gi + A*(se*gi);
                    dFs -= (sv*gi)*dphis + (dsv*gi)*phis + (sv*dgi)*phis + (sv*gi)*(phis*div);
                    dFs += (svgJ*dc1 + dsvgJ*c1 + svgJ*(c1*div))*H[i];
                    dFs -= (dkw + kw*div)*H[i];
                    dFs += (I0*dphis + (-daf*densTf + das*densTs)*phis + I0*(phis*div))*H[i];

                    // fluid momentum
                    vec3d dFf = dsv*gi + sv*dgi + (sv*gi)*div;
                    dFf += (dgradp + dkw - (svgJ*dc1 + dsvgJ*c1) + (gradp + kw - svgJ*c1)*div)*H[i];
                    dFf += (daf + aft*div)*(densTf*H[i]);

                    // mixture mass balance
                    double dFJ = H[i]*dQ + dgi*w + (H[i]*Q + gi*w)*div;

                    int r = ndpn*i, c = ndpn*j + k;
                    ke[r  ][c] += dFs.x*dv;
                    ke[r+1][c] += dFs.y*dv;
                    ke[r+2][c] += dFs.z*dv;
                    ke[r+3][c] += dFf.x*dv;
                    ke[r+4][c] += dFf.y*dv;
                    ke[r+5][c] += dFf.z*dv;
                    ke[r+6][c] += dFJ*dv;
                }
            }
        }
    }
}
