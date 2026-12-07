/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2020 University of Utah, The Trustees of Columbia University in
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
#include "FEMultiphasicFSISoluteBackflowStabilization.h"
#include <cmath>
#include "FEFluid.h"
#include "FEMultiphasicFSI.h"
#include <FECore/FELinearSystem.h>
#include "FEBioMultiphasicFSI.h"
#include <FECore/FEModel.h>

//=============================================================================
BEGIN_FECORE_CLASS(FEMultiphasicFSISoluteBackflowStabilization, FESurfaceLoad)
ADD_PARAMETER(m_sol , "solute_id")->setEnums("$(solutes)");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! constructor
FEMultiphasicFSISoluteBackflowStabilization::FEMultiphasicFSISoluteBackflowStabilization(FEModel* pfem) : FESurfaceLoad(pfem), m_dofW(pfem), m_dofCs(pfem), m_dofWC(pfem)
{
    m_sol = -1;
    m_tlast = -1e300;
    m_dofC = (pfem ? pfem->GetDOFIndex(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION), 0) : -1);
}

//-----------------------------------------------------------------------------
//! initialize
bool FEMultiphasicFSISoluteBackflowStabilization::Init()
{
    if (FESurfaceLoad::Init() == false) return false;
    
    // determine the nr of concentration equations
    FEModel& fem = *GetFEModel();
    DOFS& fedofs = fem.GetDOFS();
    m_dofW.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::RELATIVE_FLUID_VELOCITY));
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    if ((m_sol < 1) || (m_sol > MAX_CDOFS)) return false;
    
    m_dof.AddDofs(m_dofW);
    m_dof.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    
    // dof lists used to assemble the convective outflow flux of this solute
    m_dofCs.Clear();
    m_dofCs.AddDof(m_dofC + m_sol - 1);
    m_dofWC.Clear();
    m_dofWC.AddDofs(m_dofW);
    for (int k=0; k<MAX_CDOFS; ++k) m_dofWC.AddDof(m_dofC + k);
    
    FESurface* ps = &GetSurface();
    ps->UpdateNodeNormals();
    
    return true;
}

//-----------------------------------------------------------------------------
//! Activate the degrees of freedom for this BC
void FEMultiphasicFSISoluteBackflowStabilization::Activate()
{
    FESurface* ps = &GetSurface();
    
    int dofc = m_dofC + m_sol - 1;
    
    // Remember the original status of the concentration dof on each surface node.
    // Only nodes whose concentration is open (i.e., not already prescribed by the
    // user) are managed by this load.
    m_ndof.assign(ps->Nodes(), DOF_OPEN);
    for (int i=0; i<ps->Nodes(); ++i)
    {
        FENode& node = ps->Node(i);
        m_ndof[i] = node.get_bc(dofc);
    }
    
    FESurfaceLoad::Activate();
}

//-----------------------------------------------------------------------------
//! Evaluate and prescribe the solute concentration at backflow nodes
void FEMultiphasicFSISoluteBackflowStabilization::Update()
{
    // Determine backflow conditions only once per time step (at the first update of
    // the time step, based on the flow at the start of the step). Re-evaluating the
    // backflow status at every iteration could switch the concentration DOFs between
    // free and prescribed within a time step, without reforming the stiffness matrix.
    const FETimeInfo& tp = GetTimeInfo();
    if (tp.currentTime != m_tlast)
    {
        MarkBackFlow();
        m_tlast = tp.currentTime;
    }
    
    // Nodes with backflow have a prescribed concentration, which is set to the
    // concentration at the previous time. All other nodes (outflow) keep their
    // concentration dof open, so that the solute leaves the domain naturally.
    FESurface* ps = &GetSurface();
    
    int dofc = m_dofC + m_sol - 1;
    
    for (int i=0; i<ps->Nodes(); ++i)
    {
        if (m_ndof[i] == DOF_OPEN) {
            FENode& node = ps->Node(i);
            if (node.get_bc(dofc) == DOF_PRESCRIBED) node.set(dofc, node.get_prev(dofc));
        }
    }
}

//-----------------------------------------------------------------------------
//! evaluate the normal fluid velocity at each node of this surface and flag backflow
void FEMultiphasicFSISoluteBackflowStabilization::MarkBackFlow()
{
    FESurface* ps = &GetSurface();
    int dofc = m_dofC + m_sol - 1;
    
    // the surface may have moved/deformed (FSI), so refresh the nodal normals
    ps->UpdateNodeNormals();
    
    // time at which the velocity used below was evaluated (start of the current step)
    const FETimeInfo& tpm = GetTimeInfo();
    const double dtm = tpm.timeIncrement;
    const double tv = tpm.currentTime - dtm;
    const bool newStart = (tv > m_tv0 + 1e-12*(1.0+fabs(tv)));
    if (m_vn0.size() != (size_t)ps->Nodes()) { m_vn0.assign(ps->Nodes(), 0.0); m_slope.assign(ps->Nodes(), 0.0); m_tv0 = -1e300; }
    const bool haveHist = (m_tv0 > -1e299);
    const double tv0 = m_tv0;
    
    for (int i=0; i<ps->Nodes(); ++i)
    {
        FENode& node = ps->Node(i);
        if (m_ndof[i] == DOF_OPEN) {
            // mark node as having an open concentration dof
            node.set_bc(dofc, DOF_OPEN);
            if (node.m_ID[dofc] < -1) node.m_ID[dofc] = -node.m_ID[dofc] - 2;
            // check velocity normal to surface at this node
            vec3d v = node.get_vec3d(m_dofW[0], m_dofW[1], m_dofW[2]);
            double vn = v*ps->NodeNormal(i);
            // Rate of change of the normal velocity (updated once per new step start; a retried
            // step starts at the same time and reuses it). The flow can reverse during the step,
            // in which case an open node would act as an unconstrained inflow. Nodes whose normal
            // velocity is predicted to be negative by the end of the step are therefore treated
            // as backflow nodes from the start.
            if (newStart && haveHist) m_slope[i] = (vn - m_vn0[i])/(tv - tv0);
            double vnext = vn + 1.5*m_slope[i]*dtm;
            if (vn < 0 || vnext < 0) {
                // backflow: prescribe the concentration
                node.set_bc(dofc, DOF_PRESCRIBED);
                node.m_ID[dofc] = -node.m_ID[dofc] - 2;
            }
            if (newStart) m_vn0[i] = vn;
        }
    }
    if (newStart) m_tv0 = tv;
}

//-----------------------------------------------------------------------------
//! Element-level setup of the convective outflow flux. The effective flux in the solute
//! equation is j~ = j + penalty*sum_b z_b j_b, and the convective part of each flux is
//! j_b = (c_b/d0_b) D_b.w with c_b = kappa_b c~_b the actual concentration. The contribution
//! of solute b to the equation of this solute therefore has weight
//!     a_b = delta(b, this) + penalty*z_b .
bool FEMultiphasicFSISoluteBackflowStabilization::OutflowSetup(FESurfaceElement& el, OutflowData& od)
{
    FEElement* pe = el.m_elem[0].pe;
    if (pe == nullptr) return false;
    FEMultiphasicFSI* pmat = dynamic_cast<FEMultiphasicFSI*>(GetFEModel()->GetMaterial(pe->GetMatID()));
    if (pmat == nullptr) return false;
    int sid = pmat->FindLocalSoluteID(m_sol);
    if (sid < 0) return false;
    od.pmat = pmat; od.pe = pe; od.sid = sid; od.penalty = pmat->m_penalty;
    const int nsol = pmat->Solutes();
    const int nint = pe->GaussPoints();
    od.Dd0.assign(nsol, mat3ds(0.0));
    od.cdof.resize(nsol); od.z.resize(nsol);
    od.J = 0;
    for (int n=0; n<nint; ++n) od.J += pe->GetMaterialPoint(n)->ExtractData<FEElasticMaterialPoint>()->m_J;
    od.J /= nint;
    for (int b=0; b<nsol; ++b)
    {
        od.cdof[b] = m_dofC + pmat->GetSolute(b)->GetSoluteID() - 1;
        od.z[b] = pmat->SoluteChargeNumber(b);
        mat3ds D(0.0); double d0 = 0;
        for (int n=0; n<nint; ++n)
        {
            FEMaterialPoint& pt = *pe->GetMaterialPoint(n);
            d0 += pmat->GetSolute(b)->m_pDiff->Free_Diffusivity(pt);
            D += pmat->Diffusivity(pt, b);
        }
        d0 /= nint; D /= nint;
        if (d0 > 0) od.Dd0[b] = D/d0;
    }
    return true;
}

//-----------------------------------------------------------------------------
//! actual concentrations at a surface integration point: the nodal c~ are interpolated and the
//! electroneutrality condition is solved on a scratch copy of a volume material point, so that
//! sum_b z_b c_b = -cF holds exactly at the surface, as in the volume.
void FEMultiphasicFSISoluteBackflowStabilization::OutflowState(FESurfaceElement& el, const double* H, OutflowData& od,
                                                               std::vector<double>& a, std::vector<double>& ca,
                                                               std::vector<std::vector<double>>& dcdc)
{
    const double alphaf = GetTimeInfo().alphaf;
    FEMultiphasicFSI* pmat = od.pmat;
    const int nsol = pmat->Solutes();
    a.assign(nsol, 0.0); ca.assign(nsol, 0.0);
    dcdc.assign(nsol, std::vector<double>(nsol, 0.0));
    
    FEMaterialPoint* mp = od.pe->GetMaterialPoint(0)->Copy();
    FEMultiphasicFSIMaterialPoint& spt = *mp->ExtractData<FEMultiphasicFSIMaterialPoint>();
    mp->ExtractData<FEElasticMaterialPoint>()->m_J = od.J;
    std::vector<double> ct(nsol, 0.0);
    for (int b=0; b<nsol; ++b)
    {
        double c = 0;
        for (int i=0; i<el.Nodes(); ++i)
        {
            FENode& node = GetMesh().Node(el.m_node[i]);
            c += H[i]*(node.get(od.cdof[b])*alphaf + node.get_prev(od.cdof[b])*(1-alphaf));
        }
        ct[b] = c;
        spt.m_c[b] = c;
    }
    std::vector<double> kappa, dkdJ;
    std::vector<std::vector<double>> dkdc;
    pmat->PartitionCoefficientFunctions(*mp, kappa, dkdJ, dkdc);
    for (int b=0; b<nsol; ++b)
    {
        a[b] = (b == od.sid ? 1.0 : 0.0) + od.penalty*od.z[b];
        ca[b] = kappa[b]*ct[b];
        for (int j=0; j<nsol; ++j) dcdc[b][j] = (b == j ? kappa[b] : 0.0) + ct[b]*dkdc[b][j];
    }
    delete mp;
}

//-----------------------------------------------------------------------------
//! The solute equation of the multiphasic-FSI domain is written in conservative form, so the
//! effective solute flux j~.n across the boundary appears as a surface term that is dropped
//! when the concentration is left open (natural boundary condition). Dropping it makes an
//! outflow boundary unstable (spurious solute generation). Here the convective part of this
//! flux is added to the residual (the diffusive part is assumed to vanish at the exit):
//!     R_c(a) += int H_a sum_b a_b c_b (w.n) (D_b n)/d0_b dS ,   c_b = kappa_b c~_b
void FEMultiphasicFSISoluteBackflowStabilization::LoadVector(FEGlobalVector& R)
{
    const double alphaf = GetTimeInfo().alphaf;
    FEMultiphasicFSISoluteBackflowStabilization* self = this;
    
    m_psurf->LoadVector(R, m_dofCs, false, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, vector<double>& fa) {
        fa[0] = 0;
        FESurfaceElement& el = *mp.SurfaceElement();
        OutflowData od;
        if (self->OutflowSetup(el, od) == false) return;
        
        const double* H = mp.m_shape;
        vec3d w(0,0,0);
        for (int i=0; i<el.Nodes(); ++i)
        {
            FENode& node = self->GetMesh().Node(el.m_node[i]);
            w += (node.get_vec3d(self->m_dofW[0], self->m_dofW[1], self->m_dofW[2])*alphaf
                  + node.get_vec3d_prev(self->m_dofW[0], self->m_dofW[1], self->m_dofW[2])*(1-alphaf))*H[i];
        }
        
        std::vector<double> a, ca; std::vector<std::vector<double>> dcdc;
        self->OutflowState(el, H, od, a, ca, dcdc);
        vec3d dxt = mp.dxr ^ mp.dxs;
        double F = 0;
        for (int b=0; b<(int)ca.size(); ++b) F += a[b]*ca[b]*(w*(od.Dd0[b]*dxt));
        fa[0] = dof_a.shape*F;
    });
}

//-----------------------------------------------------------------------------
//! stiffness of the convective outflow flux (derivatives with respect to w and to the
//! concentrations of all solutes, including the dependence of kappa on c~)
void FEMultiphasicFSISoluteBackflowStabilization::StiffnessMatrix(FELinearSystem& LS)
{
    const double alphaf = GetTimeInfo().alphaf;
    const int dofc0 = m_dofC;
    FEMultiphasicFSISoluteBackflowStabilization* self = this;
    
    m_psurf->LoadStiffness(LS, m_dofCs, m_dofWC, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, const FESurfaceDofShape& dof_b, matrix& Kab) {
        Kab.zero();
        FESurfaceElement& el = *mp.SurfaceElement();
        OutflowData od;
        if (self->OutflowSetup(el, od) == false) return;
        
        int ng = -1;
        for (int n=0; n<el.GaussPoints(); ++n) if (el.GetMaterialPoint(n) == &mp) { ng = n; break; }
        if (ng < 0) return;
        const double* H = el.H(ng);
        
        vec3d w(0,0,0);
        for (int i=0; i<el.Nodes(); ++i)
        {
            FENode& node = self->GetMesh().Node(el.m_node[i]);
            w += (node.get_vec3d(self->m_dofW[0], self->m_dofW[1], self->m_dofW[2])*alphaf
                  + node.get_vec3d_prev(self->m_dofW[0], self->m_dofW[1], self->m_dofW[2])*(1-alphaf))*H[i];
        }
        
        std::vector<double> a, ca; std::vector<std::vector<double>> dcdc;
        self->OutflowState(el, H, od, a, ca, dcdc);
        const int nsol = (int)ca.size();
        vec3d dxt = mp.dxr ^ mp.dxs;
        double H_i = dof_a.shape;
        double H_j = dof_b.shape;
        
        vec3d kcw(0,0,0);
        for (int b=0; b<nsol; ++b)
        {
            vec3d q = od.Dd0[b]*dxt;
            kcw += q*(a[b]*ca[b]*H_i*H_j*alphaf);
            for (int j=0; j<nsol; ++j)
                Kab[0][3 + (od.cdof[j] - dofc0)] += -a[b]*dcdc[b][j]*(w*q)*(H_i*H_j*alphaf);
        }
        Kab[0][0] = -kcw.x;
        Kab[0][1] = -kcw.y;
        Kab[0][2] = -kcw.z;
    });
}

//-----------------------------------------------------------------------------
//! serialization
void FEMultiphasicFSISoluteBackflowStabilization::Serialize(DumpStream& ar)
{
    FESurfaceLoad::Serialize(ar);
    if (ar.IsShallow()) return;
    ar & m_dofW & m_dofC;
}
