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
#include "FEFluidFSINaturalFlux.h"
#include "FEBioFluid.h"
#include <FECore/FELinearSystem.h>
#include <FECore/FEModel.h>
#include <FECore/DumpStream.h>

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FEFluidFSINaturalFlux, FESurfaceLoad)
END_FECORE_CLASS()

//-----------------------------------------------------------------------------
FEFluidFSINaturalFlux::FEFluidFSINaturalFlux(FEModel* pfem) : FESurfaceLoad(pfem), m_dofU(pfem), m_dofW(pfem), m_dofEF(pfem), m_dofUW(pfem)
{
    if (pfem)
    {
        m_dofU.AddVariable(FEBioFluid::GetVariableName(FEBioFluid::DISPLACEMENT));
        m_dofW.AddVariable(FEBioFluid::GetVariableName(FEBioFluid::RELATIVE_FLUID_VELOCITY));
        m_dofEF.AddVariable(FEBioFluid::GetVariableName(FEBioFluid::FLUID_DILATATION));

        m_dofUW.Clear();
        m_dofUW.AddDofs(m_dofU);
        m_dofUW.AddDofs(m_dofW);

        m_dof.Clear();
        m_dof.AddDofs(m_dofU);
        m_dof.AddDofs(m_dofW);
        m_dof.AddDofs(m_dofEF);
    }
}

//-----------------------------------------------------------------------------
bool FEFluidFSINaturalFlux::Init()
{
    return FESurfaceLoad::Init();
}

//-----------------------------------------------------------------------------
void FEFluidFSINaturalFlux::Serialize(DumpStream& ar)
{
    FESurfaceLoad::Serialize(ar);
    if (ar.IsShallow()) return;
    ar & m_dofU & m_dofW & m_dofEF & m_dofUW;
}

//-----------------------------------------------------------------------------
// relative fluid velocity at the intermediate time t_(n+alpha)
vec3d FEFluidFSINaturalFlux::FluidVelocity(FESurfaceMaterialPoint& mp, double alpha)
{
    vec3d wt[FEElement::MAX_NODES];
    FESurfaceElement& el = *mp.SurfaceElement();
    int neln = el.Nodes();
    for (int j = 0; j < neln; ++j) {
        FENode& node = m_psurf->Node(el.m_lnode[j]);
        wt[j] = node.get_vec3d(m_dofW[0], m_dofW[1], m_dofW[2])*alpha + node.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2])*(1 - alpha);
    }
    return el.eval(wt, mp.m_index);
}

//-----------------------------------------------------------------------------
// R_a = int N_a w.(g_r x g_s) dr ds, on the configuration at t_(n+alpha_f)
void FEFluidFSINaturalFlux::LoadVector(FEGlobalVector& R)
{
    const FETimeInfo& tp = GetTimeInfo();

    m_psurf->LoadVector(R, m_dofEF, false, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, vector<double>& fa) {

        FESurfaceElement& el = *mp.SurfaceElement();

        vec3d rt[FEElement::MAX_NODES];
        m_psurf->GetNodalCoordinates(el, tp.alphaf, rt);
        vec3d dxr = el.eval_deriv1(rt, mp.m_index);
        vec3d dxs = el.eval_deriv2(rt, mp.m_index);
        vec3d nda = dxr ^ dxs;     // n da (per unit parametric area)

        vec3d w = FluidVelocity(mp, tp.alphaf);

        fa[0] = dof_a.shape*(w*nda);
    });
}

//-----------------------------------------------------------------------------
// K = -dR/d(increment), with dr/du = alpha_f and dw_(n+alpha)/dw = alpha_f:
//   K^Jw_ab = -alpha_f N_a N_b (g_r x g_s)
//   K^Ju_ab = -alpha_f N_a w x (N_b,s g_r - N_b,r g_s)
void FEFluidFSINaturalFlux::StiffnessMatrix(FELinearSystem& LS)
{
    const FETimeInfo& tp = GetTimeInfo();

    m_psurf->LoadStiffness(LS, m_dofEF, m_dofUW, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, const FESurfaceDofShape& dof_b, matrix& Kab) {

        FESurfaceElement& el = *mp.SurfaceElement();

        vec3d rt[FEElement::MAX_NODES];
        m_psurf->GetNodalCoordinates(el, tp.alphaf, rt);
        vec3d dxr = el.eval_deriv1(rt, mp.m_index);
        vec3d dxs = el.eval_deriv2(rt, mp.m_index);
        vec3d nda = dxr ^ dxs;

        vec3d w = FluidVelocity(mp, tp.alphaf);

        double Na = dof_a.shape;
        double Nb = dof_b.shape;
        double Gr = dof_b.shape_deriv_r;
        double Gs = dof_b.shape_deriv_s;

        vec3d ku = (w ^ (dxr*Gs - dxs*Gr))*(-tp.alphaf*Na);
        vec3d kw = nda*(-tp.alphaf*Na*Nb);

        Kab[0][0] = ku.x; Kab[0][1] = ku.y; Kab[0][2] = ku.z;
        Kab[0][3] = kw.x; Kab[0][4] = kw.y; Kab[0][5] = kw.z;
    });
}
