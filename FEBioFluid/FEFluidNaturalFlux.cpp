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
#include "FEFluidNaturalFlux.h"
#include "FEBioFluid.h"
#include <FECore/FELinearSystem.h>
#include <FECore/FEModel.h>

BEGIN_FECORE_CLASS(FEFluidNaturalFlux, FESurfaceLoad)
END_FECORE_CLASS()

//-----------------------------------------------------------------------------
FEFluidNaturalFlux::FEFluidNaturalFlux(FEModel* pfem) : FESurfaceLoad(pfem), m_dofW(pfem), m_dofEF(pfem)
{
    if (pfem)
    {
        m_dofW.AddVariable(FEBioFluid::GetVariableName(FEBioFluid::RELATIVE_FLUID_VELOCITY));
        m_dofEF.AddVariable(FEBioFluid::GetVariableName(FEBioFluid::FLUID_DILATATION));

        m_dof.Clear();
        m_dof.AddDofs(m_dofW);
        m_dof.AddDofs(m_dofEF);
    }
}

//-----------------------------------------------------------------------------
bool FEFluidNaturalFlux::Init()
{
    return FESurfaceLoad::Init();
}

//-----------------------------------------------------------------------------
void FEFluidNaturalFlux::Serialize(DumpStream& ar)
{
    FESurfaceLoad::Serialize(ar);
    if (ar.IsShallow()) return;
    ar & m_dofW & m_dofEF;
}

//-----------------------------------------------------------------------------
// fluid velocity at the intermediate time t_(n+alpha)
vec3d FEFluidNaturalFlux::FluidVelocity(FESurfaceMaterialPoint& mp, double alpha)
{
    vec3d vt[FEElement::MAX_NODES];
    FESurfaceElement& el = *mp.SurfaceElement();
    int neln = el.Nodes();
    for (int j = 0; j < neln; ++j) {
        FENode& node = m_psurf->Node(el.m_lnode[j]);
        vt[j] = node.get_vec3d(m_dofW[0], m_dofW[1], m_dofW[2])*alpha + node.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2])*(1 - alpha);
    }
    return el.eval(vt, mp.m_index);
}

//-----------------------------------------------------------------------------
// The weak form of the mass balance, int [N Jdot/J + grad N . v] dv = int N (v.n) da,
// gives the boundary contribution f_a = int N_a (v.n) da to the dilatation equation.
void FEFluidNaturalFlux::LoadVector(FEGlobalVector& R)
{
    const FETimeInfo& tp = GetTimeInfo();

    m_psurf->LoadVector(R, m_dofEF, false, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, vector<double>& fa) {

        FESurfaceElement& el = *mp.SurfaceElement();

        // outward normal and area element (the fluid mesh does not move)
        vec3d r0[FEElement::MAX_NODES];
        m_psurf->GetReferenceNodalCoordinates(el, r0);
        vec3d dxr = el.eval_deriv1(r0, mp.m_index);
        vec3d dxs = el.eval_deriv2(r0, mp.m_index);
        vec3d n = dxr ^ dxs;
        double da = n.unit();

        vec3d v = FluidVelocity(mp, tp.alphaf);

        fa[0] = dof_a.shape*(v*n)*da;
    });
}

//-----------------------------------------------------------------------------
void FEFluidNaturalFlux::StiffnessMatrix(FELinearSystem& LS)
{
    const FETimeInfo& tp = GetTimeInfo();

    m_psurf->LoadStiffness(LS, m_dofEF, m_dofW, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, const FESurfaceDofShape& dof_b, matrix& Kab) {

        FESurfaceElement& el = *mp.SurfaceElement();

        vec3d r0[FEElement::MAX_NODES];
        m_psurf->GetReferenceNodalCoordinates(el, r0);
        vec3d dxr = el.eval_deriv1(r0, mp.m_index);
        vec3d dxs = el.eval_deriv2(r0, mp.m_index);
        vec3d n = dxr ^ dxs;
        double da = n.unit();

        // K = -d f_a / d v_b (the velocity enters at t_(n+alpha))
        double k = -dof_a.shape*dof_b.shape*da*tp.alphaf;
        Kab[0][0] = k*n.x;
        Kab[0][1] = k*n.y;
        Kab[0][2] = k*n.z;
    });
}
