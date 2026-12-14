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
#include "FETemperatureBackFlowStabilization.h"
#include <FEBioFluid/FEFluid.h>
#include "FEBioThermoFluid.h"
#include <FECore/FEModel.h>

//-----------------------------------------------------------------------------
//! constructor
FETemperatureBackFlowStabilization::FETemperatureBackFlowStabilization(FEModel* pfem) : FESurfaceLoad(pfem), m_dofW(pfem)
{
    m_dofT = -1;
    m_tlast = -1e300;
}

//-----------------------------------------------------------------------------
//! allocate storage
void FETemperatureBackFlowStabilization::SetSurface(FESurface* ps)
{
    FESurfaceLoad::SetSurface(ps);
}

//-----------------------------------------------------------------------------
//! initialize
bool FETemperatureBackFlowStabilization::Init()
{
    FEModel& fem = *GetFEModel();
    
    m_dofW.Clear();
    m_dofW.AddVariable(FEBioThermoFluid::GetVariableName(FEBioThermoFluid::RELATIVE_FLUID_VELOCITY));
    m_dofT = fem.GetDOFIndex(FEBioThermoFluid::GetVariableName(FEBioThermoFluid::TEMPERATURE), 0);
    m_dof.Clear();
    m_dof.AddDofs(m_dofW);
    m_dof.AddDof(m_dofT);

    // nodal normals are used to detect backflow
    FESurface* ps = &GetSurface();
    ps->UpdateNodeNormals();

    return FESurfaceLoad::Init();
}

//-----------------------------------------------------------------------------
//! Activate the degrees of freedom for this BC
void FETemperatureBackFlowStabilization::Activate()
{
    FESurface* ps = &GetSurface();
    
    // remember the original BC of each node, so that temperatures prescribed
    // by the user (or otherwise not open) are never modified
    m_ndof.assign(ps->Nodes(), DOF_OPEN);
    for (int i=0; i<ps->Nodes(); ++i)
    {
        FENode& node = ps->Node(i);
        m_ndof[i] = node.get_bc(m_dofT);
    }
    
    FESurfaceLoad::Activate();
}

//-----------------------------------------------------------------------------
//! Evaluate and prescribe the temperature at backflow nodes
void FETemperatureBackFlowStabilization::Update()
{
    // Determine backflow conditions only once per time step (at the first update of
    // the time step, based on the velocity at the start of the step). Re-evaluating the
    // backflow status at every iteration could switch the temperature DOFs between free
    // and prescribed within a time step, without reforming the stiffness matrix.
    const FETimeInfo& tp = GetTimeInfo();
    if (tp.currentTime != m_tlast)
    {
        MarkBackFlow();
        m_tlast = tp.currentTime;
    }
    
    // prescribe temperature backflow constraint at the nodes
    FESurface* ps = &GetSurface();
    
    for (int i=0; i<ps->Nodes(); ++i)
    {
        if (m_ndof[i] == DOF_OPEN) {
            FENode& node = ps->Node(i);
            // set node as having prescribed DOF (temperature at previous time)
            if (node.get_bc(m_dofT) == DOF_PRESCRIBED) node.set(m_dofT, node.get_prev(m_dofT));
        }
    }
}

//-----------------------------------------------------------------------------
//! evaluate the flow direction at the surface nodes and mark backflow nodes
void FETemperatureBackFlowStabilization::MarkBackFlow()
{
    FESurface* ps = &GetSurface();
    for (int i=0; i<ps->Nodes(); ++i)
    {
        FENode& node = ps->Node(i);
        if (m_ndof[i] == DOF_OPEN) {
            // mark node as having free DOF
            node.set_bc(m_dofT, DOF_OPEN);
            if (node.m_ID[m_dofT] < -1) node.m_ID[m_dofT] = -node.m_ID[m_dofT] - 2;
            // check velocity normal to surface at this node
            vec3d v = node.get_vec3d(m_dofW[0], m_dofW[1], m_dofW[2]);
            double vn = v*ps->NodeNormal(i);
            if (vn < 0) {
                node.set_bc(m_dofT, DOF_PRESCRIBED);
                node.m_ID[m_dofT] = -node.m_ID[m_dofT] - 2;
            }
        }
    }
}

//-----------------------------------------------------------------------------
//! calculate residual
void FETemperatureBackFlowStabilization::LoadVector(FEGlobalVector& R)
{
}

//-----------------------------------------------------------------------------
//! serialization
void FETemperatureBackFlowStabilization::Serialize(DumpStream& ar)
{
    FESurfaceLoad::Serialize(ar);
    if (ar.IsShallow()) return;
	ar & m_dofW & m_dofT;
	ar & m_ndof & m_tlast;
}
