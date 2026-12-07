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
#pragma once
#include "FEInitialMultiphasicFSIPressure.h"
#include <FECore/log.h>
#include "FEBioMultiphasicFSI.h"
#include "FEMultiphasicFSI.h"
#include "FEFluid.h"
#include <FECore/FEModel.h>
#include <FECore/FEMesh.h>
#include <FEBioMech/FEElasticMaterial.h>

//=============================================================================
BEGIN_FECORE_CLASS(FEInitialMultiphasicFSIPressure, FEInitialCondition)
    ADD_PARAMETER(m_Pdata, "value")->setUnits(UNIT_PRESSURE);
    ADD_PARAMETER(m_bbath, "bath")->setLongName("osmolarity from bath concentrations");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
FEInitialMultiphasicFSIPressure::FEInitialMultiphasicFSIPressure(FEModel* fem) : FENodalIC(fem)
{
    m_bbath = false; m_Rgas = 0; m_Tabs = 0; m_dofC = -1; m_beffective = false;
}

//=============================================================================
BEGIN_FECORE_CLASS(FEInitialMultiphasicFSIEffectivePressure, FENodalIC)
    ADD_PARAMETER(m_Pdata, "value")->setUnits(UNIT_PRESSURE)->setLongName("effective fluid pressure");
END_FECORE_CLASS();

FEInitialMultiphasicFSIEffectivePressure::FEInitialMultiphasicFSIEffectivePressure(FEModel* fem) : FEInitialMultiphasicFSIPressure(fem)
{
    m_beffective = true;
}

//-----------------------------------------------------------------------------
bool FEInitialMultiphasicFSIPressure::Init()
{
    m_e.assign(m_nodeSet->Size(), 0.0);
    FEDofList dofs(GetFEModel());
    if (dofs.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_DILATATION)) == false) return false;
    SetDOFList(dofs);
    m_dofC = GetDOFIndex(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION), 0);
    m_Rgas = GetFEModel()->GetGlobalConstant("R");
    m_Tabs = GetFEModel()->GetGlobalConstant("T");
    return FENodalIC::Init();
}

//-----------------------------------------------------------------------------
void FEInitialMultiphasicFSIPressure::Activate()
{
    FENodeList nodeList = m_nodeSet->GetNodeList();
    int N = nodeList.Size();
    // contributions from elements entirely inside the node set (efFull) and from elements only
    // partly inside it (efPart); the latter are used only where no fully contained element touches the node
    std::vector<std::vector<double>> efFull(N), efPart(N);
    FEMesh& mesh = *m_nodeSet->GetMesh();
    
    // map from global node index to the local index in this node set
    std::vector<int> g2l(mesh.Nodes(), -1);
    for (int i = 0; i < N; ++i) g2l[nodeList[i]] = i;
    
    for (int i=0; i<mesh.Elements(); ++i)
    {
        FEElement& el = *mesh.Element(i);
        FEMaterial* pm = GetFEModel()->GetMaterial(el.GetMatID());
        FEFluid* pfl = pm->ExtractProperty<FEFluid>();
        if (pfl == nullptr) continue;
        FEMultiphasicFSI* pmat = dynamic_cast<FEMultiphasicFSI*>(pm);
        const int nint = el.GaussPoints();
        double p = 0;
        for (int j=0; j<nint; ++j) p += m_Pdata(*el.GetMaterialPoint(j));
        p /= nint;
        
        double efo[FEElement::MAX_NODES] = {0};
        if (pmat) {
            const int nsol = pmat->Solutes();
            double osc = 0;
            for (int j=0; j<nint; ++j) osc += pmat->GetOsmoticCoefficient()->OsmoticCoefficient(*el.GetMaterialPoint(j));
            osc /= nint;
            // scratch material point with the element-averaged relative volume
            FEMaterialPoint* mp = el.GetMaterialPoint(0)->Copy();
            double J = 0;
            for (int j=0; j<nint; ++j) J += el.GetMaterialPoint(j)->ExtractData<FEElasticMaterialPoint>()->m_J;
            mp->ExtractData<FEElasticMaterialPoint>()->m_J = J/nint;
            FEMultiphasicFSIMaterialPoint& spt = *mp->ExtractData<FEMultiphasicFSIMaterialPoint>();
            for (int j=0; j<el.Nodes(); ++j) {
                FENode& node = mesh.Node(el.m_node[j]);
                for (int k=0; k<nsol; ++k) spt.m_c[k] = node.get(m_dofC + pmat->GetSolute(k)->GetSoluteID() - 1);
                double osm = 0;
                for (int k=0; k<nsol; ++k) {
                    double kap = (m_bbath ? 1.0 : pmat->PartitionCoefficient(*mp, k));
                    osm += kap*spt.m_c[k];
                }
                pfl->Dilatation(0, (m_beffective ? p : p - m_Rgas*m_Tabs*osc*osm), efo[j]);
            }
            delete mp;
        }
        else {
            for (int j=0; j<el.Nodes(); ++j) pfl->Dilatation(0, p, efo[j]);
        }
        bool bfull = true;
        for (int j=0; j<el.Nodes(); ++j) if (g2l[el.m_node[j]] < 0) { bfull = false; break; }
        for (int j=0; j<el.Nodes(); ++j) {
            int l = g2l[el.m_node[j]];
            if (l >= 0) (bfull ? efFull[l] : efPart[l]).push_back(efo[j]);
        }
    }
    
    int nconflict = 0;
    for (int i=0; i<N; ++i) {
        // only elements wholly inside the node set (e.g. a part list) define the nodal value, so that
        // a condition set on one material is not diluted by neighbouring materials at shared nodes
        std::vector<double>& v = (efFull[i].empty() ? efPart[i] : efFull[i]);
        double ef = 0;
        double emin = 0, emax = 0;
        for (size_t j=0; j<v.size(); ++j) {
            ef += v[j];
            if (j == 0 || v[j] < emin) emin = v[j];
            if (j == 0 || v[j] > emax) emax = v[j];
        }
        if (v.size() > 0) ef /= v.size();
        // elements of different materials (different solutes) can ask for different
        // dilatations at a shared node; only one value can be stored there
        if (v.size() > 1 && (emax - emin) > 1e-9*(fabs(emax) + fabs(emin)) + 1e-300) ++nconflict;
        m_e[i] = ef;
    }
    if (nconflict > 0)
        feLogWarning("initial fluid pressure: %d shared node(s) belong to elements that require different fluid dilatations "
                     "(different solute content). The average is used there, which does not give the requested pressure "
                     "in either material. Apply the condition to one material (part list) at a time.", nconflict);
    
    FEStepComponent::Activate();
    if (m_dofs.IsEmpty()) return;
    int dofs = (int)m_dofs.Size();
    std::vector<double> val(dofs, 0.0);
    for (int i=0; i<N; ++i) {
        FENode& node = *m_nodeSet->Node(i);
        GetNodalValues(i, val);
        for (int j=0; j<dofs; ++j) node.set(m_dofs[j], val[j]);
    }
}

//-----------------------------------------------------------------------------
void FEInitialMultiphasicFSIPressure::GetNodalValues(int inode, std::vector<double>& values)
{
    values[0] = m_e[inode];
}

//-----------------------------------------------------------------------------
void FEInitialMultiphasicFSIPressure::Serialize(DumpStream& ar)
{
    FENodalIC::Serialize(ar);
    if (ar.IsLoading()) m_e.assign(m_nodeSet->Size(), 0.0);
    ar & m_e;
    if (ar.IsShallow()) return;
    ar & m_Rgas & m_Tabs & m_dofC;
}
