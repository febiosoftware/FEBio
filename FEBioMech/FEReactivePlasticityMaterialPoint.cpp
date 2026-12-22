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
#include "FEReactivePlasticityMaterialPoint.h"
#include "FEElasticMaterial.h"

////////////////////// PLASTICITY MATERIAL POINT //////////////////////////////
//-----------------------------------------------------------------------------
FEMaterialPointData* FEReactivePlasticityMaterialPoint::Copy()
{
    FEReactivePlasticityMaterialPoint* pt = new FEReactivePlasticityMaterialPoint(*this);
    if (m_pNext) pt->m_pNext = m_pNext->Copy();

	pt->m_Fusi = m_Fusi;
	pt->m_Fvsi = m_Fvsi;
	pt->m_Ku = m_Ku;
	pt->m_Kv = m_Kv;
	pt->m_w = m_w;
	pt->m_gp = m_gp;
	pt->m_gpp = m_gpp;
	pt->m_gc = m_gc;
    pt->m_byld = m_byld;

    return pt;
}

//-----------------------------------------------------------------------------
void FEReactivePlasticityMaterialPoint::InitState()
{
    FEPlasticFlowCurveMaterialPoint& fp = *ExtractData<FEPlasticFlowCurveMaterialPoint>();
    size_t n = fp.m_Ky.size();
    // intialize data
    m_Fusi.assign(n, mat3d(1,0,0,
                           0,1,0,
                           0,0,1));
    m_Fvsi.assign(n, mat3d(1,0,0,
                           0,1,0,
                           0,0,1));
    m_Fp = mat3dd(1);
    m_Ku.assign(n, 0);
    m_Kv.assign(n, 0);
    m_w.assign(n,0);
    m_gp.assign(n, 0);
    m_gpp.assign(n, 0);
    m_gc.assign(n, 0);
    m_byld.assign(n,false);
    m_Rhat = 0;
}

//-----------------------------------------------------------------------------
void FEReactivePlasticityMaterialPoint::Init()
{
    FEPlasticFlowCurveMaterialPoint& fp = *ExtractData<FEPlasticFlowCurveMaterialPoint>();

    if (fp.m_binit) {
        InitState();

        // don't forget to initialize the base class
        FEMaterialPointData::Init();

        // The flow curve thresholds and mass fractions were built from the parameter values
        // at the time of the first evaluation. Since this is a (re)initialization (e.g., a
        // model reset in an optimization, where the parameters may have changed), rebuild
        // them at the next constitutive evaluation.
        fp.m_binit = false;
    }
}

//-----------------------------------------------------------------------------
void FEReactivePlasticityMaterialPoint::InitPlasticity()
{
    FEPlasticFlowCurveMaterialPoint& fp = *ExtractData<FEPlasticFlowCurveMaterialPoint>();
    if (fp.m_binit == false) return;
    
    // initializing the chain of material point data reinitializes the elastic point, but this is
    // called in the middle of an evaluation, after the kinematics of the point were assigned
    FEElasticMaterialPoint& pe = *ExtractData<FEElasticMaterialPoint>();
    const mat3d F = pe.m_F;
    const double J = pe.m_J;
    const mat3d L = pe.m_L;
    const vec3d v = pe.m_v;
    const vec3d a = pe.m_a;
    const mat3ds s = pe.m_s;
    const double Wt = pe.m_Wt;
    const double Wp = pe.m_Wp;
    const double p = pe.m_p;
    
    InitState();
    FEMaterialPointData::Init();
    fp.m_binit = true;
    
    pe.m_F = F;
    pe.m_J = J;
    pe.m_L = L;
    pe.m_v = v;
    pe.m_a = a;
    pe.m_s = s;
    pe.m_Wt = Wt;
    pe.m_Wp = Wp;
    pe.m_p = p;
}

//-----------------------------------------------------------------------------
FEReactivePlasticityMaterialPoint::TrialState FEReactivePlasticityMaterialPoint::SaveTrialState() const
{
    TrialState s;
    s.Fvsi = m_Fvsi;
    s.Kv = m_Kv;
    s.w = m_w;
    s.gp = m_gp;
    s.Rhat = m_Rhat;
    return s;
}

//-----------------------------------------------------------------------------
void FEReactivePlasticityMaterialPoint::RestoreTrialState(const TrialState& s)
{
    m_Fvsi = s.Fvsi;
    m_Kv = s.Kv;
    m_w = s.w;
    m_gp = s.gp;
    m_Rhat = s.Rhat;
}

//-----------------------------------------------------------------------------
void FEReactivePlasticityMaterialPoint::Update(const FETimeInfo& timeInfo)
{
    FEElasticMaterialPoint& pt = *m_pNext->ExtractData<FEElasticMaterialPoint>();
    for (int i=0; i<m_Fusi.size(); ++i) {
        m_Fusi[i] = m_Fvsi[i];
        m_Ku[i] = m_Kv[i];
        m_gc[i] += fabs(m_gp[i] - m_gpp[i]);
        m_gpp[i] = m_gp[i];
        if (m_w[i] > 0) m_byld[i] = true;
    }
    m_Fp = pt.m_F;
    
    // don't forget to update the base class
	FEMaterialPointData::Update(timeInfo);
}

//-----------------------------------------------------------------------------
void FEReactivePlasticityMaterialPoint::Serialize(DumpStream& ar)
{
	FEMaterialPointData::Serialize(ar);

    if (ar.IsSaving())
    {
        ar << m_Rhat << m_Fp;
        ar << m_w << m_Fusi << m_Fvsi << m_Ku << m_Kv << m_gp << m_gpp << m_gc;
        ar << m_byld;
    }
    else
    {
        ar >> m_Rhat >> m_Fp;
        ar >> m_w >> m_Fusi >> m_Fvsi >> m_Ku >> m_Kv >> m_gp >> m_gpp >> m_gc;
        ar >> m_byld;
    }
}

//-----------------------------------------------------------------------------
//! Evaluate net mass fraction of yielded bonds
double FEReactivePlasticityMaterialPoint::YieldedBonds() const
{
    double w = 0;
    for (int i=0; i<m_w.size(); ++i) w += m_w[i];
    return w;
}

