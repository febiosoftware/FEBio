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
#include "FERigidDamper.h"
#include "FERigidBody.h"
#include "FECore/log.h"
#include "FECore/FEAnalysis.h"
#include "FECore/FEMaterial.h"
#include <FECore/FELinearSystem.h>
#include "FERigidDamping.h"

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FERigidDamper, FERigidConnector);
	ADD_PARAMETER(m_c   , "c"          );
	ADD_PARAMETER(m_a0  , "insertion_a");
	ADD_PARAMETER(m_b0  , "insertion_b");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
FERigidDamper::FERigidDamper(FEModel* pfem) : FERigidConnector(pfem)
{
    m_c = 1.0;
}

//-----------------------------------------------------------------------------
//! TODO: This function is called twice: once in the Init and once in the Solve
//!       phase. Is that necessary?
bool FERigidDamper::Init()
{
    // reset force
    m_F = vec3d(0,0,0);
    
	// base class first
	if (FERigidConnector::Init() == false) return false;

    // set spring insertions relative to rigid body center of mass
    m_qa0 = m_a0 - m_rbA->m_r0;
    m_qb0 = m_b0 - m_rbB->m_r0;
    
    m_at = m_a0;
    m_bt = m_b0;
    
    return true;
}

//-----------------------------------------------------------------------------
void FERigidDamper::Serialize(DumpStream& ar)
{
	FERigidConnector::Serialize(ar);
	ar & m_qa0 & m_qb0;
}

//-----------------------------------------------------------------------------
//! \todo Why is this class not using the FESolver for assembly?
//! The damping force is F = c*rate, where rate is the corotational relative
//! velocity of the two insertion points (see FERigidDamping.h). F acts at A and
//! -F at B; the couple g x F on body A (g = x_B - x_A) makes the internal
//! moment vanish and the dissipated power equal to -F.rate.
void FERigidDamper::LoadVector(FEGlobalVector& R, const FETimeInfo& tp)
{
    vector<double> fa(6);
    vector<double> fb(6);
    
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

	FERigidDamping::Eval s = FERigidDamping::Evaluate(RBa, RBb, m_qa0, m_qb0, tp.alphaf, tp.beta, tp.gamma, tp.timeIncrement, false);
	m_F = s.rate*m_c;

	// moment on body a: lever arm of F about body a plus compensating couple g x F
	vec3d Ma = (s.za ^ m_F) + (s.g ^ m_F);
	vec3d Mb = -(s.zb ^ m_F);
    
    fa[0] = m_F.x;
    fa[1] = m_F.y;
    fa[2] = m_F.z;
    
    fa[3] = Ma.x;
    fa[4] = Ma.y;
    fa[5] = Ma.z;
    
    fb[0] = -m_F.x;
    fb[1] = -m_F.y;
    fb[2] = -m_F.z;
    
    fb[3] = Mb.x;
    fb[4] = Mb.y;
    fb[5] = Mb.z;
    
    for (int i=0; i<6; ++i) if (RBa.m_LM[i] >= 0) R[RBa.m_LM[i]] += fa[i];
    for (int i=0; i<6; ++i) if (RBb.m_LM[i] >= 0) R[RBb.m_LM[i]] += fb[i];
    
    RBa.m_Fr -= vec3d(fa[0],fa[1],fa[2]);
    RBa.m_Mr -= vec3d(fa[3],fa[4],fa[5]);
    RBb.m_Fr -= vec3d(fb[0],fb[1],fb[2]);
    RBb.m_Mr -= vec3d(fb[3],fb[4],fb[5]);
}

//-----------------------------------------------------------------------------
//! \todo Why is this class not using the FESolver for assembly?
//! Consistent tangent of LoadVector (K = -dR/du, dofs ordered u_a, theta_a, u_b, theta_b).
void FERigidDamper::StiffnessMatrix(FELinearSystem& LS, const FETimeInfo& tp)
{
	double alpha = tp.alphaf;
    
    vector<int> LM(12);
	FEElementMatrix ke; ke.resize(12, 12);
    ke.zero();
    
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

	FERigidDamping::Eval s = FERigidDamping::Evaluate(RBa, RBb, m_qa0, m_qb0, alpha, tp.beta, tp.gamma, tp.timeIncrement, true);
	m_F = s.rate*m_c;

	// derivative of the damping force
	mat3d J[4];
	for (int i=0; i<4; ++i) J[i] = s.dR[i]*m_c;

	// force, couple and lever-arm terms that follow the force derivative
	FERigidDamping::AddStiffness(ke, s, J, m_F);

	// derivative of the lever arms z_a, z_b in the moments
	mat3da Fhat(m_F);
	ke.add(3, 3, (Fhat*s.zathat)*(-1.0));
	ke.add(9, 9, (Fhat*s.zbthat));

	// derivatives of blended quantities carry one factor alpha
	ke *= alpha;
    
    for (int j=0; j<6; ++j)
    {
        LM[j  ] = RBa.m_LM[j];
        LM[j+6] = RBb.m_LM[j];
    }
    
	ke.SetIndices(LM);
	LS.Assemble(ke);
}

//-----------------------------------------------------------------------------
bool FERigidDamper::Augment(int naug, const FETimeInfo& tp)
{
    return true;
}

//-----------------------------------------------------------------------------
void FERigidDamper::Update()
{
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

    const FETimeInfo& tp = GetTimeInfo();

    vec3d zat = m_qa0; RBa.GetRotation().RotateVector(zat);
    vec3d zbt = m_qb0; RBb.GetRotation().RotateVector(zbt);
    m_at = RBa.m_rt + zat;
    m_bt = RBb.m_rt + zbt;
    
	FERigidDamping::Eval s = FERigidDamping::Evaluate(RBa, RBb, m_qa0, m_qb0, tp.alphaf, tp.beta, tp.gamma, tp.timeIncrement, false);
    m_F = s.rate*m_c;
}

//-----------------------------------------------------------------------------
void FERigidDamper::Reset()
{
    m_F = vec3d(0,0,0);
    
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

    m_qa0 = m_a0 - RBa.m_r0;
    m_qb0 = m_b0 - RBb.m_r0;
}

//-----------------------------------------------------------------------------
vec3d FERigidDamper::RelativeTranslation(const bool global)
{
    FERigidBody& RBa = *m_rbA;
    FERigidBody& RBb = *m_rbB;
    
    // body A
    vec3d ra = RBa.m_rt;
    vec3d za = m_qa0; RBa.GetRotation().RotateVector(za);
    
    // body B
    vec3d rb = RBb.m_rt;
    vec3d zb = m_qb0; RBb.GetRotation().RotateVector(zb);

    // relative translation in global coordinate system
    vec3d x = rb + zb - ra - za;

    return x;
}

//-----------------------------------------------------------------------------
vec3d FERigidDamper::RelativeRotation(const bool global)
{
    FERigidBody& RBa = *m_rbA;
    FERigidBody& RBb = *m_rbB;
    
    // get relative rotation
    quatd Q = RBb.GetRotation()*RBa.GetRotation().Inverse(); Q.MakeUnit();
    
    // relative rotation vector
    vec3d q = Q.GetRotationVector();
    
    return q;
}
