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
#include "FERigidSphericalJoint.h"
#include "FERigidBody.h"
#include "FECore/log.h"
#include <FECore/FELinearSystem.h>

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FERigidSphericalJoint, FERigidConnector);
	ADD_PARAMETER(m_laugon, "laugon")->setLongName("Enforcement method")->setEnums("PENALTY\0AUGLAG\0LAGMULT\0");
	ADD_PARAMETER(m_atol, "tolerance"     );
	ADD_PARAMETER(m_gtol, "gaptol"        );
	ADD_PARAMETER(m_qtol, "angtol"        );
	ADD_PARAMETER(m_eps , "force_penalty" );
	ADD_PARAMETER(m_ups , "moment_penalty");
	ADD_PARAMETER(m_q0  , "joint_origin"  );
	ADD_PARAMETER(m_naugmin, "minaug"        );
	ADD_PARAMETER(m_naugmax, "maxaug"        );
	ADD_PARAMETER(m_bq     , "prescribed_rotation");
	ADD_PARAMETER(m_qpx    , "rotation_x" );
	ADD_PARAMETER(m_qpy    , "rotation_y" );
	ADD_PARAMETER(m_qpz    , "rotation_z" );
	ADD_PARAMETER(m_Mpx    , "moment_x"   );
	ADD_PARAMETER(m_Mpy    , "moment_y"   );
	ADD_PARAMETER(m_Mpz    , "moment_z"   );
	ADD_PARAMETER(m_bbodyA , "body_a_frame")->setLongName("Prescribe in body A frame");
	ADD_PARAMETER(m_bautopen, "auto_penalty");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
FERigidSphericalJoint::FERigidSphericalJoint(FEModel* pfem) : FERigidConnector(pfem)
{
	m_laugon = FECore::AUGLAG_METHOD; // for backwards compatibility
    m_atol = 0;
    m_gtol = 0;
    m_qtol = 0;
    m_eps = 1.0;
    m_ups = 1.0;
    m_naugmin = 0;
    m_naugmax = 10;
    m_qpx = m_qpy = m_qpz = 0;
    m_Mpx = m_Mpy = m_Mpz = 0;
    m_bq = false;
    m_bbodyA = false;
	m_bautopen = false;
}

//-----------------------------------------------------------------------------
//! Rotation error r, whose minimal rotation vector is the spatial rotation gap.
//! Global frame: the prescribed relative rotation A acts in the global frame,
//!   Qb.Qa^T = A, so that r = Qb.Qa^T.A^T.
//! Body A frame: A is the rotation of B relative to A, expressed in A's frame,
//!   Qa^T.Qb = A, so that r = Qb.A^T.Qa^T. This form is frame-indifferent.
quatd FERigidSphericalJoint::RotationError(double alpha) const
{
	quatd Qa = m_rbA->GetInterpolatedRotation(alpha);
	quatd Qb = m_rbB->GetInterpolatedRotation(alpha);
	quatd a(vec3d(m_qpx, m_qpy, m_qpz));
	quatd r = m_bbodyA ? Qb * (Qa * a).Inverse() : Qb * Qa.Inverse() * a.Inverse();
	r.MakeUnit();
	return r;
}

//-----------------------------------------------------------------------------
//! Prescribed moment, either fixed in the global frame or attached to body A
vec3d FERigidSphericalJoint::PrescribedMoment(double alpha) const
{
	vec3d M0(m_Mpx, m_Mpy, m_Mpz);
	return m_bbodyA ? MultiplierToSpatial(M0, alpha) : M0;
}

//-----------------------------------------------------------------------------
//! initial position
vec3d FERigidSphericalJoint::InitialPosition() const
{
    return m_q0;
}

//-----------------------------------------------------------------------------
//! current position
vec3d FERigidSphericalJoint::Position() const
{
    FERigidBody& RBa = *m_rbA;
    vec3d qa = m_qa0;
    RBa.GetRotation().RotateVector(qa);
    return RBa.m_rt + qa;
}

//-----------------------------------------------------------------------------
//! TODO: This function is called twice: once in the Init and once in the Solve
//!       phase. Is that necessary?
bool FERigidSphericalJoint::Init()
{
    if (m_bq && ((m_Mpx != 0) || (m_Mpy != 0) || (m_Mpz != 0))) {
        feLogError("Rotation and moment cannot be prescribed simultaneously in rigid connector %d (spherical joint)\n", m_nID);
        return false;
    }
    
    // reset force
    m_F = vec3d(0,0,0); m_L = vec3d(0,0,0); m_Fp = vec3d(0,0,0);
    m_M = vec3d(0,0,0); m_U = vec3d(0,0,0);
    
	// base class first
	if (FERigidConnector::Init() == false) return false;

    m_qa0 = m_q0 - m_rbA->m_r0;
    m_qb0 = m_q0 - m_rbB->m_r0;
    
    m_e0[0] = vec3d(1,0,0); m_e0[1] = vec3d(0,1,0); m_e0[2] = vec3d(0,0,1);
    
    m_ea0[0] = m_e0[0]; m_ea0[1] = m_e0[1]; m_ea0[2] = m_e0[2];
    m_eb0[0] = m_e0[0]; m_eb0[1] = m_e0[1]; m_eb0[2] = m_e0[2];
    
    return true;
}

//-----------------------------------------------------------------------------
void FERigidSphericalJoint::Serialize(DumpStream& ar)
{
	FERigidConnector::Serialize(ar);
    ar & m_qa0 & m_qb0;
    ar & m_L & m_U;
    ar & m_Fp;
	ar & m_e0;
	ar & m_ea0;
	ar & m_eb0;
}

//-----------------------------------------------------------------------------
//! \todo Why is this class not using the FESolver for assembly?
void FERigidSphericalJoint::LoadVector(FEGlobalVector& R, const FETimeInfo& tp)
{
    vector<double> fa(6);
    vector<double> fb(6);
    
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

	double alpha = tp.alphaf;
    
    // body A
    vec3d ra = RBa.m_rt*alpha + RBa.m_rp*(1-alpha);
	vec3d zat = m_qa0; RBa.GetRotation().RotateVector(zat);
    vec3d zap = m_qa0; RBa.m_qp.RotateVector(zap);
    vec3d za = zat*alpha + zap*(1-alpha);
    
    // body b
    vec3d rb = RBb.m_rt*alpha + RBb.m_rp*(1-alpha);
	vec3d zbt = m_qb0; RBb.GetRotation().RotateVector(zbt);
    vec3d zbp = m_qb0; RBb.m_qp.RotateVector(zbp);
    vec3d zb = zbt*alpha + zbp*(1-alpha);

	if (m_laugon != FECore::LAGMULT_METHOD)
	{
		vec3d c = rb + zb - ra - za;
		m_F = MultiplierToSpatial(m_L, alpha) + c*m_eps;

		if (m_bq) {
			vec3d ksi = RotationError(alpha).GetMinimalRotationVector();
			m_M = MultiplierToSpatial(m_U, alpha) + ksi*m_ups;
		}
		else m_M = PrescribedMoment(alpha);

		fa[0] = m_F.x;
		fa[1] = m_F.y;
		fa[2] = m_F.z;

		fa[3] = za.y * m_F.z - za.z * m_F.y + m_M.x;
		fa[4] = za.z * m_F.x - za.x * m_F.z + m_M.y;
		fa[5] = za.x * m_F.y - za.y * m_F.x + m_M.z;

		fb[0] = -m_F.x;
		fb[1] = -m_F.y;
		fb[2] = -m_F.z;

		fb[3] = -zb.y * m_F.z + zb.z * m_F.y - m_M.x;
		fb[4] = -zb.z * m_F.x + zb.x * m_F.z - m_M.y;
		fb[5] = -zb.x * m_F.y + zb.y * m_F.x - m_M.z;

		for (int i = 0; i < 6; ++i) if (RBa.m_LM[i] >= 0) R[RBa.m_LM[i]] += fa[i];
		for (int i = 0; i < 6; ++i) if (RBb.m_LM[i] >= 0) R[RBb.m_LM[i]] += fb[i];
	}
	else
	{
		vec3d Ma = (za ^ m_F);
		vec3d Mb = (zb ^ m_F);

		fa[0] = -m_F.x;
		fa[1] = -m_F.y;
		fa[2] = -m_F.z;
		fa[3] = -Ma.x;
		fa[4] = -Ma.y;
		fa[5] = -Ma.z;

		fb[0] = m_F.x;
		fb[1] = m_F.y;
		fb[2] = m_F.z;
		fb[3] = Mb.x;
		fb[4] = Mb.y;
		fb[5] = Mb.z;

		for (int i = 0; i < 6; ++i) if (RBa.m_LM[i] >= 0) R[RBa.m_LM[i]] += fa[i];
		for (int i = 0; i < 6; ++i) if (RBb.m_LM[i] >= 0) R[RBb.m_LM[i]] += fb[i];

		// translational constraint
		vec3d c = rb + zb - ra - za;
		R[m_LM[0]] += c.x;
		R[m_LM[1]] += c.y;
		R[m_LM[2]] += c.z;
	}
    
    RBa.m_Fr -= vec3d(fa[0],fa[1],fa[2]);
    RBa.m_Mr -= vec3d(fa[3],fa[4],fa[5]);
    RBb.m_Fr -= vec3d(fb[0],fb[1],fb[2]);
    RBb.m_Mr -= vec3d(fb[3],fb[4],fb[5]);
}

//-----------------------------------------------------------------------------
//! \todo Why is this class not using the FESolver for assembly?
void FERigidSphericalJoint::StiffnessMatrix(FELinearSystem& LS, const FETimeInfo& tp)
{
	double alpha = tp.alphaf;
    
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

    // body A
	quatd Qat = RBa.GetRotation();
	quatd Qap = RBa.m_qp;
	vec3d rat = RBa.m_rt;
	vec3d rap = RBa.m_rp;
	vec3d ra = rat*alpha + rap*(1-alpha);
	vec3d zat = Qat * m_qa0;
	vec3d zap = Qap * m_qa0;
	vec3d za = zat*alpha + zap*(1-alpha);
    mat3d zahat; zahat.skew(za);
    mat3d zathat; zathat.skew(zat);
    
    // body b
	quatd Qbt = RBb.GetRotation();
	quatd Qbp = RBb.m_qp;
	vec3d rbt = RBb.m_rt;
	vec3d rbp = RBb.m_rp;
    vec3d rb = rbt*alpha + rbp*(1-alpha);
	vec3d zbt = Qbt * m_qb0;
	vec3d zbp = Qbp * m_qb0;
	vec3d zb = zbt*alpha + zbp*(1-alpha);
    mat3d zbhat; zbhat.skew(zb);
    mat3d zbthat; zbthat.skew(zbt);

	if (m_laugon != FECore::LAGMULT_METHOD)
	{
		vec3d c = rb + zb - ra - za;
		m_F = MultiplierToSpatial(m_L, alpha) + c*m_eps;
		mat3dd I(1);

		quatd r, a(vec3d(m_qpx, m_qpy, m_qpz));
		if (m_bq) {
			r = RotationError(alpha);
			vec3d ksi = r.GetMinimalRotationVector();
			m_M = MultiplierToSpatial(m_U, alpha) + ksi*m_ups;
		}
		else m_M = PrescribedMoment(alpha);

		mat3d Wba(0, 0, 0, 0, 0, 0, 0, 0, 0), Wab(0, 0, 0, 0, 0, 0, 0, 0, 0);
		if (m_bq) {
			quatd qa = RBa.GetRotation() * RBa.GetInterpolatedRotation(alpha).Inverse();
			quatd qb = RBb.GetRotation() * RBb.GetInterpolatedRotation(alpha).Inverse();
			qa.MakeUnit();
			qb.MakeUnit();
			mat3d Qa = qa.RotationMatrix();
			mat3d Qb = qb.RotationMatrix();
			mat3d A = a.RotationMatrix();
			mat3d R = r.RotationMatrix();
			mat3dd I(1);
			// Global frame: xi is the rotation vector of R = Q.A^T, with A fixed in space,
			// so that D[xi] = Gb.Dtheta_b - Q.Ga.Dtheta_a, where Q = R.A.
			// Body A frame: R = Qb.A^T.Qa^T, so that D[xi] = Gb.Dtheta_b - R.Ga.Dtheta_a.
			Wba = (m_bbodyA ? R : R * A) * (I * Qa.trace() - Qa) * (-0.5);
			Wab = (I * Qb.trace() - Qb) * (-0.5);
		}

		mat3d Fhat; Fhat.skew(m_F);

		FEElementMatrix ke(12, 12);
		ke.zero();

		// row 1
		ke.set(0, 0, I * (alpha * m_eps));
		ke.set(0, 3, zathat * (-m_eps * alpha));
		ke.set(0, 6, I * (-alpha * m_eps));
		ke.set(0, 9, zbthat * (alpha * m_eps));

		// row 2
		ke.set(3, 0, zahat * (alpha * m_eps));
		ke.set(3, 3, (zahat * zathat * m_eps + Fhat * zathat + Wba * m_ups) * (-alpha));
		ke.set(3, 6, zahat * (-alpha * m_eps));
		ke.set(3, 9, (zahat * zbthat * m_eps + Wab * m_ups) * alpha);

		// row 3
		ke.set(6, 0, I * (-alpha * m_eps));
		ke.set(6, 3, zathat * (m_eps * alpha));
		ke.set(6, 6, I * (alpha * m_eps));
		ke.set(6, 9, zbthat * (-alpha * m_eps));

		// row 4
		ke.set(9, 0, zbhat * (-alpha * m_eps));
		ke.set(9, 3, (zbhat * zathat * m_eps + Wba * m_ups) * alpha);
		ke.set(9, 6, zbhat * (alpha * m_eps));
		ke.set(9, 9, (zbhat * zbthat * m_eps - Fhat * zbthat + Wab * m_ups) * (-alpha));

		vector<int> LM(12);
		for (int j = 0; j < 6; ++j)
		{
			LM[j    ] = RBa.m_LM[j];
			LM[j + 6] = RBb.m_LM[j];
		}
		ke.SetIndices(LM);
		LS.Assemble(ke);

		// convected augmented Lagrangian multipliers
		MultiplierStiffness(LS, m_L, m_U, za, zb, alpha);

		// a prescribed moment attached to body A rotates with it, like the convected multiplier
		if (!m_bq && m_bbodyA) MultiplierStiffness(LS, vec3d(0, 0, 0), vec3d(m_Mpx, m_Mpy, m_Mpz), za, zb, alpha);
	}
	else
	{
		FEElementMatrix ke; ke.resize(15, 15);
		ke.zero();

		mat3dd I(1.0);

		// translation constraint
		mat3da Fhat(m_F);
		ke.sub( 3,  3, -Fhat*zahat);
		ke.sub( 9,  9,  Fhat*zbhat);
		ke.sub( 0, 12,     -I);
		ke.sub( 3, 12, -zahat);
		ke.sub( 6, 12,      I);
		ke.sub( 9, 12,  zbhat);
		ke.sub(12,  0,     -I);
		ke.sub(12,  3,  zahat);
		ke.sub(12,  6,      I);
		ke.sub(12,  9, -zbhat);

		vector<int> LM;
		UnpackLM(LM);
		ke.SetIndices(LM);
		LS.Assemble(ke);
	}
}

//-----------------------------------------------------------------------------
bool FERigidSphericalJoint::Augment(int naug, const FETimeInfo& tp)
{
	if (m_laugon != FECore::AUGLAG_METHOD) return true;

    vec3d ra, rb, qa, qb, c, ksi, Lm;
    vec3d za, zb;
    double normF0, normF1;
    vec3d Um;
    double normM0, normM1;
    bool bconv = true;
    
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

	double alpha = tp.alphaf;
    
    ra = RBa.m_rt*alpha + RBa.m_rp*(1-alpha);
    rb = RBb.m_rt*alpha + RBb.m_rp*(1-alpha);
    
	vec3d zat = m_qa0; RBa.GetRotation().RotateVector(zat);
    vec3d zap = m_qa0; RBa.m_qp.RotateVector(zap);
    za = zat*alpha + zap*(1-alpha);
    
	vec3d zbt = m_qb0; RBb.GetRotation().RotateVector(zbt);
    vec3d zbp = m_qb0; RBb.m_qp.RotateVector(zbp);
    zb = zbt*alpha + zbp*(1-alpha);
    
    c = rb + zb - ra - za;
    
    normF0 = MultiplierToSpatial(m_L, alpha).norm();

    // calculate trial multiplier
    Lm = MultiplierToSpatial(m_L, alpha) + c*m_eps;
    
    normF1 = sqrt(Lm*Lm);
    
    // check convergence of constraints
	feLog("\n=== rigid connector #%d (%s):\n", m_nID, GetName().c_str());
	feLog("                  CURRENT        REQUIRED\n");
    double pctn = 0;
    double gap = c.norm();
    double qap = 0;
    if (fabs(normF1) > 1e-10) pctn = fabs((normF1 - normF0)/normF1);
    if (m_atol) feLog("    force : %15le %15le\n", pctn, m_atol);
    else        feLog("    force : %15le        ***\n", pctn);
    if (m_gtol) feLog("    gap   : %15le %15le\n", gap, m_gtol);
    else        feLog("    gap   : %15le        ***\n", gap);
    if (m_atol && (pctn >= m_atol)) bconv = false;
    if (m_gtol && (gap >= m_gtol)) bconv = false;

    if (m_bq) {
        ksi = RotationError(alpha).GetMinimalRotationVector();
        qap = ksi.norm();
        normM0 = MultiplierToSpatial(m_U, alpha).norm();
        
        // calculate trial multiplier
        Um = MultiplierToSpatial(m_U, alpha) + ksi*m_ups;
        
        normM1 = sqrt(Um*Um);
        
        double qctn = 0;
        if (fabs(normM1) > 1e-10) qctn = fabs((normM1 - normM0)/normM1);
        if (m_atol) feLog("    moment: %15le %15le\n", qctn, m_atol);
        else        feLog("    moment: %15le        ***\n", qctn);
        if (m_qtol) feLog("    angle : %15le %15le\n", qap, m_qtol);
        else        feLog("    angle : %15le        ***\n", qap);
        if (m_atol && (qctn >= m_atol)) bconv = false;
        if (m_qtol && (qap >= m_qtol)) bconv = false;
    }
    
    if (naug < m_naugmin ) bconv = false;
    if (naug >= m_naugmax) bconv = true;
    
    if (!bconv)
    {
        // update multipliers
        m_L = MultiplierToBodyA(Lm, alpha);
        m_U = MultiplierToBodyA(Um, alpha);
    }
    
    // auto-penalty update (works only with gaptol and angtol)
	if (m_bautopen)
	{
		if (m_gtol && (gap > m_gtol)) {
			m_eps = fmax(gap / m_gtol, 100)*m_eps;
			feLog("    force_penalty :         %15le\n", m_eps);
		}
		if (m_qtol && (qap > m_qtol)) {
			m_ups = fmax(qap / m_qtol, 100)*m_ups;
			feLog("    moment_penalty :        %15le\n", m_ups);
		}
	}

    return bconv;
}

//-----------------------------------------------------------------------------
void FERigidSphericalJoint::Update()
{
	if (m_laugon == FECore::LAGMULT_METHOD) return;

    vec3d ra, rb;
    vec3d za, zb;

	const FETimeInfo& tp = GetTimeInfo();
	double alpha = tp.alphaf;
    
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

    ra = RBa.m_rt*alpha + RBa.m_rp*(1-alpha);
    rb = RBb.m_rt*alpha + RBb.m_rp*(1-alpha);
    
	vec3d zat = m_qa0; RBa.GetRotation().RotateVector(zat);
    vec3d zap = m_qa0; RBa.m_qp.RotateVector(zap);
    za = zat*alpha + zap*(1-alpha);
    
	vec3d zbt = m_qb0; RBb.GetRotation().RotateVector(zbt);
    vec3d zbp = m_qb0; RBb.m_qp.RotateVector(zbp);
    zb = zbt*alpha + zbp*(1-alpha);
    
    vec3d c = rb + zb - ra - za;
    m_F = MultiplierToSpatial(m_L, alpha) + c*m_eps;
    
    if (m_bq) {
        vec3d ksi = RotationError(alpha).GetMinimalRotationVector();
        m_M = MultiplierToSpatial(m_U, alpha) + ksi*m_ups;
    }
    else m_M = PrescribedMoment(alpha);
    
}

//-----------------------------------------------------------------------------
void FERigidSphericalJoint::Reset()
{
    m_F = vec3d(0,0,0);
    m_L = vec3d(0,0,0);
    m_M = vec3d(0,0,0);
    m_U = vec3d(0,0,0);
    
	FERigidBody& RBa = *m_rbA;
	FERigidBody& RBb = *m_rbB;

    m_qa0 = m_q0 - RBa.m_r0;
    m_qb0 = m_q0 - RBb.m_r0;
}

//-----------------------------------------------------------------------------
vec3d FERigidSphericalJoint::RelativeTranslation(const bool global)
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
    
    if (global) return x;

    // evaluate local basis for body A
    vec3d ea[3];
    ea[0] = m_ea0[0]; RBa.GetRotation().RotateVector(ea[0]);
    ea[1] = m_ea0[1]; RBa.GetRotation().RotateVector(ea[1]);
    ea[2] = m_ea0[2]; RBa.GetRotation().RotateVector(ea[2]);

    // project relative translation onto local basis
    vec3d y(x*ea[0], x*ea[1], x*ea[2]);
    
    return y;
}

//-----------------------------------------------------------------------------
vec3d FERigidSphericalJoint::RelativeRotation(const bool global)
{
    FERigidBody& RBa = *m_rbA;
    FERigidBody& RBb = *m_rbB;
    
    // get relative rotation
    quatd Q = RBb.GetRotation()*RBa.GetRotation().Inverse(); Q.MakeUnit();
    
    // relative rotation vector
    vec3d q = Q.GetRotationVector();
    
    if (global) return q;
    
    // evaluate local basis for body A
    vec3d ea[3];
    ea[0] = m_ea0[0]; RBa.GetRotation().RotateVector(ea[0]);
    ea[1] = m_ea0[1]; RBa.GetRotation().RotateVector(ea[1]);
    ea[2] = m_ea0[2]; RBa.GetRotation().RotateVector(ea[2]);

    // project relative rotation onto local basis
    vec3d y(q*ea[0], q*ea[1], q*ea[2]);
    
    return y;
}

// allocate equations
int FERigidSphericalJoint::InitEquations(int neq)
{
	if (m_laugon == FECore::LAGMULT_METHOD)
	{
		const int LMeq = 3;
		m_LM.resize(LMeq, -1);
		for (int i = 0; i < LMeq; ++i) m_LM[i] = neq + i;
		return LMeq;
	}
	else return 0;
}

// Build the matrix profile
void FERigidSphericalJoint::BuildMatrixProfile(FEGlobalMatrix& M)
{
	vector<int> lm;
	UnpackLM(lm);

	// add it to the pile
	M.build_add(lm);
}

void FERigidSphericalJoint::UnpackLM(vector<int>& lm)
{
	// add the dofs of rigid body A
	lm.resize(12 + m_LM.size());
	lm[0] = m_rbA->m_LM[0];
	lm[1] = m_rbA->m_LM[1];
	lm[2] = m_rbA->m_LM[2];
	lm[3] = m_rbA->m_LM[3];
	lm[4] = m_rbA->m_LM[4];
	lm[5] = m_rbA->m_LM[5];

	// add the dofs of rigid body B
	lm[6] = m_rbB->m_LM[0];
	lm[7] = m_rbB->m_LM[1];
	lm[8] = m_rbB->m_LM[2];
	lm[9] = m_rbB->m_LM[3];
	lm[10] = m_rbB->m_LM[4];
	lm[11] = m_rbB->m_LM[5];

	// add the LM equations
	if (m_laugon == FECore::LAGMULT_METHOD)
	{
		for (int i = 0; i < m_LM.size(); ++i) lm[12 + i] = m_LM[i];
	}
}

void FERigidSphericalJoint::PrepStep()
{
	m_Fp = m_F;
}

void FERigidSphericalJoint::Update(const std::vector<double>& Ui, const std::vector<double>& ui)
{
	if (m_laugon == FECore::LAGMULT_METHOD)
	{
		m_F.x = m_Fp.x + Ui[m_LM[0]] + ui[m_LM[0]];
		m_F.y = m_Fp.y + Ui[m_LM[1]] + ui[m_LM[1]];
		m_F.z = m_Fp.z + Ui[m_LM[2]] + ui[m_LM[2]];
	}
}

void FERigidSphericalJoint::UpdateIncrements(std::vector<double>& Ui, const std::vector<double>& ui)
{
	if (m_laugon == FECore::LAGMULT_METHOD)
	{
		Ui[m_LM[0]] += ui[m_LM[0]];
		Ui[m_LM[1]] += ui[m_LM[1]];
		Ui[m_LM[2]] += ui[m_LM[2]];
	}
}
