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

#pragma once
#include <FECore/vec3d.h>
#include <FECore/mat3d.h>
#include <FECore/quatd.h>
#include <math.h>

//-----------------------------------------------------------------------------
// Shared kinematics and tangent blocks for the frame-indifferent linear
// damper that acts between two attachment points A (on body a) and B (on
// body b), as used by FERigidDamper and by the force_damping option of the
// revolute and prismatic joints.
//
// With g = x_B - x_A (x = body center + rotated insertion vector), the
// corotational relative velocity at one time level is
//
//     rate = v_B - v_A - w_A x g ,     v_X = v_body + w_body x z_X .
//
// It vanishes at that time level for any common rigid motion of both bodies.
// The complete rate is evaluated at the end (t) and at the start (p) of the
// step and only then blended with the generalized-alpha weight, so that the
// blended rate also vanishes for a common rigid motion even when the spin
// changes during the step (blending w_A and g separately and multiplying
// them does not have this property).
//
// The damping force F = c*rate is applied as +F at A and -F at B. Because the
// attachment points are separated, this pair has the net moment -g x F, so a
// compensating couple g x F is added to body a. The total power is then
// -F.rate (non-positive for c >= 0) at a common evaluation state and the net
// internal moment vanishes.
//
// Degrees of freedom of a body pair are ordered (u_a, theta_a, u_b, theta_b)
// and all derivative blocks below are per unit alpha (the caller multiplies
// the assembled element matrix by alpha). The sign convention of the element
// matrix is K = -dR/du.
namespace FERigidDamping {

struct Eval
{
	vec3d rate;     // blended corotational relative velocity
	vec3d g;        // x_B - x_A at the blended configuration
	vec3d za, zb;   // blended insertion vectors (body a, body b)
	mat3d dR[4];    // d(rate)/d(dof), per unit alpha (only if tangent requested)
	mat3d dg[4];    // d(g)/d(dof), per unit alpha     (only if tangent requested)
	mat3d zathat;   // skew of z_a at end of step
	mat3d zbthat;   // skew of z_b at end of step
};

//-----------------------------------------------------------------------------
// Body must provide m_rt, m_rp, m_vt, m_vp, m_wt, m_wp, m_qp and GetRotation()
template <class Body>
inline Eval Evaluate(Body& RBa, Body& RBb, const vec3d& qa0, const vec3d& qb0,
	double alpha, double beta, double gamma, double dt, bool tangent)
{
	Eval s;

	// end-of-step (t) and start-of-step (p) insertion vectors
	vec3d zat = qa0; RBa.GetRotation().RotateVector(zat);
	vec3d zap = qa0; RBa.m_qp.RotateVector(zap);
	vec3d zbt = qb0; RBb.GetRotation().RotateVector(zbt);
	vec3d zbp = qb0; RBb.m_qp.RotateVector(zbp);

	// attachment point velocities
	vec3d vat = RBa.m_vt + (RBa.m_wt ^ zat);
	vec3d vap = RBa.m_vp + (RBa.m_wp ^ zap);
	vec3d vbt = RBb.m_vt + (RBb.m_wt ^ zbt);
	vec3d vbp = RBb.m_vp + (RBb.m_wp ^ zbp);

	// separation vectors
	vec3d gt = (RBb.m_rt + zbt) - (RBa.m_rt + zat);
	vec3d gp = (RBb.m_rp + zbp) - (RBa.m_rp + zap);

	// complete corotational rate at each time level, then blend
	vec3d ratet = vbt - vat - (RBa.m_wt ^ gt);
	vec3d ratep = vbp - vap - (RBa.m_wp ^ gp);
	s.rate = ratet*alpha + ratep*(1 - alpha);

	s.g  = gt*alpha + gp*(1 - alpha);
	s.za = zat*alpha + zap*(1 - alpha);
	s.zb = zbt*alpha + zbp*(1 - alpha);

	s.zathat = skew(zat);
	s.zbthat = skew(zbt);

	if (tangent)
	{
		mat3dd I(1);
		double Gm = gamma / beta / dt;

		quatd qai = RBa.GetRotation()*RBa.m_qp.Inverse(); qai.MakeUnit();
		vec3d cai = qai.GetVector()*(2 * tan(qai.GetAngle() / 2));
		mat3d Ta = I + skew(cai) / 2 + dyad(cai) / 4;

		quatd qbi = RBb.GetRotation()*RBb.m_qp.Inverse(); qbi.MakeUnit();
		vec3d cbi = qbi.GetVector()*(2 * tan(qbi.GetAngle() / 2));
		mat3d Tb = I + skew(cbi) / 2 + dyad(cbi) / 4;

		mat3d wat = skew(RBa.m_wt);
		mat3d wbt = skew(RBb.m_wt);
		mat3d gthat = skew(gt);

		mat3d A  = mat3d(I*Gm) - wat;
		mat3d Ba = (s.zathat + gthat)*Ta.transpose()*Gm;
		mat3d Bb = s.zbthat*Tb.transpose()*Gm + (wbt - wat)*s.zbthat;

		s.dR[0] = A*(-1.0);
		s.dR[1] = Ba;
		s.dR[2] = A;
		s.dR[3] = Bb*(-1.0);

		s.dg[0] = mat3d(I*(-1.0));
		s.dg[1] = s.zathat;
		s.dg[2] = mat3d(I);
		s.dg[3] = s.zbthat*(-1.0);
	}

	return s;
}

//-----------------------------------------------------------------------------
// Add the stiffness contributions of a damping force Fd (applied as +Fd at A,
// -Fd at B, plus the couple g x Fd on body a) whose derivative with respect to
// the dofs is J[0..3] (per unit alpha). The caller is responsible for the
// terms that arise from differentiating the lever arms z_a, z_b in the
// moments, i.e. -skew(Fd) d(z_a) and +skew(Fd) d(z_b); in the joints those are
// already contained in the total-force terms.
// Rows/cols of ke: [F_a, M_a, F_b, M_b] x [u_a, th_a, u_b, th_b].
template <class Mat>
inline void AddStiffness(Mat& ke, const Eval& s, const mat3d J[4], const vec3d& Fd)
{
	mat3d hhat = skew(s.za + s.g);   // lever from body a center to B (z_a + g)
	mat3d zbhat = skew(s.zb);
	mat3d Fhat = skew(Fd);
	for (int X = 0; X < 4; ++X)
	{
		int col = 3 * X;
		ke.add(0, col, J[X] * (-1.0));
		ke.add(3, col, hhat*J[X] * (-1.0) + Fhat*s.dg[X]);
		ke.add(6, col, J[X]);
		ke.add(9, col, zbhat*J[X]);
	}
}

} // namespace FERigidDamping
