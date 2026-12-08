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
#include "mat3d.h"
#include "quatd.h"
#include <math.h>

//-----------------------------------------------------------------------------
// Incrementally objective kinematics for the generalized-alpha method.
//
// The generalized-alpha method evaluates the balance equations at the
// intermediate time t_{n+af}. Interpolating the deformation gradient linearly,
// F_{n+af} = af*F_{n+1} + (1-af)*F_n, is not incrementally objective: for a
// rigid-body rotation increment, F_{n+af} is not a rotation, which produces a
// spurious strain of order af*(1-af)*dtheta^2 and a spurious contraction of the
// intermediate configuration. Similarly, the velocity gradient
// L = (F_{n+1} - F_n)/dt . F_{n+af}^{-1} has a non-zero symmetric part (a
// spurious rate of deformation, proportional to (af - 1/2)*dtheta/dt) under
// rigid-body rotation, unless af = 1/2.
//
// This file provides objective alternatives:
// - FEObjectiveInterpolation interpolates the right stretch tensor linearly and
//   the rotation along the geodesic (constant angular velocity), so that a
//   rigid-body increment produces no strain at the intermediate time. It also
//   provides the derivative of the interpolated deformation gradient with
//   respect to F_{n+1}, needed for a consistent tangent.
// - FEMidpointVelocityGradient evaluates L on the midpoint configuration
//   (Hughes and Winget, 1980), whose symmetric part vanishes exactly for a
//   rigid-body increment of any size; this is also the second-order accurate
//   approximation of the velocity gradient over the time step.
//-----------------------------------------------------------------------------

//! axial vector of the skew part of A, i.e. of (A - A^T), such that (A - A^T).b = axial x b
inline vec3d FEAxialVector(const mat3d& A)
{
	return vec3d(A(2,1) - A(1,2), A(0,2) - A(2,0), A(1,0) - A(0,1));
}

//! skew tensor [a]x such that [a]x.b = a x b
inline mat3d FESkew(const vec3d& a)
{
	return mat3d(0.0, -a.z, a.y,
		         a.z, 0.0, -a.x,
		        -a.y, a.x, 0.0);
}

//! rotation tensor from a rotation vector (Rodrigues formula)
inline mat3d FERotationFromVector(const vec3d& phi)
{
	double th = phi.norm();
	if (th < 1e-14) return mat3d(mat3dd(1.0)) + FESkew(phi);
	mat3d K = FESkew(phi / th);
	return mat3d(mat3dd(1.0)) + K*sin(th) + (K*K)*(1.0 - cos(th));
}

//! rotation vector of a rotation tensor (principal value, angle in [0, pi])
inline vec3d FERotationVector(const mat3d& R)
{
	quatd q(R);
	double w = q.w;
	vec3d v(q.x, q.y, q.z);
	if (w < 0) { w = -w; v = -v; }
	double s = v.norm();
	if (s < 1e-14) return v*2.0;
	double th = 2.0*atan2(s, w);
	return v*(th / s);
}

//! right Jacobian of SO(3): exp(phi)^T . d(exp(phi)) = [Jr(phi).dphi]x
inline mat3d FERightJacobianSO3(const vec3d& phi)
{
	double th = phi.norm();
	mat3d K = FESkew(phi);
	mat3d I(mat3dd(1.0));
	if (th < 1e-6) return I - K*0.5 + (K*K)*(1.0/6.0);
	return I - K*((1.0 - cos(th))/(th*th)) + (K*K)*((th - sin(th))/(th*th*th));
}

//! inverse of the right Jacobian of SO(3)
inline mat3d FEInvRightJacobianSO3(const vec3d& phi)
{
	double th = phi.norm();
	mat3d K = FESkew(phi);
	mat3d I(mat3dd(1.0));
	if (th < 1e-6) return I + K*0.5 + (K*K)*(1.0/12.0);
	return I + K*0.5 + (K*K)*(1.0/(th*th) - (1.0 + cos(th))/(2.0*th*sin(th)));
}

//-----------------------------------------------------------------------------
//! Objective interpolation of the deformation gradient at t_{n+a}:
//!     F_a = R_a.U_a,   U_a = a*U_{n+1} + (1-a)*U_n,   R_a = R_n.exp(a*log(R_n^T.R_{n+1})),
//! where F = R.U is the right polar decomposition. For a = 1, F_a = F_{n+1}.
class FEObjectiveInterpolation
{
public:
	FEObjectiveInterpolation() : m_a(1.0) {}

	//! initialize from the deformation gradients at t_n (Fp) and t_{n+1} (Ft)
	void Init(const mat3d& Fp, const mat3d& Ft, double a)
	{
		m_a = a;
		if (a == 1.0) { m_Fa = Ft; return; }

		mat3d Rp; mat3ds Up;
		Fp.right_polar(Rp, Up);
		Ft.right_polar(m_Rt, m_Ut);
		vec3d phi = FERotationVector(Rp.transpose()*m_Rt);
		m_Ra = Rp*FERotationFromVector(phi*a);
		m_Ua = m_Ut*a + Up*(1.0 - a);
		m_Fa = m_Ra*mat3d(m_Ua);

		// quantities needed for the derivative
		m_Mi = (mat3d(mat3dd(m_Ut.tr())) - mat3d(m_Ut)).inverse();
		m_T = FERightJacobianSO3(phi*a)*FEInvRightJacobianSO3(phi)*a;
	}

	//! the interpolated deformation gradient
	const mat3d& F() const { return m_Fa; }

	//! interpolation factor
	double alpha() const { return m_a; }

	//! derivative of F_a in the direction dFt of F_{n+1}
	mat3d dF(const mat3d& dFt) const
	{
		if (m_a == 1.0) return dFt;

		// derivative of the polar decomposition of F_{n+1}:
		// dR = R.[w]x, dU = R^T.dF - [w]x.U, (tr(U) I - U).w = axial(R^T.dF - dF^T.R)
		mat3d A = m_Rt.transpose()*dFt;
		vec3d w = m_Mi*FEAxialVector(A);
		mat3d dU = A - FESkew(w)*mat3d(m_Ut);

		// derivative of R_a = R_n.exp(a*phi): R_a^T.dR_a = [a Jr(a phi).Jr(phi)^-1.w]x
		vec3d wa = m_T*w;
		return m_Ra*(FESkew(wa)*mat3d(m_Ua) + dU*m_a);
	}

private:
	double	m_a;
	mat3d	m_Fa;
	mat3d	m_Rt, m_Ra;
	mat3ds	m_Ut, m_Ua;
	mat3d	m_Mi;	// (tr(U_{n+1}) I - U_{n+1})^-1
	mat3d	m_T;	// a*Jr(a phi).Jr(phi)^-1
};

//! Objective interpolation of the deformation gradient (see FEObjectiveInterpolation)
inline mat3d FEObjectiveInterpolateF(const mat3d& Fp, const mat3d& Ft, double a)
{
	FEObjectiveInterpolation oi;
	oi.Init(Fp, Ft, a);
	return oi.F();
}

//! Velocity gradient over the time step, evaluated on the midpoint configuration:
//! L = (F_{n+1} - F_n)/dt . F_{n+1/2}^{-1}, F_{n+1/2} = (F_{n+1} + F_n)/2.
inline mat3d FEMidpointVelocityGradient(const mat3d& Fp, const mat3d& Ft, double dt)
{
	mat3d Fm = (Ft + Fp)*0.5;
	return (Ft - Fp)*Fm.inverse()*(1.0 / dt);
}

//! Derivative of the midpoint velocity gradient in the direction dFt of F_{n+1}:
//! dL = (I/dt - L/2).dFt.F_{n+1/2}^{-1}
inline mat3d FEMidpointVelocityGradientDerivative(const mat3d& Fp, const mat3d& Ft, double dt, const mat3d& dFt)
{
	mat3d Fmi = ((Ft + Fp)*0.5).inverse();
	mat3d L = (Ft - Fp)*Fmi*(1.0 / dt);
	return (mat3d(mat3dd(1.0/dt)) - L*0.5)*dFt*Fmi;
}

//-----------------------------------------------------------------------------
//! Total change of a Cauchy stress s under a perturbation A = dF_a.F_a^-1 of the
//! intermediate configuration, given cA = c:sym(A) with c the spatial (Truesdell) tangent:
//!     ds = c:sym(A) + A.s + s.A^T - tr(A) s
inline mat3ds FEConvectedStressChange(const mat3ds& s, const mat3d& A, const mat3ds& cA)
{
	mat3d S(s);
	return cA + (A*S + S*A.transpose()).sym() - s*A.trace();
}

//! Variation of the integrand s.grad(N) dv of the internal force, per unit dv, given the
//! total change ds of the stress and the stress s itself (grad N and dv change with A):
//!     d(s.gradN dv) = [ ds - s.A^T + tr(A) s ].gradN dv
//! For ds = c:sym(A) + A.s + s.A^T - tr(A) s this is [ c:sym(A) + A.s ].gradN dv.
inline mat3d FEForceIntegrandChange(const mat3ds& ds, const mat3ds& s, const mat3d& A)
{
	return mat3d(ds) - mat3d(s)*A.transpose() + mat3d(s)*A.trace();
}

//-----------------------------------------------------------------------------
//! Linearization of the energy-conserving stress correction used at alpha_f = 1/2.
//!
//! The update adds to the stress s0 evaluated at the intermediate configuration the term
//!     s = s0 + g D,   g = (q - s0:D)/(D:D),   q = (W_{n+1} - W_n)/(dt J_a),
//! with D the rate of deformation of the midpoint velocity gradient, so that s:D = q (the
//! stress power equals the change in strain energy over the step). For a perturbation dF
//! of F_{n+1}, with A = dF_a.F_a^-1 the induced perturbation of the intermediate
//! configuration and ds0 the corresponding change of s0, the change of s is
//!     ds = ds0 - D (ds0:D)/(D:D) + [dq - s0:dD - 2 g D:dD]/(D:D) D + g dD,
//!     dq = Kt:(dF.F_{n+1}^-1)/(dt J_a) - q tr(A),
//! where Kt = J_{n+1} sigma(F_{n+1}) is the Kirchhoff stress of the hyperelastic energy W
//! evaluated at F_{n+1} (so that dW = Kt:(dF.F_{n+1}^-1)).
class FEEnergyConservingStress
{
public:
	FEEnergyConservingStress() : m_active(false), m_dt(1.0), m_Ja(1.0), m_q(0), m_g(0), m_D2(0) {}

	//! Initialize. Fp, Ft: deformation gradients at t_n and t_{n+1}; Ja: det of the intermediate
	//! deformation gradient; Wt, Wp: strain energy density at t_{n+1}, t_n; s0: stress at the
	//! intermediate configuration before correction; Kt: Kirchhoff stress at F_{n+1}.
	//! eps is the threshold on D:D below which the update does not apply the correction.
	void Init(const mat3d& Fp, const mat3d& Ft, double dt, double Ja,
	          double Wt, double Wp, const mat3ds& s0, const mat3ds& Kt, double eps)
	{
		m_Fp = Fp; m_Ft = Ft; m_dt = dt; m_Ja = Ja; m_s0 = s0; m_Kt = Kt;
		m_Fti = Ft.inverse();
		m_D = FEMidpointVelocityGradient(Fp, Ft, dt).sym();
		m_D2 = m_D.dotdot(m_D);
		m_active = (m_D2 > eps);
		m_q = (Wt - Wp)/(dt*Ja);
		m_g = (m_active ? (m_q - s0.dotdot(m_D))/m_D2 : 0.0);
	}

	//! true if the correction is applied (D:D above threshold)
	bool active() const { return m_active; }

	//! the corrected stress
	mat3ds stress() const { return (m_active ? m_s0 + m_D*m_g : m_s0); }

	//! rate of deformation
	const mat3ds& D() const { return m_D; }

	//! response of the corrected stress to a change ds0 of the uncorrected stress alone
	mat3ds respond(const mat3ds& ds0) const
	{
		if (!m_active) return ds0;
		return ds0 - m_D*(ds0.dotdot(m_D)/m_D2);
	}

	//! change of the corrected stress for a perturbation dFt of F_{n+1}.
	//! A = dF_a.F_a^-1 (intermediate configuration), ds0 = total change of the uncorrected
	//! stress s0 at the integration point, including the convective terms
	//! (see FEConvectedStressChange); do not pass c:sym(A) alone.
	mat3ds derivative(const mat3d& dFt, const mat3d& A, const mat3ds& ds0) const
	{
		if (!m_active) return ds0;
		mat3ds dD = FEMidpointVelocityGradientDerivative(m_Fp, m_Ft, m_dt, dFt).sym();
		double dW = m_Kt.dotdot((dFt*m_Fti).sym());
		double dq = dW/(m_dt*m_Ja) - m_q*A.trace();
		double dg = (dq - m_s0.dotdot(dD) - 2.0*m_g*m_D.dotdot(dD))/m_D2;
		return respond(ds0) + m_D*dg + dD*m_g;
	}

private:
	bool	m_active;
	double	m_dt, m_Ja, m_q, m_g, m_D2;
	mat3d	m_Fp, m_Ft, m_Fti;
	mat3ds	m_s0, m_Kt, m_D;
};
