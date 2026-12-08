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
#include <limits>
#include <algorithm>
#include "FEElasticSolidShellDomain.h"
#include "FEElasticMaterial.h"
#include <FECore/log.h>
#include <FECore/FEModel.h>
#include <FECore/FELinearSystem.h>
#include <FECore/FEException.h>
#include <FECore/FEObjectiveKinematics.h>
#include <FECore/matrix.h>
#include "FEBioMech.h"
#include "FEResidualVector.h"

//=================================================================================================
// Helper data structures
//=================================================================================================

// Voigt ordering used throughout (same as the shell domains): 11, 22, 33, 12, 23, 13
static const int VI[6] = { 0, 1, 2, 0, 1, 0 };
static const int VJ[6] = { 0, 1, 2, 1, 2, 2 };

// ANS tying points in the (r,s) plane of the mid-surface (t = 0).
// A, B, C, D are the edge mid-points (E13 at A and C, E23 at B and D),
// E, F, G, H are the corners (E33). Same naming and order as the shell domains.
static const double TYING_R[8] = { 0.0, 1.0, 0.0, -1.0, -1.0, 1.0, 1.0, -1.0 };
static const double TYING_S[8] = { -1.0, 0.0, 1.0, 0.0, -1.0, -1.0, 1.0, 1.0 };

struct FEElasticSolidShellDomain::TyingData
{
	double	E[8];			// covariant strain component at the tying point
	vec3d	h[8][8];		// derivative of that (engineering) strain wrt nodal displacements [point][node]
	double	dN[8][8][3];	// shape function derivatives at the tying point [point][node][r,s,t]
};

struct FEElasticSolidShellDomain::GaussData
{
	double	r, s, t;			// natural coordinates
	double	w;					// reference jacobian times gauss weight
	double	dN[8][3];			// shape function derivatives
	vec3d	h[8][6];			// strain-displacement matrix, covariant Voigt components [node][strain]
	double	SC[6];				// contravariant components of the 2nd PK stress
	double	CC[6][6];			// contravariant components of the material tangent
	double	G[6][NEAS];			// EAS interpolation matrix
	mat3ds	E;					// total (compatible + ANS + EAS) Green-Lagrange strain
};

struct FEElasticSolidShellDomain::ElemEval
{
	TyingData	ty;
	GaussData	gp[8];
};

//-----------------------------------------------------------------------------
// contravariant base vectors and jacobian from covariant base vectors
static inline double ContraBase(const vec3d G[3], vec3d Gc[3])
{
	vec3d c12 = G[1] ^ G[2];
	double J = G[0] * c12;
	Gc[0] = c12 / J;
	Gc[1] = (G[2] ^ G[0]) / J;
	Gc[2] = (G[0] ^ G[1]) / J;
	return J;
}

//-----------------------------------------------------------------------------
// Contravariant components of the material tangent: C^{ijkl} = Gi.(Gj.c.Gl).Gk, in Voigt notation.
// This is the same as the evaluation in FEElasticEASShellDomain::tens4dmmCntMat66.
static void ContravariantTangent(const tens4dmm& c, const vec3d* Gcnt, double C[6][6])
{
	C[0][0] =            Gcnt[0]*(vdotTdotv(Gcnt[0], c, Gcnt[0])*Gcnt[0]);
	C[0][1] = C[1][0] =  Gcnt[0]*(vdotTdotv(Gcnt[0], c, Gcnt[1])*Gcnt[1]);
	C[0][2] = C[2][0] =  Gcnt[0]*(vdotTdotv(Gcnt[0], c, Gcnt[2])*Gcnt[2]);
	C[0][3] = C[3][0] =  Gcnt[0]*(vdotTdotv(Gcnt[0], c, Gcnt[1])*Gcnt[0]);
	C[0][4] = C[4][0] =  Gcnt[0]*(vdotTdotv(Gcnt[0], c, Gcnt[2])*Gcnt[1]);
	C[0][5] = C[5][0] =  Gcnt[0]*(vdotTdotv(Gcnt[0], c, Gcnt[2])*Gcnt[0]);
	C[1][1] =            Gcnt[1]*(vdotTdotv(Gcnt[1], c, Gcnt[1])*Gcnt[1]);
	C[1][2] = C[2][1] =  Gcnt[1]*(vdotTdotv(Gcnt[1], c, Gcnt[2])*Gcnt[2]);
	C[1][3] = C[3][1] =  Gcnt[1]*(vdotTdotv(Gcnt[1], c, Gcnt[1])*Gcnt[0]);
	C[1][4] = C[4][1] =  Gcnt[1]*(vdotTdotv(Gcnt[1], c, Gcnt[2])*Gcnt[1]);
	C[1][5] = C[5][1] =  Gcnt[1]*(vdotTdotv(Gcnt[1], c, Gcnt[2])*Gcnt[0]);
	C[2][2] =            Gcnt[2]*(vdotTdotv(Gcnt[2], c, Gcnt[2])*Gcnt[2]);
	C[2][3] = C[3][2] =  Gcnt[2]*(vdotTdotv(Gcnt[2], c, Gcnt[1])*Gcnt[0]);
	C[2][4] = C[4][2] =  Gcnt[2]*(vdotTdotv(Gcnt[2], c, Gcnt[2])*Gcnt[1]);
	C[2][5] = C[5][2] =  Gcnt[2]*(vdotTdotv(Gcnt[2], c, Gcnt[2])*Gcnt[0]);
	C[3][3] =            Gcnt[1]*(vdotTdotv(Gcnt[0], c, Gcnt[1])*Gcnt[0]);
	C[3][4] = C[4][3] =  Gcnt[1]*(vdotTdotv(Gcnt[0], c, Gcnt[2])*Gcnt[1]);
	C[3][5] = C[5][3] =  Gcnt[1]*(vdotTdotv(Gcnt[0], c, Gcnt[2])*Gcnt[0]);
	C[4][4] =            Gcnt[2]*(vdotTdotv(Gcnt[1], c, Gcnt[2])*Gcnt[1]);
	C[4][5] = C[5][4] =  Gcnt[2]*(vdotTdotv(Gcnt[1], c, Gcnt[2])*Gcnt[0]);
	C[5][5] =            Gcnt[2]*(vdotTdotv(Gcnt[0], c, Gcnt[2])*Gcnt[0]);
}

//-----------------------------------------------------------------------------
// EAS interpolation matrix (6 x 7) at natural coordinates (r,s,t), see
// FEElasticEASShellDomain::GenerateGMatrix.
//   Gcov : covariant base vectors (reference) at the integration point
//   Gc0  : contravariant base vectors (reference) at the element center
//   Jr   : J0/J (center jacobian over jacobian at the integration point)
// The 7 modes are: r (E11), s (E22), t, rt, st (E33), r, s (E12).
static void EASMatrix(const vec3d Gcov[3], const vec3d Gc0[3], double r, double s, double t, double Jr, double G[6][7])
{
	// P[i][j] = G_i . G^j(0)
	double P[3][3];
	for (int i = 0; i < 3; ++i)
		for (int j = 0; j < 3; ++j) P[i][j] = Gcov[i] * Gc0[j];

	// transformation of the strain components (Voigt, engineering shear) from the frame at
	// the element center to the frame at the integration point
	double T0[6][6];
	for (int I = 0; I < 6; ++I)
	{
		int a = VI[I], b = VJ[I];
		for (int J = 0; J < 6; ++J)
		{
			int c = VI[J], d = VJ[J];
			bool shearI = (a != b), shearJ = (c != d);
			if      (!shearI && !shearJ) T0[I][J] = P[a][c] * P[a][c];
			else if (!shearI &&  shearJ) T0[I][J] = P[a][c] * P[a][d];
			else if ( shearI && !shearJ) T0[I][J] = 2.0 * P[a][c] * P[b][c];
			else                         T0[I][J] = P[a][c] * P[b][d] + P[a][d] * P[b][c];
		}
	}

	for (int I = 0; I < 6; ++I)
	{
		G[I][0] = r     * T0[I][0] * Jr;
		G[I][1] = s     * T0[I][1] * Jr;
		G[I][2] = t     * T0[I][2] * Jr;
		G[I][3] = r * t * T0[I][2] * Jr;
		G[I][4] = s * t * T0[I][2] * Jr;
		G[I][5] = r     * T0[I][3] * Jr;
		G[I][6] = s     * T0[I][3] * Jr;
	}
}

//=================================================================================================
// FEElasticSolidShellDomain
//=================================================================================================

BEGIN_FECORE_CLASS(FEElasticSolidShellDomain, FEElasticSolidDomain)
	ADD_PARAMETER(m_use_eas, "eas");
	ADD_PARAMETER(m_use_ans, "ans");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
FEElasticSolidShellDomain::FEElasticSolidShellDomain(FEModel* pfem) : FEElasticSolidDomain(pfem)
{
	m_use_eas = true;
	m_use_ans = true;
}

//-----------------------------------------------------------------------------
bool FEElasticSolidShellDomain::Init()
{
	if (FEElasticSolidDomain::Init() == false) return false;

	int NE = Elements();
	for (int i = 0; i < NE; ++i)
	{
		FESolidElement& el = m_Elem[i];
		if ((el.Nodes() != 8) || (el.GaussPoints() != 8))
		{
			feLogError("The elastic-solid-shell formulation requires HEX8 elements with 8 integration points (domain %s).", GetName().c_str());
			return false;
		}
	}

	// check the reference configuration
	int nwarn = 0;
	try
	{
		for (int i = 0; i < NE; ++i)
		{
			FESolidElement& el = m_Elem[i];

			vec3d X[8];
			GetReferenceNodalCoordinates(el, X);

			// covariant base vectors at the element center
			double Hr[8], Hs[8], Ht[8];
			el.shape_deriv(Hr, Hs, Ht, 0.0, 0.0, 0.0);
			vec3d G[3] = { vec3d(0,0,0), vec3d(0,0,0), vec3d(0,0,0) };
			for (int k = 0; k < 8; ++k)
			{
				G[0] += X[k] * Hr[k];
				G[1] += X[k] * Hs[k];
				G[2] += X[k] * Ht[k];
			}
			vec3d Gc[3];
			double J0 = ContraBase(G, Gc);
			if (J0 <= 0) throw NegativeJacobian(el.GetID(), 0, J0, &el);

			// the thickness direction is the third natural coordinate
			double l1 = G[0].norm(), l2 = G[1].norm(), l3 = G[2].norm();
			if (l3 > 0.5 * (l1 + l2)) nwarn++;
		}
	}
	catch (NegativeJacobian e)
	{
		feLogError("Zero or negative jacobian detected in domain %s (element %d).", GetName().c_str(), e.m_iel);
		return false;
	}
	if (nwarn > 0)
	{
		feLogWarning("%d element(s) in domain %s have a third natural direction (nodes 0-3 to nodes 4-7) that is "
			"longer than the in-plane directions. The elastic-solid-shell formulation assumes that this is the thickness direction.", nwarn, GetName().c_str());
	}

	// allocate the EAS data
	int neas = (m_use_eas ? (int)NEAS : 0);
	m_alpha.assign(NE*neas, 0.0);
	m_alphat.assign(NE*neas, 0.0);
	m_alphai.assign(NE*neas, 0.0);
	m_eas.resize(m_use_eas ? NE : 0);

	return true;
}

//-----------------------------------------------------------------------------
void FEElasticSolidShellDomain::Serialize(DumpStream& ar)
{
	FEElasticSolidDomain::Serialize(ar);
	ar & m_alpha;
	ar & m_alphat;
	ar & m_alphai;
}

//-----------------------------------------------------------------------------
void FEElasticSolidShellDomain::PreSolveUpdate(const FETimeInfo& timeInfo)
{
	FEElasticSolidDomain::PreSolveUpdate(timeInfo);
	std::fill(m_alphai.begin(), m_alphai.end(), 0.0);
}

//-----------------------------------------------------------------------------
// Evaluate the enhanced strain, the stress and, depending on the mode, the strain-displacement
// matrices and material tangent at all integration points of the element, as well as the
// EAS matrices of the element. This follows FEElasticEASShellDomain::EvaluateEAS,
// EvaluateEh, CollocationStrainsANS and EvaluateANS, written directly for the hex8 element.
void FEElasticSolidShellDomain::EvaluateElement(FESolidElement& el, int iel, EvalMode mode, ElemEval& ev)
{
	const int NEN = 8;
	const int nint = el.GaussPoints();
	const bool needH  = (mode != EVAL_STRAIN);
	const bool needCC = (mode == EVAL_TANGENT) || ((mode == EVAL_FORCE) && m_use_eas);

	// nodal coordinates (reference and current)
	vec3d X[NEN], x[NEN];
	GetReferenceNodalCoordinates(el, X);
	GetCurrentNodalCoordinates(el, x, m_alphaf);

	// --- ANS: strains and their derivatives at the tying points ---
	if (m_use_ans)
	{
		for (int p = 0; p < 8; ++p)
		{
			double Hr[NEN], Hs[NEN], Ht[NEN];
			el.shape_deriv(Hr, Hs, Ht, TYING_R[p], TYING_S[p], 0.0);

			vec3d g[3] = { vec3d(0,0,0), vec3d(0,0,0), vec3d(0,0,0) };
			vec3d G[3] = { vec3d(0,0,0), vec3d(0,0,0), vec3d(0,0,0) };
			for (int k = 0; k < NEN; ++k)
			{
				g[0] += x[k] * Hr[k]; g[1] += x[k] * Hs[k]; g[2] += x[k] * Ht[k];
				G[0] += X[k] * Hr[k]; G[1] += X[k] * Hs[k]; G[2] += X[k] * Ht[k];
				ev.ty.dN[p][k][0] = Hr[k]; ev.ty.dN[p][k][1] = Hs[k]; ev.ty.dN[p][k][2] = Ht[k];
			}

			if ((p == 0) || (p == 2))
			{
				// E13 at A and C
				ev.ty.E[p] = 0.5*(g[0] * g[2] - G[0] * G[2]);
				for (int k = 0; k < NEN; ++k) ev.ty.h[p][k] = g[0] * Ht[k] + g[2] * Hr[k];
			}
			else if ((p == 1) || (p == 3))
			{
				// E23 at B and D
				ev.ty.E[p] = 0.5*(g[1] * g[2] - G[1] * G[2]);
				for (int k = 0; k < NEN; ++k) ev.ty.h[p][k] = g[2] * Hs[k] + g[1] * Ht[k];
			}
			else
			{
				// E33 at E, F, G, H
				ev.ty.E[p] = 0.5*(g[2] * g[2] - G[2] * G[2]);
				for (int k = 0; k < NEN; ++k) ev.ty.h[p][k] = g[2] * Ht[k];
			}
		}
	}

	// --- EAS: reference base vectors at the element center ---
	vec3d Gc0[3];
	double J0 = 1.0;
	if (m_use_eas)
	{
		double Hr[NEN], Hs[NEN], Ht[NEN];
		el.shape_deriv(Hr, Hs, Ht, 0.0, 0.0, 0.0);
		vec3d G[3] = { vec3d(0,0,0), vec3d(0,0,0), vec3d(0,0,0) };
		for (int k = 0; k < NEN; ++k)
		{
			G[0] += X[k] * Hr[k]; G[1] += X[k] * Hs[k]; G[2] += X[k] * Ht[k];
		}
		J0 = ContraBase(G, Gc0);
		if (J0 <= 0) throw NegativeJacobian(el.GetID(), 0, J0, &el);
	}
	const double* alpha = (m_use_eas ? &m_alpha[iel*NEAS] : nullptr);

	// accumulators for the EAS matrices
	double fa[NEAS] = { 0 };
	double Kaa[NEAS][NEAS] = { { 0 } };
	double Kua[24][NEAS] = { { 0 } };

	const double* gw = el.GaussWeights();

	// --- loop over the integration points ---
	for (int n = 0; n < nint; ++n)
	{
		GaussData& gd = ev.gp[n];
		const double* Gr = el.Gr(n);
		const double* Gs = el.Gs(n);
		const double* Gt = el.Gt(n);
		gd.r = el.gr(n); gd.s = el.gs(n); gd.t = el.gt(n);

		// covariant base vectors
		vec3d g[3] = { vec3d(0,0,0), vec3d(0,0,0), vec3d(0,0,0) };
		vec3d G[3] = { vec3d(0,0,0), vec3d(0,0,0), vec3d(0,0,0) };
		for (int k = 0; k < NEN; ++k)
		{
			g[0] += x[k] * Gr[k]; g[1] += x[k] * Gs[k]; g[2] += x[k] * Gt[k];
			G[0] += X[k] * Gr[k]; G[1] += X[k] * Gs[k]; G[2] += X[k] * Gt[k];
			gd.dN[k][0] = Gr[k]; gd.dN[k][1] = Gs[k]; gd.dN[k][2] = Gt[k];
		}
		vec3d Gc[3];
		double J = ContraBase(G, Gc);
		if (J <= 0) throw NegativeJacobian(el.GetID(), n + 1, J, &el);
		gd.w = J * gw[n];

		// compatible covariant strain components
		double Ecov[3][3];
		for (int i = 0; i < 3; ++i)
			for (int j = 0; j < 3; ++j)
				Ecov[i][j] = 0.5*(g[i] * g[j] - G[i] * G[j]);

		// strain-displacement matrix (covariant, Voigt: 11 22 33 12 23 13)
		if (needH)
		{
			for (int k = 0; k < NEN; ++k)
			{
				gd.h[k][0] = g[0] * Gr[k];
				gd.h[k][1] = g[1] * Gs[k];
				gd.h[k][2] = g[2] * Gt[k];
				gd.h[k][3] = g[1] * Gr[k] + g[0] * Gs[k];
				gd.h[k][4] = g[2] * Gs[k] + g[1] * Gt[k];
				gd.h[k][5] = g[0] * Gt[k] + g[2] * Gr[k];
			}
		}

		// ANS: replace E13, E23, E33 (and the corresponding rows of h) by the interpolated values
		if (m_use_ans)
		{
			const double r = gd.r, s = gd.s;
			double w33[4] = { (1 - r)*(1 - s) / 4, (1 + r)*(1 - s) / 4, (1 + r)*(1 + s) / 4, (1 - r)*(1 + s) / 4 };

			double E13 = ((1 - s)*ev.ty.E[0] + (1 + s)*ev.ty.E[2]) / 2;
			double E23 = ((1 - r)*ev.ty.E[3] + (1 + r)*ev.ty.E[1]) / 2;
			double E33 = w33[0] * ev.ty.E[4] + w33[1] * ev.ty.E[5] + w33[2] * ev.ty.E[6] + w33[3] * ev.ty.E[7];
			Ecov[0][2] = Ecov[2][0] = E13;
			Ecov[1][2] = Ecov[2][1] = E23;
			Ecov[2][2] = E33;

			if (needH)
			{
				for (int k = 0; k < NEN; ++k)
				{
					gd.h[k][5] = (ev.ty.h[0][k] * (1 - s) + ev.ty.h[2][k] * (1 + s)) / 2;
					gd.h[k][4] = (ev.ty.h[3][k] * (1 - r) + ev.ty.h[1][k] * (1 + r)) / 2;
					gd.h[k][2] = ev.ty.h[4][k] * w33[0] + ev.ty.h[5][k] * w33[1] + ev.ty.h[6][k] * w33[2] + ev.ty.h[7][k] * w33[3];
				}
			}
		}

		// EAS: add the enhancing strain
		if (m_use_eas)
		{
			EASMatrix(G, Gc0, gd.r, gd.s, gd.t, J0 / J, gd.G);
			double ES[6] = { 0 };
			for (int I = 0; I < 6; ++I)
				for (int m = 0; m < NEAS; ++m) ES[I] += gd.G[I][m] * alpha[m];
			Ecov[0][0] += ES[0];
			Ecov[1][1] += ES[1];
			Ecov[2][2] += ES[2];
			Ecov[0][1] = (Ecov[1][0] += ES[3] / 2); Ecov[0][1] = Ecov[1][0];
			Ecov[1][2] = (Ecov[2][1] += ES[4] / 2); Ecov[1][2] = Ecov[2][1];
			Ecov[0][2] = (Ecov[2][0] += ES[5] / 2); Ecov[0][2] = Ecov[2][0];
		}

		// total strain tensor: E = Ecov_ij G^i x G^j
		mat3d E3; E3.zero();
		for (int i = 0; i < 3; ++i)
			for (int j = 0; j < 3; ++j)
				E3 += (Gc[i] & Gc[j])*Ecov[i][j];
		gd.E = E3.sym();

		if (mode == EVAL_STRAIN) continue;

		// stress and (if needed) tangent
		FEMaterialPoint& mp = *el.GetMaterialPoint(n);
		mat3ds S = m_pMat->PK2Stress(mp, gd.E);
		for (int I = 0; I < 6; ++I) gd.SC[I] = Gc[VI[I]] * (S*Gc[VJ[I]]);

		if (needCC)
		{
			tens4dmm c = m_pMat->MaterialTangent(mp, gd.E);
			ContravariantTangent(c, Gc, gd.CC);
		}

		// EAS contributions
		if (m_use_eas)
		{
			// CG = CC * G
			double CG[6][NEAS];
			for (int I = 0; I < 6; ++I)
				for (int m = 0; m < NEAS; ++m)
				{
					double a = 0;
					for (int J2 = 0; J2 < 6; ++J2) a += gd.CC[I][J2] * gd.G[J2][m];
					CG[I][m] = a;
				}

			for (int m = 0; m < NEAS; ++m)
			{
				double a = 0;
				for (int I = 0; I < 6; ++I) a += gd.G[I][m] * gd.SC[I];
				fa[m] += a*gd.w;
				for (int q = 0; q < NEAS; ++q)
				{
					double b = 0;
					for (int I = 0; I < 6; ++I) b += gd.G[I][m] * CG[I][q];
					Kaa[m][q] += b*gd.w;
				}
			}

			for (int k = 0; k < NEN; ++k)
				for (int m = 0; m < NEAS; ++m)
				{
					vec3d a(0, 0, 0);
					for (int I = 0; I < 6; ++I) a += gd.h[k][I] * CG[I][m];
					Kua[3 * k    ][m] += a.x*gd.w;
					Kua[3 * k + 1][m] += a.y*gd.w;
					Kua[3 * k + 2][m] += a.z*gd.w;
				}
		}
	}

	// store the EAS matrices of the element
	if (m_use_eas && (mode != EVAL_STRAIN))
	{
		matrix K(NEAS, NEAS);
		for (int i = 0; i < NEAS; ++i)
			for (int j = 0; j < NEAS; ++j) K(i, j) = Kaa[i][j];
		matrix Ki = K.inverse();

		EASTransient& ea = m_eas[iel];
		for (int i = 0; i < NEAS; ++i)
		{
			ea.fa[i] = fa[i];
			for (int j = 0; j < NEAS; ++j) ea.Kaai[i][j] = Ki(i, j);
		}
		for (int i = 0; i < 24; ++i)
			for (int j = 0; j < NEAS; ++j) ea.Kua[i][j] = Kua[i][j];
	}
}

//-----------------------------------------------------------------------------
void FEElasticSolidShellDomain::InternalForces(FEGlobalVector& R)
{
	int NE = Elements();
#pragma omp parallel for shared (NE)
	for (int i = 0; i < NE; ++i)
	{
		FESolidElement& el = m_Elem[i];
		if (el.isActive())
		{
			vector<double> fe(3 * el.Nodes(), 0.0);
			vector<int> lm;

			ElementInternalForceEAS(el, i, fe);

			UnpackLM(el, lm);
			R.Assemble(el.m_node, lm, fe);
		}
	}
}

//-----------------------------------------------------------------------------
void FEElasticSolidShellDomain::ElementInternalForceEAS(FESolidElement& el, int iel, vector<double>& fe)
{
	ElemEval ev;
	EvaluateElement(el, iel, EVAL_FORCE, ev);

	const int NEN = 8;
	const int nint = el.GaussPoints();

	for (int n = 0; n < nint; ++n)
	{
		const GaussData& gd = ev.gp[n];
		for (int k = 0; k < NEN; ++k)
		{
			vec3d f(0, 0, 0);
			for (int I = 0; I < 6; ++I) f += gd.h[k][I] * gd.SC[I];
			// the '-' sign is so that the internal forces get subtracted from the global residual
			fe[3 * k    ] -= f.x*gd.w;
			fe[3 * k + 1] -= f.y*gd.w;
			fe[3 * k + 2] -= f.z*gd.w;
		}
	}

	// EAS contribution: + Kua Kaa^-1 fa
	if (m_use_eas)
	{
		const EASTransient& ea = m_eas[iel];
		double Kif[NEAS];
		for (int m = 0; m < NEAS; ++m)
		{
			Kif[m] = 0;
			for (int q = 0; q < NEAS; ++q) Kif[m] += ea.Kaai[m][q] * ea.fa[q];
		}
		for (int i = 0; i < 24; ++i)
		{
			double a = 0;
			for (int m = 0; m < NEAS; ++m) a += ea.Kua[i][m] * Kif[m];
			fe[i] += a;
		}
	}
}

//-----------------------------------------------------------------------------
void FEElasticSolidShellDomain::StiffnessMatrix(FELinearSystem& LS)
{
	int NE = Elements();
#pragma omp parallel for shared (NE)
	for (int iel = 0; iel < NE; ++iel)
	{
		FESolidElement& el = m_Elem[iel];
		if (el.isActive())
		{
			vector<int> lm;
			UnpackLM(el, lm);

			FEElementMatrix ke(el, lm);
			int ndof = 3 * el.Nodes();
			ke.resize(ndof, ndof);
			ke.zero();

			ElementStiffnessEAS(el, iel, ke);
			// Generalized-alpha: forces depend on the coordinates at the intermediate time, so
			// d(force)/d(u_{n+1}) = alpha_f d(force)/d(x_a); this also scales the EAS condensation term.
			ke *= m_alphaf;

			LS.Assemble(ke);
		}
	}
}

//-----------------------------------------------------------------------------
void FEElasticSolidShellDomain::ElementStiffnessEAS(FESolidElement& el, int iel, matrix& ke)
{
	ElemEval ev;
	EvaluateElement(el, iel, EVAL_TANGENT, ev);

	const int NEN = 8;
	const int nint = el.GaussPoints();

	// EAS condensation: - Kua Kaa^-1 Kau
	if (m_use_eas)
	{
		const EASTransient& ea = m_eas[iel];
		double tmp[24][NEAS];
		for (int i = 0; i < 24; ++i)
			for (int q = 0; q < NEAS; ++q)
			{
				double a = 0;
				for (int m = 0; m < NEAS; ++m) a += ea.Kua[i][m] * ea.Kaai[m][q];
				tmp[i][q] = a;
			}
		for (int i = 0; i < 24; ++i)
			for (int j = 0; j < 24; ++j)
			{
				double a = 0;
				for (int q = 0; q < NEAS; ++q) a += tmp[i][q] * ea.Kua[j][q];
				ke[i][j] -= a;
			}
	}

	for (int n = 0; n < nint; ++n)
	{
		const GaussData& gd = ev.gp[n];

		// ---- material stiffness: h_k C h_l^T ----
		vec3d q[NEN][6];
		for (int l = 0; l < NEN; ++l)
			for (int I = 0; I < 6; ++I)
			{
				vec3d a(0, 0, 0);
				for (int J = 0; J < 6; ++J) a += gd.h[l][J] * gd.CC[I][J];
				q[l][I] = a;
			}

		for (int k = 0; k < NEN; ++k)
			for (int l = 0; l < NEN; ++l)
			{
				mat3d kb; kb.zero();
				for (int I = 0; I < 6; ++I) kb += (gd.h[k][I] & q[l][I]);
				for (int a = 0; a < 3; ++a)
					for (int b = 0; b < 3; ++b)
						ke[3 * k + a][3 * l + b] += kb(a, b)*gd.w;
			}

		// ---- geometric (initial stress) stiffness ----
		const double r = gd.r, s = gd.s;
		const double w33[4] = { (1 - r)*(1 - s) / 4, (1 + r)*(1 - s) / 4, (1 + r)*(1 + s) / 4, (1 - r)*(1 + s) / 4 };
		const double w13[2] = { (1 - s) / 2, (1 + s) / 2 };	// points A, C
		const double w23[2] = { (1 - r) / 2, (1 + r) / 2 };	// points D, B

		for (int k = 0; k < NEN; ++k)
			for (int l = 0; l < NEN; ++l)
			{
				const double* dk = gd.dN[k];
				const double* dl = gd.dN[l];

				double n33, n13, n23;
				if (m_use_ans)
				{
					const double (*Nk)[8][3] = ev.ty.dN;
					n33 = 0;
					for (int p = 0; p < 4; ++p) n33 += w33[p] * Nk[4 + p][k][2] * Nk[4 + p][l][2];

					// E13: points A (0) and C (2)
					n13 = w13[0] * (Nk[0][k][0] * Nk[0][l][2] + Nk[0][l][0] * Nk[0][k][2])
						+ w13[1] * (Nk[2][k][0] * Nk[2][l][2] + Nk[2][l][0] * Nk[2][k][2]);

					// E23: points D (3) and B (1)
					n23 = w23[0] * (Nk[3][k][1] * Nk[3][l][2] + Nk[3][l][1] * Nk[3][k][2])
						+ w23[1] * (Nk[1][k][1] * Nk[1][l][2] + Nk[1][l][1] * Nk[1][k][2]);
				}
				else
				{
					n33 = dk[2] * dl[2];
					n13 = dk[0] * dl[2] + dl[0] * dk[2];
					n23 = dk[1] * dl[2] + dl[1] * dk[2];
				}

				double kg = (gd.SC[0] * dk[0] * dl[0]
					+ gd.SC[1] * dk[1] * dl[1]
					+ gd.SC[2] * n33
					+ gd.SC[3] * (dk[0] * dl[1] + dl[0] * dk[1])
					+ gd.SC[4] * n23
					+ gd.SC[5] * n13)*gd.w;

				ke[3 * k    ][3 * l    ] += kg;
				ke[3 * k + 1][3 * l + 1] += kg;
				ke[3 * k + 2][3 * l + 2] += kg;
			}
	}
}

//-----------------------------------------------------------------------------
// Update the stresses. The stress used for the internal forces is the one that
// follows from the enhanced strain; the Cauchy stress stored in the material point is
// the push-forward of the PK2 stress calculated from that strain.
void FEElasticSolidShellDomain::UpdateElementStress(int iel, const FETimeInfo& tp)
{
	double dt = tp.timeIncrement;

	FESolidElement& el = m_Elem[iel];
	int nint = el.GaussPoints();
	int neln = el.Nodes();

	// nodal coordinates
	const int NELN = FEElement::MAX_NODES;
	vec3d r[NELN], v[NELN], a[NELN];
	GetCurrentNodalCoordinates(el, r, m_alphaf);

	// update dynamic quantities
	if (m_update_dynamic)
	{
		for (int j = 0; j < neln; ++j)
		{
			FENode& node = m_pMesh->Node(el.m_node[j]);
			v[j] = node.get_vec3d(m_dofV[0], m_dofV[1], m_dofV[2])*m_alphaf + node.m_vp*(1 - m_alphaf);
			a[j] = node.m_at*m_alpham + node.m_ap*(1 - m_alpham);
		}
	}

	// enhanced strain at the integration points
	ElemEval ev;
	EvaluateElement(el, iel, EVAL_STRAIN, ev);

	for (int n = 0; n < nint; ++n)
	{
		FEMaterialPoint& mp = *el.GetMaterialPoint(n);
		FEElasticMaterialPoint& pt = *(mp.ExtractData<FEElasticMaterialPoint>());

		// material point coordinates
		mp.m_rt = el.Evaluate(r, n);

		// get the deformation gradient and determinant at intermediate time
		double Jt;
		mat3d Ft, Fp;
		Jt = defgrad(el, Ft, n);
		defgradp(el, Fp, n);

		// incrementally objective kinematics at the intermediate time (see FEObjectiveKinematics.h)
		pt.m_F = FEObjectiveInterpolateF(Fp, Ft, m_alphaf);
		pt.m_J = (m_alphaf == 1.0 ? Jt : pt.m_F.det());
		pt.m_L = FEMidpointVelocityGradient(Fp, Ft, dt);
		if (m_update_dynamic)
		{
			pt.m_v = el.Evaluate(v, n);
			pt.m_a = el.Evaluate(a, n);
		}

		// update specialized material points
		m_pMat->UpdateSpecializedMaterialPoints(mp, tp);

		// calculate the stress at this material point from the enhanced strain
		mat3ds S = m_pMat->PK2Stress(mp, ev.gp[n].E);
		pt.m_s = (pt.m_F*S*pt.m_F.transpose()).sym() / pt.m_J;

		// adjust stress for strain energy conservation (mid-point rule only)
		if (m_alphaf == 0.5)
		{
			FEElasticMaterial* pme = dynamic_cast<FEElasticMaterial*>(m_pMat);
			if (pme)
			{
				// evaluate strain energy at current time
				mat3d Ftmp = pt.m_F;
				double Jtmp = pt.m_J;
				pt.m_F = Ft;
				pt.m_J = Jt;
				pt.m_Wt = pme->StrainEnergyDensity(mp);
				pt.m_F = Ftmp;
				pt.m_J = Jtmp;

				mat3ds D = pt.RateOfDeformation();
				double D2 = D.dotdot(D);
				if (D2 > std::numeric_limits<double>::epsilon())
				{
					pt.m_s += D * (((pt.m_Wt - pt.m_Wp) / (dt * pt.m_J) - pt.m_s.dotdot(D)) / D2);
				}
			}
		}
	}
}

//-----------------------------------------------------------------------------
// change of the EAS parameters of an element, given the displacement increment ui
void FEElasticSolidShellDomain::EASIncrement(int iel, FESolidElement& el, const vector<double>& ui, double dalpha[NEAS])
{
	const EASTransient& ea = m_eas[iel];
	double tmp[NEAS];
	for (int m = 0; m < NEAS; ++m) tmp[m] = ea.fa[m];

	for (int j = 0; j < el.Nodes(); ++j)
	{
		FENode& nj = m_pMesh->Node(el.m_node[j]);
		for (int c = 0; c < 3; ++c)
		{
			int id = nj.m_ID[m_dofU[c]];
			double du = (id >= 0 ? ui[id] : 0.0);
			if (du != 0.0)
				for (int m = 0; m < NEAS; ++m) tmp[m] += m_alphaf * ea.Kua[3 * j + c][m] * du;
		}
	}

	for (int m = 0; m < NEAS; ++m)
	{
		dalpha[m] = 0;
		for (int q = 0; q < NEAS; ++q) dalpha[m] += ea.Kaai[m][q] * tmp[q];
	}
}

//-----------------------------------------------------------------------------
void FEElasticSolidShellDomain::UpdateEAS(vector<double>& ui)
{
	if (m_use_eas == false) return;

	int NE = Elements();
	for (int i = 0; i < NE; ++i)
	{
		FESolidElement& el = m_Elem[i];
		if (el.isActive() == false) continue;

		double dalpha[NEAS];
		EASIncrement(i, el, ui, dalpha);
		for (int m = 0; m < NEAS; ++m)
			m_alpha[i*NEAS + m] = m_alphat[i*NEAS + m] + m_alphai[i*NEAS + m] - dalpha[m];
	}
}

//-----------------------------------------------------------------------------
void FEElasticSolidShellDomain::UpdateIncrementsEAS(vector<double>& ui, const bool binc)
{
	if (m_use_eas == false) return;

	int NE = Elements();
	for (int i = 0; i < NE; ++i)
	{
		FESolidElement& el = m_Elem[i];
		if (el.isActive() == false) continue;

		if (binc)
		{
			double dalpha[NEAS];
			EASIncrement(i, el, ui, dalpha);
			for (int m = 0; m < NEAS; ++m) m_alphai[i*NEAS + m] -= dalpha[m];
		}
		else
		{
			for (int m = 0; m < NEAS; ++m) m_alphat[i*NEAS + m] += m_alphai[i*NEAS + m];
		}
	}
}
