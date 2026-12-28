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
#include "FEContactPotential.h"
#include <FECore/FENode.h>
#include <FECore/FEGlobalMatrix.h>
#include <FECore/FELinearSystem.h>
#include <stdexcept>
#include <FECore/log.h>
#include <FECore/FEFacetSet.h>
#include "GridContactSearch.h"
#include "BVHContactSearch.h"
#include <limits>

void FEContactPotential::UpdateSurface(FESurface& surface)
{
// This assumes we are inside a omp parallel region!
#pragma omp for
	for (int i = 0; i < surface.Elements(); ++i)
	{
		FESurfaceElement& el = surface.Element(i);
		if (el.isActive())
		{
			vec3d re[FEElement::MAX_NODES];
			surface.GetNodalCoordinates(el, re);

			for (int n = 0; n < el.GaussPoints(); ++n)
			{
				FECPContactPoint& mp = static_cast<FECPContactPoint&>(*el.GetMaterialPoint(n));
				mp.m_rt = surface.Position(el, n);

				// kinematics at integration points
				mp.dxr = el.eval_deriv1(re, n);
				mp.dxs = el.eval_deriv2(re, n);

				mp.m_Jt = (mp.dxr ^ mp.dxs).norm();

				mp.m_gap = 0.0;
			}
		}
	}
}

FEContactPotentialSurface::FEContactPotentialSurface(FEModel* fem) : FEContactSurface(fem)
{

}

void FEContactPotentialSurface::InitSurface()
{
	FEContactPotential* pci = dynamic_cast<FEContactPotential*>(GetContactInterface());

	if (pci && (pci->IntegrationRule() == 1))
	{
		int elems = Elements();
		for (int i = 0; i < elems; ++i)
		{
			FESurfaceElement& el = Element(i);

			if      (el.Shape() == ET_QUAD4) el.SetType(FE_QUAD4G16);
			else if (el.Shape() == ET_TRI3 ) el.SetType(FE_TRI3G7);
			else
				throw std::runtime_error("FEContactPotentialSurface::InitSurface: Higher-order rule can only be applied to triangular or quadrilateral faces.");
		}

		CreateMaterialPointData();
	}

	FEContactSurface::InitSurface();
}

FEMaterialPoint* FEContactPotentialSurface::CreateMaterialPoint()
{
	return new FECPContactPoint;
}

void FEContactPotentialSurface::GetContactTraction(int nelem, vec3d& tc)
{
	FESurfaceElement& el = Element(nelem);
	tc = vec3d(0, 0, 0);
	for (int n = 0; n < el.GaussPoints(); ++n)
	{
		FECPContactPoint& mp = static_cast<FECPContactPoint&>(*el.GetMaterialPoint(n));
		tc += mp.m_tc;
	}
	tc /= (double)el.GaussPoints();
}

vec3d FEContactPotentialSurface::GetContactForce()
{
	vec3d F(0, 0, 0);
	for (int i = 0; i < Elements(); ++i)
	{
		FESurfaceElement& el = Element(i);
		if (el.isActive())
		{
			double* gw = el.GaussWeights();
			for (int n = 0; n < el.GaussPoints(); ++n)
			{
				FECPContactPoint& mp = static_cast<FECPContactPoint&>(*el.GetMaterialPoint(n));
				vec3d dA = mp.dxr ^ mp.dxs;
				double da = dA.norm();
				F += mp.m_tc * (da * gw[n]);
			}
		}
	}
	return F;
}

double FEContactPotentialSurface::GetContactArea()
{
	double area = 0.0;
	for (int i = 0; i < Elements(); ++i)
	{
		FESurfaceElement& el = Element(i);
		if (el.isActive())
		{
			double* gw = el.GaussWeights();
			for (int n = 0; n < el.GaussPoints(); ++n)
			{
				FECPContactPoint& mp = static_cast<FECPContactPoint&>(*el.GetMaterialPoint(n));
				if (mp.m_tc.norm() != 0.0)
				{
					vec3d dA = mp.dxr ^ mp.dxs;
					double da = dA.norm();
					area += da * gw[n];
				}
			}
		}
	}
	return area;
}


BEGIN_FECORE_CLASS(FEContactPotential, FEContactInterface)
	// just adding this parameter for backward compatibility. 
	ADD_PARAMETER(m_laugon, "laugon")->SetFlags(FEParamFlag::FE_PARAM_HIDDEN);

	ADD_PARAMETER(m_kc, "kc");
	ADD_PARAMETER(m_p, "p");
	ADD_PARAMETER(m_Rin, "R_in");
	ADD_PARAMETER(m_Rout, "R_out");
	ADD_PARAMETER(m_Rmin, "R0_min");
	ADD_PARAMETER(m_wtol, "w_tol");
	ADD_PARAMETER(m_checkIntersections, "check_intersections");
	ADD_PARAMETER(m_integrationRule, "integration_rule")->setEnums("default\0higher-order\0");
	ADD_PARAMETER(m_excludeNeighbors, "exclude_neighbors");
END_FECORE_CLASS();

FEContactPotential::FEContactPotential(FEModel* fem) : FEContactInterface(fem), m_surf1(fem), m_surf2(fem)
{
	m_surf1.SetContactInterface(this);
	m_surf2.SetContactInterface(this);

	m_kc = 0.0;
	m_p = 4;
	m_Rin = 1.0;
	m_Rout = 2.0;
	m_Rmin = 0.0;
	m_wtol = 0.0;
	m_checkIntersections = false;
	m_integrationRule = 0;
}

//! return the primary surface
FESurface* FEContactPotential::GetPrimarySurface()
{
	return &m_surf1;
}

//! return the secondary surface
FESurface* FEContactPotential::GetSecondarySurface()
{
	return &m_surf2;
}

//! temporary construct to determine if contact interface uses nodal integration rule (or facet)
bool FEContactPotential::UseNodalIntegration()
{
	return false;
}

// initialization
bool FEContactPotential::Init()
{
	if (FEContactInterface::Init() == false) return false;
	m_contactSearch = std::make_unique<BVHContactSearch>(m_surf1, m_surf2);
//	m_contactSearch = std::make_unique<GridContactSearch>(m_surf1, m_surf2);
	m_contactSearch->Init(m_excludeNeighbors);
	m_contactPairs.clear();
	return true;
}

void FEContactPotential::Reset()
{
	m_contactPairs.clear();
	m_contactSearch->Init(m_excludeNeighbors);
}

FEContactPotential::~FEContactPotential()
{
}

// update
void FEContactPotential::Update()
{
	FEContactInterface::Update();

	// update the constants
	m_c1 = 0.5 * m_p * m_kc / ((m_Rout - m_Rin) * pow(m_Rin, m_p + 1.0));
	m_c2 = m_kc / pow(m_Rin, m_p) - m_c1 * (m_Rin - m_Rout) * (m_Rin - m_Rout);

	// Update the surfaces
#pragma omp parallel 
	{
		UpdateSurface(m_surf1);
		UpdateSurface(m_surf2);
	}

	// build the grid
	if (m_contactSearch->Build(m_Rout) == false)
	{
		throw std::runtime_error("Failed to build grid in FEContactPotential::Update");
	}

	if (m_checkIntersections)
	{
		feLog("Checking intersections ...");
		if (m_contactSearch->CheckIntersections())
		{
			feLog("FOUND!\n");
			throw NegativeJacobianDetected();
		}
		else feLog("all good.\n");
	}

	double Rout = m_Rout;
	double wtol = m_wtol;
	double Rmin = m_Rmin;
	m_contactSearch->GetContactPairs(m_contactPairs, [=](FEMaterialPoint* mp1, FEMaterialPoint* mp2) {

		FECPContactPoint& cp1 = static_cast<FECPContactPoint&>(*mp1);
		FECPContactPoint& cp2 = static_cast<FECPContactPoint&>(*mp2);

		vec3d r1 = cp1.m_rt;
		vec3d r2 = cp2.m_rt;
		vec3d r12 = r1 - r2;

		if ((r12.x < Rout) && (r12.x > -Rout) &&
			(r12.y < Rout) && (r12.y > -Rout) &&
			(r12.z < Rout) && (r12.z > -Rout) &&
			(r12.norm2() < Rout * Rout))
		{
			vec3d R1 = mp1->m_r0;
			vec3d R2 = mp2->m_r0;
			double L12 = (R2 - R1).norm();
			double l12 = r12.unit();
			vec3d n1(0, 0, 0);
			if (wtol > 0.0) { n1 = cp1.dxr ^ cp1.dxs; n1.unit(); }
			if ((wtol == 0.0 || fabs(r12 * n1) >= wtol) && (L12 >= Rmin))
			{
				if ((cp1.m_gap == 0.0) || (l12 < cp1.m_gap))
				{
					cp1.m_gap = l12;
				}
				return true;
			}
		}
		return false;
	});
}

// Build the matrix profile
void FEContactPotential::BuildMatrixProfile(FEGlobalMatrix& M)
{
	const int dof_X = GetDOFIndex("x");
	const int dof_Y = GetDOFIndex("y");
	const int dof_Z = GetDOFIndex("z");
	const int dof_RU = GetDOFIndex("Ru");
	const int dof_RV = GetDOFIndex("Rv");
	const int dof_RW = GetDOFIndex("Rw");

	// connect every element of surface 1 to surface 2
	for (ContactSearch::ContactPair& cp : m_contactPairs)
	{
		FESurfaceElement& el1 = m_surf1.Element(cp.elem1);
		FESurfaceElement& el2 = m_surf2.Element(cp.elem2);

		// add the dofs of element 1
		vector<int> lm;
		for (int j = 0; j < el1.Nodes(); ++j)
		{
			FENode& node = m_surf1.Node(el1.m_lnode[j]);
			lm.push_back(node.m_ID[dof_X]);
			lm.push_back(node.m_ID[dof_Y]);
			lm.push_back(node.m_ID[dof_Z]);
			lm.push_back(node.m_ID[dof_RU]);
			lm.push_back(node.m_ID[dof_RV]);
			lm.push_back(node.m_ID[dof_RW]);
		}

		for (int j = 0; j < el2.Nodes(); ++j)
		{
			FENode& node = m_surf2.Node(el2.m_lnode[j]);
			lm.push_back(node.m_ID[dof_X]);
			lm.push_back(node.m_ID[dof_Y]);
			lm.push_back(node.m_ID[dof_Z]);
			lm.push_back(node.m_ID[dof_RU]);
			lm.push_back(node.m_ID[dof_RV]);
			lm.push_back(node.m_ID[dof_RW]);
		}
		
		M.build_add(lm);
	}
}

double FEContactPotential::PotentialDerive(double r)
{
	double f = 0.0;
	if (r < m_Rin)
	{
		f = (m_kc / pow(r, m_p)) - m_c2;
	}
	else if (r < m_Rout)
	{
		f = m_c1 * (r - m_Rout) * (r - m_Rout);
	}
	return f;
}

double FEContactPotential::PotentialDerive2(double r)
{
	double f = 0.0;
	if (r < m_Rin)
	{
		f = -m_p*m_kc / pow(r, m_p + 1.0);
	}
	else if (r < m_Rout)
	{
		f = 2.0*m_c1 * (r - m_Rout);
	}
	return f;
}

// The LoadVector function evaluates the "forces" that contribute to the residual of the system
void FEContactPotential::LoadVector(FEGlobalVector& R, const FETimeInfo& tp)
{
	const int ndof = 3;

	// don't bother if kc is zero
	if (m_kc <= 0) return;

	// initialize all primary gaps to infinity
	constexpr double INF = std::numeric_limits<double>::infinity();

	// clear all contact tractions
#pragma omp parallel
	{
		#pragma omp for
		for (int i = 0; i < m_surf1.Elements(); ++i)
		{
			FESurfaceElement& el = m_surf1.Element(i);
			if (el.isActive())
			{
				for (int n = 0; n < el.GaussPoints(); ++n)
				{
					FECPContactPoint& cp = static_cast<FECPContactPoint&>(*el.GetMaterialPoint(n));
					cp.m_Ln = 0.0;
					cp.m_tc = vec3d(0, 0, 0);
					cp.m_gap = INF;
				}
			}
		}

		#pragma omp for
		for (int i = 0; i < m_surf2.Elements(); ++i)
		{
			FESurfaceElement& el = m_surf2.Element(i);
			if (el.isActive())
			{
				for (int n = 0; n < el.GaussPoints(); ++n)
				{
					FECPContactPoint& cp = static_cast<FECPContactPoint&>(*el.GetMaterialPoint(n));
					cp.m_Ln = 0.0;
					cp.m_tc = vec3d(0, 0, 0);
				}
			}
		}
	}

	// loop over all contact pairs
	if (!m_contactPairs.empty())
	{
		int NCP = (int)m_contactPairs.size();
#pragma omp parallel for shared(R)
		for (int i = 0; i < NCP; ++i)
		{
			ContactSearch::ContactPair& cp = m_contactPairs[i];
			FESurfaceElement& el1 = m_surf1.Element(cp.elem1);
			FESurfaceElement& el2 = m_surf2.Element(cp.elem2);

			int na = el1.Nodes();
			vector<double> fe;
			vector<int> lm, en;

			int nb = el2.Nodes();

			// evaluate contribution to force vector
			fe.assign((na + nb) * ndof, 0.0);
			ElementForce(el1, el2, fe);

			// setup the lm vector
			lm.resize(3 * (na + nb));
			for (int a = 0; a < na; ++a)
			{
				FENode& node = m_surf1.Node(el1.m_lnode[a]);
				lm[3 * a + 0] = node.m_ID[0];
				lm[3 * a + 1] = node.m_ID[1];
				lm[3 * a + 2] = node.m_ID[2];
			}
			for (int b = 0; b < nb; ++b)
			{
				FENode& node = m_surf2.Node(el2.m_lnode[b]);
				lm[3 * na + 3 * b + 0] = node.m_ID[0];
				lm[3 * na + 3 * b + 1] = node.m_ID[1];
				lm[3 * na + 3 * b + 2] = node.m_ID[2];
			}

			// set up the en vector
			en.resize(na + nb);
			for (int a = 0; a < na; ++a) en[a] = el1.m_node[a];
			for (int b = 0; b < nb; ++b) en[na + b] = el2.m_node[b];

			// assemble
			R.Assemble(en, lm, fe);
		}
	}

	// update contact pressures and gaps (only needed for plot output)
#pragma omp parallel
	{
		#pragma omp for
		for (int i = 0; i < m_surf1.Elements(); ++i)
		{
			FESurfaceElement& el = m_surf1.Element(i);
			if (el.isActive())
			{
				for (int n = 0; n < el.GaussPoints(); ++n)
				{
					FECPContactPoint& cp = static_cast<FECPContactPoint&>(*el.GetMaterialPoint(n));
					cp.m_Ln = cp.m_tc.norm();

					// if there is not contact, set the gap to zero (for output purposes)
					if (cp.m_gap == INF)
					{
						cp.m_gap = 0.0;
					}
				}
			}
		}

		#pragma omp for
		for (int i = 0; i < m_surf2.Elements(); ++i)
		{
			FESurfaceElement& el = m_surf2.Element(i);
			if (el.isActive())
			{
				for (int n = 0; n < el.GaussPoints(); ++n)
				{
					FECPContactPoint& cp = static_cast<FECPContactPoint&>(*el.GetMaterialPoint(n));
					cp.m_Ln = cp.m_tc.norm();
				}
			}
		}
	}
}

void FEContactPotential::ElementForce(FESurfaceElement& el1, FESurfaceElement& el2, vector<double>& fe)
{
	int na = el1.Nodes();
	int nb = el2.Nodes();
	double* w1 = el1.GaussWeights();
	double* w2 = el2.GaussWeights();

	constexpr double INF = std::numeric_limits<double>::infinity();

	for (int n = 0; n < el1.GaussPoints(); ++n)
	{
		const double* H1 = el1.H(n);
		FECPContactPoint& mp1 = static_cast<FECPContactPoint&>(*el1.GetMaterialPoint(n));
		double Jw1 = mp1.m_J0*w1[n];
		vec3d r1 = mp1.m_rt;

		double minGap = INF;

		for (int m = 0; m < el2.GaussPoints(); ++m)
		{
			const double* H2 = el2.H(m);
			FECPContactPoint& mp2 = static_cast<FECPContactPoint&>(*el2.GetMaterialPoint(m));

			vec3d R1 = mp1.m_r0;
			vec3d R2 = mp2.m_r0;
			double L12 = (R1 - R2).norm();

			if ((m_Rmin > 0.0) && (L12 < m_Rmin))
				continue;

			double Jw2 = mp2.m_J0*w2[m];

			double Jw12 = Jw1 * Jw2;

			// get the position of the integration point
			vec3d r2 = mp2.m_rt;

			// get the normalized direction vector
			vec3d e12 = r1 - r2;
			double r12 = e12.unit();
			if (r12 == 0.0) continue; // this avoids a singularity in the potential derivative.

			// calculate the potential derivative
			double df = PotentialDerive(r12);

			// add to the force
			if (df != 0.0)
			{
				vec3d F = e12 * df;

				// This is only used by output, but since the integral is over the reference surface,
				// we need to scale to obtain the traction per unit area in the current configuration.
				vec3d tc1 = F * (Jw2 * mp1.m_J0 / mp1.m_Jt);
				vec3d tc2 = F * (Jw1 * mp2.m_J0 / mp2.m_Jt);

#pragma omp atomic
				mp1.m_tc.x += tc1.x;
#pragma omp atomic
				mp1.m_tc.y += tc1.y;
#pragma omp atomic
				mp1.m_tc.z += tc1.z;

				// we need to use atomic operations here since multiple threads may be updating the same material point
#pragma omp atomic
				mp2.m_tc.x -= tc2.x;
#pragma omp atomic
				mp2.m_tc.y -= tc2.y;
#pragma omp atomic
				mp2.m_tc.z -= tc2.z;

				for (int a = 0; a < na; ++a)
				{
					fe[3 * a    ] += F.x * (H1[a] * Jw12);
					fe[3 * a + 1] += F.y * (H1[a] * Jw12);
					fe[3 * a + 2] += F.z * (H1[a] * Jw12);
				}

				for (int b = 0; b < nb; ++b)
				{
					fe[3 * (na + b)    ] -= F.x * (H2[b] * Jw12);
					fe[3 * (na + b) + 1] -= F.y * (H2[b] * Jw12);
					fe[3 * (na + b) + 2] -= F.z * (H2[b] * Jw12);
				}

				minGap = std::min(minGap, r12);
			}
		}

		// record the minimum gap for output purposes. If no contact was found, set the gap to zero.
		if (minGap != INF)
		{
#pragma omp critical
			mp1.m_gap = std::min(mp1.m_gap, minGap);
		}
	}
}

// Evaluates the contriubtion to the stiffness matrix
void FEContactPotential::StiffnessMatrix(FELinearSystem& LS, const FETimeInfo& tp)
{
	const int ndof = 3;

	// don't bother if kc is zero
	if (m_kc <= 0) return;

	if (m_contactPairs.empty()) return;

	// loop over all contact pairs
	int NCP = (int)m_contactPairs.size();
#pragma omp parallel for shared(LS)
	for (int i = 0; i < NCP; ++i)
	{
		ContactSearch::ContactPair& cp = m_contactPairs[i];
		FESurfaceElement& el1 = m_surf1.Element(cp.elem1);
		FESurfaceElement& el2 = m_surf2.Element(cp.elem2);

		int na = el1.Nodes();
		int nb = el2.Nodes();

		FEElementMatrix ke((na + nb) * ndof, (na + nb) * ndof);
		ke.zero();

		ElementStiffness(el1, el2, ke);

		vector<int> lm(3 * (na + nb));
		vector<int> en(na + nb);
		for (int a = 0; a < na; ++a)
		{
			FENode& node = m_surf1.Node(el1.m_lnode[a]);
			lm[3 * a] = node.m_ID[0];
			lm[3 * a + 1] = node.m_ID[1];
			lm[3 * a + 2] = node.m_ID[2];
			en[a] = el1.m_node[a];
		}
		for (int b = 0; b < nb; ++b)
		{
			FENode& node = m_surf2.Node(el2.m_lnode[b]);
			lm[3 * na + 3 * b] = node.m_ID[0];
			lm[3 * na + 3 * b + 1] = node.m_ID[1];
			lm[3 * na + 3 * b + 2] = node.m_ID[2];
			en[na + b] = el2.m_node[b];
		}

		ke.SetIndices(lm);
		ke.SetNodes(en);

		LS.Assemble(ke);
	}
}

void FEContactPotential::ElementStiffness(FESurfaceElement& el1, FESurfaceElement& el2, matrix& ke)
{
	double* w1 = el1.GaussWeights();
	double* w2 = el2.GaussWeights();

	int na = el1.Nodes();
	int nb = el2.Nodes();

	for (int n = 0; n < el1.GaussPoints(); ++n)
	{
		const double* H1 = el1.H(n);
		FECPContactPoint& mp1 = static_cast<FECPContactPoint&>(*el1.GetMaterialPoint(n));
		double Jw1 = mp1.m_J0*w1[n];

		vec3d r1 = mp1.m_rt;

		for (int m = 0; m < el2.GaussPoints(); ++m)
		{
			const double* H2 = el2.H(m);
			FECPContactPoint& mp2 = static_cast<FECPContactPoint&>(*el2.GetMaterialPoint(m));

			vec3d R1 = mp1.m_r0;
			vec3d R2 = mp2.m_r0;
			double L12 = (R1 - R2).norm();

			if ((m_Rmin > 0.0) && (L12 < m_Rmin))
				continue;

			double Jw2 = mp2.m_J0*w2[m];

			vec3d r2 = mp2.m_rt;

			// get the normalized direction vector
			vec3d e12 = r1 - r2;
			double r12 = e12.unit();
			if (r12 == 0.0) continue; // this avoids a singularity in the potential derivative.

			// calculate the potential's derivatives
			double df  = PotentialDerive(r12);
			double d2f = PotentialDerive2(r12);

			// add to the stiffness
			mat3dd I(1.0);
			mat3d ExE = dyad(e12);
			mat3d P = (I - ExE) / r12;
			mat3d M = ExE * d2f + P * df;

			// 1-1 contribution
			for (int a = 0; a < na; ++a)
			{
				for (int b = 0; b < na; ++b)
				{
					mat3d K2 = M * Jw2;
					ke.add(3 * a, 3 * b, K2 * (H1[a] * H1[b])*Jw1);
				}
			}

			// 1-2 contribution
			for (int a = 0; a < na; ++a)
			{
				for (int b = 0; b < nb; ++b)
				{
					mat3d K2b = M * (H2[b] * Jw2);
					ke.sub(3 * a, 3 * na + 3 * b, K2b * (H1[a] * Jw1));
				}
			}

			// 2-1 contribution
			for (int b = 0; b < nb; ++b)
			{
				for (int a = 0; a < na; ++a)
				{
					mat3d K1a = M * (H1[a] * Jw1);
					ke.sub(3 * na + 3*b, 3 * a, K1a * (H2[b] * Jw2));
				}
			}

			// 2-2 contribution
			for (int a = 0; a < nb; ++a)
			{
				for (int b = 0; b < nb; ++b)
				{
					mat3d K1 = M * Jw1;
					ke.add(3*na + 3 * a, 3*na + 3 * b, K1 * (H2[a] * H2[b]) * Jw2);
				}
			}
		}
	}

	ke *= -1.0;
}

void FEContactPotential::Serialize(DumpStream& ar)
{
	FEContactInterface::Serialize(ar);

	m_surf1.Serialize(ar);
	m_surf2.Serialize(ar);

	if (!ar.IsShallow() && ar.IsLoading())
	{
		m_contactSearch = std::make_unique<BVHContactSearch>(m_surf1, m_surf2);
//		m_contactSearch = std::make_unique<GridContactSearch>(m_surf1, m_surf2);
		m_contactSearch->Init(m_excludeNeighbors);
		m_contactPairs.clear();
	}
}
