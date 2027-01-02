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
#include "FELinearConstraintManager.h"
#include "FEMesh.h"
#include "FEModel.h"
#include "FEAnalysis.h"
#include "DumpStream.h"
#include "FEDomain.h"
#include "FEGlobalMatrix.h"
#include "log.h"
#include <functional>
#include <string>

//-----------------------------------------------------------------------------
FELinearConstraintManager::FELinearConstraintManager(FEModel* fem) : m_fem(fem)
{
}

//-----------------------------------------------------------------------------
void FELinearConstraintManager::Clear()
{
	for (size_t i = 0; i < m_LinC.size(); ++i) delete m_LinC[i];
	m_LinC.clear();
}

//-----------------------------------------------------------------------------
FELinearConstraintManager::~FELinearConstraintManager()
{
	Clear();
}

//-----------------------------------------------------------------------------
void FELinearConstraintManager::CopyFrom(const FELinearConstraintManager& lcm)
{
	Clear();
	for (int i=0; i<lcm.LinearConstraints(); ++i)
	{
		FELinearConstraint* lc = fecore_alloc(FELinearConstraint, m_fem);
		lc->CopyFrom(&(const_cast<FELinearConstraint&>(lcm.LinearConstraint(i))));
		m_LinC.push_back(lc);
	}
	InitTable();
}

//-----------------------------------------------------------------------------
void FELinearConstraintManager::AddLinearConstraint(FELinearConstraint* lc)
{
	m_LinC.push_back(lc);
}

//-----------------------------------------------------------------------------
int FELinearConstraintManager::LinearConstraints() const
{
	return (int)m_LinC.size();
}

//-----------------------------------------------------------------------------
const FELinearConstraint& FELinearConstraintManager::LinearConstraint(int i) const
{
	return *m_LinC[i];
}

//-----------------------------------------------------------------------------
FELinearConstraint& FELinearConstraintManager::LinearConstraint(int i)
{
	return *m_LinC[i];
}

//-----------------------------------------------------------------------------
//! remove a linear constraint
void FELinearConstraintManager::RemoveLinearConstraint(int i)
{
	FELinearConstraint& lc = *m_LinC[i];
	if (lc.IsActive()) lc.Deactivate();
	m_LinC.erase(m_LinC.begin() + i);
}

//-----------------------------------------------------------------------------
void FELinearConstraintManager::Serialize(DumpStream& ar)
{
	if (ar.IsShallow()) return;

	if (ar.IsSaving())
	{
		ar << m_LinC;

		int nr = m_LCT.rows();
		int nc = m_LCT.columns();
		ar << nr << nc;
		if (nr*nc > 0)
		{
			ar.write(&m_LCT(0,0), sizeof(int), nr*nc);
		}
	}
	else
	{
		FEModel& fem = ar.GetFEModel();

		// linear constraints
		ar >> m_LinC;

		int nr, nc;
		ar >> nr >> nc;
		if (nr*nc > 0)
		{
			m_LCT.resize(nr, nc);
			ar.read(&m_LCT(0,0), sizeof(int), nr*nc);
		}

		// rebuild the resolved (flattened) constraints
		ResolveConstraints();
		m_up.assign(m_LinC.size(), 0.0);
	}
}


//-----------------------------------------------------------------------------
void FELinearConstraintManager::BuildMatrixProfile(FEGlobalMatrix& G)
{
	int nlin = (int)m_LinC.size();
	if (nlin == 0) return;

	FEAnalysis* pstep = m_fem->GetCurrentStep();
	FEMesh& mesh = m_fem->GetMesh();

	// Add linear constraints to the profile
	// TODO: we need to add a function build_add(lmi, lmj) for
	// this type of "elements". Now we allocate too much memory
	vector<int> lm, elm;

	// do the cross-term
	// TODO: I have to make this easier. For instance,
	// keep a list that stores for each node the list of
	// elements connected to that node.
	// loop over all solid elements
	for (int nd = 0; nd<pstep->Domains(); ++nd)
	{
		FEDomain& dom = *pstep->Domain(nd);
		for (int i = 0; i<dom.Elements(); ++i)
		{
			FEElement& el = dom.ElementRef(i);
			dom.UnpackLM(el, elm);
			int ne = (int)elm.size();

			// keep a list of the constraints this element connects to
			vector<int> constraintList;

			// see if this element connects to the 
			// parent node of a linear constraint ...
			int m = el.Nodes();
			for (int j = 0; j<m; ++j)
			{	
				int ncols = m_LCT.columns();
				for (int k = 0; k<ncols; ++k)
				{
					int n = m_LCT(el.m_node[j], k);
					if (n >= 0)
					{
						// ... it does so we need to connect the 
						// element to the linear constraint
						const vector<ResolvedDof>& cl = m_childList[n];
						constraintList.push_back(n);
						
						int ns = (int)cl.size();

						lm.resize(ne + ns);
						for (int l = 0; l<ne; ++l) lm[l] = elm[l];

						for (int l = 0; l<ns; ++l) 
						{
							lm[ne + l] = mesh.Node(cl[l].node).m_ID[cl[l].dof];
						}

						G.build_add(lm);
					}
				}
			}

			// This replaces the commented out section below, which sets up the connectivity 
			// for the constraint block of the stiffness matrix. 
			// The problem is that this will only work for linear constraints that are connected
			// the element, so not for constraints connected to contact "elements". Howerver, I
			// don't think this was working anyway, so this is okay for now.
			// TODO: Replace this with a more generic algorithm that looks at the matrix profile 
			// directly instead of element by element. 
			if (constraintList.empty() == false)
			{
				// do the constraint term
				int n = 0;
				for (int i = 0; i<constraintList.size(); ++i) n += (int)m_childList[constraintList[i]].size();
				lm.resize(n);
				n = 0;
				for (int i = 0; i<constraintList.size(); ++i)
				{
					const vector<ResolvedDof>& cl = m_childList[constraintList[i]];
					for (const ResolvedDof& sj : cl)
					{
						lm[n++] = mesh.Node(sj.node).m_ID[sj.dof];
					}
				}
				G.build_add(lm);
			}
		}
	}

	// do the constraint term
	// NOTE: This block was replaced by the section above which reduces the size
	// of the stiffness matrix, but might be less generic (altough not entirely sure
	// about that). 
/*	vector<FELinearConstraint>::iterator ic = m_LinC.begin();
	int n = 0;
	for (int i = 0; i<nlin; ++i, ++ic) n += (int) ic->m_childDof.size();
	lm.resize(n);
	ic = m_LinC.begin();
	n = 0;
	for (int i = 0; i<nlin; ++i, ++ic)
	{
		int ni = (int)ic->m_childDof.size();
		vector<FELinearConstraintDOF>::iterator is = ic->m_childDof.begin();
		for (int j = 0; j<ni; ++j, ++is) 
		{
			int neq = mesh.Node(is->node).m_ID[is->dof];
			lm[n++] = neq;
		}
	}
	G.build_add(lm);
*/
}

//-----------------------------------------------------------------------------
//! This function initializes the linear constraint table (LCT). This table
//! contains for each dof the linear constraint it belongs to. (or -1 if it is
//! not constraint)
bool FELinearConstraintManager::Initialize()
{
	int nlin = LinearConstraints();
	if (nlin == 0) return true;

	for (int i = 0; i < nlin; ++i)
	{
		FELinearConstraint& lci = *m_LinC[i];
		if (lci.Init() == false) return false;
	}

	return true;
}

void FELinearConstraintManager::PrepStep()
{
	FEMesh& mesh = m_fem->GetMesh();


	if (m_up.size() != m_LinC.size()) m_up.assign(m_LinC.size(), 0.0);

	for (int i=0; i<m_LinC.size(); ++i)
	{
		FELinearConstraint& lc = *m_LinC[i];
		if (lc.IsActive() && (i < (int)m_childList.size()))
		{
			FENode& node = mesh.Node(lc.GetParentNode());
			double u = node.get(lc.GetParentDof());

			double v = 0;
			for (const ResolvedDof& dofj : m_childList[i])
			{
				FENode& nj = mesh.Node(dofj.node);
				v += dofj.Value() * nj.get(dofj.dof);
			}

			m_up[i] = v + ResolvedOffset(i) - u;
		}
	}
}

void FELinearConstraintManager::InitTable()
{
	FEMesh& mesh = m_fem->GetMesh();

	// create the linear constraint table
	DOFS& fedofs = m_fem->GetDOFS();
	int MAX_NDOFS = fedofs.GetTotalDOFS();
	m_LCT.resize(mesh.Nodes(), MAX_NDOFS, -1);
	m_LCT.set(-1);

	vector<FELinearConstraint*>::iterator ic = m_LinC.begin();
	int nlin = LinearConstraints();
	for (int i = 0; i<nlin; ++i, ++ic)
	{
		FELinearConstraint& lc = *(*ic);
		if (lc.IsActive())
		{
			int n = lc.GetParentNode();
			int m = lc.GetParentDof();

			m_LCT(n, m) = i;
		}
	}

	// flatten chained constraints
	ResolveConstraints();
}

//-----------------------------------------------------------------------------
// This gets called during model activation, i.e. activation of permanent model components.
bool FELinearConstraintManager::Activate()
{
	int nlin = LinearConstraints();
	if (nlin == 0) return true;

	// initialize the lookup table
	InitTable();

	// chained constraints (a child dof that is the parent dof of another
	// constraint) are flattened by ResolveConstraints, but cycles are not allowed
	if (m_resolveError) return false;

	// set the prescribed value array
	m_up.assign(m_LinC.size(), 0.0);
	if (m_LinC.size())
	{
		vector<FELinearConstraint*>::iterator il = m_LinC.begin();
		for (int l = 0; l<(int)m_LinC.size(); ++l, ++il) 
		{
			if ((*il)->IsActive()) (*il)->Activate();
		}
	}

	return true;
}

//-----------------------------------------------------------------------------
// A child dof of a linear constraint may itself be the parent dof of another
// active linear constraint, e.g. when adaptive refinement places a hanging node
// on an edge whose end node is also hanging. Such a child dof has no equation,
// so the constraint is expressed in terms of free dofs by substituting the
// child's own constraint (recursively):
//   u_p = sum_c a_c u_c + d,  u_c = sum_k b_k u_k + e  =>  u_p = ... + a_c*(sum_k b_k u_k + e)
// The resolved child lists and offsets are stored here, and the stored linear
// constraints are left untouched, so that they remain valid when a constraint
// in the chain is removed (e.g. when a hanging node is no longer hanging).
// The coefficients and offsets may depend on time (load curves), so the resolved
// lists store pointers to the coefficients, which are multiplied when used.
// Returns false (and logs an error) if the constraints form a cycle.
bool FELinearConstraintManager::ResolveConstraints()
{
	const int nlin = LinearConstraints();
	m_childList.assign(nlin, vector<ResolvedDof>());
	m_offsetTerms.assign(nlin, vector<ResolvedOffsetTerm>());
	m_resolveError = false;
	int nsubs = 0;

	// 0 = not resolved, 1 = being resolved, 2 = resolved
	vector<int> state(nlin, 0);
	vector<int> stack;	// constraints being resolved (to report cycles)
	const int nrows = m_LCT.rows();
	const int ncols = m_LCT.columns();

	// depth-first resolution
	std::function<bool(int)> resolve = [&](int i) -> bool
	{
		if (state[i] == 2) return true;
		if (state[i] == 1)
		{
			// report the parent dofs of the constraints in the cycle
			std::string s;
			size_t k0 = 0;
			for (size_t k = 0; k < stack.size(); ++k) if (stack[k] == i) k0 = k;
			for (size_t k = k0; k < stack.size(); ++k)
			{
				const FELinearConstraint& lk = *m_LinC[stack[k]];
				s += "node " + std::to_string(lk.GetParentNode() + 1) + " (dof " + std::to_string(lk.GetParentDof()) + ") -> ";
			}
			s += "node " + std::to_string(m_LinC[i]->GetParentNode() + 1);
			feLogErrorEx(m_fem, "Linear constraints form a cycle:\n%s", s.c_str());
			return false;
		}
		state[i] = 1;
		stack.push_back(i);

		FELinearConstraint& lc = *m_LinC[i];
		vector<ResolvedDof>& cl = m_childList[i];
		vector<ResolvedOffsetTerm>& ot = m_offsetTerms[i];
		ot.push_back({ i, {} });

		FELinearConstraint::dof_iterator it = lc.begin();
		for (int k = 0; k < (int)lc.Size(); ++k, ++it)
		{
			FELinearConstraintDOF& c = *(*it);
			int l = -1;
			if ((c.node >= 0) && (c.node < nrows) && (c.dof >= 0) && (c.dof < ncols)) l = m_LCT(c.node, c.dof);
			if (l < 0) cl.push_back({ c.node, c.dof, { &c.val } });
			else
			{
				// the child dof is constrained: substitute its constraint
				if (resolve(l) == false) return false;
				for (const ResolvedDof& d : m_childList[l])
				{
					ResolvedDof r = d;
					r.coef.insert(r.coef.begin(), &c.val);
					cl.push_back(r);
				}
				for (const ResolvedOffsetTerm& t : m_offsetTerms[l])
				{
					ResolvedOffsetTerm r = t;
					r.coef.insert(r.coef.begin(), &c.val);
					ot.push_back(r);
				}
				nsubs++;
			}
		}

		state[i] = 2;
		stack.pop_back();
		return true;
	};

	for (int i = 0; i < nlin; ++i)
	{
		if (m_LinC[i]->IsActive() && (resolve(i) == false))
		{
			m_resolveError = true;
			return false;
		}
	}
	if (nsubs > 0) feLogEx(m_fem, "\tChained linear constraints resolved : %d\n", nsubs);
	return true;
}

//-----------------------------------------------------------------------------
// the (current) offset of the resolved constraint i
double FELinearConstraintManager::ResolvedOffset(int i) const
{
	double off = 0.0;
	for (const ResolvedOffsetTerm& t : m_offsetTerms[i])
	{
		double w = 1.0;
		for (const double* c : t.coef) w *= *c;
		off += w * m_LinC[t.lc]->GetOffset();
	}
	return off;
}

//-----------------------------------------------------------------------------
// Returns true if any of the nodes in en is the parent node of an active linear
// constraint. This is used to skip the (many) elements that are not affected.
bool FELinearConstraintManager::HasConstrainedNode(const vector<int>& en) const
{
	const int nrows = m_LCT.rows();
	const int ncols = m_LCT.columns();
	for (int n : en)
	{
		if ((n < 0) || (n >= nrows)) continue;
		for (int k = 0; k < ncols; ++k)
			if (m_LCT(n, k) >= 0) return true;
	}
	return false;
}

//-----------------------------------------------------------------------------
// Element vectors and matrices store, for each node, the dofs in the order of the
// dof list of the domain (or surface) that assembled them. That order need not
// match the global dof indices: fluid elements, for instance, store wx, wy, wz, ef,
// which are not global dofs 0..3. This function finds the global dof index of each
// of the ndn dof slots of a node. A slot is identified from the equation number it
// carries on any node of the element, since an equation number (or prescribed-dof
// code) belongs to exactly one dof of a node. The parent dof of a linear constraint
// carries no equation number (-1), so it is identified from the other nodes.
// A slot that is -1 on all nodes of the element (fixed, inactive or constrained
// on every node) cannot be identified and is set to -1. Such a slot is skipped by
// the assembly, which only loses contributions in the unusual case where the dof
// is fixed on every node of the element, but free on a child node outside it.
void FELinearConstraintManager::ElementDofMap(const vector<int>& en, const vector<int>& lm, int ndn, vector<int>& dofs) const
{
	FEMesh& mesh = m_fem->GetMesh();
	const int nodes = (int)en.size();
	dofs.assign(ndn, -1);
	for (int k = 0; k < ndn; ++k)
	{
		for (int n = 0; n < nodes; ++n)
		{
			int i = n * ndn + k;
			if ((en[n] < 0) || (i >= (int)lm.size()) || (lm[i] == -1)) continue;

			const vector<int>& id = mesh.Node(en[n]).m_ID;
			for (int d = 0; d < (int)id.size(); ++d)
			{
				if (id[d] == lm[i]) { dofs[k] = d; break; }
			}
			if (dofs[k] >= 0) break;
		}
	}
}

//-----------------------------------------------------------------------------
// Returns the linear constraint of element-local dof i, or -1 if it is not the
// parent dof of a linear constraint.
int FELinearConstraintManager::LocalConstraint(const vector<int>& en, const vector<int>& dofs, int i) const
{
	const int ndn = (int)dofs.size();
	if (ndn == 0) return -1;
	int nodei = i / ndn;
	if (nodei >= (int)en.size()) return -1;
	int node = en[nodei];
	int dof = dofs[i % ndn];
	if ((node < 0) || (node >= m_LCT.rows()) || (dof < 0) || (dof >= m_LCT.columns())) return -1;
	return m_LCT(node, dof);
}

//-----------------------------------------------------------------------------
void FELinearConstraintManager::AssembleResidual(vector<double>& R, vector<int>& en, vector<int>& elm, vector<double>& fe)
{
	if (en.empty() || !HasConstrainedNode(en)) return;

	FEMesh& mesh = m_fem->GetMesh();

	int ndof = (int)fe.size();
	int ndn = ndof / (int)en.size();

	// global dof index of each dof slot of the element's nodes
	vector<int> dofs;
	ElementDofMap(en, elm, ndn, dofs);

	// loop over all degrees of freedom of this element
	for (int i = 0; i<ndof; ++i)
	{
		// see if this dof belongs to a linear constraint
		int l = LocalConstraint(en, dofs, i);
		if (l >= 0)
		{
			assert(elm[i] == -1);

			// now loop over all (resolved) child dofs and
			// add the contribution to the residual
			for (const ResolvedDof& cj : m_childList[l])
			{
				int I = mesh.Node(cj.node).m_ID[cj.dof];
				if (I >= 0)
				{
					double A = cj.Value();
#pragma omp atomic
					R[I] += A*fe[i];
				}
			}
		}
	}
}

//-----------------------------------------------------------------------------
void FELinearConstraintManager::AssembleStiffness(FEGlobalMatrix& G, vector<double>& R, vector<double>& ui, const vector<int>& en, const vector<int>& lmi, const vector<int>& lmj, const matrix& ke)
{
	FEMesh& mesh = m_fem->GetMesh();

	// make sure we have a node list
	// (rigid matrices will not have the node list set and therefore should be ignored, since
	// you cannot use rigid nodes in linear constraints)
	if (en.size() == 0) return;
	if (!HasConstrainedNode(en)) return;

	int nrows = ke.rows();
	int ncols = ke.columns();
	int ndni = nrows / (int)en.size();
	int ndnj = ncols / (int)en.size();

	// global dof index of each dof slot of the element's nodes,
	// for the rows and for the columns
	vector<int> dofi, dofj;
	ElementDofMap(en, lmi, ndni, dofi);
	ElementDofMap(en, lmj, ndnj, dofj);

	SparseMatrix& K = *(&G);

	// loop over all stiffness components 
	// and correct for linear constraints
	for (int i = 0; i<nrows; ++i)
	{
		int li = LocalConstraint(en, dofi, i);
		for (int j = 0; j < ncols; ++j)
		{
			int lj = LocalConstraint(en, dofj, j);
			if ((li >= 0) && (lj < 0))
			{
				// dof i is constrained
				assert(lmi[i] == -1);

				for (const ResolvedDof& ci : m_childList[li])
				{
					int I = mesh.Node(ci.node).m_ID[ci.dof];
					int J = lmj[j];
					double kij = ci.Value()*ke[i][j];
					if ((J >= 0) && (I >= 0)) K.add(I, J, kij);
					else
					{
						// adjust for prescribed dofs
						J = -J - 2;
						if ((J >= 0) && (I >= 0)) R[I] -= kij*ui[J];
					}
				}
			}
			else if ((lj >= 0) && (li < 0))
			{
				// dof j is constrained
				assert(lmj[j] == -1);

				for (const ResolvedDof& cj : m_childList[lj])
				{
					int I = lmi[i];
					int J = mesh.Node(cj.node).m_ID[cj.dof];
					double kij = cj.Value()*ke[i][j];
					if ((J >= 0) && (I >= 0)) K.add(I, J, kij);
					else
					{
						// adjust for prescribed dofs
						J = -J - 2;
						if ((J >= 0) && (I >= 0)) R[I] -= kij*ui[J];
					}
				}

				// adjust right-hand side for inhomogeneous linear constraints
				if (ResolvedOffset(lj) != 0.0)
				{
					double ri = ke[i][j] * m_up[lj];
					int I = lmi[i];
					if (I >= 0) R[I] -= ri;
				}
			}
			else if ((li >= 0) && (lj >= 0))
			{
				// both dof i and j are constrained
				assert(lmi[i] == -1);
				assert(lmj[j] == -1);

				for (const ResolvedDof& ci : m_childList[li])
				{
					for (const ResolvedDof& cj : m_childList[lj])
					{
						int I = mesh.Node(ci.node).m_ID[ci.dof];
						int J = mesh.Node(cj.node).m_ID[cj.dof];
						double kij = ke[i][j] * ci.Value()*cj.Value();

						if ((J >= 0) && (I >= 0)) K.add(I, J, kij);
						else
						{
							// adjust for prescribed dofs
							J = -J - 2;
							if ((J >= 0) && (I >= 0)) R[I] -= kij*ui[J];
						}
					}
				}

				// adjust for inhomogeneous linear constraints
				if (ResolvedOffset(lj) != 0.0)
				{
					for (const ResolvedDof& ci : m_childList[li])
					{
						int I = mesh.Node(ci.node).m_ID[ci.dof];
						double ri = ci.Value() * ke[i][j] * m_up[lj];
						if (I >= 0) R[I] -= ri;
					}
				}
			}
		}
	}
}

//-----------------------------------------------------------------------------
// This updates the nodal degrees of freedom of the parent nodes.
void FELinearConstraintManager::Update()
{
	FEMesh& mesh = m_fem->GetMesh();


	int nlin = LinearConstraints();
	for (int n = 0; n<nlin; ++n)
	{
		FELinearConstraint& lc = LinearConstraint(n);
		if (lc.IsActive() && (n < (int)m_childList.size()))
		{
			// evaluate the linear constraint, using the resolved child dofs,
			// which are not parent dofs of other constraints
			double d = 0;
			for (const ResolvedDof& cj : m_childList[n])
			{
				FENode& childNode = mesh.Node(cj.node);
				d += cj.Value() * childNode.get(cj.dof);
			}

			// assign to parent node
			FENode& parentNode = mesh.Node(lc.GetParentNode());
			parentNode.set(lc.GetParentDof(), d + ResolvedOffset(n));
		}
	}

	m_up.assign(m_LinC.size(), 0.0);
}
