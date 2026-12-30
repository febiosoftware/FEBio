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
#include "FEDomain.h"
#include "FEMaterial.h"
#include "DumpStream.h"
#include "FEMesh.h"
#include "FEGlobalMatrix.h"
#include <stdexcept>
#include <FECore/log.h>

//-----------------------------------------------------------------------------
FEDomain::FEDomain(int nclass, FEModel* fem) : FEMeshPartition(nclass, fem)
{
	m_matAxis = nullptr;
}

//-----------------------------------------------------------------------------
void FEDomain::SetMaterial(FEMaterial* pm)
{
	assert(pm);
	if (pm) pm->AddDomain(this);
}

//-----------------------------------------------------------------------------
void FEDomain::SetMatID(int mid)
{
	ForEachElement([=](FEElement& el) { el.SetMatID(mid); });
}

//-----------------------------------------------------------------------------
// This routine allocates the material point data for the element's integration points.
// Currently, this has to be called after the elements have been assigned a type (since this
// determines how many integration points an element gets). 
void FEDomain::CreateMaterialPointData()
{
	// This function is called before Init is called, so we need to do the 
	// initialization of the mat_axis here.
	if (m_matAxis) m_matAxis->Init();

	FEMaterial* pmat = GetMaterial();
	FEMesh* mesh = GetMesh();
	if (pmat) ForEachElement([=](FEElement& el) {

		vec3d r[FEElement::MAX_NODES];
		int ne = el.Nodes();
		for (int i = 0; i < ne; ++i) r[i] = mesh->Node(el.m_node[i]).m_r0;

		for (int k = 0; k < el.GaussPoints(); ++k)
		{
			FEMaterialPoint* mp = new FEMaterialPoint(pmat->CreateMaterialPointData());
			mp->m_Q = (m_matAxis ? m_matAxis->operator()(*mp) : mat3d::identity());
			mp->m_r0 = el.Evaluate(r, k);
			mp->m_rt = mp->m_r0;
			mp->m_index = k;
			el.SetMaterialPointData(mp, k);
		}
	});
}

//-----------------------------------------------------------------------------
// serialization
void FEDomain::Serialize(DumpStream& ar)
{
	FEMeshPartition::Serialize(ar);

	if (ar.IsShallow())
	{
		int NEL = Elements();
		for (int i = 0; i < NEL; ++i)
		{
			FEElement& el = ElementRef(i);
			el.Serialize(ar);
			int nint = el.GaussPoints();
			for (int j = 0; j < nint; ++j) el.GetMaterialPoint(j)->Serialize(ar);
		}
	}
	else
	{
		if (ar.IsSaving())
		{
			FEMaterial* mat = GetMaterial();
			ar << mat;

			int NEL = Elements();
			ar << NEL;
			for (int i = 0; i < NEL; ++i)
			{
				FEElement& el = ElementRef(i);
				el.Serialize(ar);
				int nint = el.GaussPoints();
				for (int j = 0; j < nint; ++j) el.GetMaterialPoint(j)->Serialize(ar);
			}
		}
		else
		{
			FEMaterial* pmat = 0;
			ar >> pmat;
			SetMaterial(pmat);

			FE_Element_Spec espec; // invalid element spec!

			int NEL = 0;
			ar >> NEL;
			Create(NEL, espec);
			for (int i = 0; i < NEL; ++i)
			{
				FEElement& el = ElementRef(i);
				el.Serialize(ar);
				int nint = el.GaussPoints();
				for (int j = 0; j < nint; ++j)
				{
					FEMaterialPoint* mp = new FEMaterialPoint(pmat->CreateMaterialPointData());
					el.SetMaterialPointData(mp, j);
					el.GetMaterialPoint(j)->Serialize(ar);
				}
			}
		}
	}
}

//-----------------------------------------------------------------------------
//! Unpack the LM data for an element of this domain
void FEDomain::UnpackLM(FEElement& el, vector<int>& lm)
{
	UnpackLM(el, GetDOFList(), lm);
}

//-----------------------------------------------------------------------------
//! Activate the domain
void FEDomain::Activate()
{
	Activate(GetDOFList());
}

//-----------------------------------------------------------------------------
void FEDomain::IncrementalUpdate(std::vector<double>& ui, bool finalFlag)
{

}

//-----------------------------------------------------------------------------
// This is the default packing method. 
// It stores all the degrees of freedom for the first node in the order defined
// by the DOF array, then for the second node, and so on. 
void FEDomain::UnpackLM(FEElement& el, const FEDofList& dof, vector<int>& lm)
{
	FEMesh* mesh = GetMesh();
	int N = el.Nodes();
	int ndofs = dof.Size();
	lm.resize(N*ndofs);
	for (int i = 0; i<N; ++i)
	{
		int n = el.m_node[i];
		FENode& node = mesh->Node(n);
		vector<int>& id = node.m_ID;
		for (int j = 0; j<ndofs; ++j) lm[i*ndofs + j] = id[dof[j]];
	}
}

//-----------------------------------------------------------------------------
void FEDomain::BuildMatrixProfile(FEGlobalMatrix& M)
{
	vector<int> elm;
	const int NE = Elements();
	for (int j = 0; j<NE; ++j)
	{
		FEElement& el = ElementRef(j);
		UnpackLM(el, elm);
		M.build_add(elm);
	}
}

//-----------------------------------------------------------------------------
void FEDomain::Activate(const FEDofList& dof)
{
	// get the number of degrees of freedom for this domain.
	const int ndofs = dof.Size();

	// activate all the degrees of freedom of this domain
	for (int i = 0; i<Nodes(); ++i)
	{
		FENode& node = Node(i);
		if (node.HasFlags(FENode::EXCLUDE) == false)
		{
			for (int j = 0; j<ndofs; ++j)
				if (dof[j] >= 0) node.set_active(dof[j]);
		}
	}
}

void FEDomain::InitMaterialPointData()
{
	FEMaterial* mat = GetMaterial();
	if (mat == nullptr)
	{
		throw std::runtime_error("FEDomain::InitMaterialPointData: no material assigned to domain");
	}

	std::exception_ptr eptr;
	ForEachMaterialPoint([&](FEMaterialPoint& mp) {

		try {
			// first, initialize the material point data itself
			mp.Init();

			// then, call the material's InitMaterialPointData function so it can do any additional initialization it needs to do
			mat->InitMaterialPointData(mp);
		}
		catch (...)
		{
#pragma omp critical
			{
				if (!eptr) eptr = std::current_exception();
			}
		}
	});

	if (eptr)
	{
		try {
			std::rethrow_exception(eptr);
		}
		catch (const std::exception& e) {
			feLogError("Failed to initialize material point data: %s", e.what());
			throw; // preserves the original exception
		}
		catch (...) {
			feLogError("Failed to initialize material point data: unknown exception");
			throw;
		}
	}
}
