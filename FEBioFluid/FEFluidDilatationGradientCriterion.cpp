/*This file is part of the FEBio source code and is licensed under the MIT license
listed below.

See Copyright-FEBio.txt for details.

Copyright (c) 2026 University of Utah, The Trustees of Columbia University in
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
#include "FEFluidDilatationGradientCriterion.h"
#include "FEFluidMaterialPoint.h"
#include <FECore/FEModel.h>
#include <FECore/FEMesh.h>
#include <FECore/FEDomain.h>
#include <FECore/FEElementSet.h>
#include <FECore/FEElemElemList.h>
#include <math.h>

BEGIN_FECORE_CLASS(FEFluidDilatationGradientCriterion, FEMeshAdaptorCriterion)
END_FECORE_CLASS();

FEFluidDilatationGradientCriterion::FEFluidDilatationGradientCriterion(FEModel* fem) : FEMeshAdaptorCriterion(fem)
{
}

FEMeshAdaptorSelection FEFluidDilatationGradientCriterion::GetElementSelection(FEElementSet* elemSet)
{
	FEMesh& mesh = GetFEModel()->GetMesh();
	const int NE = mesh.Elements();

	// element-averaged volume ratio J = 1 + ef, in the element order of FEElemElemList
	std::vector<double> Jav(NE, 0.0);
	std::vector<bool> valid(NE, false);
	int n = 0;
	for (int i = 0; i < mesh.Domains(); ++i)
	{
		FEDomain& dom = mesh.Domain(i);
		for (int j = 0; j < dom.Elements(); ++j, ++n)
		{
			FEElement& el = dom.ElementRef(j);
			if (el.isActive() == false) continue;
			int nint = el.GaussPoints(), nv = 0;
			double J = 0.0;
			for (int k = 0; k < nint; ++k)
			{
				FEFluidMaterialPoint* fp = el.GetMaterialPoint(k)->ExtractData<FEFluidMaterialPoint>();
				if (fp) { J += 1.0 + fp->m_ef; nv++; }
			}
			if (nv > 0) { Jav[n] = J / nv; valid[n] = true; }
		}
	}

	// element-element connectivity
	FEElemElemList EEL;
	EEL.Create(&mesh);

	FEMeshAdaptorSelection selection;
	n = 0;
	for (int i = 0; i < mesh.Domains(); ++i)
	{
		FEDomain& dom = mesh.Domain(i);
		for (int j = 0; j < dom.Elements(); ++j, ++n)
		{
			FEElement& el = dom.ElementRef(j);
			if (valid[n] == false) continue;
			if (elemSet && (elemSet->Contains(el) == false)) continue;

			// largest jump in J to a face neighbor
			double dJ = 0.0;
			int nf = el.Faces();
			for (int k = 0; k < nf; ++k)
			{
				int m = EEL.NeighborIndex(n, k);
				if ((m >= 0) && valid[m])
				{
					double d = fabs(Jav[m] - Jav[n]);
					if (d > dJ) dJ = d;
				}
			}
			selection.push_back(el.GetID(), dJ);
		}
	}

	return selection;
}
