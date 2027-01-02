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
#pragma once
#include <FECore/FEMeshAdaptorCriterion.h>
#include "febiofluid_api.h"

//-----------------------------------------------------------------------------
// Mesh adaptor criterion that flags elements across which the fluid volume
// ratio J = 1 + ef changes rapidly, such as elements straddling a shock.
// The element value is the largest jump in the element-averaged J between an
// element and its face neighbors. This is a discrete measure of |grad J| times
// the element size, so it is small where J varies smoothly on the scale of the
// mesh and large where the mesh does not resolve the variation of J.
// Element averages of J are used (not the nodal dilatation), since the nodal
// dilatation may carry spurious node-to-node oscillations that cancel out in
// the element averages.
class FEBIOFLUID_API FEFluidDilatationGradientCriterion : public FEMeshAdaptorCriterion
{
public:
	FEFluidDilatationGradientCriterion(FEModel* fem);

	FEMeshAdaptorSelection GetElementSelection(FEElementSet* elemSet) override;

	DECLARE_FECORE_CLASS();
};
