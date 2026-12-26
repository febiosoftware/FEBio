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
#include "FEDataGenerator.h"
#include "FEDofList.h"

class FESurface;

class FECORE_API FEParabolicMap : public FEFaceDataGenerator
{
public:
	FEParabolicMap(FEModel* fem);

	~FEParabolicMap();

	FEDataMap* Generate() override;

	void SetDOFConstraint(const FEDofList& dofs);

	//! Generate a smooth plug profile instead of a parabolic one.
	//! The argument is the boundary layer thickness, as a fraction of the
	//! half-width h of the surface (the largest distance from a surface node to its
	//! constrained boundary, i.e. the channel half-width or the pipe radius). The profile
	//! reaches 99% of its plug value at this distance from a flat wall. Zero (default)
	//! gives the parabolic profile.
	void SetSmoothPlug(double blfraction);

private:
	double	m_scale;
	double	m_blfrac;	//!< boundary layer thickness fraction (0 = parabolic)

	FEDofList	m_dofs;

	DECLARE_FECORE_CLASS();
};
