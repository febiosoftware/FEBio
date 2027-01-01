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
#include <FECore/FESurfaceLoad.h>
#include "febiofluid_api.h"

//-----------------------------------------------------------------------------
//! Natural (open) boundary for the fluid mass balance.
//! The mass balance of the fluid module is integrated by parts, so its natural
//! boundary condition is the normal volume flux v.n. A boundary with neither a
//! prescribed dilatation nor a flux load therefore has zero normal flux (it is a
//! wall for the mass balance even where the velocity is free). This load supplies
//! the flux from the current velocity, int N (v.n) da, which leaves the boundary
//! open: use it on supersonic outflow boundaries, where no dilatation (pressure)
//! may be prescribed.
class FEBIOFLUID_API FEFluidNaturalFlux : public FESurfaceLoad
{
public:
    FEFluidNaturalFlux(FEModel* pfem);

    bool Init() override;

    void LoadVector(FEGlobalVector& R) override;

    void StiffnessMatrix(FELinearSystem& LS) override;

    void Serialize(DumpStream& ar) override;

protected:
    vec3d FluidVelocity(FESurfaceMaterialPoint& mp, double alpha);

protected:
    FEDofList   m_dofW;
    FEDofList   m_dofEF;

    DECLARE_FECORE_CLASS();
};
