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
//! Natural (open) outflow condition for the mixture mass balance in fluid-FSI,
//! biphasic-FSI and multiphasic-FSI analyses. The mass balance is integrated by parts,
//! so on a boundary where the fluid dilatation is free the normal flux w.n defaults
//! to zero. This load evaluates the boundary term from the current relative fluid
//! velocity (flux) w on the deforming boundary, at t_(n+alpha_f):
//!     R_a = int N_a w.n da ,
//! and it is linearized with respect to both w and the solid displacement u.
class FEBIOFLUID_API FEFluidFSINaturalFlux : public FESurfaceLoad
{
public:
    FEFluidFSINaturalFlux(FEModel* pfem);

    void LoadVector(FEGlobalVector& R) override;
    void StiffnessMatrix(FELinearSystem& LS) override;
    void Serialize(DumpStream& ar) override;
    bool Init() override;

protected:
    vec3d FluidVelocity(FESurfaceMaterialPoint& mp, double alpha);

protected:
    FEDofList   m_dofU;     //!< solid displacement
    FEDofList   m_dofW;     //!< relative fluid velocity
    FEDofList   m_dofEF;    //!< fluid dilatation
    FEDofList   m_dofUW;    //!< displacement and relative fluid velocity (columns of the tangent)

    DECLARE_FECORE_CLASS();
};
