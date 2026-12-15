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
#include "FEFluid.h"

//-----------------------------------------------------------------------------
//! This surface load represents the traction applied on the solid at the
//! interface between a fluid and solid in an FSI analysis.
class FEBIOFLUID_API FEFluidFSITraction : public FESurfaceLoad
{
public:
    //! constructor
    FEFluidFSITraction(FEModel* pfem);
    
    //! calculate pressure stiffness
    void StiffnessMatrix(FELinearSystem& LS) override;
    
    //! calculate load vector
    void LoadVector(FEGlobalVector& R) override;
    
    //! serialize data
    void Serialize(DumpStream& ar) override;
    
    //! initialization
    bool Init() override;

	void Activate() override;

    //! Force the face orientation used at an interface with a solid domain.
    //!
    //! Activate() picks the orientation from whether the face has a second adjacent
    //! element: with one it assumes a free surface (t = 0, so t^s = -t^f) and flips
    //! the sign; with two it assumes an interface with a solid domain. At a tied,
    //! non-conforming interface the FSI face is geometrically exterior but physically
    //! an interface with a solid, so the flip is wrong. Call this after Activate() to
    //! impose the interface orientation regardless of the neighbour count.
    void SetInterfaceOrientation();

    //! Select the shell bottom face. Must be set before Init(), which forwards it to
    //! the surface. It also picks the dof set the traction is assembled onto
    //! (shell displacement rather than displacement), so setting the flag on the
    //! surface alone is not enough.
    void SetShellBottom(bool b) { m_bshellb = b; }

private:
	double GetFluidDilatation(FESurfaceMaterialPoint& mp, double alpha);
	mat3ds GetFluidStress(FESurfaceMaterialPoint& mp);
    
protected:
	vector<double>      m_s;        //!< scale factor
	vector<FEElement*>  m_elem;     //!< list of fluid-FSI elements

    // degrees of freedom
	FEDofList	m_dofU, m_dofSU, m_dofW;
    int		m_dofEF;
    
protected:
    bool                m_bshellb;  //!< flag for prescribing traction on shell bottom
    bool                m_btied;    //!< set to true when the FSI and solid meshes are congruent but non-continuous and joined by a tied
                                    //!< interface (e.g., tied-elastic); only used to check that such an interface exists. The traction
                                    //!< normal always points outward from the FSI domain (see Activate)
    
    DECLARE_FECORE_CLASS();
};
