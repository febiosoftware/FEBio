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
#include <FECore/FESurfaceMap.h>
#include <FECore/FEModelParam.h>
#include "febiofluid_api.h"

//-----------------------------------------------------------------------------
//! FEFluidNormalVelocity is a fluid surface that has a normal
//! velocity prescribed on it.  This routine simultaneously prescribes a
//! surface load and nodal prescribed velocities
class FEBIOFLUID_API FEFluidNormalVelocity : public FESurfaceLoad
{
public:
    //! constructor
    FEFluidNormalVelocity(FEModel* pfem);
    
    //! calculate traction stiffness (there is none)
    void StiffnessMatrix(FELinearSystem& LS) override {}
    
    //! calculate load vector
    void LoadVector(FEGlobalVector& R) override;
    
	//! serializatsion
	void Serialize(DumpStream& ar) override;
    
    //! set the velocity
    void Update() override;
    
    //! initialization
    bool Init() override;
    
    //! activate
    void Activate() override;
    
    //! parabolic velocity profile
    bool SetParabolicVelocity();

    //! rim pressure
    bool SetRimPressure();
    
    double ScalarLoad(FESurfaceMaterialPoint& mp) override;

private:
    double NormalVelocity(FESurfaceMaterialPoint& mp);

    //! material data needed to relate the actual fluid pressure to the
    //! fluid dilatation at the nodes of a surface facet
    struct FacetPressureData;
    bool GetFacetPressureData(FESurfaceElement& el, FacetPressureData& fd);

    //! actual fluid pressure at node j of facet el
    double NodalActualPressure(FESurfaceElement& el, int j, const FacetPressureData& fd);

    //! fluid dilatation at node j of facet el that produces the actual fluid pressure p
    bool NodalDilatation(FESurfaceElement& el, int j, const FacetPressureData& fd, double p, double& ef);

private:
    FEParamDouble	m_velocity;	//!< average velocity
    bool            m_brim;     //!< flag for setting rim pressure
    int             m_profile;  //!< velocity profile when m_bpar is set (0 = parabolic, 1 = smooth plug)
    double          m_blfrac;   //!< smooth plug boundary layer thickness (fraction of half-width)

    // obsolete parameters
    bool            m_bpv;      //!< flag for prescribing nodal values
    bool            m_bpar;

private:
    vector<vec3d>   m_nu;       //!< nodal normals
    vector<double>  m_VN;       //!< nodal values for velocity
    vector<int>     m_rim;      //!< list of nodes on the rim
    vector<double>  m_efrim;    //!< dilatation prescribed at the rim nodes (held during a time step)
    double          m_tlast;    //!< time at which the rim dilatations were last evaluated

	FEDofList	m_dofW;
    FEDofList   m_dofEF;
    int         m_dofT;     //!< temperature dof (thermofluids), or -1
    int         m_dofC;     //!< first concentration dof (fluid-solutes, multiphasic-FSI), or -1
    double      m_Rgas;     //!< universal gas constant
    double      m_Tabs;     //!< absolute temperature (for osmotic pressure)
    
    DECLARE_FECORE_CLASS();
};
