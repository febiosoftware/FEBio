/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2020 University of Utah, The Trustees of Columbia University in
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
#include <vector>
#include <utility>
#include <FECore/FESurfaceLoad.h>
#include "FEFluidSolutes.h"
class FEMultiphasicFSI;

//-----------------------------------------------------------------------------
//! FEMultiphasicFSISoluteBackflowStabilization is a fluid surface where solute
//! concentration is maintained constant when the fluid velocity normal to the
//! surface is inward. At outflow nodes the concentration dof stays open and the
//! convective effective solute flux across the surface is added to the residual (the
//! multiphasic-FSI solute equation is in conservative form, so this boundary term
//! is needed for the solute to leave the domain). For charged mixtures the effective flux
//! includes the convective flux of all charged solutes, weighted by the penalty.
//!
class FEBIOFLUID_API FEMultiphasicFSISoluteBackflowStabilization : public FESurfaceLoad
{
public:
    //! constructor
    FEMultiphasicFSISoluteBackflowStabilization(FEModel* pfem);
    
    //! calculate stiffness of the convective outflow flux
    void StiffnessMatrix(FELinearSystem& LS) override;
    
    //! calculate load vector (convective outflow flux)
    void LoadVector(FEGlobalVector& R) override;
    
    //! set the dilatation
    void Update() override;
    
    //! evaluate flow rate
    void MarkBackFlow();
    
    //! initialize
    bool Init() override;
    
    //! activate
    void Activate() override;
    
    //! serialization
    void Serialize(DumpStream& ar) override;
    
private:
    //! data needed to evaluate the convective outflow flux of this solute
    struct OutflowData {
        FEMultiphasicFSI* pmat = nullptr;
        FEElement* pe = nullptr;
        int sid = -1;
        double penalty = 0;
        std::vector<mat3ds> Dd0;    //!< element-averaged D_b/d0_b of each solute
        std::vector<int> cdof;      //!< concentration dof of each solute
        std::vector<int> z;         //!< charge number of each solute
        double J = 1;               //!< element-averaged relative volume
    };
    
    //! element-level setup
    bool OutflowSetup(FESurfaceElement& el, OutflowData& od);
    
    //! effective weights a_b of the actual concentrations, the actual concentrations c_b = kappa_b c~_b at an
    //! integration point (obtained from the interpolated nodal c~ and the electroneutrality solution, as in the
    //! volume) and their derivatives dc_b/dc~_j
    void OutflowState(FESurfaceElement& el, const double* H, OutflowData& od,
                      std::vector<double>& a, std::vector<double>& ca, std::vector<std::vector<double>>& dcdc);
    
private:
    int         m_sol;          //!< solute id
    FEDofList   m_dofW;
    FEDofList   m_dofCs;        //!< concentration dof of this solute
    FEDofList   m_dofWC;        //!< relative fluid velocity and concentration dofs of this solute
    int         m_dofC;
    vector<int> m_ndof;         //!< original status of the concentration dof of each surface node
    std::vector<double> m_vn0;   //!< normal velocity at the previous accepted evaluation
    std::vector<double> m_slope; //!< rate of change of the normal velocity at each node
    double      m_tv0 = -1e300;  //!< start time of the step at which m_vn0 was evaluated
    double      m_tlast;        //!< time at which backflow status was last evaluated
    
    DECLARE_FECORE_CLASS();
};
