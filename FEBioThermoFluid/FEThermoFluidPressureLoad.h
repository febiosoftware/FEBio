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
#include "FEThermoFluid.h"
#include <FECore/FESurfaceConstraint.h>
#include "febiothermofluid_api.h"

//-----------------------------------------------------------------------------
//! Enforce thermo-fluid pressure on a surface.

class FEBIOTHERMOFLUID_API FEThermoFluidPressureLoad : public FESurfaceConstraint
{
public:
    //! constructor
    FEThermoFluidPressureLoad(FEModel* pfem);
    
    //! destructor
    ~FEThermoFluidPressureLoad() {}
    
    //! assemble the constraint tangent
    void StiffnessMatrix(FELinearSystem& LS, const FETimeInfo& tp) override;
    
    //! assemble the constraint residual
    void LoadVector(FEGlobalVector& R, const FETimeInfo& tp) override;
    
    //! initialize
    bool Init() override;
    
    // allocate equations
    int InitEquations(int neq) override;
    
    //! serialization
    void Serialize(DumpStream& ar) override;

    //! augmentation
    bool Augment(int naug, const FETimeInfo& tp) override;
    
    // return the surface
    FESurface* GetSurface() override { return &m_surf; }

protected:
    void UnpackLM(vector<int>& lm, int n);
    
    // Build the matrix profile
    void BuildMatrixProfile(FEGlobalMatrix& M) override;
    
    void Update(const std::vector<double>& Ui, const std::vector<double>& ui) override;
    void UpdateIncrements(std::vector<double>& Ui, const std::vector<double>& ui) override;
    
    void PrepStep() override;

private:
    bool InitAutoPenalty();
    void UpdateAutoPenalty();
    double Penalty() const { return m_autoPenalty ? m_stepPenalty : m_eps; }

    vector<double>  m_nodalVolume;   //!< lumped reference volume of the elements adjoining the surface
    double          m_stepPenalty = 0.; //!< surface penalty, held constant during each step attempt
    
protected:
    int             m_dofT;
    int             m_dofEF;
    vector<int>     m_EQ;
    vector<double>  m_Lm, m_Lmp;
    FESurface       m_surf;
    vector<double>  m_pn;       //!< prescribed fluid pressure at nodes
    
    FEThermoFluid*    m_pfluid; //!< pointer to thermo-fluid material

public:
    FEParamDouble   m_p;        // prescribed pressure
    int             m_laugon;
    double          m_tol;
    double          m_eps;      //!< penalty coefficient, or dimensionless scale in auto mode
    bool            m_autoPenalty;
    int             m_naugmin;
    int             m_naugmax;

    DECLARE_FECORE_CLASS();
};
