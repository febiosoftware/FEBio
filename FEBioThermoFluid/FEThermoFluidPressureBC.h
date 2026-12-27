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
#include <FECore/FEPrescribedBC.h>
#include <FECore/FEModelParam.h>
#include "febiothermofluid_api.h"

//-----------------------------------------------------------------------------
//! FEThermoFluidPressure is a thermofluid surface that has prescribed fluid pressure
//!
class FEBIOTHERMOFLUID_API FEThermoFluidPressureBC : public FEPrescribedSurface
{
public:
    //! constructor
    FEThermoFluidPressureBC(FEModel* pfem);

    //! set the dilatation
    void Update() override;

    //! evaluate the dilatation before the prescribed increment of a new time step is set
    void PrepStep(std::vector<double>& ui, bool brel = true) override;

    //! initialize
    bool Init() override;

    //! serialization
    void Serialize(DumpStream& ar) override;

public:
    // return the value for node i, dof j
    void GetNodalValues(int nodelid, std::vector<double>& val) override;

    // copy data from another class
    void CopyFrom(FEBoundaryCondition* pbc) override;
    
    FESurface* GetSurface() { return m_psurf; }

private:
    //! evaluate the nodal dilatations that produce the prescribed pressure (stored in m_e)
    void EvaluateDilatations();

private:
    FEParamDouble   m_p;       //!< prescribed fluid pressure
    vector<double>  m_e;
    bool            m_bvalid;   //!< m_e has been evaluated

private:
    double      m_Rgas;
    double      m_Tabs;

    int        m_dofEF;
    int        m_dofT;
    
    FESurface* m_psurf;

    DECLARE_FECORE_CLASS();
};
