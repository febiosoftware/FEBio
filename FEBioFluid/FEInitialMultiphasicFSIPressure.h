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
#pragma once
#include <FECore/FEInitialCondition.h>
#include "febiofluid_api.h"

//-----------------------------------------------------------------------------
//! Initial condition for the fluid dilatation of a multiphasic-FSI mixture, registered as
//! "initial actual fluid pressure". The prescribed value is the ACTUAL fluid pressure p; the effective pressure is p~ = p - R T Phi sum_k kappa_k c~_k
//! (as in the multiphasic-FSI pressure BC), with kappa_k the electroneutral partition
//! coefficients evaluated from the nodal effective concentrations (which must be initialized
//! before this condition, i.e., listed before it). With "bath" the partition coefficients are 1
//! (the nodal c~ are then bath concentrations).
class FEBIOFLUID_API FEInitialMultiphasicFSIPressure : public FENodalIC
{
public:
    FEInitialMultiphasicFSIPressure(FEModel* fem);
    bool Init() override;
    void Activate() override;
    void GetNodalValues(int inode, std::vector<double>& values) override;
    void Serialize(DumpStream& ar) override;

protected:
    FEParamDouble   m_Pdata;
    bool            m_bbath;
    std::vector<double> m_e;
    double  m_Rgas, m_Tabs;
    int     m_dofC;
    bool    m_beffective;   //!< true: the prescribed value is the effective pressure (no osmotic conversion)

    DECLARE_FECORE_CLASS();
};

//-----------------------------------------------------------------------------
//! Initial condition "initial fluid pressure": as in the other FEBio modules, the prescribed value is the
//! EFFECTIVE fluid pressure p~, from which the fluid dilatation follows through the fluid's equation of state.
class FEBIOFLUID_API FEInitialMultiphasicFSIEffectivePressure : public FEInitialMultiphasicFSIPressure
{
public:
    FEInitialMultiphasicFSIEffectivePressure(FEModel* fem);

    DECLARE_FECORE_CLASS();
};
