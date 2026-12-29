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



#include "FEThermalPropLnJvirial.h"
#include "FEThermoFluidMaterialPoint.h"
#include <FEBioFluid/FEFluidMaterialPoint.h>
#include <FECore/log.h>

// define the material parameters
BEGIN_FECORE_CLASS(FEThermalPropLnJvirial, FEThermoFluidProperty)
    ADD_PARAMETER(m_var, "variable")->setLongName("expansion variable")->setEnums("lnJ\0J-1\0001/J-1\0");
    ADD_PROPERTY(m_coef[0] , "c0"   )->SetLongName("0th normalized viscosity coefficient");
    ADD_PROPERTY(m_coef[1] , "c1" , FEProperty::Optional)->SetLongName("1st normalized coefficient");
    ADD_PROPERTY(m_coef[2] , "c2" , FEProperty::Optional)->SetLongName("2nd normalized coefficient");
    ADD_PROPERTY(m_coef[3] , "c3" , FEProperty::Optional)->SetLongName("3rd normalized coefficient");
    ADD_PROPERTY(m_coef[4] , "c4" , FEProperty::Optional)->SetLongName("4th normalized coefficient");
    ADD_PROPERTY(m_coef[5] , "c5" , FEProperty::Optional)->SetLongName("5th normalized coefficient");
    ADD_PROPERTY(m_coef[6] , "c6" , FEProperty::Optional)->SetLongName("6th normalized coefficient");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! Constructor. 
FEThermalPropLnJvirial::FEThermalPropLnJvirial(FEModel* pfem) : FEThermoFluidProperty(pfem)
{
    for (int k=0; k<MAX_COEF; ++k) m_coef[k] = nullptr;
    m_var = LNJ;
    m_ncoef = 0;
    m_Tr = m_Pr = 0;
}

//-----------------------------------------------------------------------------
//! expansion variable z(J) and its derivative dz/dJ
void FEThermalPropLnJvirial::Variable(double J, double& z, double& dz) const
{
    switch (m_var) {
        case JM1 : z = J - 1;   dz = 1;          break;
        case INVJ: z = 1/J - 1; dz = -1/(J*J);   break;     // = rho/rhor - 1
        default  : z = log(J);  dz = 1/J;        break;
    }
}

bool FEThermalPropLnJvirial::Init()
{
    m_Tr = GetGlobalConstant("T");
    if (m_Tr <= 0) { feLogError("A positive referential absolute temperature T must be defined in Globals section"); return false; }

    // the expansion is c0 + c1 lnJ + ... + cn lnJ^n, with no gaps
    m_ncoef = 0;
    for (int k=0; k<MAX_COEF; ++k) if (m_coef[k]) m_ncoef = k+1;
    for (int k=0; k<m_ncoef; ++k) {
        if (m_coef[k] == nullptr) { feLogError("virial coefficient c%d is missing (highest is c%d)", k, m_ncoef-1); return false; }
        if (!m_coef[k]->Init()) return false;
    }
    if (m_ncoef < 1) { feLogError("At least one virial coefficient should be provided for the viscosity"); return false; }
    
    return true;
}

//-----------------------------------------------------------------------------
//! normalized property
double FEThermalPropLnJvirial::NormalizedProperty(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double That = (tf.m_T + m_Tr)/m_Tr;   // coefficients are functions of T/Tr
    double z, dz;
    Variable(1 + fp.m_ef, z, dz);
    double eta = 0, zk = 1;
    for (int k=0; k<m_ncoef; ++k, zk *= z) eta += m_coef[k]->value(That)*zk;
    
    return eta;
}

//-----------------------------------------------------------------------------
//! tangent of normalized property with respect to temperature
double FEThermalPropLnJvirial::Tangent_NormalizedProperty_Temperature(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double That = (tf.m_T + m_Tr)/m_Tr;   // coefficients are functions of T/Tr
    double z, dz;
    Variable(1 + fp.m_ef, z, dz);
    double detadT = 0, zk = 1;
    for (int k=0; k<m_ncoef; ++k, zk *= z) detadT += m_coef[k]->derive(That)*zk;
    
    return detadT/m_Tr;
}

//-----------------------------------------------------------------------------
//! tangent of normalized property with respect to volumetric strain (or J)
double FEThermalPropLnJvirial::Tangent_NormalizedProperty_Strain(FEMaterialPoint& mp)
{
    FEFluidMaterialPoint& fp = *mp.ExtractData<FEFluidMaterialPoint>();
    FEThermoFluidMaterialPoint& tf = *mp.ExtractData<FEThermoFluidMaterialPoint>();
    
    double That = (tf.m_T + m_Tr)/m_Tr;   // coefficients are functions of T/Tr
    double z, dz;
    Variable(1 + fp.m_ef, z, dz);
    double detadz = 0, zk = 1;
    for (int k=1; k<m_ncoef; ++k, zk *= z) detadz += k*m_coef[k]->value(That)*zk;
    
    return detadz*dz;
}
