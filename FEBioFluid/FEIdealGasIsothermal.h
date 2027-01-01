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
#include "FEElasticFluid.h"
#include "febiofluid_api.h"

//-----------------------------------------------------------------------------
//! Ideal gas under isothermal conditions.

class FEBIOFLUID_API FEIdealGasIsothermal : public FEElasticFluid
{
public:
    FEIdealGasIsothermal(FEModel* pfem);
    
public:
    //! initialization
    bool Init() override;
    
    //! Serialization
    void Serialize(DumpStream& ar) override;

    //! elastic pressure
    double Pressure(FEMaterialPoint& mp) override;
    double Pressure(const double e, const double T = 0);
    
    //! tangent of elastic pressure with respect to strain J
    double Tangent_Strain(FEMaterialPoint& mp) override;
    
    //! 2nd tangent of elastic pressure with respect to strain J
    double Tangent_Strain_Strain(FEMaterialPoint& mp) override;

    //! specific free energy
    double SpecificFreeEnergy(FEMaterialPoint& mp) override;
    
    //! specific entropy (relative to the ambient state)
    double SpecificEntropy(FEMaterialPoint& mp) override;

    //! specific internal energy
    double SpecificInternalEnergy(FEMaterialPoint& mp) override;

    double SpecificStrainEnergy(FEMaterialPoint& mp) override { return SpecificFreeEnergy(mp); }

    double Tangent_Temperature(FEMaterialPoint&) override { return 0; }
    double Tangent_Temperature_Temperature(FEMaterialPoint&) override { return 0; }
    double Tangent_Strain_Temperature(FEMaterialPoint&) override { return 0; }
    double IsochoricSpecificHeatCapacity(FEMaterialPoint&) override { return 0; }
    double IsobaricSpecificHeatCapacity(FEMaterialPoint&) override { return 0; }
    double Tangent_cv_Strain(FEMaterialPoint&) override { return 0; }
    double Tangent_cv_Temperature(FEMaterialPoint&) override { return 0; }
    
    //! invert effective pressure-dilatation relation
    bool Dilatation(const double T, const double p, double& e) override;
    
    double ReferentialDensity() const { return m_rhor; }
    
public:
    double      m_M = 0;    //!< molar mass
    double      m_Pr = 0;   //!< ambient pressure
    double      m_Tr = 0;   //!< ambient temperature
    double      m_R = 0;    //!< universal gas constant

private:
    double  m_rhor = 0;     //!< calculated referential mass density
    
    // declare parameter list
    DECLARE_FECORE_CLASS();
};
