/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2027 University of Utah, The Trustees of Columbia University in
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
#include "FEThermoFluidProperty.h"
#include "febiothermofluid_api.h"

//-----------------------------------------------------------------------------
//! Base class for the IAPWS transport properties of water. The property is
//! normalized by its value at the referential state (Tr, rhor), so the referential
//! viscosity mu or conductivity Kr of the parent material should be set to that value.
//! The density follows from the referential density of the thermo-fluid: rho = rhor/J.
//!
class FEBIOTHERMOFLUID_API FEIAPWSTransport : public FEThermoFluidProperty
{
public:
    FEIAPWSTransport(FEModel* pfem, const char* szparent);

    bool Init() override;
    void Serialize(DumpStream& ar) override;

    double NormalizedProperty(FEMaterialPoint& mp) override;
    double Tangent_NormalizedProperty_Temperature(FEMaterialPoint& mp) override;
    double Tangent_NormalizedProperty_Strain(FEMaterialPoint& mp) override;

protected:
    //! property in SI units at density rho (kg/m^3) and absolute temperature T, with its derivatives
    virtual void SIValue(double rho, double T, double& f, double& f_rho, double& f_T) const = 0;

    //! SI value of the model unit of this property
    virtual double SIUnit(double L, double M, double t) const = 0;

    //! name of this property, for messages
    virtual const char* PropertyName() const = 0;

private:
    //! normalized property and its derivatives with respect to J and T
    void Value(FEMaterialPoint& mp, double& f, double& f_J, double& f_T);

protected:
    const char* m_szparent; //!< name of the parent's referential property
    double  m_Tr;           //!< referential absolute temperature
    double  m_rhorSI;       //!< referential density (SI)
    double  m_ref;          //!< property at the referential state (SI)
};

//-----------------------------------------------------------------------------
//! IAPWS 2008 shear viscosity of water, normalized (for muhat)
class FEBIOTHERMOFLUID_API FEIAPWSViscosity : public FEIAPWSTransport
{
public:
    FEIAPWSViscosity(FEModel* pfem) : FEIAPWSTransport(pfem, "mu") {}
protected:
    void SIValue(double rho, double T, double& f, double& f_rho, double& f_T) const override;
    double SIUnit(double L, double M, double t) const override { return M/(L*t); }
    const char* PropertyName() const override { return "IAPWS viscosity"; }
    DECLARE_FECORE_CLASS();
};

//-----------------------------------------------------------------------------
//! IAPWS 2011 thermal conductivity of water, normalized (for Khat)
class FEBIOTHERMOFLUID_API FEIAPWSThermalConductivity : public FEIAPWSTransport
{
public:
    FEIAPWSThermalConductivity(FEModel* pfem) : FEIAPWSTransport(pfem, "Kr") {}
protected:
    void SIValue(double rho, double T, double& f, double& f_rho, double& f_T) const override;
    double SIUnit(double L, double M, double t) const override { return M*L/(t*t*t); }
    const char* PropertyName() const override { return "IAPWS thermal conductivity"; }
    DECLARE_FECORE_CLASS();
};
