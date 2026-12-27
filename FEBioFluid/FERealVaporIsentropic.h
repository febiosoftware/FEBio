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
#include <FECore/FEFunction1D.h>
#include <FECore/FEChebyshevFunction.h>
#include <string>
#include <vector>

//-----------------------------------------------------------------------------
//! Isentropic elastic response of a real vapor, for the (non-thermal) fluid module.
//!
//! The vapor is described by the ln-virial specific free energy
//!
//!   a(T,Jv) = (Pr/rhor) [ ar + sum_{k=0}^{m} C_k(That) (ln(That/Jv))^k ],   That = T/Tr,
//!
//! where Tr, Pr are the reference temperature and pressure of the fit (material parameters),
//! rhor is the reference density of the fit and Jv = rhor/rho is the volume ratio relative to
//! that reference. Since the response depends on rhor only through c = rhor/rho0, which is the
//! fit's volume ratio at the ambient state, rhor is not a parameter: it is evaluated as c*rho0.
//! The fluid dilatation J = 1 + ef is relative to the ambient state (Globals T and P,
//! parent fluid density rho0), so Jv = J rhor/rho0. The temperature follows the
//! isentrope s(T,Jv) = s(T0,Jv0) through the ambient state; the pressure is the
//! gauge pressure relative to the ambient pressure P0.
//!
//! The dimensionless ar and C_k may be given inline, or read from an XML file named by
//! the "coefficients" parameter (see ReadChebyshevCoefficientFile); Tr and Pr are
//! dimensional and are always given in the model units.
//!
class FEBIOFLUID_API FERealVaporIsentropic : public FEElasticFluid
{
public:
    enum { MAX_NC = 48 };

public:
    FERealVaporIsentropic(FEModel* pfem);
    ~FERealVaporIsentropic();

    bool Init() override;
    void Serialize(DumpStream& ar) override;

    double Pressure(FEMaterialPoint& mp) override;
    double Temperature(FEMaterialPoint& mp) override;
    double Tangent_Strain(FEMaterialPoint& mp) override;
    double Tangent_Strain_Strain(FEMaterialPoint& mp) override;
    double SpecificFreeEnergy(FEMaterialPoint& mp) override;
    double SpecificStrainEnergy(FEMaterialPoint& mp) override;
    double IsochoricSpecificHeatCapacity(FEMaterialPoint& mp) override;
    double IsobaricSpecificHeatCapacity(FEMaterialPoint& mp) override;
    bool Dilatation(const double T, const double p, double& e) override;

public:
    //! isentropic state at fluid volume ratio J: absolute temperature T, gauge pressure p
    //! and its first two derivatives with respect to J
    bool IsentropicState(double J, double& T, double& p, double& dp, double& d2p) const;

private:
    void Sums(double That, double Jv, int nq, double G[4][4]) const;
    double Entropy(double That, double Jv) const;       //!< specific entropy (fit units)
    double InternalEnergy(double That, double Jv) const; //!< specific internal energy
    bool SolveTemperature(double Jv, double& That) const;
    double FluidJ(FEMaterialPoint& mp) const;

public:
    double          m_ar;           //!< normalized referential specific free energy
    double          m_Tr;           //!< fit reference temperature
    double          m_Pr;           //!< fit reference pressure
    FEFunction1D*   m_C[MAX_NC];    //!< dimensionless coefficients C_k(That), inline
    std::string     m_coefFile;     //!< optional file with ar and the coefficients C_k

private:
    bool SetupCoefficients();
    void ClearFileCoefficients();

private:
    int     m_nc;
    FEFunction1D*   m_f[MAX_NC];    //!< coefficient functions used in the evaluation
    std::vector<FEChebyshevFunction*> m_Cfile;  //!< functions read from m_coefFile (owned)
    std::string     m_coefPath;     //!< m_coefFile resolved against the input file's folder
    double  m_T0, m_P0, m_rho0;     //!< ambient state
    double  m_c;                    //!< rhor/rho0, so that Jv = m_c*J
    double  m_rhor;                 //!< fit reference density, m_c*m_rho0
    double  m_s0, m_u0;             //!< ambient entropy and internal energy
    double  m_gam0;                 //!< ambient cp/cv (for initial guesses)

    DECLARE_FECORE_CLASS();
};
