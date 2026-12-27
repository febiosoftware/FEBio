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
#include <FECore/FEFunction1D.h>
#include <FECore/FEChebyshevFunction.h>
#include <string>
#include <vector>
#include "febiothermofluid_api.h"

//-----------------------------------------------------------------------------
//! Elastic response of a real vapor, from the specific free energy
//!
//!   a(T,J) = (Pr/rhor) [ ar_hat + sum_{k=0}^{m} C_k(That) (ln(That/J))^k ],   That = T/Tr,
//!
//! where Tr and Pr are the referential absolute temperature and pressure (Globals),
//! rhor is the referential density (parent thermo-fluid material), ar_hat is the
//! normalized referential specific free energy and the C_k are dimensionless
//! functions of That. The reference conditions a(Tr,1) = a_r and p(Tr,1) = 0
//! require C_0(1) = C_1(1) = 0.
//!
//! The dimensionless ar_hat and C_k may be given inline, or read from an XML file named
//! by the "coefficients" parameter (see ReadChebyshevCoefficientFile). Since they are
//! dimensionless, the same file serves any consistent system of units.
//!
class FEBIOTHERMOFLUID_API FERealVaporLnVirial : public FEThermoElasticFluid
{
public:
    enum { MAX_NC = 48 };

public:
    FERealVaporLnVirial(FEModel* pfem);
    ~FERealVaporLnVirial();

    //! initialization
    bool Init() override;

    //! Serialization
    void Serialize(DumpStream& ar) override;

    //! gauge pressure
    double Pressure(FEMaterialPoint& pt) override;

    //! tangent of pressure with respect to strain J
    double Tangent_Strain(FEMaterialPoint& mp) override;

    //! 2nd tangent of pressure with respect to strain J
    double Tangent_Strain_Strain(FEMaterialPoint& mp) override;

    //! tangent of pressure with respect to temperature T
    double Tangent_Temperature(FEMaterialPoint& mp) override;

    //! 2nd tangent of pressure with respect to temperature T
    double Tangent_Temperature_Temperature(FEMaterialPoint& mp) override;

    //! tangent of pressure with respect to strain J and temperature T
    double Tangent_Strain_Temperature(FEMaterialPoint& mp) override;

    //! specific free energy
    double SpecificFreeEnergy(FEMaterialPoint& mp) override;

    //! specific entropy
    double SpecificEntropy(FEMaterialPoint& mp) override;

    //! specific strain energy
    double SpecificStrainEnergy(FEMaterialPoint& mp) override;

    //! isochoric specific heat capacity
    double IsochoricSpecificHeatCapacity(FEMaterialPoint& mp) override;

    //! tangent of isochoric specific heat capacity with respect to strain J
    double Tangent_cv_Strain(FEMaterialPoint& mp) override;

    //! tangent of isochoric specific heat capacity with respect to temperature T
    double Tangent_cv_Temperature(FEMaterialPoint& mp) override;

    //! isobaric specific heat capacity
    double IsobaricSpecificHeatCapacity(FEMaterialPoint& mp) override;

    //! dilatation from temperature and pressure
    bool Dilatation(const double T, const double p, double& e) override;

private:
    //! G[q][r] = sum_k k!/(k-r)! C_k^(q)(That) L^(k-r), with L = ln(That/J),
    //! for temperature derivatives q = 0..nq and L-derivatives r = 0..3
    void Sums(double That, double J, int nq, double G[4][4]) const;

    //! normalized temperature and volume ratio at a material point
    void State(FEMaterialPoint& mp, double& That, double& J) const;

    //! set up the coefficient functions m_f, from the file or the inline properties
    bool SetupCoefficients();

    //! delete the functions read from the coefficient file
    void ClearFileCoefficients();

public:
    double          m_ar;           //!< normalized referential specific free energy (rhor*a_r/Pr)
    FEFunction1D*   m_C[MAX_NC];    //!< dimensionless coefficients C_k(That), inline
    std::string     m_coefFile;     //!< optional file with ar and the coefficients C_k

private:
    double          m_Pr;           //!< referential absolute pressure
    double          m_Tr;           //!< referential absolute temperature
    double          m_rhor;         //!< referential mass density
    int             m_nc;           //!< number of coefficients (m+1)
    FEFunction1D*   m_f[MAX_NC];    //!< coefficient functions used in the evaluation
    std::vector<FEChebyshevFunction*> m_Cfile;  //!< functions read from m_coefFile (owned)
    std::string     m_coefPath;     //!< m_coefFile resolved against the input file's folder

    // declare parameter list
    DECLARE_FECORE_CLASS();
};
