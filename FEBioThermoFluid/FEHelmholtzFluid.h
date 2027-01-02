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
#include "FEThermoElasticFluid.h"
#include "FEThermoFluid.h"
#include "HelmholtzEOS.h"
#include <memory>
#include <string>
#include "febiothermofluid_api.h"

//-----------------------------------------------------------------------------
//! Pure fluid described by a multiparameter Helmholtz equation of state
//! a(rho,T) (see HelmholtzEOS), read from a coefficient file. Valid for liquid,
//! vapor and supercritical states, including the near-critical region, within the
//! range of validity of the equation of state. Model units are taken from the
//! model's unit system (SI if none is set). The fluid stays on the branch (liquid
//! or vapor) of its referential density; two-phase states are not modeled.
//!
class FEBIOTHERMOFLUID_API FEHelmholtzFluid : public FEThermoElasticFluid
{
public:
    enum { PHASE_AUTO, PHASE_LIQUID, PHASE_VAPOR };

    FEHelmholtzFluid(FEModel* pfem);

    bool Init() override;
    void Serialize(DumpStream& ar) override;

    double Pressure(FEMaterialPoint& pt) override;
    double Tangent_Strain(FEMaterialPoint& mp) override;
    double Tangent_Strain_Strain(FEMaterialPoint& mp) override;
    double Tangent_Temperature(FEMaterialPoint& mp) override;
    double Tangent_Temperature_Temperature(FEMaterialPoint& mp) override;
    double Tangent_Strain_Temperature(FEMaterialPoint& mp) override;
    double SpecificFreeEnergy(FEMaterialPoint& mp) override;
    double SpecificEntropy(FEMaterialPoint& mp) override;
    double SpecificStrainEnergy(FEMaterialPoint& mp) override;
    double IsochoricSpecificHeatCapacity(FEMaterialPoint& mp) override;
    double Tangent_cv_Strain(FEMaterialPoint& mp) override;
    double Tangent_cv_Temperature(FEMaterialPoint& mp) override;
    double IsobaricSpecificHeatCapacity(FEMaterialPoint& mp) override;
    bool Dilatation(const double T, const double p, double& e) override;

    //! density (SI) and absolute temperature at a material point
    void SIState(FEMaterialPoint& mp, double& rho, double& T);

    //! the equation of state
    const HelmholtzEOS* EOS() const { return m_eos; }

    //! equation of state, read from the coefficient file if not done yet (nullptr on error)
    const HelmholtzEOS* GetEOS();

protected:
    //! set m_eos; reads the coefficient file (derived classes may provide a built-in EOS)
    virtual bool SetupEOS();

private:
    //! state at a material point
    HelmholtzState State(FEMaterialPoint& mp);

public:
    double  m_Pr;       //!< referential absolute pressure (model units)
    double  m_Tr;       //!< referential absolute temperature
    double  m_rhor;     //!< referential density (model units)
    double  m_Df;       //!< SI value of the model density unit
    double  m_Pf;       //!< SI value of the model pressure unit
    double  m_Ef;       //!< SI value of the model specific energy unit
    bool    m_bliq;     //!< referential state is on the liquid branch
    int     m_phase;    //!< branch of the referential state: PHASE_AUTO (from the referential density), PHASE_LIQUID or PHASE_VAPOR
    std::string m_coefFile;     //!< coefficient file
    std::string m_coefPath;     //!< m_coefFile resolved against the input file's folder

protected:
    const HelmholtzEOS*             m_eos;      //!< equation of state
    std::unique_ptr<HelmholtzEOS>   m_eosFile;  //!< equation of state read from m_coefFile (owned)

    DECLARE_FECORE_CLASS();
};
