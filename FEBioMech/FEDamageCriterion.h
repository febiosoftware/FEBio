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
#include "FECore/FEMaterial.h"
#include "febiomech_api.h"

//-----------------------------------------------------------------------------
// Virtual base class for damage criterion

class FEBIOMECH_API FEDamageCriterion : public FEMaterialProperty
{
public:
	FEDamageCriterion(FEModel* pfem) : FEMaterialProperty(pfem) {}
    
	//! damage
	virtual double DamageCriterion(FEMaterialPoint& pt) = 0;
    
    //! criterion tangent with respect to stress
    virtual mat3ds CriterionStressTangent(FEMaterialPoint& pt) { return mat3ds(0); }

    //! Does this criterion provide a nonzero stress tangent (see CriterionStressTangent)?
    //! Criteria that do not override CriterionStressTangent must return false. Criteria
    //! that return false cannot define a flow direction and therefore cannot be used as
    //! a yield criterion in reactive plasticity.
    virtual bool HasStressTangent() const { return true; }

    FECORE_BASE_CLASS(FEDamageCriterion);
};

//-----------------------------------------------------------------------------
// Simo's damage criterion

class FEDamageCriterionSimo : public FEDamageCriterion
{
public:
	FEDamageCriterionSimo(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
	//! damage
	double DamageCriterion(FEMaterialPoint& pt);
    //! this criterion is not a function of stress, so it has no stress tangent
    bool HasStressTangent() const override { return false; }
};

//-----------------------------------------------------------------------------
// Strain energy density as damage criterion

class FEDamageCriterionSED : public FEDamageCriterion
{
public:
	FEDamageCriterionSED(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
	//! damage
	double DamageCriterion(FEMaterialPoint& pt);
    //! this criterion is not a function of stress, so it has no stress tangent
    bool HasStressTangent() const override { return false; }
};

//-----------------------------------------------------------------------------
// Specific strain energy as damage criterion

class FEDamageCriterionSSE : public FEDamageCriterion
{
public:
    FEDamageCriterionSSE(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
    //! damage
    double DamageCriterion(FEMaterialPoint& pt);
    //! this criterion is not a function of stress, so it has no stress tangent
    bool HasStressTangent() const override { return false; }
};

//-----------------------------------------------------------------------------
// von Mises stress as damage criterion

class FEDamageCriterionVMS : public FEDamageCriterion
{
public:
	FEDamageCriterionVMS(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
	//! damage
	double DamageCriterion(FEMaterialPoint& pt);
    
    //! criterion tangent with respect to stress
    mat3ds CriterionStressTangent(FEMaterialPoint& pt);
};

//-----------------------------------------------------------------------------
// Drucker yield criterion

class FEDamageCriterionDrucker : public FEDamageCriterion
{
public:
    FEDamageCriterionDrucker(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
    //! damage
    double DamageCriterion(FEMaterialPoint& pt) override;
    
    //! criterion tangent with respect to stress
    mat3ds CriterionStressTangent(FEMaterialPoint& pt) override;
    
public:
    FEParamDouble   m_c;    //!< Drucker material parameter
    
    DECLARE_FECORE_CLASS();
};

//-----------------------------------------------------------------------------
// max shear stress as damage criterion

class FEDamageCriterionMSS : public FEDamageCriterion
{
public:
	FEDamageCriterionMSS(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
	//! damage
	double DamageCriterion(FEMaterialPoint& pt);
    
    //! criterion tangent with respect to stress
    mat3ds CriterionStressTangent(FEMaterialPoint& pt);
};

//-----------------------------------------------------------------------------
// max normal stress as damage criterion

class FEDamageCriterionMNS : public FEDamageCriterion
{
public:
	FEDamageCriterionMNS(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
	//! damage
	double DamageCriterion(FEMaterialPoint& pt);
    
    //! criterion tangent with respect to stress
    mat3ds CriterionStressTangent(FEMaterialPoint& pt);
};

//-----------------------------------------------------------------------------
// max normal Lagrange strain as damage criterion

class FEDamageCriterionMNLS : public FEDamageCriterion
{
public:
	FEDamageCriterionMNLS(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
	//! damage
	double DamageCriterion(FEMaterialPoint& pt);
    //! this criterion is not a function of stress, so it has no stress tangent
    bool HasStressTangent() const override { return false; }
};

//-----------------------------------------------------------------------------
// max octahedral strain as damage criterion

class FEDamageCriterionOSS : public FEDamageCriterion
{
public:
    FEDamageCriterionOSS(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
    //! damage
    double DamageCriterion(FEMaterialPoint& pt);
    //! this criterion is not a function of stress, so it has no stress tangent
    bool HasStressTangent() const override { return false; }
};

//-----------------------------------------------------------------------------
// max octahedral natural strain as damage criterion

class FEDamageCriterionONS : public FEDamageCriterion
{
public:
    FEDamageCriterionONS(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
    //! damage
    double DamageCriterion(FEMaterialPoint& pt);
    //! this criterion is not a function of stress, so it has no stress tangent
    bool HasStressTangent() const override { return false; }
};

//-----------------------------------------------------------------------------
// Drucker-Prager yield criterion

class FEDamageCriterionDruckerPrager : public FEDamageCriterion
{
public:
    FEDamageCriterionDruckerPrager(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
    //! damage
    double DamageCriterion(FEMaterialPoint& pt) override;
    
    //! criterion tangent with respect to stress
    mat3ds CriterionStressTangent(FEMaterialPoint& pt) override;
    
public:
    FEParamDouble   m_b;    //!< Drucker-Prager material parameter
    
    DECLARE_FECORE_CLASS();
};

//-----------------------------------------------------------------------------
// Deshpande-Fleck yield criterion

class FEDamageCriterionDeshpandeFleck : public FEDamageCriterion
{
public:
    FEDamageCriterionDeshpandeFleck(FEModel* pfem) : FEDamageCriterion(pfem) {}
    
    //! damage
    double DamageCriterion(FEMaterialPoint& pt) override;
    
    //! criterion tangent with respect to stress
    mat3ds CriterionStressTangent(FEMaterialPoint& pt) override;
    
public:
    FEParamDouble   m_beta;    //!< Deshpande-Fleck material parameter
    
    DECLARE_FECORE_CLASS();
};

