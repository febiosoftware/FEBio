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
#include <FECore/FEMaterial.h>
#include <FECore/FEPointFunction.h>
#include "febiomech_api.h"

class FEPlasticFlowCurve;

//-----------------------------------------------------------------------------
// Material point for plastic flow curve
 class FEPlasticFlowCurveMaterialPoint : public FEMaterialPointData
{
public:
    FEPlasticFlowCurveMaterialPoint(FEMaterialPointData* pt) : FEMaterialPointData(pt) { m_binit = false; }
    
    //! copy material point data
    FEMaterialPointData* Copy() override;
    
    //! Initialize material point data
    void Init() override;
    
    //! Serialize data to archive
    void Serialize(DumpStream& ar) override;
    
public:
    vector<double>  m_Ky;       //!< bond yield measures
    vector<double>  m_w;        //!< bond mass fractions
    bool            m_binit;    //!< flag for initialization
};

//-----------------------------------------------------------------------------
// Virtual base class for plastic flow curve

class FEBIOMECH_API FEPlasticFlowCurve : public FEMaterialProperty
{
public:
    FEPlasticFlowCurve(FEModel* pfem) : FEMaterialProperty(pfem) {}

    //! return
    vector<double> BondYieldMeasures(FEMaterialPoint& mp);
    vector<double> BondMassFractions(FEMaterialPoint& mp);
    size_t BondFamilies(FEMaterialPoint& mp);
    
    // returns a pointer to a new material point object
    FEMaterialPointData* CreateMaterialPointData() override;
    
    // initialize flow curve. Return true upon successful initialization,
    // false otherwise
    virtual bool InitFlowCurve(FEMaterialPoint& mp) = 0;
    
    // validate the flow curve when its parameters are constant
    bool Init() override;
    
    // initialize the flow curve at a material point (if not done yet) and validate it.
    // Returns true when the point was initialized in this call. An invalid flow curve
    // leaves the point with no bond families and is recorded (see Failed), since it
    // cannot be reported by an exception from within the (parallel) stress evaluation.
    bool InitFlowCurveChecked(FEMaterialPoint& mp);
    
    // true if the flow curve was found invalid at some material point
    bool Failed() const { return m_bfailed; }
    const std::string& FailureMessage() const { return m_err; }
    
    // check that the bond yield thresholds are finite, positive and non-decreasing,
    // and that the bond mass fractions lie in [0,1] and sum to one
    static bool ValidateFlowCurve(const vector<double>& Ky, const vector<double>& w, std::string& err);
    
protected:
    // true if the flow curve is the same at every material point
    virtual bool ConstantParameters() { return true; }
    
private:
    bool        m_bfailed = false;
    std::string m_err;
    
    FECORE_BASE_CLASS(FEPlasticFlowCurve);
};

//-----------------------------------------------------------------------------
// Flow curve from reactive plasticity paper

class FEPlasticFlowCurvePaper : public FEPlasticFlowCurve
{
public:
    FEPlasticFlowCurvePaper(FEModel* pfem);
    
    bool InitFlowCurve(FEMaterialPoint& mp) override;
    
protected:
    bool ConstantParameters() override;
    
public:
    FEParamDouble   m_wmin;     // initial fraction of yielding bonds
    FEParamDouble   m_wmax;     // final fraction of yielding bonds
    FEParamDouble   m_we;       // fraction of unyielding bonds
    FEParamDouble   m_Ymin;     // initial yield measure
    FEParamDouble   m_Ymax;     // yield measure when all bonds have yielded
    int             m_n;        // number of yield levels
    FEParamDouble   m_bias;     // biasing factor for intervals in yield measures and bond fractions

    DECLARE_FECORE_CLASS();
};

//-----------------------------------------------------------------------------
// User-defined flow curve

class FEPlasticFlowCurveUser : public FEPlasticFlowCurve
{
public:
    FEPlasticFlowCurveUser(FEModel* pfem);
    
    bool InitFlowCurve(FEMaterialPoint& mp) override;
    
public:
    FEPointFunction*    m_Y;    //!< true stress-true strain flow curve

    DECLARE_FECORE_CLASS();
};

//-----------------------------------------------------------------------------
// Math equation for flow curve

class FEPlasticFlowCurveMath : public FEPlasticFlowCurve
{
public:
    FEPlasticFlowCurveMath(FEModel* pfem);
    
    bool InitFlowCurve(FEMaterialPoint& mp) override;
    
public:
    int                 m_n;    //!< number of yield levels
    double              m_emin; //!< min true strain
    double              m_emax; //!< max true strain
    std::string         m_Ymath;    //!< true stress-true strain flow curve
    
    DECLARE_FECORE_CLASS();
};

