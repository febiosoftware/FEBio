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
#include "febiothermofluid_api.h"
#include <string>

//-----------------------------------------------------------------------------
//! Referential state of a Helmholtz fluid, in the units of a model. FEBio Studio
//! uses it to fill in the referential density of a thermo-fluid with a Helmholtz
//! (or IAPWS-95) elastic response, and the referential viscosity and thermal
//! conductivity of its Helmholtz transport properties.
struct HelmholtzReference
{
    enum Phase { AUTO, LIQUID, VAPOR, SUPERCRITICAL };

    std::string name;           //!< name of the fluid
    int     phase = AUTO;       //!< branch of the state: LIQUID, VAPOR or SUPERCRITICAL (T >= Tc)
    double  rho = 0;            //!< referential density (model units)
    bool    bmu = false;        //!< the fluid has a viscosity correlation
    double  mu = 0;             //!< referential viscosity (model units)
    bool    bK = false;         //!< the fluid has a thermal conductivity correlation
    double  K = 0;              //!< referential thermal conductivity (model units)
    double  Psat = 0;           //!< saturation pressure at T (model units; zero if T >= Tc)
    std::string warning;        //!< non-fatal remarks (e.g. outside the range of validity)
};

//-----------------------------------------------------------------------------
//! Evaluate the referential state at absolute temperature T (K) and absolute
//! pressure P (model units) of the fluid in the coefficient file szfile, or of
//! IAPWS-95 water if szfile is null or empty. szunits is the model's unit system
//! as written in <Module><units> (SI if null or empty). phase is AUTO (the stable
//! phase: liquid if P > Psat(T)), LIQUID or VAPOR (possibly metastable); it is
//! ignored above the critical temperature. Returns false and a message on failure.
FEBIOTHERMOFLUID_API bool HelmholtzReferenceState(const char* szfile, const char* szunits, double T, double P,
                                                  int phase, HelmholtzReference& ref, std::string& err);
