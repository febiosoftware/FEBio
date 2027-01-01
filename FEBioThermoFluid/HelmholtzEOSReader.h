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
#include "HelmholtzEOS.h"
#include "febiothermofluid_api.h"
#include <string>

//-----------------------------------------------------------------------------
//! Read a Helmholtz equation of state from an XML file with root <helmholtz_eos>
//! (SI units), and set it up. Returns false and an error message on failure.
//!
//! <helmholtz_eos>
//!   <name/> <reference/>                  (optional)
//!   <R/> <Tc/> <rhoc/> <pc/>              (pc optional)
//!   <T_reducing/> <rho_reducing/>         (optional, default Tc and rhoc)
//!   <Tmin/> <Tmax/> <pmax/>               (optional)
//!   <ideal>
//!     <lead><a1/><a2/></lead>
//!     <log_tau/>
//!     <power><n/><t/></power>                                     n tau^t
//!     <planck_einstein><n/><t/></planck_einstein>                 n ln(1 - exp(-t tau))
//!     <planck_einstein_generalized><n/><c/><d/><theta/></...>     n ln(c + d exp(theta tau))
//!   </ideal>
//!   <residual>
//!     <power><n/><d/><t/><l/></power>
//!     <gaussian><n/><d/><t/><eta/><epsilon/><beta/><gamma/></gaussian>
//!     <nonanalytic><n/><a/><b/><beta/><A/><B/><C/><D/></nonanalytic>
//!   </residual>
//!   <ancillary name="pS|rhoL|rhoV"><exp/><tau_r/><T_r/><reducing_value/><n/><t/></ancillary>
//! </helmholtz_eos>
//!
//! Lists are comma-separated. Blocks of the same kind may be repeated.
FEBIOTHERMOFLUID_API bool ReadHelmholtzEOSFile(const char* szfile, HelmholtzEOS& eos, std::string& err);
