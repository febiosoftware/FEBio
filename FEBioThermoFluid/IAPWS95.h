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

//-----------------------------------------------------------------------------
//! IAPWS-95 formulation for the thermodynamic properties of ordinary water
//! (IAPWS R6-95(2018)), with the IAPWS 2008 viscosity (R12-08) and the
//! IAPWS 2011 thermal conductivity (R15-11) correlations.
//! All functions use SI units: kg/m^3, K, Pa, J/kg, J/(kg K), Pa s, W/(m K).
//! These functions do not depend on FECore and are thread-safe.
//!
namespace IAPWS95 {

const double Tc   = 647.096;        //!< critical temperature (K)
const double rhoc = 322.0;          //!< critical density (kg/m^3)
const double pc   = 22.064e6;       //!< critical pressure (Pa)
const double R    = 461.51805;      //!< specific gas constant (J/(kg K))

//! the IAPWS-95 equation of state
const HelmholtzEOS& Water();

//! dimensionless Helmholtz function and thermodynamic state (see HelmholtzEOS.h)
typedef HelmholtzPhi Phi;
typedef HelmholtzState State;

//! ideal-gas part phi^o(delta,tau) and residual part phi^r(delta,tau)
void IdealPart(double delta, double tau, Phi& o);
void ResidualPart(double delta, double tau, Phi& r);

//! evaluate the state at (rho,T); returns false if the input is not admissible (rho <= 0 or T <= 0)
bool Evaluate(double rho, double T, State& st);

//! absolute pressure at (rho,T)
double Pressure(double rho, double T);

//! auxiliary saturation equations (IAPWS R6-95 Eqs. 2.5-2.7); valid for 273.16 K <= T <= Tc
double SaturationPressure(double T);
double SaturatedLiquidDensity(double T);
double SaturatedVaporDensity(double T);

//! density at given temperature T and absolute pressure p, on the liquid branch (bliquid = true)
//! or vapor branch (bliquid = false) when T < Tc; metastable states are returned when they exist.
//! Above Tc the branch flag is ignored. Returns false if no mechanically stable state is found.
bool Density(double T, double p, bool bliquid, double& rho);

//! IAPWS 2008 shear viscosity (Pa s), including the critical enhancement,
//! and its derivatives with respect to rho and T
double Viscosity(double rho, double T);
void Viscosity(double rho, double T, double& mu, double& mu_rho, double& mu_T);

//! IAPWS 2011 thermal conductivity (W/(m K)), including the critical enhancement,
//! and its derivatives with respect to rho and T
double ThermalConductivity(double rho, double T);
void ThermalConductivity(double rho, double T, double& lam, double& lam_rho, double& lam_T);

//! SI values of the length (m), mass (kg) and time (s) units of an FEBio unit system,
//! such as "SI", "CGS", "mm-N-s", "mm-kg-s", "um-nN-s". An empty or null string means SI.
bool UnitScales(const char* szunits, double& L, double& M, double& t);

} // namespace IAPWS95
