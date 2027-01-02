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
#include <string>
#include <vector>
#include <memory>

class HelmholtzTransport;

//-----------------------------------------------------------------------------
//! dimensionless Helmholtz function phi(delta,tau) and its derivatives up to third order
struct HelmholtzPhi {
    double f;                       //!< phi
    double d, t;                    //!< phi_delta, phi_tau
    double dd, dt, tt;              //!< second derivatives
    double ddd, ddt, dtt, ttt;      //!< third derivatives
};

//! thermodynamic state at given density rho and temperature T, with derivatives
struct HelmholtzState {
    double rho, T;
    double p;                       //!< absolute pressure
    double p_rho, p_T;              //!< first derivatives of p
    double p_rhorho, p_rhoT, p_TT;  //!< second derivatives of p
    double a, s, u, h;              //!< specific free energy, entropy, internal energy, enthalpy, as tabulated
                                    //!< (NIST): a, u and h refer to the absolute pressure. The thermo-fluid
                                    //!< material uses the gauge pressure p = P - Pr, so its free energy is
                                    //!< a + Pr/rho and its internal energy is h - p/rho (see FEHelmholtzFluid).
    double cv, cp, w;               //!< heat capacities and speed of sound
    double cv_rho, cv_T;            //!< derivatives of cv
};

//-----------------------------------------------------------------------------
//! Multiparameter Helmholtz equation of state of a pure fluid, of the form used by
//! the reference equations of state (IAPWS-95 for water, Span et al. for nitrogen,
//! Span and Wagner for carbon dioxide, ...):
//!
//!   a(rho,T)/(R T) = phi^o(delta,tau) + phi^r(delta,tau),  delta = rho/rho_red, tau = T_red/T
//!
//! ideal-gas part:
//!   phi^o = ln(delta) + a1 + a2 tau + c ln(tau) + sum n tau^t + sum n ln(c + d exp(theta tau))
//!
//! residual part:
//!   power terms        n delta^d tau^t exp(-delta^l)            (no exponential when l = 0)
//!   Gaussian terms     n delta^d tau^t exp(-eta (delta-eps)^2 - beta (tau-gamma)^2)
//!   nonanalytic terms  n Delta^b delta psi, as in IAPWS-95
//!
//! Auxiliary (ancillary) equations for the saturated densities give the starting points
//! of the density iterations on the liquid and vapor branches.
//! All quantities are in SI units: kg/m^3, K, Pa, J/kg, J/(kg K).
//! This class does not depend on FECore; its evaluation functions are thread-safe.
//!
class HelmholtzEOS
{
public:
    //! ancillary equation
    //!   value = ref*exp(s) (bexp) or ref*(1 + s), s = (Tr/T if btau) sum n theta^t, theta = 1 - T/Tr
    struct Ancillary {
        bool    bexp = false;
        bool    btau = false;
        double  Tr = 0;
        double  ref = 0;
        std::vector<double> n, t;
        bool empty() const { return n.empty(); }
        double value(double T) const;
    };

public:
    HelmholtzEOS() {}

    //! check the data and build the evaluation tables; call once after filling the data
    bool Setup(std::string& err);

    //! ideal-gas and residual parts
    void IdealPart(double delta, double tau, HelmholtzPhi& o) const;
    void ResidualPart(double delta, double tau, HelmholtzPhi& r) const;

    //! evaluate the state at (rho,T); returns false if rho <= 0 or T <= 0
    bool Evaluate(double rho, double T, HelmholtzState& st) const;

    //! absolute pressure and its density derivative at (rho,T)
    double Pressure(double rho, double T) const;
    double dPressure_dRho(double rho, double T) const;

    //! ancillary saturation equations; above the critical temperature they return the critical values
    double SaturationPressure(double T) const;
    double SaturatedLiquidDensity(double T) const;
    double SaturatedVaporDensity(double T) const;

    //! density at given temperature T and absolute pressure p, on the liquid branch (bliquid = true)
    //! or vapor branch (bliquid = false) when T < Tc; metastable states are returned when they exist.
    //! Above Tc the branch flag is ignored. Returns false if no mechanically stable state is found.
    bool Density(double T, double p, bool bliquid, double& rho) const;

public:
    std::string name;               //!< name of the fluid
    std::string reference;          //!< literature reference of the equation of state

    double  R = 0;                  //!< specific gas constant (J/(kg K))
    double  Tc = 0;                 //!< critical temperature (K)
    double  rhoc = 0;               //!< critical density (kg/m^3)
    double  pc = 0;                 //!< critical pressure (Pa); computed from the EOS if zero
    double  Tred = 0;               //!< reducing temperature (defaults to Tc)
    double  rhored = 0;             //!< reducing density (defaults to rhoc)
    double  Tmin = 0, Tmax = 0;     //!< range of validity (informational; zero if unknown)
    double  pmax = 0;

    // ideal-gas part
    double  a1 = 0, a2 = 0;         //!< ln(delta) + a1 + a2 tau
    double  clog = 0;               //!< c ln(tau)
    std::vector<double> ipn, ipt;   //!< n tau^t
    std::vector<double> pen, pec, ped, pet;     //!< n ln(c + d exp(theta tau))

    // residual part
    std::vector<double> rn, rt;     //!< power terms
    std::vector<int>    rd, rl;
    std::vector<double> gn, gt, geta, geps, gbeta, ggam;    //!< Gaussian terms
    std::vector<int>    gd;
    std::vector<double> nn, na, nb, nbeta, nA, nB, nC, nD;  //!< nonanalytic terms

    // ancillary equations
    Ancillary   pS, rhoL, rhoV;

    // transport correlations (optional)
    std::shared_ptr<HelmholtzTransport> transport;

private:
    void ResidualCompute(double delta, double tau, HelmholtzPhi& r) const;
    bool SolveBracket(double T, double p, double lo, double hi, double& rho) const;

private:
    int     m_maxd = 0;             //!< largest integer power of delta
    int     m_maxl = 0;             //!< largest exponent l of the exponential terms
    int     m_maxt = 0;             //!< largest integer power of tau in the table
    std::vector<double> m_tval;     //!< distinct tau exponents of the residual terms
    std::vector<int>    m_tint;     //!< integer value of m_tval, or -1
    std::vector<int>    m_rti, m_gti;   //!< index into m_tval of each power and Gaussian term
    bool    m_bsetup = false;
};

//! SI values of the length (m), mass (kg) and time (s) units of an FEBio unit system,
//! such as "SI", "CGS", "mm-N-s", "mm-kg-s", "um-nN-s". An empty or null string means SI.
bool HelmholtzUnitScales(const char* szunits, double& L, double& M, double& t);
