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

class HelmholtzEOS;

//-----------------------------------------------------------------------------
//! Reference correlations of the shear viscosity and thermal conductivity of a pure
//! fluid, in the forms used by NIST (Lemmon and Jacobsen for nitrogen, Laesecke and
//! Muzny and Huber et al. for carbon dioxide, ...):
//!
//!   mu  = mu0(T) [1 + B(T) rho/M] + mu_r(rho,T)
//!   lam = lam0(T) + lam_r(rho,T) + lam_c(rho,T)
//!
//! Water can instead use the IAPWS formulations (IAPWS 2008 viscosity and IAPWS 2011
//! thermal conductivity, both with their critical enhancement), which use the quantities
//! of the fluid's equation of state (IAPWS-95).
//!
//! The critical enhancement lam_c of the conductivity is the simplified crossover model
//! of Olchowy and Sengers; it uses the equation of state (compressibility, heat capacities)
//! and the viscosity. Optional limits reproduce the implementation in REFPROP (NIST):
//! no enhancement at or above the reference temperature Tref, and a lower bound of 0.01 of
//! the susceptibility difference below Tref at densities above 1.5 times the critical density. All quantities are in SI units: kg/m^3, K, Pa s, W/(m K).
//! The derivatives with respect to rho and T are exact (forward-mode differentiation).
//! This class does not depend on FECore; its evaluation functions are thread-safe.
//!
class HelmholtzTransport
{
public:
    //! sum of n tau^t delta^d exp(-g delta^l), tau = Tred/T, delta = rho/rhored
    struct PowerSum {
        double Tred = 0, rhored = 0;
        std::vector<double> n, t, d, g, l;
        bool empty() const { return n.empty(); }
    };

    //! dilute-gas viscosity
    enum DiluteViscosity {
        DV_NONE,
        DV_COLLISION_INTEGRAL,  //!< C sqrt(1000 M T)/((1e9 sigma)^2 Omega), Omega = exp(sum a (ln T*)^t), T* = T/(eps/k)
        DV_LAESECKE_MUZNY       //!< 1e-3 c sqrt(T)/(a0 + a1 T^(1/6) + a2 exp(a3 T^(1/3)) + (a4 + a5 T^(1/3)) exp(-T^(1/3)) + a6 sqrt(T))
    };

    //! residual viscosity
    enum ResidualViscosity {
        RV_NONE,
        RV_POWER,               //!< PowerSum
        RV_LAESECKE_MUZNY       //!< mu_tL [c1 Tr rhor^3 + (rhor^2 + rhor^gamma)/(Tr - c2)], Tr = T/Tt, rhor = rho/rhotL
    };

    //! dilute-gas conductivity
    enum DiluteConductivity {
        DC_NONE,
        DC_ETA0_AND_POWER,      //!< a0 mu0/(1e-6 Pa s) + sum n tau^t, tau = Tred/T
        DC_RATIO                //!< scale sqrt(Tr)/sum n Tr^t, Tr = T/Tred
    };

    struct Viscosity {
        DiluteViscosity     dilute = DV_NONE;
        std::vector<double> da, dt;             //!< dilute coefficients and exponents
        double  C = 0;                          //!< collision-integral prefactor (Pa s)
        double  c = 0;                          //!< Laesecke-Muzny prefactor
        double  sigma = 0;                      //!< Lennard-Jones size (m)
        double  epsk = 0;                       //!< Lennard-Jones energy over Boltzmann constant (K)

        std::vector<double> b, bt;              //!< initial-density (Rainwater-Friend) coefficients, B* = sum b T*^t

        ResidualViscosity   residual = RV_NONE;
        PowerSum            rp;                 //!< power-sum residual
        double  c1 = 0, c2 = 0, gamma = 0;      //!< Laesecke-Muzny residual
        double  Tt = 0, rhotL = 0;              //!< triple-point temperature and liquid density

        bool    iapws = false;                  //!< IAPWS 2008 formulation for water (no other data)

        bool empty() const { return !iapws && (dilute == DV_NONE) && (residual == RV_NONE); }
    };

    struct Conductivity {
        DiluteConductivity  dilute = DC_NONE;
        double  Tred = 0;                       //!< reducing temperature of the dilute part
        double  a0 = 0;                         //!< coefficient of mu0 (W/(m K) per 1e-6 Pa s)
        double  scale = 0;                      //!< prefactor of the ratio form (W/(m K))
        std::vector<double> dn, dt;             //!< dilute coefficients and exponents

        PowerSum            rp;                 //!< residual

        bool    bcrit = false;                  //!< critical enhancement (simplified Olchowy-Sengers)
        double  R0 = 0, xi0 = 0, Gamma = 0;     //!< amplitude, correlation-length amplitude (m), susceptibility amplitude
        double  gam = 0, nu = 0;                //!< critical exponents
        double  qD = 0;                         //!< cutoff wavenumber (1/m)
        double  Tref = 0;                       //!< reference temperature of the susceptibility difference (K)
        bool    brefprop = false;               //!< limits of REFPROP: lam_c = 0 for T >= Tref, and the susceptibility
                                                //!< difference is at least 0.01 for T < Tref and rho > 1.5 rhoc

        bool    iapws = false;                  //!< IAPWS 2011 formulation for water (no other data)

        bool empty() const { return !iapws && (dilute == DC_NONE) && rp.empty() && !bcrit; }
    };

public:
    HelmholtzTransport() {}

    //! check the data and fill the defaults (reducing values from the equation of state)
    bool Setup(const HelmholtzEOS& eos, std::string& err);

    bool HasViscosity() const { return !visc.empty(); }
    bool HasConductivity() const { return !cond.empty(); }

    //! viscosity (Pa s) and conductivity (W/(m K)) at (rho,T), with their derivatives
    void Evaluate(const HelmholtzEOS& eos, double rho, double T,
                  double& mu, double& mu_rho, double& mu_T,
                  double& lam, double& lam_rho, double& lam_T) const;

    //! viscosity and conductivity at (rho,T), with the parts of the conductivity
    void Parts(const HelmholtzEOS& eos, double rho, double T, double& mu, double& lam0, double& lamr, double& lamc) const;

public:
    std::string viscosityReference;             //!< literature reference of the viscosity
    std::string conductivityReference;          //!< literature reference of the conductivity
    double  M = 0;                              //!< molar mass (kg/mol)
    Viscosity       visc;
    Conductivity    cond;
};
