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
#include "HelmholtzTransport.h"
#include "HelmholtzEOS.h"
#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace {

const double kB = 1.380649e-23;         // Boltzmann constant (J/K)
const double NA = 6.02214076e23;        // Avogadro constant (1/mol)
const double Ru = 8.314462618;          // universal gas constant (J/(mol K))

//-----------------------------------------------------------------------------
// value with its derivatives with respect to rho and T
struct D {
    double v, r, t;
    D(double a = 0, double b = 0, double c = 0) : v(a), r(b), t(c) {}
};

inline D operator + (const D& a, const D& b) { return D(a.v + b.v, a.r + b.r, a.t + b.t); }
inline D operator - (const D& a, const D& b) { return D(a.v - b.v, a.r - b.r, a.t - b.t); }
inline D operator - (const D& a) { return D(-a.v, -a.r, -a.t); }
inline D operator * (const D& a, const D& b) { return D(a.v*b.v, a.r*b.v + a.v*b.r, a.t*b.v + a.v*b.t); }
inline D operator / (const D& a, const D& b) { const double q = a.v/b.v; return D(q, (a.r - q*b.r)/b.v, (a.t - q*b.t)/b.v); }
inline D operator + (const D& a, double b) { return D(a.v + b, a.r, a.t); }
inline D operator + (double b, const D& a) { return D(a.v + b, a.r, a.t); }
inline D operator - (const D& a, double b) { return D(a.v - b, a.r, a.t); }
inline D operator - (double b, const D& a) { return D(b - a.v, -a.r, -a.t); }
inline D operator * (const D& a, double b) { return D(a.v*b, a.r*b, a.t*b); }
inline D operator * (double b, const D& a) { return D(a.v*b, a.r*b, a.t*b); }
inline D operator / (const D& a, double b) { return D(a.v/b, a.r/b, a.t/b); }
inline D operator / (double b, const D& a) { const double q = b/a.v; return D(q, -q*a.r/a.v, -q*a.t/a.v); }
inline D& operator += (D& a, const D& b) { a = a + b; return a; }

inline D chain(const D& a, double f, double df) { return D(f, df*a.r, df*a.t); }
inline D exp (const D& a) { const double e = std::exp(a.v); return chain(a, e, e); }
inline D log (const D& a) { return chain(a, std::log(a.v), 1/a.v); }
inline D sqrt(const D& a) { const double s = std::sqrt(a.v); return chain(a, s, 0.5/s); }
inline D atan(const D& a) { return chain(a, std::atan(a.v), 1/(1 + a.v*a.v)); }
inline D pow (const D& a, double p)
{
    if (p == 0) return D(1);
    const double f = std::pow(a.v, p - 1);
    return chain(a, f*a.v, p*f);
}

//-----------------------------------------------------------------------------
D PowerSumValue(const HelmholtzTransport::PowerSum& ps, const D& rho, const D& T)
{
    const D tau = ps.Tred/T, delta = rho/ps.rhored;
    D s;
    for (size_t i=0; i<ps.n.size(); ++i) {
        D f = ps.n[i]*pow(tau, ps.t[i])*pow(delta, ps.d[i]);
        if (ps.g[i] != 0) f = f*exp(-ps.g[i]*pow(delta, ps.l[i]));
        s += f;
    }
    return s;
}

bool CheckPowerSum(HelmholtzTransport::PowerSum& ps, const HelmholtzEOS& eos, const char* szname, std::string& err)
{
    if (ps.empty()) return true;
    const size_t n = ps.n.size();
    if (ps.g.empty()) ps.g.assign(n, 0);
    if (ps.l.empty()) ps.l.assign(n, 0);
    if ((ps.t.size() != n) || (ps.d.size() != n) || (ps.g.size() != n) || (ps.l.size() != n)) {
        err = std::string("the lists of the ") + szname + " terms have different lengths"; return false;
    }
    if (ps.Tred <= 0) ps.Tred = eos.Tc;
    if (ps.rhored <= 0) ps.rhored = eos.rhoc;
    return true;
}

//-----------------------------------------------------------------------------
struct Result { D mu, mu0, lam0, lamr, lamc; };

void Compute(const HelmholtzTransport& tr, const HelmholtzEOS& eos, double rhov, double Tv, Result& res)
{
    const D rho(rhov, 1, 0), T(Tv, 0, 1);
    const HelmholtzTransport::Viscosity& V = tr.visc;
    const HelmholtzTransport::Conductivity& K = tr.cond;

    // --- viscosity
    D mu0;
    if (V.dilute == HelmholtzTransport::DV_COLLISION_INTEGRAL) {
        const D lTs = log(T/V.epsk);
        D S;
        for (size_t i=0; i<V.da.size(); ++i) S += V.da[i]*pow(lTs, V.dt[i]);
        const double s9 = 1e9*V.sigma;
        mu0 = V.C*sqrt(1000*tr.M*T)/(s9*s9*exp(S));
    }
    else if (V.dilute == HelmholtzTransport::DV_LAESECKE_MUZNY) {
        const std::vector<double>& a = V.da;
        const D T13 = pow(T, 1.0/3.0);
        mu0 = 1e-3*V.c*sqrt(T)/(a[0] + a[1]*pow(T, 1.0/6.0) + a[2]*exp(a[3]*T13) + (a[4] + a[5]*T13)*exp(-T13) + a[6]*sqrt(T));
    }
    D mu = mu0;
    if (!V.b.empty()) {
        const D Ts = T/V.epsk;
        D Bs;
        for (size_t i=0; i<V.b.size(); ++i) Bs += V.b[i]*pow(Ts, V.bt[i]);
        mu = mu0*(1 + Bs*(NA*V.sigma*V.sigma*V.sigma/tr.M)*rho);
    }
    if (V.residual == HelmholtzTransport::RV_POWER) mu += PowerSumValue(V.rp, rho, T);
    else if (V.residual == HelmholtzTransport::RV_LAESECKE_MUZNY) {
        const double mutL = std::pow(V.rhotL, 2.0/3.0)*std::sqrt(Ru*V.Tt)/(std::pow(tr.M, 1.0/6.0)*std::cbrt(NA));
        const D Tr = T/V.Tt, rr = rho/V.rhotL;
        mu += mutL*(V.c1*Tr*rr*rr*rr + (rr*rr + pow(rr, V.gamma))/(Tr - V.c2));
    }
    res.mu = mu;
    res.mu0 = mu0;

    // --- conductivity
    D lam0;
    if (K.dilute == HelmholtzTransport::DC_ETA0_AND_POWER) {
        lam0 = K.a0*1e6*mu0;
        const D tau = K.Tred/T;
        for (size_t i=0; i<K.dn.size(); ++i) lam0 += K.dn[i]*pow(tau, K.dt[i]);
    }
    else if (K.dilute == HelmholtzTransport::DC_RATIO) {
        const D Tr = T/K.Tred;
        D S;
        for (size_t i=0; i<K.dn.size(); ++i) S += K.dn[i]*pow(Tr, K.dt[i]);
        lam0 = K.scale*sqrt(Tr)/S;
    }
    res.lam0 = lam0;
    res.lamr = (K.rp.empty() ? D() : PowerSumValue(K.rp, rho, T));

    // critical enhancement
    res.lamc = D();
    if (K.bcrit && (!K.brefprop || (Tv < K.Tref))) {
        HelmholtzState st, sR;
        if (eos.Evaluate(rhov, Tv, st) && eos.Evaluate(rhov, K.Tref, sR) && (st.p_rho > 0) && (sR.p_rho > 0) && (st.cv > 0)) {
            const D prho(st.p_rho, st.p_rhorho, st.p_rhoT), pT(st.p_T, st.p_rhoT, st.p_TT);
            const D pRrho(sR.p_rho, sR.p_rhorho, 0);
            const D cv(st.cv, st.cv_rho, st.cv_T);
            const D cp = cv + T*pT*pT/(rho*rho*prho);
            const double C = eos.pc/eos.rhoc;
            D dchi = (rho/eos.rhoc)*(C/prho - (C/pRrho)*(K.Tref/T));
            if (K.brefprop && (dchi.v < 0.01) && (rhov > 1.5*eos.rhoc)) dchi = D(0.01);
            if (dchi.v > 0) {
                const D xi = K.xi0*pow(dchi/K.Gamma, K.nu/K.gam);
                const D y = K.qD*xi;
                if (y.v > 1.2e-7) {
                    const D Om  = (2/M_PI)*((cp - cv)/cp*atan(y) + cv/cp*y);
                    const D rr = eos.rhoc/rho;
                    const D Om0 = (2/M_PI)*(1 - exp(-1/(1/y + y*y*rr*rr/3)));
                    res.lamc = rho*cp*K.R0*kB*T/(6*M_PI*mu*xi)*(Om - Om0);
                }
            }
        }
    }
}

//! results at (rho,T), keeping the last state
const Result& State(const HelmholtzTransport& tr, const HelmholtzEOS& eos, double rho, double T)
{
    static thread_local const HelmholtzTransport* ct = nullptr;
    static thread_local double cr = -1, cT = -1;
    static thread_local Result cres;
    if ((&tr != ct) || (rho != cr) || (T != cT)) {
        Compute(tr, eos, rho, T, cres);
        ct = &tr; cr = rho; cT = T;
    }
    return cres;
}

} // anonymous namespace

//-----------------------------------------------------------------------------
bool HelmholtzTransport::Setup(const HelmholtzEOS& eos, std::string& err)
{
    Viscosity& V = visc;
    Conductivity& K = cond;
    const bool needM = (V.dilute == DV_COLLISION_INTEGRAL) || !V.b.empty() || (V.residual == RV_LAESECKE_MUZNY);
    if (needM && (M <= 0)) { err = "the molar mass of the transport correlations must be positive"; return false; }

    if (V.dilute == DV_COLLISION_INTEGRAL) {
        if ((V.C <= 0) || (V.sigma <= 0) || (V.epsk <= 0)) { err = "the dilute viscosity needs positive C, sigma and epsilon_over_k"; return false; }
        if (V.da.size() != V.dt.size()) { err = "the lists of the dilute viscosity have different lengths"; return false; }
    }
    else if (V.dilute == DV_LAESECKE_MUZNY) {
        if ((V.da.size() != 7) || (V.c <= 0)) { err = "the Laesecke-Muzny dilute viscosity needs 7 coefficients a and a positive c"; return false; }
    }
    if (!V.b.empty()) {
        if (V.dilute == DV_NONE) { err = "the initial-density viscosity needs a dilute viscosity"; return false; }
        if ((V.b.size() != V.bt.size()) || (V.sigma <= 0) || (V.epsk <= 0)) { err = "the initial-density viscosity needs lists of equal lengths, sigma and epsilon_over_k"; return false; }
    }
    if (V.residual == RV_POWER) {
        if (V.rp.empty()) { err = "the residual viscosity has no terms"; return false; }
        if (!CheckPowerSum(V.rp, eos, "residual viscosity", err)) return false;
    }
    else if (V.residual == RV_LAESECKE_MUZNY) {
        if ((V.Tt <= 0) || (V.rhotL <= 0)) { err = "the Laesecke-Muzny residual viscosity needs positive T_t and rho_tL"; return false; }
    }

    if ((K.dilute != DC_NONE) && (K.Tred <= 0)) K.Tred = eos.Tc;
    if (K.dn.size() != K.dt.size()) { err = "the lists of the dilute conductivity have different lengths"; return false; }
    if ((K.dilute == DC_ETA0_AND_POWER) && (V.dilute == DV_NONE)) { err = "the dilute conductivity needs a dilute viscosity"; return false; }
    if ((K.dilute == DC_RATIO) && (K.dn.empty() || (K.scale <= 0))) { err = "the dilute conductivity needs coefficients and a positive scale"; return false; }
    if (!CheckPowerSum(K.rp, eos, "residual conductivity", err)) return false;
    if (K.bcrit) {
        if (V.empty()) { err = "the critical enhancement of the conductivity needs the viscosity"; return false; }
        if ((K.R0 <= 0) || (K.xi0 <= 0) || (K.Gamma <= 0) || (K.gam <= 0) || (K.nu <= 0) || (K.qD <= 0) || (K.Tref <= 0)) {
            err = "the critical enhancement needs positive R0, xi0, Gamma, gamma, nu, qD and T_ref"; return false;
        }
        if ((eos.pc <= 0) || (eos.rhoc <= 0)) { err = "the critical enhancement needs the critical pressure and density"; return false; }
    }
    return true;
}

//-----------------------------------------------------------------------------
void HelmholtzTransport::Evaluate(const HelmholtzEOS& eos, double rho, double T,
                                  double& mu, double& mu_rho, double& mu_T,
                                  double& lam, double& lam_rho, double& lam_T) const
{
    const Result& r = State(*this, eos, rho, T);
    const D l = r.lam0 + r.lamr + r.lamc;
    mu = r.mu.v; mu_rho = r.mu.r; mu_T = r.mu.t;
    lam = l.v; lam_rho = l.r; lam_T = l.t;
}

void HelmholtzTransport::Parts(const HelmholtzEOS& eos, double rho, double T, double& mu, double& lam0, double& lamr, double& lamc) const
{
    const Result& r = State(*this, eos, rho, T);
    mu = r.mu.v; lam0 = r.lam0.v; lamr = r.lamr.v; lamc = r.lamc.v;
}
