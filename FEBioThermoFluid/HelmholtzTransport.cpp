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

//-----------------------------------------------------------------------------
// IAPWS formulations for water: IAPWS 2008 viscosity (Huber et al., J. Phys. Chem. Ref.
// Data 38:101, 2009) and IAPWS 2011 thermal conductivity (Huber et al., J. Phys. Chem.
// Ref. Data 41:033102, 2012), both with their critical enhancement. The derivatives of
// the critical enhancements with respect to the correlation length are by central
// differences; the thermodynamic quantities come from the (IAPWS-95) equation of state.
namespace iapws {

// plain doubles here: use the standard functions, not the overloads for D above
using std::exp; using std::log; using std::sqrt; using std::pow; using std::atan;
using std::acos; using std::sin; using std::tan; using std::fabs;

// reducing constants of the formulations (those of IAPWS-95)
const double Tc   = 647.096;        // K
const double rhoc = 322.0;          // kg/m^3
const double pc   = 22.064e6;       // Pa
const double R    = 461.51805;      // J/(kg K)

const double H0[4] = { 1.67752, 2.20462, 0.6366564, -0.241605 };
const double H1[6][7] = {
    {  5.20094e-1,  2.22531e-1, -2.81378e-1,  1.61913e-1, -3.25372e-2,  0,           0 },
    {  8.50895e-2,  9.99115e-1, -9.06851e-1,  2.57399e-1,  0,           0,           0 },
    { -1.08374,     1.88797,    -7.72479e-1,  0,           0,           0,           0 },
    { -2.89555e-1,  1.26613,    -4.89837e-1,  0,           6.98452e-2,  0,          -4.35673e-3 },
    {  0,           0,          -2.57040e-1,  0,           0,           8.72102e-3,  0 },
    {  0,           1.20573e-1,  0,           0,           0,           0,          -5.93264e-4 } };
const double L0[5] = { 2.443221e-3, 1.323095e-2, 6.770357e-3, -3.454586e-3, 4.096266e-4 };
const double L1[5][6] = {
    {  1.60397357, -0.646013523,  0.111443906,  0.102997357, -0.0504123634,  0.00609859258 },
    {  2.33771842, -2.78843778,   1.53616167,  -0.463045512,  0.0832827019, -0.00719201245 },
    {  2.19650529, -4.54580785,   3.55777244,  -1.40944978,   0.275418278,  -0.0205938816 },
    { -1.21051378,  1.60812989,  -0.621178141,  0.0716373224, 0,             0 },
    { -2.7203370,   4.57586331,  -3.18369245,   1.1168348,   -0.19268305,    0.012913842 } };

//! ln of the background part f0(Tb)*exp(rb*S1(1/Tb-1, rb-1)), with f0 = c*sqrt(Tb)/sum_i a_i/Tb^i,
//! and its derivatives with respect to rb and Tb
template <int NA, int NI, int NJ>
void Background(const double (&a)[NA], const double (&b)[NI][NJ], double c, double rb, double Tb,
                double& f, double& f_rb, double& f_Tb)
{
    double S0 = 0, S0T = 0, ti = 1;
    for (int i=0; i<NA; ++i, ti /= Tb) { S0 += a[i]*ti; S0T -= i*a[i]*ti/Tb; }
    const double x = 1/Tb - 1, z = rb - 1;
    double xp[NI+1], zp[NJ+1];
    xp[0] = zp[0] = 1;
    for (int i=1; i<=NI; ++i) xp[i] = xp[i-1]*x;
    for (int j=1; j<=NJ; ++j) zp[j] = zp[j-1]*z;
    double S1 = 0, S1x = 0, S1z = 0;
    for (int i=0; i<NI; ++i)
        for (int j=0; j<NJ; ++j) {
            if (b[i][j] == 0) continue;
            S1 += b[i][j]*xp[i]*zp[j];
            if (i > 0) S1x += i*b[i][j]*xp[i-1]*zp[j];
            if (j > 0) S1z += j*b[i][j]*xp[i]*zp[j-1];
        }
    f = log(c) + 0.5*log(Tb) - log(S0) + rb*S1;
    f_rb = S1 + rb*S1z;
    f_Tb = 0.5/Tb - S0T/S0 - rb*S1x/(Tb*Tb);
}

//! Y(xi) of the IAPWS 2008 viscosity critical enhancement, mu2 = exp(0.068 Y)
double ViscosityY(double xi)
{
    const double qC = 1/1.9, qD = 1/1.1;
    if (xi <= 0) return 0;
    const double c = qC*xi;
    if (xi <= 0.3817016416) {
        const double d = qD*xi;
        return 0.2*c*pow(d, 5)*(1 - c + c*c - 765./504.*d*d);
    }
    const double psiD = acos(1/sqrt(1 + qD*qD*xi*xi));
    const double w = sqrt(fabs((c - 1)/(c + 1)))*tan(psiD/2);
    const double Lw = (c > 1 ? log((1 + w)/(1 - w)) : 2*atan(fabs(w)));
    return sin(3*psiD)/12 - sin(2*psiD)/(4*c) + (1 - 1.25*c*c)*sin(psiD)/(c*c)
         - ((1 - 1.5*c*c)*psiD - pow(fabs(c*c - 1), 1.5)*Lw)/(c*c*c);
}

//! critical enhancement of the IAPWS 2011 conductivity (units of 1e-3 W/(m K)),
//! from v = { rb, Tb, cp/R, cp/cv, mu/1e-6 Pa s, xi (nm) }
double Lambda2(const double* v)
{
    const double Lambda = 177.8514, qD = 1/0.40;
    const double rb = v[0], Tb = v[1], cpb = v[2], kap = v[3], mub = v[4], xi = v[5];
    const double y = qD*xi;
    if (y < 1.2e-7) return 0;
    const double Z = 2/(M_PI*y)*((1 - 1/kap)*atan(y) + y/kap - (1 - exp(-1/(1/y + y*y/(3*rb*rb)))));
    return Lambda*rb*cpb*Tb/mub*Z;
}

struct Transport { double mu, mu_rho, mu_T, lam, lam_rho, lam_T, lam01, lam2; };

void Compute(const HelmholtzEOS& eos, double rho, double T, Transport& tr)
{
    const double rb = rho/rhoc, Tb = T/Tc, TRb = 1.5;
    HelmholtzState st, sR;
    eos.Evaluate(rho, T, st);
    eos.Evaluate(rho, TRb*Tc, sR);

    // correlation length xi (nm) and its derivatives
    double xi = 0, xi_r = 0, xi_T = 0;
    if ((st.p_rho > 0) && (sR.p_rho > 0)) {
        const double C = pc/rhoc;
        const double zeta = C/st.p_rho;
        const double zeta_r = -zeta*st.p_rhorho/st.p_rho, zeta_T = -zeta*st.p_rhoT/st.p_rho;
        const double zR = C/sR.p_rho, zR_r = -zR*sR.p_rhorho/sR.p_rho;
        const double dchi = rb*(zeta - zR*TRb/Tb);
        if (dchi > 0) {
            const double xi0 = 0.13, Gam0 = 0.06, nu = 0.630, gam = 1.239;
            const double dchi_r = dchi/rho + rb*(zeta_r - zR_r*TRb/Tb);
            const double dchi_T = rb*(zeta_T + zR*TRb/(Tb*Tb*Tc));
            xi = xi0*pow(dchi/Gam0, nu/gam);
            xi_r = xi*(nu/gam)*dchi_r/dchi;
            xi_T = xi*(nu/gam)*dchi_T/dchi;
        }
    }

    // viscosity mu = mu0 mu1 mu2
    double lm, lm_rb, lm_Tb;
    Background(H0, H1, 100.0, rb, Tb, lm, lm_rb, lm_Tb);
    const double xmu = 0.068;
    double Y = 0, Yx = 0;
    if (xi > 0) {
        Y = ViscosityY(xi);
        const double h = 1e-6*xi;
        Yx = (ViscosityY(xi + h) - ViscosityY(xi - h))/(2*h);
    }
    tr.mu = 1e-6*exp(lm + xmu*Y);
    tr.mu_rho = tr.mu*(lm_rb/rhoc + xmu*Yx*xi_r);
    tr.mu_T   = tr.mu*(lm_Tb/Tc   + xmu*Yx*xi_T);

    // conductivity lam = lam0 lam1 + lam2
    double ll, ll_rb, ll_Tb;
    Background(L0, L1, 1.0, rb, Tb, ll, ll_rb, ll_Tb);
    const double l01 = exp(ll);
    double l2 = 0, l2_r = 0, l2_T = 0;
    if ((xi > 0) && (st.cv > 0) && (st.cp > 0)) {
        const double r2 = rho*rho, pr = st.p_rho, pT = st.p_T, cp = st.cp, cv = st.cv;
        const double cp_r = st.cv_rho + T*(2*pT*st.p_rhoT/(r2*pr) - 2*pT*pT/(r2*rho*pr) - pT*pT*st.p_rhorho/(r2*pr*pr));
        const double cp_T = st.cv_T + pT*pT/(r2*pr) + T*(2*pT*st.p_TT/(r2*pr) - pT*pT*st.p_rhoT/(r2*pr*pr));
        double v[6] = { rb, Tb, cp/R, cp/cv, tr.mu/1e-6, xi };
        const double v_r[6] = { 1/rhoc, 0, cp_r/R, (cp_r - cp/cv*st.cv_rho)/cv, tr.mu_rho/1e-6, xi_r };
        const double v_T[6] = { 0, 1/Tc, cp_T/R, (cp_T - cp/cv*st.cv_T)/cv, tr.mu_T/1e-6, xi_T };
        l2 = Lambda2(v);
        if (l2 != 0) {
            // partial derivatives of the closed-form lam2 by central differences
            for (int k=0; k<6; ++k) {
                const double v0 = v[k], h = 1e-6*fabs(v0);
                v[k] = v0 + h; const double fp = Lambda2(v);
                v[k] = v0 - h; const double fm = Lambda2(v);
                v[k] = v0;
                const double dk = (fp - fm)/(2*h);
                l2_r += dk*v_r[k];
                l2_T += dk*v_T[k];
            }
        }
    }
    tr.lam01   = 1e-3*l01;
    tr.lam2    = 1e-3*l2;
    tr.lam     = 1e-3*(l01 + l2);
    tr.lam_rho = 1e-3*(l01*ll_rb/rhoc + l2_r);
    tr.lam_T   = 1e-3*(l01*ll_Tb/Tc   + l2_T);
}

//! transport properties at (rho,T), keeping the last state
const Transport& State(const HelmholtzEOS& eos, double rho, double T)
{
    static thread_local const HelmholtzEOS* ce = nullptr;
    static thread_local double cr = -1, cT = -1;
    static thread_local Transport ctr;
    if ((&eos != ce) || (rho != cr) || (T != cT)) {
        Compute(eos, rho, T, ctr);
        ce = &eos; cr = rho; cT = T;
    }
    return ctr;
}

} // namespace iapws

} // anonymous namespace

//-----------------------------------------------------------------------------
bool HelmholtzTransport::Setup(const HelmholtzEOS& eos, std::string& err)
{
    Viscosity& V = visc;
    Conductivity& K = cond;

    // the IAPWS formulations are for water, with the constants of IAPWS-95
    if (V.iapws || K.iapws) {
        if (V.iapws && ((V.dilute != DV_NONE) || !V.b.empty() || (V.residual != RV_NONE))) { err = "the IAPWS viscosity takes no other data"; return false; }
        if (K.iapws && ((K.dilute != DC_NONE) || !K.rp.empty() || K.bcrit)) { err = "the IAPWS conductivity takes no other data"; return false; }
        const bool bwater = (fabs(eos.R - iapws::R) <= 1e-9*iapws::R) && (fabs(eos.Tc - iapws::Tc) <= 1e-9*iapws::Tc) && (fabs(eos.rhoc - iapws::rhoc) <= 1e-9*iapws::rhoc);
        if (!bwater) { err = "the IAPWS viscosity and conductivity are for water: the equation of state must have the constants of IAPWS-95 (R, Tc, rhoc)"; return false; }
    }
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
        if (V.empty() || V.iapws) { err = "the critical enhancement of the conductivity needs a viscosity correlation of this file (not IAPWS)"; return false; }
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
    mu = mu_rho = mu_T = lam = lam_rho = lam_T = 0;
    if (visc.iapws || cond.iapws) {
        const iapws::Transport& w = iapws::State(eos, rho, T);
        if (visc.iapws) { mu = w.mu; mu_rho = w.mu_rho; mu_T = w.mu_T; }
        if (cond.iapws) { lam = w.lam; lam_rho = w.lam_rho; lam_T = w.lam_T; }
        if (visc.iapws && cond.iapws) return;
    }

    const Result& r = State(*this, eos, rho, T);
    if (!visc.iapws) { mu = r.mu.v; mu_rho = r.mu.r; mu_T = r.mu.t; }
    if (!cond.iapws) {
        const D l = r.lam0 + r.lamr + r.lamc;
        lam = l.v; lam_rho = l.r; lam_T = l.t;
    }
}

void HelmholtzTransport::Parts(const HelmholtzEOS& eos, double rho, double T, double& mu, double& lam0, double& lamr, double& lamc) const
{
    // IAPWS conductivity: lam0 holds the background part lam0*lam1, lamc the critical enhancement
    if (visc.iapws || cond.iapws) {
        const iapws::Transport& w = iapws::State(eos, rho, T);
        mu = lam0 = lamr = lamc = 0;
        if (visc.iapws) mu = w.mu;
        if (cond.iapws) { lam0 = w.lam01; lamc = w.lam2; }
        if (visc.iapws && cond.iapws) return;
    }
    const Result& r = State(*this, eos, rho, T);
    if (!visc.iapws) mu = r.mu.v;
    if (!cond.iapws) { lam0 = r.lam0.v; lamr = r.lamr.v; lamc = r.lamc.v; }
}
