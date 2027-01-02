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
#include "HelmholtzEOS.h"
#include <cmath>
#include <cstring>
#include <algorithm>

//=============================================================================
// helpers: univariate jets (value and first three derivatives) and
// bivariate third-order Taylor polynomials
//=============================================================================
namespace {

struct Jet { double v, d1, d2, d3; };

inline Jet jmul(const Jet& f, const Jet& g)
{
    return { f.v*g.v,
             f.d1*g.v + f.v*g.d1,
             f.d2*g.v + 2*f.d1*g.d1 + f.v*g.d2,
             f.d3*g.v + 3*f.d2*g.d1 + 3*f.d1*g.d2 + f.v*g.d3 };
}

inline Jet jexp(const Jet& u)
{
    double e = exp(u.v);
    return { e, e*u.d1, e*(u.d2 + u.d1*u.d1), e*(u.d3 + 3*u.d1*u.d2 + u.d1*u.d1*u.d1) };
}

//! x^p for x > 0, given v = x^p
inline Jet jpowv(double x, double p, double v)
{
    return { v, p*v/x, p*(p-1)*v/(x*x), p*(p-1)*(p-2)*v/(x*x*x) };
}

//! |s|^p; all derivatives are finite at s = 0 when p > 3
inline Jet jabspow(double s, double p)
{
    double a = fabs(s), sg = (s >= 0 ? 1.0 : -1.0);
    if (a == 0) return { 0, 0, 0, 0 };
    return { pow(a, p), p*pow(a, p-1)*sg, p*(p-1)*pow(a, p-2), p*(p-1)*(p-2)*pow(a, p-3)*sg };
}

//! bivariate Taylor polynomial of order 3 in (x,y) = (delta - delta0, tau - tau0);
//! c[i][j] is the coefficient of x^i y^j, with i + j <= 3
struct T3 {
    double c[4][4];
    T3() { memset(c, 0, sizeof(c)); }
    explicit T3(double a) { memset(c, 0, sizeof(c)); c[0][0] = a; }
};

inline T3 operator + (const T3& a, const T3& b) { T3 r; for (int i=0; i<4; ++i) for (int j=0; i+j<4; ++j) r.c[i][j] = a.c[i][j] + b.c[i][j]; return r; }
inline T3 operator * (double s, const T3& a) { T3 r; for (int i=0; i<4; ++i) for (int j=0; i+j<4; ++j) r.c[i][j] = s*a.c[i][j]; return r; }
inline T3 operator * (const T3& a, const T3& b)
{
    T3 r;
    for (int i=0; i<4; ++i)
        for (int j=0; i+j<4; ++j) {
            double s = 0;
            for (int i1=0; i1<=i; ++i1)
                for (int j1=0; j1<=j; ++j1) s += a.c[i1][j1]*b.c[i-i1][j-j1];
            r.c[i][j] = s;
        }
    return r;
}

//! univariate jet in delta embedded as a T3
inline T3 fromDelta(const Jet& f) { T3 r; r.c[0][0] = f.v; r.c[1][0] = f.d1; r.c[2][0] = f.d2/2; r.c[3][0] = f.d3/6; return r; }

//! f(u), given f and its first three derivatives at u0 = u.c[0][0]
inline T3 compose(const T3& u, double f0, double f1, double f2, double f3)
{
    T3 h = u; h.c[0][0] = 0;
    T3 h2 = h*h, h3 = h2*h;
    T3 r = f1*h + (f2/2)*h2 + (f3/6)*h3;
    r.c[0][0] += f0;
    return r;
}

inline void addJets(HelmholtzPhi& r, double n, const Jet& F, const Jet& G)
{
    r.f   += n*F.v *G.v;
    r.d   += n*F.d1*G.v;
    r.t   += n*F.v *G.d1;
    r.dd  += n*F.d2*G.v;
    r.dt  += n*F.d1*G.d1;
    r.tt  += n*F.v *G.d2;
    r.ddd += n*F.d3*G.v;
    r.ddt += n*F.d2*G.d1;
    r.dtt += n*F.d1*G.d2;
    r.ttt += n*F.v *G.d3;
}

const int MAXD = 24;        // largest supported integer power of delta
const int MAXL = 12;        // largest supported exponent l
const int MAXT = 64;        // largest integer power of tau taken from the table

} // anonymous namespace

//=============================================================================
double HelmholtzEOS::Ancillary::value(double T) const
{
    const double th = 1 - T/Tr;
    double s = 0;
    for (size_t i=0; i<n.size(); ++i) s += n[i]*pow(th, t[i]);
    if (btau) s *= Tr/T;
    return (bexp ? ref*exp(s) : ref*(1 + s));
}

//=============================================================================
bool HelmholtzEOS::Setup(std::string& err)
{
    m_bsetup = false;
    if ((R <= 0) || (Tc <= 0) || (rhoc <= 0)) { err = "the gas constant, critical temperature and critical density must be positive"; return false; }
    if (Tred <= 0) Tred = Tc;
    if (rhored <= 0) rhored = rhoc;

    auto same = [](size_t n, std::initializer_list<size_t> l) { for (size_t k : l) if (k != n) return false; return true; };
    if (!same(ipn.size(), { ipt.size() })) { err = "ideal power terms: n and t must have the same length"; return false; }
    if (!same(pen.size(), { pec.size(), ped.size(), pet.size() })) { err = "ideal Planck-Einstein terms: n, c, d and theta must have the same length"; return false; }
    if (!same(rn.size(), { rd.size(), rt.size(), rl.size() })) { err = "residual power terms: n, d, t and l must have the same length"; return false; }
    if (!same(gn.size(), { gd.size(), gt.size(), geta.size(), geps.size(), gbeta.size(), ggam.size() })) { err = "Gaussian terms: n, d, t, eta, epsilon, beta and gamma must have the same length"; return false; }
    if (!same(nn.size(), { na.size(), nb.size(), nbeta.size(), nA.size(), nB.size(), nC.size(), nD.size() })) { err = "nonanalytic terms: n, a, b, beta, A, B, C and D must have the same length"; return false; }
    if (rn.empty()) { err = "no residual power terms are defined"; return false; }

    m_maxd = 0; m_maxl = 0;
    for (size_t i=0; i<rn.size(); ++i) {
        if ((rd[i] < 0) || (rd[i] > MAXD)) { err = "residual power terms: d must be an integer between 0 and 24"; return false; }
        if ((rl[i] < 0) || (rl[i] > MAXL)) { err = "residual power terms: l must be an integer between 0 and 12"; return false; }
        m_maxd = std::max(m_maxd, rd[i]); m_maxl = std::max(m_maxl, rl[i]);
    }
    for (size_t i=0; i<gn.size(); ++i) {
        if ((gd[i] < 0) || (gd[i] > MAXD)) { err = "Gaussian terms: d must be an integer between 0 and 24"; return false; }
        m_maxd = std::max(m_maxd, gd[i]);
    }
    for (size_t i=0; i<nn.size(); ++i) {
        if ((na[i] <= 0) || (nb[i] <= 0) || (nbeta[i] <= 0)) { err = "nonanalytic terms: a, b and beta must be positive"; return false; }
    }

    // distinct exponents of tau
    m_tval.clear(); m_tint.clear(); m_rti.clear(); m_gti.clear();
    m_maxt = 0;
    auto index = [this](double t) -> int {
        for (size_t k=0; k<m_tval.size(); ++k) if (m_tval[k] == t) return (int) k;
        m_tval.push_back(t);
        const int ti = (int) t;
        const bool bint = ((double) ti == t) && (ti >= 0) && (ti <= MAXT);
        m_tint.push_back(bint ? ti : -1);
        if (bint) m_maxt = std::max(m_maxt, ti);
        return (int) m_tval.size() - 1;
    };
    for (double t : rt) m_rti.push_back(index(t));
    for (double t : gt) m_gti.push_back(index(t));

    if (rhoL.empty() || rhoV.empty()) { err = "the ancillary equations for the saturated liquid and vapor densities must be defined"; return false; }
    if (rhoL.Tr <= 0) rhoL.Tr = Tc;
    if (rhoV.Tr <= 0) rhoV.Tr = Tc;
    if (pS.Tr <= 0) pS.Tr = Tc;
    if ((rhoL.n.size() != rhoL.t.size()) || (rhoV.n.size() != rhoV.t.size()) || (pS.n.size() != pS.t.size())) { err = "ancillary equations: n and t must have the same length"; return false; }

    m_bsetup = true;
    if (pc <= 0) pc = Pressure(rhoc, Tc);
    return true;
}

//=============================================================================
void HelmholtzEOS::IdealPart(double delta, double tau, HelmholtzPhi& o) const
{
    o.f = log(delta) + a1 + a2*tau + clog*log(tau);
    o.d = 1/delta;
    o.dd = -1/(delta*delta);
    o.ddd = 2/(delta*delta*delta);
    o.t = a2 + clog/tau;
    o.tt = -clog/(tau*tau);
    o.ttt = 2*clog/(tau*tau*tau);
    o.dt = o.ddt = o.dtt = 0;
    for (size_t i=0; i<ipn.size(); ++i) {
        const double t = ipt[i];
        Jet G = jpowv(tau, t, pow(tau, t));
        o.f += ipn[i]*G.v; o.t += ipn[i]*G.d1; o.tt += ipn[i]*G.d2; o.ttt += ipn[i]*G.d3;
    }
    // n ln(c + d exp(theta tau)): with E = d exp(theta tau), S = c + E,
    // d/dtau = n theta E/S, d2 = n theta^2 c E/S^2, d3 = n theta^3 c E (c - E)/S^3
    for (size_t i=0; i<pen.size(); ++i) {
        const double n = pen[i], c = pec[i], th = pet[i];
        const double E = ped[i]*exp(th*tau), S = c + E;
        o.f   += n*log(S);
        o.t   += n*th*E/S;
        o.tt  += n*th*th*c*E/(S*S);
        o.ttt += n*th*th*th*c*E*(c - E)/(S*S*S);
    }
}

//=============================================================================
void HelmholtzEOS::ResidualCompute(double delta, double tau, HelmholtzPhi& r) const
{
    memset(&r, 0, sizeof(HelmholtzPhi));

    // integer powers of delta and tau
    double dp[MAXD+1], tp[MAXT+1];
    dp[0] = tp[0] = 1;
    for (int k=1; k<=m_maxd; ++k) dp[k] = dp[k-1]*delta;
    for (int k=1; k<=m_maxt; ++k) tp[k] = tp[k-1]*tau;

    // jets of tau^t for the distinct exponents t
    const size_t nt = m_tval.size();
    Jet Gt[128];
    std::vector<Jet> Gv;
    Jet* G = Gt;
    if (nt > 128) { Gv.resize(nt); G = Gv.data(); }
    const double lt = log(tau);
    for (size_t k=0; k<nt; ++k) {
        const double t = m_tval[k];
        G[k] = jpowv(tau, t, (m_tint[k] >= 0 ? tp[m_tint[k]] : exp(t*lt)));
    }

    // exp(-delta^l) jets
    Jet E[MAXL+1];
    for (int l=1; l<=m_maxl; ++l) {
        Jet u = jpowv(delta, l, dp[l]);
        E[l] = jexp({ -u.v, -u.d1, -u.d2, -u.d3 });
    }

    // power terms
    const size_t nr = rn.size();
    for (size_t i=0; i<nr; ++i) {
        Jet F = jpowv(delta, rd[i], dp[rd[i]]);
        if (rl[i] > 0) F = jmul(F, E[rl[i]]);
        addJets(r, rn[i], F, G[m_rti[i]]);
    }

    // Gaussian terms
    for (size_t i=0; i<gn.size(); ++i) {
        const double sd = delta - geps[i], st = tau - ggam[i];
        Jet F = jmul(jpowv(delta, gd[i], dp[gd[i]]), jexp({ -geta[i]*sd*sd, -2*geta[i]*sd, -2*geta[i], 0 }));
        Jet H = jmul(G[m_gti[i]], jexp({ -gbeta[i]*st*st, -2*gbeta[i]*st, -2*gbeta[i], 0 }));
        addJets(r, gn[i], F, H);
    }

    // nonanalytic terms
    if (nn.empty()) return;
    // at the critical point itself (delta = tau = 1) these terms have the form 0*inf;
    // evaluate them at a density that is 1e-9 larger instead
    if ((fabs(delta - 1) < 1e-9) && (fabs(tau - 1) < 1e-9)) delta = 1 + 1e-9;
    const double s = delta - 1, st = tau - 1;
    T3 x; x.c[1][0] = 1;        // delta - delta0
    T3 y; y.c[0][1] = 1;        // tau - tau0
    T3 D = T3(delta) + x;       // delta
    T3 sx = T3(s) + x, sy = T3(st) + y;
    T3 sx2 = sx*sx, sy2 = sy*sy;
    for (size_t i=0; i<nn.size(); ++i) {
        // theta = (1 - tau) + A |delta-1|^(1/beta)
        T3 theta = T3(-st) + (-1.0)*y + nA[i]*fromDelta(jabspow(s, 1/nbeta[i]));
        // Delta = theta^2 + B |delta-1|^(2a)
        T3 Del = theta*theta + nB[i]*fromDelta(jabspow(s, 2*na[i]));
        const double D0 = std::max(Del.c[0][0], 1e-200);
        const double b = nb[i];
        const double p0 = pow(D0, b);
        T3 Db = compose(Del, p0, b*p0/D0, b*(b-1)*p0/(D0*D0), b*(b-1)*(b-2)*p0/(D0*D0*D0));
        // psi = exp(-C (delta-1)^2 - D (tau-1)^2)
        T3 arg = (-nC[i])*sx2 + (-nD[i])*sy2;
        const double e0 = exp(arg.c[0][0]);
        T3 psi = compose(arg, e0, e0, e0, e0);
        T3 f = nn[i]*(Db*(D*psi));
        r.f   += f.c[0][0];
        r.d   += f.c[1][0];
        r.t   += f.c[0][1];
        r.dd  += 2*f.c[2][0];
        r.dt  += f.c[1][1];
        r.tt  += 2*f.c[0][2];
        r.ddd += 6*f.c[3][0];
        r.ddt += 2*f.c[2][1];
        r.dtt += 2*f.c[1][2];
        r.ttt += 6*f.c[0][3];
    }
}

//-----------------------------------------------------------------------------
void HelmholtzEOS::ResidualPart(double delta, double tau, HelmholtzPhi& r) const
{
    // the same state is typically requested several times in a row, so keep the last ones
    // (two slots, since the transport properties also need a second state)
    static thread_local const HelmholtzEOS* ce[2] = { nullptr, nullptr };
    static thread_local double cd[2] = { -1, -1 }, ct[2] = { -1, -1 };
    static thread_local HelmholtzPhi cphi[2];
    static thread_local int last = 0;
    for (int k=0; k<2; ++k)
        if ((ce[k] == this) && (delta == cd[k]) && (tau == ct[k])) { r = cphi[k]; last = k; return; }
    const int k = 1 - last;
    ResidualCompute(delta, tau, cphi[k]);
    ce[k] = this; cd[k] = delta; ct[k] = tau; last = k;
    r = cphi[k];
}

//=============================================================================
bool HelmholtzEOS::Evaluate(double rho, double T, HelmholtzState& st) const
{
    if ((rho <= 0) || (T <= 0) || !m_bsetup) return false;
    const double delta = rho/rhored, tau = Tred/T;
    HelmholtzPhi o, r;
    IdealPart(delta, tau, o);
    ResidualPart(delta, tau, r);

    st.rho = rho; st.T = T;
    const double dr1 = delta*r.d, dr2 = delta*delta*r.dd, dr3 = delta*delta*delta*r.ddd;
    st.p        = rho*R*T*(1 + dr1);
    st.p_rho    = R*T*(1 + 2*dr1 + dr2);
    st.p_rhorho = R*T/rho*(2*dr1 + 4*dr2 + dr3);
    st.p_T      = rho*R*(1 + dr1 - delta*tau*r.dt);
    st.p_TT     = rho*R/T*delta*tau*tau*r.dtt;
    st.p_rhoT   = R*(1 + 2*dr1 + dr2 - 2*delta*tau*r.dt - delta*delta*tau*r.ddt);

    const double phi = o.f + r.f, phit = o.t + r.t, phitt = o.tt + r.tt, phittt = o.ttt + r.ttt;
    st.a  = R*T*phi;
    st.s  = R*(tau*phit - phi);
    st.u  = R*T*tau*phit;
    st.h  = st.u + st.p/rho;
    st.cv = -R*tau*tau*phitt;
    st.cv_T   = R*tau*tau*(2*phitt + tau*phittt)/T;
    st.cv_rho = -R*tau*tau*r.dtt/rhored;
    st.cp = st.cv + T*st.p_T*st.p_T/(rho*rho*st.p_rho);
    st.w  = (st.p_rho*st.cp/st.cv > 0 ? sqrt(st.p_rho*st.cp/st.cv) : 0);
    return true;
}

//-----------------------------------------------------------------------------
double HelmholtzEOS::Pressure(double rho, double T) const
{
    HelmholtzPhi r;
    const double delta = rho/rhored;
    ResidualPart(delta, Tred/T, r);
    return rho*R*T*(1 + delta*r.d);
}

double HelmholtzEOS::dPressure_dRho(double rho, double T) const
{
    HelmholtzPhi r;
    const double delta = rho/rhored;
    ResidualPart(delta, Tred/T, r);
    return R*T*(1 + 2*delta*r.d + delta*delta*r.dd);
}

//=============================================================================
double HelmholtzEOS::SaturationPressure(double T) const
{
    if (T >= Tc) return pc;
    if (pS.empty()) return 0;
    return pS.value(T);
}

double HelmholtzEOS::SaturatedLiquidDensity(double T) const
{
    if (T >= Tc) return rhoc;
    return rhoL.value(T);
}

double HelmholtzEOS::SaturatedVaporDensity(double T) const
{
    if (T >= Tc) return rhoc;
    return rhoV.value(T);
}

//=============================================================================
//! safeguarded Newton iteration for p(rho) = p on [lo,hi], with f(lo) < 0 < f(hi)
bool HelmholtzEOS::SolveBracket(double T, double p, double lo, double hi, double& rho) const
{
    rho = 0.5*(lo + hi);
    for (int iter=0; iter<200; ++iter) {
        double f = Pressure(rho, T) - p;
        if (f < 0) lo = rho; else hi = rho;
        double df = dPressure_dRho(rho, T);
        double rn = (df > 0 ? rho - f/df : 0.5*(lo + hi));
        if ((rn <= lo) || (rn >= hi)) rn = 0.5*(lo + hi);
        double d = rn - rho;
        rho = rn;
        if ((fabs(d) <= 1e-13*rho) || (hi - lo <= 1e-14*rho)) return true;
    }
    return false;
}

bool HelmholtzEOS::Density(double T, double p, bool bliquid, double& rho) const
{
    if ((T <= 0) || (p <= 0) || !m_bsetup) return false;
    const double rhomax = 1000*rhoc;
    double lo, hi;
    if (T >= Tc) {
        // grow the upper bound gradually from twice the critical density: an ideal-gas
        // estimate can land beyond the range where the pressure increases with density
        hi = 2*rhoc;
        while (Pressure(hi, T) < p) {
            if (dPressure_dRho(hi, T) <= 0) return false;
            hi *= 1.1; if (hi > rhomax) return false;
        }
        lo = std::min(1e-6*rhoc, 0.5*p/(R*T));
        while (Pressure(lo, T) > p) lo *= 0.5;
        return SolveBracket(T, p, lo, hi, rho);
    }

    if (bliquid) {
        // stable branch starts at the saturated liquid; move up if the ancillary estimate is not stable
        lo = SaturatedLiquidDensity(T);
        if (!(lo > 0)) lo = rhoc;
        while (dPressure_dRho(lo, T) <= 0) { lo *= 1.001; if (lo > rhomax) return false; }
        if (Pressure(lo, T) > p) {
            // metastable (superheated) liquid: move down toward the spinodal
            hi = lo;
            for (;;) {
                double r = lo*0.999;
                if (dPressure_dRho(r, T) <= 0) return false;
                lo = r;
                if (Pressure(lo, T) < p) break;
                hi = lo;
            }
        }
        else {
            hi = std::max(1.02*lo, 3*rhoc);
            while (Pressure(hi, T) < p) { hi *= 1.05; if (hi > rhomax) return false; }
        }
    }
    else {
        hi = SaturatedVaporDensity(T);
        if (!(hi > 0)) hi = rhoc;
        while (dPressure_dRho(hi, T) <= 0) { hi *= 0.999; if (hi < 1e-12*rhoc) return false; }
        if (Pressure(hi, T) < p) {
            // metastable (subcooled) vapor: move up toward the spinodal
            lo = hi;
            for (;;) {
                double r = hi*1.001;
                if (dPressure_dRho(r, T) <= 0) return false;
                hi = r;
                if (Pressure(hi, T) > p) break;
                lo = hi;
            }
        }
        else {
            lo = std::min(0.5*hi, 0.5*p/(R*T));
            while (Pressure(lo, T) > p) lo *= 0.5;
        }
    }
    return SolveBracket(T, p, lo, hi, rho);
}

//=============================================================================
bool HelmholtzUnitScales(const char* szunits, double& L, double& M, double& t)
{
    L = M = t = 1;
    if ((szunits == nullptr) || (szunits[0] == 0)) return true;
    std::string s(szunits);
    if (s == "SI") return true;
    if (s == "CGS") { L = 1e-2; M = 1e-3; return true; }

    // generic form: length-(force or mass)-time, e.g. mm-N-s, mm-kg-s, um-nN-s
    size_t i1 = s.find('-'), i2 = s.rfind('-');
    if ((i1 == std::string::npos) || (i1 == i2)) return false;
    std::string sl = s.substr(0, i1), sm = s.substr(i1+1, i2-i1-1), stm = s.substr(i2+1);

    auto prefix = [](const std::string& p, double& f) -> bool {
        if (p == "") f = 1; else if (p == "k") f = 1e3; else if (p == "c") f = 1e-2; else if (p == "m") f = 1e-3;
        else if (p == "u") f = 1e-6; else if (p == "n") f = 1e-9; else return false;
        return true;
    };
    if ((sl.empty()) || (sl.back() != 'm') || !prefix(sl.substr(0, sl.size()-1), L)) return false;
    if ((stm.empty()) || (stm.back() != 's') || !prefix(stm.substr(0, stm.size()-1), t)) return false;
    if (sm.empty()) return false;
    double f;
    if (sm.back() == 'N') {
        if (!prefix(sm.substr(0, sm.size()-1), f)) return false;
        M = f*t*t/L;        // force unit = M L / t^2
    }
    else if (sm.back() == 'g') {
        if (!prefix(sm.substr(0, sm.size()-1), f)) return false;
        M = f*1e-3;
    }
    else if (sm == "t") M = 1e3;
    else return false;
    return true;
}
