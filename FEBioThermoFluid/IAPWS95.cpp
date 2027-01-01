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
#include "IAPWS95.h"
#include <cmath>
#include <cstring>
#include <string>
#include <algorithm>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace IAPWS95 {

//=============================================================================
// coefficients of IAPWS R6-95(2018)
//=============================================================================

// ideal-gas part, Table 1
static const double n0[9] = { 0, -8.3204464837497, 6.6832105275932, 3.00632,
    0.012436, 0.97315, 1.27950, 0.96956, 0.24873 };
static const double g0[9] = { 0, 0, 0, 0,
    1.28728967, 3.53734222, 7.74073708, 9.24437796, 27.5075105 };

// residual part, Table 2: polynomial and exponential terms 1-51
static const int NREG = 51;
static const int cr[NREG] = {
    0,0,0,0,0,0,0,
    1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,
    2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,
    3,3,3,3,
    4,
    6,6,6,6 };
static const int dr[NREG] = {
    1,1,1,2,2,3,4,
    1,1,1,2,2,3,4,4,5,7,9,10,11,13,15,
    1,2,2,2,3,4,4,4,5,6,6,7,9,9,9,9,9,10,10,12,
    3,4,4,5,
    14,
    3,6,6,6 };
static const double tr[NREG] = {
    -0.5,0.875,1.0,0.5,0.75,0.375,1.0,
    4,6,12,1,5,4,2,13,9,3,4,11,4,13,1,
    7,1,9,10,10,3,7,10,10,6,10,10,1,2,3,4,8,6,9,8,
    16,22,23,23,
    10,
    50,44,46,50 };
static const double nr[NREG] = {
     0.12533547935523e-1,
     0.78957634722828e1,
    -0.87803203303561e1,
     0.31802509345418,
    -0.26145533859358,
    -0.78199751687981e-2,
     0.88089493102134e-2,
    -0.66856572307965,
     0.20433810950965,
    -0.66212605039687e-4,
    -0.19232721156002,
    -0.25709043003438,
     0.16074868486251,
    -0.40092828925807e-1,
     0.39343422603254e-6,
    -0.75941377088144e-5,
     0.56250979351888e-3,
    -0.15608652257135e-4,
     0.11537996422951e-8,
     0.36582165144204e-6,
    -0.13251180074668e-11,
    -0.62639586912454e-9,
    -0.10793600908932,
     0.17611491008752e-1,
     0.22132295167546,
    -0.40247669763528,
     0.58083399985759,
     0.49969146990806e-2,
    -0.31358700712549e-1,
    -0.74315929710341,
     0.47807329915480,
     0.20527940895948e-1,
    -0.13636435110343,
     0.14180634400617e-1,
     0.83326504880713e-2,
    -0.29052336009585e-1,
     0.38615085574206e-1,
    -0.20393486513704e-1,
    -0.16554050063734e-2,
     0.19955571979541e-2,
     0.15870308324157e-3,
    -0.16388568342530e-4,
     0.43613615723811e-1,
     0.34994005463765e-1,
    -0.76788197844621e-1,
     0.22446277332006e-1,
    -0.62689710414685e-4,
    -0.55711118565645e-9,
    -0.19905718354408,
     0.31777497330738,
    -0.11841182425981 };

// Gaussian bell-shaped terms 52-54
static const int    dg[3] = { 3, 3, 3 };
static const double tg[3] = { 0, 1, 4 };
static const double ng[3] = { -0.31306260323435e2, 0.31546140237781e2, -0.25213154341695e4 };
static const double ag[3] = { 20, 20, 20 };
static const double bg[3] = { 150, 150, 250 };
static const double gg[3] = { 1.21, 1.21, 1.25 };
static const double eg[3] = { 1, 1, 1 };

// nonanalytic terms 55-56
static const double an[2] = { 3.5, 3.5 };
static const double bn[2] = { 0.85, 0.95 };
static const double Bn[2] = { 0.2, 0.2 };
static const double nn[2] = { -0.14874640856724, 0.31806110878444 };
static const double Cn[2] = { 28, 32 };
static const double Dn[2] = { 700, 800 };
static const double An[2] = { 0.32, 0.32 };
static const double betan[2] = { 0.3, 0.3 };

//=============================================================================
// the IAPWS-95 equation of state as a HelmholtzEOS
//=============================================================================
static HelmholtzEOS* MakeWater()
{
    HelmholtzEOS* e = new HelmholtzEOS;
    e->name = "water";
    e->reference = "IAPWS R6-95(2018); W. Wagner and A. Pruss, J. Phys. Chem. Ref. Data 31:387 (2002)";
    e->R = R; e->Tc = Tc; e->rhoc = rhoc; e->pc = pc;
    e->Tmin = 273.16; e->Tmax = 1273; e->pmax = 1e9;

    e->a1 = n0[1]; e->a2 = n0[2]; e->clog = n0[3];
    for (int i=4; i<=8; ++i) {
        // n ln(1 - exp(-gamma tau))
        e->pen.push_back(n0[i]); e->pec.push_back(1); e->ped.push_back(-1); e->pet.push_back(-g0[i]);
    }
    for (int i=0; i<NREG; ++i) {
        e->rn.push_back(nr[i]); e->rd.push_back(dr[i]); e->rt.push_back(tr[i]); e->rl.push_back(cr[i]);
    }
    for (int i=0; i<3; ++i) {
        e->gn.push_back(ng[i]); e->gd.push_back(dg[i]); e->gt.push_back(tg[i]);
        e->geta.push_back(ag[i]); e->geps.push_back(eg[i]); e->gbeta.push_back(bg[i]); e->ggam.push_back(gg[i]);
    }
    for (int i=0; i<2; ++i) {
        e->nn.push_back(nn[i]); e->na.push_back(an[i]); e->nb.push_back(bn[i]); e->nbeta.push_back(betan[i]);
        e->nA.push_back(An[i]); e->nB.push_back(Bn[i]); e->nC.push_back(Cn[i]); e->nD.push_back(Dn[i]);
    }

    // auxiliary equations, IAPWS R6-95 Eqs. 2.5-2.7
    e->pS.bexp = true; e->pS.btau = true; e->pS.Tr = Tc; e->pS.ref = pc;
    e->pS.n = { -7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502 };
    e->pS.t = { 1, 1.5, 3, 3.5, 4, 7.5 };
    e->rhoL.bexp = false; e->rhoL.btau = false; e->rhoL.Tr = Tc; e->rhoL.ref = rhoc;
    e->rhoL.n = { 1.99274064, 1.09965342, -0.510839303, -1.75493479, -45.5170352, -6.74694450e5 };
    e->rhoL.t = { 1./3., 2./3., 5./3., 16./3., 43./3., 110./3. };
    e->rhoV.bexp = true; e->rhoV.btau = false; e->rhoV.Tr = Tc; e->rhoV.ref = rhoc;
    e->rhoV.n = { -2.03150240, -2.68302940, -5.38626492, -17.2991605, -44.7586581, -63.9201063 };
    e->rhoV.t = { 2./6., 4./6., 8./6., 18./6., 37./6., 71./6. };

    std::string err;
    e->Setup(err);
    return e;
}

const HelmholtzEOS& Water()
{
    static const HelmholtzEOS* water = MakeWater();
    return *water;
}

void IdealPart(double delta, double tau, Phi& o) { Water().IdealPart(delta, tau, o); }
void ResidualPart(double delta, double tau, Phi& r) { Water().ResidualPart(delta, tau, r); }
bool Evaluate(double rho, double T, State& st) { return Water().Evaluate(rho, T, st); }
double Pressure(double rho, double T) { return Water().Pressure(rho, T); }
double SaturationPressure(double T) { return Water().SaturationPressure(T); }
double SaturatedLiquidDensity(double T) { return Water().SaturatedLiquidDensity(T); }
double SaturatedVaporDensity(double T) { return Water().SaturatedVaporDensity(T); }
bool Density(double T, double p, bool bliquid, double& rho) { return Water().Density(T, p, bliquid, rho); }

//=============================================================================
// transport properties
//=============================================================================
namespace {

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

struct Transport { double mu, mu_rho, mu_T, lam, lam_rho, lam_T; };

void TransportCompute(double rho, double T, Transport& tr)
{
    const double rb = rho/rhoc, Tb = T/Tc, TRb = 1.5;
    State st, sR;
    Evaluate(rho, T, st);
    Evaluate(rho, TRb*Tc, sR);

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
    tr.lam     = 1e-3*(l01 + l2);
    tr.lam_rho = 1e-3*(l01*ll_rb/rhoc + l2_r);
    tr.lam_T   = 1e-3*(l01*ll_Tb/Tc   + l2_T);
}

//! transport properties at (rho,T), keeping the last state
const Transport& TransportState(double rho, double T)
{
    static thread_local double cr = -1, cT = -1;
    static thread_local Transport ctr;
    if ((rho != cr) || (T != cT)) {
        TransportCompute(rho, T, ctr);
        cr = rho; cT = T;
    }
    return ctr;
}

} // anonymous namespace

//-----------------------------------------------------------------------------
double Viscosity(double rho, double T)
{
    return TransportState(rho, T).mu;
}

void Viscosity(double rho, double T, double& mu, double& mu_rho, double& mu_T)
{
    const Transport& tr = TransportState(rho, T);
    mu = tr.mu; mu_rho = tr.mu_rho; mu_T = tr.mu_T;
}

double ThermalConductivity(double rho, double T)
{
    return TransportState(rho, T).lam;
}

void ThermalConductivity(double rho, double T, double& lam, double& lam_rho, double& lam_T)
{
    const Transport& tr = TransportState(rho, T);
    lam = tr.lam; lam_rho = tr.lam_rho; lam_T = tr.lam_T;
}

//=============================================================================
bool UnitScales(const char* szunits, double& L, double& M, double& t)
{
    return HelmholtzUnitScales(szunits, L, M, t);
}

} // namespace IAPWS95
