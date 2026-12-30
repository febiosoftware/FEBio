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



#include "stdafx.h"
#include <limits>
#include <cmath>
#include "FEReactivePlasticReturnMap.h"
#include "FEElasticMaterial.h"
#include "FEDamageCriterion.h"

//-----------------------------------------------------------------------------
FEReactivePlasticReturnMap::FEReactivePlasticReturnMap(FEElasticMaterial* pBase, FEDamageCriterion* pCrit, bool isochoric, double rtol)
{
    m_pBase = pBase;
    m_pCrit = pCrit;
    m_isochrc = isochoric;
    m_rtol = rtol;
}

//-----------------------------------------------------------------------------
tens4ds FEReactivePlasticReturnMap::NumericalTangent(const mat3d& F, const std::function<mat3ds(const mat3d&)>& tau, double h)
{
    // symmetric basis E_b in the order xx, yy, zz, xy, yz, xz (the tens4ds ordering)
    const int ii[6] = {0,1,2,0,1,0};
    const int jj[6] = {0,1,2,1,2,2};
    double J = F.det();
    double D[6][6];
    for (int b=0; b<6; ++b) {
        mat3d E; E.zero();
        E[ii[b]][jj[b]] += 0.5; E[jj[b]][ii[b]] += 0.5;
        mat3d I = mat3dd(1);
        mat3ds tp = tau((I + E*h)*F);
        mat3ds tm = tau((I - E*h)*F);
        mat3ds dt = (tp - tm)/(2*h);
        mat3ds t = (tp + tm)*0.5;
        mat3ds Es = E.sym();
        mat3ds cE = (dt - (Es*t + t*Es).sym())/J;
        D[0][b] = cE.xx(); D[1][b] = cE.yy(); D[2][b] = cE.zz();
        D[3][b] = cE.xy(); D[4][b] = cE.yz(); D[5][b] = cE.xz();
    }
    // enforce the major symmetry required by tens4ds
    double S[6][6];
    for (int a=0; a<6; ++a)
        for (int b=0; b<6; ++b) S[a][b] = 0.5*(D[a][b] + D[b][a]);
    return tens4ds(S);
}

//-----------------------------------------------------------------------------
// get the tensor M such that dPhi = M : L, where L = dF*F^-1 (Eq. 3.27)
mat3d FEReactivePlasticReturnMap::YieldStressTangent(FEMaterialPoint& mp)
{
    // criteria that are not functions of the Cauchy stress (strain or strain energy
    // measures) provide M directly
    mat3d Md;
    if (m_pCrit->CriterionDeformationTangent(mp, Md)) return Md;

    // otherwise, dPhi = dPhi/ds : ds, with ds = c:D + L*s + s*L^T - tr(L)*s
    mat3ds s = m_pBase->Stress(mp);
    tens4ds c = m_pBase->Tangent(mp);
    mat3ds dPhi = m_pCrit->CriterionStressTangent(mp);
    return dPhi*s*2 - mat3dd((dPhi*s).trace()) + c.dot(dPhi);
}

//-----------------------------------------------------------------------------
// get the yield surface normal dPhi/dU (Eq. 3.26)
mat3ds FEReactivePlasticReturnMap::YieldSurfaceNormal(FEMaterialPoint& mp)
{
    FEElasticMaterialPoint& pe = *mp.ExtractData<FEElasticMaterialPoint>();
    mat3d M = YieldStressTangent(mp);
    mat3ds Ui = pe.RightStretchInverse();
    mat3d R = pe.m_F*Ui;
    mat3ds N = (R.transpose()*M*R*Ui).sym();
    return N;
}

//-----------------------------------------------------------------------------
// original formulation: Uv = xi*sym(Ue*(I - lam*Nhat)), Fv = R*Uv (Eqs. 3.20-3.22)
FEReactivePlasticReturnMap::Result FEReactivePlasticReturnMap::Original(FEMaterialPoint& pt, const mat3d& Fs, const mat3d& Fusi, double Ky)
{
    FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();

    // store safe copy of total deformation gradient
    mat3d Ftmp = pe.m_F;
    double Jtmp = pe.m_J;
    mat3d R = pe.m_F*pe.RightStretchInverse();

    // elastic predictor
    mat3d Fe = Fs*Fusi;
    pe.m_F = Fe; pe.m_J = Fe.det();
    mat3ds Ue = pe.RightStretch();
    double Kv = m_pCrit->DamageCriterion(pt);
    double phi = Kv - Ky;
    const double Kv0 = Kv;

    // find Fv
    bool conv = false;
    bool triedLroot = false;
    int maxit = 20;
    int iter = 0;
    double lam = 0;
    double tol = m_rtol*Ky;     // convergence tolerance on phi (same units as Ky)
    mat3d Fv = Fe;
    mat3ds Uv = Ue;
    mat3ds Nv = YieldSurfaceNormal(pt);
    double Nvmag = Nv.norm();
    mat3dd I(1);
    double beta = 1;
    mat3ds ImN = I;
    double phi0=0, phi1=0, phi2=0, lam0 = 0, lam1=0, lam2=0, a=0, b=0, c=0, d=0;
    bool mroot = false;
    double lroot = 0;
    double lbest = 0, phibest = phi;    // iterate closest to the yield surface
    // a vanishing (or nonfinite) normal provides no flow direction; return the elastic predictor
    const bool valid = (Nvmag > 0) && std::isfinite(Nvmag);
    // When plastic deformation is isochoric, beta enforces det(Fvsi) = 1, i.e.,
    // det(Uv) = det(Fs). Since Uv is the symmetric part of Ue*(I - lam*Nhat), which is
    // not symmetric when Ue and Nhat are not coaxial, beta is evaluated from det(S)
    // rather than from det(Ue)*det(I - lam*Nhat).
    const double Js = Fs.det();
    mat3ds S = Ue;
    // evaluate Fv for the current value of lam
    auto updateFv = [&]() {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        ImN = I - Nv*(lam/Nvmag);
        S = (Ue*ImN).sym();
        // a nonfinite lam or stretch is inadmissible (eigen2 returns without setting
        // the eigenvalues when its argument is not finite)
        bool finite = std::isfinite(lam);
        if (!std::isfinite(S.xx()) || !std::isfinite(S.yy()) || !std::isfinite(S.zz()) ||
            !std::isfinite(S.xy()) || !std::isfinite(S.yz()) || !std::isfinite(S.xz())) finite = false;
        // the stretch must remain positive definite (a positive determinant alone would
        // admit two negative eigenvalues); otherwise mark the iterate as inadmissible
        double l[3] = {nan, nan, nan};
        if (finite) S.eigen2(l);
        if (!finite || !(l[0] > 0) || !(l[1] > 0) || !(l[2] > 0)) beta = nan;
        else if (m_isochrc) beta = pow(Js/S.det(), 1./3.);
        else beta = 1;
        Uv = S*beta;
        Fv = R*Uv;
    };
    while (valid) {
        // an inadmissible iterate ends the search (the closest iterate is used below)
        if (!std::isfinite(beta)) break;
        // evaluate the actual yield function at the current Fv
        pe.m_F = Fv; pe.m_J = Fv.det();
        Kv = m_pCrit->DamageCriterion(pt);
        phi = Kv - Ky;    // phi = 0 => stay on yield surface
        if (fabs(phi) <= tol) { conv = true; break; }
        if (fabs(phi) < fabs(phibest)) { phibest = phi; lbest = lam; }
        if (iter > maxit) {
            // if a quadratic fit produced two roots of the same sign, try the larger one
            if (mroot && !triedLroot) {
                triedLroot = true;
                mroot = false;
                iter = 0;
                lam = lroot;
                updateFv();
                continue;
            }
            break;
        }
        int it = iter % 3;
        if (it == 0) {
            phi0 = phi;
            lam0 = lam;
        }
        else if (it == 1) {
            phi1 = phi;
            lam1 = lam;
        }
        else if (it == 2) {
            phi2 = phi;
            lam2 = lam;
        }
        // dUv/dlam = beta*(dS - S*tr(S^-1*dS)/3), with dS = dS/dlam = -sym(Ue*Nhat)
        // (the second term, from the variation of beta, only when isochoric)
        mat3ds dS = -(Ue*Nv).sym()/Nvmag;
        mat3ds dUvdlam = dS*beta;
        if (m_isochrc)
            dUvdlam -= S*((S.inverse()*dS).trace()*beta/3.);
        // a vanishing or nonfinite slope provides no Newton update; end the search
        // (the closest iterate is used below)
        double slope = Nv.dotdot(dUvdlam);
        if ((slope == 0) || !std::isfinite(slope)) break;
        double dlam = -phi/slope;
        if (!std::isfinite(dlam)) break;
        lam += dlam;
        // every third iteration, replace the Newton update with a quadratic fit
        // of phi(lam) through the last three samples (keep the Newton update if
        // the samples are not distinct)
        if (it == 2) {
            d = (lam0-lam1)*(lam0-lam2)*(lam1-lam2);
            if (d != 0) {
                a = (lam2*(phi1-phi0)+lam1*(phi0-phi2)+lam0*(phi2-phi1))/d;
                b = (pow(lam2,2)*(phi0-phi1)+pow(lam0,2)*(phi1-phi2)+pow(lam1,2)*(phi2-phi0))/d;
                c = (lam0*lam2*(lam2-lam0)*phi1+pow(lam1,2)*(lam2*phi0-lam0*phi2)+lam1*(phi2*pow(lam0,2)-phi0*pow(lam2,2)))/d;
                double disc = b*b - 4*a*c;
                if (disc >= 0) {
                    if (a != 0) {
                        // numerically stable evaluation of both roots
                        double q = -0.5*(b + copysign(sqrt(disc), b));
                        double r1 = q/a;
                        double r2 = (q != 0) ? c/q : r1;
                        if (r1*r2 < 0) lam = (r1 > r2) ? r1 : r2;
                        else {
                            mroot = true;
                            lam = (fabs(r1) < fabs(r2)) ? r1 : r2;
                            lroot = (fabs(r1) >= fabs(r2)) ? r1 : r2;
                        }
                    }
                    else if (b != 0) lam = -c/b;
                    else lam = 0;
                }
                else if (a != 0) {
                    // first try a least squares linear fit
                    double sx = lam0 + lam1 + lam2;
                    double sy = phi0 + phi1 + phi2;
                    double sx2 = pow(lam0,2) + pow(lam1,2) + pow(lam2,2);
                    double sxy = lam0*phi0 + lam1*phi1 + lam2*phi2;
                    double slope = (3*sxy - sx*sy)/(3*sx2 - pow(sx,2));
                    double intercept = (sy - slope*sx)/3;
                    lam = -intercept/slope;
                    // if that produces a negative root, use the minimum of the parabola
                    if (lam < 0) lam = -b/(2*a);
                }
                else
                    lam = (fabs(b) > 0) ? -c/b : 0;
            }
            // a degenerate fit ends the search (the closest iterate is used below)
            if (!std::isfinite(lam)) break;
        }
        updateFv();
        ++iter;
    }
    if (valid && !conv && (lam != lbest)) {
        // the yield surface may not be reachable along the fixed flow direction
        // (e.g., pressure-dependent yield criteria far from equilibrium), so fall
        // back to the iterate closest to the yield surface rather than the last one
        lam = lbest;
        updateFv();
        pe.m_F = Fv; pe.m_J = Fv.det();
        Kv = m_pCrit->DamageCriterion(pt);
        phi = Kv - Ky;
    }

    // restore the total deformation gradient
    pe.m_F = Ftmp; pe.m_J = Jtmp;

    Result r;
    r.Fvsi = valid ? Fs.inverse()*Fv : Fusi;
    r.Kv = Kv;
    r.phi = phi;
    r.conv = conv;
    Finalize(r, Fusi, Kv0, Ky);
    return r;
}

//-----------------------------------------------------------------------------
// Symmetric formulation based on (Fvs)^-1 = xi*(Fus)^-1*G (Eq. 3.18), with
// G = I - lam*Nhat symmetric (zero plastic spin). The yielded elastic deformation
// gradient Fv = xi*Fe*G is evaluated directly, without assuming that Fv shares
// the rotation of Fs, so no symmetrization is needed and Eq. 3.18 holds exactly.
FEReactivePlasticReturnMap::Result FEReactivePlasticReturnMap::Symmetric(FEMaterialPoint& pt, const mat3d& Fs, const mat3d& Fusi, double Ky, bool mandel)
{
    FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();

    // store safe copy of total deformation gradient
    mat3d Ftmp = pe.m_F; double Jtmp = pe.m_J;

    const mat3dd I(1);
    const double tol = m_rtol*Ky;
    const mat3d Fe = Fs*Fusi;     // elastic predictor

    mat3ds Nh; Nh.zero();
    mat3ds G0 = I;      // start of the current line search
    mat3ds G = I;
    double xi = 1;
    mat3d Fv = Fe;
    double Kv = 0;

    // evaluate G, xi, Fv and the yield function for a given lam
    auto evaluate = [&](double lam) {
        G = G0 - Nh*lam;
        // xi enforces det(Fvs) = 1 when plastic deformation is isochoric (Eq. 3.19)
        xi = m_isochrc ? pow((Fusi*G).det(), -1./3.) : 1.0;
        Fv = Fe*G*xi;
        pe.m_F = Fv; pe.m_J = Fv.det();
        Kv = m_pCrit->DamageCriterion(pt);
        return Kv - Ky;
    };

    double phi = evaluate(0);
    const double Kv0 = Kv;
    bool conv = (fabs(phi) <= tol);

    // Line searches along the flow direction Nh, G = G0 - lam*Nh. With mandel = true the
    // flow direction is the yield surface normal at the elastic predictor (single search).
    // Otherwise Nh = dPhi/dG is the steepest descent direction of phi with respect to G; if
    // phi = 0 cannot be reached along it, it is re-evaluated at the closest iterate and the
    // search is repeated, so that the return map converges (or reaches a minimum of phi)
    // within this call. Stopping after a single search would leave phi > 0 and continue to
    // produce plastic flow at every subsequent evaluation, even at fixed deformation.
    // The first search is the same as in a single-search return map, and G remains symmetric.
    const int maxpass = mandel ? 1 : 20;
    for (int pass = 0; (pass < maxpass) && !conv; ++pass)
    {
        // flow direction, evaluated at the current state
        if (mandel) {
            // classical associated flow: normal to the yield surface in Mandel stress space
            mat3ds dPhi = m_pCrit->CriterionStressTangent(pt);
            Nh = (Fv.inverse()*dPhi*Fv).sym();
        }
        else {
            // normal to the yield surface with respect to G, i.e., dPhi = Nh : dG
            // (for G = I this is sym(Fv^T*M*Fv^-T), since xi is a scalar)
            mat3d M = YieldStressTangent(pt);
            mat3ds Gi = G.inverse();
            Nh = (Fe.transpose()*M*Fe.transpose().inverse()*Gi).sym();
            // in subsequent searches, include the variation of xi with G, so that
            // Nh is the exact gradient on the isochoric manifold (Nh : G = 0)
            if (m_isochrc && (pass > 0)) Nh -= Gi*(M.trace()/3.);
        }
        double Nmag = Nh.norm();
        if (!(Nmag > 0) || !std::isfinite(Nmag)) break;
        Nh = Nh/Nmag;

        // G = G0 - lam*Nh must remain positive definite: lam < 1/emax, where emax is the
        // largest eigenvalue of G0^-1/2*Nh*G0^-1/2
        mat3ds Nr = Nh;
        if (pass > 0) {
            double d[3]; vec3d r[3];
            G0.eigen(d, r);
            mat3ds Gis; Gis.zero();
            for (int k=0; k<3; ++k) Gis += dyad(r[k])/sqrt(d[k]);
            Nr = (Gis*Nh*Gis).sym();
        }
        double ev[3] = {0, 0, 0};
        Nr.eigen2(ev);
        double emax = ev[0];
        if (ev[1] > emax) emax = ev[1];
        if (ev[2] > emax) emax = ev[2];

        // safeguarded Newton iterations on phi(lam) along the fixed flow direction,
        // bracketing the root in [lo, hi] and falling back to bisection
        double lam = 0;
        double phi0 = phi;
        double lo = 0;
        bool hasHi = (emax > 0);
        double hi = hasHi ? (1 - 1e-6)/emax : 0;
        double lbest = 0, phibest = phi;
        const int maxit = 50;
        for (int iter = 0; ; ++iter) {
            if (fabs(phi) <= tol) { conv = true; break; }
            if (iter >= maxit) break;

            // dphi/dlam = M : (dFv/dlam*Fv^-1), with
            // dFv/dlam*Fv^-1 = (dxi/dlam/xi)*I - Fe*Nh*G^-1*Fe^-1
            mat3d M = YieldStressTangent(pt);
            mat3ds Gi = G.inverse();
            double dxi = m_isochrc ? (Gi*Nh).trace()/3. : 0;
            mat3d L = mat3dd(dxi) - Fe*Nh*Gi*Fe.inverse();
            double slope = (M*L.transpose()).trace();

            // a vanishing or nonfinite slope (or residual) provides no usable update; end
            // the search before changing the bracket (the closest iterate is used below)
            if (!std::isfinite(phi) || !std::isfinite(slope) || (slope == 0)) break;

            // update the bracket
            if ((phi > 0) && (slope < 0)) lo = lam;
            else { hi = lam; hasHi = true; }   // root (if any) lies below lam

            // a Newton proposal outside the bracket (or overflowing) falls back to bisection
            double lnew = lam - phi/slope;
            if (!std::isfinite(lnew) || (lnew <= lo) || (hasHi && (lnew >= hi)) || (lnew == lam))
                lnew = hasHi ? 0.5*(lo + hi) : 2*lam + 1e-6;
            // end the search if it cannot advance (collapsed bracket)
            if (!std::isfinite(lnew) || (lnew == lam)) break;
            lam = lnew;
            phi = evaluate(lam);
            if (fabs(phi) < fabs(phibest)) { phibest = phi; lbest = lam; }
        }

        if (!conv && (lam != lbest)) {
            // the yield surface may not be reachable along this flow direction;
            // use the iterate closest to the yield surface
            lam = lbest;
            phi = evaluate(lam);
        }

        // start the next search from the current iterate; stop when the search
        // no longer reduces phi by more than the tolerance (minimum of phi reached)
        G0 = G;
        if (fabs(phi0) - fabs(phi) <= tol) break;
    }

    // restore the total deformation gradient
    pe.m_F = Ftmp; pe.m_J = Jtmp;

    Result r;
    r.Fvsi = Fusi*G*xi;
    r.Kv = Kv;
    r.phi = phi;
    r.conv = conv;
    Finalize(r, Fusi, Kv0, Ky);
    return r;
}

//-----------------------------------------------------------------------------
FEReactivePlasticReturnMap::Result FEReactivePlasticReturnMap::Substepped(FEMaterialPoint& pt, const mat3d& Fp, const mat3d& Fs, const mat3d& Fusi, double Ky, bool symmetric, bool mandel, int maxsub, double ovs)
{
    FEElasticMaterialPoint& pe = *pt.ExtractData<FEElasticMaterialPoint>();
    mat3d Ftmp = pe.m_F; double Jtmp = pe.m_J;
    const double tol = m_rtol*Ky;
    
    // yield measure at the elastic predictor Fs*Fu
    auto measure = [&](const mat3d& F, const mat3d& Fu) {
        mat3d Fe = F*Fu;
        pe.m_F = Fe; pe.m_J = Fe.det();
        double K = m_pCrit->DamageCriterion(pt);
        pe.m_F = Ftmp; pe.m_J = Jtmp;
        return K;
    };
    auto single = [&](const mat3d& F, const mat3d& Fu) {
        pe.m_F = F; pe.m_J = F.det();
        Result r = symmetric ? Symmetric(pt, F, Fu, Ky, mandel) : Original(pt, F, Fu, Ky);
        pe.m_F = Ftmp; pe.m_J = Jtmp;
        return r;
    };
    
    // number of substeps from the overshoot of the elastic predictor
    int n = 1;
    double ratio = 0;
    if (maxsub > 1) {
        double phi = measure(Fs, Fusi) - Ky;
        ratio = phi/(ovs*Ky);
        if (std::isfinite(ratio) && (ratio > 1)) n = (ratio >= maxsub) ? maxsub : (int)ceil(ratio);
    }
    if (n == 1) {
        Result r = single(Fs, Fusi);
        r.ovs = ratio*ovs;
        r.capped = (maxsub > 1) && (ratio > 1);
        return r;
    }
    
    mat3d Fu = Fusi;
    Result r;
    // a substep that fails to return to the yield surface is not masked by later
    // substeps: the result is flagged as not converged, with the largest remaining
    // yield function among the failed substeps
    bool failed = false;
    double phifail = 0;
    for (int k=1; k<=n; ++k) {
        mat3d Fk = (k == n) ? Fs : Fp + (Fs - Fp)*((double)k/n);
        double Kk = measure(Fk, Fu);
        if (Kk - Ky <= tol) {
            // elastic substep: the plastic deformation does not change
            r.Fvsi = Fu; r.Kv = Kk; r.phi = Kk - Ky; r.conv = true;
        }
        else {
            r = single(Fk, Fu);
            Fu = r.Fvsi;
            if (!r.conv) {
                // a nonfinite residual takes precedence over any finite one
                if (!std::isfinite(r.phi) || !std::isfinite(phifail)) phifail = std::numeric_limits<double>::infinity();
                else if (!failed || (fabs(r.phi) > fabs(phifail))) phifail = r.phi;
                failed = true;
            }
        }
    }
    if (failed) {
        r.conv = false;
        r.phi = phifail;
    }
    r.ovs = ratio*ovs/n;
    r.capped = (ratio > maxsub);
    // a plastic update was made if the result differs from the input
    r.moved = false;
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            if (r.Fvsi(i,j) != Fusi(i,j)) r.moved = true;
    return r;
}

//-----------------------------------------------------------------------------
// A nonfinite result (e.g., from a singular or indefinite I - lam*Nhat during the
// search) is replaced by the elastic predictor and flagged as not converged, so that
// the caller never receives NaN. moved = false when no plastic update was made.
void FEReactivePlasticReturnMap::Finalize(Result& r, const mat3d& Fusi, double Kv0, double Ky)
{
    bool finite = std::isfinite(r.Kv) && std::isfinite(r.phi);
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            if (!std::isfinite(r.Fvsi(i,j))) finite = false;
    if (!finite) {
        r.Fvsi = Fusi;
        r.Kv = Kv0;
        r.phi = Kv0 - Ky;
        r.conv = false;
    }
    r.moved = false;
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            if (r.Fvsi(i,j) != Fusi(i,j)) r.moved = true;
}
