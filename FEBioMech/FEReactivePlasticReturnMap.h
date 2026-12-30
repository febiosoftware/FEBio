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



#pragma once
#include <FECore/mat3d.h>
#include <FECore/tens4d.h>
#include <functional>
#include <cmath>
#include <limits>

class FEMaterialPoint;
class FEElasticMaterial;
class FEDamageCriterion;
class FEModel;

//-----------------------------------------------------------------------------
// Return mapping for a single bond family of the reactive plasticity materials
// (Zimmerman et al., J Mech Phys Solids 155:104534, 2021, Section 3.4).
// Given the total deformation gradient Fs, the inverse plastic deformation gradient
// (Fus)^-1 of the previous generation, and the yield threshold Ky, find (Fvs)^-1 such
// that the yield function phi = Kv - Ky vanishes. On entry the elastic material point
// must hold the total deformation gradient; it is restored on exit.
class FEReactivePlasticReturnMap
{
public:
    struct Result {
        mat3d   Fvsi;   // inverse of plastic deformation gradient of yielded bonds
        double  Kv;     // yield measure evaluated at the final elastic deformation
        double  phi;    // remaining yield function Kv - Ky
        bool    conv;   // true if |phi| <= rtol*Ky
        bool    moved;  // false if no plastic update was made (vanishing normal or
                        // nonfinite iterates); Fvsi then equals the input Fusi
        double  ovs = 0;    // overshoot of each substep's predictor, phi/Ky (Substepped only)
        bool    capped = false; // true if the number of substeps was limited by maxsub
    };

public:
    FEReactivePlasticReturnMap(FEElasticMaterial* pBase, FEDamageCriterion* pCrit, bool isochoric, double rtol);

    // original formulation: Uv = xi*sym(Ue*(I - lam*Nhat)), Fv = R*Uv, with R the rotation
    // of the total deformation gradient and Nhat = dPhi/dU at the elastic predictor
    Result Original(FEMaterialPoint& pt, const mat3d& Fs, const mat3d& Fusi, double Ky);

    // symmetric formulation: (Fvs)^-1 = xi*(Fus)^-1*G, G = I - lam*Nhat, Fv = xi*Fe*G,
    // without polar decomposition. If mandel is true, Nhat is normal to the yield surface
    // in Mandel stress space (classical associated flow); otherwise Nhat = dPhi/dG, which is
    // re-evaluated (G = G0 - lam*Nhat) until phi = 0 or phi stops decreasing.
    Result Symmetric(FEMaterialPoint& pt, const mat3d& Fs, const mat3d& Fusi, double Ky, bool mandel);

    // Return map with substepping: the increment of the total deformation gradient from
    // Fp (converged solution at the start of the time step) to Fs is divided into n equal
    // substeps, with n chosen so that the elastic predictor of each substep overshoots the
    // yield surface by about ovs*Ky at most (n <= maxsub). The return map of each substep
    // starts from the result of the previous one. With maxsub = 1 this is a single return.
    Result Substepped(FEMaterialPoint& pt, const mat3d& Fp, const mat3d& Fs, const mat3d& Fusi,
                      double Ky, bool symmetric, bool mandel, int maxsub, double ovs = 1.0);

    // get the tensor M such that dPhi = M : L, where L = dF*F^-1 (Eq. 3.27)
    mat3d YieldStressTangent(FEMaterialPoint& mp);

    // get the yield surface normal dPhi/dU (Eq. 3.26)
    mat3ds YieldSurfaceNormal(FEMaterialPoint& mp);

    // Spatial tangent c of a stress contribution whose Kirchhoff stress tau(F) is evaluated
    // by the supplied function (e.g. a yielding bond family, with the return map rerun at
    // each perturbed F), from central differences along the symmetric spatial perturbations
    // dF = h*E*F: J c:E = dtau - E*tau - tau*E. The result is symmetrized to a tens4ds.
    static tens4ds NumericalTangent(const mat3d& F, const std::function<mat3ds(const mat3d&)>& tau, double h = 1e-6);

private:
    FEElasticMaterial*  m_pBase;    // base elastic material
    FEDamageCriterion*  m_pCrit;    // yield criterion

    // reject a nonfinite result and record whether a plastic update was made
    static void Finalize(Result& r, const mat3d& Fusi, double Kv0, double Ky);
    bool                m_isochrc;  // flag for constraining plastic def grad to be isochoric
    double              m_rtol;     // relative tolerance on the yield function
};

//-----------------------------------------------------------------------------
// Scan the material points of the mesh that belong to material pmat (point data of
// type T, including points nested in mixtures) and report the number of bond families
// whose latest return map did not converge to within tol (|phi|/Ky > tol), and the
// largest |phi|/Ky among them, as well as the number of points whose return map reached
// the substep limit and the largest overshoot per substep among them. The latest evaluation is the one at the converged
// solution when this is called at the end of the nonlinear iterations.
#include <FECore/FEModel.h>
#include <FECore/FEMesh.h>
#include <FECore/FEDomain.h>
#include <FECore/FEElement.h>
#include <FECore/FEMaterialPoint.h>

template <class T> void ReturnMapFailures(FEMaterialPoint* mp, const void* pmat, double tol, int& count, double& phimax, int& ncap, double& ovsmax)
{
    if (mp == nullptr) return;
    T* pp = mp->ExtractData<T>();
    if (pp && (pp->m_pMat == pmat)) {
        for (double phif : pp->m_phif) {
            // a nonfinite residual is a failure (NaN > tol is false)
            if (!std::isfinite(phif)) { ++count; phimax = std::numeric_limits<double>::infinity(); }
            else if (phif > tol) { ++count; if (phif > phimax) phimax = phif; }
        }
        if (pp->m_ovs > 0) { ++ncap; if (pp->m_ovs > ovsmax) ovsmax = pp->m_ovs; }
    }
    for (int c=0; c<mp->Components(); ++c)
        ReturnMapFailures<T>(mp->GetPointData(c), pmat, tol, count, phimax, ncap, ovsmax);
}

template <class T> void ReturnMapFailures(FEModel* fem, const void* pmat, double tol, int& count, double& phimax, int& ncap, double& ovsmax)
{
    count = 0; phimax = 0; ncap = 0; ovsmax = 0;
    FEMesh& mesh = fem->GetMesh();
    for (int d=0; d<mesh.Domains(); ++d) {
        FEDomain& dom = mesh.Domain(d);
        if (!dom.IsActive()) continue;
        for (int i=0; i<dom.Elements(); ++i) {
            FEElement& el = dom.ElementRef(i);
            if (!el.isActive()) continue;
            for (int n=0; n<el.GaussPoints(); ++n)
                ReturnMapFailures<T>(el.GetMaterialPoint(n), pmat, tol, count, phimax, ncap, ovsmax);
        }
    }
}

