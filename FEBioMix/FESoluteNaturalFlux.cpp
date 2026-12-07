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
#include "FESoluteNaturalFlux.h"
#include "FEMultiphasic.h"
#include <FECore/FEModel.h>
#include <FECore/FEAnalysis.h>
#include <FECore/FESolidDomain.h>

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FESoluteNaturalFlux, FESurfaceLoad)
    ADD_PARAMETER(m_bshellb, "shell_bottom");
    ADD_PARAMETER(m_isol   , "solute_id")->setEnums("$(solutes)");
    ADD_PARAMETER(m_bup    , "update");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! constructor
FESoluteNaturalFlux::FESoluteNaturalFlux(FEModel* pfem) : FESurfaceLoad(pfem), m_dofC(pfem), m_dofU(pfem), m_dofP(pfem)
{
    m_bshellb = false;
    m_isol = -1;
    m_bup = false;
}
    
//-----------------------------------------------------------------------------
//! allocate storage
void FESoluteNaturalFlux::SetSurface(FESurface* ps)
{
    FESurfaceLoad::SetSurface(ps);
}

//-----------------------------------------------------------------------------
//! serialization
void FESoluteNaturalFlux::Serialize(DumpStream& ar)
{
    FESurfaceLoad::Serialize(ar);

    if (ar.IsShallow() == false)
    {
        ar & m_dofC & m_dofU & m_dofP;
    }
}

//-----------------------------------------------------------------------------
bool FESoluteNaturalFlux::Init()
{
    if (m_isol <= 0) return false;

    // set up the dof lists
    FEModel* fem = GetFEModel();
    m_dofC.Clear();
    m_dofU.Clear();
    m_dofP.Clear();
    if (m_bshellb == false)
    {
        m_dofC.AddDof(fem->GetDOFIndex("concentration", m_isol - 1));

        m_dofU.AddDof(fem->GetDOFIndex("x"));
        m_dofU.AddDof(fem->GetDOFIndex("y"));
        m_dofU.AddDof(fem->GetDOFIndex("z"));
        
        m_dofP.AddDof(fem->GetDOFIndex("p"));
    }
    else
    {
        m_dofC.AddDof(fem->GetDOFIndex("shell concentration", m_isol - 1));

        m_dofU.AddDof(fem->GetDOFIndex("sx"));
        m_dofU.AddDof(fem->GetDOFIndex("sy"));
        m_dofU.AddDof(fem->GetDOFIndex("sz"));

        m_dofP.AddDof(fem->GetDOFIndex("q"));
    }
    m_dof.AddDofs(m_dofU);
    m_dof.AddDofs(m_dofP);
    m_dof.AddDofs(m_dofC);
    return FESurfaceLoad::Init();
}

//-----------------------------------------------------------------------------
void FESoluteNaturalFlux::Update()
{
    if (m_bup) {
        for (int is=0; is<m_psurf->Elements(); ++is)
        {
            // get surface element
            FESurfaceElement& el = m_psurf->Element(is);
            // get underlying solid element
            FESolidElement* pe = dynamic_cast<FESolidElement*>(el.m_elem[0].pe);
            if (pe == nullptr) break;
            // get element data
            int neln = pe->Nodes();
            int nint = pe->GaussPoints();
            
            FEMaterial* pm = GetFEModel()->GetMaterial(pe->GetMatID());
            // get the local solute id
            FESoluteInterface* psi = dynamic_cast<FESoluteInterface*>(pm);
            if (psi == nullptr) break;
            int sid = psi->FindLocalSoluteID(m_isol);
            if (sid == -1) break;
            
            // identify nodes on the surface
            vector<bool> nsrf(neln,false);
            for (int j=0; j<neln; ++j) {
                for (int k=0; k < el.Nodes(); ++k) {
                    if (el.m_node[k] == pe->m_node[j]) nsrf[j] = true;
                }
            }
            
            // get average effective concentration of nodes not on surface
            double cavg = 0;
            int m = 0;
            for (int i=0; i<neln; ++i) {
                if (!nsrf[i]) {
                    int n = pe->m_node[i];
                    FENode& node = GetMesh().Node(n);
                    int dof = m_dofC[m_isol-1];
                    if (dof != -1) {
                        cavg += node.get(dof);
                        ++m;
                    }
                }
            }
            // assign this average value to surface nodes as initial guess
            if (m) {
                cavg /= m;
                for (int i=0; i<neln; ++i) {
                    if (nsrf[i]) {
                        int n = pe->m_node[i];
                        FENode& node = GetMesh().Node(n);
                        int dof = m_dofC[m_isol-1];
                        if (dof != -1) node.set(dof, cavg);
                    }
                }
            }
        }
    }
}

//-----------------------------------------------------------------------------
void FESoluteNaturalFlux::LoadVector(FEGlobalVector& R)
{
    double dt = CurrentTimeIncrement();

    // element force vector
    vector<double> fe;
    vector<int> lm;
    // jacobian matrix, inverse jacobian matrix and determinants
    double Ji[3][3], detJt;
    const double* Gr, *Gs, *Gt, *H;

    for (int is=0; is<m_psurf->Elements(); ++is)
    {
        // get surface element
        FESurfaceElement& el = m_psurf->Element(is);
        // get surface normal
        vec3d nu(0,0,0);
        for (int n=0; n<el.GaussPoints(); ++n) {
            FESurfaceMaterialPoint* pt = dynamic_cast<FESurfaceMaterialPoint*>(el.GetMaterialPoint(n));
            nu += pt->dxr ^ pt->dxs;
        }
        nu.unit();
        // get underlying solid element
        FESolidElement* pe = dynamic_cast<FESolidElement*>(el.m_elem[0].pe);
        if (pe == nullptr) break;
        // determine the solid domain to which this solid element belongs
        FESolidDomain* sdom = dynamic_cast<FESolidDomain*>(pe->GetMeshPartition());
        // get element data
        int nint = pe->GaussPoints();
        int neln = pe->Nodes();
        double* gw = pe->GaussWeights();
        
        FEMaterial* pm = GetFEModel()->GetMaterial(pe->GetMatID());
        // get the local solute id
        FESoluteInterface* psi = dynamic_cast<FESoluteInterface*>(pm);
        if (psi == nullptr) break;
        int sid = psi->FindLocalSoluteID(m_isol);
        if (sid == -1) break;
        
        // get the element force vector and initialize it to zero
        fe.assign(neln, 0);    // 1 concentration dof per node
        lm.resize(neln);
        // unpack lm and get nodal effective solute concentrations
        vector<double> ce(neln,0);
        for (int i=0; i<neln; ++i) {
            int n = pe->m_node[i];
            FENode& node = GetMesh().Node(n);
            vector<int>& id = node.m_ID;
            int dof = m_dofC[m_isol-1];
            if (dof != -1) {
                lm[i] = id[dof];
                ce[i] = node.get(dof);
            }
        }

        // for each integration point in the solid element
        for (int n=0; n<nint; ++n) {
            FEMaterialPoint& pt = *pe->GetMaterialPoint(n);
            FEBiphasicMaterialPoint& pb = *(pt.ExtractData<FEBiphasicMaterialPoint>());
            FESolutesMaterialPoint& ps = *(pt.ExtractData<FESolutesMaterialPoint>());

            // calculate the jacobian
            detJt = sdom->invjact(*pe, Ji, n);
            detJt *= gw[n]*dt;
            // get shape functions and their derivatives
            H = pe->H(n);
            Gr = pe->Gr(n);
            Gs = pe->Gs(n);
            Gt = pe->Gt(n);
            
            // get contravariant basis vectors
            vec3d gcntv[3];
            sdom->ContraBaseVectors(*pe, n, gcntv);
            
            // evaluate gradient of shape function and gradient of effective concentration
            // (using ps.m_gradc[n] doesn't work, because it doesn't get updated until convergence)
            vector<vec3d> gradN(neln);
            vec3d gradc(0,0,0);
            for (int i=0; i<neln; ++i) {
                gradN[i] = gcntv[0]*Gr[i] + gcntv[1]*Gs[i] + gcntv[2]*Gt[i];
                gradc += gradN[i]*ce[i];
            }

            for (int i=0; i<neln; ++i)
                fe[i] -= H[i]*(gradc*nu)*detJt;
        }
        
        R.Assemble(pe->m_node, lm, fe);
    }

    // Now do the surface implementation, the normal way
    FESoluteNaturalFlux* flux = this;
    m_psurf->LoadVector(R, m_dofC, false, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, std::vector<double>& fa) {

        // get surface element
        FESurfaceElement& el = *mp.SurfaceElement();
        // get underlying solid element
        FEElement* pe = el.m_elem[0].pe;
        FEMaterial* pm = GetFEModel()->GetMaterial(pe->GetMatID());
        // get the local solute id
        FESoluteInterface* psi = dynamic_cast<FESoluteInterface*>(pm);
        if (psi == nullptr) {
            fa[0] = 0;
            return;
        }
        int sid = psi->FindLocalSoluteID(flux->m_isol);
        
        // get element-averaged fluid flux and actual solute concentration
        vec3d w(0,0,0);
        double c = 0;
        int nint = pe->GaussPoints();
        for (int n=0; n<nint; ++n) {
            FEMaterialPoint& pt = *pe->GetMaterialPoint(n);
            FEBiphasicMaterialPoint& pb = *(pt.ExtractData<FEBiphasicMaterialPoint>());
            FESolutesMaterialPoint& ps = *(pt.ExtractData<FESolutesMaterialPoint>());
            w += pb.m_w;
            c += ps.m_ca[sid];
        }
        w /= nint;
        c /= nint;

        // evaluate desired natural solute flux
        vec3d dxt = mp.dxr ^ mp.dxs;
        double jn = c*(w*dxt);
        if (flux->m_bshellb) jn = -jn;

        // molar flow rate
        double f = jn* dt;

        double H_i = dof_a.shape;
        fa[0] = H_i * f;
    });
}

//-----------------------------------------------------------------------------
void FESoluteNaturalFlux::StiffnessMatrix(FELinearSystem& LS)
{
    // time increment
    double dt = CurrentTimeIncrement();

    int ndpn = 4;   // 3 displacement dofs + 1 concentration dof
    // element stiffness matrix
    vector<int> lm;
    // jacobian matrix, inverse jacobian matrix and determinants
    double Ji[3][3], detJt;
    const double* Gr, *Gs, *Gt, *H;
    
    for (int is=0; is<m_psurf->Elements(); ++is)
    {
        // get surface element
        FESurfaceElement& el = m_psurf->Element(is);
        // get surface normal
        vec3d nu(0,0,0);
        for (int n=0; n<el.GaussPoints(); ++n) {
            FESurfaceMaterialPoint* pt = dynamic_cast<FESurfaceMaterialPoint*>(el.GetMaterialPoint(n));
            nu += pt->dxr ^ pt->dxs;
        }
        nu.unit();
        // get underlying solid element
        FESolidElement* pe = dynamic_cast<FESolidElement*>(el.m_elem[0].pe);
        if (pe == nullptr) break;
        // determine the solid domain to which this solid element belongs
        FESolidDomain* sdom = dynamic_cast<FESolidDomain*>(pe->GetMeshPartition());
        // get element data
        int nint = pe->GaussPoints();
        int neln = pe->Nodes();
        double* gw = pe->GaussWeights();
        int ndof = neln*ndpn;
        FEElementMatrix ke(*pe);
        ke.resize(ndof, ndof);

        FEMaterial* pm = GetFEModel()->GetMaterial(pe->GetMatID());
        // get the local solute id
        FESoluteInterface* psi = dynamic_cast<FESoluteInterface*>(pm);
        if (psi == nullptr) break;
        int sid = psi->FindLocalSoluteID(m_isol);
        if (sid == -1) break;
        
        // initialize stiffness matrix it to zero
        ke.zero();
        lm.resize(ndof);
        // unpack lm and get nodal effective solute concentrations
        vector<double> ce(neln,0);
        for (int i=0; i<neln; ++i) {
            int n = pe->m_node[i];
            FENode& node = GetMesh().Node(n);
            vector<int>& id = node.m_ID;
            lm[ndpn*i  ] = id[m_dofU[0]];
            lm[ndpn*i+1] = id[m_dofU[1]];
            lm[ndpn*i+2] = id[m_dofU[2]];
            int dof = m_dofC[m_isol-1];
            if (dof != -1) {
                lm[ndpn*i+3] = id[dof];
                ce[i] = node.get(dof);
            }
        }
        ke.SetIndices(lm);
        
        // for each integration point in the solid element
        for (int n=0; n<nint; ++n) {
            FEMaterialPoint& pt = *pe->GetMaterialPoint(n);
            FEBiphasicMaterialPoint& pb = *(pt.ExtractData<FEBiphasicMaterialPoint>());
            FESolutesMaterialPoint& ps = *(pt.ExtractData<FESolutesMaterialPoint>());
            
            // calculate the jacobian
            detJt = sdom->invjact(*pe, Ji, n);
            detJt *= gw[n]*dt;
            // get shape functions and their derivatives
            H = pe->H(n);
            Gr = pe->Gr(n);
            Gs = pe->Gs(n);
            Gt = pe->Gt(n);
            
            // get contravariant basis vectors
            vec3d gcntv[3];
            sdom->ContraBaseVectors(*pe, n, gcntv);
            
            // evaluate gradient of shape function and gradient of effective concentration
            // don't use ps.m_gradc[n] as it doesn't get updated until next convergence
            vector<vec3d> gradN(neln);
            vec3d gradc(0,0,0);
            for (int i=0; i<neln; ++i) {
                gradN[i] = gcntv[0]*Gr[i] + gcntv[1]*Gs[i] + gcntv[2]*Gt[i];
                gradc += gradN[i]*ce[i];
            }
            for (int i=0, in = 0; i<neln; ++i, in += ndpn) {
                for (int j=0, jn = 0; j<neln; ++j, jn += ndpn) {
                    vec3d kcu = (gradN[j]*(nu*gradc) - gradc*(gradN[j]*nu))*H[i];
                    double kcc = H[i]*(gradN[j]*nu);
                    
                    ke[in+3][jn  ] += kcu.x*detJt;
                    ke[in+3][jn+1] += kcu.y*detJt;
                    ke[in+3][jn+2] += kcu.z*detJt;
                    ke[in+3][jn+3] += kcc*detJt;
                }
            }
        }
        
        // ---------------------------------------------------------------------------
        // Convective outflow term of the surface load (see the surface implementation of
        // LoadVector): R_a = s dt cbar (wbar . S_a), where cbar and wbar are the averages over the
        // integration points of the underlying element of the actual concentration and of the fluid
        // flux, and S_a = sum_n w_n H_a(n) dxt(n) is the surface integral of the shape function a
        // times the (area-weighted) normal. The stiffness (K = -dR/dx) therefore needs
        //   K_cc(a,j) = -s dt (wbar . S_a) d(cbar)/d(c_j)
        //   K_cp(a,j) = -s dt cbar (d(wbar)/d(p_j) . S_a)
        // The derivative of the actual concentration uses the local ratio of actual to effective
        // concentration (the solubility), and that of the fluid flux uses w = -ke grad(p) (the
        // dependence of w on grad(c) and of ke on c is neglected).
        {
            const double sgn = (m_bshellb ? -1.0 : 1.0);
            const int order = m_dofC.InterpolationOrder(0);
            vec3d re[FEElement::MAX_NODES];
            m_psurf->GetNodalCoordinates(el, re);
            const int nes = el.ShapeFunctions(order);
            const int ngs = el.GaussPoints();
            double* gws = el.GaussWeights();
            vector<vec3d> S(nes, vec3d(0,0,0));
            for (int n=0; n<ngs; ++n) {
                vec3d dxt = el.eval_deriv1(re, n) ^ el.eval_deriv2(re, n);
                double* Hs = el.H(order, n);
                for (int a=0; a<nes; ++a) S[a] += dxt*(Hs[a]*gws[n]);
            }
            // local index (in the solid element) of the surface nodes
            vector<int> loc(nes, -1);
            for (int a=0; a<nes; ++a)
                for (int j=0; j<neln; ++j) if (el.m_node[a] == pe->m_node[j]) loc[a] = j;

            // solubility (ratio of actual to effective concentration) at the integration points
            vector<double> kapn(nint, -1.0);
            double kapsum = 0; int nkap = 0;
            for (int n=0; n<nint; ++n) {
                FESolutesMaterialPoint& ps = *(pe->GetMaterialPoint(n)->ExtractData<FESolutesMaterialPoint>());
                if (fabs(ps.m_c[sid]) > 1e-12) { kapn[n] = ps.m_ca[sid]/ps.m_c[sid]; kapsum += kapn[n]; ++nkap; }
            }
            const double kapavg = (nkap > 0 ? kapsum/nkap : 1.0);

            FEMultiphasic* pmp = dynamic_cast<FEMultiphasic*>(pm);
            vec3d wb(0,0,0);
            double cb = 0;
            vector<double> dcdc(neln, 0.0);
            vector<vec3d> dwdp(neln, vec3d(0,0,0));
            for (int n=0; n<nint; ++n) {
                FEMaterialPoint& pt = *pe->GetMaterialPoint(n);
                FEBiphasicMaterialPoint& pb = *(pt.ExtractData<FEBiphasicMaterialPoint>());
                FESolutesMaterialPoint& ps = *(pt.ExtractData<FESolutesMaterialPoint>());
                wb += pb.m_w;
                cb += ps.m_ca[sid];
                const double kap = (kapn[n] >= 0.0 ? kapn[n] : kapavg);
                const double* Hn = pe->H(n);
                const double* Gr = pe->Gr(n);
                const double* Gs = pe->Gs(n);
                const double* Gt = pe->Gt(n);
                vec3d gcntv[3];
                sdom->ContraBaseVectors(*pe, n, gcntv);
                mat3ds kk;
                if (pmp) kk = pmp->EffectivePermeability(pt);
                for (int j=0; j<neln; ++j) {
                    dcdc[j] += kap*Hn[j]/nint;
                    if (pmp) {
                        vec3d gN = gcntv[0]*Gr[j] + gcntv[1]*Gs[j] + gcntv[2]*Gt[j];
                        dwdp[j] -= (kk*gN)/nint;
                    }
                }
            }
            wb /= nint;
            cb /= nint;

            // concentration-concentration block (added to the element matrix ke)
            for (int a=0; a<nes; ++a) {
                if (loc[a] < 0) continue;
                const double wS = wb*S[a];
                for (int j=0; j<neln; ++j)
                    ke[ndpn*loc[a]+3][ndpn*j+3] -= sgn*dt*wS*dcdc[j];
            }

            // concentration-pressure block
            if (pmp) {
                vector<int> lmc(neln, -1), lmp(neln, -1);
                for (int i=0; i<neln; ++i) {
                    FENode& node = GetMesh().Node(pe->m_node[i]);
                    lmc[i] = lm[ndpn*i+3];
                    lmp[i] = node.m_ID[m_dofP[0]];
                }
                FEElementMatrix kp(*pe);
                kp.resize(neln, neln);
                kp.zero();
                kp.SetIndices(lmc, lmp);
                for (int a=0; a<nes; ++a) {
                    if (loc[a] < 0) continue;
                    for (int j=0; j<neln; ++j)
                        kp[loc[a]][j] -= sgn*dt*cb*(dwdp[j]*S[a]);
                }
                LS.Assemble(kp);
            }
        }

        LS.Assemble(ke);
    }

    // Now do the surface implementation, the normal way
    // evaluate the stiffness contribution
    FESoluteNaturalFlux* flux = this;
    m_psurf->LoadStiffness(LS, m_dofC, m_dofU, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, const FESurfaceDofShape& dof_b, matrix& Kab) {

        // get surface element
        FESurfaceElement& el = *mp.SurfaceElement();
        // get underlying solid element
        FEElement* pe = el.m_elem[0].pe;
        FEMaterial* pm = GetFEModel()->GetMaterial(pe->GetMatID());
        // get the local solute id
        FESoluteInterface* psi = dynamic_cast<FESoluteInterface*>(pm);
        if (psi == nullptr) return;
        int sid = psi->FindLocalSoluteID(flux->m_isol);
        
        // get element-averaged fluid flux and actual solute concentration
        vec3d w(0,0,0);
        double c = 0;
        int nint = pe->GaussPoints();
        for (int n=0; n<nint; ++n) {
            FEMaterialPoint& pt = *pe->GetMaterialPoint(n);
            FEBiphasicMaterialPoint& pb = *(pt.ExtractData<FEBiphasicMaterialPoint>());
            FESolutesMaterialPoint& ps = *(pt.ExtractData<FESolutesMaterialPoint>());
            w += pb.m_w;
            c += ps.m_ca[sid];
        }
        w /= nint;
        c /= nint;
        
        // shape functions and derivatives
        double H_i  = dof_a.shape;
        double Gr_j = dof_b.shape_deriv_r;
        double Gs_j = dof_b.shape_deriv_s;

        // calculate surface normal
        vec3d dxt = mp.dxr ^ mp.dxs;
        vec3d nu = dxt.normalized();
        double jn = c*(w*nu);
        if (flux->m_bshellb) jn = -jn;

        // calculate stiffness component
        vec3d t1 = nu*jn;
        vec3d t2 = mp.dxs*Gr_j - mp.dxr*Gs_j;
        vec3d kab = (t1 ^ t2)*(H_i)*dt;

        Kab[0][0] = kab.x;
        Kab[0][1] = kab.y;
        Kab[0][2] = kab.z;
    });
}
