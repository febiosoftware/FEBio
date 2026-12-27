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
#include "FEFluidNormalVelocity.h"
#include "FECore/FEElemElemList.h"
#include "FECore/FEGlobalMatrix.h"
#include "FECore/FEGlobalVector.h"
#include "FECore/log.h"
#include "FECore/LinearSolver.h"
#include "FEBioFluid.h"
#include "FEFluid.h"
#include "FEFluidSolutes.h"
#include <FECore/FEModel.h>
#include <FECore/FEParabolicMap.h>
#include <FECore/FEFacetSet.h>
#include <FECore/FEMesh.h>

//=============================================================================
BEGIN_FECORE_CLASS(FEFluidNormalVelocity, FESurfaceLoad)
	ADD_PARAMETER(m_velocity, "velocity"                  )->setUnits(UNIT_VELOCITY);
    ADD_PARAMETER(m_bpv     , "prescribe_nodal_velocities");
    ADD_PARAMETER(m_bpar    , "parabolic");
    ADD_PARAMETER(m_profile , "profile")->setEnums("parabolic\0smooth plug\0")->setLongName("velocity profile");
    ADD_PARAMETER(m_blfrac  , FE_RANGE_GREATER(0.0), "boundary_layer")->setLongName("smooth plug boundary layer (fraction of half-width)");
    ADD_PARAMETER(m_brim    , "prescribe_rim_pressure"    );
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! constructor
FEFluidNormalVelocity::FEFluidNormalVelocity(FEModel* pfem) : FESurfaceLoad(pfem), m_dofW(pfem), m_dofEF(pfem)
{
    m_velocity = 0.0;
    m_bpv = true;
    m_bpar = false;
    m_profile = 0;
    m_blfrac = 0.1;
    m_brim = false;
    m_dofT = -1;
    m_dofC = -1;
    m_Rgas = 0;
    m_Tabs = 0;
    m_tlast = -1e300;

    // TODO: Can this be done in Init, since  there is no error checking
    if (pfem)
    {
        m_dofW.AddVariable(FEBioFluid::GetVariableName(FEBioFluid::RELATIVE_FLUID_VELOCITY));
        m_dofEF.AddVariable(FEBioFluid::GetVariableName(FEBioFluid::FLUID_DILATATION));
    }
}

//-----------------------------------------------------------------------------
double FEFluidNormalVelocity::NormalVelocity(FESurfaceMaterialPoint& mp)
{
    FESurfaceElement& el = *mp.SurfaceElement();
    double vn = 0;
    double* N = mp.m_shape;
    if (N == nullptr) return 0;
    int neln = el.Nodes();
    for (int i = 0; i < neln; ++i)
    {
        vn += N[i] * m_VN[el.m_lnode[i]];
    }
    return vn;
}

//-----------------------------------------------------------------------------
//! Calculate the residual for the prescribed normal velocity
void FEFluidNormalVelocity::LoadVector(FEGlobalVector& R)
{
    const FETimeInfo& tp = GetTimeInfo();

	m_psurf->LoadVector(R, m_dofEF, false, [=](FESurfaceMaterialPoint& mp, const FESurfaceDofShape& dof_a, vector<double>& fa) {

		FESurfaceElement& el = *mp.SurfaceElement();

		// nodal coordinates
		vec3d rt[FEElement::MAX_NODES];
		m_psurf->GetNodalCoordinates(el, tp.alphaf, rt);

		// calculate the tangent vectors
		vec3d dxr = el.eval_deriv1(rt, mp.m_index);
		vec3d dxs = el.eval_deriv2(rt, mp.m_index);

		// normal velocity
		double vn = NormalVelocity(mp);
		double da = (dxr ^ dxs).norm();

		double H = dof_a.shape;
		fa[0] = H * vn * da;
	});
}

//-----------------------------------------------------------------------------
double FEFluidNormalVelocity::ScalarLoad(FESurfaceMaterialPoint& mp)
{
    return m_velocity(mp);
}

//-----------------------------------------------------------------------------
//! initialize
bool FEFluidNormalVelocity::Init()
{
    if (FESurfaceLoad::Init() == false) return false;
    
    m_dof.Clear();
    m_dof.AddDofs(m_dofW);
    m_dof.AddDofs(m_dofEF);

    // Degrees of freedom and constants needed to evaluate the actual fluid pressure
    // for the rim pressure, when present in the model (thermofluids, fluid-solutes,
    // multiphasic-FSI). These are -1 (or zero) when absent.
    FEModel* fem = GetFEModel();
    m_dofT = fem->GetDOFIndex("temperature", 0);
    m_dofC = fem->GetDOFIndex("concentration", 0);
    m_Rgas = fem->GetGlobalConstant("R");
    m_Tabs = fem->GetGlobalConstant("T");

    return true;
}

//-----------------------------------------------------------------------------
//! Activate the degrees of freedom for this BC
void FEFluidNormalVelocity::Activate()
{
	FESurface& surface = GetSurface();

    // This is needed to reproduce the same behavior as feb3. 
    FESurfaceMap VC(FE_DOUBLE); 
    VC.Create(surface.GetFacetSet(), 1.0);

	// evaluate surface normals
	vector<vec3d> sn(surface.Elements(), vec3d(0, 0, 0));
	m_nu.resize(surface.Nodes(), vec3d(0, 0, 0));
    m_VN.resize(surface.Nodes(), 0.0);
    vector<int> nf(surface.Nodes(), 0);
	vec3d r0[FEElement::MAX_NODES];
	for (int iel = 0; iel< surface.Elements(); ++iel)
	{
		FESurfaceElement& el = surface.Element(iel);

		// nr integration points
		int nint = el.GaussPoints();

		// nr of element nodes
		int neln = el.Nodes();

		// nodal coordinates
		for (int i = 0; i<neln; ++i) {
			r0[i] = surface.Node(el.m_lnode[i]).m_r0;
            m_VN[el.m_lnode[i]] += VC.value<double>(iel, i);
            ++nf[el.m_lnode[i]];
		}

		double* Nr, *Ns;

		vec3d dxr, dxs;

		// repeat over integration points
		for (int n = 0; n<nint; ++n)
		{
			Nr = el.Gr(n);
			Ns = el.Gs(n);

			// calculate the tangent vectors at integration point
			dxr = dxs = vec3d(0, 0, 0);
			for (int i = 0; i<neln; ++i)
			{
				dxr += r0[i] * Nr[i];
				dxs += r0[i] * Ns[i];
			}

			sn[iel] = dxr ^ dxs;
			sn[iel].unit();
		}

		// evaluate nodal normals by averaging surface normals
		for (int i = 0; i<neln; ++i)
			m_nu[el.m_lnode[i]] += sn[iel];
	}

	for (int i = 0; i< surface.Nodes(); ++i) {
		m_nu[i].unit();
        m_VN[i] /= nf[i];
    }

    // Set up data structure for setting rim pressure
    if (m_brim) {
        // find rim nodes (rim)
        FEElemElemList EEL;
        EEL.Create(&surface);
        
        vector<bool> boundary(surface.Nodes(), false);
        for (int i=0; i< surface.Elements(); ++i) {
            FESurfaceElement& el = surface.Element(i);
            for (int j=0; j<el.facet_edges(); ++j) {
                FEElement* nel = EEL.Neighbor(i, j);
                if (nel == nullptr) {
                    int en[3] = {-1,-1,-1};
                    el.facet_edge(j, en);
                    boundary[en[0]] = true;
                    boundary[en[1]] = true;
                    if (en[2] > -1) boundary[en[2]] = true;
                }
            }
        }
        
        // store boundary nodes for which the velocity DOFs are fixed
        // which defines the rim on which the dilatation needs to be prescribed
        m_rim.reserve(surface.Nodes());
        for (int i=0; i<surface.Nodes(); ++i)
            if (boundary[i]) {
                FENode& node = surface.Node(i);
                if ((node.get_bc(m_dofW[0]) == DOF_FIXED) &&
                    (node.get_bc(m_dofW[1]) == DOF_FIXED) &&
                    (node.get_bc(m_dofW[2]) == DOF_FIXED))
                    m_rim.push_back(i);
            }
        
        if (m_rim.size() == surface.Nodes())
        {
            feLogError("Unable to set rim pressure\n");
        }
    }
    
    // Set parabolic velocity profile if requested.
    // Note that this may override any maps assigned to velocity
    if (m_bpar)
    {
        if (SetParabolicVelocity() == false)
        {
            feLogError(m_profile == 1 ? "Unable to set smooth plug velocity\n" : "Unable to set parabolic velocity\n");
        }
    }

    if (m_bpv) {
        for (int i = 0; i < surface.Nodes(); ++i)
        {
            FENode& node = surface.Node(i);
            // mark node as having prescribed DOF
            if (node.get_bc(m_dofW[0]) != DOF_FIXED) node.set_bc(m_dofW[0], DOF_PRESCRIBED);
            if (node.get_bc(m_dofW[1]) != DOF_FIXED) node.set_bc(m_dofW[1], DOF_PRESCRIBED);
            if (node.get_bc(m_dofW[2]) != DOF_FIXED) node.set_bc(m_dofW[2], DOF_PRESCRIBED);
        }
    }
    
    if (m_brim) {
        for (int i=0; i<m_rim.size(); ++i) {
            FENode& node = surface.Node(m_rim[i]);
            // mark node as having prescribed DOF
            if (node.get_bc(m_dofEF[0]) != DOF_FIXED) node.set_bc(m_dofEF[0], DOF_PRESCRIBED);
        }
    }
    
    FESurfaceLoad::Activate();
}

//-----------------------------------------------------------------------------
//! Evaluate and prescribe the velocities
void FEFluidNormalVelocity::Update()
{
    // prescribe this velocity at the nodes
    FESurface* ps = &GetSurface();

    // The velocity map is read in as surface data with MULT format. 
    // However, we need to have (unique) values at the nodes
    // so we need to convert this to nodal data. 
    int N = ps->Nodes();
    m_VN.assign(N, 0.0);
    vector<int> tag(N, 0);
    for (int i = 0; i < ps->Elements(); ++i)
    {
        FESurfaceElement& el = ps->Element(i);
        for (int j = 0; j < el.Nodes(); ++j)
        {
            FEMaterialPoint mp;
            mp.m_elem = &el;
            mp.m_index = j + 0x10000;

            double vnj = m_velocity(mp);

            m_VN[el.m_lnode[j]] += vnj;
            tag[el.m_lnode[j]]++;
        }
    }
    for (int i = 0; i < N; ++i)
    {
        if (tag[i] != 0) m_VN[i] /= (double)tag[i];
    }
  
    if (m_bpv) {

        for (int i=0; i<ps->Nodes(); ++i)
        {
            // evaluate the velocity
            vec3d v = m_nu[i]*m_VN[i];
            FENode& node = ps->Node(i);
            if (node.get_bc(m_dofW[0]) == DOF_PRESCRIBED) node.set(m_dofW[0], v.x);
            if (node.get_bc(m_dofW[1]) == DOF_PRESCRIBED) node.set(m_dofW[1], v.y);
            if (node.get_bc(m_dofW[2]) == DOF_PRESCRIBED) node.set(m_dofW[2], v.z);
        }
    }
    
    if (m_brim) {
        // The rim dilatations depend on the pressure over the rest of the surface, a
        // dependence that the stiffness matrix of a prescribed dof cannot carry. They are
        // therefore evaluated once per time step, from the state at the start of the step
        // (the first update of the step), and held fixed during the step, which keeps the
        // Newton iterations consistent.
        const FETimeInfo& tp = GetTimeInfo();
        if (tp.currentTime != m_tlast) {
            SetRimPressure();
            m_tlast = tp.currentTime;
        }
        for (int i=0; i<(int)m_efrim.size(); ++i) {
            FENode& node = ps->Node(m_rim[i]);
            if (node.get_bc(m_dofEF[0]) == DOF_PRESCRIBED) node.set(m_dofEF[0], m_efrim[i]);
        }
    }
    
    ForceMeshUpdate();
}

//-----------------------------------------------------------------------------
//! Evaluate normal velocities by solving Poiseuille flow across the surface
bool FEFluidNormalVelocity::SetParabolicVelocity()
{
	FEFacetSet* surf = GetSurface().GetFacetSet(); assert(surf);
	if (surf == nullptr) return false;

	FEParabolicMap gen(GetFEModel());
	gen.SetFacetSet(surf);

	// only consider fluid dofs
	gen.SetDOFConstraint(m_dofW);

	// smooth plug profile
	if (m_profile == 1) gen.SetSmoothPlug(m_blfrac);

	FEDataMap* map = gen.Generate();
	if (map == nullptr)
	{
		assert(false);
		return false;
	}
	GetMesh().AddDataMap(map);

    FEMappedValue* val = fecore_alloc(FEMappedValue, GetFEModel());
    val->setDataMap(map);

    if (m_velocity.isConst() == false) return false;
    double vn = m_velocity.constValue();
    val->setScaleFactor(vn);

    m_velocity.setValuator(val);

    return true;
}

//-----------------------------------------------------------------------------
//! Material data of the element underlying a surface facet, needed to relate
//! the actual fluid pressure to the nodal fluid dilatation (and nodal temperature
//! and effective solute concentrations, when present).
struct FEFluidNormalVelocity::FacetPressureData
{
    FEFluidMaterial*    pfl = nullptr;  //!< fluid (or thermofluid) material
    bool                bthermo = false;//!< pressure depends on temperature
    FESoluteInterface*  psi = nullptr;  //!< solutes (when osmosis contributes to the actual pressure)
    double              osc = 0;        //!< element-averaged osmotic coefficient
    std::vector<double> kappa;          //!< element-averaged partition coefficients
};

//-----------------------------------------------------------------------------
bool FEFluidNormalVelocity::GetFacetPressureData(FESurfaceElement& el, FacetPressureData& fd)
{
    FEElement* pe = el.m_elem[0].pe;
    if (pe == nullptr) return false;
    FEMaterial* pm = GetFEModel()->GetMaterial(pe->GetMatID());
    if (pm == nullptr) return false;

    fd.pfl = pm->ExtractProperty<FEFluidMaterial>();
    if (fd.pfl == nullptr) return false;

    // An isothermal fluid (FEFluid) has a barotropic pressure p(ef). Other fluid
    // materials (thermofluids) have a pressure p(ef,T) that depends on the nodal temperature.
    fd.bthermo = (m_dofT >= 0) && (dynamic_cast<FEFluid*>(fd.pfl) == nullptr);

    // With solutes, the actual pressure is p = p~(ef) + R*T*osc*sum(kappa_k*c~_k), where p~ is
    // the effective pressure. For a fluid-solutes material in which osmosis is not included
    // ("include osmosis" = false), the momentum balance is driven by p~ only, so the
    // rim pressure is applied to p~ (consistent with FEFluidSolutesPressureBC).
    fd.psi = nullptr;
    fd.kappa.clear();
    fd.osc = 0;
    FESoluteInterface* psi = pm->ExtractProperty<FESoluteInterface>();
    FEFluidSolutes* pfs = dynamic_cast<FEFluidSolutes*>(pm);
    bool bosmotic = (pfs == nullptr) || pfs->m_diffMtmSupp;
    if (psi && bosmotic && (m_dofC >= 0) && (psi->Solutes() > 0) && psi->GetOsmoticCoefficient())
    {
        fd.psi = psi;
        const int nsol = psi->Solutes();
        fd.kappa.assign(nsol, 0.0);
        const int nint = pe->GaussPoints();
        // average osmotic coefficient and partition coefficients in the underlying element
        for (int j=0; j<nint; ++j) {
            FEMaterialPoint* pt = pe->GetMaterialPoint(j);
            fd.osc += psi->GetOsmoticCoefficient()->OsmoticCoefficient(*pt);
            for (int k=0; k<nsol; ++k)
                fd.kappa[k] += psi->GetPartitionCoefficient(*pt, k);
        }
        fd.osc /= nint;
        for (int k=0; k<nsol; ++k) fd.kappa[k] /= nint;
    }
    return true;
}

//-----------------------------------------------------------------------------
//! osmotic contribution R*T*osc*sum(kappa_k*c~_k) to the actual pressure at node j of facet el
static double NodalOsmoticPressure(FESurface& surf, FESurfaceElement& el, int j, FESoluteInterface* psi,
                                   double osc, const std::vector<double>& kappa, int dofC, double RT)
{
    if (psi == nullptr) return 0;
    FENode& node = surf.Node(el.m_lnode[j]);
    double osm = 0;
    for (int k=0; k<(int)kappa.size(); ++k)
        osm += node.get(dofC + psi->GetSolute(k)->GetSoluteID() - 1)*kappa[k];
    return RT*osc*osm;
}

//-----------------------------------------------------------------------------
double FEFluidNormalVelocity::NodalActualPressure(FESurfaceElement& el, int j, const FacetPressureData& fd)
{
    FESurface& surf = GetSurface();
    FENode& node = surf.Node(el.m_lnode[j]);
    double ef = node.get(m_dofEF[0]);
    double T = fd.bthermo ? node.get(m_dofT) : 0;
    double p = fd.pfl->Pressure(ef, T);
    p += NodalOsmoticPressure(surf, el, j, fd.psi, fd.osc, fd.kappa, m_dofC, m_Rgas*m_Tabs);
    return p;
}

//-----------------------------------------------------------------------------
bool FEFluidNormalVelocity::NodalDilatation(FESurfaceElement& el, int j, const FacetPressureData& fd, double p, double& ef)
{
    FESurface& surf = GetSurface();
    FENode& node = surf.Node(el.m_lnode[j]);
    double T = fd.bthermo ? node.get(m_dofT) : 0;
    double pe = p - NodalOsmoticPressure(surf, el, j, fd.psi, fd.osc, fd.kappa, m_dofC, m_Rgas*m_Tabs);
    // use the current nodal dilatation as the initial guess (for materials that solve iteratively)
    ef = node.get(m_dofEF[0]);
    return fd.pfl->Dilatation(T, pe, ef);
}

//-----------------------------------------------------------------------------
//! Evaluate and prescribe rim pressure.
//! The actual fluid pressure is averaged over the surface (excluding the rim),
//! using nodal values weighted by their tributary areas, and the dilatation at each
//! rim node is set such that the actual fluid pressure there equals this average.
//! Depending on the material, the actual pressure depends on the fluid dilatation,
//! the temperature (thermofluids) and the solute concentrations (fluid-solutes,
//! multiphasic-FSI), so equal dilatations do not generally imply equal pressures.
bool FEFluidNormalVelocity::SetRimPressure()
{
    FESurface& surf = GetSurface();
    const int N = surf.Nodes();
    if (m_rim.empty()) { m_efrim.clear(); return true; }

    vector<bool> isrim(N, false);
    for (int i : m_rim) isrim[i] = true;

    // area-weighted average of the actual pressure over the surface minus its rim
    double pw = 0, wsum = 0;
    vector<double> efsum(N, 0.0);
    vector<int> efcnt(N, 0);
    vector<FacetPressureData> fdata(surf.Elements());
    vector<bool> fvalid(surf.Elements(), false);
    vec3d rt[FEElement::MAX_NODES];
    for (int iel=0; iel<surf.Elements(); ++iel)
    {
        FESurfaceElement& el = surf.Element(iel);
        fvalid[iel] = GetFacetPressureData(el, fdata[iel]);
        if (!fvalid[iel]) continue;

        // nodal tributary areas wa = integral of N_a da, in the current configuration
        const int neln = el.Nodes();
        double wa[FEElement::MAX_NODES] = {0};
        surf.GetNodalCoordinates(el, rt);
        for (int n=0; n<el.GaussPoints(); ++n) {
            vec3d dxr = el.eval_deriv1(rt, n);
            vec3d dxs = el.eval_deriv2(rt, n);
            double da = (dxr ^ dxs).norm()*el.GaussWeights()[n];
            double* H = el.H(n);
            for (int a=0; a<neln; ++a) wa[a] += H[a]*da;
        }

        for (int a=0; a<neln; ++a) {
            int i = el.m_lnode[a];
            FENode& node = surf.Node(i);
            if (isrim[i] || (node.get_bc(m_dofEF[0]) != DOF_OPEN)) continue;
            pw += wa[a]*NodalActualPressure(el, a, fdata[iel]);
            wsum += wa[a];
        }
    }
    if (wsum <= 0) return false;
    const double pavg = pw/wsum;

    // dilatation at each rim node that produces this actual pressure, averaged
    // over the facets that share the node
    for (int iel=0; iel<surf.Elements(); ++iel)
    {
        if (!fvalid[iel]) continue;
        FESurfaceElement& el = surf.Element(iel);
        for (int a=0; a<el.Nodes(); ++a) {
            int i = el.m_lnode[a];
            if (!isrim[i]) continue;
            double ef;
            if (NodalDilatation(el, a, fdata[iel], pavg, ef)) {
                efsum[i] += ef;
                efcnt[i]++;
            }
        }
    }

    bool bok = true;
    m_efrim.resize(m_rim.size());
    for (int k=0; k<(int)m_rim.size(); ++k) {
        int i = m_rim[k];
        FENode& node = surf.Node(i);
        if (efcnt[i] > 0) m_efrim[k] = efsum[i]/efcnt[i];
        else { m_efrim[k] = node.get(m_dofEF[0]); bok = false; }
    }

    return bok;
}

//-----------------------------------------------------------------------------
//! serializatsion
void FEFluidNormalVelocity::Serialize(DumpStream& ar)
{
	FESurfaceLoad::Serialize(ar);
    if (ar.IsShallow()) return;
	ar & m_nu & m_VN;
    ar & m_rim & m_efrim & m_tlast;
    ar & m_dofW & m_dofEF;
    ar & m_dofT & m_dofC & m_Rgas & m_Tabs;
}
