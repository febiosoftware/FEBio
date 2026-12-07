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
#include "FEMultiphasicSolver.h"
#include "FEBioMech/FEElasticDomain.h"
#include "FEBiphasicDomain.h"
#include "FEBiphasicSoluteDomain.h"
#include "FEMultiphasicDomain.h"
#include "FETriphasicDomain.h"
#include "FESlidingInterface2.h"
#include "FESlidingInterface3.h"
#include "FESlidingInterfaceMP.h"
#include "FESlidingInterfaceBiphasic.h"
#include "FESlidingInterfaceBiphasicMixed.h"
#include "FEBioMech/FEPressureLoad.h"
#include "FEBioMech/FEResidualVector.h"
#include <FEBioMech/FESolidLinearSystem.h>
#include <FEBioMech/FERigidConnector.h>
#include <FEBioMech/FESlidingElasticInterface.h>
#include <FEBioMech/FESSIShellDomain.h>
#include "FECore/log.h"
#include "FECore/DOFS.h"
#include "FECore/sys.h"
#include <FECore/FEModel.h>
#include <FECore/FEModelLoad.h>
#include <FECore/FEAnalysis.h>
#include <FECore/FENodalLoad.h>
#include <FECore/FEBoundaryCondition.h>
#include <FECore/FENLConstraint.h>
#include <FECore/FELinearConstraintManager.h>
#include "FEMultiphasicAnalysis.h"
#include <FEBioMix/FEBlockSplitSolver.h>
#include <FECore/LinearSolver.h>
#include <FECore/CompactMatrix.h>
#include <FECore/FEGlobalMatrix.h>
#include <algorithm>

//-----------------------------------------------------------------------------
// define the parameter list
BEGIN_FECORE_CLASS(FEMultiphasicSolver, FENewtonSolver)
	BEGIN_PARAM_GROUP("Nonlinear solver");	// make sure this matches FENewtonSolver. 
		ADD_PARAMETER(m_Dtol      , FE_RANGE_GREATER_OR_EQUAL(0.0), "dtol"        );
		ADD_PARAMETER(m_Etol      , FE_RANGE_GREATER_OR_EQUAL(0.0), "etol");
		ADD_PARAMETER(m_Rtol      , FE_RANGE_GREATER_OR_EQUAL(0.0), "rtol");
		ADD_PARAMETER(m_Ptol, "ptol");
		ADD_PARAMETER(m_Ctol, "ctol");
		ADD_PARAMETER(m_forcePositive, "force_positive_concentrations");
		ADD_PARAMETER(m_clipAfter, "positive_after_convergence");
		ADD_PARAMETER(m_chkStep, "check_tangent_step");
		ADD_PARAMETER(m_chkCount, "check_tangent_count");
		ADD_PARAMETER(m_chkEps, "check_tangent_eps");
		ADD_PARAMETER(m_chkSweep, "check_tangent_sweep");
		ADD_PARAMETER(m_chkRefresh, "check_tangent_refresh");
		ADD_PARAMETER(m_solve_strategy, "solve_strategy")->setEnums("coupled\0sequential\0");
		ADD_PARAMETER(m_maxSeqPasses, "max_sequential_passes")->SetFlags(FEParamFlag::FE_PARAM_HIDDEN);
		ADD_PARAMETER(m_seqTol, FE_RANGE_GREATER_OR_EQUAL(0.0), "sequential_tol");
		ADD_PARAMETER(m_stepIterPolicy, "stepper_iterations")->setEnums("max_pass\0total\0");
		ADD_PARAMETER(m_blockSplit, "split_sequential_system");
		ADD_PARAMETER(m_soluteReform, "solute_reform")->setEnums("step\0pass\0adaptive\0");
		ADD_PARAMETER(m_maxSoluteLag, FE_RANGE_GREATER_OR_EQUAL(0), "solute_max_lag");
		ADD_PARAMETER(m_soluteLagIters, FE_RANGE_GREATER_OR_EQUAL(1), "solute_lag_iters");
		ADD_PARAMETER(m_soluteLagDtTol, FE_RANGE_GREATER_OR_EQUAL(0.0), "solute_lag_dt_tol");
	END_PARAM_GROUP();

	// obsolete parameters
	ADD_PARAMETER(m_rhoi     , "rhoi"            )->SetFlags(FE_PARAM_OBSOLETE);
	ADD_PARAMETER(m_alpha    , "alpha"           )->SetFlags(FE_PARAM_OBSOLETE);
	ADD_PARAMETER(m_beta     , "beta"            )->SetFlags(FE_PARAM_OBSOLETE);
	ADD_PARAMETER(m_gamma    , "gamma"           )->SetFlags(FE_PARAM_OBSOLETE);
	ADD_PARAMETER(m_logSolve , "logSolve"        )->SetFlags(FE_PARAM_OBSOLETE);
	ADD_PARAMETER(m_arcLength, "arc_length"      )->SetFlags(FE_PARAM_OBSOLETE);
	ADD_PARAMETER(m_al_scale , "arc_length_scale")->SetFlags(FE_PARAM_OBSOLETE);

END_FECORE_CLASS();

//-----------------------------------------------------------------------------
FEMultiphasicSolver::FEMultiphasicSolver(FEModel* pfem) : FENewtonSolver(pfem),
	m_dofU(pfem), m_dofV(pfem), m_dofRQ(pfem),
	m_dofSU(pfem), m_dofSV(pfem), m_dofSA(pfem),
	m_rigidSolver(pfem)
{
	// default values
	m_Rtol = 0;	// deactivate residual convergence 
	m_Dtol = 0.001;
	m_Etol = 0.01;
	m_Ptol = 0.01;
	m_Ctol = 0.01;
	m_Rmin = 1.0e-20;
	m_Rmax = 0;	// not used if zero

	m_ndeq = 0;
	m_npeq = 0;
	m_nreq = 0;
	m_niter = 0;

	m_msymm = REAL_UNSYMMETRIC; // assume non-symmetric stiffness matrix by default

    // Preferred strategy is Broyden's method
    SetDefaultStrategy(QN_BROYDEN);
    
	m_forcePositive = true;	// force all concentrations to remain positive
	m_clipAfter = false;	// if true, concentrations are clipped only after convergence
	m_chkStep = 0;
	m_chkCount = 1;
	m_chkEps = 1e-6;
	m_chkSweep = false;
	m_chkRefresh = true;

	m_solve_strategy = SOLVE_COUPLED;
	m_maxSeqPasses = 10;
	m_blockSplit = true;
	m_soluteReform = SOLUTE_REFORM_STEP;
	m_stepIterPolicy = 0;
	m_seqTol = 0.01;
	m_stepIter = -1;
	m_maxSoluteLag = 10;
	m_soluteLagIters = 6;
	m_soluteLagDtTol = 0.01;
	m_blk = nullptr;
	m_origSolver = nullptr;

	m_solutionNorm.push_back(ConvergenceInfo());

	if (pfem)
	{
		m_dofP = pfem->GetDOFIndex("p");
		m_dofSP = pfem->GetDOFIndex("q");
		m_dofU.AddVariable("displacement");
		m_dofRQ.AddVariable("rigid rotation");
		m_dofV.AddVariable("velocity");
		m_dofSU.AddVariable("shell displacement");
		m_dofSV.AddVariable("shell velocity");
		m_dofSA.AddVariable("shell acceleration");
	}
	m_dofC = m_dofSC = -1;
}


//-----------------------------------------------------------------------------
FEMultiphasicSolver::~FEMultiphasicSolver()
{
	// restore the original linear solver, which is owned by the base class
	RemoveBlockSplit();
}

//-----------------------------------------------------------------------------
//! Replace the linear solver by one that factors and solves the mixture (u, p) and solute
//! systems separately (sequential solve strategy only). If this is not possible
//! (e.g., symmetric matrix, iterative solver), the full-size system is used in which the
//! inactive block is masked out.
bool FEMultiphasicSolver::InstallBlockSplit()
{
	if (m_blk) return true;
	if ((m_solve_strategy != SOLVE_SEQUENTIAL) || (m_blockSplit == false)) return true;

	if (m_plinsolve == nullptr || m_pK == nullptr) return true;
	if (m_msymm == REAL_SYMMETRIC)
	{
		feLogWarning("Block-split sequential solve requires a non-symmetric matrix. Using the full system instead.");
		return true;
	}
	if (m_plinsolve->IsIterative())
	{
		feLogWarning("Block-split sequential solve requires a direct linear solver. Using the full system instead.");
		return true;
	}
	CompactMatrix* pC = dynamic_cast<CompactMatrix*>(m_pK->GetSparseMatrixPtr());
	if ((pC == nullptr) || pC->isSymmetric())
	{
		feLogWarning("Block-split sequential solve requires a compact non-symmetric matrix. Using the full system instead.");
		return true;
	}
	const char* sztype = m_plinsolve->GetTypeStr();
	if (sztype == nullptr)
	{
		feLogWarning("Block-split sequential solve: unknown linear solver type. Using the full system instead.");
		return true;
	}
	LinearSolver* test = fecore_new<LinearSolver>(sztype, GetFEModel());
	if (test == nullptr)
	{
		feLogWarning("Block-split sequential solve: cannot create additional %s solvers. Using the full system instead.", sztype);
		return true;
	}
	delete test;

	if ((int)m_bsoleq.size() != m_neq) BuildSoluteEquationFlags();

	// With ctol = 0 the solute residual is ignored, so each solute pass is a single linear solve.
	// A lagged K_cc would then directly change the solution (nothing iterates the error away).
	if ((m_soluteReform == SOLUTE_REFORM_ADAPTIVE) && (m_Ctol == 0))
	{
		feLogWarning("solute_reform = adaptive requires ctol > 0 (with ctol = 0 each solute pass is a single linear solve, so a lagged K_cc changes the solution). Using solute_reform = step instead.");
		m_soluteReform = SOLUTE_REFORM_STEP;
	}

	m_origSolver = m_plinsolve;
	m_blk = new FEBlockSplitSolver(GetFEModel(), m_origSolver, m_pK->GetSparseMatrixPtr(), m_bsoleq);
	m_blk->SetPolicy(m_soluteReform == SOLUTE_REFORM_PASS ? FEBlockSplitSolver::PASS :
	                 (m_soluteReform == SOLUTE_REFORM_ADAPTIVE ? FEBlockSplitSolver::ADAPTIVE : FEBlockSplitSolver::STEP));
	m_blk->SetMaxLag(m_maxSoluteLag);
	m_blk->SetMaxIterations(m_soluteLagIters);
	m_blk->SetTimeStepTolerance(m_soluteLagDtTol);
	m_plinsolve = m_blk;

	// the quasi-Newton strategy caches the linear solver, so make it pick up the new one
	if (m_qnstrategy) m_qnstrategy->Init();

	static const char* szpol[] = { "step", "pass", "adaptive" };
	feLogInfo("Sequential solve: mixture and solute systems are factored separately (solute_reform = %s)", szpol[m_soluteReform]);
	return true;
}

//-----------------------------------------------------------------------------
void FEMultiphasicSolver::RemoveBlockSplit()
{
	if (m_blk == nullptr) return;
	m_plinsolve = m_origSolver;
	delete m_blk;
	m_blk = nullptr;
	m_origSolver = nullptr;
}

//-----------------------------------------------------------------------------
//! Flag all equations (free or prescribed) associated with solute concentrations
void FEMultiphasicSolver::BuildSoluteEquationFlags()
{
	FEModel& fem = *GetFEModel();
	FEMesh& mesh = fem.GetMesh();
	DOFS& fedofs = fem.GetDOFS();
	int MAX_CDOFS = fedofs.GetVariableSize("concentration");
	int MAX_DDOFS = fedofs.GetVariableSize("shell concentration");
	m_bsoleq.assign(m_neq, false);
	for (int i = 0; i < mesh.Nodes(); ++i)
	{
		FENode& node = mesh.Node(i);
		for (int j = 0; j < MAX_CDOFS; ++j)
		{
			int id = node.m_ID[m_dofC + j];
			int eq = (id >= 0 ? id : (id < -1 ? -id - 2 : -1));
			if ((eq >= 0) && (eq < m_neq)) m_bsoleq[eq] = true;
		}
		if (m_dofSC >= 0)
		{
			for (int j = 0; j < MAX_DDOFS; ++j)
			{
				int id = node.m_ID[m_dofSC + j];
				int eq = (id >= 0 ? id : (id < -1 ? -id - 2 : -1));
				if ((eq >= 0) && (eq < m_neq)) m_bsoleq[eq] = true;
			}
		}
	}
}

//-----------------------------------------------------------------------------
//! Clip negative nodal concentrations to zero once, after the Newton iterations have
//! converged (option positive_after_convergence). The Newton iterations themselves are not
//! altered, so the line search sees the true Newton direction.
void FEMultiphasicSolver::ClipConcentrationsAfterConvergence()
{
	if (!m_clipAfter) return;
	FEModel& fem = *GetFEModel();
	FEMesh& mesh = fem.GetMesh();
	DOFS& fedofs = fem.GetDOFS();
	int MAX_CDOFS = fedofs.GetVariableSize("concentration");
	int MAX_DDOFS = fedofs.GetVariableSize("shell concentration");
	int nclip = 0;
	double cmin = 0.0;
	for (int i = 0; i < mesh.Nodes(); ++i)
	{
		FENode& node = mesh.Node(i);
		for (int j = 0; j < MAX_CDOFS; ++j)
		{
			int n = node.m_ID[m_dofC + j];
			if ((n >= 0) && (m_Ut[n] + m_Ui[n] < 0.0))
			{
				cmin = std::min(cmin, m_Ut[n] + m_Ui[n]);
				m_Ui[n] = -m_Ut[n];
				nclip++;
			}
		}
		if (m_dofSC >= 0)
		{
			for (int j = 0; j < MAX_DDOFS; ++j)
			{
				int n = node.m_ID[m_dofSC + j];
				if ((n >= 0) && (m_Ut[n] + m_Ui[n] < 0.0))
				{
					cmin = std::min(cmin, m_Ut[n] + m_Ui[n]);
					m_Ui[n] = -m_Ut[n];
					nclip++;
				}
			}
		}
	}
	if (nclip > 0)
	{
		// push the clipped values to the nodes
		vector<double> zero_ui(m_neq, 0.0);
		Update(zero_ui);
		feLog("\n*** Clipped %d negative concentrations to zero after convergence (minimum value %g).\n", nclip, cmin);
	}
}

//-----------------------------------------------------------------------------
//! Allocates and initializes the data structures.
//
bool FEMultiphasicSolver::Init()
{
	// remove the block-split solver of a previous initialization (the matrix will be recreated)
	RemoveBlockSplit();

	// initialize base class
	if (FENewtonSolver::Init() == false) return false;

	// use separate linear systems for the mixture and the solutes in a sequential solve
	if (InstallBlockSplit() == false) return false;

	FEModel& fem = *GetFEModel();

	// allocate vectors
//	m_Fn.assign(m_neq, 0);
	m_Fr.assign(m_neq, 0);
	m_Ui.assign(m_neq, 0);
	m_Ut.assign(m_neq, 0);
	m_Uip.assign(m_neq, 0);

	// we need to fill the total displacement vector m_Ut
	FEMesh& mesh = fem.GetMesh();
	gather(m_Ut, mesh, m_dofU[0]);
	gather(m_Ut, mesh, m_dofU[1]);
	gather(m_Ut, mesh, m_dofU[2]);
	gather(m_Ut, mesh, m_dofSU[0]);
	gather(m_Ut, mesh, m_dofSU[1]);
	gather(m_Ut, mesh, m_dofSU[2]);

	SolverWarnings();

	// allocate poro-vectors
//	assert((m_ndeq > 0) || (m_npeq > 0));
	m_di.assign(m_ndeq, 0);
	m_Di.assign(m_ndeq, 0);

	if (m_npeq > 0) {
		m_pi.assign(m_npeq, 0);
		m_Pi.assign(m_npeq, 0);

		// we need to fill the total displacement vector m_Ut
		// (displacements are already handled in base class)
		FEMesh& mesh = fem.GetMesh();
		gather(m_Ut, mesh, m_dofP);
		gather(m_Ut, mesh, m_dofSP);
	}

    // get number of DOFS
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize("concentration");
    int MAX_DDOFS = fedofs.GetVariableSize("shell concentration");
    
	// allocate concentration-vectors
	m_ci.assign(MAX_CDOFS,vector<double>(0,0));
	m_Ci.assign(MAX_CDOFS,vector<double>(0,0));
	for (int i=0; i<MAX_CDOFS; ++i) {
		m_ci[i].assign(m_nceq[i], 0);
		m_Ci[i].assign(m_nceq[i], 0);
	}
	
	// we need to fill the total displacement vector m_Ut
	vector<int> dofs;
	for (int j=0; j<(int)m_nceq.size(); ++j) {
		if (m_nceq[j]) {
			dofs.push_back(m_dofC + j);	
		}
	}
    for (int j=0; j<MAX_DDOFS; ++j)
    {
        if (m_nceq[j])
            dofs.push_back(m_dofSC + j);
    }
    
	gather(m_Ut, mesh, dofs);

	return true;
}

//-----------------------------------------------------------------------------
//! Initialize equations
bool FEMultiphasicSolver::InitEquations()
{
	// First call the base class.
	// This will initialize all equation numbers, except the rigid body equation numbers
	if (FENewtonSolver::InitEquations() == false) return false;

	// store the number of equations we currently have
	m_nreq = m_neq;

	// Next, we assign equation numbers to the rigid body degrees of freedom
	int neq = m_rigidSolver.InitEquations(m_neq);
	if (neq == -1) return false;
	else m_neq = neq;

	// Next, we add any Lagrange Multipliers
	FEModel& fem = *GetFEModel();
	for (int i = 0; i < fem.NonlinearConstraints(); ++i)
	{
		FENLConstraint* lmc = fem.NonlinearConstraint(i);
		if (lmc->IsActive())
		{
			m_neq += lmc->InitEquations(m_neq);
		}
	}
	for (int i = 0; i < fem.SurfacePairConstraints(); ++i)
	{
		FESurfacePairConstraint* spc = fem.SurfacePairConstraint(i);
		if (spc->IsActive())
		{
			m_neq += spc->InitEquations(m_neq);
		}
	}
	
	// get dofs
	m_dofP = fem.GetDOFIndex("p");
    m_dofSP = fem.GetDOFIndex("q");
    m_dofC = fem.GetDOFIndex("concentration", 0);
    m_dofSC = fem.GetDOFIndex("shell concentration", 0);
    
	// determined the nr of pressure and concentration equations
	FEMesh& mesh = fem.GetMesh();
	m_ndeq = m_npeq = 0;
	
	for (int i=0; i<mesh.Nodes(); ++i)
	{
		FENode& n = mesh.Node(i);
		if (n.m_ID[m_dofU[0]] != -1) m_ndeq++;
		if (n.m_ID[m_dofU[1]] != -1) m_ndeq++;
		if (n.m_ID[m_dofU[2]] != -1) m_ndeq++;
        if (n.m_ID[m_dofSU[0]] != -1) m_ndeq++;
        if (n.m_ID[m_dofSU[1]] != -1) m_ndeq++;
        if (n.m_ID[m_dofSU[2]] != -1) m_ndeq++;
        if (n.m_ID[m_dofP] != -1) m_npeq++;
        if (n.m_ID[m_dofSP] != -1) m_npeq++;
    }
	
	// determine the nr of concentration equations
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize("concentration");
    m_nceq.assign(MAX_CDOFS, 0);
	
    // get number of DOFS
	for (int i=0; i<mesh.Nodes(); ++i)
	{
		FENode& n = mesh.Node(i);
        for (int j=0; j<MAX_CDOFS; ++j) {
            if (n.m_ID[m_dofC+j] != -1) m_nceq[j]++;
            if (n.m_ID[m_dofSC+j] != -1) m_nceq[j]++;
        }
    }
	
	return true;
}

//! Generate warnings if needed
void FEMultiphasicSolver::SolverWarnings()
{
	FEModel& fem = *GetFEModel();

	// Generate warning if rigid connectors are used with symmetric stiffness
	if (m_msymm == REAL_SYMMETRIC) {
		for (int i = 0; i < fem.NonlinearConstraints(); ++i)
		{
			FENLConstraint* plc = fem.NonlinearConstraint(i);
			FERigidConnector* prc = dynamic_cast<FERigidConnector*>(plc);
			if (prc) {
				feLogWarning("Rigid connectors require non-symmetric stiffness matrix.\nSet symmetric_stiffness flag to 0 in Control section.");
				break;
			}
		}

		// Generate warning if sliding-elastic contact is used with symmetric stiffness
		if (fem.SurfacePairConstraints() > 0)
		{
			// loop over all contact interfaces
			for (int i = 0; i < fem.SurfacePairConstraints(); ++i)
			{
				FEContactInterface* pci = dynamic_cast<FEContactInterface*>(fem.SurfacePairConstraint(i));
				FESlidingElasticInterface* pbw = dynamic_cast<FESlidingElasticInterface*>(pci);
				if (pbw) {
					feLogWarning("The sliding-elastic contact algorithm runs better with a non-symmetric stiffness matrix.\nYou may set symmetric_stiffness flag to 0 in Control section.");
					break;
				}
			}
		}
	}
}

//! Prepares the data for the first QN iteration. 
void FEMultiphasicSolver::PrepStep()
{
	for (int j=0; j<(int)m_nceq.size(); ++j) if (m_nceq[j]) zero(m_Ci[j]);

	zero(m_Pi);
	zero(m_Di);

	// for concentration nodal loads we need to multiply the time step size
	FEModel& fem = *GetFEModel();
	for (int i = 0; i < fem.ModelLoads(); ++i)
	{
		FENodalDOFLoad* pl = dynamic_cast<FENodalDOFLoad*>(fem.ModelLoad(i));
		if (pl && pl->IsActive())
		{
			bool adjust = false;
			int dof = pl->GetDOF();
			if      ((dof == m_dofP) || (dof == m_dofSP)) adjust = true;
			else if ((m_dofC > -1) && (dof == m_dofC)) adjust = true;
			else if ((m_dofSC > -1) && (dof == m_dofSC)) adjust = true;

			if (adjust)
			{
				pl->SetDtScale(true);
			}
		}
	}

	FETimeInfo& tp = fem.GetTime();
	double dt = tp.timeIncrement;
	tp.augmentation = 0;

	// zero total displacements
	zero(m_Ui);

	// store previous mesh state
	// we need them for velocity and acceleration calculations
	FEMesh& mesh = fem.GetMesh();
	for (int i = 0; i < mesh.Nodes(); ++i)
	{
		FENode& ni = mesh.Node(i);
		vec3d vs = (ni.m_rt - ni.m_rp)/dt;
		vec3d vq = (ni.m_dt - ni.m_dp)/dt;
		ni.m_rp = ni.m_rt;
		ni.m_vp = ni.get_vec3d(m_dofV[0], m_dofV[1], m_dofV[2]);
		ni.m_dp = ni.m_dt;
		ni.UpdateValues();

		ni.set_vec3d(m_dofV[0], m_dofV[1], m_dofV[2], vs);

		// solid shell
		ni.set_vec3d(m_dofSV[0], m_dofSV[1], m_dofSV[2], vs - vq);
	}

	// apply concentrated nodal forces
	// since these forces do not depend on the geometry
	// we can do this once outside the NR loop.
//	vector<double> dummy(m_neq, 0.0);
//	zero(m_Fn);
//	FEResidualVector Fn(*GetFEModel(), m_Fn, dummy);
//	NodalLoads(Fn, tp);

	// apply boundary conditions
	// we save the prescribed displacements increments in the ui vector
	vector<double>& ui = m_ui;
	zero(ui);
	int nbc = fem.BoundaryConditions();
	for (int i = 0; i < nbc; ++i)
	{
		FEBoundaryCondition& dc = *fem.BoundaryCondition(i);
		if (dc.IsActive()) dc.PrepStep(ui);
	}

	// do the linear constraints
	fem.GetLinearConstraintManager().PrepStep();

	// initialize rigid bodies
	m_rigidSolver.PrepStep(tp, ui);

	// intialize material point data
	// NOTE: do this before the stresses are updated
	// TODO: does it matter if the stresses are updated before
	//       the material point data is initialized
	for (int i = 0; i < mesh.Domains(); ++i)
	{
		FEDomain& dom = mesh.Domain(i);
		if (dom.IsActive()) dom.PreSolveUpdate(tp);
	}

	// update model state
	UpdateModel();

	for (int i = 0; i < fem.NonlinearConstraints(); ++i)
	{
		FENLConstraint* plc = fem.NonlinearConstraint(i);
		if (plc && plc->IsActive()) plc->PrepStep();
	}

	for (int i = 0; i < fem.SurfacePairConstraints(); ++i)
	{
		FESurfacePairConstraint* psc = fem.SurfacePairConstraint(i);
		if (psc && psc->IsActive()) psc->PrepStep();
	}

	// see if we need to do contact augmentations
	m_baugment = false;
	for (int i = 0; i < fem.SurfacePairConstraints(); ++i)
	{
		FEContactInterface& ci = dynamic_cast<FEContactInterface&>(*fem.SurfacePairConstraint(i));
		if (ci.IsActive() && (ci.m_laugon == FECore::AUGLAG_METHOD)) m_baugment = true;
	}

	// see if we have to do nonlinear constraint augmentations
	if (fem.NonlinearConstraints() != 0) m_baugment = true;
}

//-----------------------------------------------------------------------------
//! Implements the BFGS algorithm to solve the nonlinear FE equations.
//! The details of this implementation of the BFGS method can be found in:
//!   "Finite Element Procedures", K.J. Bathe, p759 and following
//!
bool FEMultiphasicSolver::Quasin()
{
	// convergence norms
	double	normR1;		// residual norm
	double	normE1;		// energy norm
	double	normD;		// displacement norm
	double	normd;		// displacement increment norm
	double	normRi;		// initial residual norm
	double	normEi;		// initial energy norm
	double	normEm;		// max energy norm
	double	normDi;		// initial displacement norm

	// poro convergence norms data
	double	normPi;		// initial pressure norm
	double	normP;		// current pressure norm
	double	normp;		// incremement pressure norm

    // get number of DOFS
	FEModel& fem = *GetFEModel();
	DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize("concentration");
    
	// solute convergence data
	vector<double>	normCi(MAX_CDOFS);	// initial concentration norm
	vector<double>	normC(MAX_CDOFS);	// current concentration norm
	vector<double>	normc(MAX_CDOFS);	// incremement concentration norm

	// prepare for the first iteration
	const FETimeInfo& tp = fem.GetTime();
	PrepStep();

	// tell the block-split solver that a new time step starts. (m_bforceReform is set at the
	// first step and after a failed step; in that case the solute factorization is refreshed.)
	if (m_blk)
	{
		m_blk->SetMode(FEBlockSplitSolver::MIXTURE);
		m_blk->BeginStep(tp.timeIncrement, m_bforceReform);
	}

	// init QN method
	if (QNInit() == false) return false;

	// optional verification of the tangent against finite differences of the residual
	if (m_chkStep > 0)
	{
		int istep = fem.GetCurrentStep()->m_ntimesteps + 1;
		if ((istep >= m_chkStep) && (istep < m_chkStep + m_chkCount))
		{
			// PrepStep() leaves the prescribed dofs at their previous values; Update() applies the new ones.
			// To compare K and the residual at the same state, move to the updated state and reassemble K there.
			if (m_chkRefresh)
			{
				vector<double> z(m_neq, 0.0);
				Update(z);
				if (ReformStiffness() == false) return false;
			}
			CheckTangent();
		}
	}

	// data for the staggered (mixture <-> solute) passes of a sequential solve
	const bool bseq = (m_solve_strategy == SOLVE_SEQUENTIAL);
	int niterPrev = 0;			// iterations of previous passes (sequential solve)
	int maxPassIter = 0;		// largest nr of iterations of any single pass
	m_stepIter = -1;
	if (bseq && ((int)m_bsoleq.size() != m_neq)) BuildSoluteEquationFlags();
	bool mix_converged = false;	// set to true once the mixture (u, p) has converged
	int nmixPass = 1;			// number of mixture passes in this time step
	double normRm0 = 0.0;		// (squared) mixture residual norm at the start of the solute pass
	double normRm = 0.0;		// (squared) mixture residual norm during the solute pass
	double normRm1st = 0.0;		// (squared) mixture residual norm at the start of the first mixture pass

	// loop until converged or when max nr of reformations reached
	bool bconv = false;		// convergence flag
	do
	{
		feLog(" %d\n", m_niter+1);

		// assume we'll converge. 
		bconv = true;

		// for a sequential solve, zero the residual of the inactive block
		// (mixture pass: zero the solute residual; solute pass: zero the mixture residual)
		if (bseq)
		{
			for (int i = 0; i < m_neq; ++i)
				if (m_bsoleq[i] != mix_converged) m_R0[i] = 0.0;
		}

		// reference mixture residual of this time step (first mixture pass)
		if (bseq && (mix_converged == false) && (nmixPass == 1) && (m_niter == 0))
		{
			normRm1st = 0.0;
			for (int i = 0; i < m_neq; ++i) if (!m_bsoleq[i]) normRm1st += m_R0[i]*m_R0[i];
		}

		// solve the equations (solution stored in m_ui)
		SolveEquations(m_ui, m_R0);

		// For a sequential solve, zero the increments of the inactive block before the
		// line search, so that the state at which the residual is evaluated only reflects
		// the unknowns being solved for in this pass.
		if (bseq)
		{
			for (int i = 0; i < m_neq; ++i)
				if (m_bsoleq[i] != mix_converged) m_ui[i] = 0.0;
		}

		// perform the line search (returns line search factor)
		double s = DoLineSearch();

		if (bseq)
		{
			if (mix_converged == false)
			{
				// zero the solute residual
				for (int i = 0; i < m_neq; ++i) if (m_bsoleq[i]) m_R1[i] = 0.0;
			}
			else
			{
				// keep track of the mixture residual, which changes during the solute
				// pass when the mixture is coupled to the solutes (e.g., osmotic pressure)
				normRm = 0.0;
				for (int i = 0; i < m_neq; ++i) if (!m_bsoleq[i]) normRm += m_R1[i]*m_R1[i];

				// zero the mixture residual
				for (int i = 0; i < m_neq; ++i) if (!m_bsoleq[i]) m_R1[i] = 0.0;

				// if solving sequentially with ctol = 0, ignore the solute residual
				if (m_Ctol == 0) {
					for (int i = 0; i < m_neq; ++i) if (m_bsoleq[i]) m_R1[i] = 0.0;
				}
			}
		}

		// extract the pressure increments
		GetDisplacementData(m_di, m_ui);

		// set initial convergence norms
		if (m_niter == 0)
		{
			normRi = fabs(m_R0*m_R0);
			normEi = fabs(m_ui*m_R0);
			normDi = fabs(m_di*m_di);
			normEm = normEi;

			m_residuNorm.norm0 = normRi;
			m_energyNorm.norm0 = normEi;
			m_solutionNorm[0].norm0 = normDi;
		}

		// update all degrees of freedom
		for (int i = 0; i<m_neq; ++i) m_Ui[i] += s*m_ui[i];

		// update displacements
		for (int i = 0; i<m_ndeq; ++i) m_Di[i] += s*m_di[i];

		// calculate norms
		normR1 = m_R1*m_R1;
		normd  = (m_di*m_di)*(s*s);
		normD  = m_Di*m_Di;
		normE1 = s*fabs(m_ui*m_R1);

		m_residuNorm.norm = normR1;
		m_energyNorm.norm = normE1;
		m_solutionNorm[0].norm = normd;

		// check residual norm
		if ((m_Rtol > 0) && (normR1 > m_Rtol*normRi)) bconv = false;	

		// check displacement norm
		if ((m_Dtol > 0) && (normd  > (m_Dtol*m_Dtol)*normD )) bconv = false;

		// check energy norm
		if ((m_Etol > 0) && (normE1 > m_Etol*normEi)) bconv = false;

		// check linestep size
		if ((m_lineSearch->m_LStol > 0) && (s < m_lineSearch->m_LSmin)) bconv = false;

		// check energy divergence
		if (m_bdivreform)
		{
			if (normE1 > normEm) bconv = false;
		}

		// check poroelastic convergence
		// extract the pressure increments
		GetPressureData(m_pi, m_ui);

		// set initial norm
		if (m_niter == 0) normPi = fabs(m_pi*m_pi);

		// update total pressure
		for (int i = 0; i<m_npeq; ++i) m_Pi[i] += s*m_pi[i];

		// calculate norms
		normP = m_Pi*m_Pi;
		normp = (m_pi*m_pi)*(s*s);

		// check convergence
		if ((m_Ptol > 0) && (normp > (m_Ptol*m_Ptol)*normP)) bconv = false;

		// check solute convergence
		// extract the concentration increments
		for (int j = 0; j<(int)m_nceq.size(); ++j) {
			if (m_nceq[j]) {
				GetConcentrationData(m_ci[j], m_ui,j);
					
				// set initial norm
				if (m_niter == 0)
					normCi[j] = fabs(m_ci[j]*m_ci[j]);
					
				// update total concentration
				for (int i = 0; i<m_nceq[j]; ++i) m_Ci[j][i] += s*m_ci[j][i];
					
				// calculate norms
				normC[j] = m_Ci[j]*m_Ci[j];
				normc[j] = (m_ci[j]*m_ci[j])*(s*s);
					
			}
		}
			
		// check convergence
		if (m_Ctol > 0) {
			for (int j = 0; j<(int)m_nceq.size(); ++j)
				if (m_nceq[j]) bconv = bconv && (normc[j] <= (m_Ctol*m_Ctol)*normC[j]);
		}

		// print convergence summary
		feLog(" Nonlinear solution status: time= %lg\n", tp.currentTime);
		feLog("\tstiffness updates             = %d\n", m_qnstrategy->m_nups);
		feLog("\tright hand side evaluations   = %d\n", m_nrhs);
		feLog("\tstiffness matrix reformations = %d\n", m_nref);
		if (m_lineSearch->m_LStol > 0) feLog("\tstep from line search         = %lf\n", s);
		feLog("\tconvergence norms :        INITIAL         CURRENT         REQUIRED\n");
		feLog("\t residual               %15le %15le %15le\n", normRi, normR1, m_Rtol*normRi);
		feLog("\t energy                 %15le %15le %15le\n", normEi, normE1, m_Etol*normEi);
		feLog("\t displacement           %15le %15le %15le\n", normDi, normd ,(m_Dtol*m_Dtol)*normD );
		feLog("\t fluid pressure         %15le %15le %15le\n", normPi, normp ,(m_Ptol*m_Ptol)*normP );
		for (int j = 0; j<(int)m_nceq.size(); ++j) {
			if (m_nceq[j])
				feLog("\t solute %d concentration %15le %15le %15le\n", j+1, normCi[j], normc[j] ,(m_Ctol*m_Ctol)*normC[j] );
		}

		if ((bconv == false) && (normR1 < m_Rmin))
		{
			// check for almost zero-residual on the first iteration
			// this might be an indication that there is no force on the system
			feLogWarning("No force acting on the system.");
			bconv = true;
		}

		// check if we have converged. 
		// If not, calculate the BFGS update vectors
		if (bconv == false)
		{
			if (s < m_lineSearch->m_LSmin)
			{
				// check for zero linestep size
				feLogWarning("Zero linestep size. Stiffness matrix will now be reformed");
				QNForceReform(true);
			}
			else if ((normE1 > normEm) && m_bdivreform)
			{
				// check for diverging
				feLogWarning("Problem is diverging. Stiffness matrix will now be reformed");
				normEm = normE1;
				normEi = normE1;
				normRi = normR1;
				normDi = normd;
				normPi = normp;
				for (int j = 0; j<(int)m_nceq.size(); ++j)
					if (m_nceq[j]) normCi[j] = normc[j];
				QNForceReform(true);
			}

			// Do the QN update (This may also do a stiffness reformation if necessary)
			bool bret = QNUpdate();

			// something went wrong with the update, so we'll need to break
			if (bret == false) break;
		}
		else if (m_baugment)
		{
			// Do augmentations
			bconv = DoAugmentations();
		}

		// staggered passes of the sequential solve
		if (bconv && bseq)
		{
			if (mix_converged == false)
			{
				// A repeated mixture pass that converged on its first iteration means that
				// the last solute pass did not alter the mixture appreciably: we're done.
				if ((nmixPass > 1) && (m_niter == 0))
				{
					feLog("\n*** Mixture unchanged after solute update. Sequential solve converged.\n");
				}
				else
				{
					mix_converged = true;
					bconv = false;
					m_qnstrategy->m_nups = 0;
					niterPrev += m_niter + 1;
					maxPassIter = std::max(maxPassIter, m_niter + 1);
					m_nrefBase = m_nref;	// max_refs applies to each pass
					m_niter = -1;
					Residual(m_R0);
					normRm0 = 0.0;
					for (int i = 0; i < m_neq; ++i) if (!m_bsoleq[i]) normRm0 += m_R0[i]*m_R0[i];
					normRm = normRm0;
					feLog("\n*** Mixture (solid, fluid pressure) converged. Now solving for solutes.\n");
					if (m_blk)
					{
						// from now on, only the solute system is solved
						m_blk->SetMode(FEBlockSplitSolver::SOLUTE);

						// evaluate the solute tangent at the converged mixture state
						if (m_blk->NeedSoluteReformAtPass())
						{
							if (ReformStiffness() == false) return false;
						}
					}
				}
			}
			else
			{
				// The solutes have converged. If the solute update altered the mixture residual
				// (osmotic pressure, solute drag), solve for the mixture again.
				const double rtolm = 1e-6;
				if (m_blk) m_blk->NoteSoluteIterations(m_niter + 1);
				// the mixture residual induced by the first solute update sets the scale for the pass tolerance
				if (nmixPass == 1) normRm1st = std::max(normRm1st, normRm);
				if ((normRm > normRm0*(1.0 + rtolm) + m_Rmin) && (normRm > m_seqTol*m_seqTol*normRm1st))
				{
					if (nmixPass >= m_maxSeqPasses)
					{
						feLogWarning("Sequential solve: mixture and solutes failed to converge after %d passes.", nmixPass);
						bconv = false;
						break;
					}
					mix_converged = false;
					if (m_blk) m_blk->SetMode(FEBlockSplitSolver::MIXTURE);
					bconv = false;
					m_qnstrategy->m_nups = 0;
					niterPrev += m_niter + 1;
					maxPassIter = std::max(maxPassIter, m_niter + 1);
					m_nrefBase = m_nref;	// max_refs applies to each pass
					m_niter = -1;
					nmixPass++;
					Residual(m_R0);
					feLog("\n*** Solute update altered the mixture. Solving for the mixture again (pass %d).\n", nmixPass);
				}
			}
		}
	
		// increase iteration number
		m_niter++;

		// do minor iterations callbacks
		fem.DoCallback(CB_MINOR_ITERS);
	}
	while (bconv == false);

	// include the iterations of all the passes of a sequential solve in the iteration count
	m_niter += niterPrev;
	if (bseq && (m_stepIterPolicy == 0)) m_stepIter = std::max(maxPassIter, m_niter - niterPrev);

	// notify that the nonlinear iterations are done (but before the solution is committed)
	fem.DoCallback(CB_QUASIN_CONVERGED);

	// if converged we update the total displacements
	if (bconv)
	{
		ClipConcentrationsAfterConvergence();
		m_Ut += m_Ui;
	}

	return bconv;
}

//-----------------------------------------------------------------------------
//! calculates the residual vector
//! Note that the concentrated nodal forces are not calculated here.
//! This is because they do not depend on the geometry 
//! so we only calculate them once (in Quasin) and then add them here.

//-----------------------------------------------------------------------------
//! Debug aid: compares K*d with the central finite difference of the residual,
//! -(R(x+eps d) - R(x-eps d))/(2 eps), for random directions d that perturb only one kind of
//! unknown (u, p or one solute c) at a time. The error is reported separately for each kind
//! of equation (row) and the three worst equations are localized by node. The perturbed
//! states are generated with Update(), so everything that Update() does (including the update
//! of prescribed boundary values and of surface loads) is part of the finite difference, but
//! of course not of K. For every perturbation the change of the prescribed degrees of freedom
//! is reported, which reveals boundary conditions that depend on the unknowns. Use it with the
//! coupled strategy to see the full matrix; in the sequential strategy the mixture-row by
//! solute-column block of K is deliberately missing. Intended for small models.
void FEMultiphasicSolver::CheckTangent()
{
	FEModel& fem = *GetFEModel();
	FEMesh& mesh = fem.GetMesh();
	DOFS& fedofs = fem.GetDOFS();
	const int MAXC = fedofs.GetVariableSize("concentration");
	const int MAXD = fedofs.GetVariableSize("shell concentration");
	const int ntype = 2 + MAXC;	// u, p, c0, c1, ...

	// equation -> kind of unknown, and prescribed dofs
	struct PDof { int kind; int node; int dof; };
	vector<PDof> pres;
	vector<int> type(m_neq, -1), enode(m_neq, -1);
	auto reg = [&](int id, int t, int node, int dof) {
		if ((id >= 0) && (id < m_neq)) { type[id] = t; enode[id] = node; }
		else if (id < -1) pres.push_back({t, node, dof});
	};
	for (int i = 0; i < mesh.Nodes(); ++i)
	{
		FENode& node = mesh.Node(i);
		for (int k = 0; k < 3; ++k) reg(node.m_ID[m_dofU[k]], 0, i, m_dofU[k]);
		if (m_dofP >= 0) reg(node.m_ID[m_dofP], 1, i, m_dofP);
		for (int j = 0; j < MAXC; ++j) reg(node.m_ID[m_dofC + j], 2 + j, i, m_dofC + j);
		if (m_dofSP >= 0) reg(node.m_ID[m_dofSP], 1, i, m_dofSP);
		if (m_dofSC >= 0) for (int j = 0; j < MAXD; ++j) reg(node.m_ID[m_dofSC + j], 2 + j, i, m_dofSC + j);
	}
	auto tname = [&](int t) { char b[16]; if (t == 0) return string("u"); if (t == 1) return string("p"); snprintf(b, 16, "c%d", t - 2); return string(b); };

	SparseMatrix* pK = m_pK->GetSparseMatrixPtr();
	const double eps0 = m_chkEps;
	vector<double> zero_ui(m_neq, 0.0), ui(m_neq), Rp(m_neq), Rm(m_neq), Kd(m_neq), R0(m_neq, 0.0);

	// Clipping of negative concentrations is not differentiable: at nodes where c = 0 it turns the
	// central difference into half the slope. Switch it off during the check (restored at the end).
	const bool fpSave = m_forcePositive;
	m_forcePositive = false;
	// K must be assembled at the same (unclipped) state at which the residual is differentiated
	Update(zero_ui);
	ReformStiffness();

	// residual at the check state
	Update(zero_ui);  Residual(R0);
	vector<double> pv0(pres.size());
	for (size_t q = 0; q < pres.size(); ++q) pv0[q] = mesh.Node(pres[q].node).get(pres[q].dof);

	feLog("\n======== residual at the check state ========\n");
	for (int t = 0; t < ntype; ++t) {
		double s = 0; int cnt = 0;
		for (int i = 0; i < m_neq; ++i) if (type[i] == t) { s += R0[i]*R0[i]; ++cnt; }
		if (cnt > 0) feLog("   %-4s  (%4d eqs)  |R| = %.5e\n", tname(t).c_str(), cnt, sqrt(s));
	}
	{
		vector<int> idx(m_neq);
		for (int i = 0; i < m_neq; ++i) idx[i] = i;
		const int nshow = (m_neq < 8 ? m_neq : 8);
		std::partial_sort(idx.begin(), idx.begin() + nshow, idx.end(), [&](int a, int b){ return fabs(R0[a]) > fabs(R0[b]); });
		for (int k = 0; k < nshow; ++k) {
			int i = idx[k];
			if (enode[i] < 0) continue;
			vec3d x = mesh.Node(enode[i]).m_r0;
			feLog("   eq %4d  %-3s  node %d (%.4g, %.4g, %.4g)  R = %.5e\n", i, tname(type[i]).c_str(), enode[i] + 1, x.x, x.y, x.z, R0[i]);
		}
	}
	feLog("   prescribed dofs: %d\n", (int)pres.size());
	feLog("=============================================\n");

	feLog("\n======== tangent check (central differences, base eps = %g) ========\n", eps0);
	feLog("   column  eps         row   |FD|          |K d|         |K d + FD|     rel.err   ratio\n");

	unsigned int seed = 12345u;
	const double fac[3] = {1.0, 0.1, 10.0};
	for (int ct = 0; ct < ntype; ++ct)
	{
		vector<double> d(m_neq, 0.0);
		int cnt = 0;
		for (int i = 0; i < m_neq; ++i) if (type[i] == ct) {
			seed = seed*1664525u + 1013904223u;
			d[i] = 2.0*((seed >> 8) & 0xFFFF)/65535.0 - 1.0;
			cnt++;
		}
		if (cnt == 0) continue;

		const int nf = (m_chkSweep ? 3 : 1);
		for (int ifac = 0; ifac < nf; ++ifac)
		{
			const double eps = eps0*fac[ifac];
			for (int i = 0; i < m_neq; ++i) ui[i] = eps*d[i];
			Update(ui);  Residual(Rp);
			// response of the prescribed dofs (boundary conditions that depend on the unknowns)
			vector<double> bcresp(ntype, 0.0);
			for (size_t q = 0; q < pres.size(); ++q) {
				double dv = fabs(mesh.Node(pres[q].node).get(pres[q].dof) - pv0[q]);
				if (dv > bcresp[pres[q].kind]) bcresp[pres[q].kind] = dv;
			}
			for (int i = 0; i < m_neq; ++i) ui[i] = -eps*d[i];
			Update(ui);  Residual(Rm);
			Update(zero_ui);

			vector<double> dd = d;
			pK->mult_vector(&dd[0], &Kd[0]);

			for (int rt = 0; rt < ntype; ++rt)
			{
				double nfd = 0, nk = 0, ne = 0;
				for (int i = 0; i < m_neq; ++i) if (type[i] == rt) {
					double fd = (Rp[i] - Rm[i])/(2.0*eps);
					nfd += fd*fd; nk += Kd[i]*Kd[i];
					ne += (Kd[i] + fd)*(Kd[i] + fd);
				}
				nfd = sqrt(nfd); nk = sqrt(nk); ne = sqrt(ne);
				if ((nfd < 1e-12) && (nk < 1e-12)) continue;
				double den = (nfd > nk ? nfd : nk);
				feLog("   %-6s  %-10.2e  %-4s  %-12.5e  %-12.5e  %-12.5e  %-9.2e  %.4f\n", tname(ct).c_str(), eps, tname(rt).c_str(), nfd, nk, ne, ne/den, nk/(nfd > 0 ? nfd : 1.0));
				if ((ne/den > 1e-6) && (ifac == 0))
				{
					int top[3] = {-1, -1, -1};
					double te[3] = {-1, -1, -1};
					for (int i = 0; i < m_neq; ++i) if (type[i] == rt) {
						double e = fabs(Kd[i] + (Rp[i] - Rm[i])/(2.0*eps));
						for (int q = 0; q < 3; ++q) if (e > te[q]) {
							for (int r = 2; r > q; --r) { te[r] = te[r-1]; top[r] = top[r-1]; }
							te[q] = e; top[q] = i; break;
						}
					}
					for (int q = 0; q < 3; ++q) if (top[q] >= 0) {
						int i = top[q];
						FENode& nd = mesh.Node(enode[i]);
						feLog("        eq %d  node %d (%.4g, %.4g, %.4g)  |err| = %.4e   FD = %.5e   K d = %.5e\n", i, enode[i] + 1, nd.m_r0.x, nd.m_r0.y, nd.m_r0.z, te[q], (Rp[i] - Rm[i])/(2.0*eps), Kd[i]);
					}
				}
			}
			// report only responses that are not zero
			bool any = false;
			for (int t = 0; t < ntype; ++t) if (bcresp[t] > 0.0) any = true;
			if (any) {
				feLog("   %-6s  %-10.2e  prescribed dofs changed by Update(): ", tname(ct).c_str(), eps);
				for (int t = 0; t < ntype; ++t) if (bcresp[t] > 0.0) feLog(" max|d%s| = %.4e ", tname(t).c_str(), bcresp[t]);
				feLog("\n");
			}
		}
	}
	m_forcePositive = fpSave;
	Update(zero_ui);
	ReformStiffness();
	feLog("================================================================\n\n");
}

bool FEMultiphasicSolver::Residual(vector<double>& R)
{
	int i;

	// get the time information
	FEModel& fem = *GetFEModel();
	const FETimeInfo& tp = fem.GetTime();

	// initialize residual with concentrated nodal loads
	zero(R);

	// zero nodal reaction forces
	zero(m_Fr);

	// setup global RHS vector
	FEResidualVector RHS(fem, R, m_Fr);

	// zero rigid body reaction forces
	m_rigidSolver.Residual();

	// get the mesh
	FEMesh& mesh = fem.GetMesh();

	// internal stress work
	for (i=0; i<mesh.Domains(); ++i)
	{
        FEDomain& dom = mesh.Domain(i);
        FEElasticDomain* ped = dynamic_cast<FEElasticDomain*>(&dom);
        FEBiphasicDomain*  pbd = dynamic_cast<FEBiphasicDomain* >(&dom);
        FEBiphasicSoluteDomain* pbs = dynamic_cast<FEBiphasicSoluteDomain*>(&dom);
        FETriphasicDomain*      ptd = dynamic_cast<FETriphasicDomain*     >(&dom);
        FEMultiphasicDomain*    pmd = dynamic_cast<FEMultiphasicDomain*   >(&dom);
        if (pbd) {
            if (fem.GetCurrentStep()->m_nanalysis == FEMultiphasicAnalysis::STEADY_STATE)
                pbd->InternalForcesSS(RHS);
            else
                pbd->InternalForces(RHS);
        }
        else if (pbs) {
            if (fem.GetCurrentStep()->m_nanalysis == FEMultiphasicAnalysis::STEADY_STATE)
                pbs->InternalForcesSS(RHS);
            else
                pbs->InternalForces(RHS);
        }
        else if (ptd) {
            if (fem.GetCurrentStep()->m_nanalysis == FEMultiphasicAnalysis::STEADY_STATE)
                ptd->InternalForcesSS(RHS);
            else
                ptd->InternalForces(RHS);
        }
        else if (pmd) {
            if (fem.GetCurrentStep()->m_nanalysis == FEMultiphasicAnalysis::STEADY_STATE)
                pmd->InternalForcesSS(RHS);
            else
                pmd->InternalForces(RHS);
        }
        else if (ped)
            ped->InternalForces(RHS);
    }
    
	// add model loads
	int NML = fem.ModelLoads();
	for (i = 0; i < NML; ++i)
	{
		FEModelLoad& mli = *fem.ModelLoad(i);
		if (mli.IsActive()) mli.LoadVector(RHS);
	}

	// calculate contact forces
	ContactForces(RHS);

	// calculate linear constraint forces
	// note that these are the linear constraints
	// enforced using the augmented lagrangian
	NonLinearConstraintForces(RHS, tp);

	// set the nodal reaction forces
	// TODO: Is this a good place to do this?
	for (i=0; i<mesh.Nodes(); ++i)
	{
		FENode& node = mesh.Node(i);
		node.set_load(m_dofU[0], 0);
		node.set_load(m_dofU[1], 0);
		node.set_load(m_dofU[2], 0);

		int n;
		if ((n = -node.m_ID[m_dofU[0]] - 2) >= 0) node.set_load(m_dofU[0], -m_Fr[n]);
		if ((n = -node.m_ID[m_dofU[1]] - 2) >= 0) node.set_load(m_dofU[1], -m_Fr[n]);
		if ((n = -node.m_ID[m_dofU[2]] - 2) >= 0) node.set_load(m_dofU[2], -m_Fr[n]);
	}

	// increase RHS counter
	m_nrhs++;

	return true;
}

//-----------------------------------------------------------------------------
//! Linear system used for sequential solves. It drops the coupling block that links the
//! solid and fluid-pressure equations to the solute unknowns, so that the assembled
//! matrix is block lower-triangular:
//!   [ K_mm   0   ] [dm]   [R_m]
//!   [ K_cm  K_cc ] [dc] = [R_c]
//! where m denotes the mixture (u, p) unknowns. The mixture pass (R_c = 0) then yields
//! dm = K_mm^-1 R_m and the solute pass (R_m = 0) yields dm = 0 and dc = K_cc^-1 R_c.
//! The coupling of the mixture to the solutes (osmotic pressure, solute drag) is resolved
//! by the outer staggered iterations in Quasin().
class FEMultiphasicSequentialLinearSystem : public FESolidLinearSystem
{
public:
	FEMultiphasicSequentialLinearSystem(FEModel* fem, FERigidSolver* rigidSolver, FEGlobalMatrix& K, vector<double>& F, vector<double>& u, bool bsymm, double alpha, int nreq, const vector<bool>& bsoleq)
	: FESolidLinearSystem(fem, rigidSolver, K, F, u, bsymm, alpha, nreq), m_bsoleq(bsoleq) {}

	void Assemble(const FEElementMatrix& ke) override
	{
		const vector<int>& lmi = ke.RowIndices();
		const vector<int>& lmj = ke.ColumnsIndices();
		const int nr = (int)lmi.size();
		const int nc = (int)lmj.size();

		// check if this element matrix has any mixture-solute coupling terms
		bool bcoupled = false;
		for (int i = 0; (i < nr) && !bcoupled; ++i) {
			int I = Equation(lmi[i]);
			if ((I < 0) || IsSolute(I)) continue;
			for (int j = 0; j < nc; ++j) {
				int J = Equation(lmj[j]);
				if ((J >= 0) && IsSolute(J) && (ke[i][j] != 0.0)) { bcoupled = true; break; }
			}
		}
		if (!bcoupled) { FESolidLinearSystem::Assemble(ke); return; }

		FEElementMatrix kf(ke);
		for (int i = 0; i < nr; ++i) {
			int I = Equation(lmi[i]);
			if ((I < 0) || IsSolute(I)) continue;
			for (int j = 0; j < nc; ++j) {
				int J = Equation(lmj[j]);
				if ((J >= 0) && IsSolute(J)) kf[i][j] = 0.0;
			}
		}
		FESolidLinearSystem::Assemble(kf);
	}

private:
	static int Equation(int id) { return (id >= 0 ? id : (id < -1 ? -id - 2 : -1)); }
	bool IsSolute(int eq) const { return (eq < (int)m_bsoleq.size()) && m_bsoleq[eq]; }

private:
	const vector<bool>& m_bsoleq;
};

//-----------------------------------------------------------------------------
//! Calculates global stiffness matrix.

bool FEMultiphasicSolver::StiffnessMatrix()
{
	FEModel& fem = *GetFEModel();
	const FETimeInfo& tp = fem.GetTime();

	// get the mesh
	FEMesh& mesh = fem.GetMesh();

	if ((m_solve_strategy == SOLVE_SEQUENTIAL) && ((int)m_bsoleq.size() != m_neq)) BuildSoluteEquationFlags();
	FEMultiphasicSequentialLinearSystem LSseq(&fem, &m_rigidSolver, *m_pK, m_Fd, m_ui, (m_msymm == REAL_SYMMETRIC), m_alpha, m_nreq, m_bsoleq);
	FESolidLinearSystem LScpl(&fem, &m_rigidSolver, *m_pK, m_Fd, m_ui, (m_msymm == REAL_SYMMETRIC), m_alpha, m_nreq);
	FESolidLinearSystem& LS = (m_solve_strategy == SOLVE_SEQUENTIAL ? (FESolidLinearSystem&)LSseq : LScpl);

	// calculate the stiffness matrix for each domain
	FEAnalysis* pstep = fem.GetCurrentStep();
	bool bsymm = (m_msymm == REAL_SYMMETRIC);
	if (pstep->m_nanalysis == FEMultiphasicAnalysis::STEADY_STATE)
	{
		for (int i=0; i<mesh.Domains(); ++i) 
		{
			FEDomain& dom = mesh.Domain(i);
			FEElasticDomain*        pde = dynamic_cast<FEElasticDomain*  >(&dom);
			FEBiphasicDomain*       pbd = dynamic_cast<FEBiphasicDomain* >(&dom);
			FEBiphasicSoluteDomain* pbs = dynamic_cast<FEBiphasicSoluteDomain*>(&dom);
			FETriphasicDomain*      ptd = dynamic_cast<FETriphasicDomain*     >(&dom);
			FEMultiphasicDomain*    pmd = dynamic_cast<FEMultiphasicDomain*   >(&dom);

			if      (pbd) pbd->StiffnessMatrixSS(LS, bsymm);
			else if (pbs) pbs->StiffnessMatrixSS(LS, bsymm);
			else if (ptd) ptd->StiffnessMatrixSS(LS, bsymm);
			else if (pmd) pmd->StiffnessMatrixSS(LS, bsymm);
            else if (pde) pde->StiffnessMatrix(LS);
		}
	}
	else
	{
		for (int i = 0; i<mesh.Domains(); ++i)
		{
			FEDomain& dom = mesh.Domain(i);
			FEElasticDomain*        pde = dynamic_cast<FEElasticDomain*  >(&dom);
			FEBiphasicDomain*       pbd = dynamic_cast<FEBiphasicDomain* >(&dom);
			FEBiphasicSoluteDomain* pbs = dynamic_cast<FEBiphasicSoluteDomain*>(&dom);
			FETriphasicDomain*      ptd = dynamic_cast<FETriphasicDomain*     >(&dom);
			FEMultiphasicDomain*    pmd = dynamic_cast<FEMultiphasicDomain*   >(&dom);

			if      (pbd) pbd->StiffnessMatrix(LS, bsymm);
			else if (pbs) pbs->StiffnessMatrix(LS, bsymm);
			else if (ptd) ptd->StiffnessMatrix(LS, bsymm);
			else if (pmd) pmd->StiffnessMatrix(LS, bsymm);
            else if (pde) pde->StiffnessMatrix(LS);
		}
	}

	// calculate contact stiffness
	ContactStiffness(LS);

	// calculate stiffness matrices for model loads
	int nsl = fem.ModelLoads();
	for (int i = 0; i<nsl; ++i)
	{
		FEModelLoad* pml = fem.ModelLoad(i);
		if (pml->IsActive()) pml->StiffnessMatrix(LS);
	}

	// calculate nonlinear constraint stiffness
	// note that this is the contribution of the 
	// constrainst enforced with augmented lagrangian
	NonLinearConstraintStiffness(LS, tp);

	// add contributions from rigid bodies
	m_rigidSolver.StiffnessMatrix(*m_pK, tp);

	return true;
}

//-----------------------------------------------------------------------------
void FEMultiphasicSolver::GetDisplacementData(vector<double> &di, vector<double> &ui)
{
	FEModel& fem = *GetFEModel();
	int N = fem.GetMesh().Nodes(), nid, m = 0;
	zero(di);
	for (int i=0; i<N; ++i)
	{
		FENode& n = fem.GetMesh().Node(i);
		nid = n.m_ID[m_dofU[0]];
		if (nid != -1)
		{
			nid = (nid < -1 ? -nid-2 : nid);
			di[m++] = ui[nid];
			assert(m <= (int) di.size());
		}
		nid = n.m_ID[m_dofU[1]];
		if (nid != -1)
		{
			nid = (nid < -1 ? -nid-2 : nid);
			di[m++] = ui[nid];
			assert(m <= (int) di.size());
		}
		nid = n.m_ID[m_dofU[2]];
		if (nid != -1)
		{
			nid = (nid < -1 ? -nid-2 : nid);
			di[m++] = ui[nid];
			assert(m <= (int) di.size());
		}
        nid = n.m_ID[m_dofSU[0]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            di[m++] = ui[nid];
            assert(m <= (int) di.size());
        }
        nid = n.m_ID[m_dofSU[1]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            di[m++] = ui[nid];
            assert(m <= (int) di.size());
        }
        nid = n.m_ID[m_dofSU[2]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            di[m++] = ui[nid];
            assert(m <= (int) di.size());
        }
	}
}

//-----------------------------------------------------------------------------
void FEMultiphasicSolver::GetPressureData(vector<double> &pi, vector<double> &ui)
{
	FEModel& fem = *GetFEModel();
	int N = fem.GetMesh().Nodes(), nid, m = 0;
	zero(pi);
	for (int i=0; i<N; ++i)
	{
		FENode& n = fem.GetMesh().Node(i);
		nid = n.m_ID[m_dofP];
		if (nid != -1)
		{
			nid = (nid < -1 ? -nid-2 : nid);
			pi[m++] = ui[nid];
			assert(m <= (int) pi.size());
		}
        nid = n.m_ID[m_dofSP];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            pi[m++] = ui[nid];
            assert(m <= (int) pi.size());
        }
    }
}

//-----------------------------------------------------------------------------
void FEMultiphasicSolver::GetConcentrationData(vector<double> &ci, vector<double> &ui, const int sol)
{
	FEModel& fem = *GetFEModel();
	int N = fem.GetMesh().Nodes(), nid, m = 0;
	zero(ci);
	for (int i=0; i<N; ++i)
	{
		FENode& n = fem.GetMesh().Node(i);
		nid = n.m_ID[m_dofC+sol];
		if (nid != -1)
		{
			nid = (nid < -1 ? -nid-2 : nid);
			ci[m++] = ui[nid];
			assert(m <= (int) ci.size());
		}
        nid = n.m_ID[m_dofSC+sol];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            ci[m++] = ui[nid];
            assert(m <= (int) ci.size());
        }
    }
}


//! Update EAS
void FEMultiphasicSolver::UpdateEAS(vector<double>& ui)
{
	FEModel& fem = *GetFEModel();

	FEMesh& mesh = fem.GetMesh();

	// update EAS on shell domains
	for (int i = 0; i < mesh.Domains(); ++i) {
		FESSIShellDomain* sdom = dynamic_cast<FESSIShellDomain*>(&mesh.Domain(i));
		if (sdom && sdom->IsActive()) sdom->UpdateEAS(ui);
	}
}

//! Update EAS
void FEMultiphasicSolver::UpdateIncrementsEAS(vector<double>& ui, const bool binc)
{
	FEModel& fem = *GetFEModel();
	FEMesh& mesh = fem.GetMesh();

	// update EAS on shell domains
	for (int i = 0; i < mesh.Domains(); ++i) {
		FESSIShellDomain* sdom = dynamic_cast<FESSIShellDomain*>(&mesh.Domain(i));
		if (sdom && sdom->IsActive()) sdom->UpdateIncrementsEAS(ui, binc);
	}
}

//! Update the model's kinematic data. This is overriden from FEBiphasicSolver so
//! that solute data is updated
void FEMultiphasicSolver::UpdateKinematics(vector<double>& ui)
{
	// first update all solid-mechanics kinematics
	FEModel& fem = *GetFEModel();

	// get the mesh
	FEMesh& mesh = fem.GetMesh();

	// update rigid bodies
	m_rigidSolver.UpdateRigidBodies(m_Ui, ui);

	// total displacements
	vector<double> U(m_Ut.size());
	int U_size = (int)U.size();
#pragma omp parallel for
	for (int i = 0; i < U_size; ++i)
	{
		U[i] = ui[i] + m_Ui[i] + m_Ut[i];
	}

	// update flexible nodes
	// translational dofs
	scatter3(U, mesh, m_dofU[0], m_dofU[1], m_dofU[2]);
	// shell dofs
	scatter3(U, mesh, m_dofSU[0], m_dofSU[1], m_dofSU[2]);

	// make sure the boundary conditions are fullfilled
	int nbcs = fem.BoundaryConditions();
	for (int i = 0; i < nbcs; ++i)
	{
		FEBoundaryCondition& bc = *fem.BoundaryCondition(i);
		if (bc.IsActive()) bc.Update();
	}

	// enforce the linear constraints
	// TODO: do we really have to do this? Shouldn't the algorithm
	// already guarantee that the linear constraints are satisfied?
	FELinearConstraintManager& LCM = fem.GetLinearConstraintManager();
	if (LCM.LinearConstraints() > 0)
	{
		LCM.Update();
	}

	// Update the spatial nodal positions
	// Don't update rigid nodes since they are already updated
	int NN = mesh.Nodes();
#pragma omp parallel
	{
#pragma omp for
		for (int i = 0; i < NN; ++i)
		{
			FENode& node = mesh.Node(i);
			if (node.m_rid == -1) {
				node.m_rt = node.m_r0 + node.get_vec3d(m_dofU[0], m_dofU[1], m_dofU[2]);
			}
			node.m_dt = node.m_d0 + node.get_vec3d(m_dofU[0], m_dofU[1], m_dofU[2])
				- node.get_vec3d(m_dofSU[0], m_dofSU[1], m_dofSU[2]);
		}
	}

	// update nonlinear constraints (needed for updating Lagrange Multiplier)
	for (int i = 0; i < fem.NonlinearConstraints(); ++i)
	{
		FENLConstraint* nlc = fem.NonlinearConstraint(i);
		if (nlc->IsActive()) nlc->Update(m_Ui, ui);
	}
	for (int i = 0; i < fem.SurfacePairConstraints(); ++i)
	{
		FESurfacePairConstraint* spc = fem.SurfacePairConstraint(i);
		if (spc->IsActive()) spc->Update(m_Ui, ui);
	}

	// update poroelastic data
	UpdatePoro(ui);

	// update solute-poroelastic data
	UpdateSolute(ui);
}

//-----------------------------------------------------------------------------
//! Updates the poroelastic data
void FEMultiphasicSolver::UpdatePoro(vector<double>& ui)
{
	int i, n;

	FEModel& fem = *GetFEModel();
	FEMesh& mesh = fem.GetMesh();
	double dt = fem.GetTime().timeIncrement;

	// update poro-elasticity data
	for (i=0; i<mesh.Nodes(); ++i)
	{
		FENode& node = mesh.Node(i);

		// update nodal pressures
		n = node.m_ID[m_dofP];
		if (n >= 0) node.set(m_dofP, 0 + m_Ut[n] + m_Ui[n] + ui[n]);
        n = node.m_ID[m_dofSP];
        if (n >= 0) node.set(m_dofSP, 0 + m_Ut[n] + m_Ui[n] + ui[n]);
    }

	// update poro-elasticity data
	for (i=0; i<mesh.Nodes(); ++i)
	{
		FENode& node = mesh.Node(i);

		// update velocities
		vec3d vt = (node.m_rt - node.m_rp) / dt;
		node.set_vec3d(m_dofV[0], m_dofV[1], m_dofV[2], vt);
	}
}

//-----------------------------------------------------------------------------
//! Updates the solute data
void FEMultiphasicSolver::UpdateSolute(vector<double>& ui)
{
	int i, j, n;
	
	FEModel& fem = *GetFEModel();
	FEMesh& mesh = fem.GetMesh();
	double dt = fem.GetTime().timeIncrement;
	
    // get number of DOFS
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize("concentration");
    int MAX_DDOFS = fedofs.GetVariableSize("shell concentration");
    
	// update solute data
	for (i=0; i<mesh.Nodes(); ++i)
	{
		FENode& node = mesh.Node(i);
		
		// update nodal concentration
		for (j=0; j<MAX_CDOFS; ++j) {
			n = node.m_ID[m_dofC+j];
			// Force the concentrations to remain positive
			if (n >= 0) {
				double ct = 0 + m_Ut[n] + m_Ui[n] + ui[n];
				if ((ct < 0.0) && m_forcePositive && !m_clipAfter) ct = 0.0;
				node.set(m_dofC + j, ct);
			}
		}
        for (int j=0; j<MAX_DDOFS; ++j) {
            int n = node.m_ID[m_dofSC+j];
            // Force the concentrations to remain positive
            if (n >= 0) {
                double ct = 0 + m_Ut[n] + m_Ui[n] + ui[n];
                if ((ct < 0) && m_forcePositive && !m_clipAfter) ct = 0.0;
                node.set(m_dofSC + j, ct);
            }
        }
    }
}

//! Updates the current state of the model
void FEMultiphasicSolver::Update(vector<double>& ui)
{
	FEModel& fem = *GetFEModel();
	FETimeInfo& tp = fem.GetTime();
	tp.currentIteration = m_niter;

	// update EAS
	UpdateEAS(ui);
	UpdateIncrementsEAS(ui, true);

	// update kinematics
	UpdateKinematics(ui);

	// update domains 
	FEMesh& mesh = fem.GetMesh();
	for (int i = 0; i < mesh.Domains(); ++i)
	{
		FEDomain& dom = mesh.Domain(i);
		dom.IncrementalUpdate(ui, false);
	}

	// update model state
	UpdateModel();
}

void FEMultiphasicSolver::UpdateModel()
{
	// mark all free-draining surfaces
	FEModel& fem = *GetFEModel();
	for (int i = 0; i<fem.SurfacePairConstraints(); ++i)
	{
		FEContactInterface* pci = dynamic_cast<FEContactInterface*>(fem.SurfacePairConstraint(i));

		FESlidingInterface2* psi2 = dynamic_cast<FESlidingInterface2*>(pci);
		if (psi2) psi2->MarkFreeDraining();
		FESlidingInterface3* psi3 = dynamic_cast<FESlidingInterface3*>(pci);
		if (psi3) psi3->MarkAmbient();
		FESlidingInterfaceMP* psiMP = dynamic_cast<FESlidingInterfaceMP*>(pci);
		if (psiMP) psiMP->MarkAmbient();
        FESlidingInterfaceBiphasic* psib = dynamic_cast<FESlidingInterfaceBiphasic*>(pci);
        if (psib) psib->MarkFreeDraining();
		FESlidingInterfaceBiphasicMixed* psbm = dynamic_cast<FESlidingInterfaceBiphasicMixed*>(pci);
		if (psbm) psbm->MarkFreeDraining();
	}

	// Update all contact interfaces
	FENewtonSolver::UpdateModel();

	// set free-draining boundary conditions
	for (int i = 0; i<fem.SurfacePairConstraints(); ++i)
	{
		FEContactInterface* pci = dynamic_cast<FEContactInterface*>(fem.SurfacePairConstraint(i));

		FESlidingInterface2* psi2 = dynamic_cast<FESlidingInterface2*>(pci);
		if (psi2) psi2->SetFreeDraining();
		FESlidingInterface3* psi3 = dynamic_cast<FESlidingInterface3*>(pci);
		if (psi3) psi3->SetAmbient();
		FESlidingInterfaceMP* psiMP = dynamic_cast<FESlidingInterfaceMP*>(pci);
		if (psiMP) psiMP->SetAmbient();
        FESlidingInterfaceBiphasic* psib = dynamic_cast<FESlidingInterfaceBiphasic*>(pci);
        if (psib) psib->SetFreeDraining();
		FESlidingInterfaceBiphasicMixed* psbm = dynamic_cast<FESlidingInterfaceBiphasicMixed*>(pci);
		if (psbm) psbm->SetFreeDraining();
	}
    
    // make sure the prescribed BCs (fluid and solutes) are fullfilled
    int nbcs = fem.BoundaryConditions();
    for (int i = 0; i<nbcs; ++i)
    {
        FEBoundaryCondition& bc = *fem.BoundaryCondition(i);
        if (bc.IsActive()) bc.Repair();
    }   
}

//-----------------------------------------------------------------------------
//! Save data to dump file

void FEMultiphasicSolver::Serialize(DumpStream& ar)
{
	// Serialize parameters
	// (the block-split solver is not a registered class, so the original linear solver is serialized)
	if (m_blk) m_plinsolve = m_origSolver;
	FENewtonSolver::Serialize(ar);
	if (m_blk)
	{
		if (ar.IsLoading())
		{
			m_origSolver = m_plinsolve;
			m_blk->SetFull(m_origSolver);
			m_blk->Invalidate();
		}
		m_plinsolve = m_blk;
	}

	ar& m_nrhs;
	ar& m_niter;
	ar& m_nref& m_ntotref;
	ar& m_naug;
	ar& m_nreq;

	ar& m_Ut& m_Ui;

	if (ar.IsLoading())
	{
//		m_Fn.assign(m_neq, 0);
		m_Fr.assign(m_neq, 0);
//		m_Ui.assign(m_neq, 0);
	}

	// serialize rigid solver
	m_rigidSolver.Serialize(ar);
	
	if (ar.IsShallow()) return;

	ar & m_dofP & m_dofSP & m_dofC & m_dofSC;
	ar & m_ndeq & m_npeq & m_nceq;
	ar & m_nceq;

	ar & m_di & m_Di;
	ar & m_pi & m_Pi;

	ar & m_ci & m_Ci;
}

//! Calculates the contact forces
void FEMultiphasicSolver::ContactForces(FEGlobalVector& R)
{
	FEModel& fem = *GetFEModel();
	const FETimeInfo& tp = fem.GetTime();
	for (int i = 0; i < fem.SurfacePairConstraints(); ++i)
	{
		FEContactInterface* pci = dynamic_cast<FEContactInterface*>(fem.SurfacePairConstraint(i));
		if (pci->IsActive()) pci->LoadVector(R, tp);
	}
}

//! This function calculates the contact stiffness matrix
void FEMultiphasicSolver::ContactStiffness(FELinearSystem& LS)
{
	FEModel& fem = *GetFEModel();
	const FETimeInfo& tp = fem.GetTime();
	for (int i = 0; i < fem.SurfacePairConstraints(); ++i)
	{
		FEContactInterface* pci = dynamic_cast<FEContactInterface*>(fem.SurfacePairConstraint(i));
		if (pci->IsActive()) pci->StiffnessMatrix(LS, tp);
	}
}

//! calculate the nonlinear constraint forces 
void FEMultiphasicSolver::NonLinearConstraintForces(FEGlobalVector& R, const FETimeInfo& tp)
{
	FEModel& fem = *GetFEModel();
	int N = fem.NonlinearConstraints();
	for (int i = 0; i < N; ++i)
	{
		FENLConstraint* plc = fem.NonlinearConstraint(i);
		if (plc->IsActive()) plc->LoadVector(R, tp);
	}
}

//! Calculate the stiffness contribution due to nonlinear constraints
void FEMultiphasicSolver::NonLinearConstraintStiffness(FELinearSystem& LS, const FETimeInfo& tp)
{
	FEModel& fem = *GetFEModel();
	int N = fem.NonlinearConstraints();
	for (int i = 0; i < N; ++i)
	{
		FENLConstraint* plc = fem.NonlinearConstraint(i);
		if (plc->IsActive()) plc->StiffnessMatrix(LS, tp);
	}
}
