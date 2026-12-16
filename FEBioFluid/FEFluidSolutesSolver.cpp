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
#include "FEBioFluidSolutes.h"
#include "FEFluidSolutesSolver.h"
#include <algorithm>
#include <FEBioMix/FEBlockSplitSolver.h>
#include "FEFluidDomain.h"
#include "FEFluidResidualVector.h"
#include "FEFluidResistanceBC.h"
#include "FEBackFlowStabilization.h"
#include "FEFluidNormalVelocity.h"
#include "FEFluidVelocity.h"
#include "FEFluidRotationalVelocity.h"
#include "FETiedFluidInterface.h"
#include <FECore/FEModel.h>
#include <FECore/log.h>
#include <FECore/DOFS.h>
#include <assert.h>
#include <FECore/FEGlobalMatrix.h>
#include <FECore/sys.h>
#include <FEBioMech/FEBodyForce.h>
#include <FEBioMech/FEResidualVector.h>
#include <FECore/FEBoundaryCondition.h>
#include <FECore/FENodalLoad.h>
#include <FECore/FESurfaceLoad.h>
#include <FECore/FEModelLoad.h>
#include <FECore/FEAnalysis.h>
#include <FECore/FENLConstraint.h>
#include <FECore/FELinearConstraintManager.h>
#include <FECore/FELinearSystem.h>
#include "FEFluidSolutesAnalysis.h"
#include "FEFluidSolutes.h"
#include <limits>

//-----------------------------------------------------------------------------
// define the parameter list
BEGIN_FECORE_CLASS(FEFluidSolutesSolver, FENewtonSolver)
    ADD_PARAMETER(m_Vtol , "vtol"        );
    ADD_PARAMETER(m_Ftol , "ftol"        );
    ADD_PARAMETER(m_Ctol , "ctol"        );
    ADD_PARAMETER(m_Etol, FE_RANGE_GREATER_OR_EQUAL(0.0), "etol");
    ADD_PARAMETER(m_Rtol, FE_RANGE_GREATER_OR_EQUAL(0.0), "rtol");
    ADD_PARAMETER(m_rhoi , "rhoi"        );
    ADD_PARAMETER(m_pred , "predictor"   );
    ADD_PARAMETER(m_minJf, "min_volume_ratio");
    ADD_PARAMETER(m_forcePositive, "force_positive_concentrations");
    ADD_PARAMETER(m_clipAfter, "positive_after_convergence");
    ADD_PARAMETER(m_solve_strategy, "solve_strategy")->setEnums("coupled\0sequential\0");
    ADD_PARAMETER(m_maxSeqPasses, "max_sequential_passes")->SetFlags(FEParamFlag::FE_PARAM_HIDDEN);
    ADD_PARAMETER(m_blockSplit, "split_sequential_system");
    ADD_PARAMETER(m_soluteReform, "solute_reform")->setEnums("step\0pass\0adaptive\0");
    ADD_PARAMETER(m_maxSoluteLag, FE_RANGE_GREATER_OR_EQUAL(0), "solute_max_lag");
    ADD_PARAMETER(m_soluteLagIters, FE_RANGE_GREATER_OR_EQUAL(1), "solute_lag_iters");
    ADD_PARAMETER(m_soluteLagDtTol, FE_RANGE_GREATER_OR_EQUAL(0.0), "solute_lag_dt_tol");
    ADD_PARAMETER(m_flowReform, "flow_reform")->setEnums("step\0adaptive\0");
    ADD_PARAMETER(m_maxFlowLag, FE_RANGE_GREATER_OR_EQUAL(0), "flow_max_lag");
    ADD_PARAMETER(m_flowLagIters, FE_RANGE_GREATER_OR_EQUAL(1), "flow_lag_iters");
    ADD_PARAMETER(m_flowLagDtTol, FE_RANGE_GREATER_OR_EQUAL(0.0), "flow_lag_dt_tol");
    ADD_PARAMETER(m_cmin , "min_C_drop")->SetFlags(FEParamFlag::FE_PARAM_HIDDEN);
    ADD_PARAMETER(m_cmax , "min_C_rise")->SetFlags(FEParamFlag::FE_PARAM_HIDDEN);
    ADD_PARAMETER(m_cnum , "min_C_num")->SetFlags(FEParamFlag::FE_PARAM_HIDDEN);
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! FEFluidSolutesSolver Construction
//
FEFluidSolutesSolver::FEFluidSolutesSolver(FEModel* pfem) : FENewtonSolver(pfem), m_dofW(pfem), m_dofAW(pfem), m_dofEF(pfem), m_dofC(pfem)
{
    // default values
    m_Rtol = 0.001;
    m_Etol = 0.01;
    m_Vtol = 0.001;
    m_Ftol = 0.001;
    m_Ctol = 0.01;
    m_Rmin = 1.0e-20;
    m_Rmax = 0;     // not used if zero
    m_minJf = 0;    // not used if zero
    m_cmin = 0;     // not used if zero
    m_cmax = 0;     // not used if zero
    m_cnum = 1;
    
    m_nveq = 0;
    m_ndeq = 0;
    m_niter = 0;
    
    // assume non-symmetric stiffness
    m_msymm = REAL_UNSYMMETRIC;
    
    m_forcePositive = true;    // force all concentrations to remain positive
    m_clipAfter = false;       // if true, concentrations are clipped only after convergence (not during the Newton iterations)

	m_solve_strategy = SOLVE_COUPLED;
    m_maxSeqPasses = 10;
    m_blockSplit = true;
    m_soluteReform = SOLUTE_REFORM_STEP;
    m_maxSoluteLag = 10;
    m_soluteLagIters = 6;
    m_soluteLagDtTol = 0.01;
    m_flowReform = FLOW_REFORM_STEP;
    m_maxFlowLag = 10;
    m_flowLagIters = 6;
    m_flowLagDtTol = 0.01;
    m_blk = nullptr;
    m_origSolver = nullptr;

    m_rhoi = 0;
    m_pred = 0;
    
    m_sudden_C_change = false;
    
    // Preferred strategy is Broyden's method
    SetDefaultStrategy(QN_BROYDEN);
    
    // turn off checking for a zero diagonal
    CheckZeroDiagonal(false);
    
}

//-----------------------------------------------------------------------------
FEFluidSolutesSolver::~FEFluidSolutesSolver()
{
    // restore the original linear solver, which is owned by the base class
    RemoveBlockSplit();
}

//-----------------------------------------------------------------------------
//! Replace the linear solver by one that factors and solves the flow and solute
//! systems separately (sequential solve strategy only). If this is not possible
//! (e.g. symmetric matrix, iterative solver), the solver falls back to the
//! full-size system in which the inactive block is masked out.
bool FEFluidSolutesSolver::InstallBlockSplit()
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
    m_blk->SetMixturePolicy(m_flowReform == FLOW_REFORM_ADAPTIVE ? FEBlockSplitSolver::ADAPTIVE : FEBlockSplitSolver::STEP);
    m_blk->SetMixtureMaxLag(m_maxFlowLag);
    m_blk->SetMixtureMaxIterations(m_flowLagIters);
    m_blk->SetMixtureTimeStepTolerance(m_flowLagDtTol);
    m_plinsolve = m_blk;

    // the quasi-Newton strategy caches the linear solver, so make it pick up the new one
    if (m_qnstrategy) m_qnstrategy->Init();

    static const char* szpol[] = { "step", "pass", "adaptive" };
    static const char* szfpol[] = { "step", "adaptive" };
    feLogInfo("Sequential solve: flow and solute systems are factored separately (flow_reform = %s, solute_reform = %s)", szfpol[m_flowReform], szpol[m_soluteReform]);
    return true;
}

//-----------------------------------------------------------------------------
void FEFluidSolutesSolver::RemoveBlockSplit()
{
    if (m_blk == nullptr) return;
    m_plinsolve = m_origSolver;
    delete m_blk;
    m_blk = nullptr;
    m_origSolver = nullptr;
}

//-----------------------------------------------------------------------------
//! Allocates and initializes the data structures used by the FEFluidSolutesSolver
//
bool FEFluidSolutesSolver::Init()
{
    // remove the block-split solver of a previous initialization (the matrix will be recreated)
    RemoveBlockSplit();
    
    // initialize base class
    if (FENewtonSolver::Init() == false) return false;
    
    // use separate linear systems for the flow and the solutes in a sequential solve
    if (InstallBlockSplit() == false) return false;
    
    // check parameters
    if (m_Vtol <  0.0) { feLogError("vtol must be nonnegative."); return false; }
    if (m_Ftol <  0.0) { feLogError("dtol must be nonnegative."); return false; }
    if (m_Ctol <  0.0) { feLogError("ctol must be nonnegative."); return false; }
    if (m_Etol <  0.0) { feLogError("etol must be nonnegative."); return false; }
    if (m_Rtol <  0.0) { feLogError("rtol must be nonnegative."); return false; }
    
    if (m_rhoi == -1) {
        m_alphaf = m_alpham = m_gammaf = 1.0;
    }
    else if ((m_rhoi >= 0) && (m_rhoi <= 1)) {
        m_alphaf = 1.0/(1+m_rhoi);
        m_alpham = (3-m_rhoi)/(1+m_rhoi)/2;
        m_gammaf = 0.5 + m_alpham - m_alphaf;
    }
    else { feLogError("rhoi must be -1 or between 0 and 1."); return false; }
    
    // allocate vectors
    int neq = m_neq;
    m_Fr.assign(neq, 0);
    m_Ui.assign(neq, 0);
    m_Ut.assign(neq, 0);
    m_vi.assign(m_nveq,0);
    m_Vi.assign(m_nveq,0);
    m_di.assign(m_ndeq,0);
    m_Di.assign(m_ndeq,0);
    
    // get number of DOFS
    FEModel& fem = *GetFEModel();
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION));
    // allocate concentration-vectors
    m_ci.assign(MAX_CDOFS,vector<double>(0,0));
    m_Ci.assign(MAX_CDOFS,vector<double>(0,0));
    for (int i=0; i<MAX_CDOFS; ++i) {
        m_ci[i].assign(m_nceq[i], 0);
        m_Ci[i].assign(m_nceq[i], 0);
    }
    vector<int> dofs;
    for (int j=0; j<(int)m_nceq.size(); ++j) {
        if (m_nceq[j]) {
            dofs.push_back(m_dofC[j]);
        }
    }

    // we need to fill the total DOF vector m_Ut
    // TODO: I need to find an easier way to do this
    FEMesh& mesh = fem.GetMesh();
    gather(m_Ut, mesh, m_dofW[0]);
    gather(m_Ut, mesh, m_dofW[1]);
    gather(m_Ut, mesh, m_dofW[2]);
    gather(m_Ut, mesh, m_dofEF[0]);
    gather(m_Ut, mesh, dofs);

    // set flag for transient or steady-state analyses
    for (int i = 0; i<mesh.Domains(); ++i)
    {
        FEFluidDomain& dom = dynamic_cast<FEFluidDomain&>(mesh.Domain(i));
        if (fem.GetCurrentStep()->m_nanalysis == FEFluidSolutesAnalysis::STEADY_STATE)
            dom.SetSteadyStateAnalysis();
        else
            dom.SetTransientAnalysis();
    }
    
    return true;
}

//-----------------------------------------------------------------------------
//! Initialize equations
bool FEFluidSolutesSolver::InitEquations()
{
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    m_dofW.AddVariable(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::RELATIVE_FLUID_VELOCITY));
    m_dofAW.AddVariable(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::RELATIVE_FLUID_ACCELERATION));
    m_dofEF.AddVariable(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_DILATATION));
    m_dofAEF = fem.GetDOFIndex(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_DILATATION_TDERIV), 0);
    m_dofC.AddVariable(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION));
    m_dofAC = fem.GetDOFIndex(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION_TDERIV), 0);

    // Add the solution variables
    AddSolutionVariable(&m_dofW, 1, "velocity", m_Vtol);
    AddSolutionVariable(&m_dofEF, 1, "dilatation", m_Ftol);
    AddSolutionVariable(&m_dofC, 1, "concentration", m_Ctol);

    // base class initialization
    if (FENewtonSolver::InitEquations() == false) return false;
    
    // determined the nr of velocity and dilatation equations
    m_nveq = m_ndeq = 0;
    
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& n = mesh.Node(i);
        if (n.m_ID[m_dofW[0]] != -1) m_nveq++;
        if (n.m_ID[m_dofW[1]] != -1) m_nveq++;
        if (n.m_ID[m_dofW[2]] != -1) m_nveq++;
        if (n.m_ID[m_dofEF[0]] != -1) m_ndeq++;
    }
    
    // determine the nr of concentration equations
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION));
    m_nceq.assign(MAX_CDOFS, 0);
    
    // get number of DOFS
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& n = mesh.Node(i);
        for (int j=0; j<MAX_CDOFS; ++j) {
            if (n.m_ID[m_dofC[j]] != -1) m_nceq[j]++;
        }
    }

	// get the total concentration equations
	m_nseq = 0;
	for (int i = 0; i < MAX_CDOFS; ++i) m_nseq += m_nceq[i];

	// check that we are using a block scheme for sequential solves
	if ((m_solve_strategy == SOLVE_SEQUENTIAL) && (m_eq_scheme != EQUATION_SCHEME::BLOCK))
	{
		feLogWarning("You need a block solver when using the sequential solve strategy.");
		return false;
	}

    // Next, we add any Lagrange Multipliers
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

	if (m_eq_scheme == EQUATION_SCHEME::BLOCK)
	{
		// repartition the equations so that we only have two partitions,
		// one for the fluid-dilataion, and one for the solutes. 

		// fluid equations is all the rest
		int nfeq = m_neq - m_nseq;

		// create the new partitions
		// Note that this assumes that the solute equations are always last!
		vector<int> p = { nfeq, m_nseq };
		SetPartitions(p);
	}

    // identify the solute equations
    BuildSoluteEquationFlags();

    return true;
}

//-----------------------------------------------------------------------------
//! Flag all equations (free or prescribed) associated with solute concentrations
void FEFluidSolutesSolver::BuildSoluteEquationFlags()
{
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    m_bsoleq.assign(m_neq, false);
    const int nc = (int)m_dofC.Size();
    for (int i = 0; i < mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        for (int j = 0; j < nc; ++j)
        {
            int id = node.m_ID[m_dofC[j]];
            int eq = (id >= 0 ? id : (id < -1 ? -id - 2 : -1));
            if ((eq >= 0) && (eq < m_neq)) m_bsoleq[eq] = true;
        }
    }
}

//-----------------------------------------------------------------------------
//! Clip negative nodal concentrations to zero once, after the (sequential) Newton
//! iterations have converged (option positive_after_convergence). The Newton iterations
//! themselves are not altered, so the line search sees the true Newton direction.
void FEFluidSolutesSolver::ClipConcentrationsAfterConvergence()
{
    if (!m_clipAfter) return;
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION));
    int nclip = 0;
    double cmin = 0.0;
    for (int i = 0; i < mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        for (int j = 0; j < MAX_CDOFS; ++j)
        {
            int n = node.m_ID[m_dofC[j]];
            if ((n >= 0) && (m_Ut[n] + m_Ui[n] < 0.0))
            {
                cmin = std::min(cmin, m_Ut[n] + m_Ui[n]);
                m_Ui[n] = -m_Ut[n];
                nclip++;
            }
        }
    }
    if (nclip > 0)
    {
        // push the clipped values to the nodes and update the time derivatives
        vector<double> zero_ui(m_neq, 0.0);
        Update(zero_ui);
        feLog("\n*** Clipped %d negative concentrations to zero after convergence (minimum value %g).\n", nclip, cmin);
    }
}

//-----------------------------------------------------------------------------
//! When negative concentrations are clipped to zero at the nodes (m_forcePositive),
//! the accumulated increment m_Ui must be adjusted accordingly. Otherwise the solver's
//! total solution vector (m_Ut + m_Ui) drifts away from the nodal values used to
//! evaluate the residual and the time derivatives.
void FEFluidSolutesSolver::ClipAccumulatedConcentrations()
{
    if ((m_forcePositive == false) || m_clipAfter) return;
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    const int nc = (int)m_dofC.Size();
    for (int i = 0; i < mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        for (int j = 0; j < nc; ++j)
        {
            int n = node.m_ID[m_dofC[j]];
            if ((n >= 0) && (m_Ut[n] + m_Ui[n] < 0.0)) m_Ui[n] = -m_Ut[n];
        }
    }
}

//-----------------------------------------------------------------------------
void FEFluidSolutesSolver::GetVelocityData(vector<double> &vi, vector<double> &ui)
{
    FEModel& fem = *GetFEModel();
    int N = fem.GetMesh().Nodes(), nid, m = 0;
    zero(vi);
    for (int i=0; i<N; ++i)
    {
        FENode& n = fem.GetMesh().Node(i);
        nid = n.m_ID[m_dofW[0]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            vi[m++] = ui[nid];
            assert(m <= (int) vi.size());
        }
        nid = n.m_ID[m_dofW[1]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            vi[m++] = ui[nid];
            assert(m <= (int) vi.size());
        }
        nid = n.m_ID[m_dofW[2]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            vi[m++] = ui[nid];
            assert(m <= (int) vi.size());
        }
    }
}

//-----------------------------------------------------------------------------
void FEFluidSolutesSolver::GetDilatationData(vector<double> &ei, vector<double> &ui)
{
    FEModel& fem = *GetFEModel();
    int N = fem.GetMesh().Nodes(), nid, m = 0;
    zero(ei);
    for (int i=0; i<N; ++i)
    {
        FENode& n = fem.GetMesh().Node(i);
        nid = n.m_ID[m_dofEF[0]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            ei[m++] = ui[nid];
            assert(m <= (int) ei.size());
        }
    }
}

//-----------------------------------------------------------------------------
void FEFluidSolutesSolver::GetConcentrationData(vector<double> &ci, vector<double> &ui, const int sol)
{
    FEModel& fem = *GetFEModel();
    int N = fem.GetMesh().Nodes(), nid, m = 0;
    zero(ci);
    for (int i=0; i<N; ++i)
    {
        FENode& n = fem.GetMesh().Node(i);
        nid = n.m_ID[m_dofC[sol]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            ci[m++] = ui[nid];
            assert(m <= (int) ci.size());
        }
    }
}

//-----------------------------------------------------------------------------
//! Update the kinematics of the model, such as nodal positions, velocities,
//! accelerations, etc.
void FEFluidSolutesSolver::UpdateKinematics(vector<double>& ui)
{
    // get the mesh
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    
    // update nodes
    vector<double> U(m_Ut.size());
    for (size_t i=0; i<m_Ut.size(); ++i) U[i] = ui[i] + m_Ui[i] + m_Ut[i];
    
    scatter(U, mesh, m_dofW[0]);
    scatter(U, mesh, m_dofW[1]);
    scatter(U, mesh, m_dofW[2]);
    scatter(U, mesh, m_dofEF[0]);
    
    // get number of DOFS
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION));
    
    // update solute data
    int nssd = 0, nssr = 0;
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);

        // update nodal concentration
        for (int j=0; j<MAX_CDOFS; ++j) {
            int n = node.m_ID[m_dofC[j]];
            // Force the concentrations to remain positive
            if (n >= 0) {
                double ct = 0 + m_Ut[n] + m_Ui[n] + ui[n];
                if ((ct < 0.0) && m_forcePositive && !m_clipAfter) ct = 0.0;
                double cp = node.get_prev(m_dofC[j]);
                if ((m_cmin > 0) && (node.get_bc(m_dofC[j]) == DOF_OPEN) && (cp - ct >= m_cmin))
                    nssd++;
                if ((m_cmax > 0) && (node.get_bc(m_dofC[j]) == DOF_OPEN) && (ct - cp >= m_cmax))
                    nssr++;
                node.set(m_dofC[j], ct);
            }
        }
    }
    
    if (nssd >= m_cnum) m_sudden_C_change = true;
    if (nssr >= m_cnum) m_sudden_C_change = true;

    // force dilatations to remain greater than -1
    if (m_minJf > 0) {
        const int NN = mesh.Nodes();
        for (int i=0; i<NN; ++i)
        {
            FENode& node = mesh.Node(i);
            if (node.get(m_dofEF[0]) <= -1.0)
                node.set(m_dofEF[0], m_minJf - 1.0);
        }
    }
    
    // make sure the prescribed velocities are fulfilled
    int nvel = fem.BoundaryConditions();
    for (int i=0; i<nvel; ++i)
    {
        FEBoundaryCondition& bc = *fem.BoundaryCondition(i);
        if (bc.IsActive() && HasActiveDofs(bc.GetDofList())) bc.Update();
    }
    
    // prescribe DOFs for specialized surface loads
/*    int nsl = fem.ModelLoads();
    for (int i=0; i<nsl; ++i)
    {
        FEModelLoad& pml = *fem.ModelLoad(i);
        if (pml.IsActive()) pml.Update();
    }*/
    
    // enforce the linear constraints
    // TODO: do we really have to do this? Shouldn't the algorithm
    // already guarantee that the linear constraints are satisfied?
    FELinearConstraintManager& LCM = fem.GetLinearConstraintManager();
    if (LCM.LinearConstraints() > 0)
    {
        LCM.Update();
    }
    
    // update time derivatives of velocity and dilatation
    // for dynamic simulations
    FEAnalysis* pstep = fem.GetCurrentStep();
    if (pstep->m_nanalysis == FEFluidSolutesAnalysis::DYNAMIC)
    {
        int N = mesh.Nodes();
        double dt = fem.GetTime().timeIncrement;
        double cgi = 1 - 1.0/m_gammaf;
        for (int i=0; i<N; ++i)
        {
            FENode& n = mesh.Node(i);
            
            // velocity time derivative
            vec3d vft = n.get_vec3d(m_dofW[0], m_dofW[1], m_dofW[2]);
            vec3d vfp = n.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2]);
            vec3d aft = n.get_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
            vec3d afp = n.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
            aft = afp*cgi + (vft - vfp)/(m_gammaf*dt);
            n.set_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2], aft);
            
            // dilatation time derivative
            double eft = n.get(m_dofEF[0]);
            double efp = n.get_prev(m_dofEF[0]);
            double aefp = n.get_prev(m_dofAEF);
            double aeft = aefp*cgi + (eft - efp)/(m_gammaf*dt);
            n.set(m_dofAEF, aeft);
            
            // concentration time derivative
            // update nodal concentration
            for (int j=0; j<MAX_CDOFS; ++j) {
                int k = n.m_ID[m_dofC[j]];
                // Force the concentrations to remain positive
                if (k >= 0) {
                    double ct = n.get(m_dofC[j]);
                    double cp = n.get_prev(m_dofC[j]);
                    double acp = n.get_prev(m_dofAC+j);
                    double act = acp*cgi + (ct - cp)/(m_gammaf*dt);
                    n.set(m_dofC[j], ct);
                    n.set(m_dofAC + j, act);
                }
            }
        }
    }
}

//-----------------------------------------------------------------------------
void FEFluidSolutesSolver::Update2(const vector<double>& ui)
{
    // get the mesh
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    
    // update nodes
    vector<double> U(m_Ut.size());
    for (size_t i = 0; i<m_Ut.size(); ++i) U[i] = ui[i] + m_Ui[i] + m_Ut[i];
    
    scatter(U, mesh, m_dofW[0]);
    scatter(U, mesh, m_dofW[1]);
    scatter(U, mesh, m_dofW[2]);
    scatter(U, mesh, m_dofEF[0]);
    
    // get number of DOFS
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION));
    
    // update solute data
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        
        // update nodal concentration
        for (int j=0; j<MAX_CDOFS; ++j) {
            int n = node.m_ID[m_dofC[j]];
            // Force the concentrations to remain positive
            if (n >= 0) {
                double ct = 0 + m_Ut[n] + m_Ui[n] + ui[n];
                if ((ct < 0.0) && m_forcePositive && !m_clipAfter) ct = 0.0;
                node.set(m_dofC[j], ct);
            }
        }
    }
    
    // Update the prescribed nodes
    for (int i = 0; i<mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        if (node.m_rid == -1)
        {
            vec3d dv(0, 0, 0);
            for (int j = 0; j < node.m_ID.size(); ++j)
            {
                int nj = -node.m_ID[j] - 2; if (nj >= 0) node.set(j, node.get(j) + ui[nj]);
            }
        }
    }
    
    // update model state
    GetFEModel()->Update();
}

//-----------------------------------------------------------------------------
//! Updates the current state of the model
void FEFluidSolutesSolver::Update(vector<double>& ui)
{
    FEModel& fem = *GetFEModel();
    FETimeInfo& tp = fem.GetTime();
    tp.currentIteration = m_niter;
    
    // update kinematics
    UpdateKinematics(ui);
    
    // update model state
    UpdateModel();
}

//-----------------------------------------------------------------------------
bool FEFluidSolutesSolver::InitStep(double time)
{
    FEModel& fem = *GetFEModel();
    
    // set time integration parameters
    FETimeInfo& tp = fem.GetTime();
    tp.alphaf = m_alphaf;
    tp.alpham = m_alpham;
    tp.gamma = m_gammaf;
    
    // evaluate load curve values at current (or intermediate) time
    double t = tp.currentTime;
    double dt = tp.timeIncrement;
    double ta = (t > 0) ? t - (1-m_alphaf)*dt : m_alphaf*dt;
    
    return FESolver::InitStep(ta);
}

//-----------------------------------------------------------------------------
//! Prepares the data for the first BFGS-iteration.
void FEFluidSolutesSolver::PrepStep()
{
    FEModel& fem = *GetFEModel();
    // get number of DOFS
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION));

    FETimeInfo& tp = fem.GetTime();
    double dt = tp.timeIncrement;
    tp.currentIteration = m_niter;
    
    // zero total DOFs
    zero(m_Ui);
    zero(m_Vi);
    zero(m_Di);
    for (int j=0; j<(int)m_nceq.size(); ++j) if (m_nceq[j]) zero(m_Ci[j]);
    
    // store previous mesh state
    // we need them for strain and acceleration calculations
    FEMesh& mesh = fem.GetMesh();
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& ni = mesh.Node(i);
        ni.m_rp = ni.m_rt = ni.m_r0;
        ni.m_dp = ni.m_dt = ni.m_d0;
        ni.UpdateValues();
        
        switch (m_pred) {
            case 0:
            {
                // initial guess at start of new time step (default)
                vec3d afp = ni.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
                ni.set_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2], afp*(m_gammaf-1)/m_gammaf);
                ni.set(m_dofAEF, ni.get_prev(m_dofAEF)*(m_gammaf-1)/m_gammaf);
                // update nodal concentration
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofAC+j, ni.get_prev(m_dofAC+j)*(m_gammaf-1)/m_gammaf);
            }
                break;
                
            case 1:
            {
                // initial guess at start of new time step (Zero Ydot)
                ni.set_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2], vec3d(0,0,0));
                ni.set(m_dofAEF, 0);
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofAC+j, 0);

                vec3d vfp = ni.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2]);
                vec3d afp = ni.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
                ni.set_vec3d(m_dofW[0], m_dofW[1], m_dofW[2], vfp + afp*dt*(1-m_gammaf)*m_alphaf);
                ni.set(m_dofEF[0], ni.get_prev(m_dofEF[0]) + ni.get_prev(m_dofAEF)*dt*(1-m_gammaf)*m_alphaf);
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofC[j], ni.get_prev(m_dofC[j]) + ni.get_prev(m_dofAC+j)*dt*(1-m_gammaf)*m_alphaf);
            }
                break;
                
            case 2:
            {
                // initial guess at start of new time step (Same Ydot)
                vec3d afp = ni.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
                ni.set_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2], afp);
                ni.set(m_dofAEF, ni.get_prev(m_dofAEF));
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofAC+j, ni.get_prev(m_dofAC+j));

                vec3d vfp = ni.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2]);
                ni.set_vec3d(m_dofW[0], m_dofW[1], m_dofW[2], vfp + afp*dt);
                ni.set(m_dofEF[0], ni.get_prev(m_dofEF[0]) + ni.get_prev(m_dofAEF)*dt);
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofC[j], ni.get_prev(m_dofC[j]) + ni.get_prev(m_dofAC+j)*dt);
            }
                break;
                
            default:
                break;
        }
    }
    
    // apply prescribed velocities
    // we save the prescribed velocity increments in the ui vector
    vector<double>& ui = m_ui;
    zero(ui);
    int nbc = fem.BoundaryConditions();
    for (int i=0; i<nbc; ++i)
    {
        FEBoundaryCondition& bc = *fem.BoundaryCondition(i);
        if (bc.IsActive() && HasActiveDofs(bc.GetDofList())) bc.PrepStep(ui);
    }
    
    // apply prescribed DOFs for specialized surface loads
    int nsl = fem.ModelLoads();
    for (int i = 0; i < nsl; ++i)
    {
        FEModelLoad& pml = *fem.ModelLoad(i);
        if (pml.IsActive()) pml.PrepStep();
    }

    // initialize material point data
    // NOTE: do this before the stresses are updated
    // TODO: does it matter if the stresses are updated before
    //       the material point data is initialized
    // update domain data
    for (int i=0; i<mesh.Domains(); ++i) mesh.Domain(i).PreSolveUpdate(tp);
    
    // update model state
    UpdateModel();

    // see if we need to do contact augmentations
    m_baugment = false;
    for (int i = 0; i<fem.SurfacePairConstraints(); ++i)
    {
        FEContactInterface& ci = dynamic_cast<FEContactInterface&>(*fem.SurfacePairConstraint(i));
        if (ci.IsActive() && (ci.m_laugon == FECore::AUGLAG_METHOD)) m_baugment = true;
    }
    
    // see if we have to do nonlinear constraint augmentations
    if (fem.NonlinearConstraints() != 0) m_baugment = true;
}

//-----------------------------------------------------------------------------
bool FEFluidSolutesSolver::Quasin()
{
    FEModel& fem = *GetFEModel();
    // convergence norms
    double    normR1;        // residual norm
    double    normE1;        // energy norm
    double    normV;        // velocity norm
    double    normv;        // velocity increment norm
    double    normRi = 0;    // initial residual norm
    double    normVi = 0;    // initial velocity norm
    double    normEi = 0; // initial energy norm
    double    normEm = 0;    // max energy norm
    double    normDi = 0;    // initial dilatation norm
    double    normD;        // current dilatation norm
    double    normd;        // incremement dilatation norm
    
    // get number of DOFS
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioFluidSolutes::GetVariableName(FEBioFluidSolutes::FLUID_CONCENTRATION));
    
    // solute convergence data
    vector<double>    normCi(MAX_CDOFS);    // initial concentration norm
    vector<double>    normC(MAX_CDOFS);    // current concentration norm
    vector<double>    normc(MAX_CDOFS);    // incremement concentration norm
    
    // Get the current step
    FEAnalysis* pstep = fem.GetCurrentStep();
    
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
    
    // Init QN method
    if (QNInit() == false) return false;

    // reforms of the stiffness matrix from here on are reforms in the middle of the time step
    if (m_blk) m_blk->BeginIterations();

	// this flag indicates whether the velocity has converged for a sequential solve
	// (This is not used for a coupled solve.)
	bool vel_converged = false;

    // data for the staggered (velocity <-> solute) passes of a sequential solve
    const bool bseq = (m_solve_strategy == SOLVE_SEQUENTIAL);
    int niterPrev = 0;          // iterations of previous passes (sequential solve)
    if (bseq && ((int)m_bsoleq.size() != m_neq)) BuildSoluteEquationFlags();
    int nvelPass = 1;           // number of velocity passes in this time step
    double normRv0 = 0.0;       // (squared) velocity residual norm at the start of the solute pass
    double normRv = 0.0;        // (squared) velocity residual norm during the solute pass

    // The velocity residual depends on the solutes only if osmotic effects are included
    // ("include osmosis" = dms) in at least one fluid-solutes material. (When dms is off, the
    // momentum balance, body forces, and fluid pressure BC are all independent of the solutes.)
    // Only then do we need to check whether the solute pass altered the flow; otherwise
    // round-off differences between residual evaluations could trigger needless extra passes.
    bool bflowCoupled = false;
    if (bseq) {
        for (int i = 0; i < fem.Materials(); ++i) {
            FEFluidSolutes* pfs = dynamic_cast<FEFluidSolutes*>(fem.GetMaterial(i));
            if (pfs && pfs->m_diffMtmSupp) { bflowCoupled = true; break; }
        }
    }

    // loop until converged or when max nr of reformations reached
    bool bconv = false; // convergence flag
    do
    {
        feLog(" %d\n", m_niter+1);

        // assume we'll converge.
        bconv = true;

		// for sequential solve, we set one of the residual components to zero
		if (bseq)
		{
			for (int i = 0; i < m_neq; ++i)
			{
				// velocity pass: zero the solute residual; solute pass: zero the velocity residual
				if (m_bsoleq[i] != vel_converged) m_R0[i] = 0.0;
			}
		}

        // solve the equations (solution stored in m_ui)
        SolveEquations(m_ui, m_R0);

        // For a sequential solve, zero the increments of the inactive block before the
        // line search, so that the state at which the residual is evaluated only reflects
        // the unknowns being solved for in this pass.
        if (bseq)
        {
            for (int i = 0; i < m_neq; ++i)
                if (m_bsoleq[i] != vel_converged) m_ui[i] = 0.0;
        }

        // perform the line search (returns line search factor)
        double s = DoLineSearch();

		// for sequential solve, we set one of the residual components to zero
		if (bseq)
		{
			if (vel_converged == false)
			{
				// zero the solute residual
				for (int i = 0; i < m_neq; ++i) if (m_bsoleq[i]) m_R1[i] = 0.0;
			}
			else
			{
                // keep track of the velocity residual, which may change during the
                // solute pass if the flow is coupled to the solutes
                normRv = 0.0;
                for (int i = 0; i < m_neq; ++i) if (!m_bsoleq[i]) normRv += m_R1[i] * m_R1[i];

				// zero the velocity residual
				for (int i = 0; i < m_neq; ++i) if (!m_bsoleq[i]) m_R1[i] = 0.0;

                // if solving sequentially with ctol = 0, ignore solute residual
                if (m_Ctol == 0) {
                    // zero the solute residual
                    for (int i = 0; i < m_neq; ++i) if (m_bsoleq[i]) m_R1[i] = 0.0;
                }
			}
		}

        // extract the velocity and dilatation increments
        GetVelocityData(m_vi, m_ui);
        GetDilatationData(m_di, m_ui);
        
        // set initial convergence norms
        if (m_niter == 0)
        {
            normRi = fabs(m_R0*m_R0);
            normEi = fabs(m_ui*m_R0);
            normVi = fabs(m_vi*m_vi);
            normDi = fabs(m_di*m_di);
            normEm = normEi;
        }
        
        // calculate norms
        // update all degrees of freedom
        for (int i=0; i<m_neq; ++i) m_Ui[i] += s*m_ui[i];

        // keep the accumulated increments consistent with clipped nodal concentrations
        ClipAccumulatedConcentrations();

        // update velocities
        for (int i = 0; i<m_nveq; ++i) m_Vi[i] += s*m_vi[i];
        
        // update dilatations
        for (int i = 0; i<m_ndeq; ++i) m_Di[i] += s*m_di[i];
        
        // calculate the norms
        normR1 = m_R1*m_R1;
        normv  = (m_vi*m_vi)*(s*s);
        normV  = m_Vi*m_Vi;
        normd  = (m_di*m_di)*(s*s);
        normD  = m_Di*m_Di;
        normE1 = s*fabs(m_ui*m_R1);
        
        // check for nans
        if (ISNAN(normR1)) throw NANInResidualDetected();
        
        // check residual norm
        if ((m_Rtol > 0) && (normR1 > m_Rtol*normRi)) bconv = false;
        
        // check velocity norm
        if ((m_Vtol > 0) && (normv  > (m_Vtol*m_Vtol)*normV )) bconv = false;
        
        // check dilatation norm
        if ((m_Ftol > 0) && (normd  > (m_Ftol*m_Ftol)*normD )) bconv = false;
        
        // check energy norm
        if ((m_Etol > 0) && (normE1 > m_Etol*normEi)) bconv = false;
        
        // check linestep size
        if ((m_lineSearch->m_LStol > 0) && (s < m_lineSearch->m_LSmin)) bconv = false;
        
        // check energy divergence
        //Changed to be like solid solver
        /*
        if (m_bdivreform)
        {
            if (normE1 > normEm) bconv = false;
        }*/
        if (normE1 > normEm) bconv = false;
        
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
        feLog("\tconvergence norms :     INITIAL         CURRENT         REQUIRED\n");
        feLog("\t   residual         %15le %15le %15le \n", normRi, normR1, m_Rtol*normRi);
        feLog("\t   energy           %15le %15le %15le \n", normEi, normE1, m_Etol*normEi);
        feLog("\t   velocity         %15le %15le %15le \n", normVi, normv ,(m_Vtol*m_Vtol)*normV );
        feLog("\t   dilatation       %15le %15le %15le \n", normDi, normd ,(m_Ftol*m_Ftol)*normD );
        for (int j = 0; j<(int)m_nceq.size(); ++j) {
            if (m_nceq[j])
                feLog("\t solute %d concentration %15le %15le %15le\n", j+1, normCi[j], normc[j] ,(m_Ctol*m_Ctol)*normC[j] );
        }

        // see if we may have a small residual
        if ((bconv == false) && (normR1 < m_Rmin))
        {
            // check for almost zero-residual on the first iteration
            // this might be an indication that there is no force on the system
            feLogWarning("No force acting on the system.");
            bconv = true;
        }
        
        // see if we have exceeded the max residual
        if ((bconv == false) && (m_Rmax > 0) && (normR1 >= m_Rmax))
        {
            // doesn't look like we're getting anywhere, so let's retry the time step
            throw MaxResidualError();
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
                normVi = normv;
                normDi = normd;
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

		if (bconv && bseq)
		{
			if (vel_converged == false)
			{
                // If this is a repeated velocity pass that converged on its first iteration,
                // the flow was not altered appreciably by the last solute pass, so the
                // staggered scheme has converged.
                if ((nvelPass > 1) && (m_niter == 0))
                {
                    feLog("\n*** Velocity unchanged after solute update. Sequential solve converged.\n");
                }
                else
                {
                    // report the number of iterations of this flow pass (used by flow_reform=adaptive)
                    if (m_blk) m_blk->NoteMixtureIterations(m_niter + 1);
                    vel_converged = true;
                    bconv = false;
                    m_qnstrategy->m_nups = 0;
                    niterPrev += m_niter + 1;
                    m_niter = -1;
                    Residual(m_R0);
                    normRv0 = 0.0;
                    for (int i = 0; i < m_neq; ++i) if (!m_bsoleq[i]) normRv0 += m_R0[i] * m_R0[i];
                    normRv = normRv0;
                    feLog("\n*** Velocity converged. Now solving for solutes.\n");
                    if (m_blk)
                    {
                        // from now on, only the solute system is solved
                        m_blk->SetMode(FEBlockSplitSolver::SOLUTE);
                        
                        // evaluate the solute tangent at the converged flow state
                        if (m_soluteReform == SOLUTE_REFORM_PASS)
                        {
                            if (ReformStiffness() == false) return false;
                        }
                    }
                }
			}
            else
            {
                // The solutes have converged. Check whether the solute update has altered the
                // velocity residual (e.g., when osmosis is included, or when a fluid pressure
                // boundary condition depends on the solute concentrations). If so, the
                // velocity must be solved for again.
                const double rtolv = 1e-6;
                if (m_blk) m_blk->NoteSoluteIterations(m_niter + 1);
                if (bflowCoupled && (normRv > normRv0*(1.0 + rtolv) + m_Rmin))
                {
                    if (nvelPass >= m_maxSeqPasses)
                    {
                        feLogWarning("Sequential solve: velocity and solutes failed to converge after %d passes.", nvelPass);
                        bconv = false;
                        break;
                    }
                    vel_converged = false;
                    if (m_blk) m_blk->SetMode(FEBlockSplitSolver::MIXTURE);
                    bconv = false;
                    m_qnstrategy->m_nups = 0;
                    niterPrev += m_niter + 1;
                    m_niter = -1;
                    nvelPass++;
                    Residual(m_R0);
                    feLog("\n*** Solute update altered the flow. Solving for velocity again (pass %d).\n", nvelPass);
                }
            }
		}
        
        // check for sudden solute concentration change
        if (bconv && m_sudden_C_change) {
            m_sudden_C_change = false;
            throw ConcentrationChangeDetected();
        }
        else m_sudden_C_change = false;

        // increase iteration number
        m_niter++;
        
        // do minor iterations callbacks
        fem.DoCallback(CB_MINOR_ITERS);
    }
    while (bconv == false);

    // notify that the quasi-Newton loop has finished (used by e.g. the stiffness diagnostic)
    // include the iterations of all the passes of a sequential solve in the iteration count
    m_niter += niterPrev;

    GetFEModel()->DoCallback(CB_QUASIN_CONVERGED);
    
    // if converged we update the total velocities
    if (bconv)
    {
        ClipConcentrationsAfterConvergence();
        m_Ut += m_Ui;
        zero(m_Ui);
    }
    
    return bconv;
}

//-----------------------------------------------------------------------------
//! Linear system used for sequential solves. It drops the coupling block that
//! links the velocity/dilatation equations to the solute unknowns, so that the
//! assembled matrix is block lower-triangular:
//!   [ K_vv   0   ] [dv]   [R_v]
//!   [ K_cv  K_cc ] [dc] = [R_c]
//! The velocity phase (R_c = 0) then yields dv = K_vv^-1 R_v exactly, and the solute
//! phase (R_v = 0) yields dv = 0 and dc = K_cc^-1 R_c, whether or not osmosis is included.
//! Any coupling of the flow to the solutes is resolved by the outer staggered iterations
//! in Quasin().
class FEFluidSolutesSequentialLinearSystem : public FELinearSystem
{
public:
    FEFluidSolutesSequentialLinearSystem(FEModel* fem, FEGlobalMatrix& K, vector<double>& F, vector<double>& u, bool bsymm, const vector<bool>& bsoleq)
    : FELinearSystem(fem, K, F, u, bsymm), m_bsoleq(bsoleq) {}

    void Assemble(const FEElementMatrix& ke) override
    {
        const vector<int>& lmi = ke.RowIndices();
        const vector<int>& lmj = ke.ColumnsIndices();
        const int nr = (int)lmi.size();
        const int nc = (int)lmj.size();

        // check if this element matrix has any velocity-solute coupling terms
        bool bcoupled = false;
        for (int i = 0; (i < nr) && !bcoupled; ++i) {
            int I = Equation(lmi[i]);
            if ((I < 0) || IsSolute(I)) continue;
            for (int j = 0; j < nc; ++j) {
                int J = Equation(lmj[j]);
                if ((J >= 0) && IsSolute(J) && (ke[i][j] != 0.0)) { bcoupled = true; break; }
            }
        }
        if (!bcoupled) { FELinearSystem::Assemble(ke); return; }

        // zero the coupling terms and assemble
        FEElementMatrix kf(ke);
        for (int i = 0; i < nr; ++i) {
            int I = Equation(lmi[i]);
            if ((I < 0) || IsSolute(I)) continue;
            for (int j = 0; j < nc; ++j) {
                int J = Equation(lmj[j]);
                if ((J >= 0) && IsSolute(J)) kf[i][j] = 0.0;
            }
        }
        FELinearSystem::Assemble(kf);
    }

private:
    static int Equation(int id) { return (id >= 0 ? id : (id < -1 ? -id - 2 : -1)); }
    bool IsSolute(int eq) const { return (eq < (int)m_bsoleq.size()) && m_bsoleq[eq]; }

private:
    const vector<bool>& m_bsoleq;
};

//-----------------------------------------------------------------------------
bool FEFluidSolutesSolver::StiffnessMatrix()
{
    if (m_solve_strategy == SOLVE_SEQUENTIAL)
    {
        if ((int)m_bsoleq.size() != m_neq) BuildSoluteEquationFlags();
        FEFluidSolutesSequentialLinearSystem LS(GetFEModel(), *m_pK, m_Fd, m_ui, (m_msymm == REAL_SYMMETRIC), m_bsoleq);
        return StiffnessMatrix(LS);
    }
    return FENewtonSolver::StiffnessMatrix();
}

//-----------------------------------------------------------------------------
//! Calculates global stiffness matrix.

bool FEFluidSolutesSolver::StiffnessMatrix(FELinearSystem& LS)
{
    FEModel& fem = *GetFEModel();
    
    const FETimeInfo& tp = fem.GetTime();
    
    // get the mesh
    FEMesh& mesh = fem.GetMesh();
    
    // calculate the stiffness matrix for each domain
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEFluidDomain& dom = dynamic_cast<FEFluidDomain&>(mesh.Domain(i));
        dom.StiffnessMatrix(LS);
    }
    
    // calculate the body force stiffness matrix for each domain
    int NBL = fem.ModelLoads();
    for (int j = 0; j<NBL; ++j)
    {
        FEBodyForce* pbf = dynamic_cast<FEBodyForce*>(fem.ModelLoad(j));
        if (pbf && pbf->IsActive())
        {
            for (int i = 0; i<pbf->Domains(); ++i)
            {
                FEFluidDomain& dom = dynamic_cast<FEFluidDomain&>(*pbf->Domain(i));
                dom.BodyForceStiffness(LS, *pbf);
            }
        }
    }
    
    // calculate contact stiffness
    ContactStiffness(LS);
    
    // calculate stiffness matrix due to model loads
    int nsl = fem.ModelLoads();
    for (int i=0; i<nsl; ++i)
    {
        FEModelLoad* pml = fem.ModelLoad(i);
        if (pml->IsActive()) pml->StiffnessMatrix(LS);
        //        if (pml->IsActive() && HasActiveDofs(pml->GetDofList())) pml->StiffnessMatrix(LS);
    }

    // Add mass matrix
    // loop over all domains
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEFluidDomain& dom = dynamic_cast<FEFluidDomain&>(mesh.Domain(i));
        dom.MassMatrix(LS);
    }
    
    // calculate nonlinear constraint stiffness
    // note that this is the contribution of the
    // constraints enforced with augmented lagrangian
    NonLinearConstraintStiffness(LS, tp);
    
    return true;
}

//-----------------------------------------------------------------------------
//! Calculate the stiffness contribution due to nonlinear constraints
void FEFluidSolutesSolver::NonLinearConstraintStiffness(FELinearSystem& LS, const FETimeInfo& tp)
{
    FEModel& fem = *GetFEModel();
    
    int N = fem.NonlinearConstraints();
    for (int i=0; i<N; ++i)
    {
        FENLConstraint* plc = fem.NonlinearConstraint(i);
        if (plc->IsActive()) plc->StiffnessMatrix(LS, tp);
    }
}

//-----------------------------------------------------------------------------
//! This function calculates the contact stiffness matrix

void FEFluidSolutesSolver::ContactStiffness(FELinearSystem& LS)
{
    FEModel& fem = *GetFEModel();
    
    const FETimeInfo& tp = fem.GetTime();
    for (int i = 0; i<fem.SurfacePairConstraints(); ++i)
    {
        FEContactInterface* pci = dynamic_cast<FEContactInterface*>(fem.SurfacePairConstraint(i));
        if (pci->IsActive()) pci->StiffnessMatrix(LS, tp);
    }
}

//-----------------------------------------------------------------------------
//! Calculates the contact forces
void FEFluidSolutesSolver::ContactForces(FEGlobalVector& R)
{
    FEModel& fem = *GetFEModel();
    
    const FETimeInfo& tp = fem.GetTime();
    for (int i = 0; i<fem.SurfacePairConstraints(); ++i)
    {
        FEContactInterface* pci = dynamic_cast<FEContactInterface*>(fem.SurfacePairConstraint(i));
        if (pci->IsActive()) pci->LoadVector(R, tp);
    }
}

//-----------------------------------------------------------------------------
//! calculates the residual vector
//! Note that the concentrated nodal forces are not calculated here.
//! This is because they do not depend on the geometry
//! so we only calculate them once (in Quasin) and then add them here.

bool FEFluidSolutesSolver::Residual(vector<double>& R)
{
    FEModel& fem = *GetFEModel();
    
    // get the time information
    const FETimeInfo& tp = fem.GetTime();
    
    // initialize residual
    zero(R);
    
    // zero nodal reaction forces
    zero(m_Fr);
    
    // setup the global vector
    FEResidualVector RHS(fem, R, m_Fr);
    
    // get the mesh
    FEMesh& mesh = fem.GetMesh();
    
    // calculate the internal (stress) forces
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEFluidDomain& dom = dynamic_cast<FEFluidDomain&>(mesh.Domain(i));
        dom.InternalForces(RHS);
    }
    
    // calculate the body forces
    for (int j = 0; j<fem.ModelLoads(); ++j)
    {
        FEBodyForce* pbf = dynamic_cast<FEBodyForce*>(fem.ModelLoad(j));
        if (pbf && pbf->IsActive())
        {
            for (int i = 0; i<pbf->Domains(); ++i)
            {
                FEFluidDomain& dom = dynamic_cast<FEFluidDomain&>(*pbf->Domain(i));
                dom.BodyForce(RHS, *pbf);
            }
        }
    }
    
    // calculate inertial forces
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEFluidDomain& dom = dynamic_cast<FEFluidDomain&>(mesh.Domain(i));
        dom.InertialForces(RHS);
    }
    
    // calculate contact forces
    ContactForces(RHS);
    
    // calculate nonlinear constraint forces
    // note that these are the linear constraints
    // enforced using the augmented lagrangian
    NonLinearConstraintForces(RHS, tp);
 
    // add model loads
    int NML = fem.ModelLoads();
    for (int i=0; i<NML; ++i)
    {
        FEModelLoad& mli = *fem.ModelLoad(i);
        if (mli.IsActive())
        {
            mli.LoadVector(RHS);
        }
    }
    
    // set the nodal reaction forces
    // TODO: Is this a good place to do this?
    for (int i=0; i<mesh.Nodes(); ++i)
    {
		FENode& node = mesh.Node(i);
		node.set_load(m_dofW[0], 0);
		node.set_load(m_dofW[1], 0);
		node.set_load(m_dofW[2], 0);

		int n;
		if ((n = -node.m_ID[m_dofW[0]] - 2) >= 0) node.set_load(m_dofW[0], -m_Fr[n]);
		if ((n = -node.m_ID[m_dofW[1]] - 2) >= 0) node.set_load(m_dofW[1], -m_Fr[n]);
		if ((n = -node.m_ID[m_dofW[2]] - 2) >= 0) node.set_load(m_dofW[2], -m_Fr[n]);
    }
    
    // increase RHS counter
    m_nrhs++;
    
    return true;
}

//-----------------------------------------------------------------------------
//! calculate the nonlinear constraint forces
void FEFluidSolutesSolver::NonLinearConstraintForces(FEGlobalVector& R, const FETimeInfo& tp)
{
    FEModel& fem = *GetFEModel();
    
    int N = fem.NonlinearConstraints();
    for (int i=0; i<N; ++i)
    {
        FENLConstraint* plc = fem.NonlinearConstraint(i);
        if (plc->IsActive()) plc->LoadVector(R, tp);
    }
}

//-----------------------------------------------------------------------------
//! Serialization
void FEFluidSolutesSolver::Serialize(DumpStream& ar)
{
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

    ar & m_neq & m_nveq & m_ndeq & m_nseq & m_nceq;
    ar & m_nrhs & m_niter & m_nref & m_ntotref;

    ar & m_Fr & m_Ui & m_Ut;
    ar & m_Vi & m_Di & m_Ci;

    if (ar.IsLoading())
    {
        m_Fr.assign(m_neq, 0);
        m_Vi.assign(m_nveq,0);
        m_Di.assign(m_ndeq,0);
        for (int i=0; i<m_nceq.size(); ++i) {
            m_ci[i].assign(m_nceq[i], 0);
            m_Ci[i].assign(m_nceq[i], 0);
        }
    }
    
    if (ar.IsShallow()) return;

    ar & m_alphaf & m_alpham;
    ar & m_gammaf;
    ar & m_pred;
    ar & m_dofW & m_dofAW & m_dofEF & m_dofAEF & m_dofC & m_dofAC;
}
