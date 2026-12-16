/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2020 University of Utah, The Trustees of Columbia University in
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
#include "FEFluidFSISolver.h"
#include "FEMultiphasicFSISolver.h"
#include <FEBioMix/FEBlockSplitSolver.h>
#include <algorithm>
#include "FEFluidResidualVector.h"
#include "FEBioMech/FEElasticDomain.h"
#include "FEBioMech/FEPressureLoad.h"
#include "FEBioMech/FERigidConnector.h"
#include "FEBioMech/FESlidingElasticInterface.h"
#include "FEBioMech/FESSIShellDomain.h"
#include "FEBioMech/FEResidualVector.h"
#include "FEFluidFSIDomain.h"
#include "FEFluidDomain.h"
#include "FEBiphasicFSIDomain.h"
#include "FEMultiphasicFSIDomain.h"
#include "FEMultiphasicFSIDomain3D.h"
#include "FEMultiphasicFSI.h"
#include "FECore/FEModel.h"
#include "FECore/log.h"
#include "FECore/DOFS.h"
#include <assert.h>
#include "FECore/FEGlobalMatrix.h"
#include "FECore/sys.h"
#include "FEBioMech/FE3FieldElasticSolidDomain.h"
#include "FEBioMech/FE3FieldElasticShellDomain.h"
#include "FEBioMech/FEUncoupledMaterial.h"
#include <FEBioMech/FEBodyForce.h>
#include <FECore/FEBoundaryCondition.h>
#include <FECore/FENodalLoad.h>
#include <FECore/FESurfaceLoad.h>
#include <FECore/FEModelLoad.h>
#include <FECore/FEAnalysis.h>
#include <FECore/FELinearConstraintManager.h>
#include <FECore/DumpStream.h>
#include <FEBioMech/FESolidLinearSystem.h>
#include "FEBioFSI.h"
#include "FEBioMultiphasicFSI.h"
#include "FEMultiphasicFSIAnalysis.h"

//-----------------------------------------------------------------------------
// define the parameter list
BEGIN_FECORE_CLASS(FEMultiphasicFSISolver, FENewtonSolver)
    ADD_PARAMETER(m_Dtol , "dtol"        );
    ADD_PARAMETER(m_Vtol , "vtol"        );
    ADD_PARAMETER(m_Ftol , "ftol"        );
    ADD_PARAMETER(m_Ctol , "ctol"        );
    ADD_PARAMETER(m_Etol, FE_RANGE_GREATER_OR_EQUAL(0.0), "etol");
    ADD_PARAMETER(m_Rtol, FE_RANGE_GREATER_OR_EQUAL(0.0), "rtol");
    ADD_PARAMETER(m_rhoi , "rhoi"        );
    ADD_PARAMETER(m_pred , "predictor"   );
    ADD_PARAMETER(m_solve_strategy, "solve_strategy")->setEnums("coupled\0sequential\0");
    ADD_PARAMETER(m_maxSeqPasses, "max_sequential_passes")->SetFlags(FEParamFlag::FE_PARAM_HIDDEN);
    ADD_PARAMETER(m_blockSplit, "split_sequential_system");
    ADD_PARAMETER(m_soluteReform, "solute_reform")->setEnums("step\0pass\0adaptive\0");
    ADD_PARAMETER(m_maxSoluteLag, FE_RANGE_GREATER_OR_EQUAL(0), "solute_max_lag");
    ADD_PARAMETER(m_soluteLagIters, FE_RANGE_GREATER_OR_EQUAL(1), "solute_lag_iters");
    ADD_PARAMETER(m_activeAsm, "active_block_assembly");
    ADD_PARAMETER(m_soluteLagDtTol, FE_RANGE_GREATER_OR_EQUAL(0.0), "solute_lag_dt_tol");
    ADD_PARAMETER(m_flowReform, "flow_reform")->setEnums("step\0adaptive\0");
    ADD_PARAMETER(m_maxFlowLag, FE_RANGE_GREATER_OR_EQUAL(0), "flow_max_lag");
    ADD_PARAMETER(m_flowLagIters, FE_RANGE_GREATER_OR_EQUAL(1), "flow_lag_iters");
    ADD_PARAMETER(m_flowLagDtTol, FE_RANGE_GREATER_OR_EQUAL(0.0), "flow_lag_dt_tol");
    ADD_PARAMETER(m_minJf, "min_volume_ratio");
    ADD_PARAMETER(m_order, "order"      );
    ADD_PARAMETER(m_forcePositive, "force_positive_concentrations");
    ADD_PARAMETER(m_clipAfter, "positive_after_convergence");
    ADD_PARAMETER(m_chkStep, "check_tangent_step");
    ADD_PARAMETER(m_chkCount, "check_tangent_count");
    ADD_PARAMETER(m_chkEps, "check_tangent_eps");
    ADD_PARAMETER(m_chkScale[0], "check_tangent_scale_u");
    ADD_PARAMETER(m_chkScale[1], "check_tangent_scale_w");
    ADD_PARAMETER(m_chkScale[2], "check_tangent_scale_J");
    ADD_PARAMETER(m_chkScale[3], "check_tangent_scale_c");
    ADD_PARAMETER(m_chkSweep, "check_tangent_sweep");
    ADD_PARAMETER(m_chkElem, "check_tangent_element");
    ADD_PARAMETER(m_chkRefresh, "check_tangent_refresh");
    ADD_PARAMETER(m_chkNode, "check_tangent_node");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
//! FEFluidFSISolver Construction
//
FEMultiphasicFSISolver::FEMultiphasicFSISolver(FEModel* pfem) : FENewtonSolver(pfem), m_rigidSolver(pfem), \
m_dofU(pfem), m_dofV(pfem), m_dofSU(pfem), m_dofSV(pfem), m_dofSA(pfem),m_dofR(pfem), m_dofVF(pfem),m_dofAF(pfem),m_dofW(pfem), m_dofAW(pfem), m_dofEF(pfem)
{
    // default values
    m_Rtol = 0.001;
    m_Etol = 0.01;
    m_Dtol = 0.001;
    m_Vtol = 0.001;
    m_Ftol = 0.001;
    m_Ctol = 0.01;
    m_Rmin = 1.0e-20;
    m_Rmax = 0;    // not used if zero
    m_minJf = 0;
    
    m_ndeq = 0;
    m_nveq = 0;
    m_nfeq = 0;
    m_niter = 0;
    m_nreq = 0;
    
    // assume non-symmetric
    m_msymm = REAL_UNSYMMETRIC;
    
    // default Newmark parameters for rhoi = 0
    m_rhoi = 0;
    m_alphaf = 1;
    m_alpham = 1.5;
    m_beta = 0.5625;
    m_gamma = 1;
    m_pred = 0;
    m_order = 2;
    
    m_forcePositive = true;    // force all concentrations to remain positive
    m_clipAfter = false;       // if true, concentrations are clipped only after convergence (not during the Newton iterations)
    m_chkStep = 0;
    m_chkCount = 1;
    m_chkEps = 1e-6;
    m_chkScale[0] = m_chkScale[1] = m_chkScale[2] = m_chkScale[3] = 1.0;
    m_chkSweep = false;
    m_chkElem = false;
    m_chkRefresh = true;
    m_chkNode = 0;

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
    m_activeAsm = false;
    m_blk = nullptr;
    m_origSolver = nullptr;
    
    // Preferred strategy is Broyden's method
    SetDefaultStrategy(QN_BROYDEN);
    
    // turn off checking for a zero diagonal
    CheckZeroDiagonal(false);
    
    // get the dof indices
    // TODO: Can this be done in Init, since there is no error checking
    if (pfem)
    {
        m_dofU.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::DISPLACEMENT));
        m_dofV.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::VELOCITY));
        m_dofSU.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::SHELL_DISPLACEMENT));
        m_dofSV.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::SHELL_VELOCITY));
        m_dofSA.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::SHELL_ACCELERATION));
        m_dofR.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::RIGID_ROTATION));
        m_dofW.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::RELATIVE_FLUID_VELOCITY));
        m_dofAW.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::RELATIVE_FLUID_ACCELERATION));
        m_dofVF.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_VELOCITY));
        m_dofAF.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_ACCELERATION));
        m_dofEF.AddVariable(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_DILATATION));
        m_dofAEF = pfem->GetDOFIndex(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_DILATATION_TDERIV), 0);
        m_dofC = m_dofAC = -1;
    }
}

//-----------------------------------------------------------------------------
FEMultiphasicFSISolver::~FEMultiphasicFSISolver()
{
    // restore the original linear solver, which is owned by the base class
    RemoveBlockSplit();
}

//-----------------------------------------------------------------------------
//! Replace the linear solver by one that factors and solves the mixture and solute
//! systems separately (sequential solve strategy only). If this is not possible
//! (e.g. symmetric matrix, iterative solver), the solver silently falls back to the
//! full-size system in which the inactive block is masked out.
bool FEMultiphasicFSISolver::InstallBlockSplit()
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
    if (m_activeAsm)
    {
        if (m_chkStep > 0) feLogWarning("active_block_assembly is ignored while the tangent check is enabled.");
        else m_blk->SetActiveAssembly(true);
    }
    m_plinsolve = m_blk;

    // the quasi-Newton strategy caches the linear solver, so make it pick up the new one
    if (m_qnstrategy) m_qnstrategy->Init();

    static const char* szpol[] = { "step", "pass", "adaptive" };
    static const char* szfpol[] = { "step", "adaptive" };
    feLogInfo("Sequential solve: mixture and solute systems are factored separately (flow_reform = %s, solute_reform = %s)", szfpol[m_flowReform], szpol[m_soluteReform]);
    if (m_blk->ActiveAssembly()) feLogInfo("Sequential solve: only the stiffness block of the active pass is evaluated (active_block_assembly)");
    return true;
}

//-----------------------------------------------------------------------------
void FEMultiphasicFSISolver::RemoveBlockSplit()
{
    if (m_blk == nullptr) return;
    m_plinsolve = m_origSolver;
    delete m_blk;
    m_blk = nullptr;
    m_origSolver = nullptr;
}

//-----------------------------------------------------------------------------
//! Generate warnings if needed
void FEMultiphasicFSISolver:: SolverWarnings()
{
    FEModel& fem = *GetFEModel();
    
    // Generate warning if rigid connectors are used with symmetric stiffness
    if (m_msymm == REAL_SYMMETRIC) {
        for (int i=0; i<fem.NonlinearConstraints(); ++i)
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
            for (int i = 0; i<fem.SurfacePairConstraints(); ++i)
            {
                FEContactInterface* pci = dynamic_cast<FEContactInterface*>(fem.SurfacePairConstraint(i));
                FESlidingElasticInterface* pbw = dynamic_cast<FESlidingElasticInterface*>(pci);
                if (pbw) {
                    feLogWarning("The sliding-elastic contact algorithm runs better with a non-symmetric stiffness matrix.\nYou may set symmetric_stiffness 0 to false in Control section.");
                    break;
                }
            }
        }
    }
}

//-----------------------------------------------------------------------------
//! Allocates and initializes the data structures used by the FEFluidFSISolver
//
bool FEMultiphasicFSISolver::Init()
{
    // remove the block-split solver of a previous initialization (the matrix will be recreated)
    RemoveBlockSplit();
    
    // initialize base class
    if (FENewtonSolver::Init() == false) return false;
    
    // use separate linear systems for the mixture and the solutes in a sequential solve
    if (InstallBlockSplit() == false) return false;
    
    // check parameters
    if (m_Dtol <  0.0) { feLogError("dtol must be nonnegative."); return false; }
    if (m_Vtol <  0.0) { feLogError("vtol must be nonnegative."); return false; }
    if (m_Ftol <  0.0) { feLogError("ftol must be nonnegative."); return false; }
    if (m_Ctol <  0.0) { feLogError("ctol must be nonnegative."); return false; }
    if (m_Etol <  0.0) { feLogError("etol must be nonnegative."); return false; }
    if (m_Rtol <  0.0) { feLogError("rtol must be nonnegative."); return false; }
    
    if (m_rhoi == -1) {
        m_alphaf = m_alpham = m_beta = m_gamma = 1.0;
    }
    else if ((m_rhoi >= 0) && (m_rhoi <= 1)) {
        m_alphaf = 1.0/(1+m_rhoi);
        if (m_order == 1)
            m_alpham = (3-m_rhoi)/(1+m_rhoi)/2; // 1st-order system
        else
            m_alpham = (2-m_rhoi)/(1+m_rhoi); // 2nd-order system
        m_beta = pow(1 + m_alpham - m_alphaf,2)/4;
        m_gamma = 0.5 + m_alpham - m_alphaf;
    }
    else { feLogError("rhoi must be -1 or between 0 and 1.\n"); return false; }
    
    // allocate vectors
    int neq = m_neq;
    m_Fr.assign(neq, 0);
    m_Ui.assign(neq, 0);
    m_Ut.assign(neq, 0);
    m_di.assign(m_ndeq,0);
    m_Di.assign(m_ndeq,0);
    m_vi.assign(m_nveq,0);
    m_Vi.assign(m_nveq,0);
    m_fi.assign(m_nfeq,0);
    m_Fi.assign(m_nfeq,0);
    
    // get number of DOFS
    FEModel& fem = *GetFEModel();
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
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
            dofs.push_back(m_dofC + j);
        }
    }
    
    // we need to fill the total DOF vector m_Ut
    // TODO: I need to find an easier way to do this
    FEMesh& mesh = fem.GetMesh();
    gather(m_Ut, mesh, m_dofU[0]);
    gather(m_Ut, mesh, m_dofU[1]);
    gather(m_Ut, mesh, m_dofU[2]);
    gather(m_Ut, mesh, m_dofSU[0]);
    gather(m_Ut, mesh, m_dofSU[1]);
    gather(m_Ut, mesh, m_dofSU[2]);
    gather(m_Ut, mesh, m_dofW[0]);
    gather(m_Ut, mesh, m_dofW[1]);
    gather(m_Ut, mesh, m_dofW[2]);
    gather(m_Ut, mesh, m_dofEF[0]);
    gather(m_Ut, mesh, dofs);
    
    
    // set flag for transient or steady-state analyses
    FEAnalysis* pstep = fem.GetCurrentStep();
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEDomain& dom = mesh.Domain(i);
        if (dom.IsActive())
        {
            FEFluidDomain* fdom = dynamic_cast<FEFluidDomain*>(&dom);
            FEFluidFSIDomain* fsidom = dynamic_cast<FEFluidFSIDomain*>(&dom);
            FEBiphasicFSIDomain* bfsidom = dynamic_cast<FEBiphasicFSIDomain*>(&dom);
            FEMultiphasicFSIDomain* mfsidom = dynamic_cast<FEMultiphasicFSIDomain*>(&dom);
            if (fdom) {
                if (pstep->m_nanalysis == FEMultiphasicFSIAnalysis::STEADY_STATE)
                    fdom->SetSteadyStateAnalysis();
                else
                    fdom->SetTransientAnalysis();
            }
            else if (fsidom) {
                if (pstep->m_nanalysis == FEMultiphasicFSIAnalysis::STEADY_STATE)
                    fsidom->SetSteadyStateAnalysis();
                else
                    fsidom->SetTransientAnalysis();
            }
            else if (bfsidom) {
                if (pstep->m_nanalysis == FEMultiphasicFSIAnalysis::STEADY_STATE)
                    bfsidom->SetSteadyStateAnalysis();
                else
                    bfsidom->SetTransientAnalysis();
            }
            else if (mfsidom) {
                if (pstep->m_nanalysis == FEMultiphasicFSIAnalysis::STEADY_STATE)
                    mfsidom->SetSteadyStateAnalysis();
                else
                    mfsidom->SetTransientAnalysis();
            }
        }
    }
    
    SolverWarnings();
    
    return true;
}

//-----------------------------------------------------------------------------
//! Initialize equations
bool FEMultiphasicFSISolver::InitEquations()
{
    // base class initialization
    if (FENewtonSolver::InitEquations() == false) return false;
    
    if (m_eq_scheme == EQUATION_SCHEME::BLOCK)
    {
        // merge the second and third partition
        if (m_part.size() == 3)
        {
            vector<int> newPart(2);
            newPart[0] = m_part[0];
            newPart[1] = m_part[1] + m_part[2];
            
            m_part = newPart;
        }
    }
    
    // store the number of equations we currently have
    m_nreq = m_neq;
    
    // Next, we assign equation numbers to the rigid body degrees of freedom
    int neq = m_rigidSolver.InitEquations(m_neq);
    if (neq == -1) return false;
    else m_neq = neq;
    
    // determine the number of velocity and dilatation equations
    FEModel& fem = *GetFEModel();
    m_dofC = fem.GetDOFIndex(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION), 0);
    m_dofAC = fem.GetDOFIndex(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION_TDERIV), 0);
    FEMesh& mesh = fem.GetMesh();
    m_ndeq = m_nveq = m_nfeq = 0;
    
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& n = mesh.Node(i);
        if (n.m_ID[m_dofU[0] ] != -1) m_ndeq++;
        if (n.m_ID[m_dofU[1] ] != -1) m_ndeq++;
        if (n.m_ID[m_dofU[2] ] != -1) m_ndeq++;
        if (n.m_ID[m_dofSU[0]] != -1) m_ndeq++;
        if (n.m_ID[m_dofSU[1]] != -1) m_ndeq++;
        if (n.m_ID[m_dofSU[2]] != -1) m_ndeq++;
        if (n.m_ID[m_dofW[0] ] != -1) m_nveq++;
        if (n.m_ID[m_dofW[1] ] != -1) m_nveq++;
        if (n.m_ID[m_dofW[2] ] != -1) m_nveq++;
        if (n.m_ID[m_dofEF[0]] != -1) m_nfeq++;
    }
    
    // determine the nr of concentration equations
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    m_nceq.assign(MAX_CDOFS, 0);
    
    // get number of DOFS
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& n = mesh.Node(i);
        for (int j=0; j<MAX_CDOFS; ++j) {
            if (n.m_ID[m_dofC+j] != -1) m_nceq[j]++;
        }
    }
    
    // get the total concentration equations
    m_nseq = 0;
    for (int i = 0; i < MAX_CDOFS; ++i) m_nseq += m_nceq[i];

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

    // identify the solute equations (used by the sequential solve strategy)
    BuildSoluteEquationFlags();

    // All initialization is done
    return true;
}

//-----------------------------------------------------------------------------
void FEMultiphasicFSISolver::GetDisplacementData(vector<double> &xi, vector<double> &ui)
{
    FEModel& fem = *GetFEModel();
    
    int N = fem.GetMesh().Nodes(), nid, m = 0;
    zero(xi);
    for (int i=0; i<N; ++i)
    {
        FENode& n = fem.GetMesh().Node(i);
        nid = n.m_ID[m_dofU[0]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            xi[m++] = ui[nid];
            assert(m <= (int) xi.size());
        }
        nid = n.m_ID[m_dofU[1]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            xi[m++] = ui[nid];
            assert(m <= (int) xi.size());
        }
        nid = n.m_ID[m_dofU[2]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            xi[m++] = ui[nid];
            assert(m <= (int) xi.size());
        }
        nid = n.m_ID[m_dofSU[0]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            xi[m++] = ui[nid];
            assert(m <= (int) xi.size());
        }
        nid = n.m_ID[m_dofSU[1]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            xi[m++] = ui[nid];
            assert(m <= (int) xi.size());
        }
        nid = n.m_ID[m_dofSU[2]];
        if (nid != -1)
        {
            nid = (nid < -1 ? -nid-2 : nid);
            xi[m++] = ui[nid];
            assert(m <= (int) xi.size());
        }
    }
}

//-----------------------------------------------------------------------------
void FEMultiphasicFSISolver::GetVelocityData(vector<double> &vi, vector<double> &ui)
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
void FEMultiphasicFSISolver::GetDilatationData(vector<double> &ei, vector<double> &ui)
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
void FEMultiphasicFSISolver::GetConcentrationData(vector<double> &ci, vector<double> &ui, const int sol)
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
    }
}

//-----------------------------------------------------------------------------
//! Save data to dump file

void FEMultiphasicFSISolver::Serialize(DumpStream& ar)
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
    // serialize rigid solver
    m_rigidSolver.Serialize(ar);
    
    ar & m_nreq & m_ndeq & m_nfeq & m_nveq & m_nseq & m_nceq;
    ar & m_nrhs & m_niter & m_nref & m_ntotref;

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
    
    ar & m_Ui & m_Ut & m_Fr;
    ar & m_Di & m_Vi & m_Fi & m_Ci;
    
    if (ar.IsShallow()) return;
    
    ar & m_rhoi & m_alphaf & m_alpham;
    ar & m_beta & m_gamma;
    ar & m_pred;
    
}

//-----------------------------------------------------------------------------
//! Update the kinematics of the model, such as nodal positions, velocities,
//! accelerations, etc.
void FEMultiphasicFSISolver::UpdateKinematics(vector<double>& ui)
{
    FEModel& fem = *GetFEModel();
    
    // get the mesh
    FEMesh& mesh = fem.GetMesh();
    
    // update rigid bodies
    m_rigidSolver.UpdateRigidBodies(m_Ui, ui);
    
    // update nodes
    vector<double> U(m_Ut.size());
    for (size_t i=0; i<m_Ut.size(); ++i) U[i] = ui[i] + m_Ui[i] + m_Ut[i];
    
    scatter(U, mesh, m_dofU[0]);
    scatter(U, mesh, m_dofU[1]);
    scatter(U, mesh, m_dofU[2]);
    scatter(U, mesh, m_dofSU[0]);
    scatter(U, mesh, m_dofSU[1]);
    scatter(U, mesh, m_dofSU[2]);
    scatter(U, mesh, m_dofW[0]);
    scatter(U, mesh, m_dofW[1]);
    scatter(U, mesh, m_dofW[2]);
    scatter(U, mesh, m_dofEF[0]);
    
    // get number of DOFS
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    
    // update solute data
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        
        // update nodal concentration
        for (int j=0; j<MAX_CDOFS; ++j) {
            int n = node.m_ID[m_dofC+j];
            // Force the concentrations to remain positive
            if (n >= 0) {
                double ct = 0 + m_Ut[n] + m_Ui[n] + ui[n];
                if ((ct < 0.0) && m_forcePositive && !m_clipAfter) ct = 0.0;
                node.set(m_dofC + j, ct);
            }
        }
    }
    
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
    
    // make sure the prescribed BCs are fulfilled
    int nvel = fem.BoundaryConditions();
    for (int i=0; i<nvel; ++i)
    {
        FEBoundaryCondition& bc = *fem.BoundaryCondition(i);
        if (bc.IsActive()) bc.Update();
    }
    
    // apply prescribed DOFs for specialized surface loads
    int nsl = fem.ModelLoads();
    for (int i=0; i<nsl; ++i)
    {
        FEModelLoad& pml = *fem.ModelLoad(i);
        if (pml.IsActive()) pml.Update();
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
    for (int i = 0; i<mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        if (node.m_rid == -1) {
            node.m_rt = node.m_r0 + node.get_vec3d(m_dofU[0], m_dofU[1], m_dofU[2]);
            node.m_dt = node.m_d0 + node.get_vec3d(m_dofU[0], m_dofU[1], m_dofU[2])
            - node.get_vec3d(m_dofSU[0], m_dofSU[1], m_dofSU[2]);
        }
    }
    
    // update time derivatives of velocity and dilatation
    // for dynamic simulations
    FEAnalysis* pstep = fem.GetCurrentStep();
    if (pstep->m_nanalysis == FEMultiphasicFSIAnalysis::DYNAMIC)
    {
        int N = mesh.Nodes();
        double dt = fem.GetTime().timeIncrement;
        double a = 1.0 / (m_beta*dt);
        double b = a / dt;
        double c = 1.0 - 0.5/m_beta;
        double cgi = 1 - 1.0/m_gamma;
        for (int i=0; i<N; ++i)
        {
            FENode& n = mesh.Node(i);
            
            // solid acceleration
            n.m_at = (n.m_rt - n.m_rp)*b - n.m_vp*a + n.m_ap*c;
            // solid velocity
            vec3d vt = n.m_vp + (n.m_ap*(1.0 - m_gamma) + n.m_at*m_gamma)*dt;
            n.set_vec3d(m_dofV[0], m_dofV[1], m_dofV[2], vt);
            
            // shell kinematics
            vec3d qt = n.get_vec3d(m_dofSU[0], m_dofSU[1], m_dofSU[2]);
            vec3d qp = n.get_vec3d_prev(m_dofSU[0], m_dofSU[1], m_dofSU[2]);
            vec3d vqp = n.get_vec3d_prev(m_dofSV[0], m_dofSV[1], m_dofSV[2]);
            vec3d aqp = n.get_vec3d_prev(m_dofSA[0], m_dofSA[1], m_dofSA[2]);
            vec3d aqt = (qt - qp)*b - vqp*a + aqp*c;
            vec3d vqt = vqp + (aqp*(1.0 - m_gamma) + aqt*m_gamma)*dt;
            n.set_vec3d(m_dofSA[0], m_dofSA[1], m_dofSA[2], aqt);
            n.set_vec3d(m_dofSV[0], m_dofSV[1], m_dofSV[2], vqt);
            
            // relative fluid velocity material time derivative (in solid frame)
            vec3d wt = n.get_vec3d(m_dofW[0], m_dofW[1], m_dofW[2]);
            vec3d wp = n.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2]);
            vec3d awt = n.get_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
            vec3d awp = n.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
            awt = awp*cgi + (wt - wp)/(m_gamma*dt);
            n.set_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2], awt);
            
            // fluid velocity
            vec3d vft = vt + wt;
            n.set_vec3d(m_dofVF[0], m_dofVF[1], m_dofVF[2], vft);
            // material time derivative of fluid velocity (in solid frame)
            vec3d aft = n.m_at + awt;
            n.set_vec3d(m_dofAF[0], m_dofAF[1], m_dofAF[2], aft);
            
            // dilatation time derivative
            double eft = n.get(m_dofEF[0]);
            double efp = n.get_prev(m_dofEF[0]);
            double aefp = n.get_prev(m_dofAEF);
            double aeft = aefp*cgi + (eft - efp)/(m_gamma*dt);
            n.set(m_dofAEF, aeft);
            
            // concentration time derivative
            // update nodal concentration
            for (int j=0; j<MAX_CDOFS; ++j) {
                int k = n.m_ID[m_dofC+j];
                // Force the concentrations to remain positive
                if (k >= 0) {
                    double ct = n.get(m_dofC+j);
                    double cp = n.get_prev(m_dofC+j);
                    double acp = n.get_prev(m_dofAC+j);
                    double act = acp*cgi + (ct - cp)/(m_gamma*dt);
                    n.set(m_dofAC + j, act);
                }
            }
        }
    }
}

//-----------------------------------------------------------------------------
//! Update DOF increments
void FEMultiphasicFSISolver::UpdateIncrements(vector<double>& Ui, vector<double>& ui, bool emap)
{
    FEModel& fem = *GetFEModel();
    
    // get the mesh
    FEMesh& mesh = fem.GetMesh();
    
    // update rigid bodies
    m_rigidSolver.UpdateIncrements(Ui, ui, emap);
    
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    
    // update flexible nodes
    int n;
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        
        // displacement dofs
        // current position = initial + total at prev conv step + total increment so far + current increment
        if ((n = node.m_ID[m_dofU[0]]) >= 0) Ui[n] += ui[n];
        if ((n = node.m_ID[m_dofU[1]]) >= 0) Ui[n] += ui[n];
        if ((n = node.m_ID[m_dofU[2]]) >= 0) Ui[n] += ui[n];
        
        // rotational dofs
        if ((n = node.m_ID[m_dofSU[0]]) >= 0) Ui[n] += ui[n];
        if ((n = node.m_ID[m_dofSU[1]]) >= 0) Ui[n] += ui[n];
        if ((n = node.m_ID[m_dofSU[2]]) >= 0) Ui[n] += ui[n];
        
        // fluid relative velocity
        if ((n = node.m_ID[m_dofW[0]]) >= 0) Ui[n] += ui[n];
        if ((n = node.m_ID[m_dofW[1]]) >= 0) Ui[n] += ui[n];
        if ((n = node.m_ID[m_dofW[2]]) >= 0) Ui[n] += ui[n];
        
        // fluid dilatation
        if ((n = node.m_ID[m_dofEF[0]]) >= 0) Ui[n] += ui[n];
        
        // update nodal concentration
        for (int j=0; j<MAX_CDOFS; ++j)
        {
            if((n = node.m_ID[m_dofC+j]) >= 0)
            {
                Ui[n] += ui[n];
            }
        }
    }
}

//-----------------------------------------------------------------------------
//! Updates the current state of the model
void FEMultiphasicFSISolver::Update(vector<double>& ui)
{
    FEModel& fem = *GetFEModel();
    FETimeInfo& tp = fem.GetTime();
    tp.currentIteration = m_niter;
    
    // update EAS
    UpdateEAS(ui);
    UpdateIncrementsEAS(ui, true);
    
    // update kinematics
    UpdateKinematics(ui);
     
    // update element stresses
    UpdateModel();
}


//-----------------------------------------------------------------------------
//! Debug aid: compares K*d with the central finite difference of the residual,
//! -(R(x+eps d) - R(x-eps d))/(2 eps), for random directions d that perturb only one
//! kind of unknown (u, w, J^f or one solute c) at a time, and reports the error
//! separately for each kind of equation (row). The perturbed states are generated with
//! Update(), so the time integration (velocity and acceleration updates) is the one used by
//! the Newton iterations. Intended for small models with the coupled solution strategy.
void FEMultiphasicFSISolver::CheckTangent()
{
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    const int ntype = 3 + MAX_CDOFS;
    
    // equation -> kind of unknown
    vector<int> type(m_neq, -1);
    vector<int> enode(m_neq, -1);
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        int n;
        for (int k=0; k<3; ++k) {
            if ((n = node.m_ID[m_dofU[k]]) >= 0) { type[n] = 0; enode[n] = i; }
            if ((n = node.m_ID[m_dofW[k]]) >= 0) { type[n] = 1; enode[n] = i; }
        }
        if ((n = node.m_ID[m_dofEF[0]]) >= 0) { type[n] = 2; enode[n] = i; }
        for (int j=0; j<MAX_CDOFS; ++j)
            if ((n = node.m_ID[m_dofC+j]) >= 0) { type[n] = 3 + j; enode[n] = i; }
    }
    const char* names[3] = {"u", "w", "J"};
    auto tname = [&](int t) { char b[16]; if (t < 3) return string(names[t]); snprintf(b, 16, "c%d", t-3); return string(b); };
    
    SparseMatrix* pK = m_pK->GetSparseMatrixPtr();
    const double eps0 = m_chkEps;
    vector<double> zero_ui(m_neq, 0.0), ui(m_neq), Rp(m_neq), Rm(m_neq), Kd(m_neq);
    
    // residual at the current state: norm per kind of unknown and the largest entries
    {
        vector<double> R0(m_neq, 0.0);
        Update(zero_ui);  Residual(R0);
        feLog("\n======== residual at the check state ========\n");
        for (int t=0; t<ntype; ++t) {
            double s = 0; int c = 0;
            for (int i=0; i<m_neq; ++i) if (type[i] == t) { s += R0[i]*R0[i]; ++c; }
            if (c > 0) feLog("   %-4s  (%3d eqs)  |R| = %.5e\n", tname(t).c_str(), c, sqrt(s));
        }
        vector<int> idx(m_neq);
        for (int i=0; i<m_neq; ++i) idx[i] = i;
        const int nshow = (m_neq < 10 ? m_neq : 10);
        std::partial_sort(idx.begin(), idx.begin()+nshow, idx.end(), [&](int a, int b){ return fabs(R0[a]) > fabs(R0[b]); });
        for (int k=0; k<nshow; ++k) {
            int i = idx[k];
            if (enode[i] < 0) continue;
            vec3d x = mesh.Node(enode[i]).m_r0;
            feLog("   eq %4d  %-3s  node %d (%.4g, %.4g, %.4g)  R = %.5e\n", i, tname(type[i]).c_str(), enode[i]+1, x.x, x.y, x.z, R0[i]);
        }
        feLog("=============================================\n");
        // element pressures at the first integration point
        feLog("\n======== element state at the check state (gauss point 0) ========\n");
        for (int d=0; d<mesh.Domains(); ++d) {
            FEDomain& dom = mesh.Domain(d);
            FEMultiphasicFSI* pm = dynamic_cast<FEMultiphasicFSI*>(dom.GetMaterial());
            if (pm == nullptr) continue;
            for (int e=0; e<dom.Elements(); ++e) {
                FEElement& el = dom.ElementRef(e);
                FEMaterialPoint& mp = *el.GetMaterialPoint(0);
                FEFluidMaterialPoint* fp = mp.ExtractData<FEFluidMaterialPoint>();
                double pe = pm->Fluid()->Pressure(mp);
                double pa = pm->PressureActual(mp);
                double efv = (fp ? fp->m_ef : 0.0);
                feLog("   domain %d elem %d: ef = %.6e  p_eff = %.6g  p_actual = %.6g  (osmotic part = %.6g)\n", d+1, e+1, efv, pe, pa, pa-pe);
            }
        }
        feLog("=================================================================\n");
    }
    
    feLog("\n======== tangent check (central differences, base eps = %g) ========\n", eps0);
    feLog("   column  eps         row   |FD|          |K d|         |K d + FD|     rel.err   ratio\n");
    
    unsigned int seed = 12345u;
    for (int ct=0; ct<ntype; ++ct)
    {
        // random direction in the unknowns of this kind
        vector<double> d(m_neq, 0.0);
        int cnt = 0;
        for (int i=0; i<m_neq; ++i) if (type[i] == ct) {
            seed = seed*1664525u + 1013904223u;
            d[i] = 2.0*((seed >> 8) & 0xFFFF)/65535.0 - 1.0;
            cnt++;
        }
        if (cnt == 0) continue;
        
        const double sc = m_chkScale[ct < 3 ? ct : 3];
        const int nf = (m_chkSweep ? 3 : 1);
        const double fac[3] = {1.0, 0.1, 10.0};
        for (int ifac=0; ifac<nf; ++ifac)
        {
        const double eps = eps0*sc*fac[ifac];
        for (int i=0; i<m_neq; ++i) ui[i] = eps*d[i];
        Update(ui);  Residual(Rp);
        for (int i=0; i<m_neq; ++i) ui[i] = -eps*d[i];
        Update(ui);  Residual(Rm);
        Update(zero_ui);
        
        // K d
        vector<double> dd = d;
        pK->mult_vector(&dd[0], &Kd[0]);
        
        for (int rt=0; rt<ntype; ++rt)
        {
            double nfd = 0, nk = 0, ne = 0;
            for (int i=0; i<m_neq; ++i) if (type[i] == rt) {
                double fd = (Rp[i] - Rm[i])/(2.0*eps);
                nfd += fd*fd; nk += Kd[i]*Kd[i];
                ne += (Kd[i] + fd)*(Kd[i] + fd);
            }
            nfd = sqrt(nfd); nk = sqrt(nk); ne = sqrt(ne);
            if ((nfd < 1e-12) && (nk < 1e-12)) continue;
            double den = (nfd > nk ? nfd : nk);
            feLog("   %-6s  %-10.2e  %-4s  %-12.5e  %-12.5e  %-12.5e  %-9.2e  %.4f\n", tname(ct).c_str(), eps, tname(rt).c_str(), nfd, nk, ne, ne/den, nk/(nfd > 0 ? nfd : 1.0));
            // localize: the three equations of this row kind with the largest error
            if ((ne/den > 1e-6) && (ifac == 0))
            {
                int top[3] = {-1, -1, -1};
                double te[3] = {-1, -1, -1};
                for (int i=0; i<m_neq; ++i) if (type[i] == rt) {
                    double e = fabs(Kd[i] + (Rp[i] - Rm[i])/(2.0*eps));
                    for (int q=0; q<3; ++q) if (e > te[q]) {
                        for (int r=2; r>q; --r) { te[r] = te[r-1]; top[r] = top[r-1]; }
                        te[q] = e; top[q] = i; break;
                    }
                }
                for (int q=0; q<3; ++q) if (top[q] >= 0) {
                    int i = top[q];
                    FENode& nd = mesh.Node(enode[i]);
                    feLog("        eq %d  node %d (%.4g, %.4g, %.4g)  |err| = %.4e   FD = %.5e   K d = %.5e\n", i, enode[i]+1, nd.m_r0.x, nd.m_r0.y, nd.m_r0.z, te[q], (Rp[i]-Rm[i])/(2.0*eps), Kd[i]);
                }
            }
        }
        }
    }
    feLog("================================================================\n\n");
}


//-----------------------------------------------------------------------------
//! Element-level verification: for one element touching a prescribed concentration and one
//! interior element, compares the element matrix (ElementStiffness + ElementMassMatrix) with
//! central finite differences of the element residual (ElementInternalForce +
//! ElementInertialForce). The perturbed states are generated with Update() on a single free
//! unknown. Helps to separate errors in the element matrices from errors in assembly or in the
//! treatment of prescribed degrees of freedom.
void FEMultiphasicFSISolver::CheckElementTangent()
{
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    vector<double> zero_ui(m_neq, 0.0), ui(m_neq);
    const double eps = m_chkEps;
    
    for (int idom=0; idom<mesh.Domains(); ++idom)
    {
        FEMultiphasicFSIDomain3D* dom = dynamic_cast<FEMultiphasicFSIDomain3D*>(&mesh.Domain(idom));
        if (dom == nullptr) continue;
        FEMultiphasicFSI* pmat = dynamic_cast<FEMultiphasicFSI*>(dom->GetMaterial());
        if (pmat == nullptr) continue;
        const int nsol = pmat->Solutes();
        const int ndpn = 7 + nsol;
        vector<int> sid(nsol);
        for (int k=0; k<nsol; ++k) sid[k] = pmat->GetSolute(k)->GetSoluteDOF();
        auto dofIdx = [&](int l) -> int {
            if (l < 3) return (int)m_dofU[l];
            if (l < 6) return (int)m_dofW[l-3];
            if (l == 6) return (int)m_dofEF[0];
            return (int)(m_dofC + sid[l-7]);
        };
        auto lname = [&](int l) { char b[16]; if (l < 3) snprintf(b,16,"u%d",l); else if (l < 6) snprintf(b,16,"w%d",l-3); else if (l == 6) snprintf(b,16,"J"); else snprintf(b,16,"c%d",l-7); return string(b); };
        auto tindex = [&](int l) { return (l < 3 ? 0 : (l < 6 ? 1 : (l == 6 ? 2 : 3 + (l-7)))); };
        const int ntype = 3 + nsol;
        
        // select the elements: the first one with a prescribed concentration node, and an
        // interior one (no prescribed concentration) starting from the middle of the domain
        const int NE = dom->Elements();
        int ielFace = -1, ielInt = -1;
        for (int i=0; i<NE && ielFace<0; ++i) {
            FESolidElement& el = dom->Element(i);
            bool bp = false, bf = false;
            for (int a=0; a<el.Nodes(); ++a) {
                if (mesh.Node(el.m_node[a]).m_ID[m_dofC + sid[0]] < 0) bp = true; else bf = true;
            }
            if (bp && bf) ielFace = i;
        }
        for (int i=NE/2; i<NE && ielInt<0; ++i) {
            FESolidElement& el = dom->Element(i);
            bool bp = false;
            for (int a=0; a<el.Nodes(); ++a) if (mesh.Node(el.m_node[a]).m_ID[m_dofC + sid[0]] < 0) bp = true;
            if (!bp) ielInt = i;
        }
        
        vector<int> sel;
        vector<string> sname;
        sel.push_back(ielFace); sname.push_back("element with a prescribed concentration node");
        sel.push_back(ielInt);  sname.push_back("interior element");
        if (m_chkNode > 0)
        {
            // all (up to 12) elements of this domain that contain the requested node
            int cntn = 0;
            for (int i=0; i<NE && cntn<12; ++i) {
                FESolidElement& el = dom->Element(i);
                for (int a=0; a<el.Nodes(); ++a) if (el.m_node[a] == m_chkNode-1) {
                    char b[64]; snprintf(b, 64, "element containing node %d", m_chkNode);
                    sel.push_back(i); sname.push_back(string(b)); cntn++;
                    break;
                }
            }
        }
        for (int is=0; is<(int)sel.size(); ++is)
        {
            if (sel[is] < 0) continue;
            FESolidElement& el = dom->Element(sel[is]);
            const int neln = el.Nodes();
            const int ndof = ndpn*neln;
            
            // element matrix at the base state
            Update(zero_ui);
            matrix ke(ndof, ndof), km(ndof, ndof);
            ke.zero(); km.zero();
            dom->ElementStiffness(el, ke);
            dom->ElementMassMatrix(el, km);
            for (int r=0; r<ndof; ++r) for (int c=0; c<ndof; ++c) ke[r][c] += km[r][c];
            
            feLog("\n======== element tangent check: domain %d, %s (element %d, %d nodes) ========\n", idom, sname[is].c_str(), sel[is]+1, neln);
            for (int a=0; a<neln; ++a) {
                FENode& nd = mesh.Node(el.m_node[a]);
                feLog("   local node %d = node %d (%.4g, %.4g, %.4g)%s\n", a, el.m_node[a]+1, nd.m_r0.x, nd.m_r0.y, nd.m_r0.z, (nd.m_ID[m_dofC + sid[0]] < 0 ? "  [prescribed c]" : ""));
            }
            
            // errors by (column type, row type)
            vector<double> mfd(ntype*ntype, 0.0), mke(ntype*ntype, 0.0), mer(ntype*ntype, 0.0);
            struct Ent { double err, fd, k; int r, c; };
            vector<Ent> ents;
            vector<double> fp(ndof), fm(ndof);
            for (int a=0; a<neln; ++a) {
                FENode& nd = mesh.Node(el.m_node[a]);
                for (int l=0; l<ndpn; ++l) {
                    int eq = nd.m_ID[dofIdx(l)];
                    if (eq < 0) continue;
                    int col = a*ndpn + l;
                    ui = zero_ui; ui[eq] = eps;
                    Update(ui);
                    for (int r=0; r<ndof; ++r) fp[r] = 0.0;
                    dom->ElementInternalForce(el, fp); dom->ElementInertialForce(el, fp);
                    ui[eq] = -eps;
                    Update(ui);
                    for (int r=0; r<ndof; ++r) fm[r] = 0.0;
                    dom->ElementInternalForce(el, fm); dom->ElementInertialForce(el, fm);
                    Update(zero_ui);
                    for (int r=0; r<ndof; ++r) {
                        double fd = (fp[r] - fm[r])/(2.0*eps);
                        double kk = ke[r][col];
                        double er = fabs(kk + fd);
                        int rt = tindex(r % ndpn), ct = tindex(l);
                        int m = ct*ntype + rt;
                        if (fabs(fd) > mfd[m]) mfd[m] = fabs(fd);
                        if (fabs(kk) > mke[m]) mke[m] = fabs(kk);
                        if (er > mer[m]) mer[m] = er;
                        Ent e; e.err = er; e.fd = fd; e.k = kk; e.r = r; e.c = col;
                        ents.push_back(e);
                    }
                }
            }
            feLog("   column type -> row type : max|FD|  max|ke|  max|ke+FD|\n");
            const char* tn[8] = {"u","w","J","c0","c1","c2","c3","c4"};
            for (int ct=0; ct<ntype; ++ct) for (int rt=0; rt<ntype; ++rt) {
                int m = ct*ntype + rt;
                if ((mfd[m] < 1e-12) && (mke[m] < 1e-12)) continue;
                feLog("   %-3s -> %-3s : %-12.5e %-12.5e %-12.5e\n", tn[ct < 8 ? ct : 7], tn[rt < 8 ? rt : 7], mfd[m], mke[m], mer[m]);
            }
            // largest individual errors
            for (size_t i=0; i<ents.size(); ++i) {
                for (size_t j=i+1; j<ents.size(); ++j) if (ents[j].err > ents[i].err) { Ent t = ents[i]; ents[i] = ents[j]; ents[j] = t; }
                if (i >= 7) break;
            }
            feLog("   largest entries:  row(node,dof)  col(node,dof)   |err|   FD   ke\n");
            for (int q=0; q<8 && q<(int)ents.size(); ++q) {
                Ent& e = ents[q];
                feLog("      (%d,%s)  (%d,%s)   %.4e   %.5e   %.5e\n", e.r/ndpn, lname(e.r%ndpn).c_str(), e.c/ndpn, lname(e.c%ndpn).c_str(), e.err, e.fd, e.k);
            }
        }
    }
    feLog("================================================================\n\n");
}

//-----------------------------------------------------------------------------
//! Global consistency check. For a random direction of each kind of unknown it compares
//!   FDfull : central difference of the complete Residual()
//!   FDdom  : central difference of the domain forces only (InternalForces + InertialForces)
//!   Kasm   : K*d with the assembled global matrix
//!   Kel    : K*d with the element matrices (ElementStiffness + ElementMassMatrix) summed here
//! The differences tell whether the discrepancy comes from terms outside the domains
//! (model loads, constraints), from the assembly of the matrix, or from the elements.
void FEMultiphasicFSISolver::CheckGlobalConsistency()
{
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    const int ntype = 3 + MAX_CDOFS;
    
    vector<int> type(m_neq, -1), enode(m_neq, -1);
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        int n;
        for (int k=0; k<3; ++k) {
            if ((n = node.m_ID[m_dofU[k]]) >= 0) { type[n] = 0; enode[n] = i; }
            if ((n = node.m_ID[m_dofW[k]]) >= 0) { type[n] = 1; enode[n] = i; }
        }
        if ((n = node.m_ID[m_dofEF[0]]) >= 0) { type[n] = 2; enode[n] = i; }
        for (int j=0; j<MAX_CDOFS; ++j)
            if ((n = node.m_ID[m_dofC+j]) >= 0) { type[n] = 3 + j; enode[n] = i; }
    }
    auto tname = [&](int t) -> string { char b[16]; if (t == 0) return string("u"); if (t == 1) return string("w"); if (t == 2) return string("J"); snprintf(b, 16, "c%d", t-3); return string(b); };
    
    // residual of the domains only
    auto domRes = [&](vector<double>& Rv) {
        for (size_t i=0; i<Rv.size(); ++i) Rv[i] = 0.0;
        vector<double> Fr(m_nreq + 1, 0.0);
        FEResidualVector RHS(fem, Rv, Fr);
        for (int i=0; i<mesh.Domains(); ++i) {
            FEMultiphasicFSIDomain3D* d3 = dynamic_cast<FEMultiphasicFSIDomain3D*>(&mesh.Domain(i));
            if (d3 && d3->IsActive()) { d3->InternalForces(RHS); d3->InertialForces(RHS); }
        }
    };
    
    // K*d from the element matrices
    auto elemKd = [&](const vector<double>& d, vector<double>& y) {
        for (size_t i=0; i<y.size(); ++i) y[i] = 0.0;
        for (int idom=0; idom<mesh.Domains(); ++idom) {
            FEMultiphasicFSIDomain3D* dom = dynamic_cast<FEMultiphasicFSIDomain3D*>(&mesh.Domain(idom));
            if (dom == nullptr) continue;
            FEMultiphasicFSI* pmat = dynamic_cast<FEMultiphasicFSI*>(dom->GetMaterial());
            if (pmat == nullptr) continue;
            const int nsol = pmat->Solutes();
            const int ndpn = 7 + nsol;
            vector<int> sid(nsol);
            for (int k=0; k<nsol; ++k) sid[k] = pmat->GetSolute(k)->GetSoluteDOF();
            for (int ie=0; ie<dom->Elements(); ++ie) {
                FESolidElement& el = dom->Element(ie);
                const int neln = el.Nodes();
                const int ndof = ndpn*neln;
                matrix ke(ndof, ndof), km(ndof, ndof);
                ke.zero(); km.zero();
                dom->ElementStiffness(el, ke);
                dom->ElementMassMatrix(el, km);
                vector<int> eq(ndof, -1);
                vector<double> dl(ndof, 0.0);
                for (int a=0; a<neln; ++a) {
                    FENode& nd = mesh.Node(el.m_node[a]);
                    for (int l=0; l<ndpn; ++l) {
                        int dof = (l < 3 ? (int)m_dofU[l] : (l < 6 ? (int)m_dofW[l-3] : (l == 6 ? (int)m_dofEF[0] : (int)(m_dofC + sid[l-7]))));
                        int q = nd.m_ID[dof];
                        eq[a*ndpn+l] = q;
                        if (q >= 0) dl[a*ndpn+l] = d[q];
                    }
                }
                for (int r=0; r<ndof; ++r) if (eq[r] >= 0) {
                    double v = 0;
                    for (int c=0; c<ndof; ++c) v += (ke[r][c] + km[r][c])*dl[c];
                    y[eq[r]] += v;
                }
            }
        }
    };
    
    SparseMatrix* pK = m_pK->GetSparseMatrixPtr();
    const double eps = m_chkEps;
    vector<double> zero_ui(m_neq, 0.0), ui(m_neq), Rp(m_neq), Rm(m_neq), Dp(m_neq), Dm(m_neq), Kasm(m_neq), Kel(m_neq);
    
    // directions and the element-matrix product at the state the matrix was assembled at
    // (before any call to Update)
    vector< vector<double> > dirs(ntype, vector<double>(m_neq, 0.0)), Kel0s(ntype, vector<double>(m_neq, 0.0));
    vector<int> cnts(ntype, 0);
    {
        unsigned int sd = 12345u;
        for (int ct=0; ct<ntype; ++ct)
        {
            for (int i=0; i<m_neq; ++i) if (type[i] == ct) {
                sd = sd*1664525u + 1013904223u;
                dirs[ct][i] = 2.0*((sd >> 8) & 0xFFFF)/65535.0 - 1.0;
                cnts[ct]++;
            }
            if (cnts[ct] > 0) elemKd(dirs[ct], Kel0s[ct]);
        }
    }
    
    feLog("\n======== global consistency check (eps = %g) ========\n", eps);
    feLog("   (Kel0 = element sum at the state the matrix was assembled at, Kel = after Update)\n");
    feLog("   col  row   |FDfull|      |FDfull-FDdom| |Kasm+FDdom|  |Kel+FDdom|   |Kasm-Kel|   |Kasm-Kel0|  |Kel0-Kel|\n");
    for (int ct=0; ct<ntype; ++ct)
    {
        vector<double> d = dirs[ct];
        if (cnts[ct] == 0) continue;
        const double e = eps*m_chkScale[ct < 3 ? ct : 3];
        for (int i=0; i<m_neq; ++i) ui[i] = e*d[i];
        Update(ui); Residual(Rp); domRes(Dp);
        for (int i=0; i<m_neq; ++i) ui[i] = -e*d[i];
        Update(ui); Residual(Rm); domRes(Dm);
        Update(zero_ui);
        vector<double> dd = d;
        pK->mult_vector(&dd[0], &Kasm[0]);
        elemKd(d, Kel);
        
        for (int rt=0; rt<ntype; ++rt)
        {
            double nf=0, nfd=0, nka=0, nke=0, nkk=0, nk0=0, nkk0=0;
            int worst = -1; double wv = -1;
            for (int i=0; i<m_neq; ++i) if (type[i] == rt) {
                double ff = (Rp[i]-Rm[i])/(2.0*e), fd = (Dp[i]-Dm[i])/(2.0*e);
                nf += ff*ff; nfd += (ff-fd)*(ff-fd);
                nka += (Kasm[i]+fd)*(Kasm[i]+fd);
                nke += (Kel[i]+fd)*(Kel[i]+fd);
                nkk += (Kasm[i]-Kel[i])*(Kasm[i]-Kel[i]);
                nk0 += (Kasm[i]-Kel0s[ct][i])*(Kasm[i]-Kel0s[ct][i]);
                nkk0 += (Kel0s[ct][i]-Kel[i])*(Kel0s[ct][i]-Kel[i]);
                double w = fabs(Kasm[i]-Kel[i]);
                if (w > wv) { wv = w; worst = i; }
            }
            nf = sqrt(nf); nfd = sqrt(nfd); nka = sqrt(nka); nke = sqrt(nke); nkk = sqrt(nkk); nk0 = sqrt(nk0); nkk0 = sqrt(nkk0);
            if ((nf < 1e-12) && (nka < 1e-12)) continue;
            feLog("   %-4s %-4s  %-12.5e  %-12.5e  %-12.5e  %-12.5e  %-12.5e  %-12.5e  %-12.5e\n", tname(ct).c_str(), tname(rt).c_str(), nf, nfd, nka, nke, nkk, nk0, nkk0);
            if ((nkk > 1e-6*(nf > 1e-12 ? nf : 1.0)) && (worst >= 0)) {
                FENode& nd = mesh.Node(enode[worst]);
                feLog("        largest |Kasm-Kel|: eq %d node %d (%.4g, %.4g, %.4g)  Kasm = %.5e  Kel = %.5e\n", worst, enode[worst]+1, nd.m_r0.x, nd.m_r0.y, nd.m_r0.z, Kasm[worst], Kel[worst]);
            }
        }
    }
    feLog("================================================================\n\n");
}

//-----------------------------------------------------------------------------
//! Update EAS
void FEMultiphasicFSISolver::UpdateEAS(vector<double>& ui)
{
    FEModel& fem = *GetFEModel();
    
    FEMesh& mesh = fem.GetMesh();
    
    // update EAS on shell domains
    for (int i=0; i<mesh.Domains(); ++i) {
        FESSIShellDomain* sdom = dynamic_cast<FESSIShellDomain*>(&mesh.Domain(i));
        if (sdom && sdom->IsActive()) sdom->UpdateEAS(ui);
    }
}

//-----------------------------------------------------------------------------
//! Update EAS
void FEMultiphasicFSISolver::UpdateIncrementsEAS(vector<double>& ui, const bool binc)
{
    FEModel& fem = *GetFEModel();
    
    FEMesh& mesh = fem.GetMesh();
    
    // update EAS on shell domains
    for (int i=0; i<mesh.Domains(); ++i) {
        FESSIShellDomain* sdom = dynamic_cast<FESSIShellDomain*>(&mesh.Domain(i));
        if (sdom && sdom->IsActive()) sdom->UpdateIncrementsEAS(ui, binc);
    }
}

//-----------------------------------------------------------------------------
bool FEMultiphasicFSISolver::InitStep(double time)
{
    FEModel& fem = *GetFEModel();
    
    // get time integration parameters
    FETimeInfo& tp = fem.GetTime();
    tp.alpha = m_alphaf;
    tp.beta  = m_beta;
    tp.gamma = m_gamma;
    tp.alphaf = m_alphaf;
    tp.alpham = m_alpham;
    
    // evaluate load curve values at current (or intermediate) time
    double t = tp.currentTime;
    //    double dt = tp.timeIncrement;
    //    double ta = (t > 0) ? t - (1-m_alpha)*dt : m_alpha*dt;
    //    return FESolver::InitStep(ta);
    return FESolver::InitStep(t);
}

//-----------------------------------------------------------------------------
//! Prepares the data for the first BFGS-iteration.
void FEMultiphasicFSISolver::PrepStep()
{
    FEModel& fem = *GetFEModel();
    
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    
    FETimeInfo& tp = fem.GetTime();
    double dt = tp.timeIncrement;
    tp.currentIteration = m_niter;
    
    // zero total DOFs
    zero(m_Ui);
    zero(m_Vi);
    zero(m_Di);
    zero(m_Fi);
    for (int j=0; j<(int)m_nceq.size(); ++j) if (m_nceq[j]) zero(m_Ci[j]);
    
    // store previous mesh state
    // we need them for strain and acceleration calculations
    FEMesh& mesh = fem.GetMesh();
    for (int i=0; i<mesh.Nodes(); ++i)
    {
        FENode& ni = mesh.Node(i);
        ni.m_rp = ni.m_rt;
        ni.m_vp = ni.get_vec3d(m_dofV[0], m_dofV[1], m_dofV[2]);
        ni.m_ap = ni.m_at;
        ni.m_dp = ni.m_dt = ni.m_d0;
        ni.UpdateValues();
        
        switch (m_pred) {
            case 0:
            {
                // initial guess at start of new time step (default)
                // solid
                ni.m_at = ni.m_ap*(1-0.5/m_beta) - ni.m_vp/(m_beta*dt);
                vec3d vs = ni.m_vp + (ni.m_at*m_gamma + ni.m_ap*(1-m_gamma))*dt;
                ni.set_vec3d(m_dofV[0], m_dofV[1], m_dofV[2], vs);
                
                // solid shell
                vec3d aqp = ni.get_vec3d_prev(m_dofSA[0], m_dofSA[1], m_dofSA[2]);
                vec3d vqp = ni.get_vec3d_prev(m_dofSV[0], m_dofSV[1], m_dofSV[2]);
                vec3d aqt = aqp*(1-0.5/m_beta) - vqp/(m_beta*dt);
                ni.set_vec3d(m_dofSA[0], m_dofSA[1], m_dofSA[2], aqt);
                vec3d vqt = vqp + (aqt*m_gamma + aqp*(1-m_gamma))*dt;
                ni.set_vec3d(m_dofSV[0], m_dofSV[1], m_dofSV[2], vqt);
                
                // fluid
                vec3d awp = ni.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
                ni.set_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2], awp*(m_gamma-1)/m_gamma);
                
                ni.set(m_dofAEF, ni.get_prev(m_dofAEF)*(m_gamma-1)/m_gamma);
                // update nodal concentration
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofAC+j, ni.get_prev(m_dofAC+j)*(m_gamma-1)/m_gamma);
            }
                break;
                
            case 1:
            {
                // initial guess at start of new time step (Zero Ydot)
                ni.m_at = vec3d(0,0,0);
                ni.set_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2],vec3d(0,0,0));
                ni.set(m_dofAEF, 0);
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofAC+j, 0);
                
                ni.set_vec3d(m_dofV[0], m_dofV[1], m_dofV[2], ni.m_vp + ni.m_ap*dt*(1-m_gamma)*m_alphaf);
                vec3d wp = ni.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2]);
                vec3d awp = ni.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
                ni.set_vec3d(m_dofW[0], m_dofW[1], m_dofW[2], wp + awp*dt*(1-m_gamma)*m_alphaf);
                ni.set(m_dofEF[0], ni.get_prev(m_dofEF[0]) + ni.get_prev(m_dofAEF)*dt*(1-m_gamma)*m_alphaf);
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofC+j, ni.get_prev(m_dofC+j) + ni.get_prev(m_dofAC+j)*dt*(1-m_gamma)*m_alphaf);
            }
                break;
                
            case 2:
            {
                // initial guess at start of new time step (Same Ydot)
                vec3d awp = ni.get_vec3d_prev(m_dofAW[0], m_dofAW[1], m_dofAW[2]);
                ni.set_vec3d(m_dofAW[0], m_dofAW[1], m_dofAW[2], awp);
                ni.set(m_dofAEF, ni.get_prev(m_dofAEF));
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofAC+j, ni.get_prev(m_dofAC+j));
                
                ni.set_vec3d(m_dofV[0], m_dofV[1], m_dofV[2], ni.m_vp + ni.m_ap*dt);
                vec3d wp = ni.get_vec3d_prev(m_dofW[0], m_dofW[1], m_dofW[2]);
                ni.set_vec3d(m_dofW[0], m_dofW[1], m_dofW[2], wp + awp*dt);
                ni.set(m_dofEF[0], ni.get_prev(m_dofEF[0]) + ni.get_prev(m_dofAEF)*dt);
                for (int j=0; j<MAX_CDOFS; ++j)
                    ni.set(m_dofC+j, ni.get_prev(m_dofC+j) + ni.get_prev(m_dofAC+j)*dt);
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
        if (bc.IsActive()) bc.PrepStep(ui);
    }
    
    // apply prescribed DOFs for specialized surface loads
    int nsl = fem.ModelLoads();
    for (int i = 0; i < nsl; ++i)
    {
        FEModelLoad& pml = *fem.ModelLoad(i);
        if (pml.IsActive()) pml.PrepStep();
    }

    // do the linear constraints
    fem.GetLinearConstraintManager().PrepStep();
    
    // initialize rigid bodies
    m_rigidSolver.PrepStep(tp, ui);
    
    // initialize material point data
    // NOTE: do this before the stresses are updated
    // TODO: does it matter if the stresses are updated before
    //       the material point data is initialized
    // update domain data
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEDomain& dom = mesh.Domain(i);
        if (dom.IsActive()) dom.PreSolveUpdate(tp);
    }
    
    // update model state
    UpdateModel();
    
    // see if we need to do contact augmentations
    m_baugment = false;
    for (int i = 0; i<fem.SurfacePairConstraints(); ++i)
    {
        FEContactInterface& ci = dynamic_cast<FEContactInterface&>(*fem.SurfacePairConstraint(i));
        if (ci.IsActive() && (ci.m_laugon == FECore::AUGLAG_METHOD)) m_baugment = true;
    }
    
    // see if we need to do incompressible augmentations
    // TODO: Should I do these augmentations in a nlconstraint class instead?
    int ndom = mesh.Domains();
    for (int i = 0; i < ndom; ++i)
    {
        FEDomain* dom = &mesh.Domain(i);
        FE3FieldElasticSolidDomain* dom3f = dynamic_cast<FE3FieldElasticSolidDomain*>(dom);
        if (dom3f && dom3f->DoAugmentations()) m_baugment = true;
        
        FE3FieldElasticShellDomain* dom3fs = dynamic_cast<FE3FieldElasticShellDomain*>(dom);
        if (dom3fs && dom3fs->DoAugmentations()) m_baugment = true;
    }
    
    // see if we have to do nonlinear constraint augmentations
    if (fem.NonlinearConstraints() != 0) m_baugment = true;
}

//-----------------------------------------------------------------------------
bool FEMultiphasicFSISolver::Quasin()
{
    FEModel& fem = *GetFEModel();
    
    vector<double> u0(m_neq);
    vector<double> Rold(m_neq);
    
    // convergence norms
    double    normR1;        // residual norm
    double    normE1;        // energy norm
    double    normD;        // displacement norm
    double    normd;        // displacement increment norm
    double    normV;        // velocity norm
    double    normv;        // velocity increment norm
    double    normRi = 0;    // initial residual norm
    double    normDi = 0;    // initial displacement norm
    double    normVi = 0;    // initial velocity norm
    double    normEi = 0; // initial energy norm
    double    normEm = 0;    // max energy norm
    double    normFi = 0;    // initial dilatation norm
    double    normF;        // current dilatation norm
    double    normf;        // incremement dilatation norm
    
    // get number of DOFS
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    
    // solute convergence data
    vector<double>    normCi(MAX_CDOFS);    // initial concentration norm
    vector<double>    normC(MAX_CDOFS);    // current concentration norm
    vector<double>    normc(MAX_CDOFS);    // incremement concentration norm
    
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

    // reforms of the stiffness matrix from here on are reforms in the middle of the time step
    if (m_blk) m_blk->BeginIterations();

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
        }
        if ((istep >= m_chkStep) && (istep < m_chkStep + m_chkCount)) { if (m_chkElem) CheckGlobalConsistency(); CheckTangent(); if (m_chkElem) CheckElementTangent(); }
    }
    
    // data for the staggered (mixture <-> solute) passes of a sequential solve
    const bool bseq = (m_solve_strategy == SOLVE_SEQUENTIAL);
    int niterPrev = 0;          // iterations of previous passes (sequential solve)
    if (bseq && ((int)m_bsoleq.size() != m_neq)) BuildSoluteEquationFlags();
    bool mix_converged = false; // set to true once the mixture (u, w, ef) has converged
    int nmixPass = 1;           // number of mixture passes in this time step
    double normRm0 = 0.0;       // (squared) mixture residual norm at the start of the solute pass
    double normRm = 0.0;        // (squared) mixture residual norm during the solute pass

    // loop until converged or when max nr of reformations reached
    bool bconv = false;        // convergence flag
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
                // pass when the mixture is coupled to the solutes (e.g., osmotic stress)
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
        
        // extract the velocity and dilatation increments
        GetDisplacementData(m_di, m_ui);
        GetVelocityData(m_vi, m_ui);
        GetDilatationData(m_fi, m_ui);
        
        // set initial convergence norms
        if (m_niter == 0)
        {
            normRi = fabs(m_R0*m_R0);
            normEi = fabs(m_ui*m_R0);
            normDi = fabs(m_di*m_di);
            normVi = fabs(m_vi*m_vi);
            normFi = fabs(m_fi*m_fi);
            normEm = normEi;
        }
        
        // calculate norms
        // update all degrees of freedom
        for (int i=0; i<m_neq; ++i) m_Ui[i] += s*m_ui[i];

        // keep the accumulated increments consistent with clipped nodal concentrations
        ClipAccumulatedConcentrations();

        // update displacements
        for (int i = 0; i<m_ndeq; ++i) m_Di[i] += s*m_di[i];
        
        // update velocities
        for (int i = 0; i<m_nveq; ++i) m_Vi[i] += s*m_vi[i];
        
        // update dilatations
        for (int i = 0; i<m_nfeq; ++i) m_Fi[i] += s*m_fi[i];
        
        // calculate the norms
        normR1 = m_R1*m_R1;
        normd  = (m_di*m_di)*(s*s);
        normD  = m_Di*m_Di;
        normv  = (m_vi*m_vi)*(s*s);
        normV  = m_Vi*m_Vi;
        normf  = (m_fi*m_fi)*(s*s);
        normF  = m_Fi*m_Fi;
        normE1 = s*fabs(m_ui*m_R1);
        
        // check for nans
        if (ISNAN(normR1)) throw NANInResidualDetected();
        
        // check residual norm
        if ((m_Rtol > 0) && (normR1 > m_Rtol*normRi)) bconv = false;
        
        // check displacement norm
        if ((m_Dtol > 0) && (normd  > (m_Dtol*m_Dtol)*normD )) bconv = false;
        
        // check velocity norm
        if ((m_Vtol > 0) && (normv  > (m_Vtol*m_Vtol)*normV )) bconv = false;
        
        // check dilatation norm
        if ((m_Ftol > 0) && (normf  > (m_Ftol*m_Ftol)*normF )) bconv = false;
        
        // check energy norm
        if ((m_Etol > 0) && (normE1 > m_Etol*normEi)) bconv = false;
        
        // check linestep size
        if ((m_lineSearch->m_LStol > 0) && (s < m_lineSearch->m_LSmin)) bconv = false;
        
        // check energy divergence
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
        feLog("\t   displacement     %15le %15le %15le \n", normDi, normd ,(m_Dtol*m_Dtol)*normD );
        feLog("\t   velocity         %15le %15le %15le \n", normVi, normv ,(m_Vtol*m_Vtol)*normV );
        feLog("\t   dilatation       %15le %15le %15le \n", normFi, normf ,(m_Ftol*m_Ftol)*normF );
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
                normDi = normd;
                normVi = normv;
                normFi = normf;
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
                    // report the number of iterations of this mixture pass (used by flow_reform=adaptive)
                    if (m_blk) m_blk->NoteMixtureIterations(m_niter + 1);
                    mix_converged = true;
                    bconv = false;
                    m_qnstrategy->m_nups = 0;
                    niterPrev += m_niter + 1;
                    m_niter = -1;
                    Residual(m_R0);
                    normRm0 = 0.0;
                    for (int i = 0; i < m_neq; ++i) if (!m_bsoleq[i]) normRm0 += m_R0[i]*m_R0[i];
                    normRm = normRm0;
                    feLog("\n*** Mixture (solid, fluid, dilatation) converged. Now solving for solutes.\n");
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
                // (osmotic stress, solute drag, osmotic pressure boundary conditions), solve for
                // the mixture again.
                const double rtolm = 1e-6;
                if (m_blk) m_blk->NoteSoluteIterations(m_niter + 1);
                if (normRm > normRm0*(1.0 + rtolm) + m_Rmin)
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

    // notify that the quasi-Newton loop has finished (used by e.g. the stiffness diagnostic)
    // include the iterations of all the passes of a sequential solve in the iteration count
    m_niter += niterPrev;

    GetFEModel()->DoCallback(CB_QUASIN_CONVERGED);
    
    // if converged we update the total velocities
    if (bconv)
    {
        ClipConcentrationsAfterConvergence();
        UpdateIncrementsEAS(m_Ui, false);
        UpdateIncrements(m_Ut, m_Ui, true);
    }
    
    return bconv;
}

//-----------------------------------------------------------------------------
//! Linear system used for sequential solves. It drops the coupling block that links the
//! solid, fluid, and dilatation equations to the solute unknowns, so that the assembled
//! matrix is block lower-triangular:
//!   [ K_mm   0   ] [dm]   [R_m]
//!   [ K_cm  K_cc ] [dc] = [R_c]
//! where m denotes the mixture (u, w, ef) unknowns. The mixture pass (R_c = 0) then yields
//! dm = K_mm^-1 R_m and the solute pass (R_m = 0) yields dm = 0 and dc = K_cc^-1 R_c.
//! The coupling of the mixture to the solutes is resolved by the outer staggered iterations
//! in Quasin().
class FEMultiphasicFSISequentialLinearSystem : public FESolidLinearSystem
{
public:
    FEMultiphasicFSISequentialLinearSystem(FEModel* fem, FERigidSolver* rigidSolver, FEGlobalMatrix& K, vector<double>& F, vector<double>& u, bool bsymm, double alpha, int nreq, const vector<bool>& bsoleq)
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

bool FEMultiphasicFSISolver::StiffnessMatrix()
{
    FEModel& fem = *GetFEModel();
    
    const FETimeInfo& tp = fem.GetTime();
    
    // get the mesh
    FEMesh& mesh = fem.GetMesh();
    
    if ((m_solve_strategy == SOLVE_SEQUENTIAL) && ((int)m_bsoleq.size() != m_neq)) BuildSoluteEquationFlags();
    FEMultiphasicFSISequentialLinearSystem LSseq(&fem, &m_rigidSolver, *m_pK, m_Fd, m_ui, (m_msymm == REAL_SYMMETRIC), m_alphaf, m_nreq, m_bsoleq);
    FESolidLinearSystem LScpl(&fem, &m_rigidSolver, *m_pK, m_Fd, m_ui, (m_msymm == REAL_SYMMETRIC), m_alphaf, m_nreq);
    FESolidLinearSystem& LS = (m_solve_strategy == SOLVE_SEQUENTIAL ? (FESolidLinearSystem&)LSseq : LScpl);
    
    // with active-block assembly only the block of the current pass is evaluated
    int asmMode = 0;
    if (m_blk && m_blk->ActiveAssembly()) asmMode = (m_blk->Mode() == FEBlockSplitSolver::SOLUTE ? 2 : 1);
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEMultiphasicFSIDomain* md = dynamic_cast<FEMultiphasicFSIDomain*>(&mesh.Domain(i));
        if (md) md->SetAssemblyMode(asmMode);
    }
    
    // calculate the stiffness matrix for each domain
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEDomain& dom = mesh.Domain(i);
        if (dom.IsActive()) {
            FEFluidDomain* fdom = dynamic_cast<FEFluidDomain*>(&dom);
            FEFluidFSIDomain* fsidom = dynamic_cast<FEFluidFSIDomain*>(&dom);
            FEBiphasicFSIDomain* bfsidom = dynamic_cast<FEBiphasicFSIDomain*>(&dom);
            FEMultiphasicFSIDomain* mfsidom = dynamic_cast<FEMultiphasicFSIDomain*>(&dom);
            FEElasticDomain* edom = dynamic_cast<FEElasticDomain*>(&dom);
            if (fdom) fdom->StiffnessMatrix(LS);
            else if (fsidom) fsidom->StiffnessMatrix(LS);
            else if (bfsidom) bfsidom->StiffnessMatrix(LS);
            else if (mfsidom) mfsidom->StiffnessMatrix(LS);
            else if (edom) edom->StiffnessMatrix(LS);
        }
    }
    
    // calculate the body force stiffness matrix for each domain
    // but not for solid domains (since they have no mass in FSI)
    int NBL = fem.ModelLoads();
    for (int j = 0; j<NBL; ++j)
    {
        FEBodyForce* pbf = dynamic_cast<FEBodyForce*>(fem.ModelLoad(j));
        if (pbf && pbf->IsActive())
        {
            for (int i = 0; i<pbf->Domains(); ++i)
            {
                FEDomain* dom = pbf->Domain(i);
                if (dom->IsActive())
                {
                    FEFluidDomain* fdom = dynamic_cast<FEFluidDomain*>(dom);
                    FEFluidFSIDomain* fsidom = dynamic_cast<FEFluidFSIDomain*>(dom);
                    FEBiphasicFSIDomain* bfsidom = dynamic_cast<FEBiphasicFSIDomain*>(dom);
                    FEMultiphasicFSIDomain* mfsidom = dynamic_cast<FEMultiphasicFSIDomain*>(dom);
                    FEElasticDomain* edom = dynamic_cast<FEElasticDomain*>(dom);
                    if (fdom) fdom->BodyForceStiffness(LS, *pbf);
                    else if (fsidom) fsidom->BodyForceStiffness(LS, *pbf);
                    else if (bfsidom) bfsidom->BodyForceStiffness(LS, *pbf);
                    else if (mfsidom) mfsidom->BodyForceStiffness(LS, *pbf);
                    else if (edom)
                    {
                        FESolidMaterial* mat = dynamic_cast<FESolidMaterial*>(dom->GetMaterial());
                        if (mat && (mat->IsRigid()==false)) edom->BodyForceStiffness(LS, *pbf);
                    }
                }
            }
        }
    }
    
    // TODO: add body force stiffness for rigid bodies
    
    // Add mass matrix
    //    FEAnalysis* pstep = fem.GetCurrentStep();
    //    if (pstep->m_nanalysis == FEMultiphasicFSIAnalysis::DYNAMIC)
    {
        // scale factor
        double dt = tp.timeIncrement;
        double a = tp.alpham / (m_beta*dt*dt);
        // loop over all domains (except rigid)
        for (int i = 0; i<mesh.Domains(); ++i)
        {
            FEDomain& dom = mesh.Domain(i);
            if (dom.IsActive())
            {
                FEFluidDomain* fdom = dynamic_cast<FEFluidDomain*>(&dom);
                FEFluidFSIDomain* fsidom = dynamic_cast<FEFluidFSIDomain*>(&dom);
                FEBiphasicFSIDomain* bfsidom = dynamic_cast<FEBiphasicFSIDomain*>(&dom);
                FEMultiphasicFSIDomain* mfsidom = dynamic_cast<FEMultiphasicFSIDomain*>(&dom);
                FEElasticDomain* edom = dynamic_cast<FEElasticDomain*>(&dom);
                if (fdom) fdom->MassMatrix(LS);
                else if (fsidom) fsidom->MassMatrix(LS);
                else if (bfsidom) bfsidom->MassMatrix(LS);
                else if (mfsidom) mfsidom->MassMatrix(LS);
                else if (edom)
                {
                    FESolidMaterial* mat = dynamic_cast<FESolidMaterial*>(dom.GetMaterial());
                    if (mat && (mat->IsRigid() == false)) edom->MassMatrix(LS, a);
                }
            }
        }
        
        m_rigidSolver.RigidMassMatrix(LS, tp);
    }
    
    // calculate contact stiffness
    ContactStiffness(LS);
    
    // calculate nonlinear constraint stiffness
    // note that this is the contribution of the
    // constraints enforced with augmented lagrangian
    NonLinearConstraintStiffness(LS, tp);
    
    // calculate the stiffness contributions for the rigid forces
    for (int i = 0; i<fem.ModelLoads(); ++i) fem.ModelLoad(i)->StiffnessMatrix(LS);
    
    // add contributions from rigid bodies
    m_rigidSolver.StiffnessMatrix(*m_pK, tp);
    
    return true;
}

//-----------------------------------------------------------------------------
//! Calculate the stiffness contribution due to nonlinear constraints
void FEMultiphasicFSISolver::NonLinearConstraintStiffness(FELinearSystem& LS, const FETimeInfo& tp)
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

void FEMultiphasicFSISolver::ContactStiffness(FELinearSystem& LS)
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
void FEMultiphasicFSISolver::ContactForces(FEGlobalVector& R)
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

bool FEMultiphasicFSISolver::Residual(vector<double>& R)
{
    FEModel& fem = *GetFEModel();
    
    // get the time information
    const FETimeInfo& tp = fem.GetTime();
    
    // initialize residual with concentrated nodal loads
    zero(R);
    
    // zero nodal reaction forces
    zero(m_Fr);
    
    // setup the global vector
    FEResidualVector RHS(fem, R, m_Fr);
    
    // zero rigid body reaction forces
    m_rigidSolver.Residual();
    
    // get the mesh
    FEMesh& mesh = fem.GetMesh();
    
    // calculate the internal (stress) forces
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEDomain& dom = mesh.Domain(i);
        if (dom.IsActive())
        {
            FEFluidDomain* fdom = dynamic_cast<FEFluidDomain*>(&dom);
            FEFluidFSIDomain* fsidom = dynamic_cast<FEFluidFSIDomain*>(&dom);
            FEBiphasicFSIDomain* bfsidom = dynamic_cast<FEBiphasicFSIDomain*>(&dom);
            FEMultiphasicFSIDomain* mfsidom = dynamic_cast<FEMultiphasicFSIDomain*>(&dom);
            FEElasticDomain* edom = dynamic_cast<FEElasticDomain*>(&dom);
            if (fdom) fdom->InternalForces(RHS);
            else if (fsidom) fsidom->InternalForces(RHS);
            else if (bfsidom) bfsidom->InternalForces(RHS);
            else if (mfsidom) mfsidom->InternalForces(RHS);
            else if (edom)
            {
                FESolidMaterial* mat = dynamic_cast<FESolidMaterial*>(dom.GetMaterial());
                if (mat && (mat->IsRigid() == false)) edom->InternalForces(RHS);
            }
        }
    }
    
    // calculate the body forces
    for (int j = 0; j<fem.ModelLoads(); ++j)
    {
        FEBodyForce* pbf = dynamic_cast<FEBodyForce*>(fem.ModelLoad(j));
        if (pbf && pbf->IsActive())
        {
            for (int i = 0; i<pbf->Domains(); ++i)
            {
                FEDomain* dom = pbf->Domain(i);
                if (dom->IsActive())
                {
                    FEFluidDomain* fdom = dynamic_cast<FEFluidDomain*>(dom);
                    FEFluidFSIDomain* fsidom = dynamic_cast<FEFluidFSIDomain*>(dom);
                    FEBiphasicFSIDomain* bfsidom = dynamic_cast<FEBiphasicFSIDomain*>(dom);
                    FEMultiphasicFSIDomain* mfsidom = dynamic_cast<FEMultiphasicFSIDomain*>(dom);
                    FEElasticDomain* edom = dynamic_cast<FEElasticDomain*>(dom);
                    if (fdom) fdom->BodyForce(RHS, *pbf);
                    else if (fsidom) fsidom->BodyForce(RHS, *pbf);
                    else if (bfsidom) bfsidom->BodyForce(RHS, *pbf);
                    else if (mfsidom) mfsidom->BodyForce(RHS, *pbf);
                    else if (edom)
                    {
                        FESolidMaterial* mat = dynamic_cast<FESolidMaterial*>(dom->GetMaterial());
                        if (mat && (mat->IsRigid()==false)) edom->BodyForce(RHS, *pbf);
                    }
                }
            }
        }
    }
    
    // allocate F
    vector<double> F;
    
    FEAnalysis* pstep = fem.GetCurrentStep();
    
    // calculate inertial forces
    for (int i=0; i<mesh.Domains(); ++i)
    {
        FEDomain& dom = mesh.Domain(i);
        if (dom.IsActive())
        {
            FEFluidDomain* fdom = dynamic_cast<FEFluidDomain*>(&dom);
            FEFluidFSIDomain* fsidom = dynamic_cast<FEFluidFSIDomain*>(&dom);
            FEBiphasicFSIDomain* bfsidom = dynamic_cast<FEBiphasicFSIDomain*>(&dom);
            FEMultiphasicFSIDomain* mfsidom = dynamic_cast<FEMultiphasicFSIDomain*>(&dom);
            FEElasticDomain* edom = dynamic_cast<FEElasticDomain*>(&dom);
            if (fdom) fdom->InertialForces(RHS);
            else if (fsidom) fsidom->InertialForces(RHS);
            else if (bfsidom) bfsidom->InertialForces(RHS);
            else if (mfsidom) mfsidom->InertialForces(RHS);
            else if (edom && (pstep->m_nanalysis == FEMultiphasicFSIAnalysis::DYNAMIC))
            {
                FESolidMaterial* mat = dynamic_cast<FESolidMaterial*>(dom.GetMaterial());
                if (mat && (mat->IsRigid()==false)) edom->InertialForces(RHS, F);
            }
        }
    }
    
    // update rigid bodies
    if (pstep->m_nanalysis == FEMultiphasicFSIAnalysis::DYNAMIC) m_rigidSolver.InertialForces(RHS, tp);
    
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
        if (mli.IsActive()) mli.LoadVector(RHS);
    }
    
    // set the nodal reaction forces
    // TODO: Is this a good place to do this?
    for (int i=0; i<mesh.Nodes(); ++i)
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
//! calculate the nonlinear constraint forces
void FEMultiphasicFSISolver::NonLinearConstraintForces(FEGlobalVector& R, const FETimeInfo& tp)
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
//! Clip negative nodal concentrations to zero once, after the (sequential) Newton
//! iterations have converged (option positive_after_convergence). The Newton iterations
//! themselves are not altered, so the line search sees the true Newton direction.
void FEMultiphasicFSISolver::ClipConcentrationsAfterConvergence()
{
    if (!m_clipAfter) return;
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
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
void FEMultiphasicFSISolver::ClipAccumulatedConcentrations()
{
    if ((m_forcePositive == false) || m_clipAfter) return;
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
    for (int i = 0; i < mesh.Nodes(); ++i)
    {
        FENode& node = mesh.Node(i);
        for (int j = 0; j < MAX_CDOFS; ++j)
        {
            int n = node.m_ID[m_dofC + j];
            if ((n >= 0) && (m_Ut[n] + m_Ui[n] < 0.0)) m_Ui[n] = -m_Ut[n];
        }
    }
}

//-----------------------------------------------------------------------------
//! Flag all equations (free or prescribed) associated with solute concentrations
void FEMultiphasicFSISolver::BuildSoluteEquationFlags()
{
    FEModel& fem = *GetFEModel();
    FEMesh& mesh = fem.GetMesh();
    DOFS& fedofs = fem.GetDOFS();
    int MAX_CDOFS = fedofs.GetVariableSize(FEBioMultiphasicFSI::GetVariableName(FEBioMultiphasicFSI::FLUID_CONCENTRATION));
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
    }
}
