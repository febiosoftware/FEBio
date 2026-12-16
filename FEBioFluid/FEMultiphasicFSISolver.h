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



#pragma once
#include <FECore/FENewtonSolver.h>
#include <FECore/FETimeInfo.h>
#include <FECore/FEGlobalVector.h>
#include <FEBioMech/FERigidSolver.h>
#include <FECore/FEDofList.h>
#include "febiofluid_api.h"

class LinearSolver;
class FEBlockSplitSolver;

//-----------------------------------------------------------------------------
//! The FEFluidFSISolver class solves fluid-FSI problems
//! It can deal with quasi-static and dynamic problems
//!
class FEBIOFLUID_API FEMultiphasicFSISolver : public FENewtonSolver
{
public:
    //! constructor
    FEMultiphasicFSISolver(FEModel* pfem);
    
    //! destructor
    ~FEMultiphasicFSISolver();
    
    //! serialize data to/from dump file
    void Serialize(DumpStream& ar) override;
    
    //! Initializes data structures
    bool Init() override;
    
    //! initialize the step
    bool InitStep(double time) override;
    
    //! Initialize linear equation system
    bool InitEquations() override;
    
    //! Generate warnings if needed
    void SolverWarnings();
    
	//! preferred matrix type should be unsymmetric.
	Matrix_Type PreferredMatrixType() const override { return REAL_UNSYMMETRIC; };

public:
    //{ --- evaluation and update ---
    //! Perform an update
    void Update(vector<double>& ui) override;
    
    //! update nodal positions, velocities, accelerations, etc.
    void UpdateKinematics(vector<double>& ui);
    
    //! Update EAS
    void UpdateEAS(vector<double>& ui);

    //! debug: compare the assembled tangent with central finite differences of the residual, block by block
    void CheckTangent();
    void CheckElementTangent();
    void CheckGlobalConsistency();
    void UpdateIncrementsEAS(vector<double>& ui, const bool binc);
    
    //! update DOF increments
    virtual void UpdateIncrements(vector<double>& Ui, vector<double>& ui, bool emap);
    //}
    
    //{ --- Solution functions ---
    
    //! prepares the data for the first QN iteration
    void PrepStep() override;
    
    //! Performs a Newton-Raphson iteration
    bool Quasin() override;
    
    //{ --- Stiffness matrix routines ---
    
    //! calculates the global stiffness matrix
    bool StiffnessMatrix() override;
    
    //! contact stiffness
    void ContactStiffness(FELinearSystem& LS);
    
    //! calculates stiffness contributon of nonlinear constraints
    void NonLinearConstraintStiffness(FELinearSystem& LS, const FETimeInfo& tp);
    
    //{ --- Residual routines ---
    
    //! Calculate the contact forces
    void ContactForces(FEGlobalVector& R);
    
    //! Calculates residual
    bool Residual(vector<double>& R) override;
    
    //! Calculate nonlinear constraint forces
    void NonLinearConstraintForces(FEGlobalVector& R, const FETimeInfo& tp);
    
protected:
    void GetDisplacementData(vector<double>& xi, vector<double>& ui);
    void GetVelocityData(vector<double>& vi, vector<double>& ui);
    void GetDilatationData(vector<double>& ei, vector<double>& ui);
    void GetConcentrationData(vector<double>& ci, vector<double>& ui, const int sol);

    //! make the accumulated solution increment consistent with clipped (non-negative) nodal concentrations
    void ClipAccumulatedConcentrations();
    void ClipConcentrationsAfterConvergence();

    //! build the flags identifying solute equations (free and prescribed)
    void BuildSoluteEquationFlags();

public:
    // convergence tolerances
    double    m_Dtol;            //!< displacement tolerance
    double    m_Vtol;            //!< velocity tolerance
    double    m_Ftol;            //!< dilatation tolerance
    double  m_Ctol;     //!< concentration tolerance
    double  m_minJf;        //!< minimum allowable compression ratio
    bool    m_forcePositive;    //!< force conentrations to remain positive
    bool    m_clipAfter;        //!< clip negative concentrations only once, after the step has converged

    // tangent verification (debug)
    int     m_chkStep;          //!< first time step at which the tangent is checked (0 = off)
    int     m_chkCount;         //!< number of consecutive time steps to check
    double  m_chkEps;           //!< finite difference step
    double  m_chkScale[4];      //!< multipliers of the step for the u, w, J^f and c columns
    bool    m_chkSweep;         //!< repeat each column with the step times 0.1, 1 and 10
    int     m_chkNode;          //!< element check: also check every element containing this node (1-based id, 0 = off)
    bool    m_chkRefresh;       //!< before the checks, apply the prescribed values (Update) and reassemble K at that state
    bool    m_chkElem;          //!< also compare element matrices with finite differences of the element residuals
    
public:
    // equation numbers
    int     m_nreq;         //!< start of rigid body equations
    int        m_ndeq;            //!< number of equations related to displacement dofs
    int        m_nveq;            //!< number of equations related to velocity dofs
    int        m_nfeq;            //!< number of equations related to dilatation dofs
    int            m_nseq;        //!< total number of concentration dofs
    vector<int> m_nceq;     //!< number of equations related to concentration dofs
    
public:
    vector<double> m_Fr;    //!< nodal reaction forces
    vector<double> m_di;    //!< displacement increment vector
    vector<double> m_Di;    //!< Total displacement vector for iteration
    vector<double> m_vi;    //!< velocity increment vector
    vector<double> m_Vi;    //!< Total velocity vector for iteration
    vector<double> m_fi;    //!< dilatation increment vector
    vector<double> m_Fi;    //!< Total dilatation vector for iteration
    
    // solute data
    vector< vector<double> >    m_ci;    //!< concentration increment vector
    vector< vector<double> >    m_Ci;    //!< Total concentration vector for iteration
    
    // generalized alpha method
    double  m_rhoi;         //!< spectral radius (rho infinity)
    double  m_alphaf;       //!< alpha step for Y={v,e}
    double  m_alpham;       //!< alpha step for Ydot={∂v/∂t,∂e/∂t}
    double  m_beta;         //!< beta
    double  m_gamma;        //!< gamma
    int     m_pred;         //!< predictor method
    int     m_order;        //!< generalized-alpha integration order
    
protected:
    FEDofList    m_dofU;        // solid displacement
    FEDofList    m_dofV;        // solid velocity
    FEDofList    m_dofSU;    // shell displacement
    FEDofList    m_dofSV;    // shell velocity
    FEDofList    m_dofSA;    // shell acceleration
    FEDofList    m_dofR;        // rigid body rotations
    FEDofList    m_dofVF;    // fluid velocity
    FEDofList    m_dofAF;    // material time derivative of fluid velocity
    FEDofList    m_dofW;        // fluid velocity relative to solid
    FEDofList    m_dofAW;    // material time derivative of fluid velocity relative to solid
    FEDofList    m_dofEF;    // fluid dilatation
    int          m_dofAEF;    // material time derivative of fluid dilatation
    int          m_dofC;
    int          m_dofAC;
    
protected:
    enum SOLVE_STRATEGY {
        SOLVE_COUPLED,          // monolithic solution approach
        SOLVE_SEQUENTIAL        // first solve solid and fluid (u, w, ef), then solutes
    };
    int             m_solve_strategy;   //!< solution strategy
    int             m_maxSeqPasses;     //!< max number of mixture/solute passes per time step in sequential solves
    vector<bool>    m_bsoleq;           //!< flags identifying solute equations

protected:
    // block-split sequential solve: the mixture (u, w, ef) and solute systems are factored
    // and solved separately, each with only its own degrees of freedom
    enum SOLUTE_REFORM {
        SOLUTE_REFORM_STEP,         // K_cc is factored whenever the stiffness matrix is reformed
        SOLUTE_REFORM_PASS,         // K_cc is factored at the start of each solute pass
        SOLUTE_REFORM_ADAPTIVE      // K_cc factorization is reused (lagged) across time steps until a trigger fires
    };
    bool            m_activeAsm;        //!< evaluate only the stiffness block of the active pass (requires the block split)
    bool            m_blockSplit;       //!< split the sequential linear system into mixture and solute blocks
    int             m_soluteReform;     //!< policy for factoring the solute block
    int             m_maxSoluteLag;     //!< adaptive: max nr of time steps a K_cc factorization is reused
    int             m_soluteLagIters;   //!< adaptive: refactor when the last solute pass needed more iterations
    double          m_soluteLagDtTol;   //!< adaptive: refactor when dt changed by more than this fraction
    enum FLOW_REFORM {
        FLOW_REFORM_STEP,           // flow block is factored whenever the stiffness matrix is reformed
        FLOW_REFORM_ADAPTIVE        // flow block factorization is reused (lagged) across time steps until a trigger fires
    };
    int             m_flowReform;       //!< policy for factoring the flow block
    int             m_maxFlowLag;       //!< adaptive: max nr of time steps a flow block factorization is reused
    int             m_flowLagIters;     //!< adaptive: refactor when the last flow pass needed more iterations
    double          m_flowLagDtTol;     //!< adaptive: refactor when dt changed by more than this fraction
    FEBlockSplitSolver* m_blk;          //!< the block-split linear solver (null if not used)
    LinearSolver*   m_origSolver;       //!< the linear solver wrapped by m_blk

    //! install/remove the block-split linear solver
    bool InstallBlockSplit();
    void RemoveBlockSplit();

protected:
    FERigidSolverNew    m_rigidSolver;
    
    // declare the parameter list
    DECLARE_FECORE_CLASS();
};
