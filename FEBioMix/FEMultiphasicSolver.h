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
#include <FECore/FENewtonSolver.h>
#include <FEBioMech/FERigidSolver.h>
#include <FECore/FEDofList.h>
#include "febiomix_api.h"

class LinearSolver;
class FEBlockSplitSolver;

//-----------------------------------------------------------------------------
// This class adds additional functionality to the FESolidSolver2 to solve
// solute problems. 
class FEBIOMIX_API FEMultiphasicSolver : public FENewtonSolver
{
public:
	//! con/descructor
	FEMultiphasicSolver(FEModel* pfem);
	virtual ~FEMultiphasicSolver();

	//! Initialize data structures
	bool Init() override;

	//! Initialize equations
	bool InitEquations() override;

	//! prepares the data for the first QN iteration
	void PrepStep() override;

	//! Performs a Newton-Raphson iteration
	bool Quasin() override;

	//! serialize data to/from dump file
	void Serialize(DumpStream& ar) override;

	//! Generate warnings if needed
	void SolverWarnings();

	//! preferred matrix type should be unsymmetric.
	Matrix_Type PreferredMatrixType() const override { return REAL_UNSYMMETRIC; };

public:
	void Update(vector<double>& ui) override;

	//! update contact
	void UpdateModel() override;

	//! Update EAS
	void UpdateEAS(vector<double>& ui);
	void UpdateIncrementsEAS(vector<double>& ui, const bool binc);

	//! update kinematics
	virtual void UpdateKinematics(vector<double>& ui);

	//! Update poroelastic data
	void UpdatePoro(vector<double>& ui);

	//! Update solute data
	void UpdateSolute(vector<double>& ui);

public:
	//! Calculates residual (overridden from FESolidSolver2)
	bool Residual(vector<double>& R) override;

	//! calculates the global stiffness matrix (overridden from FESolidSolver2)
	bool StiffnessMatrix() override;

	void ContactForces(FEGlobalVector& R);

	void ContactStiffness(FELinearSystem& LS);

	void NonLinearConstraintForces(FEGlobalVector& R, const FETimeInfo& tp);

	void NonLinearConstraintStiffness(FELinearSystem& LS, const FETimeInfo& tp);

protected:
	void GetDisplacementData(vector<double>& di, vector<double>& ui);
	void GetPressureData(vector<double>& pi, vector<double>& ui);
	void GetConcentrationData(vector<double>& ci, vector<double>& ui, const int sol);

	//! build the flags identifying solute equations (free and prescribed)
	void BuildSoluteEquationFlags();

	//! clip negative nodal concentrations once, after the Newton iterations have converged
	void ClipConcentrationsAfterConvergence();

	//! debug aid: compare K*d with finite differences of the residual (see check_tangent_step)
	void CheckTangent();
	int StepperIterations() const override { return (m_stepIter >= 0 ? m_stepIter : m_niter); }

public:	// Parameters
	double	m_Dtol;				//!< displacement tolerance
	double	m_Ctol;				//!< concentration tolerance
	double	m_Ptol;				//!< pressure tolerance
	bool	m_forcePositive;	//!< force conentrations to remain positive
	bool	m_clipAfter;		//!< clip negative concentrations only once, after the step has converged

	// tangent check (debug aid)
	int		m_chkStep;			//!< first time step at which the tangent is checked (0 = off)
	int		m_chkCount;			//!< number of consecutive time steps to check
	double	m_chkEps;			//!< finite difference step
	bool	m_chkSweep;			//!< repeat each column with the step times 0.1, 1 and 10
	bool	m_chkRefresh;		//!< apply the prescribed values (Update) and reassemble K before checking

public:
	// equation numbers
	int		m_ndeq;				//!< number of equations related to displacement dofs
	int		m_npeq;				//!< number of equations related to pressure dofs
	int		m_nreq;			//!< start of rigid body equations
	vector<int>		m_nceq;	//!< number of equations related to concentration dofs

	vector<double> m_Fr;	//!< nodal reaction forces
	vector<double> m_Uip;	//!< previous converged displacement increment

	// poro data
	vector<double>	m_di;	//!< displacement increment vector
	vector<double>	m_Di;	//!< total displacement vector for iteration
	vector<double>	m_pi;	//!< pressure increment vector
	vector<double>	m_Pi;	//!< Total pressure vector for iteration

	// solute data
	vector< vector<double> >	m_ci;	//!< concentration increment vector
	vector< vector<double> >	m_Ci;	//!< Total concentration vector for iteration

protected:
	FEDofList	m_dofU, m_dofV;
	FEDofList	m_dofRQ;
	FEDofList	m_dofSU, m_dofSV, m_dofSA;
	int	m_dofP;		//!< pressure dof index
	int	m_dofSP;	//!< shell pressure dof index
	int	m_dofC;		//!< concentration dof index
	int	m_dofSC;	//!< shell concentration dof

	FERigidSolverNew	m_rigidSolver;

protected:
	enum SOLVE_STRATEGY {
		SOLVE_COUPLED,		// monolithic solution approach
		SOLVE_SEQUENTIAL	// first solve solid and fluid pressure (u, p), then solutes
	};
	int				m_solve_strategy;	//!< solution strategy
	double			m_seqTol;			//!< sequential solve: skip another mixture pass if the mixture residual induced by the solute update is below this fraction of the largest of the first mixture residual and the residual induced by the first solute update (0 = off)
	int				m_stepIterPolicy;	//!< iterations reported to the time stepper in sequential solves: 0 = largest pass, 1 = total
	int				m_stepIter;			//!< iterations reported to the time stepper (-1 = use m_niter)
	int				m_maxSeqPasses;		//!< max number of mixture/solute passes per time step in sequential solves
	vector<bool>	m_bsoleq;			//!< flags identifying solute equations

	// block-split sequential solve: the mixture (u, p) and solute systems are factored
	// and solved separately, each with only its own degrees of freedom
	enum SOLUTE_REFORM {
		SOLUTE_REFORM_STEP,			// K_cc is factored whenever the stiffness matrix is reformed
		SOLUTE_REFORM_PASS,			// K_cc is factored at the start of each solute pass
		SOLUTE_REFORM_ADAPTIVE		// K_cc factorization is reused (lagged) across time steps until a trigger fires
	};
	bool			m_blockSplit;		//!< split the sequential linear system into mixture and solute blocks
	int				m_soluteReform;		//!< policy for factoring the solute block
	int				m_maxSoluteLag;		//!< adaptive: max nr of time steps a K_cc factorization is reused
	int				m_soluteLagIters;	//!< adaptive: refactor when the last solute pass needed more iterations
	double			m_soluteLagDtTol;	//!< adaptive: refactor when dt changed by more than this fraction
	FEBlockSplitSolver*	m_blk;			//!< the block-split linear solver (null if not used)
	LinearSolver*	m_origSolver;		//!< the linear solver wrapped by m_blk

	//! install/remove the block-split linear solver
	bool InstallBlockSplit();
	void RemoveBlockSplit();

protected:
	// obsolete parameters
	double  m_rhoi = -2;
	double	m_alpha = 1;
	double	m_beta = 0.25;
	double	m_gamma = 0.5;
	bool	m_logSolve = false;
	int		m_arcLength = 0;
	double	m_al_scale = 0;

	// declare the parameter list
	DECLARE_FECORE_CLASS();
};
