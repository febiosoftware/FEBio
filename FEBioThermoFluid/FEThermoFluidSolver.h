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
#include <FECore/FETimeInfo.h>
#include <FECore/FEGlobalVector.h>
#include <FECore/FEDofList.h>
#include "febiothermofluid_api.h"

//-----------------------------------------------------------------------------
class FELinearSystem;
class LinearSolver;
class FEBlockSplitSolver;

//-----------------------------------------------------------------------------
//! The FEThermoFluidSolver class solves thermo-fluid mechanics problems
//! It can deal with quasi-static and dynamic problems
//!
class FEBIOTHERMOFLUID_API FEThermoFluidSolver : public FENewtonSolver
{
public:
    enum SOLVE_STRATEGY {
        SOLVE_COUPLED,          // monolithic solution approach
        SOLVE_SEQUENTIAL        // first solve velocity+dilatation, then temperature
    };

    // policy for factoring the temperature block in a block-split sequential solve
    enum TEMPERATURE_REFORM {
        TEMP_REFORM_STEP,       // K_TT is factored whenever the stiffness matrix is reformed
        TEMP_REFORM_PASS,       // K_TT is factored at the start of each temperature pass
        TEMP_REFORM_ADAPTIVE    // K_TT factorization is reused (lagged) across time steps until a trigger fires
    };

    // policy for factoring the flow (velocity and dilatation) block in a block-split sequential solve
    enum FLOW_REFORM {
        FLOW_REFORM_STEP,       // K_vv is factored whenever the stiffness matrix is reformed
        FLOW_REFORM_ADAPTIVE    // K_vv factorization is reused (lagged) across time steps until a trigger fires
    };
    
    //! constructor
    FEThermoFluidSolver(FEModel* pfem);
    
    //! destructor
    ~FEThermoFluidSolver();
    
    //! Initializes data structures
    bool Init() override;
    
    //! initialize the step
    bool InitStep(double time) override;
    
    //! Initialize linear equation system
    bool InitEquations() override;
    bool InitEquations2() override;

	//! preferred matrix type should be unsymmetric.
	Matrix_Type PreferredMatrixType() const override { return REAL_UNSYMMETRIC; };

public:
    //{ --- evaluation and update ---
    //! Perform an update
    void Update(vector<double>& ui) override;

    //! update nodal positions, velocities, accelerations, etc.
    void UpdateKinematics(vector<double>& ui);

    //! used by JFNK
    void Update2(const vector<double>& ui) override;
    
    void UpdateConstraints();
    
    //! update DOF increments
    void UpdateIncrements(vector<double>& Ui, vector<double>& ui, bool emap);
    //}
    
    //{ --- Solution functions ---
    
    //! prepares the data for the first QN iteration
    void PrepStep() override;
    
    //! Performs a Newton-Raphson iteration
    bool Quasin() override;
    
    //{ --- Stiffness matrix routines ---
    
    //! calculates the global stiffness matrix
    //! (overridden so that a block-triangular matrix can be assembled for sequential solves)
    bool StiffnessMatrix() override;

    //! calculates the global stiffness matrix
    bool StiffnessMatrix(FELinearSystem& LS) override;
    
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

    //! Serialization
    void Serialize(DumpStream& ar) override;
    
protected:
    void GetVelocityData(vector<double>& vi, vector<double>& ui);
    void GetDilatationData(vector<double>& ei, vector<double>& ui);
    void GetTemperatureData(vector<double>& ti, vector<double>& ui);

    //! build the flags identifying temperature equations (free and prescribed)
    void BuildTemperatureEquationFlags();

public:
    // convergence tolerances
    double  m_Vtol;         //!< velocity tolerance
    double  m_Ftol;         //!< dilatation tolerance
    double  m_Ttol;         //!< temperature tolerance
    double  m_minJf;        //!< minimum allowable compression ratio
    double  m_minT;         //!< minimum allowable absolute temperature
    double  m_Tmin;     //!< threshold for detecting sudden drop in concentration
    double  m_Tmax;     //!< threshold for detecting sudden increase in concentration
    int     m_Tnum;     //!< minimum number of points at which C drops suddenly

public:
    // equation numbers
    int        m_nveq;                //!< number of equations related to velocity dofs
    int        m_ndeq;                //!< number of equations related to dilatation dofs
    int        m_nteq;                //!< number of equations related to temperature dofs

public:
    vector<double> m_Fr;    //!< nodal reaction forces
    vector<double> m_vi;    //!< velocity increment vector
    vector<double> m_Vi;    //!< Total velocity vector for iteration
    vector<double> m_di;    //!< dilatation increment vector
    vector<double> m_Di;    //!< Total dilatation vector for iteration
    vector<double> m_ti;    //!< temperature increment vector
    vector<double> m_Ti;    //!< Total temperature vector for iteration

    // generalized alpha method
    double  m_rhoi;         //!< rho infinity
    double  m_alphaf;       //!< alpha step for Y={v,e}
    double  m_alpham;       //!< alpha step for Ydot={∂v/∂t,∂e/∂t}
    double  m_gammaf;       //!< gamma
    int     m_pred;         //!< predictor method

protected:
    FEDofList   m_dofW;
    FEDofList   m_dofAW;
    FEDofList   m_dofEF;
    FEDofList   m_dofT;
    int         m_dofAEF;
    int         m_dofAT;

    int                m_solve_strategy;
    int                m_maxSeqPasses;      //!< max number of velocity/temperature passes per time step in sequential solves
    vector<bool>       m_btempeq;           //!< flags identifying temperature equations

protected:
    // block-split sequential solve: the velocity/dilatation and temperature systems are factored
    // and solved separately, each with only its own degrees of freedom
    bool               m_blockSplit;        //!< split the sequential linear system into flow and temperature blocks
    int                m_tempReform;        //!< policy for factoring the temperature block
    int                m_maxTempLag;        //!< adaptive: max nr of time steps a K_TT factorization is reused
    int                m_tempLagIters;      //!< adaptive: refactor when the last temperature pass needed more iterations
    double             m_tempLagDtTol;      //!< adaptive: refactor when dt changed by more than this fraction
    int                m_flowReform;        //!< policy for factoring the flow block
    int                m_maxFlowLag;        //!< adaptive: max nr of time steps a K_vv factorization is reused
    int                m_flowLagIters;      //!< adaptive: refactor when the last flow pass needed more iterations
    double             m_flowLagDtTol;      //!< adaptive: refactor when dt changed by more than this fraction
    FEBlockSplitSolver* m_blk;              //!< the block-split linear solver (null if not used)
    LinearSolver*      m_origSolver;        //!< the linear solver wrapped by m_blk

    //! install/remove the block-split linear solver
    bool InstallBlockSplit();
    void RemoveBlockSplit();

private:
    bool            m_sudden_T_change;
    
    // declare the parameter list
    DECLARE_FECORE_CLASS();
};
