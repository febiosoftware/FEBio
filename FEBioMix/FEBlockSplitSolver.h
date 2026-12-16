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
#include <FECore/LinearSolver.h>
#include <FECore/CompactMatrix.h>
#include <FECore/MatrixProfile.h>
#include <FECore/FECoreKernel.h>
#include <FECore/log.h>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>

//-----------------------------------------------------------------------------
//! Linear solver used by the sequential (staggered) solve strategies.
//!
//! The solver still assembles one global (unsymmetric) stiffness matrix K, but the
//! sequential strategy only ever solves for one group of unknowns at a time:
//!    - the "mixture" unknowns (solid, fluid, dilatation, rigid bodies, constraints), or
//!    - the solute unknowns.
//! Since the coupling block K_mixture,solute is ignored by the sequential strategy, and the
//! block K_solute,mixture only multiplies increments that are zero in the pass under
//! consideration, each pass only needs the diagonal block K_mm or K_cc.
//!
//! This class extracts these two diagonal blocks from the global matrix, factors them
//! with two independent linear solvers (of the same type as the user-selected one) and
//! solves only for the equations of the active block.
//! The class can be used as a drop-in replacement of the linear solver of a
//! FENewtonSolver. Vectors passed to BackSolve have the global length, but only the
//! entries of the active block are used; all other entries of the solution are zero.
//!
//! The solute block can optionally be "lagged": the factorization of K_cc is then reused
//! until a refactorization is requested (see Policy).
//! Likewise, the mixture block can optionally be lagged (see SetMixturePolicy): the factorization
//! of K_mm is then reused across time steps until a trigger fires (age, iterations of the last
//! mixture pass, or a change of the time step size), or until the stiffness matrix is reformed
//! in the middle of a time step (which signals that the quasi-Newton iterations need a fresh tangent).
//!
//! NOTE: The original (full) linear solver is not owned by this class. It is only used to
//! allocate the sparse matrix, and it is never factored.
class FEBlockSplitSolver : public LinearSolver
{
public:
    // active block
    enum { MIXTURE = 0, SOLUTE = 1 };

    // policy for factoring the solute block
    enum Policy {
        STEP = 0,       // every Factor() call factors both blocks (same cost as a coupled solve, but smaller systems)
        PASS,           // K_mm is factored in mixture passes, K_cc in solute passes
        ADAPTIVE        // as PASS, but the K_cc factorization is kept across time steps until a trigger fires
    };

private:
    struct Block
    {
        LinearSolver*       solver;     //!< linear solver for this block
        CompactMatrix*      A;          //!< the block matrix
        std::vector<int>    g;          //!< local to global equation number
        std::vector<int>    src;        //!< for each stored entry of A, the position in the values array of K
        std::vector<double> x, y;       //!< work vectors
        bool                factored;   //!< true if a valid factorization exists
        int                 nfac;       //!< nr of factorizations
        Block() : solver(nullptr), A(nullptr), factored(false), nfac(0) {}
    };

public:
    //! constructor
    //! full : the linear solver that allocated K (not owned)
    //! K    : the global stiffness matrix
    //! isC  : flags that identify the solute equations (a reference; the vector must outlive this object)
    FEBlockSplitSolver(FEModel* fem, LinearSolver* full, SparseMatrix* K, const std::vector<bool>& isC)
    : LinearSolver(fem), m_full(full), m_K(dynamic_cast<CompactMatrix*>(K)), m_isC(isC)
    {
        m_mode = MIXTURE;
        m_policy = STEP;
        m_maxLag = 10;
        m_maxIters = 6;
        m_dtTol = 0.01;
        m_curDt = 0.0;
        m_solDt = 0.0;
        m_solAge = 0;
        m_lastIters = 0;
        m_needSol = true;
        m_mixPolicy = STEP;
        m_mixMaxLag = 10;
        m_mixMaxIters = 6;
        m_mixDtTol = 0.01;
        m_mixDt = 0.0;
        m_mixAge = 0;
        m_mixLastIters = 0;
        m_needMix = true;
        m_inIter = false;
        m_type = (full ? (full->GetTypeStr() ? full->GetTypeStr() : "") : "");
    }

    //! destructor
    ~FEBlockSplitSolver() { Clear(); }

    //! The solver that is being wrapped
    LinearSolver* Full() { return m_full; }

    //! replace the wrapped solver (e.g., after the solver was recreated during deserialization)
    void SetFull(LinearSolver* full) { m_full = full; }

public: // configuration
    void SetMode(int mode) { m_mode = mode; }
    int  Mode() const { return m_mode; }
    void SetPolicy(int p) { m_policy = p; }
    int  GetPolicy() const { return m_policy; }
    void SetMaxLag(int n) { m_maxLag = n; }
    void SetMaxIterations(int n) { m_maxIters = n; }
    void SetTimeStepTolerance(double d) { m_dtTol = d; }

    //! policy for the mixture block: STEP (default; the block is factored as dictated by the solute policy)
    //! or ADAPTIVE (the K_mm factorization is lagged across time steps until a trigger fires)
    void SetMixturePolicy(int p) { m_mixPolicy = (p == ADAPTIVE ? ADAPTIVE : STEP); }
    int  GetMixturePolicy() const { return m_mixPolicy; }
    void SetMixtureMaxLag(int n) { m_mixMaxLag = n; }
    void SetMixtureMaxIterations(int n) { m_mixMaxIters = n; }
    void SetMixtureTimeStepTolerance(double d) { m_mixDtTol = d; }

    //! With active-block assembly the global matrix only holds the block of the active pass
    //! (K_mm in the mixture pass, K_cc in the solute pass), so each block is factored only in its own pass.
    void SetActiveAssembly(bool b) { m_active = b; }
    bool ActiveAssembly() const { return m_active; }

    //! Must the stiffness be reformed (in solute mode) at the start of the solute pass?
    bool NeedSoluteReformAtPass() const
    {
        if (m_active) return !((m_policy == ADAPTIVE) && !m_needSol);
        return (m_policy == PASS);
    }

    //! Call at the start of every time step (before the first reform).
    //! dt is the current time step size, and force requests a refactorization of the solute block.
    void BeginStep(double dt, bool force)
    {
        m_curDt = dt;
        m_inIter = false;
        if (m_blk[MIXTURE].factored) m_mixAge++;
        if (m_mixPolicy == ADAPTIVE)
        {
            m_needMix = force || !m_blk[MIXTURE].factored
                     || (m_mixAge > m_mixMaxLag)
                     || (m_mixLastIters > m_mixMaxIters)
                     || (std::fabs(dt - m_mixDt) > m_mixDtTol*std::fabs(m_mixDt));
        }
        if (m_blk[SOLUTE].factored) m_solAge++;
        if (m_policy == ADAPTIVE)
        {
            m_needSol = force || !m_blk[SOLUTE].factored
                     || (m_solAge > m_maxLag)
                     || (m_lastIters > m_maxIters)
                     || (std::fabs(dt - m_solDt) > m_dtTol*std::fabs(m_solDt));
        }
    }

    //! Report the number of iterations of the last solute pass (used by the ADAPTIVE policy)
    void NoteSoluteIterations(int n) { m_lastIters = n; }

    //! Report the number of iterations of the last mixture pass (used by the ADAPTIVE mixture policy)
    void NoteMixtureIterations(int n) { m_mixLastIters = n; }

    //! Call right after the stiffness matrix of the start of the time step was handled (i.e. after QNInit).
    //! A reform that happens after this call is a reform in the middle of a time step.
    void BeginIterations() { m_inIter = true; }

    //! force a refactorization of the mixture block at the next opportunity
    void ForceMixtureRefactor() { m_needMix = true; }

    //! is the mixture factorization currently reused from an earlier time step?
    bool MixtureIsLagged() const { return (m_mixPolicy == ADAPTIVE) && !m_needMix; }
    int  MixtureAge() const { return m_mixAge; }

    //! force a refactorization of the solute block at the next opportunity
    void ForceSoluteRefactor() { m_needSol = true; }

    //! invalidate all factorizations
    void Invalidate()
    {
        m_blk[MIXTURE].factored = false;
        m_blk[SOLUTE].factored = false;
        m_needSol = true;
        m_needMix = true;
    }

    //! statistics
    int  Factorizations(int block) const { return m_blk[block].nfac; }
    int  Equations(int block) const { return (int)m_blk[block].g.size(); }
    bool SoluteIsLagged() const { return (m_policy == ADAPTIVE) && !m_needSol; }
    int  SoluteAge() const { return m_solAge; }

public: // overloaded from LinearSolver
    using LinearSolver::BackSolve;

    SparseMatrix* CreateSparseMatrix(Matrix_Type ntype) override
    {
        return (m_full ? m_full->CreateSparseMatrix(ntype) : nullptr);
    }

    bool SetSparseMatrix(SparseMatrix* pA) override
    {
        m_K = dynamic_cast<CompactMatrix*>(pA);
        return (m_full ? m_full->SetSparseMatrix(pA) : false) && (m_K != nullptr);
    }

    bool IsIterative() const override { return false; }

    //! Called after the profile of K was determined. Builds the block structures.
    bool PreProcess() override
    {
        Clear();
        if (m_K == nullptr) return false;
        const int n = m_K->Rows();
        if ((int)m_isC.size() != n)
        {
            feLogError("Block-split solver: the solute equation flags do not match the number of equations.");
            return false;
        }

        // local equation numbers
        m_loc.assign(n, 0);
        for (int i = 0; i < n; ++i)
        {
            int b = (m_isC[i] ? SOLUTE : MIXTURE);
            m_loc[i] = (int)m_blk[b].g.size();
            m_blk[b].g.push_back(i);
        }

        if (BuildBlock(MIXTURE) == false) return false;
        if (BuildBlock(SOLUTE) == false) return false;

        feLog("\tBlock-split sequential solve:\n");
        feLog("\t\tmixture equations ..................... : %d\n", (int)m_blk[MIXTURE].g.size());
        feLog("\t\tnonzeroes in K_mm ..................... : %d\n", (m_blk[MIXTURE].A ? (int)m_blk[MIXTURE].A->NonZeroes() : 0));
        feLog("\t\tsolute equations ...................... : %d\n", (int)m_blk[SOLUTE].g.size());
        feLog("\t\tnonzeroes in K_cc ..................... : %d\n", (m_blk[SOLUTE].A ? (int)m_blk[SOLUTE].A->NonZeroes() : 0));
        return true;
    }

    //! Factor the block(s) that are required by the policy
    bool Factor() override
    {
        Block& M = m_blk[MIXTURE];
        Block& C = m_blk[SOLUTE];

        bool fm = (m_policy == STEP) || (m_mode == MIXTURE) || !M.factored;
        bool fs = (m_policy == STEP) || (m_mode == SOLUTE) || !C.factored || ((m_policy == ADAPTIVE) && m_needSol);
        if (m_active)
        {
            // only the active block was assembled
            fm = (m_mode == MIXTURE);
            fs = (m_mode == SOLUTE);
        }

        if (m_mixPolicy == ADAPTIVE)
        {
            // The mixture factorization is reused unless a refactorization is needed: it was not factored yet,
            // a trigger fired at the start of the time step, or the matrix is reformed in the middle of a time step
            // while the mixture unknowns are being solved for.
            bool need = !M.factored || m_needMix || (m_inIter && (m_mode == MIXTURE));
            fm = need && (!m_active || (m_mode == MIXTURE));
        }

        if (fm)
        {
            if (FactorBlock(M) == false) return false;
            m_mixAge = 0;
            m_mixDt = m_curDt;
            m_needMix = false;
        }
        if (fs)
        {
            if (FactorBlock(C) == false) return false;
            m_solAge = 0;
            m_solDt = m_curDt;
            m_needSol = false;
        }
        return true;
    }

    //! Solve for the active block only. Entries of x outside the active block are zero.
    bool BackSolve(double* x, double* y) override
    {
        const int n = (m_K ? m_K->Rows() : 0);
        for (int i = 0; i < n; ++i) x[i] = 0.0;

        Block& B = m_blk[m_mode];
        const int nb = (int)B.g.size();
        if (nb == 0) return true;
        if ((B.solver == nullptr) || (B.factored == false)) return false;

        for (int l = 0; l < nb; ++l) B.y[l] = y[B.g[l]];
        if (B.solver->BackSolve(&B.x[0], &B.y[0]) == false) return false;
        for (int l = 0; l < nb; ++l) x[B.g[l]] = B.x[l];

        UpdateStats(0);
        return true;
    }

    void Destroy() override
    {
        Clear();
    }

private:
    //! release all block data
    void Clear()
    {
        for (int b = 0; b < 2; ++b)
        {
            Block& B = m_blk[b];
            // the solver must be deleted before the matrix it refers to
            if (B.solver) delete B.solver;
            if (B.A) delete B.A;
            B.solver = nullptr;
            B.A = nullptr;
            B.g.clear();
            B.src.clear();
            B.x.clear();
            B.y.clear();
            B.factored = false;
        }
        m_needSol = true;
        m_needMix = true;
    }

    //! build the profile and the matrix of a block, and the map to the entries of K
    bool BuildBlock(int b)
    {
        Block& B = m_blk[b];
        const int nb = (int)B.g.size();
        if (nb == 0) return true;

        const int  n    = m_K->Rows();
        const int  koff = m_K->Offset();
        const int* kp   = m_K->Pointers();
        const int* ki   = m_K->Indices();
        const bool krow = m_K->isRowBased();

        // collect the row indices of each column of this block
        std::vector< std::vector<int> > col(nb);
        for (int m = 0; m < n; ++m)
        {
            for (int p = kp[m] - koff; p < kp[m + 1] - koff; ++p)
            {
                int mi = ki[p] - koff;
                int i = (krow ? m : mi);
                int j = (krow ? mi : m);
                if ((m_isC[i] == (b == SOLUTE)) && (m_isC[j] == (b == SOLUTE)))
                {
                    col[m_loc[j]].push_back(m_loc[i]);
                }
            }
        }

        // build the (condensed) profile
        SparseMatrixProfile mp(nb, nb);
        for (int j = 0; j < nb; ++j)
        {
            std::vector<int>& r = col[j];
            std::sort(r.begin(), r.end());
            r.erase(std::unique(r.begin(), r.end()), r.end());
            SparseMatrixProfile::ColumnProfile& cp = mp.Column(j);
            size_t k = 0;
            while (k < r.size())
            {
                int s = r[k], e = r[k];
                while ((k + 1 < r.size()) && (r[k + 1] == e + 1)) { ++k; e = r[k]; }
                cp.push_back(s, e);
                ++k;
            }
        }

        // create the solver and the matrix
        B.solver = fecore_new<LinearSolver>(m_type.c_str(), GetFEModel());
        if (B.solver == nullptr)
        {
            feLogError("Block-split solver: unable to create a linear solver of type %s.", m_type.c_str());
            return false;
        }
        B.A = dynamic_cast<CompactMatrix*>(B.solver->CreateSparseMatrix(REAL_UNSYMMETRIC));
        if (B.A == nullptr)
        {
            feLogError("Block-split solver: the linear solver %s did not provide a compact matrix.", m_type.c_str());
            return false;
        }
        B.A->Create(mp);

        // map the entries of the block matrix to the entries of K
        const int  aoff = B.A->Offset();
        const int* ap   = B.A->Pointers();
        const int* ai   = B.A->Indices();
        const bool arow = B.A->isRowBased();
        const int  nnz  = (int)B.A->NonZeroes();
        B.src.assign(nnz, -1);
        for (int m = 0; m < nb; ++m)
        {
            for (int p = ap[m] - aoff; p < ap[m + 1] - aoff; ++p)
            {
                int mi = ai[p] - aoff;
                int i = (arow ? m : mi);
                int j = (arow ? mi : m);
                int gi = B.g[i], gj = B.g[j];
                int kmaj = (krow ? gi : gj);
                int kmin = (krow ? gj : gi) + koff;
                const int* b0 = ki + (kp[kmaj] - koff);
                const int* b1 = ki + (kp[kmaj + 1] - koff);
                const int* it = std::lower_bound(b0, b1, kmin);
                if ((it == b1) || (*it != kmin))
                {
                    feLogError("Block-split solver: block entry not found in the global matrix.");
                    return false;
                }
                B.src[p] = (int)(it - ki);
            }
        }

        B.x.assign(nb, 0.0);
        B.y.assign(nb, 0.0);

        return B.solver->PreProcess();
    }

    //! copy the values from K and factor the block
    bool FactorBlock(Block& B)
    {
        if (B.g.empty()) return true;
        if ((B.solver == nullptr) || (B.A == nullptr)) return false;
        const double* kv = m_K->Values();
        double* av = B.A->Values();
        const int nnz = (int)B.src.size();
        for (int p = 0; p < nnz; ++p) av[p] = kv[B.src[p]];
        if (B.solver->Factor() == false) { B.factored = false; return false; }
        B.factored = true;
        B.nfac++;
        return true;
    }

private:
    LinearSolver*               m_full;     //!< the wrapped solver (not owned)
    CompactMatrix*              m_K;        //!< the global matrix
    const std::vector<bool>&    m_isC;      //!< solute equation flags
    std::string                 m_type;     //!< type of the linear solver
    Block                       m_blk[2];   //!< the mixture and solute blocks
    std::vector<int>            m_loc;      //!< global to local equation number

    int     m_mode;         //!< active block
    int     m_policy;       //!< factorization policy
    int     m_maxLag;       //!< max nr of time steps the K_cc factorization may be reused
    int     m_maxIters;     //!< refactor when the last solute pass needed more iterations than this
    double  m_dtTol;        //!< refactor when dt changed by more than this fraction
    double  m_curDt;        //!< current time step size
    double  m_solDt;        //!< time step size at the last K_cc factorization
    int     m_solAge;       //!< nr of time steps since the last K_cc factorization
    int     m_lastIters;    //!< iterations of the last solute pass
    bool    m_active = false;   //!< active-block assembly (see SetActiveAssembly)
    bool    m_needSol;      //!< the solute block must be factored at the next Factor() call

    // lagging of the mixture block
    int     m_mixPolicy;    //!< factorization policy for the mixture block (STEP or ADAPTIVE)
    int     m_mixMaxLag;    //!< max nr of time steps the K_mm factorization may be reused
    int     m_mixMaxIters;  //!< refactor when the last mixture pass needed more iterations than this
    double  m_mixDtTol;     //!< refactor when dt changed by more than this fraction
    double  m_mixDt;        //!< time step size at the last K_mm factorization
    int     m_mixAge;       //!< nr of time steps since the last K_mm factorization
    int     m_mixLastIters; //!< iterations of the last mixture pass
    bool    m_needMix;      //!< the mixture block must be factored at the next Factor() call
    bool    m_inIter;       //!< true after the start-of-step reform was handled (reforms are then mid-step)
};
