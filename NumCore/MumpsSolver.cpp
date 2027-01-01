/*This file is part of the FEBio source code and is licensed under the MIT license
listed below.

See Copyright-FEBio.txt for details.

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
#include "MumpsSolver.h"
#include <FECore/log.h>
#include <vector>
#include <algorithm>
#include <cstdio>
#ifdef HAVE_MUMPS
#include <dmumps_c.h>
#endif

class MumpsSolver::Impl
{
public:
	CompactMatrix*	A = nullptr;
	int		msglvl = 0;		// 1: MUMPS says what it does
	int		ordering = 7;	// MUMPS's ICNTL(7); 7: MUMPS chooses
	double	pivoting = 1e-4;	// MUMPS's CNTL(1): how much smaller than its column a pivot may be
	int		refine = 1;		// steps of iterative refinement, as the Pardiso solver does

#ifdef HAVE_MUMPS
	DMUMPS_STRUC_C	id;
	bool	started = false;
	bool	analysed = false;
	bool	factored = false;
	bool	saidLoose = false;
	std::vector<MUMPS_INT>	row, col;	// 1-based, one pair for each value

	// MUMPS numbers its controls from 1
	MUMPS_INT& icntl(int i) { return id.icntl[i - 1]; }
	int info(int i) const { return id.infog[i - 1]; }

	bool run(int job) { id.job = job; dmumps_c(&id); return info(1) >= 0; }

	void stop()
	{
		if (started) run(-2);
		started = analysed = factored = false;
	}
#endif
};

BEGIN_FECORE_CLASS(MumpsSolver, LinearSolver)
	ADD_PARAMETER(m->msglvl  , "msglvl");
	ADD_PARAMETER(m->ordering, "ordering");
	ADD_PARAMETER(m->refine  , "refinement_steps");
	ADD_PARAMETER(m->pivoting, "pivot_threshold");
END_FECORE_CLASS();

MumpsSolver::MumpsSolver(FEModel* fem) : LinearSolver(fem), m(new Impl) {}

MumpsSolver::~MumpsSolver()
{
	Destroy();
	delete m;
}

#ifdef HAVE_MUMPS

SparseMatrix* MumpsSolver::CreateSparseMatrix(Matrix_Type ntype)
{
	switch (ntype)
	{
	case REAL_SYMMETRIC     : m->A = new CompactSymmMatrix(1); break;
	case REAL_UNSYMMETRIC   :
	case REAL_SYMM_STRUCTURE: m->A = new CRSSparseMatrix(1); break;
	default:
		assert(false);
		m->A = nullptr;
	}
	return m->A;
}

bool MumpsSolver::SetSparseMatrix(SparseMatrix* pA)
{
	Destroy();
	m->A = dynamic_cast<CompactMatrix*>(pA);
	return (m->A != nullptr);
}

// The matrix has a new pattern (its values may not be there yet).
bool MumpsSolver::PreProcess()
{
	if (m->A == nullptr) return false;
	m->stop();

	CompactMatrix& A = *m->A;
	const int n = A.Rows();
	if (n > 0)
	{
		m->id.par = 1;
		m->id.sym = (dynamic_cast<CompactSymmMatrix*>(&A) ? 2 : 0);	// 2: symmetric, indefinite or not
		m->id.comm_fortran = -987654;								// MUMPS's own word for "all processes"
		if (!m->run(-1))
		{
			fprintf(stderr, "\nERROR: MUMPS does not start (%d, %d)\n", m->info(1), m->info(2));
			return false;
		}
		m->started = true;

		const int nnz = (int)A.NonZeroes();
		const int off = A.Offset();
		const int* ptr = A.Pointers();
		const int* ind = A.Indices();
		m->row.resize(nnz);
		m->col.resize(nnz);
		std::vector<MUMPS_INT>& outer = (A.isRowBased() ? m->row : m->col);
		std::vector<MUMPS_INT>& inner = (A.isRowBased() ? m->col : m->row);
		for (int i = 0; i < n; ++i)
			for (int k = ptr[i] - off; k < ptr[i + 1] - off; ++k)
			{
				outer[k] = i + 1;
				inner[k] = ind[k] - off + 1;
			}
		m->id.n = n;
		m->id.nnz = nnz;
		m->id.irn = m->row.data();
		m->id.jcn = m->col.data();

		// what it says, and where: 6 is Fortran's standard output
		const int out = (m->msglvl > 0 ? 6 : -1);
		m->icntl(1) = out;
		m->icntl(2) = out;
		m->icntl(3) = out;
		m->icntl(4) = (m->msglvl > 0 ? 2 : 0);
		m->icntl(7) = m->ordering;
		m->icntl(10) = m->refine;
		// MUMPS's own 0.01 puts off tens of thousands of pivots in flow problems,
		// whose pressures have next to nothing on the diagonal, and then takes
		// minutes where this takes seconds; the residual is the same.
		m->id.cntl[0] = m->pivoting;
		m->icntl(14) = 50;	// percent of working space beyond the estimate
	}
	return LinearSolver::PreProcess();
}

bool MumpsSolver::Factor()
{
	// make sure we have work to do
	if (m->A->Rows() == 0) return true;
	if (!m->started) return false;

	m->id.a = m->A->Values();
	m->factored = false;

	// The analysis looks at the values too, so it waits for the first ones, and
	// then serves every factorization of the same pattern.
	if (!m->analysed)
	{
		if (!m->run(1))
		{
			fprintf(stderr, "\nERROR during symbolic factorization: MUMPS error %d, %d\n", m->info(1), m->info(2));
			return false;
		}
		m->analysed = true;
	}

	// Pivoting may need more room than the analysis foresaw.
	const int room = m->icntl(14);
	bool ok = m->run(2);
	while (!ok && (m->info(1) == -8 || m->info(1) == -9) && m->icntl(14) < 1000)
	{
		m->icntl(14) = std::max(40, 2 * m->icntl(14));
		ok = m->run(2);
	}
	// A part free to move, such as the joint of a mechanism, makes the matrix
	// singular. Pardiso gives such a pivot a small value and goes on without a word;
	// here what is free stays where it is, and it is said.
	if (!ok && m->info(1) == -10)
	{
		m->icntl(24) = 1;
		ok = m->run(2);
		m->icntl(24) = 0;
		if (ok && !m->saidLoose)
		{
			feLogWarning("The stiffness matrix is singular: %d equation(s) hold nothing in place.\nIs a part free to move? It is left where it is.", m->info(28));
			m->saidLoose = true;
		}
	}
	if (!ok)
	{
		const int e = m->info(1);
		fprintf(stderr, "\nERROR during factorization: %s (MUMPS error %d, %d)\n",
			e == -10 ? "the matrix is singular" : e == -13 ? "not enough memory" : "it failed", e, m->info(2));
		m->icntl(14) = room;
		return false;
	}
	m->factored = true;
	return true;
}

bool MumpsSolver::BackSolve(double* x, double* b)
{
	// make sure we have work to do
	const int n = m->A->Rows();
	if (n == 0) return true;
	if (!m->factored) return false;

	if (x != b) std::copy(b, b + n, x);
	m->id.nrhs = 1;
	m->id.lrhs = n;
	m->id.rhs = x;
	if (!m->run(3))
	{
		fprintf(stderr, "\nERROR during solution: MUMPS error %d, %d\n", m->info(1), m->info(2));
		return false;
	}

	// update stats
	UpdateStats(1);
	return true;
}

void MumpsSolver::Destroy()
{
	m->stop();
}

#else // HAVE_MUMPS

SparseMatrix* MumpsSolver::CreateSparseMatrix(Matrix_Type ntype) { return nullptr; }
bool MumpsSolver::SetSparseMatrix(SparseMatrix* pA) { return false; }
bool MumpsSolver::PreProcess() { return false; }
bool MumpsSolver::Factor() { return false; }
bool MumpsSolver::BackSolve(double* x, double* y) { return false; }
void MumpsSolver::Destroy() {}

#endif // HAVE_MUMPS
