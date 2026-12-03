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
#include "RCICGSolver.h"
#include "IncompleteCholesky.h"

struct RCICGSolver::Imp
{
	SparseMatrix* A = nullptr;
	Preconditioner* P = nullptr;
	std::vector<double> tmp; // temp storage 
};

//-----------------------------------------------------------------------------
// We must undef PARDISO since it is defined as a function in mkl_solver.h
#ifdef MKL_ISS
#ifdef PARDISO
#undef PARDISO
#endif
#include "mkl_rci.h"
#include "mkl_blas.h"
#include "mkl_spblas.h"
#endif // MKL_ISS

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(RCICGSolver, IterativeLinearSolver)
	ADD_PARAMETER(m_print_level, "print_level");
	ADD_PARAMETER(m_tol, "tol");
	ADD_PARAMETER(m_maxiter, "max_iter");
	ADD_PARAMETER(m_fail_max_iters, "fail_max_iters");
	ADD_PROPERTY(m.P, "pc_left")->SetFlags(FEProperty::Optional);
END_FECORE_CLASS();

RCICGSolver::RCICGSolver(FEModel* fem) : IterativeLinearSolver(fem), m(*new Imp())
{
	m_maxiter = 0;
	m_tol = 1e-5;
	m_print_level = 0;
	m_fail_max_iters = true;
}

RCICGSolver::~RCICGSolver()
{
	delete &m;
}

SparseMatrix* RCICGSolver::CreateSparseMatrix(Matrix_Type ntype)
{
#ifdef MKL_ISS
	if (ntype != REAL_SYMMETRIC) return nullptr;
	m.A = new CompactSymmMatrix(1);
	if (m.P) m.P->SetSparseMatrix(m.A);
	return m.A;
#else
	return nullptr;
#endif
}

bool RCICGSolver::SetSparseMatrix(SparseMatrix* A)
{
	m.A = A;
	return (m.A != nullptr);
}

void RCICGSolver::SetLeftPreconditioner(LinearSolver* P)
{
	m.P = dynamic_cast<Preconditioner*>(P);
}

LinearSolver* RCICGSolver::GetLeftPreconditioner()
{
	return m.P;
}

bool RCICGSolver::HasPreconditioner() const
{
	return (m.P != nullptr);
}

bool RCICGSolver::PreProcess()
{
	return true;
}

bool RCICGSolver::Factor()
{
	if (m.A == nullptr) return false;
	return (m.P ? m.P->Factor() : true);
}

bool RCICGSolver::BackSolve(double* x, double* b)
{
#ifdef MKL_ISS
	// make sure we have a matrix
	if (m.A == nullptr) return false;

	// get number of equations
	MKL_INT n = m.A->Rows();

	// zero solution vector
	for (int i=0; i<n; ++i) x[i] = 0.0;

	// get pointers to solution and RHS vector
	double* px = &x[0];
	double* pb = &b[0];

	// output parameters
	MKL_INT rci_request;
	MKL_INT ipar[128];
	double dpar[128];
	m.tmp.resize(n*4);
	double* ptmp = &m.tmp[0];

	// initialize parameters
	dcg_init(&n, px, pb, &rci_request, ipar, dpar, ptmp);
	if (rci_request != 0) return false;

	// set the desired parameters:
	if (m_maxiter > 0) ipar[4] = m_maxiter;	// max nr of iterations
	ipar[8] = 1;			// do residual stopping test
	ipar[9] = 0;			// do not request for the user defined stopping test
	ipar[10] = (m.P ? 1 : 0);		// preconditioning
	dpar[0] = m_tol;		// set the relative tolerance

	// check the consistency of the newly set parameters
	dcg_check(&n, px, pb, &rci_request, ipar, dpar, ptmp);
	if (rci_request != 0) return false;

	// loop until converged
	bool bsuccess = true;
	bool bconverged = false;
	bool bdone = false;
	do
	{
		// compute the solution by RCI
		dcg(&n, px, pb, &rci_request, ipar, dpar, ptmp);

		switch (rci_request)
		{
		case -1: // no convergence
			bdone = true;
			break;
		case 0: // solution converged! 
			bconverged = true;
			bdone = true;
			break;
		case 1: // compute vector A*tmp[0] and store in tmp[n]
			{
				bool bret = matrix_vector_mult(ptmp, ptmp + n);
				if (bret == false)
				{
					bsuccess = false;
					bdone = true;
					break;
				}

				if (m_print_level == 1)
				{
					fprintf(stderr, "%3d = %lg (%lg), %lg (%lg)\n", ipar[3], dpar[4], dpar[3], dpar[6], dpar[7]);
				}
			}
			break;
		case 3:
			{
				assert(m.P);
				m.P->mult_vector(ptmp + n*2, ptmp + n*3);
			}
			break;
		default:
			bsuccess = false;
			bdone = true;
			break;
		}
	}
	while (!bdone);

	// get convergence information
	int niter;
	dcg_get(&n, px, pb, &rci_request, ipar, dpar, ptmp, &niter);

	if (m_print_level > 0)
	{
		fprintf(stderr, "%3d = %lg (%lg), %lg (%lg)\n", ipar[3], dpar[4], dpar[3], dpar[6], dpar[7]);
	}

	UpdateStats(niter);

	// release internal MKL buffers
//	MKL_Free_Buffers();

	return bsuccess && (m_fail_max_iters ? bconverged : true);
#else
	return false;
#endif // MKL_ISS
}

void RCICGSolver::Destroy()
{
}

bool RCICGSolver::matrix_vector_mult(double* x, double* r)
{
#ifdef MKL_ISS
	// Create an MKL handle for the matrix used by this solve.
	CompactSymmMatrix* A = dynamic_cast<CompactSymmMatrix*>(m.A);
	if (A)
	{
		sparse_matrix_t mklA = nullptr;

		sparse_status_t status = mkl_sparse_d_create_csc(
			&mklA,
			A->Offset() == 1 ? SPARSE_INDEX_BASE_ONE : SPARSE_INDEX_BASE_ZERO,
			A->Rows(),
			A->Columns(),
			A->Pointers(),
			A->Pointers() + 1,
			A->Indices(),
			A->Values());

		if (status != SPARSE_STATUS_SUCCESS) return false;

		struct matrix_descr descr = {};
		descr.type = SPARSE_MATRIX_TYPE_SYMMETRIC;
		descr.mode = SPARSE_FILL_MODE_LOWER;
		descr.diag = SPARSE_DIAG_NON_UNIT;

		status = mkl_sparse_d_mv(
			SPARSE_OPERATION_NON_TRANSPOSE,
			1.0,
			mklA,
			descr,
			x,
			0.0,
			r);

		mkl_sparse_destroy(mklA);

		return status == SPARSE_STATUS_SUCCESS;
	}
	else
	{
		return m.A->mult_vector(x, r);
	}

#else
	return m.A->mult_vector(x, r);
#endif // MKL_ISS
}
