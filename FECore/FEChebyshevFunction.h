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
#include "FEFunction1D.h"
#include <vector>
#include <string>

//-----------------------------------------------------------------------------
//! Chebyshev series f(x) = sum_{j=0}^{n} c_j T_j(xi), with xi = (2x - x0 - x1)/(x1 - x0),
//! where T_j is the Chebyshev polynomial of the first kind of degree j.
//! Outside [x0, x1] the series is continued by its second-order Taylor expansion
//! about the nearest end point (value and first two derivatives continuous), rather
//! than evaluating the polynomial itself, which grows rapidly outside the interval.
class FECORE_API FEChebyshevFunction : public FEFunction1D
{
public:
	FEChebyshevFunction(FEModel* fem);

	bool Init() override;

	void Serialize(DumpStream& ar) override;

	FEFunction1D* copy() override;

	double value(double x) const override;
	double derive(double x) const override;
	double deriv2(double x) const override;

	//! third derivative
	double deriv3(double x) const;

	//! set the coefficients and the interval
	void SetCoefficients(const std::vector<double>& c, double x0, double x1);

private:
	//! evaluate a Chebyshev series at xi using Clenshaw's recurrence
	static double clenshaw(const std::vector<double>& c, double xi);

	//! l-th derivative of the series, for x inside [x0, x1]
	double series(int l, double x) const;

	//! l-th derivative of the function, with extrapolation outside [x0, x1]
	double evaluate(int l, double x) const;

	//! update the coefficients of the derivative series
	void UpdateDerivatives();

private:
	std::vector<double>	m_c;	//!< Chebyshev coefficients
	double	m_x0, m_x1;			//!< interval mapped to [-1, 1]

	std::vector<double>	m_d[3];	//!< coefficients of the 1st, 2nd and 3rd derivative series (w.r.t. xi)

	DECLARE_FECORE_CLASS();
};

//-----------------------------------------------------------------------------
//! Read a set of Chebyshev coefficient functions from an XML file of the form
//!
//!   <?xml version="1.0"?>
//!   <real_vapor_coefficients>
//!     <ar>...</ar>                         (optional scalar)
//!     <C0 type="Chebyshev"> <x0>..</x0> <x1>..</x1> <coef>c0,c1,...</coef> </C0>
//!     <C1 type="Chebyshev"> ... </C1>
//!     ...
//!   </real_vapor_coefficients>
//!
//! On return C[k] holds the (initialized) function for tag Ck, or nullptr if Ck is absent;
//! the caller owns the functions. har is set to true if <ar> was found.
//! szfile is opened as given; callers resolve it first with FEModel::ResolveInputPath.
//! Returns false and sets err on failure.
FECORE_API bool ReadChebyshevCoefficientFile(FEModel* fem, const char* szfile, int maxnc,
	std::vector<FEChebyshevFunction*>& C, double& ar, bool& har, std::string& err);
