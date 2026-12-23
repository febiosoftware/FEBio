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
#include "FEObjectiveFunction.h"
#include <FECore/FEModel.h>
#include <FECore/log.h>

//=============================================================================

FEObjectiveFunction::FEObjectiveFunction(FEModel* fem) : m_fem(fem)
{
	m_verbose = false;
}

FEObjectiveFunction::~FEObjectiveFunction()
{
	
}

bool FEObjectiveFunction::Init()
{
	// make sure we have a model
	if (m_fem == 0) return false;

	return true;
}

void FEObjectiveFunction::Reset()
{
}

double FEObjectiveFunction::Evaluate()
{
	vector<double> dummy(Measurements());
	return Evaluate(dummy);
}

double FEObjectiveFunction::Evaluate(vector<double>& y)
{
	// get the number of measurements
	int ndata = Measurements();
	y.resize(ndata);

	// evaluate the functions
	EvaluateFunctions(y);

	// get the measurement vector
	vector<double> y0(ndata);
	GetMeasurements(y0);

	vector<double> x(ndata);
	for (int i = 0; i < ndata; ++i) x[i] = i + 1;
	GetXValues(x);

	// evaluate regression coefficient R^2
	double rsq = RegressionCoefficient(y0, y);

	double chisq = 0.0;
	if (m_verbose) feLog("                        CURRENT        REQUIRED      DIFFERENCE\n");
	for (int i = 0; i<ndata; ++i)
	{
		double dy = (y[i] - y0[i]);
		chisq += dy*dy;
		if (m_verbose) feLog("%15.10lg %15.10lg %15.10lg %15lg\n", x[i], y[i], y0[i], fabs(y[i] - y0[i]));
	}
	feLog("objective value: %lg\n", chisq);
    feLog("regression coef: %lg\n", rsq);

	return chisq;
}

double FEObjectiveFunction::RegressionCoefficient(const std::vector<double>& y0, const std::vector<double>& y)
{
	int ndata = (int)y0.size();
	double xb = 0, yb = 0, xyb = 0, x2b = 0, y2b = 0;
	for (int i = 0; i < ndata; ++i)
	{
		xb += y0[i]; yb += y[i];
		xyb += y0[i] * y[i];
		x2b += pow(y0[i], 2); y2b += pow(y[i], 2);
	}
	xb /= ndata; yb /= ndata;
	xyb /= ndata;
	x2b /= ndata; y2b /= ndata;

	double D = (x2b - xb * xb) * (y2b - yb * yb);

	double rsq = (D != 0 ? pow(xyb - xb * yb, 2) / D : 0);
	return rsq;
}
