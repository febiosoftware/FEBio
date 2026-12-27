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
#include <FECore/PointCurve.h>
#include <vector>
#include <string>
#include "FEDataSource.h"
#include <FECore/ElementDataRecord.h>
#include <FECore/NodeDataRecord.h>

class FEModel;
class FEElement;

//=============================================================================
//! This class evaluates the objective function, which is defined as the sum
//! of squares of non-linear functions. 
//            ----
//             \                   2
//  f_obj =    /    [ f_i(a) - y_i]
//            ----
//              i
//
//! It is an abstract base class and derived classes
//! need to implement the nonlinear functions.
class FEObjectiveFunction
{
public:
	// constructor
	FEObjectiveFunction(FEModel* fem);
	virtual ~FEObjectiveFunction();

	// one-time initialization
	virtual bool Init();

	// This is called before each optimization iteration
	// and should be used by derived classes to reset any data
	virtual void Reset();

	// evaluate objective function
	// also returns the function values in f
	virtual double Evaluate(std::vector<double>& f);

	// evaluate objective function
	double Evaluate();

	// print output to screen or not
	void SetVerbose(bool b) { m_verbose = b; }

	bool IsVerbose() const { return m_verbose; }

	// return the FE model
	FEModel* GetFEModel() { return m_fem; }

public:
	double RegressionCoefficient(const std::vector<double>& y0, const std::vector<double>& y);

public: // These functions need to be implemented by derived classes

	// return number of measurements (i.e. nr of terms in objective function)
	virtual int Measurements() = 0;

	// evaluate the function values (i.e. the f_i above)
	virtual void EvaluateFunctions(std::vector<double>& f) = 0;

	// get the measurement vector (i.e. the y_i above)
	virtual void GetMeasurements(std::vector<double>& y) = 0;

	// get the x values (ignore if not applicable)
	virtual void GetXValues(std::vector<double>& x) {}

private:
	FEModel*	m_fem;
	bool	m_verbose;		//!< print data flag
};
