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
#include "FEChebyshevFunction.h"
#include "DumpStream.h"
#include "XMLReader.h"
#include <cstdlib>
#include <cctype>

//-----------------------------------------------------------------------------
BEGIN_FECORE_CLASS(FEChebyshevFunction, FEFunction1D)
	ADD_PARAMETER(m_x0, "x0")->setLongName("lower bound of interval");
	ADD_PARAMETER(m_x1, "x1")->setLongName("upper bound of interval");
	ADD_PARAMETER(m_c , "coef")->setLongName("Chebyshev coefficients");
END_FECORE_CLASS();

//-----------------------------------------------------------------------------
FEChebyshevFunction::FEChebyshevFunction(FEModel* fem) : FEFunction1D(fem)
{
	m_x0 = -1.0;
	m_x1 = 1.0;
}

//-----------------------------------------------------------------------------
bool FEChebyshevFunction::Init()
{
	if (m_x1 <= m_x0) return false;
	if (m_c.empty()) return false;
	UpdateDerivatives();
	return FEFunction1D::Init();
}

//-----------------------------------------------------------------------------
void FEChebyshevFunction::Serialize(DumpStream& ar)
{
	FEFunction1D::Serialize(ar);
	if (ar.IsShallow()) return;
	if (ar.IsLoading()) UpdateDerivatives();
}

//-----------------------------------------------------------------------------
FEFunction1D* FEChebyshevFunction::copy()
{
	FEChebyshevFunction* f = new FEChebyshevFunction(GetFEModel());
	f->SetCoefficients(m_c, m_x0, m_x1);
	return f;
}

//-----------------------------------------------------------------------------
void FEChebyshevFunction::SetCoefficients(const std::vector<double>& c, double x0, double x1)
{
	m_c = c;
	m_x0 = x0;
	m_x1 = x1;
	UpdateDerivatives();
}

//-----------------------------------------------------------------------------
// Coefficients of the derivative of a Chebyshev series (with respect to xi), using
// c'_{j-1} = c'_{j+1} + 2 j c_j, with the j = 0 term halved.
void FEChebyshevFunction::UpdateDerivatives()
{
	const std::vector<double>* src = &m_c;
	for (int l = 0; l < 3; ++l)
	{
		std::vector<double> c = *src;
		int n = (int)c.size() - 1;
		std::vector<double>& d = m_d[l];
		if (n < 1) { d.assign(1, 0.0); src = &d; continue; }
		d.assign(n, 0.0);
		for (int j = n; j > 2; --j)
		{
			d[j - 1] = 2.0 * j * c[j];
			c[j - 2] += j * c[j] / (j - 2.0);
		}
		if (n > 1) d[1] = 4.0 * c[2];
		d[0] = c[1];
		src = &d;
	}
}

//-----------------------------------------------------------------------------
double FEChebyshevFunction::clenshaw(const std::vector<double>& c, double xi)
{
	int n = (int)c.size() - 1;
	if (n < 0) return 0.0;
	double b1 = 0.0, b2 = 0.0;
	for (int j = n; j >= 1; --j)
	{
		double b0 = 2.0 * xi * b1 - b2 + c[j];
		b2 = b1;
		b1 = b0;
	}
	return xi * b1 - b2 + c[0];
}

//-----------------------------------------------------------------------------
// l-th derivative (l = 0..3) of the series at x, for x inside [x0, x1]
double FEChebyshevFunction::series(int l, double x) const
{
	double s = 2.0 / (m_x1 - m_x0);
	double xi = (2.0 * x - m_x0 - m_x1) / (m_x1 - m_x0);
	if (l == 0) return clenshaw(m_c, xi);
	double sl = s;
	for (int k = 1; k < l; ++k) sl *= s;
	return clenshaw(m_d[l - 1], xi) * sl;
}

//-----------------------------------------------------------------------------
// l-th derivative (l = 0..3) of the function. Outside [x0, x1] the series is
// continued by its second-order Taylor expansion about the nearest end point,
// so that the value and the first two derivatives remain continuous and the
// function does not grow like a high-degree polynomial outside the interval.
double FEChebyshevFunction::evaluate(int l, double x) const
{
	if ((x >= m_x0) && (x <= m_x1)) return series(l, x);
	const double xe = (x < m_x0 ? m_x0 : m_x1);
	const double dx = x - xe;
	switch (l)
	{
	case 0: return series(0, xe) + dx * (series(1, xe) + 0.5 * dx * series(2, xe));
	case 1: return series(1, xe) + dx * series(2, xe);
	case 2: return series(2, xe);
	default: return 0.0;
	}
}

//-----------------------------------------------------------------------------
double FEChebyshevFunction::value(double x) const { return evaluate(0, x); }

//-----------------------------------------------------------------------------
double FEChebyshevFunction::derive(double x) const { return evaluate(1, x); }

//-----------------------------------------------------------------------------
double FEChebyshevFunction::deriv2(double x) const { return evaluate(2, x); }

//-----------------------------------------------------------------------------
double FEChebyshevFunction::deriv3(double x) const { return evaluate(3, x); }

//-----------------------------------------------------------------------------
bool ReadChebyshevCoefficientFile(FEModel* fem, const char* szfile, int maxnc,
	std::vector<FEChebyshevFunction*>& C, double& ar, bool& har, std::string& err)
{
	C.assign(maxnc, nullptr);
	har = false;

	auto cleanup = [&C]() { for (auto& f : C) { delete f; f = nullptr; } };

	XMLReader xml;
	if (xml.Open(szfile) == false) { err = std::string("Failed to open coefficient file ") + szfile; return false; }

	try {
		XMLTag tag;
		if (xml.FindTag("real_vapor_coefficients", tag) == false)
		{
			err = std::string("Tag real_vapor_coefficients not found in ") + szfile;
			cleanup(); return false;
		}
		++tag;
		while (tag.isend() == false)
		{
			const char* sz = tag.Name();
			if (tag == "ar") { tag.value(ar); har = true; }
			else if ((sz[0] == 'C') && isdigit(sz[1]))
			{
				char* chend = nullptr;
				long k = strtol(sz + 1, &chend, 10);
				if ((chend == nullptr) || (*chend != 0) || (k < 0) || (k >= maxnc)) throw XMLReader::InvalidTag(tag);
				if (C[k]) { err = std::string("Coefficient ") + sz + " is defined twice"; cleanup(); return false; }

				const char* sztype = tag.AttributeValue("type", true);
				if (sztype && (strcmp(sztype, "Chebyshev") != 0)) throw XMLReader::InvalidAttributeValue(tag, "type", sztype);

				double x0 = -1, x1 = 1;
				std::vector<double> c;
				++tag;
				while (tag.isend() == false)
				{
					if      (tag == "x0"  ) tag.value(x0);
					else if (tag == "x1"  ) tag.value(x1);
					else if (tag == "coef") tag.value(c);
					else throw XMLReader::InvalidTag(tag);
					++tag;
				}
				if (c.empty() || (x1 <= x0)) { err = std::string("Invalid Chebyshev data for ") + sz; cleanup(); return false; }

				FEChebyshevFunction* f = new FEChebyshevFunction(fem);
				f->SetCoefficients(c, x0, x1);
				C[k] = f;
			}
			else throw XMLReader::InvalidTag(tag);
			++tag;
		}
	}
	catch (XMLReader::Error& e)
	{
		err = std::string("Error reading ") + szfile + ": " + e.what();
		cleanup(); return false;
	}
	catch (...)
	{
		err = std::string("Error reading ") + szfile;
		cleanup(); return false;
	}

	xml.Close();
	return true;
}
