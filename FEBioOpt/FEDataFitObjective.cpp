#include "FEDataFitObjective.h"

FEDataFitObjective::FEDataFitObjective(FEModel* fem) : FEObjectiveFunction(fem)
{
	m_src = nullptr;
}

FEDataFitObjective::~FEDataFitObjective()
{
	if (m_src) delete m_src;
	m_src = nullptr;
}

bool FEDataFitObjective::Init()
{
	if (FEObjectiveFunction::Init() == false) return false;

	// get the FE model
	FEModel& fem = *GetFEModel();

	// initialize data source
	if (m_src == 0) return false;
	if (m_src->Init() == false) return false;

	return true;
}

// set the data source
void FEDataFitObjective::SetDataSource(FEDataSource* src)
{
	if (m_src) delete m_src;
	m_src = src;
}

// set the data measurements
void FEDataFitObjective::SetMeasurements(const vector<pair<double, double> >& data)
{
	m_lc.Clear();
	int n = (int)data.size();
	for (int i = 0; i < n; ++i)
	{
		const pair<double, double>& pt = data[i];
		m_lc.Add(pt.first, pt.second);
	}
}

void FEDataFitObjective::Reset()
{
	// call base class first
	FEObjectiveFunction::Reset();

	m_src->Reset();
}

int FEDataFitObjective::Measurements()
{
	return m_lc.Points();
}

// Evaluate the measurement vector and return in y0
void FEDataFitObjective::GetMeasurements(vector<double>& y0)
{
	int ndata = m_lc.Points();
	y0.resize(ndata);
	for (int i = 0; i < ndata; ++i) y0[i] = m_lc.Point(i).y;
}

void FEDataFitObjective::GetXValues(std::vector<double>& x)
{
	x = m_x;
}

void FEDataFitObjective::EvaluateFunctions(vector<double>& f)
{
	int ndata = m_lc.Points();
	m_x.resize(ndata);
	for (int i = 0; i < ndata; ++i)
	{
		double xi = m_lc.Point(i).x;
		m_x[i] = xi;
		f[i] = m_src->Evaluate(xi);
	}
}
