#include "FEMultiDataFitObjective.h"

FEMultiDataFitObjective::FEMultiDataFitObjective(FEModel* fem) : FEObjectiveFunction(fem)
{}

FEMultiDataFitObjective::~FEMultiDataFitObjective()
{
	for (DataSet& ds : m_data) delete ds.src;
	m_data.clear();
}

bool FEMultiDataFitObjective::Init()
{
	if (FEObjectiveFunction::Init() == false) return false;

	// initialize data sources
	if (m_data.empty()) return false;
	for (DataSet& ds : m_data)
	{
		if (ds.src == nullptr) return false;
		if (ds.src->Init() == false) return false;
	}

	return true;
}

// add a new data set
void FEMultiDataFitObjective::AddDataSet(FEDataSource* src, const std::vector<pair<double, double> >& data, double w)
{
	DataSet ds;
	ds.src = src;
	ds.w = w;
	PointCurve& lc = ds.lc;
	lc.Clear();
	int n = (int)data.size();
	for (int i = 0; i < n; ++i)
	{
		const pair<double, double>& pt = data[i];
		lc.Add(pt.first, pt.second);
	}

	m_data.push_back(ds);
}

void FEMultiDataFitObjective::Reset()
{
	// call base class first
	FEObjectiveFunction::Reset();

	for (DataSet& ds : m_data) ds.src->Reset();
}

// return the number of measurements. I.e. the size of the measurement vector
int FEMultiDataFitObjective::Measurements()
{
	int n = 0;
	for (DataSet& ds : m_data) n += ds.lc.Points();
	return n;
}

// Evaluate the measurement vector and return in y0.
// Values are scaled by sqrt(w) so that the sum of squared differences is weighted by w.
void FEMultiDataFitObjective::GetMeasurements(vector<double>& y0)
{
	y0.resize(Measurements());
	int m = 0;
	for (DataSet& ds : m_data)
	{
		double sw = sqrt(ds.w);
		int ndata = ds.lc.Points();
		for (int i = 0; i < ndata; ++i) y0[m++] = sw * ds.lc.Point(i).y;
	}
}

void FEMultiDataFitObjective::GetXValues(std::vector<double>& x)
{
	x = m_x;
}

void FEMultiDataFitObjective::EvaluateFunctions(vector<double>& f)
{
	int N = Measurements();
	f.resize(N);
	m_x.resize(N);
	int m = 0;
	for (DataSet& ds : m_data)
	{
		double sw = sqrt(ds.w);
		int ndata = ds.lc.Points();
		for (int i = 0; i < ndata; ++i, ++m)
		{
			double xi = ds.lc.Point(i).x;
			m_x[m] = xi;
			f[m] = sw * ds.src->Evaluate(xi);
		}
	}
}
