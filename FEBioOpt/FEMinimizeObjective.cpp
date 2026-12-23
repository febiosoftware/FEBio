#include "FEMinimizeObjective.h"
#include <FECore/FEModel.h>

bool FEMinimizeObjective::ParamFunction::Init()
{
	if (!Function::Init()) return false;

	FEParamValue val = m_fem->GetParameterValue(ParamString(m_name.c_str()));
	if (val.isValid() == false) return false;
	if (val.type() != FE_PARAM_DOUBLE) return false;
	m_var = (double*)val.data_ptr();
	if (m_var == nullptr) return false;
	return true;
}

FEMinimizeObjective::FilterAvgFunction::FilterAvgFunction(FEModel* fem, FELogElemSource* pd, FEElementSet* elemSet, double trg) : Function(fem)
{
	m_pd = pd;
	m_elemSet = elemSet;
	m_y0 = trg;
}

bool FEMinimizeObjective::FilterAvgFunction::Init()
{
	if (!Function::Init()) return false;
	if (m_pd == nullptr) return false;
	if (m_elemSet == nullptr) return false;
	return true;
}

double FEMinimizeObjective::FilterAvgFunction::Value() const
{
	int NE = m_elemSet->Elements();
	double sum = 0.0;
	for (int i = 0; i < NE; ++i)
	{
		sum += m_pd->value(m_elemSet->Element(i));
	}
	sum /= (double)NE;

	return sum;
}

FEMinimizeObjective::FEMinimizeObjective(FEModel* fem) : FEObjectiveFunction(fem)
{}

FEMinimizeObjective::~FEMinimizeObjective()
{
	for (Function* f : m_Func) delete f;
	m_Func.clear();
}

void FEMinimizeObjective::AddFunction(FEMinimizeObjective::Function* func)
{
	m_Func.push_back(func);
}

bool FEMinimizeObjective::Init()
{
	if (FEObjectiveFunction::Init() == false) return false;

	FEModel* fem = GetFEModel();
	if (fem == nullptr) return false;

	int N = (int)m_Func.size();
	for (int i = 0; i < N; ++i)
	{
		Function& Fi = *m_Func[i];
		if (Fi.Init() == false) return false;
	}

	return true;
}

int FEMinimizeObjective::Measurements()
{
	return (int)m_Func.size();
}

void FEMinimizeObjective::EvaluateFunctions(vector<double>& f)
{
	int N = (int)m_Func.size();
	f.resize(N);
	for (int i = 0; i < N; ++i)
	{
		Function& Fi = *m_Func[i];
		f[i] = Fi.Value();
	}
}

void FEMinimizeObjective::GetMeasurements(vector<double>& y)
{
	int N = (int)m_Func.size();
	y.resize(N);
	for (int i = 0; i < N; ++i)
	{
		y[i] = m_Func[i]->Target();
	}
}
