#include "FEElementDataObjective.h"
#include <FECore/FEModel.h>

FEElementDataObjective::FEElementDataObjective(FEModel* fem) : FEObjectiveFunction(fem)
{
	m_var = nullptr;
}

void FEElementDataObjective::AddValue(int elemID, double v)
{
	Entry d;
	d.elemId = elemID;
	d.target = v;
	d.pe = nullptr;
	m_Data.push_back(d);
}

void FEElementDataObjective::SetVariable(FELogElemSource* var)
{
	m_var = var;
}

bool FEElementDataObjective::Init()
{
	FEModel& fem = *GetFEModel();
	FEMesh& mesh = fem.GetMesh();

	int N = (int)m_Data.size();
	if (N == 0) return false;

	for (int i = 0; i < N; ++i)
	{
		Entry& di = m_Data[i];
		FEElement* el = mesh.FindElementFromID(di.elemId);
		if (el == nullptr) return false;
		di.pe = el;
	}

	return true;
}

// return number of measurements (i.e. nr of terms in objective function)
int FEElementDataObjective::Measurements()
{
	return (int)m_Data.size();
}

// evaluate the function values (i.e. the f_i above)
void FEElementDataObjective::EvaluateFunctions(vector<double>& f)
{
	assert(m_var);

	int N = (int)m_Data.size();
	f.resize(N);
	FEModel& fem = *GetFEModel();
	FEMesh& mesh = fem.GetMesh();
	for (int i = 0; i < N; ++i)
	{
		FEElement* pe = m_Data[i].pe;

		// calculate element average measure
		double val = m_var->value(*pe);

		// store result
		f[i] = val;
	}
}

// get the measurement vector (i.e. the y_i above)
void FEElementDataObjective::GetMeasurements(vector<double>& y)
{
	int N = (int)m_Data.size();
	y.resize(N);
	for (int i = 0; i < N; ++i)
	{
		y[i] = m_Data[i].target;
	}
}
