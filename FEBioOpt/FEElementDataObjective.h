#pragma once
#include "FEObjectiveFunction.h"

// This objective function evaluates element values with a user-defined
// table of values. The table stores for each element the required value. 
class FEElementDataObjective : public FEObjectiveFunction
{
	struct Entry {
		int			elemId;	// the ID of the element
		double		target;	// the target value
		FEElement* pe;		// pointer to element
	};

public:
	FEElementDataObjective(FEModel* fem);

	bool Init() override;

	void AddValue(int elemID, double v);

	void SetVariable(FELogElemSource* var);

public:
	// return number of measurements (i.e. nr of terms in objective function)
	int Measurements() override;

	// evaluate the function values (i.e. the f_i above)
	void EvaluateFunctions(std::vector<double>& f) override;

	// get the measurement vector (i.e. the y_i above)
	void GetMeasurements(std::vector<double>& y) override;

private:
	std::vector<Entry>	m_Data;
	FELogElemSource* m_var;
};
