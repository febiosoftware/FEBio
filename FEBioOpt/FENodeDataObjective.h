#pragma once
#include "FEObjectiveFunction.h"

// This objective function evaluates node values with a user-defined
// table of values. The table stores for each node the required value. 
class FENodeDataObjective : public FEObjectiveFunction
{
	struct Entry {
		int			nodeId;	// the ID of the node
		double		target;	// the target value
		int			index;	// zero-based node index
		int			ivar;  // variable
	};

public:
	FENodeDataObjective(FEModel* fem);

	bool Init() override;

	bool AddValue(int elemID, std::vector<double>& v);

	void AddVariable(FELogNodeData* var);

public:
	// return number of measurements (i.e. nr of terms in objective function)
	int Measurements() override;

	// evaluate the function values (i.e. the f_i above)
	void EvaluateFunctions(std::vector<double>& f) override;

	// get the measurement vector (i.e. the y_i above)
	void GetMeasurements(std::vector<double>& y) override;

private:
	std::vector<Entry>				m_Data;
	std::vector<FELogNodeData*>		m_var;
};
