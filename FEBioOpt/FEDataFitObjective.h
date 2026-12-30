#pragma once
#include "FEObjectiveFunction.h"

//=============================================================================
// Objective function for fitting value pairs data
// In this case the nonlinear functions are defined as:
// f_i(a) = F(t_i; a)
// where t_i is the time for time step i, and F is the function that will be fitted to the measurement vector.
class FEDataFitObjective : public FEObjectiveFunction
{
public:
	FEDataFitObjective(FEModel* fem);
	~FEDataFitObjective();

	// one-time initialization
	bool Init();

	// This is called before each optimization iteration
	// and should be used by derived classes to reset any data
	void Reset();

	// set the data source
	void SetDataSource(FEDataSource* src);

	// get the data source of data set n
	const FEDataSource* GetDataSource() const { return m_src; }

	// set the data measurements of the last data set
	void SetMeasurements(const std::vector<pair<double, double> >& data);

public:
	// return number of measurements
	int Measurements();

	// evaluate the function values
	void EvaluateFunctions(std::vector<double>& f);

	// get the measurement vector
	void GetMeasurements(std::vector<double>& y);

	void GetXValues(std::vector<double>& x);

private:
	PointCurve		m_lc;	//!< data load curve for evaluating measurements
	FEDataSource*	m_src;	//!< source for evaluating functions
	std::vector<double>	m_x;
};
