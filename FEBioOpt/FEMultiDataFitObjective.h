#pragma once
#include "FEObjectiveFunction.h"

// Objective function for fitting value pairs data
// In this case the nonlinear functions are defined as:
// f_i(a) = F(t_i; a)
// where t_i is the time for time step i, and F is the function that will be fitted to the measurement vector.
// Several data sets can be fitted simultaneously. Each data set k has its own data source F_k,
// measurements, and weight w_k. The objective function is then
// sum_k w_k sum_i [F_k(t_ki; a) - y_ki]^2
class FEMultiDataFitObjective : public FEObjectiveFunction
{
public:
	struct DataSet
	{
		FEDataSource*	src = nullptr;	//!< source for evaluating functions
		PointCurve		lc;				//!< data load curve for evaluating measurements
		double			w = 1.0;		//!< weight of this data set
	};

public:
	FEMultiDataFitObjective(FEModel* fem);
	~FEMultiDataFitObjective();

	// one-time initialization
	bool Init();

	// This is called before each optimization iteration
	// and should be used by derived classes to reset any data
	void Reset();

	// add a new data set with the given data source and weight
	void AddDataSet(FEDataSource* src, const std::vector<pair<double, double> >& data, double w = 1.0);

	// number of data sets
	int DataSets() const { return (int)m_data.size(); }

	// get the data set n
	const DataSet& GetDataSet(int n) const { return m_data[n]; }

public:
	// return number of measurements (all data sets)
	int Measurements() override;

	// evaluate the function values
	void EvaluateFunctions(std::vector<double>& f) override;

	// get the measurement vector
	void GetMeasurements(std::vector<double>& y) override;

	void GetXValues(std::vector<double>& x) override;

private:
	std::vector<DataSet>	m_data;	//!< the data sets
	std::vector<double>		m_x;
};
