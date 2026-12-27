#pragma once
#include "FEObjectiveFunction.h"

// Objective function for minimization of model parameters
class FEMinimizeObjective : public FEObjectiveFunction
{
	class Function
	{
	public:
		Function(FEModel* fem) : m_fem(fem) {}
		virtual ~Function() {}

		virtual bool Init() { return (m_fem != nullptr); }

		virtual double Target() const = 0;
		virtual double Value() const = 0;

	protected:
		FEModel* m_fem;
	};

public:
	class ParamFunction : public Function
	{
	public:
		string	m_name;
		double* m_var = nullptr;

		double	m_y0 = 0;		// target value (i.e. "measurment")

		ParamFunction(FEModel* fem, const string& name, double trg) : Function(fem), m_name(name), m_y0(trg) {}

	public:
		bool Init() override;
		double Target() const override { return m_y0; }
		double Value() const override { return *m_var; }
	};

	class FilterAvgFunction : public Function
	{
	public:
		FELogElemSource* m_pd = nullptr;
		FEElementSet* m_elemSet = nullptr;
		double	m_y0 = 0;

		FilterAvgFunction(FEModel* fem, FELogElemSource* pd, FEElementSet* elemSet, double trg);

	public:
		bool Init() override;
		double Target() const override { return m_y0; }
		double Value() const override;
	};

public:
	FEMinimizeObjective(FEModel* fem);
	~FEMinimizeObjective();

	// one-time initialization
	bool Init() override;

	void AddFunction(Function* func);

public:
	// return number of measurements
	int Measurements() override;

	// evaluate the function values
	void EvaluateFunctions(std::vector<double>& f) override;

	// get the measurement vector
	void GetMeasurements(std::vector<double>& y) override;

private:
	std::vector<Function*>	m_Func;
};
