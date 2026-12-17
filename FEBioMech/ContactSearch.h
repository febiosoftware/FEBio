#pragma once
#include <functional>
#include <vector>

class FEMaterialPoint;

class ContactSearch
{
public:
	// helper structure for tracking contacting element pairs
	struct ContactPair
	{
		int elem1;
		int elem2;
	};

public:
	ContactSearch() {}
	virtual ~ContactSearch() {}

public:
	virtual void Init(bool excludeNeighbors) = 0;

	virtual bool Build(double Rmax) = 0;

	//! checks for edge-face intersections
	virtual bool CheckIntersections() = 0;

	// Get the contact pairs. The callback function is called for each pair of material points that are close to each other.
	// If the callback returns true, the pair is added to the list of contact pairs.
	virtual void GetContactPairs(std::vector<ContactPair>& contactPairs, std::function<bool(FEMaterialPoint* mp1, FEMaterialPoint* mp2)> callback) = 0;
};
