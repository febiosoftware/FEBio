#pragma once
#include "ContactSearch.h"
#include <FECore/bvh.h>
#include <FECore/FESurface.h>
#include <FECore/box.h>
#include <FECore/FENodeNodeList.h>

class BVHContactSearch : public ContactSearch
{
public:
	BVHContactSearch(FESurface& surf1, FESurface& surf2);
	~BVHContactSearch() override;
	
	void Init(bool excludeNeighbors) override;
	
	bool Build(double Rmax) override;
	
	bool CheckIntersections() override;
	
	void GetContactPairs(std::vector<ContactPair>& contactPairs, std::function<bool(FEMaterialPoint* mp1, FEMaterialPoint* mp2)> callback) override;

private:
	void UpdateBoxes(double Rmax);

private:
	fecore::BVH m_bvh;
	FENodeNodeList m_NNL;

	bool m_excludeNeighbors = false;

	std::vector<fecore::Box> m_boxes; // AABB for each element of surface 2

	FESurface& m_surf1;
	FESurface& m_surf2;
};
