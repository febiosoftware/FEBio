#pragma once
#include <FECore/box.h>
#include <FECore/FESurface.h>
#include <FECore/FENodeNodeList.h>
#include <vector>
#include <set>
#include "ContactSearch.h"

class GridContactSearch : public ContactSearch
{
private:
	class Grid
	{
	public:
		class Cell
		{
		public:
			Cell() {}
			Cell(const Cell& c) : m_box(c.m_box), m_elemList(c.m_elemList), m_nbr(c.m_nbr) {}

			bool empty() const { return m_elemList.empty(); }

		public:
			fecore::Box m_box; // Note that this is a padded box (by Rmax)
			std::vector<FESurfaceElement*>	m_elemList;
			std::vector<const Cell*>	m_nbr;
			int index = -1;
		};

	public:
		Grid();
		~Grid();

		Grid(const Grid&) = delete;
		void operator=(const Grid&) = delete;

		void Clear();

		bool Build(FESurface& s, int boxDivs, double minBoxSize);

		Cell* FindCell(const vec3d& r);

		int GetCellNeighborHood(Cell* cell, const Cell** cellList);

		const Cell* GetCell(int i, int j, int k) const;

	protected:
		fecore::Box box;
		int		m_nx, m_ny, m_nz;
		std::vector<Cell> m_cell;

		// scratch space for grid construction
		std::vector< std::set<int> > cellSet;
		std::vector<int> cellCount;
	};

public:
	GridContactSearch(FESurface& surf1, FESurface& surf2);
	~GridContactSearch() override;

	void Init(bool excludeNeighbors) override;

	bool Build(double Rmax) override;

	//! checks for edge-face intersections
	bool CheckIntersections() override;

	// Get the contact pairs. The callback function is called for each pair of material points that are close to each other.
	// If the callback returns true, the pair is added to the list of contact pairs.
	void GetContactPairs(std::vector<ContactPair>& contactPairs, std::function<bool (FEMaterialPoint* mp1, FEMaterialPoint* mp2)> callback) override;

private:
	void BuildNeighborTable(bool excludeNeighbors);

private:
	FESurface& m_surf1;
	FESurface& m_surf2;
	std::vector< std::set<FESurfaceElement*> >	m_elem1Neighbors;
	std::vector< fecore::Box> m_elem2Boxes; // bounding boxes of elements in surface 2 padded by Rmax
	FENodeNodeList m_NNL;
	Grid m_grid;
};

