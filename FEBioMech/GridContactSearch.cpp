#include "GridContactSearch.h"
#include <omp.h>
#include <array>

class OMPLockManager
{
public:
	enum { MAX_OMP_LOCKS = 256 };

	OMPLockManager()
	{
		for (int i = 0; i < MAX_OMP_LOCKS; ++i) omp_init_lock(&_lock[i]);
	}

	~OMPLockManager()
	{
		for (int i = 0; i < MAX_OMP_LOCKS; ++i) omp_destroy_lock(&_lock[i]);
	}

	void lock(int i)
	{
		assert(i >= 0 && i < MAX_OMP_LOCKS);
		omp_set_lock(&_lock[i]);
	}

	void unlock(int i)
	{
		assert(i >= 0 && i < MAX_OMP_LOCKS);
		omp_unset_lock(&_lock[i]);
	}

private:
	OMPLockManager(const OMPLockManager&) = delete;
	void operator=(const OMPLockManager&) = delete;

	std::array<omp_lock_t, MAX_OMP_LOCKS> _lock;
};

class OMPLock
{
private:
	OMPLockManager& m_mgr;
	int m_i;

public:
	OMPLock(OMPLockManager& mgr, int i) : m_mgr(mgr), m_i(i)
	{
		m_mgr.lock(m_i);
	}
	~OMPLock()
	{
		m_mgr.unlock(m_i);
	}

	OMPLock(const OMPLock&) = delete;
	OMPLock& operator=(const OMPLock&) = delete;
};

static bool is_neighbor(FESurfaceElement& e1, FESurfaceElement& e2)
{
	int n1 = e1.Nodes();
	int n2 = e2.Nodes();
	for (int i = 0; i < n1; ++i)
		for (int j = 0; j < n2; ++j)
		{
			if (e1.m_node[i] == e2.m_node[j]) return true;
		}
	return false;
}

static bool is_same(FESurfaceElement& e1, FESurfaceElement& e2)
{
	int n1 = e1.Nodes();
	int n2 = e2.Nodes();
	if (n1 != n2) return false;
	for (int i = 0; i < n1; ++i)
	{
		if (e1.m_node[i] != e2.m_node[i]) return false;
	}
	return true;
}

GridContactSearch::Grid::Cell* GridContactSearch::Grid::FindCell(const vec3d& r)
{
	if (!box.valid || m_cell.empty()) return nullptr;

	if (box.isInside(r) == false) return nullptr;

	int ix = (int)(m_nx * (r.x - box.lo.x) / box.width());
	int iy = (int)(m_ny * (r.y - box.lo.y) / box.height());
	int iz = (int)(m_nz * (r.z - box.lo.z) / box.depth());
	if (ix == m_nx) ix--;
	if (iy == m_ny) iy--;
	if (iz == m_nz) iz--;

	int icell = iz * (m_nx * m_ny) + iy * m_nx + ix;
	Cell* c = &m_cell[icell];
	assert(c->m_box.isInside(r));
	return c;
}

int GridContactSearch::Grid::GetCellNeighborHood(Cell* cell, const GridContactSearch::Grid::Cell** cellList)
{
	if (cell == nullptr) return 0;

	int n = 0;
	for (int i = 0; i < 27; ++i)
	{
		const Cell* ci = cell->m_nbr[i];
		if ((ci != nullptr) && (ci->empty() == false)) cellList[n++] = ci;
	}
	return n;
}

GridContactSearch::Grid::Grid()
{
	m_nx = m_ny = m_nz = 0;
}

GridContactSearch::Grid::~Grid()
{}

void GridContactSearch::Grid::Clear()
{
	m_cell.clear();
	box.valid = false;
	m_nx = m_ny = m_nz = 0;
}

bool GridContactSearch::Grid::Build(FESurface& s, int boxDivs, double minBoxSize)
{
	// clear any previous grid
	Clear();

	// update the bounding box
	box.valid = false;
	for (int i = 0; i < s.Nodes(); ++i)
	{
		FENode& node = s.Node(i);
		box.add(node.m_rt);
	}
	for (int i = 0; i < s.Elements(); ++i)
	{
		FESurfaceElement& el = s.Element(i);
		if (el.isActive() == false) continue;
		int nint = el.GaussPoints();
		for (int n = 0; n < nint; ++n)
		{
			FESurfaceMaterialPoint& mp = static_cast<FESurfaceMaterialPoint&>(*el.GetMaterialPoint(n));
			vec3d ri = mp.m_rt;
			box.add(ri);
		}
	}

	// inflate a little, just to be sure
	double R = box.maxExtent();
	box.inflate(minBoxSize);

	// determine the sizes
	double W = box.width();
	double H = box.height();
	double D = box.depth();

	double boxSize = box.maxExtent() / boxDivs;
	if (boxSize < minBoxSize) boxSize = minBoxSize;

	m_nx = (int)(W / boxSize); if (m_nx < 1) m_nx = 1;
	m_ny = (int)(H / boxSize); if (m_ny < 1) m_ny = 1;
	m_nz = (int)(D / boxSize); if (m_nz < 1) m_nz = 1;

	// allocate the grid
	int ncells = m_nx * m_ny * m_nz;
	m_cell.resize(ncells);

	OMPLockManager omp_locks;
	for (int i = 0; i < ncells; ++i) m_cell[i].index = i;

	// helper lookup-table for cell neighbors
	const int LUT[27][3] = {
		{ -1,-1,-1 },{ 0,-1,-1 },{ 1,-1,-1 },
		{ -1, 0,-1 },{ 0, 0,-1 },{ 1, 0,-1 },
		{ -1, 1,-1 },{ 0, 1,-1 },{ 1, 1,-1 },
		{ -1,-1, 0 },{ 0,-1, 0 },{ 1,-1, 0 },
		{ -1, 0, 0 },{ 0, 0, 0 },{ 1, 0, 0 },
		{ -1, 1, 0 },{ 0, 1, 0 },{ 1, 1, 0 },
		{ -1,-1, 1 },{ 0,-1, 1 },{ 1,-1, 1 },
		{ -1, 0, 1 },{ 0, 0, 1 },{ 1, 0, 1 },
		{ -1, 1, 1 },{ 0, 1, 1 },{ 1, 1, 1 } };

	// construct cells
	double X0 = box.lo.x;
	double Y0 = box.lo.y;
	double Z0 = box.lo.z;
#pragma omp parallel for schedule(static)
	for (int k = 0; k < m_nz; ++k)
	{
		Cell* c = m_cell.data() + k * (m_nx * m_ny);
		double z0 = Z0 + k * D / m_nz;
		double z1 = Z0 + (k + 1) * D / m_nz;
		for (int j = 0; j < m_ny; ++j)
		{
			double y0 = Y0 + j * H / m_ny;
			double y1 = Y0 + (j + 1) * H / m_ny;
			for (int i = 0; i < m_nx; ++i, ++c)
			{
				double x0 = X0 + i * W / m_nx;
				double x1 = X0 + (i + 1) * W / m_nx;

				c->m_box = fecore::Box(vec3d(x0, y0, z0), vec3d(x1, y1, z1));
				c->m_box.inflate(minBoxSize);

				// assign neighbors
				c->m_nbr.assign(27, nullptr);
				for (int n = 0; n < 27; ++n)
				{
					const int* l = LUT[n];
					c->m_nbr[n] = GetCell(i + l[0], j + l[1], k + l[2]);
				}
			}
		}
	}

	// assign elements to grid cells
	cellSet.assign(s.Elements(), std::set<int>());
	cellCount.assign(m_cell.size(), 0);

#pragma omp parallel
	{
#pragma omp for
		for (int i = 0; i < s.Elements(); ++i)
		{
			FESurfaceElement& el = s.Element(i);
			if (el.isActive())
			{
				int nint = el.GaussPoints();
				for (int n = 0; n < nint; ++n)
				{
					FESurfaceMaterialPoint& mp = static_cast<FESurfaceMaterialPoint&>(*el.GetMaterialPoint(n));
					Cell* c = FindCell(mp.m_rt); assert(c);
					if (c)
					{
						cellSet[i].insert(c->index);
					}
				}
			}
		}

#pragma omp for
		for (int i = 0; i < s.Elements(); ++i)
		{
			for (int c : cellSet[i])
			{
				Cell* cell = &m_cell[c];
				OMPLock lock(omp_locks, cell->index % OMPLockManager::MAX_OMP_LOCKS);
				cellCount[c]++;
			}
		}

#pragma omp for
		for (int i = 0; i < m_cell.size(); ++i)
		{
			m_cell[i].m_elemList.reserve(cellCount[i]);
		}

#pragma omp for
		for (int i = 0; i < s.Elements(); ++i)
		{
			for (int c : cellSet[i])
			{
				Cell* cell = &m_cell[c];
				OMPLock lock(omp_locks, cell->index % OMPLockManager::MAX_OMP_LOCKS);
				cell->m_elemList.push_back(&s.Element(i));
			}
		}
	}

	return true;
}

const GridContactSearch::Grid::Cell* GridContactSearch::Grid::GetCell(int i, int j, int k) const
{
	if ((i < 0) || (i >= m_nx)) return nullptr;
	if ((j < 0) || (j >= m_ny)) return nullptr;
	if ((k < 0) || (k >= m_nz)) return nullptr;
	return &m_cell[k * (m_nx * m_ny) + j * m_nx + i];
}

GridContactSearch::GridContactSearch(FESurface& surf1, FESurface& surf2) : m_surf1(surf1), m_surf2(surf2)
{}

GridContactSearch::~GridContactSearch()
{}

void GridContactSearch::Init(bool excludeNeighbors)
{
	m_NNL.Create(m_surf1);
	BuildNeighborTable(excludeNeighbors);
	m_grid.Clear();
}

bool GridContactSearch::Build(double Rmax)
{
	// build the AABB for each element of surface 2
	m_elem2Boxes.resize(m_surf2.Elements());
#pragma omp parallel for
	for (int i = 0; i < m_surf2.Elements(); ++i)
	{
		FESurfaceElement& el = m_surf2.Element(i);
		m_elem2Boxes[i].valid = false;
		for (int n = 0; n < el.GaussPoints(); ++n)
		{
			FESurfaceMaterialPoint& mp = static_cast<FESurfaceMaterialPoint&>(*el.GetMaterialPoint(n));
			vec3d r = mp.m_rt;
			m_elem2Boxes[i].add(r);
		}
		m_elem2Boxes[i].inflate(Rmax);
	}

	// build the grid
	int ndivs = (int)pow(m_surf2.Elements(), 0.33333);
	if (ndivs < 2) ndivs = 2;
	return m_grid.Build(m_surf2, ndivs, Rmax);
}

bool GridContactSearch::CheckIntersections()
{
	int intersectionCount = 0;
#pragma omp parallel for shared(intersectionCount) schedule(dynamic)
	for (int i = 0; i < m_surf1.Nodes(); ++i)
	{
		int n0 = m_surf1.NodeIndex(i);
		int nval = m_NNL.Valence(i);
		int* nnl = m_NNL.NodeList(i);
		vec3d r0 = m_surf1.Node(i).m_rt;

		const Grid::Cell* c[27] = { nullptr };
		int nc = m_grid.GetCellNeighborHood(m_grid.FindCell(r0), &c[0]);

		for (int j = 0; j < nval; ++j)
		{
			if (nnl[j] > i)
			{
				int n1 = m_surf1.NodeIndex(nnl[j]);
				vec3d r1 = m_surf1.Node(nnl[j]).m_rt;
				vec3d e = r1 - r0;
				double l = e.unit();

				for (int k = 0; k < nc; ++k)
				{
					const Grid::Cell* cl = c[k]; assert(cl);
					if (cl == nullptr) continue;
					for (FESurfaceElement* el2 : cl->m_elemList)
					{
						FESurfaceElement& el = *el2;
						if (!el.HasNode(n0) && !el.HasNode(n1))
						{
							double rs[2] = { 0 }, g(0);
							if (m_surf2.Intersect(el, r0, e, rs, g, 1e-7, false))
							{
								if ((g >= 0) && (g <= l))
								{
# pragma omp atomic
									intersectionCount++;
								}
							}
						}
					}
				}
			}
		}
	}
	return (intersectionCount != 0);
}

void GridContactSearch::GetContactPairs(std::vector<ContactPair>& contactPairs, std::function<bool(FEMaterialPoint* mp1, FEMaterialPoint* mp2)> callback)
{
	contactPairs.clear();

	// build the list of active elements
#pragma omp parallel
	{
		vector<int> iptag(m_surf2.Elements(), -1);
		vector<int> eltag(m_surf2.Elements(), -1);
		int index = 0;
#pragma omp for schedule(dynamic, 5)
		for (int i = 0; i < m_surf1.Elements(); ++i)
		{
			FESurfaceElement& el1 = m_surf1.Element(i);
			if (el1.isActive())
			{
				// list of elements to exclude. This will be neighbors and elements
				// already processed
				set<FESurfaceElement*>& excludeList = m_elem1Neighbors[i];
				for (auto el : excludeList) eltag[el->m_lid] = i;

				Grid::Cell* lastCell = nullptr;
				const Grid::Cell* c[27] = { nullptr };
				int nc = 0;
				for (int n = 0; n < el1.GaussPoints(); ++n, ++index)
				{
					FESurfaceMaterialPoint& mp1 = static_cast<FESurfaceMaterialPoint&>(*el1.GetMaterialPoint(n));
					vec3d r1 = mp1.m_rt;
					
					// find the grid cell this point is in and loop over the cell's neighborhood
					Grid::Cell* cell = m_grid.FindCell(r1);
					if (cell != lastCell)
					{
						nc = m_grid.GetCellNeighborHood(cell, &c[0]);
						lastCell = cell;
					}

					for (int l = 0; l < nc; ++l)
					{
						const Grid::Cell* cl = c[l];
						if (cl == nullptr) continue;

						fecore::Box box = cl->m_box;
						if (!box.isInside(r1))
							continue;

						for (FESurfaceElement* el2 : cl->m_elemList)
						{
							// make sure we did not process this element yet
							// and the element is not a neighbor (which can be the case for self-contact)
							if (el2->isActive() && (iptag[el2->m_lid] != index) && (eltag[el2->m_lid] != i))
							{
								// see if the point is inside the padded bounding box of the element. If not, we can skip this element.
								if (!m_elem2Boxes[el2->m_lid].isInside(r1))
								{
									iptag[el2->m_lid] = index;
									continue;
								}

								// Next, we see if any integration point of el2 is close to the current 
								// integration point of el1. 
								for (int m = 0; m < el2->GaussPoints(); ++m)
								{
									FEMaterialPoint* mp2 = el2->GetMaterialPoint(m);

									if (callback && callback(&mp1, mp2))
									{
										// we found one, so insert it to the list of active elements
										#pragma omp critical
										contactPairs.push_back(ContactPair{ i, el2->m_lid });

										// mark it so we don't process it again
										eltag[el2->m_lid] = i;
										break;
									}
								}
								// mark it so this integration point doesn't process this element again
								iptag[el2->m_lid] = index;
							}
						}
					}
				}
			}
		}
	}
}

void GridContactSearch::BuildNeighborTable(bool excludeNeighbors)
{
	m_elem1Neighbors.resize(m_surf1.Elements());

	if (excludeNeighbors)
	{
		// build the full neighbor element list.
		for (int i = 0; i < m_surf1.Elements(); ++i)
		{
			FESurfaceElement& el1 = m_surf1.Element(i);
			if (el1.isActive())
			{
				set<FESurfaceElement*>& nbrList = m_elem1Neighbors[i];
				nbrList.clear();

				for (int j = 0; j < m_surf2.Elements(); ++j)
				{
					FESurfaceElement& el2 = m_surf2.Element(j);
					if (el2.isActive() && is_neighbor(el1, el2))
					{
						nbrList.insert(&el2);
					}
				}
			}
		}
	}
	else
	{
		// If we don't exclude neighbors, we just build a list of each element itself.
		// Just to ensure that the element is not included in the case of self-contact.
		for (int i = 0; i < m_surf1.Elements(); ++i)
		{
			FESurfaceElement& el1 = m_surf1.Element(i);
			if (el1.isActive())
			{
				set<FESurfaceElement*>& nbrList = m_elem1Neighbors[i];
				nbrList.clear();

				for (int j = 0; j < m_surf2.Elements(); ++j)
				{
					FESurfaceElement& el2 = m_surf2.Element(j);
					if (el2.isActive() && ::is_same(el1, el2))
					{
						nbrList.insert(&el2);
					}
				}
			}
		}
	}
}
