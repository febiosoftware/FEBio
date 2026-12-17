#include "BVHContactSearch.h"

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

BVHContactSearch::BVHContactSearch(FESurface& surf1, FESurface& surf2) : m_surf1(surf1), m_surf2(surf2)
{

}

BVHContactSearch::~BVHContactSearch()
{

}

void BVHContactSearch::Init(bool excludeNeighbors)
{
	m_excludeNeighbors = excludeNeighbors;
	m_NNL.Create(m_surf1);
}

bool BVHContactSearch::Build(double Rmax)
{
	// build the AABB for each element of surface 2
	UpdateBoxes(Rmax);

	// build or update the BVH
	if (m_bvh.IsValid() == false)
		return m_bvh.Build(m_boxes);
	else
		if (!m_bvh.Refit(m_boxes))
			return m_bvh.Build(m_boxes);

	return true;
}

void BVHContactSearch::UpdateBoxes(double Rmax)
{
	m_boxes.resize(m_surf2.Elements());
#pragma omp parallel for
	for (int i = 0; i < m_surf2.Elements(); ++i)
	{
		FESurfaceElement& el = m_surf2.Element(i);
		fecore::Box& box = m_boxes[i];
		box.valid = false;

		if (el.isActive())
		{
			for (int i = 0; i < el.Nodes(); ++i)
			{
				FENode& node = m_surf2.Node(el.m_lnode[i]);
				box.add(node.m_rt);
			}
			for (int i = 0; i < el.GaussPoints(); ++i)
			{
				FEMaterialPoint* mp = el.GetMaterialPoint(i);
				vec3d r = mp->m_rt;
				box.add(r);
			}
			box.inflate(Rmax);
		}
	}
}

bool BVHContactSearch::CheckIntersections()
{
	fecore::BVHView bvh(m_bvh);
	int intersectionCount = 0;
#pragma omp parallel for shared(intersectionCount) schedule(dynamic, 5)
	for (int i = 0; i < m_surf1.Nodes(); ++i)
	{
		int n0 = m_surf1.NodeIndex(i);
		int nval = m_NNL.Valence(i);
		int* nnl = m_NNL.NodeList(i);
		vec3d r0 = m_surf1.Node(i).m_rt;

		for (int j = 0; j < nval; ++j)
		{
			if (nnl[j] > i)
			{
				int n1 = m_surf1.NodeIndex(nnl[j]);
				vec3d r1 = m_surf1.Node(nnl[j]).m_rt;
				vec3d e = r1 - r0;
				double l = e.unit();

				auto pred = [&](const fecore::Box& box) -> bool {
					return fecore::intersectsLine(box, fecore::Ray(r0, e));
					};

				auto cb = [&](int iel2) {
					FESurfaceElement& el = m_surf2.Element(iel2);
					if (!el.HasNode(n0) && !el.HasNode(n1))
					{
						double rs[2] = { 0 }, g(0);
						if (m_surf2.Intersect(el, r0, e, rs, g, 1e-7, false))
						{
							if ((g >= 0) && (g <= l))
							{
# pragma omp atomic
								intersectionCount++;
								return false;
							}
						}
					}
					return true;
				};

				fecore::visit(bvh, pred, cb);
			}
		}
	}
	return (intersectionCount != 0);
}

void BVHContactSearch::GetContactPairs(std::vector<ContactPair>& contactPairs, std::function<bool(FEMaterialPoint* mp1, FEMaterialPoint* mp2)> callback)
{
	contactPairs.clear();
	fecore::BVHView bvh(m_bvh);

#pragma omp parallel
	{
		vector<int> eltag(m_surf2.Elements(), -1);

#pragma omp for schedule(dynamic, 5)
		for (int i = 0; i < m_surf1.Elements(); ++i)
		{
			FESurfaceElement& el1 = m_surf1.Element(i);
			if (el1.isActive() == false) continue;

			int nint = el1.GaussPoints();
			for (int n = 0; n < nint; ++n)
			{
				FESurfaceMaterialPoint& mp1 = static_cast<FESurfaceMaterialPoint&>(*el1.GetMaterialPoint(n));
				vec3d r1 = mp1.m_rt;

				auto pred = [&](const fecore::Box& box) -> bool {
					return box.isInside(r1);
					};

				auto cb = [&](int iel2) {

					if (iel2 < 0) return true;

					FESurfaceElement& el2 = m_surf2.Element(iel2);
					if (el2.isActive() == false) return true;

					if (eltag[iel2] == i) return true;

					if (m_excludeNeighbors && ::is_neighbor(el1, el2)) return true;
					if (::is_same(el1, el2)) return true;

					int nint2 = el2.GaussPoints();
					for (int m = 0; m < nint2; ++m)
					{
						FEMaterialPoint* mp2 = el2.GetMaterialPoint(m);
						if (callback && callback(&mp1, mp2))
						{
#pragma omp critical
							contactPairs.push_back(ContactPair{ i, el2.m_lid });
							eltag[iel2] = i;
							break;
						}
					}

					return true;
					};

				fecore::visit(bvh, pred, cb);
			}
		}
	}
}
