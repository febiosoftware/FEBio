#include "bvh.h"
#include <algorithm>
#include <numeric>
#include <cstdint>
#include <cmath>

namespace fecore {

	// PIMPL idiom for BVH implementation details
	struct BVH::Imp
	{
		std::vector<BVH::Node> nodes;
		int base = 0; // closest power of two greater than or equal to the number of supplied boxes.
		int count = 0; // number of supplied boxes.

		Box scene;
		std::vector<uint64_t> keys;
		std::vector<int> ids;
	};

	BVH::BVH() : m(*new Imp())
	{
	}

	BVH::~BVH()
	{
		delete &m;
	}

	bool BVH::IsValid() const
	{
		return !m.nodes.empty();
	}

	void BVH::Clear()
	{
		m.nodes.clear();
		m.keys.clear();
		m.ids.clear();
		m.base = 0;
		m.count = 0;
	}

	// Normalization and centroids are computed in double. Half-scaling avoids
	// overflow when the bounds straddle large positive and negative coordinates.
	// Degenerate or unrepresentable extents all map to the same integer bin;
	// this can hurt ordering, but cannot affect the retained double-precision box.
	unsigned int quantize(double a, double b, double lo, double hi) {
		const double center = 0.5 * a + 0.5 * b;
		const double half_extent = 0.5 * hi - 0.5 * lo;
		if (!(half_extent > 0.0) || !isfinite(half_extent)) return 0;
		const double t = (0.5 * center - 0.5 * lo) / half_extent;
		if (!(t > 0.0)) return 0;
		if (t >= 1.0) return 1023;
		return static_cast<unsigned int>(t * 1024.0);
	}

	// Interleave 10 bits per axis; keys are for ordering, never geometry.
	unsigned int spread(unsigned int x) {
		x = (x | (x << 16)) & 0x030000FFu;
		x = (x | (x << 8)) & 0x0300F00Fu;
		x = (x | (x << 4)) & 0x030C30C3u;
		x = (x | (x << 2)) & 0x09249249u;
		return x;
	}

	// Generate Morton keys for each bounding box. The keys are used to sort the boxes in a way that preserves spatial locality.
	void make_keys(const fecore::Box* boxes, const fecore::Box* all, int n,
		uint64_t* keys_in, int* ids_in) {
		for (int i = 0; i < n; ++i)
		{
			const fecore::Box b = boxes[i], scene = *all;
			unsigned x = quantize(b.lo.x, b.hi.x, scene.lo.x, scene.hi.x);
			unsigned y = quantize(b.lo.y, b.hi.y, scene.lo.y, scene.hi.y);
			unsigned z = quantize(b.lo.z, b.hi.z, scene.lo.z, scene.hi.z);
			unsigned morton = spread(x) | (spread(y) << 1) | (spread(z) << 2);
			// Unique IDs resolve duplicate Morton codes deterministically.
			keys_in[i] = (uint64_t(morton) << 32) | uint32_t(i);
			ids_in[i] = i;
		}
	}

	// kernel for writing the leaf nodes of the BVH tree. Each thread writes one leaf node, which contains a bounding box and an index into the original boxes array.
	void write_leaves(BVH::Node* nodes, int base, int n, const int* ids, const fecore::Box* boxes) {
		for (int i = 0; i < base; ++i)
		{
			int id = i < n ? ids[i] : -1;
			nodes[base + i].index = id;
			nodes[base + i].box = id >= 0 ? boxes[id] : fecore::Box();
		}
	}

	// kernel for refitting the leaf nodes of the BVH tree. Each thread updates one leaf node, which contains a bounding box and an index into the original boxes array.
	void refit_leaves(BVH::Node* nodes, int base, int n, const fecore::Box* boxes) {
		for (int i = 0; i < n; ++i)
		{
			int id = nodes[base + i].index;
			nodes[base + i].box = boxes[id];
		}
	}

	// Children have larger indices than their parents, so update in reverse order.
	void update_parents(BVH::Node* nodes, int base) {
		for (int i = base - 1; i > 0; --i)
		{
			nodes[i].box = UnionBoxes{}(nodes[2 * i].box, nodes[2 * i + 1].box);
			nodes[i].index = -1; // internal node
		}
	}

	bool BVH::Build(const std::vector<Box>& boxes)
	{
		Clear();
		// make sure we have some work to do
		if (boxes.empty()) return true;

		// we can only handle a max number of boxes
		size_t n = boxes.size();
		if (n > (1 << 30)) return false;

		// we need to tree size to be a power of two, so we pad the number of boxes to the next power of two
		int base = 1;
		while (base < n) base *= 2;

		// allocate temp storage
		m.nodes.resize(size_t(base) * 2);
		m.keys.resize(n);
		m.ids.resize(n);

		// compute the bounding box of the entire scene
		// result is in `scene`
		m.scene = std::accumulate(boxes.begin(), boxes.end(), Box{}, UnionBoxes{});

		// Generate the Morton keys for each bounding box. The keys are used to sort the boxes in a way that preserves spatial locality.
		make_keys(boxes.data(), &m.scene, n, m.keys.data(), m.ids.data());

		std::sort(m.ids.begin(), m.ids.end(), [&](int a, int b) { return m.keys[a] < m.keys[b]; });

		// Write the leaf nodes of the BVH tree. Each thread writes one leaf node, which contains a bounding box and an index into the original boxes array.
		// Note that there can be more nodes than leaves. The additional padded nodes are initialized with invalid boxes and indices.
		write_leaves(m.nodes.data(), base, n, m.ids.data(), boxes.data());

		// Now it's time to build the actual tree. 
		// The BVH is built in a bottom-up manner, starting from the leaves and working up to the root. 
		// Each internal node is created by merging two child nodes, 
		// and the bounding box of the internal node is computed as the union of the bounding boxes of its children.
		update_parents(m.nodes.data(), base);

		m.base = base; m.count = static_cast<int>(n);
		return true;
	}

	bool BVH::Refit(const std::vector<Box>& boxes) {
		size_t n = boxes.size();
		if (n != m.count || (n && !m.nodes.data())) { Clear(); return false; }
		if (n == 0) return true;
		refit_leaves(m.nodes.data(), m.base, n, boxes.data());
		update_parents(m.nodes.data(), m.base);
		return true;
	}

	BVHView::BVHView(BVH& bvh)
		: nodes(bvh.m.nodes.data()), leaf_base(bvh.m.base), count(bvh.m.count) {}
}
