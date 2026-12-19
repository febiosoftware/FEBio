#pragma once
#include "box.h"
#include <vector>
#include "fecore_api.h"

namespace fecore {

	// Class for building a bounding volume hierarchy (BVH). 
	// The BVH is built from a set of axis-aligned bounding boxes (AABBs) 
	// and can be used for efficient spatial queries, such as ray intersection tests or collision detection.
	class FECORE_API BVH {
		struct Imp;

	public:
		// A node in the BVH tree. Each node contains a bounding box and either an index (for leaf nodes)
		// or is an internal node with children.
		struct Node {
			Box box; // bounding box of node
			int index; // index into the supplied boxes array (or -1 for internal nodes)
		};

	public:
		BVH();
		~BVH();
		BVH(const BVH&) = delete;
		BVH& operator=(const BVH&) = delete;

		bool IsValid() const;

		// Empties the BVH and retains vector capacity for reuse.
		void Clear();

		// boxes is an array indexed by the caller's stable primitive IDs.
		// All input coordinates must be finite and lower <= upper. A failed build
		// leaves the tree empty. Empty boxes array constructs an empty tree.
		bool Build(const std::vector<Box>& boxes);

		// Same input order and size as build; topology and primitive IDs persist.
		// A failed refit invalidates the tree so stale bounds cannot be queried.
		bool Refit(const std::vector<Box>& boxes);

	private:
		Imp& m;

		friend struct BVHView;
	};

	// A view of a BVH tree. This is a lightweight structure that can be passed to code for querying the BVH.
	// Note that Build, Clear, a failed Refit, and destruction invalidate existing BVHView objects. Successful Refit preserves them.
	struct FECORE_API BVHView {
		BVHView(BVH& bvh);
		const BVH::Node* nodes = nullptr;
		int leaf_base = 0;
		int count = 0;
	};

	// Predicate returns whether a node's box may contain a matching leaf.
	// Callback receives each matching leaf's primitive ID and returns false to
	// stop traversal. Both are called synchronously; visit order is unspecified.
	// Queries ignore uninitialized boxes and initialized boxes may have zero extent.
	template<class Predicate, class Callback>
	void visit(BVHView tree, Predicate& predicate, Callback& callback) {
		if (!tree.nodes || tree.count == 0) return;

		// Build limits leaf_base to 2^30. A depth-first traversal needs at most
		// 31 pending children, so this fixed array is sufficient by construction.
		int stack[32];
		int size = 0;
		stack[size++] = 1; // start with the root node, which is always at index 1 (index 0 is unused in this implementation)
		while (size) {
			const int index = stack[--size];
			const BVH::Node node = tree.nodes[index];
			if (node.box.empty() || !predicate(node.box)) continue;
			if (index >= tree.leaf_base) {
				if (node.index >= 0 && !callback(node.index)) return;
			}
			else {
				stack[size++] = 2 * index + 1;
				stack[size++] = 2 * index;
			}
		}
	}
}
