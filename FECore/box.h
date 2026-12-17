#pragma once
#include "vec3d.h"

namespace fecore {

	// Represents an axis-aligned bounding box (AABB) in 3D space.
	struct Box
	{
		bool valid;
		vec3d lo;
		vec3d hi;

		Box() : valid(false), lo(0, 0, 0), hi(0, 0, 0) {}

		Box(double x0, double y0, double z0, double x1, double y1, double z1) : valid(true), lo(x0, y0, z0), hi(x1, y1, z1) {}

		Box(const vec3d& lo, const vec3d& hi) : valid(true), lo(lo), hi(hi) {}

		bool empty() const { return !valid; }

		void add(const vec3d& p) {
			if (!valid) {
				lo = p;
				hi = p;
				valid = true;
			}
			else {
				lo = vec3d(fmin(lo.x, p.x), fmin(lo.y, p.y), fmin(lo.z, p.z));
				hi = vec3d(fmax(hi.x, p.x), fmax(hi.y, p.y), fmax(hi.z, p.z));
			}
		}

		void inflate(double padding) {
			if (!valid) return;
			lo -= vec3d(padding, padding, padding);
			hi += vec3d(padding, padding, padding);
		}

		void inflate(const vec3d& padding) {
			if (!valid) return;
			lo -= padding;
			hi += padding;
		}

		double maxExtent() const
		{
			if (!valid) return 0.0;

			double sx = hi.x - lo.x;
			double sy = hi.y - lo.y;
			double sz = hi.z - lo.z;

			if ((sx >= sy) && (sx >= sz)) return sx;
			if ((sy >= sx) && (sy >= sz)) return sy;
			if ((sz >= sx) && (sz >= sy)) return sz;
			// we should never reach here
			return 0;
		}

		double width () const { return (valid?hi.x - lo.x:0); }
		double height() const { return (valid?hi.y - lo.y:0); }
		double depth () const { return (valid?hi.z - lo.z:0); }

		bool isInside(const vec3d& p) const {
			return valid && 
				(p.x >= lo.x) && (p.x <= hi.x) &&
				(p.y >= lo.y) && (p.y <= hi.y) &&
				(p.z >= lo.z) && (p.z <= hi.z);
		}
	};

	// helper structor for computing the union of two bounding boxes
	struct UnionBoxes {
		Box operator()(const Box& a, const Box& b) const {
			if (!a.valid) return b;
			if (!b.valid) return a;
			return Box(
				fmin(a.lo.x, b.lo.x), fmin(a.lo.y, b.lo.y), fmin(a.lo.z, b.lo.z),
				fmax(a.hi.x, b.hi.x), fmax(a.hi.y, b.hi.y), fmax(a.hi.z, b.hi.z)
			);
		}
	};

	// Helper structures for building the padded bounding box around a point.
	// PointToBox takes a point and returns a bounding box around that point with the specified padding.
	struct PointToBox
	{
		double padding = 0.0;

		Box operator()(const vec3d& p) const
		{
			return { p - vec3d(padding, padding, padding), p + vec3d(padding, padding, padding) };
		}
	};
}
