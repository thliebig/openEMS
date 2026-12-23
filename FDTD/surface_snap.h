/*
*	Copyright (C) 2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
*
*	This program is free software: you can redistribute it and/or modify
*	it under the terms of the GNU General Public License as published by
*	the Free Software Foundation, either version 3 of the License, or
*	(at your option) any later version.
*
*	This program is distributed in the hope that it will be useful,
*	but WITHOUT ANY WARRANTY; without even the implied warranty of
*	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*	GNU General Public License for more details.
*
*	You should have received a copy of the GNU General Public License
*	along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef SURFACE_SNAP_H
#define SURFACE_SNAP_H

#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <ostream>
#include <set>
#include <vector>

class ContinuousStructure;
class CSProperties;
class CSPrimitives;

//! The surfaces of properties snapped onto a rectilinear mesh as staircases of mesh faces without gaps
/*!
  For a property meshed this way (the conductors), on a Cartesian mesh:
  - what is left of the conductors after the priorities is snapped: every side of it to the nearest
	mesh plane. A cell is inside if a conductor wins at its centre; the faces between an inside and
	an outside cell are on the surface;
  - conductor between two neighbouring centres that reaches neither (thinner than a cell there) has
	both sides at the same mesh plane: the face between the two cells;
  - a 2D primitive becomes the faces whose dual edge (cell centre to cell centre) it crosses an odd
	number of times, except where another solid that wins over it is on both sides of it;
  - a box, cylinder or wire thinner than a cell in both directions across its length has no face left: its
	centre line (GetSegments()) is to be meshed as a curve;
  - any other primitive that gives neither a cell nor a face is left to the edges, see IsSnapped().
  Without gaps by construction: every way from cell to cell through a conductor passes a face on the surface.
  An E edge on such a face, or with four inside cells around it, is a conductor edge.

  The triangles of all primitives (CSPrimitives::GetTriangles) give the places where the property
  changes along the lines through the cell centres; the winding numbers and the priorities there decide,
  as CSXCAD's GetPropertyByCoordPriority() does: a higher-priority dielectric cuts a hole into a
  conductor, conductors that touch or overlap form one body.

  Ties, normal with geometry on mesh lines and cell centres, are decided exactly (exact
  predicates) and consistently along x, y and z: as if all points were shifted by
  eps*(1, delta, delta^2), 0 < delta << 1.
  */
class SurfaceSnap
{
public:
	//! \a lines: the mesh lines per axis, Cartesian
	SurfaceSnap(ContinuousStructure* csx, const std::vector<double> lines[3], unsigned int numThreads);
	~SurfaceSnap();

	//! Snap the primitives of \a props. A property with a primitive that cannot give its surface (a
	//! user-defined primitive) is left out, with a warning.
	void Run(const std::vector<CSProperties*>& props);

	//! the primitive is meshed here, as cells, faces or a curve; any other by its edges
	bool IsSnapped(CSPrimitives* prim) const {return m_Snapped.count(prim)>0;}
	//! a primitive of the snapped properties is left to its edges
	bool HasEdgePrimitives() const {return m_EdgePrims;}

	//! the E edge along \a n from the node \a pos lies on a snapped surface or inside a snapped body
	bool IsConductorEdge(int n, const unsigned int pos[3]) const;

	//! An E edge along n from the node pos
	struct Edge
	{
		int n;
		unsigned int pos[3];
	};
	//! For conductor edges (IsConductorEdge()): the highest priority of the conductors that made them one
	std::vector<int> GetPriorities(const std::vector<Edge>& edges) const;

	void ShowStat(std::ostream& ostr) const;

	//! A straight piece of the centre line of a thin primitive
	struct Segment
	{
		unsigned int prim;
		double p[2][3];
		double side[2][3];  //!< from the centre line to the surface, in two directions across
	};
	const std::vector<Segment>& GetSegments() const {return m_Segments;}
	CSPrimitives* GetPrimitive(const Segment& seg) const {return m_Prims[seg.prim].prim;}
	//! Where the segment is closest to \a pos: no other solid wins over all of its cross-section
	bool SegmentWins(const Segment& seg, const double pos[3]) const;

	//! A crossing of a line with a triangle
	struct Crossing
	{
		double w;           //!< the position along the line
		unsigned int tri;   //!< the triangle
		unsigned int fc;    //!< the first cell centre after it (exact)
	};

protected:
	struct Prim
	{
		CSPrimitives* prim;
		CSProperties* prop;
		int dim;            //!< 3: a solid, 2: a sheet
		bool snapped;
		bool curve;         //!< meshed as its centre line
		bool hasTri;
		size_t t0, t1;      //!< its triangles
	};
	//! a 3D array of bits, written from several threads
	class BitArray3D
	{
	public:
		void Init(const size_t dims[3]);
		size_t Index(const size_t i[3]) const {return (i[0]*m_Dims[1] + i[1])*m_Dims[2] + i[2];}
		bool Get(size_t idx) const {return (m_Words[idx>>6].load(std::memory_order_relaxed)>>(idx&63)) & 1;}
		void Set(size_t idx) {m_Words[idx>>6].fetch_or(uint64_t(1)<<(idx&63), std::memory_order_relaxed);}
		size_t Count() const;
		size_t m_Dims[3] = {0, 0, 0};
	protected:
		std::unique_ptr<std::atomic<uint64_t>[]> m_Words;
		size_t m_NumWords = 0;
	};

	// The lines through the cell centres: axis is the direction a line runs along (0..2), u=(axis+1)%3 and
	// v=(axis+2)%3 are across it, and line = iu*nV+iv counts them (iu, iv: the cell indices along u and v,
	// nV: the number of cells along v).

	// 1. the triangles
	//! the triangles of the primitives; false if there is nothing to snap
	bool CollectPrimitives(const std::vector<CSProperties*>& props);
	//! append the triangles that a line through the cell centres may cross
	void AddCrossable(const std::vector<double>& V, const std::vector<unsigned int>& T);

	// 2. the crossings
	//! the crossings of the lines along \a axis with the triangles from \a tris, each with its line
	void Rasterize(int axis, const std::vector<unsigned int>& tris, std::vector<std::pair<size_t,Crossing> >& found) const;
	//! exact: the crossing comes before the point at \a q on its line
	bool Before(int axis, const Crossing& c, double pu, double pv, double q) const;
	//! exact: the index of the first cell centre after the crossing
	unsigned int FirstAfter(int axis, const Crossing& c, double pu, double pv) const;
	//! m_Tol across the triangle, measured along \a axis
	double TolAlong(int axis, unsigned int tri) const;

	// 3. the solids
	//! the cells and faces of the solids (for the sheets it keeps their crossings)
	void SnapSolids();
	//! Follow one line and mark the metal on it: the face between two centres if the metal reaches neither,
	//! else the cells whose centres it covers (only for lines along z, these pass every centre once)
	void ScanLine(int axis, size_t line, Crossing* cross, size_t nc);
	//! the conductor between two groups of crossings (\a gs: their begins) is only left by rounding, where
	//! the surfaces of two primitives coincide
	bool IsSliver(int axis, const Crossing* cross, const std::vector<size_t>& gs, size_t s, size_t e) const;
	//! the index in m_Faces[axis] of the face below the centre \a fc of a line
	size_t FaceIndex(int axis, size_t line, unsigned int fc) const;
	//! the face below the centre \a fc of a line, for conductor from \a ws to \a we; false outside the mesh
	bool SetFace(int axis, size_t line, unsigned int fc, double ws, double we);

	// 4. the sheets
	//! the faces of a 2D primitive, each with a crossing in it
	void ForSheetFaces(const Prim& sheet, const std::function<void(int axis, size_t line, const Crossing& c)>& func) const;
	//! not between solids that win over the sheet; one that only touches it leaves it
	bool SheetWins(int axis, size_t line, const Crossing& c) const;

	// 5. the questions
	bool CellInside(const size_t i[3]) const;   //!< false outside the mesh
	bool ExtraFace(int axis, const size_t i[3]) const;
	//! the face normal to \a axis below the cell \a i is on the surface
	bool SurfaceFace(int axis, const size_t i[3]) const;
	//! the first conductor by priority on the line \a line along \a axis: at the cell centre \a fc, or (\a face) between it and the one before
	unsigned int FirstConductor(int axis, size_t line, unsigned int fc, bool face) const;

	// thin boxes, cylinders and wires
	//! append the centre line of a box, cylinder or wire that is thinner than the cells it passes
	bool AddSegments(CSPrimitives* prim);
	//! a body around the line from \a p0 to \a p1 is thinner than the cells there, along every axis
	bool IsThin(const double p0[3], const double p1[3], const double width[3]) const;

	ContinuousStructure* m_CSX;
	std::vector<double> m_Lines[3], m_Centres[3];
	size_t m_N[3];
	unsigned int m_NumThreads;
	double m_Tol;       //!< surfaces closer than this coincide

	std::vector<Prim> m_Prims;             //!< by priority, the first wins
	std::vector<Segment> m_Segments;
	BitArray3D m_Found;                    //!< the primitives that gave a cell or a face
	std::set<CSPrimitives*> m_Snapped;
	bool m_EdgePrims = false;
	std::vector<double> m_V;               //!< vertices
	std::vector<unsigned int> m_T;         //!< triangles
	std::vector<unsigned int> m_TriPrim;   //!< the primitive of a triangle
	std::vector<double> m_TriN;            //!< normal (b-a)x(c-a) of a triangle
	std::vector<int8_t> m_TriNS;           //!< its exact signs

	BitArray3D m_Cells;                    //!< inside cells
	BitArray3D m_Faces[3];                 //!< faces of thin conductor and sheets, normal to x, y, z
	std::vector<size_t> m_Offset[3];       //!< the crossings of the solids per line (CSR), per axis
	std::vector<Crossing> m_Cross[3];
	size_t m_NumThinFaces, m_NumSheetFaces, m_NumTriangles;
};

#endif // SURFACE_SNAP_H
