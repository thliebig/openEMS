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
#include <limits>
#include <memory>
#include <ostream>
#include <set>
#include <utility>
#include <vector>

#include "CSXCAD_Global.h"

class ContinuousStructure;
class CSProperties;
class CSPrimitives;

//! Metal on the mesh without gaps
/*!
  The rule: take the straight line between the centres of two neighbouring cells. With metal anywhere on it, the
  mesh face between the two cells is metal, that is its four edges.

  - No gaps: a way from cell to cell that passes metal passes a metal face, however thin or tilted the metal is.
  - Every side of the metal goes to the nearest mesh plane. Metal thinner than a cell becomes a single layer of faces, or
	is one cell thick where it holds a centre. A sheet (a 2D primitive) is metal without a thickness.
  - What metal is, is settled before, at the real positions: of the solids around a point the one with the highest
	priority wins, as in CSXCAD's GetPropertyByCoordPriority(). A sheet is there unless solids that win over it are on
	both sides of it, so it stays on the face of a substrate.
  - Metal that no such line meets is left to the edges, see IsSnapped(). For a box, cylinder or wire thinner than
	the cells in both directions across, only its centre line (GetSegments()) is to be meshed, as a curve.

  Where metal begins and ends on a line comes from the triangles of the primitives (CSPrimitives::GetTriangles()).

  Geometry often lies exactly on mesh lines and in the middle between them. The cell centres are therefore a little off
  the middle, far more than the rounding errors and far less than matters: no face of the geometry lies on a centre, and
  the lines along x, y and z always agree on which side of it a centre is.

  On a cylindrical mesh the lines are rays, circles and lines along z.
  */
class SurfaceSnap
{
public:
	//! \a lines: the mesh lines per axis (r, alpha and z on a cylindrical \a mesh). \a closedAlpha: the last
	//! line along alpha is the first one again
	SurfaceSnap(ContinuousStructure* csx, const std::vector<double> lines[3], unsigned int numThreads,
				CoordinateSystem mesh=CARTESIAN, bool closedAlpha=false);

	//! Snap the conductors \a prims
	void Run(const std::vector<CSPrimitives*>& prims);

	//! the primitive is meshed here, as faces or a curve; any other by its edges
	bool IsSnapped(CSPrimitives* prim) const {return m_Snapped.count(prim)>0;}
	//! a primitive of the snapped properties is left to its edges
	bool HasEdgePrimitives() const {return m_EdgePrims;}

	//! the E edge along \a n from the node \a pos belongs to a metal face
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

protected:
	struct Prim
	{
		CSPrimitives* prim;
		CSProperties* prop;
		bool solid;         //!< else a sheet
		bool snapped;       //!< a conductor to snap, else it only matters where it wins over one
		bool curve;         //!< meshed as its centre line
	};
	struct Crossing;
	struct Winding;
	//! A line through cell centres is in a conductor \a from here \a to there; without a length it is a sheet
	struct Piece
	{
		double from, to;
		unsigned int prim;
	};
	//! the pieces of metal on the line along \a axis through the cell \a i, in order; called from several threads
	typedef std::function<void(int axis, const size_t i[3], const std::vector<Piece>& pieces)> LineFunc;

	void CollectPrimitives(const std::vector<CSPrimitives*>& prims);
	//! append the triangles that a line through the cell centres may cross
	void AddCrossable(unsigned int prim, const std::vector<double>& V, const std::vector<unsigned int>& T);
	//! (cylindrical) move the centres off coaxial surfaces; \a tol: the tolerance of the triangles
	void ShiftCentres(double tol);

	//! go along all lines through the cell centres and call \a func for those with metal
	void Scan(const LineFunc& func) const;
	//! the crossings of the triangles with the lines along \a axis in some of the planes these are in
	void FindCrossings(int axis, size_t plane0, size_t plane1, std::vector<Crossing>& cross) const;
	//! one line with its crossings in order; \a wind: what is around the first centre of a circle, \a around: to be set to
	//! that for the circles through the centres of this line
	void ScanLine(int axis, const Crossing* c, const Crossing* end, Winding wind, Winding* around, std::vector<Piece>& pieces) const;
	//! the mesh faces that a piece on a line along \a axis makes metal, [first,second) by their number on the line
	std::pair<size_t,size_t> GetFaces(int axis, const Piece& piece) const;
	//! call func(face, prim) for the metal faces on a line, with the number of the face (FaceIndex())
	template <typename Func> void ForFaces(int axis, const size_t i[3], const std::vector<Piece>& pieces, Func func) const;
	//! where the circles of a cylindrical mesh begin; they go once round from there
	double AlphaBegin() const;

	size_t FaceIndex(int axis, const size_t i[3]) const;
	//! call func(axis, face) for the faces around an E edge until it returns true; whether it did
	template <typename Func> bool AnyFace(int n, const unsigned int pos[3], Func func) const;

	// thin boxes, cylinders and wires
	//! append the centre line of a box, cylinder or wire, where it is thinner than the cells; true if it is only a line
	bool AddSegments(CSPrimitives* prim);
	//! a body around \a p is thinner than the cells there, along every axis; \a side: \a num vectors from \a p to the
	//! surface of a box or an ellipse (\a round)
	bool IsThin(const double p[3], const double side[][3], int num, bool round) const;

	ContinuousStructure* m_CSX;
	std::vector<double> m_Lines[3], m_Centres[3];
	bool m_Cyl, m_Closed, m_Axis;          //!< a cylindrical mesh, its alpha is a full turn, it begins at r=0
	unsigned int m_NumThreads;
	double m_Tol[3];                       //!< along each axis: surfaces closer than this coincide
	double m_Cell = std::numeric_limits<double>::infinity();     //!< the size of the smallest cell

	std::vector<Prim> m_Prims;             //!< by priority, the first wins
	std::vector<Segment> m_Segments;
	std::set<CSPrimitives*> m_Snapped;
	bool m_EdgePrims = false;
	std::vector<double> m_V;               //!< vertices
	std::vector<unsigned int> m_T;         //!< triangles
	std::vector<unsigned int> m_TriPrim;   //!< the primitive of a triangle
	size_t m_NumTriangles = 0;

	std::vector<std::atomic<uint64_t> > m_Faces[3];     //!< the metal faces normal to each axis, one bit each
};

#endif // SURFACE_SNAP_H
