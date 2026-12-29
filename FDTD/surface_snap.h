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
	both sides of it, so it stays on the face of a substrate. Of several sheets in one place the one with the highest
	priority gets the mesh face, also if only one below it is snapped: so metal is not cut by a sheet that is too small to
	have mesh edges itself. The same goes for the edges of a thin strip that a sheet covers (GetOwner()).
	Two limits: a film has to be longer than a cell along the current, 1.4 cells at 45 degrees, or the metal at its ends
	may meet around it; and two sheets on the same curve in a Cartesian mesh are only in one place if they are equally wide.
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

	//! Snap the conductors \a prims. \a surfaces: also find where they are open, for GetSurfaces().
	//! \a others: snapped conductors that are meshed elsewhere, only a sheet on them counts here
	void Run(const std::vector<CSPrimitives*>& prims, bool surfaces=false,
			 const std::vector<CSPrimitives*>& others={});

	//! the primitive is meshed here, as faces or a curve; any other by its edges
	bool IsSnapped(CSPrimitives* prim) const {return m_Snapped.count(prim)>0;}
	//! a primitive of the snapped properties is left to its edges
	bool HasEdgePrimitives() const {return m_EdgePrims;}

	//! the E edge along \a n from the node \a pos belongs to a metal face
	bool IsConductorEdge(int n, const unsigned int pos[3]) const;

	//! A piece of the open surface of a conductor
	struct Surface
	{
		CSPrimitives* prim;
		double thickness;   //!< of the metal behind it; 0 for a sheet
		bool thin;          //!< the metal does not fill a cell: its other side is open too, on the same mesh face
		double width;       //!< of the piece, across the edge
		double steps;       //!< the area of the mesh faces over that of the real surface: more than 1 where it is tilted
	};
	//! The surfaces that an E edge carries the current of; none for an edge inside of the metal (IsConductorEdge())
	/*!
	  A mesh face is open towards a cell if the centre of the cell is in no metal. The outermost conductor there makes
	  the surface. Half of the face belongs to the edge.
	  */
	std::vector<Surface> GetSurfaces(int n, const unsigned int pos[3]) const;
	//! the mesh face normal to \a axis at the node \a pos is metal with metal on both sides
	bool IsInside(int axis, const unsigned int pos[3]) const;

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
		bool arc = false;   //!< it stands for an arc around the z axis
		std::vector<CSPrimitives*> sheets;  //!< of a strip: the conducting sheets that may cover it, by priority
	};
	const std::vector<Segment>& GetSegments() const {return m_Segments;}
	CSPrimitives* GetPrimitive(const Segment& seg) const {return m_Prims[seg.prim].prim;}
	//! the surface around a segment, for the edges along its centre line; \a owner: see GetOwner()
	Surface GetSurface(const Segment& seg, CSPrimitives* owner) const;
	//! Whose edge it is where the segment is closest to \a pos: that of the segment, or of a sheet that covers it.
	//! NULL if another solid wins over all of its cross-section
	CSPrimitives* GetOwner(const Segment& seg, const double pos[3]) const;

protected:
	struct Prim
	{
		CSPrimitives* prim;
		CSProperties* prop;
		bool solid;         //!< else a sheet
		bool snapped;       //!< a conductor to snap, else it only matters where it wins over one
		bool curve;         //!< meshed as its centre line
		bool metal;         //!< any conductor, snapped or not
		bool layer;         //!< a conducting sheet, snapped or not: it replaces sheets, and is a surface on conductors
		bool isOther;       //!< snapped, but meshed elsewhere
	};
	struct Crossing;
	struct Winding;
	//! The tilt of a surface where a line crosses it
	struct Tilt
	{
		float cosine;       //!< between its normal and the line
		float steps;        //!< the area of its mesh faces over its own: the sum of the cosines with all three axes
	};
	//! \a N: the normal, \a round: of a surface round the z axis, \a alpha: of the crossing (cylindrical)
	Tilt GetTilt(int axis, const double N[3], bool round, double alpha) const;
	//! the triangle has an edge around the z axis, it stands for a piece of a round surface (cylindrical)
	bool IsRound(const double P[3][3]) const;
	//! A line through cell centres is in a conductor \a from here \a to there; without a length it is a sheet
	struct Piece
	{
		double from, to;
		unsigned int prim;
		bool snapped;       //!< it makes mesh faces
		Tilt tilt[2];       //!< of its surface at both ends
	};
	//! the pieces of metal on the line along \a axis through the cell \a i, in order; called from several threads
	typedef std::function<void(int axis, const size_t i[3], const std::vector<Piece>& pieces)> LineFunc;

	void CollectPrimitives(const std::vector<CSPrimitives*>& prims,
						   const std::vector<CSPrimitives*>& others);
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

	//! A metal face that is open on one side or both: the primitive there (or NO_PRIM), the thickness of the metal along
	//! the line and the tilt of the surface
	struct OpenFace
	{
		size_t face;
		unsigned int prim[2];
		Tilt tilt[2];
		double thickness;
	};
	//! append the open faces on a line along \a axis through the cell \a i
	void AddOpenFaces(int axis, const size_t i[3], const std::vector<Piece>& pieces, std::vector<OpenFace>& open) const;
	const OpenFace* FindOpenFace(int axis, size_t face) const;
	bool IsMetalFace(int axis, size_t face) const {return ((m_Faces[axis][face>>6].load(std::memory_order_relaxed)>>(face&63)) & 1)>0;}

	size_t FaceIndex(int axis, const size_t i[3]) const;
	//! call func(axis, face, along, cell) for the faces around an E edge until it returns true; whether it did. The face
	//! is normal to axis, across the edge it reaches over the cell number \a cell along the axis \a along
	template <typename Func> bool AnyFace(int n, const unsigned int pos[3], Func func) const;

	// thin boxes, cylinders and wires
	//! append the centre line of a box, cylinder or wire, where it is thinner than the cells; true if it is only a line.
	//! \a sheets: the conducting ones that win over it, by priority
	bool AddSegments(CSPrimitives* prim, const std::vector<CSPrimitives*>& sheets);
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
	bool m_WantSurfaces = false;
	std::vector<OpenFace> m_Open[3];       //!< the open ones of them, by their number
};

#endif // SURFACE_SNAP_H
