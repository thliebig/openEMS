/*
*	Copyright (C) 2010 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#ifndef OPERATOR_CYLINDER_H
#define OPERATOR_CYLINDER_H

#define OPERATOR_CYLINDER_CLOSED_ALPHA_THRESHOLD 1e-6

#include "operator.h"


class Operator_Ext_Cylinder;

//! This class creates an operator for a cylindrical FDTD.
/*!
This class creates an operator for a cylindrical FDTD. No special engine is necessary,
all special cases e.g. a closed alpha mesh or an included r=0 case is treated by an operator/engine extension \sa operator_ext_cylinder.
*/
class Operator_Cylinder : public Operator
{
	friend class Operator_CylinderMultiGrid;
	friend class Operator_Ext_Cylinder;
	friend class Operator_Ext_LorentzMaterial;
	friend class Operator_Ext_DebyeMaterial;
public:
	static Operator_Cylinder* New(unsigned int numThreads = 0);
	virtual ~Operator_Cylinder();

	virtual void ApplyElectricBC(bool* dirs) override;
	virtual void ApplyMagneticBC(bool* dirs) override;

	virtual unsigned int GetNumberOfLines(int ny, bool full=false) const override;

	//! The first and the last alpha line of a closed mesh are the same line
	virtual bool GetClosedMeshLines(int ny, unsigned int &first, unsigned int &last) const override;

	//! Get the name for the given direction: 0 -> rho, 1 -> alpha, 2 -> z
	virtual std::string GetDirName(int ny) const override;

	//! Get the coordinates for a given node index and component, according to the cylindrical yee-algorithm. Returns true if inside the FDTD domain.
	virtual bool GetYeeCoords(int ny, unsigned int pos[3], double* coords, bool dualMesh) const override;

	//! Get the mesh delta; the dual mesh of a closed alpha axis wraps
	virtual double GetDiscDelta(int n, unsigned int pos, bool dualMesh=false) const override;

	//! Get the node width for a given direction \a n and a given mesh position \a pos
	virtual double GetNodeWidth(int ny, const unsigned int pos[3], bool dualMesh = false) const override;
	//! Get the node width for a given direction \a n and a given mesh position \a pos
	virtual double GetNodeWidth(int ny, const int pos[3], bool dualMesh = false) const override;

	//! Get the node area for a given direction \a n and a given mesh position \a pos
	virtual double GetNodeArea(int n, const unsigned int* pos, bool dualMesh=false) const override;
	//! Get the node area for a given direction \a n and a given mesh position \a pos
	virtual double GetNodeArea(int ny, const int pos[3], bool dualMesh = false) const override;

	//! Get the length of an FDTD edge, including radius corrected alpha-mesh width.
	virtual double GetEdgeLength(int ny, const unsigned int pos[3], bool dualMesh = false) const override;

	//! The smallest mesh step, in alpha at the smallest radius above zero (in drawing units)
	virtual double GetMinMeshStep() const override;

	//! Get the volume of an FDTD cell
	virtual double GetCellVolume(const unsigned int pos[3], bool dualMesh = false) const override;

	//! Get the area around an edge for a given direction \a n and a given mesh position \a pos
	/*!
		This will return the area around an edge with a given direction, measured at the middle of the edge.
		In a cartesian mesh this is equal to the NodeArea, may be different in other coordinate systems.
	*/
	virtual double GetEdgeArea(int ny, const unsigned int pos[3], bool dualMesh = false) const override;
	virtual bool TableGeometry() const override {return false;}
	virtual void GetECGeometry(int n, bool dual, const unsigned int pos[3], double& area, double& delta) const override;

	virtual double FitToAlphaRange(double a_coord, bool fullMesh=false) const;

	//! Map a negative or out of range index in alpha direction back into the closed alpha mesh
	virtual int MapAlphaIndex2Range(int pos) const;

	virtual bool GetCellCenterMaterialAvgCoord(const int pos[3], double coord[3]) const override;

	virtual unsigned int SnapToMeshLine(int ny, double coord, bool &inside, bool dualMesh=false, bool fullMesh=false) const override;

	//! Snap a given box to the FDTD mesh
	virtual int SnapBox2Mesh(const double* start, const double* stop, unsigned int* uiStart, unsigned int* uiStop, bool dualMesh=false, bool fullMesh=false, int SnapMethod=0, bool* bStartIn=NULL, bool* bStopIn=NULL) const override;
	virtual int SnapLumpedBox(const double* start, const double* stop, int ny, unsigned int* uiStart, unsigned int* uiStop) const override;
	virtual bool SnapClosedRange(int ny, double start, double stop, unsigned int &uiStart, unsigned int &uiStop) const override;

	bool GetClosedAlpha() const {return CC_closedAlpha;}
	bool GetR0Included() const {return CC_R0_included;}

	virtual void AddExtension(Operator_Extension* op_ext) override;

protected:
	Operator_Cylinder();
	virtual void Init() override;

	virtual void SetupCSXGrid(CSRectGrid* grid) override;

	//! The edges along a straight line, one path from node to node, also over the seam of a closed mesh and through r=0
	/*!
	  On a closed mesh an edge that begins on the first alpha line is in the path twice, on the last line too: these are
	  the same edge. The engine takes the voltage of an r or z edge from the last line and its currents from the first;
	  field dumps, and probes in a multi-grid, take that of an alpha edge from the last.
	  */
	virtual Grid_Path FindPath(double start[], double stop[]) override;
	//! The first r lines, up to this many, have only every second alpha line: those of a sub-grid
	virtual unsigned int GetCoarseLines() const {return 0;}

	virtual bool CalcPEC() override;
	virtual void SetPEC(int n, const unsigned int pos[3]) override;
	std::vector<char> m_AxisPEC;     //!< by z line: metal on the axis r=0, for Operator_Ext_Cylinder

	virtual double GetRawDiscDelta(int ny, const int pos) const override;

	//! \a coords with alpha moved into the mesh by 2 pi in a closed alpha mesh, for the material lookups
	void WrapAlpha(const double coords[3], double wrapped[3]) const;
	virtual double GetMaterial(int ny, const double coords[3], int MatType, const std::vector<CSPrimitives*>& vPrims, bool markAsUsed=true) const override;
	virtual void GetMaterials(int ny, const double coords[3], int type1, int type2, double& val1, double& val2, const std::vector<CSPrimitives*>& vPrims, bool markAsUsed=true) const override;

	virtual int CalcECOperator( DebugFlags debugFlags = None ) override;
	virtual double CalcTimestep() override;
	bool CC_closedAlpha;
	bool CC_R0_included;

	Operator_Ext_Cylinder* m_Cyl_Ext;
};

#endif // OPERATOR_CYLINDER_H
