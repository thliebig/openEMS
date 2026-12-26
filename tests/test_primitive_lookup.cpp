/*
*	Copyright (C) 2026 Kevin Juszczyk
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

/*
  Test for PrimitiveLookup (FDTD/operator.h): at each node it finds the primitives that a search among all
  of them finds, the highest priority first, and it tests far fewer of them.

  Build with -DOPENEMS_BUILD_TESTS=ON and run it through ctest. Exits non-zero and prints
  "FAIL: ..." per failed check.
*/

#include "FDTD/operator.h"

#include "ContinuousStructure.h"
#include "CSPrimBox.h"
#include "CSPropMaterial.h"
#include "CSPropMetal.h"

#include <algorithm>
#include <iostream>
#include <memory>
#include <random>

static size_t tested = 0;   // boxes compared with the surroundings of a node, a column or an x line

struct CountingBox : public CSPrimBox
{
	using CSPrimBox::CSPrimBox;
	virtual int IsInsideBox(const double* box) {++tested; return CSPrimBox::IsInsideBox(box);}
};

static bool HigherPriority(CSPrimitives* a, CSPrimitives* b)
{
	return a->GetPriority()>b->GetPriority();
}

int main()
{
	ContinuousStructure csx;
	const int lines[3] = {9, 8, 10};
	for (int n=0; n<3; ++n)
		for (int i=0; i<lines[n]; ++i)
			csx.GetGrid()->AddDiscLine(n, i);
	csx.GetGrid()->SetDeltaUnit(1);
	CSProperties* props[2] = {new CSPropMaterial(csx.GetParameterSet()), new CSPropMetal(csx.GetParameterSet())};
	std::mt19937 rng(1);
	std::uniform_real_distribution<double> center(-1, 10), size(0, 2);
	for (CSProperties* prop : props)
	{
		csx.AddProperty(prop);
		for (int i=0; i<60; ++i)
		{
			CSPrimBox* box = new CountingBox(csx.GetParameterSet(), prop);
			for (int n=0; n<3; ++n)
			{
				const double c = center(rng), s = size(rng);
				box->SetCoord(2*n, c-s/2);
				box->SetCoord(2*n+1, c+s/2);
			}
			box->SetPriority(i%5);
		}
	}
	csx.Update();
	std::unique_ptr<Operator> op(Operator::New(1));
	op->SetGeometryCSX(&csx);

	int failures = 0;
	const int all = CSProperties::MATERIAL | CSProperties::METAL;
	// the whole mesh, and a part with one line in y as an UPML can have
	for (int type : {(int)CSProperties::MATERIAL, all})
		for (int firstY : {0, lines[1]-1})
		{
			PrimitiveLookup lookup(op.get(), type);
			size_t wrong = 0, found = 0, tests = 0, expected = 0;
			unsigned int pos[3];
			for (pos[0]=0; pos[0]<(unsigned)lines[0]; ++pos[0])
			{
				const CSProperties::PropertyType t = (CSProperties::PropertyType)type;
				expected += csx.GetQtyPrimitives(t);
				const size_t inLine = op->GetPrimitivesBoundBox(pos[0], -1, -1, t).size();
				for (pos[1]=firstY; pos[1]<(unsigned)lines[1]; ++pos[1])
				{
					expected += inLine;
					const size_t inColumn = op->GetPrimitivesBoundBox(pos[0], pos[1], -1, t).size();
					for (pos[2]=0; pos[2]<(unsigned)lines[2]; ++pos[2])
					{
						expected += inColumn;
						const std::vector<CSPrimitives*> prims = op->GetPrimitivesBoundBox(pos[0], pos[1], pos[2], t);
						found += prims.size();
						tested = 0;
						wrong += (lookup.Near(pos)!=prims);
						wrong += !std::is_sorted(prims.begin(), prims.end(), HigherPriority);
						tests += tested;
					}
				}
			}
			if ((wrong>0) || (found==0) || (tests>expected))
			{
				std::cerr << "FAIL: type " << type << " from y line " << firstY << ": " << wrong << " wrong nodes, "
				          << found << " found, " << tests << " tests instead of " << expected << std::endl;
				++failures;
			}
		}
	return failures;
}
