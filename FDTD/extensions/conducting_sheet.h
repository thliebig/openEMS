/*
*	Copyright (C) 2026 Roel Budé (roel.bude@proton.me)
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

#ifndef OPENEMS_CONDUCTING_SHEET_H
#define OPENEMS_CONDUCTING_SHEET_H

#include "ContinuousStructure.h"
#include "CSPropConductingSheet.h"
#include "CSPrimitives.h"

#include <map>

// Classify before the build threads start. Geometry lookups can refresh
// bounding boxes and rewrite primitive dimensions.
struct ConductingSheetModels
{
	enum class Model { Sheet, Body, PEC };

	explicit ConductingSheetModels(ContinuousStructure* csx)
	{
		for (CSProperties* prop : csx->GetPropertyByType(CSProperties::CONDUCTINGSHEET))
		{
			auto* sheet = dynamic_cast<CSPropConductingSheet*>(prop);
			if (!sheet)
				continue;
			for (size_t i=0; i<sheet->GetQtyPrimitives(); ++i)
			{
				CSPrimitives* prim = sheet->GetPrimitive(i);
				const Model model = Classify(prim->GetDimension());
				byPrimitive.emplace(prim, model);
				if (model==Model::Body)
					hasSurface = true;
				else
					hasSheetOrPEC = true;
			}
		}
	}

	static Model Classify(int dimension)
	{
		if (dimension==2)
			return Model::Sheet;
		return dimension==3 ? Model::Body : Model::PEC;
	}

	std::map<CSPrimitives*, Model> byPrimitive;
	bool hasSurface = false;
	bool hasSheetOrPEC = false;
};

#endif
