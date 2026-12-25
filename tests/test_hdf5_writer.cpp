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

// The data_id of a HDF5 file is another one after every write, also if a dataset is written again in place

#include <iostream>
#include <set>
#include <string>
#include <cstdio>

#include "tools/hdf5_file_reader.h"
#include "tools/hdf5_file_writer.h"

int main()
{
	const char* filename = "test_hdf5_writer.h5";
	const float data[4] = {1, 2, 3, 4};
	size_t size[1] = {4};
	std::set<std::string> ids;
	bool ok = true;
	for (int file=0; file<2; ++file)
	{
		HDF5_File_Writer writer(filename);
		ok &= HDF5_File_Reader(filename).ReadDataID().empty();
		for (int n=0; n<3; ++n)
		{
			ok &= writer.WriteData("data", data, 1, size);
			ids.insert(HDF5_File_Reader(filename).ReadDataID());
		}
	}
	remove(filename);

	ok &= (ids.size()==6);
	for (const std::string &id : ids)
		ok &= (id.size()==36);
	if (!ok)
	{
		std::cerr << "FAIL: 6 writes, " << ids.size() << " different data_id:" << std::endl;
		for (const std::string &id : ids)
			std::cerr << "  \"" << id << "\"" << std::endl;
		return 1;
	}
	std::cout << "PASS" << std::endl;
	return 0;
}
