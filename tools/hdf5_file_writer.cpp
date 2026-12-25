/*
*	Copyright (C) 2011 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

using namespace std;

#include "hdf5_file_writer.h"
#include <boost/algorithm/string.hpp>
#include <boost/uuid/uuid.hpp>
#include <boost/uuid/uuid_generators.hpp>
#include <boost/uuid/uuid_io.hpp>
#include <hdf5.h>

#include <sstream>
#include <iostream>
#include <iomanip>
#include "hdf5_file_reader.h"

HDF5_File_Writer::HDF5_File_Writer(string filename)
{
	m_filename = filename;
	m_Group = "/";
	m_File = -1;
	m_KeepOpen = false;
	hid_t hdf5_file = H5Fcreate(m_filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
	if (hdf5_file<0)
	{
		cerr << "HDF5_File_Writer::HDF5_File_Writer: Error, creating the given file \"" << m_filename << "\" failed" << endl;
	}
	H5Fclose(hdf5_file);
}

HDF5_File_Writer::~HDF5_File_Writer()
{
	Close();
}

void HDF5_File_Writer::SetKeepOpen(bool val)
{
	m_KeepOpen = val;
	if (!m_KeepOpen)
		Close();
}

void HDF5_File_Writer::Close()
{
	if (m_File>=0)
		H5Fclose(m_File);
	m_File = -1;
}

hid_t HDF5_File_Writer::OpenFile()
{
	if (m_File>=0)
		return m_File;
	hid_t hdf5_file = H5Fopen( m_filename.c_str(), H5F_ACC_RDWR, H5P_DEFAULT );
	if (m_KeepOpen && (hdf5_file>=0))
		m_File = hdf5_file;
	return hdf5_file;
}

void HDF5_File_Writer::CloseFile(hid_t hdf5_file)
{
	if (hdf5_file!=m_File)
		H5Fclose(hdf5_file);
}

hid_t HDF5_File_Writer::OpenGroup(hid_t hdf5_file, string group)
{
	if (hdf5_file<0)
	{
		cerr << "HDF5_File_Writer::CreateGroup: Error, invalid file id" << endl;
		return -1;
	}

	vector<string> results;
	boost::split(results, group, boost::is_any_of("/"));

	hid_t grp=H5Gopen(hdf5_file,"/", H5P_DEFAULT);
	if (grp<0)
	{
		cerr << "HDF5_File_Writer::OpenGroup: Error, opening root group " << endl;
		return -1;
	}

	for (size_t n=0;n<results.size();++n)
	{
		hid_t old_grp = grp;
		if (!results.at(n).empty())
		{
			if (H5Lexists(grp, results.at(n).c_str(), H5P_DEFAULT))
			{
			  grp = H5Gopen(grp, results.at(n).c_str(), H5P_DEFAULT);
				H5Gclose(old_grp);
				if (grp<0)
				{
					cerr << "HDF5_File_Writer::OpenGroup: Error, failed to open existing group" << endl;
					return -1;
				}
			}
			else
			{
			  grp = H5Gcreate(grp,results.at(n).c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
				H5Gclose(old_grp);
				if (grp<0)
				{
					cerr << "HDF5_File_Writer::OpenGroup: Error, creating group \"" << group << "\" failed" << endl;
					return -1;
				}
			}
		}
	}
	return grp;
}

void HDF5_File_Writer::SetCurrentGroup(std::string group, bool createGrp)
{
	m_Group = group;
	if (createGrp==false)
		return;

	hid_t hdf5_file = OpenFile();
	if (hdf5_file<0)
	{
		cerr << "HDF5_File_Writer::SetCurrentGroup: Error, opening the given file \"" << m_filename << "\" failed" << endl;
		return;
	}
	hid_t hdf5_group = OpenGroup(hdf5_file, m_Group);
	if (hdf5_group<0)
		cerr << "HDF5_File_Writer::WriteData: Error opening group" << endl;
	H5Gclose(hdf5_group);
	CloseFile(hdf5_file);
}

bool HDF5_File_Writer::WriteRectMesh(unsigned int const* numLines, float const* const* discLines, int MeshType, double scaling, std::string s_mesh_grp)
{
	// copy the float array into a double array and write it to hdf5
	double* array[3];
	for (int n=0; n<3; ++n)
	{
		array[n] = new double[numLines[n]];
		for (unsigned int i=0; i<numLines[n]; ++i)
			array[n][i]=discLines[n][i];

	}
	bool success = WriteRectMesh(numLines,array,MeshType,scaling,s_mesh_grp);
	for (int n=0; n<3; ++n)
		delete[] array[n];
	return success;
}

bool HDF5_File_Writer::WriteRectMesh(unsigned int const* numLines, double const* const* discLines, int MeshType, double scaling, std::string s_mesh_grp)
{
	hid_t hdf5_file = OpenFile();
	if (hdf5_file<0)
	{
		cerr << "HDF5_File_Writer::WriteRectMesh: Error, opening the given file \"" << m_filename << "\" failed" << endl;
		return false;
	}

	if (H5Lexists(hdf5_file, s_mesh_grp.c_str(), H5P_DEFAULT))
	{
		cerr << "HDF5_File_Writer::WriteRectMesh: Error, group \"/Mesh\" already exists" << endl;
		CloseFile(hdf5_file);
		return false;
	}

	hid_t mesh_grp = H5Gcreate(hdf5_file, s_mesh_grp.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
	if (mesh_grp<0)
	{
		cerr << "HDF5_File_Writer::WriteRectMesh: Error, creating group \"" << s_mesh_grp << "\" failed" << endl;
		CloseFile(hdf5_file);
		return false;
	}

	// set some attributes to the opened group
	WriteAttribute(mesh_grp, "mesh_type", &MeshType, 0, H5T_NATIVE_INT);
	WriteAttribute(mesh_grp, "mesh_scaling", &scaling, 0, H5T_NATIVE_DOUBLE);

	string names[] = {"x","y","z"};
	if (MeshType==1)
	{
		names[0]="rho";
		names[1]="alpha";
	}
	else if (MeshType==2)
	{
		names[0]="r";
		names[1]="theta";
		names[2]="phi";
	}

	for (int n=0; n<3; ++n)
	{
		double* array = new double[numLines[n]];
		size_t c_size[1]={numLines[n]};
		for (unsigned int i=0; i<numLines[n]; ++i)
		{
			if ((MeshType==1) && (n==1)) //check for alpha-direction
				array[i] = discLines[n][i];
			else if ((MeshType==2) && (n>0)) //check for theta/phi-direction
				array[i] = discLines[n][i];
			else
				array[i] = discLines[n][i] * scaling;
		}
		if (!WriteData(mesh_grp, names[n], H5T_NATIVE_DOUBLE, array, 1, c_size))
		{
			cerr << "HDF5_File_Writer::WriteRectMesh: Error, writing to dataset failed" << endl;
			H5Gclose(mesh_grp);
			CloseFile(hdf5_file);
			delete[] array;
			return false;
		}
		delete[] array;
	}
	H5Gclose(mesh_grp);
	CloseFile(hdf5_file);
	return true;
}

template <typename T>
bool HDF5_File_Writer::WriteScalarField(std::string dataSetName, ArrayLib::ArrayIJK<T> &data, bool legacy_fmt)
{
	hid_t type = HDF5_File_Reader::GetH5Type<T>();
	size_t size = data.size();

	// legacy scalar field export, backwards ordering for Octave/Matlab
	if (legacy_fmt)
	{
		size_t pos = 0;
		size_t n_size[3]={data.extent(2),data.extent(1),data.extent(0)};
		bool success = false;
		if (typeid(T) == typeid(complex<float>))
		{
			float* buffer = new float[size];
			for (size_t k=0;k<data.extent(2);++k)
				for (size_t j=0;j<data.extent(1);++j)
					for (size_t i=0;i<data.extent(0);++i)
						buffer[pos++]=real(data(i,j,k));
			success = WriteData(dataSetName + "_real", H5T_NATIVE_FLOAT, buffer, 3, n_size, "ZYX");
			pos = 0;
			for (size_t k=0;k<data.extent(2);++k)
				for (size_t j=0;j<data.extent(1);++j)
					for (size_t i=0;i<data.extent(0);++i)
						buffer[pos++]=imag(data(i,j,k));
			success &= WriteData(dataSetName + "_imag", H5T_NATIVE_FLOAT, buffer, 3, n_size, "ZYX");
			delete[] buffer;
		}
		else
		{
			T* buffer = new T[size];
			for (size_t k=0;k<data.extent(2);++k)
				for (size_t j=0;j<data.extent(1);++j)
					for (size_t i=0;i<data.extent(0);++i)
						buffer[pos++]=data(i,j,k);
			success = WriteData(dataSetName, type, buffer, 3, n_size, "ZYX");
			delete[] buffer;
		}
		return success;
	}

	void* buffer = (void*)data.data();
	size_t n_size[3]={data.extent(0),data.extent(1),data.extent(2)};
	// (std::string dataSetName, hid_t mem_type, void const* field_buf, size_t dim, size_t* datasize, std::string d_order="");
	return WriteData(dataSetName, type, buffer, 3, n_size, "XYZ");


}

// Explicit template instantiation
template bool HDF5_File_Writer::WriteScalarField<float>(std::string dataSetName, ArrayLib::ArrayIJK<float> &data, bool legacy_fmt);
template bool HDF5_File_Writer::WriteScalarField<std::complex<float>>(std::string dataSetName, ArrayLib::ArrayIJK<std::complex<float>> &data, bool legacy_fmt);

template <typename T>
bool HDF5_File_Writer::WriteVectorField(std::string dataSetName, ArrayLib::ArrayNIJK<T> &data, bool legacy_fmt)
{
	size_t size = data.size();
	hid_t type = HDF5_File_Reader::GetH5Type<T>();

	// legacy vector field export, backwards ordering for Octave/Matlab
	if (legacy_fmt)
	{
		size_t pos = 0;
		size_t n_size[4]={data.extent(0),data.extent(3),data.extent(2),data.extent(1)};
		bool success = false;
		if (typeid(T) == typeid(complex<float>))
		{
			float* buffer = new float[size];
			for (size_t n=0;n<data.extent(0);++n)
				for (size_t k=0;k<data.extent(3);++k)
					for (size_t j=0;j<data.extent(2);++j)
						for (size_t i=0;i<data.extent(1);++i)
							buffer[pos++]=real(data(n,i,j,k));
			success = WriteData(dataSetName + "_real", H5T_NATIVE_FLOAT, buffer, 4, n_size, "NZYX");
			pos = 0;
			for (size_t n=0;n<data.extent(0);++n)
				for (size_t k=0;k<data.extent(3);++k)
					for (size_t j=0;j<data.extent(2);++j)
						for (size_t i=0;i<data.extent(1);++i)
							buffer[pos++]=imag(data(n,i,j,k));
			success &= WriteData(dataSetName + "_imag", H5T_NATIVE_FLOAT, buffer, 4, n_size, "NZYX");
			delete[] buffer;
		}
		else
		{
			T* buffer = new T[size];
			for (size_t n=0;n<data.extent(0);++n)
				for (size_t k=0;k<data.extent(3);++k)
					for (size_t j=0;j<data.extent(2);++j)
						for (size_t i=0;i<data.extent(1);++i)
							buffer[pos++]=data(n,i,j,k);
			success = WriteData(dataSetName, type, buffer, 4, n_size, "NZYX");
			delete[] buffer;
		}
		return success;
	}

	void* buffer = (void*)data.data();
	size_t n_size[4]={data.extent(0),data.extent(1),data.extent(2),data.extent(3)};
	return WriteData(dataSetName, type, buffer, 4, n_size, "NXYZ");
}

// Explicit template instantiation
template bool HDF5_File_Writer::WriteVectorField<float>(std::string dataSetName, ArrayLib::ArrayNIJK<float> &data, bool legacy_fmt);
template bool HDF5_File_Writer::WriteVectorField<std::complex<float>>(std::string dataSetName, ArrayLib::ArrayNIJK<std::complex<float>> &data, bool legacy_fmt);
template bool HDF5_File_Writer::WriteVectorField<std::complex<double>>(std::string dataSetName, ArrayLib::ArrayNIJK<std::complex<double>> &data, bool legacy_fmt);


bool HDF5_File_Writer::WriteData(std::string dataSetName, float const* field_buf, size_t dim, size_t* datasize, std::string d_order)
{
	return WriteData(dataSetName, H5T_NATIVE_FLOAT, field_buf,dim, datasize, d_order);
}

bool HDF5_File_Writer::WriteData(std::string dataSetName, double const* field_buf, size_t dim, size_t* datasize, std::string d_order)
{
	return WriteData(dataSetName, H5T_NATIVE_DOUBLE, field_buf,dim, datasize, d_order);
}

bool HDF5_File_Writer::WriteData(std::string dataSetName, std::complex<float> const* field_buf, size_t dim, size_t* datasize, std::string d_order)
{
	hid_t complex_id = HDF5_File_Reader::GetH5Type<std::complex<float>>();
	return WriteData(dataSetName, complex_id, field_buf,dim, datasize, d_order);
}

bool HDF5_File_Writer::WriteData(std::string dataSetName, std::complex<double> const* field_buf, size_t dim, size_t* datasize, std::string d_order)
{
	hid_t complex_id = HDF5_File_Reader::GetH5Type<std::complex<double>>();
	return WriteData(dataSetName, complex_id, field_buf,dim, datasize, d_order);
}

//! Text of a fixed length: one of a variable length takes new space in the file every time it is written
static hid_t FixedLengthText(size_t length)
{
	hid_t tid = H5Tcopy(H5T_C_S1);
	H5Tset_size(tid, max(length, size_t(1)));
	H5Tset_strpad(tid, H5T_STR_NULLPAD);
	return tid;
}

bool HDF5_File_Writer::WriteDataID(hid_t hdf5_file)
{
	const string id = boost::uuids::to_string(boost::uuids::random_generator()());
	hid_t tid = FixedLengthText(id.size());
	bool ok = WriteAttribute(hdf5_file, "data_id", id.c_str(), 0, tid);
	H5Tclose(tid);
	return ok;
}

bool HDF5_File_Writer::WriteData(std::string dataSetName,  hid_t mem_type, void const* field_buf, size_t dim, size_t* datasize, std::string d_order)
{
	hid_t hdf5_file = OpenFile();
	if (hdf5_file<0)
	{
		cerr << "HDF5_File_Writer::WriteData: Error, opening the given file \"" << m_filename << "\" failed" << endl;
		return false;
	}

	hid_t group = OpenGroup(hdf5_file,m_Group);
	if (group<0)
	{
		cerr << "HDF5_File_Writer::WriteData: Error opening group" << endl;
		CloseFile(hdf5_file);
		return false;
	}

	// before the data: new data must never have the old ID, also if the write fails
	bool ok = WriteDataID(hdf5_file);
	ok &= WriteData(group, dataSetName, mem_type, field_buf, dim, datasize, d_order);

	H5Gclose(group);
	CloseFile(hdf5_file);
	return ok;
}

bool HDF5_File_Writer::WriteData(hid_t group, std::string dataSetName, hid_t mem_type, void const* field_buf, size_t dim, size_t* datasize, std::string d_order)
{
	hsize_t* dims = new hsize_t[dim];
	for (size_t n=0;n<dim;++n)
		dims[n]=datasize[n];
	hid_t space = H5Screate_simple(dim, dims, NULL);
	hid_t dataset = -1;
	if (H5Lexists(group, dataSetName.c_str(), H5P_DEFAULT)>0)
	{
		// written before, e.g. a frequency domain dump during the run (openEMS::RequestFDDump())
		dataset = H5Dopen(group, dataSetName.c_str(), H5P_DEFAULT);
		hid_t old_space = H5Dget_space(dataset);
		hid_t old_type = H5Dget_type(dataset);
		const bool same = (H5Sextent_equal(old_space, space)>0) && (H5Tequal(old_type, mem_type)>0);
		H5Tclose(old_type);
		H5Sclose(old_space);
		if (!same)
		{
			H5Dclose(dataset);
			H5Ldelete(group, dataSetName.c_str(), H5P_DEFAULT);
			dataset = -1;
		}
	}
	const bool created = (dataset<0);
	if (created)
		dataset = H5Dcreate(group, dataSetName.c_str(), mem_type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
	if (H5Dwrite(dataset, mem_type, space, H5P_DEFAULT, H5P_DEFAULT, field_buf))
	{
		cerr << "HDF5_File_Writer::WriteData: Error, writing to dataset failed" << endl;
		H5Dclose(dataset);
		H5Sclose(space);
		delete[] dims;
		return false;
	}

	// once: a string attribute written again takes new space in the file
	if (created && !d_order.empty())
	{
		hid_t tid = H5Tcopy(H5T_C_S1);
		H5Tset_size(tid, H5T_VARIABLE);
		H5Tset_cset(tid, H5T_CSET_UTF8);
		const char *s_ptr = d_order.c_str();
		WriteAttribute(dataset, "d_order", &s_ptr, 0, tid);
		H5Tclose(tid);
	}

	H5Dclose(dataset);
	H5Sclose(space);
	delete[] dims; dims=NULL;
	return true;
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, void const* value, hsize_t size, hid_t mem_type)
{
	hid_t hdf5_file = OpenFile();
	if (hdf5_file<0)
	{
		cerr << "HDF5_File_Writer::WriteAttribute: Error, opening the given file \"" << m_filename << "\" failed" << endl;
		return false;
	}

	if (H5Lexists(hdf5_file, locName.c_str(), H5P_DEFAULT)<0)
	{
		cerr << "HDF5_File_Writer::WriteAttribute: Error, failed to find location: \"" << locName << "\"" << endl;
		CloseFile(hdf5_file);
		return false;
	}
	hid_t loc = H5Oopen(hdf5_file, locName.c_str(), H5P_DEFAULT);
	if (loc<0)
	{
		cerr << "HDF5_File_Writer::WriteAttribute: Error, failed to open location: \"" << locName << "\": \"" << attr_name << "\"" << endl;
		CloseFile(hdf5_file);
		return false;
	}
	bool ok = WriteAttribute(loc, attr_name, value, size, mem_type);
	H5Oclose(loc);
	CloseFile(hdf5_file);
	return ok;
}

bool HDF5_File_Writer::WriteAttribute(hid_t loc, std::string attr_name, void const* value, hsize_t size, hid_t mem_type)
{
	hid_t dataspace_id;
	if (size>0)
		dataspace_id = H5Screate_simple(1, &size, NULL);
	else  // size == 0 means scalar value
		dataspace_id = H5Screate(H5S_SCALAR);

	if (H5Aexists(loc, attr_name.c_str())>0)
		H5Adelete(loc, attr_name.c_str());

	/* Create a dataset attribute. */
	hid_t attribute_id = H5Acreate(loc, attr_name.c_str(), mem_type, dataspace_id, H5P_DEFAULT, H5P_DEFAULT);
	if (attribute_id<0)
	{
		cerr << "HDF5_File_Writer::WriteAttribute: Error, failed to create the attribute: \"" << attr_name << "\"" << endl;
		H5Sclose(dataspace_id);
		return false;
	}

	/* Write the attribute data. */
	if (H5Awrite(attribute_id, mem_type, value)<0)
	{
		cerr << "HDF5_File_Writer::WriteAttribute: Error, failed to write the attribute: \"" << attr_name << "\"" << endl;
		H5Aclose(attribute_id);
		H5Sclose(dataspace_id);
		return false;
	}
	H5Aclose(attribute_id);
	H5Sclose(dataspace_id);
	return true;
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, float const* value, hsize_t size)
{
	return WriteAttribute(locName,attr_name, value, size, H5T_NATIVE_FLOAT);
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, double const* value, hsize_t size)
{
	return WriteAttribute(locName,attr_name, value, size, H5T_NATIVE_DOUBLE);
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, vector<float> values)
{
	float* val = new float[values.size()];
	for (size_t n=0;n<values.size();++n)
		val[n]=values.at(n);
	bool ok = HDF5_File_Writer::WriteAttribute(locName, attr_name,val,values.size(),H5T_NATIVE_FLOAT);
	delete[] val; val=NULL;
	return ok;
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, vector<double> values)
{
	double* val = new double[values.size()];
	for (size_t n=0;n<values.size();++n)
		val[n]=values.at(n);
	bool ok =  HDF5_File_Writer::WriteAttribute(locName, attr_name, val, values.size(), H5T_NATIVE_DOUBLE);
	delete[] val; val=NULL;
	return ok;
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, vector<int> values)
{
	int* val = new int[values.size()];
	for (size_t n=0;n<values.size();++n)
		val[n]=values.at(n);
	bool ok =  HDF5_File_Writer::WriteAttribute(locName, attr_name, val, values.size(), H5T_NATIVE_INT);
	delete[] val; val=NULL;
	return ok;
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, vector<unsigned int> values)
{
	unsigned int* val = new unsigned int[values.size()];
	for (size_t n=0;n<values.size();++n)
		val[n]=values.at(n);
	bool ok =  HDF5_File_Writer::WriteAttribute(locName, attr_name, val, values.size(), H5T_NATIVE_UINT);
	delete[] val; val=NULL;
	return ok;
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, vector<string> values)
{
	size_t length = 1;
	for (const string &value : values)
		length = max(length, value.size());
	string buffer;
	for (string value : values)
	{
		value.resize(length, '\0');
		buffer += value;
	}
	hid_t tid = FixedLengthText(length);
	bool ok = HDF5_File_Writer::WriteAttribute(locName, attr_name, buffer.data(), values.size(), tid);
	H5Tclose(tid);
	return ok;
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, float value)
{
	return HDF5_File_Writer::WriteAttribute(locName, attr_name, &value, 0, H5T_NATIVE_FLOAT);
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, double value)
{
	return HDF5_File_Writer::WriteAttribute(locName, attr_name, &value, 0, H5T_NATIVE_DOUBLE);
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, int value)
{
	return HDF5_File_Writer::WriteAttribute(locName, attr_name, &value, 0, H5T_NATIVE_INT);
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, unsigned int value)
{
	return HDF5_File_Writer::WriteAttribute(locName, attr_name, &value, 0, H5T_NATIVE_UINT);
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, size_t value)
{
	return HDF5_File_Writer::WriteAttribute(locName, attr_name, &value, 0, H5T_NATIVE_HSIZE);
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, std::string value)
{
	hid_t tid = H5Tcopy(H5T_C_S1);
    H5Tset_size(tid, H5T_VARIABLE);
    H5Tset_cset(tid, H5T_CSET_UTF8);
	const char *s_ptr = value.c_str();
	bool ok = HDF5_File_Writer::WriteAttribute(locName, attr_name, &s_ptr, 0, tid);
	H5Tclose(tid);
	return ok;
}

bool HDF5_File_Writer::WriteAttribute(std::string locName, std::string attr_name, bool value)
{
	return HDF5_File_Writer::WriteAttribute(locName, attr_name, &value, 0, H5T_NATIVE_HBOOL);
}
