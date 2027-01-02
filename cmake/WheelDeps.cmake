# The self-contained Python package (OPENEMS_WHEEL), part 1, before the
# dependencies are looked for: libCSXCAD, fparser and TinyXML are those of the
# installed CSXCAD wheel, which is a prefix of its own (CSXCAD/lib, include).

if(CMAKE_VERSION VERSION_LESS 3.18)
  message(FATAL_ERROR "OPENEMS_WHEEL needs CMake 3.18 or newer")
endif()
if(WIN32)
  message(FATAL_ERROR "OPENEMS_WHEEL: Windows is not supported yet")
endif()

find_package(Python COMPONENTS Interpreter Development.Module REQUIRED)
execute_process(
  COMMAND ${Python_EXECUTABLE} -c
    "import importlib.util, os; print(os.path.dirname(importlib.util.find_spec('CSXCAD').origin))"
  OUTPUT_VARIABLE OPENEMS_CSXCAD_DIR OUTPUT_STRIP_TRAILING_WHITESPACE
  RESULT_VARIABLE _result)
if(NOT _result EQUAL 0 OR NOT IS_DIRECTORY "${OPENEMS_CSXCAD_DIR}/lib")
  message(FATAL_ERROR "OPENEMS_WHEEL needs the CSXCAD wheel (with CSXCAD/lib) installed for ${Python_EXECUTABLE}")
endif()
message(STATUS "CSXCAD wheel: ${OPENEMS_CSXCAD_DIR}")

set(CSXCAD_ROOT_DIR ${OPENEMS_CSXCAD_DIR})
set(FPARSER_ROOT_DIR ${OPENEMS_CSXCAD_DIR})
set(TinyXML_INCLUDE_DIR ${OPENEMS_CSXCAD_DIR}/include CACHE PATH "" FORCE)
# FORCE: a build directory may be used again with CSXCAD installed somewhere else
foreach(_lib CSXCAD:CSXCAD_LIBRARIES csxcad_fparser:fparser_LIBRARIES csxcad_tinyxml:TinyXML_LIBRARY)
  string(REPLACE ":" ";" _lib ${_lib})
  list(GET _lib 0 _name)
  list(GET _lib 1 _var)
  unset(${_var} CACHE)
  find_library(${_var} NAMES ${_name} PATHS ${OPENEMS_CSXCAD_DIR}/lib NO_DEFAULT_PATH)
  if(NOT ${_var})
    message(FATAL_ERROR "no lib${_name} in ${OPENEMS_CSXCAD_DIR}/lib")
  endif()
endforeach()

# the RPATHs are set per target in Wheel.cmake, relative to the package
set(ENABLE_RPATH OFF CACHE BOOL "" FORCE)
# what is linked in statically (HDF5, zlib, Boost) stays private: h5py brings
# its own HDF5, and no library of ours may take HDF5 functions from another one
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  string(APPEND CMAKE_SHARED_LINKER_FLAGS " -Wl,--exclude-libs,ALL")
  string(APPEND CMAKE_MODULE_LINKER_FLAGS " -Wl,--exclude-libs,ALL")
elseif(APPLE)
  string(APPEND CMAKE_SHARED_LINKER_FLAGS " -Wl,-unexported_symbol,_H5*")
  string(APPEND CMAKE_MODULE_LINKER_FLAGS " -Wl,-unexported_symbol,_H5*")
endif()
