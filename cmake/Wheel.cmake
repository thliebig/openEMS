# The self-contained Python package (OPENEMS_WHEEL), part 2: the Cython modules
# and everything that goes into the wheel, as install rules of the component
# openEMS_wheel, the only one scikit-build-core installs (pyproject.toml).
#
#   openEMS/             the Python package and its extension modules
#   openEMS/lib/         libopenEMS, libnf2ff
#   openEMS/lib/openEMS/plugins/   the GPU plugins, where libopenEMS looks for them
#   openEMS/bin/         the openEMS, nf2ff and sar_calc programs

if(APPLE)
  set(_origin "@loader_path")
else()
  set(_origin "\$ORIGIN")
endif()
set(_csxcad "../CSXCAD/lib") # from the package directory
set(_python ${CMAKE_CURRENT_SOURCE_DIR}/python)
# libopenEMS and libCSXCAD are loaded when a plugin is; the RPATH finds the HIP
# runtime of the package openEMS-rocm-runtime, and serves ldd and the repair tools
set(_plugin_rpath
  "${_origin}/../..;${_origin}/../../../../openEMS_rocm/lib;${_origin}/../../../${_csxcad}")

# no versions in the file names: a wheel has no symbolic links, each would be a
# copy. Also in the build of the plugin only, which links libopenEMS by its name.
foreach(_target openEMS nf2ff)
  set_property(TARGET ${_target} PROPERTY VERSION)
  set_property(TARGET ${_target} PROPERTY SOVERSION)
endforeach()

# The build of the AMD plugin only, within a wheel build (below): the library is
# taken from the build tree
if(OPENEMS_WHEEL_PLUGIN_ONLY)
  set_target_properties(${HIP_TARGET} PROPERTIES
    INSTALL_RPATH "${_plugin_rpath}" BUILD_WITH_INSTALL_RPATH ON)
  return()
endif()

foreach(_target openEMS nf2ff)
  set_target_properties(${_target} PROPERTIES
    INSTALL_RPATH "${_origin};${_origin}/../${_csxcad}")
  if(APPLE)
    set_target_properties(${_target} PROPERTIES INSTALL_NAME_DIR "@rpath")
  endif()
  install(TARGETS ${_target} LIBRARY DESTINATION openEMS/lib COMPONENT openEMS_wheel)
endforeach()

foreach(_target openEMS_bin nf2ff_bin sar_bin)
  set_target_properties(${_target} PROPERTIES
    INSTALL_RPATH "${_origin}/../lib;${_origin}/../${_csxcad}")
  install(TARGETS ${_target} RUNTIME DESTINATION openEMS/bin COMPONENT openEMS_wheel)
endforeach()

if(TARGET openEMS_gpu_hip_amd OR TARGET openEMS_gpu_hip_nvidia)
  set_target_properties(${HIP_TARGET} PROPERTIES INSTALL_RPATH "${_plugin_rpath}")
  install(TARGETS ${HIP_TARGET} LIBRARY DESTINATION openEMS/lib/openEMS/plugins
          COMPONENT openEMS_wheel)
endif()

# the headers the .pyx files include as "openEMS/<header>", as from an installed openEMS
file(COPY openems.h openems_global.h nf2ff/nf2ff.h tools/sar_calculation.h
          tools/hdf5_file_reader.h tools/hdf5_file_writer.h tools/vtk_file_writer.h
     DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/include/openEMS)
file(COPY tools/arraylib DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/include/openEMS
     FILES_MATCHING PATTERN "*.h")

get_filename_component(_site_packages ${OPENEMS_CSXCAD_DIR} DIRECTORY)
file(GLOB _pyx CONFIGURE_DEPENDS ${_python}/openEMS/*.pyx)
file(GLOB _pxd CONFIGURE_DEPENDS ${_python}/openEMS/*.pxd)
foreach(_src ${_pyx})
  get_filename_component(_name ${_src} NAME_WE)
  set(_cpp ${CMAKE_CURRENT_BINARY_DIR}/cython/${_name}.cpp)
  add_custom_command(OUTPUT ${_cpp}
    COMMAND ${Python_EXECUTABLE} -m cython --cplus
            -I ${_python} -I ${_site_packages} --module-name openEMS.${_name}
            -o ${_cpp} ${_src}
    DEPENDS ${_src} ${_pxd}
    COMMENT "Cythonizing openEMS/${_name}.pyx"
    VERBATIM)
  # the module openEMS.openEMS would clash with the library target openEMS
  Python_add_library(pymod_${_name} MODULE WITH_SOABI ${_cpp})
  set_target_properties(pymod_${_name} PROPERTIES
    OUTPUT_NAME ${_name} CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
    INSTALL_RPATH "${_origin}/lib;${_origin}/${_csxcad}")
  target_include_directories(pymod_${_name} PRIVATE
    ${CMAKE_CURRENT_BINARY_DIR}/include ${OPENEMS_CSXCAD_DIR}/include)
  target_link_libraries(pymod_${_name} PRIVATE openEMS nf2ff ${CSXCAD_LIBRARIES})
  install(TARGETS pymod_${_name} LIBRARY DESTINATION openEMS COMPONENT openEMS_wheel)
endforeach()

# the sources, stubs and the .pxd files for those who cimport openEMS
install(DIRECTORY ${_python}/openEMS/ DESTINATION openEMS COMPONENT openEMS_wheel
        FILES_MATCHING
        PATTERN "*.py" PATTERN "*.pyi" PATTERN "*.pxd" PATTERN "py.typed"
        PATTERN "__pycache__" EXCLUDE PATTERN "resources" EXCLUDE
        # written by setup.py in the usual build
        PATTERN "__fallback_version__.py" EXCLUDE)
install(DIRECTORY resources/ DESTINATION openEMS/resources COMPONENT openEMS_wheel)

# AMD GPUs: the plugin is the one of this build, or, where that one is for NVIDIA
# (HIP as CUDA) or has none, that of a second build with ROCm's clang. The HIP
# runtime comes with the package openEMS-rocm-runtime (rocm-runtime/), which the
# wheel then requires (python/bootstrap/wheel_dependencies.py): it reads the same
# environment variable.
set(OPENEMS_WHEEL_ROCM_ROOT "$ENV{OPENEMS_WHEEL_ROCM_ROOT}" CACHE PATH
  "ROCm the AMD GPU plugin of the wheel is built with; empty: no second build")
if(NOT OPENEMS_WHEEL_ROCM_ROOT)
  return()
endif()
set(_rocm ${OPENEMS_WHEEL_ROCM_ROOT})

if(NOT TARGET openEMS_gpu_hip_amd)
  include(ExternalProject)
  set(_clang ${_rocm}/lib/llvm/bin/clang++)
  set(_args
    -DOPENEMS_WHEEL=ON -DOPENEMS_WHEEL_PLUGIN_ONLY=ON
    -DPython_EXECUTABLE=${Python_EXECUTABLE}
    -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
    -DOPENEMS_GPU_BUILD_ID=${OPENEMS_GPU_BUILD_ID}
    -DENABLE_HIP=ON -DOPENEMS_HIP_AS_CUDA=OFF -DENABLE_SYCL=OFF
    -DROCM_PATH=${_rocm}
    -DCMAKE_HIP_COMPILER=${_clang}
    -DCMAKE_HIP_COMPILER_ROCM_ROOT=${_rocm})
  # how the dependencies of this build were found
  foreach(_var CMAKE_PREFIX_PATH HDF5_USE_STATIC_LIBRARIES ZLIB_USE_STATIC_LIBS
          Boost_USE_STATIC_LIBS CMAKE_HIP_ARCHITECTURES)
    if(DEFINED ${_var})
      string(REPLACE ";" "|" _value "${${_var}}")
      list(APPEND _args "-D${_var}=${_value}")
    endif()
  endforeach()
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    # ROCm's clang takes the newest GCC it finds, which need not be the one with
    # the C++ headers
    execute_process(COMMAND ${CMAKE_CXX_COMPILER} -print-libgcc-file-name
      OUTPUT_VARIABLE _libgcc OUTPUT_STRIP_TRAILING_WHITESPACE)
    get_filename_component(_gcc_dir "${_libgcc}" DIRECTORY)
    list(APPEND _args -DCMAKE_HIP_FLAGS=--gcc-install-dir=${_gcc_dir})
  endif()
  set(_plugin ${CMAKE_CURRENT_BINARY_DIR}/hip-amd/plugins/openEMS_gpu_hip_amd.so)
  ExternalProject_Add(openEMS_wheel_hip_amd
    SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}
    BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/hip-amd
    LIST_SEPARATOR |
    CMAKE_ARGS ${_args}
    BUILD_COMMAND ${CMAKE_COMMAND} --build <BINARY_DIR> --target openEMS_gpu_hip_amd
    BUILD_ALWAYS ON
    BUILD_BYPRODUCTS ${_plugin}
    INSTALL_COMMAND "")
  install(PROGRAMS ${_plugin} DESTINATION openEMS/lib/openEMS/plugins
          COMPONENT openEMS_wheel)
endif()
