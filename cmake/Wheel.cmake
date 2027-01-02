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

# no versions in the file names: a wheel has no symbolic links, each would be a copy
foreach(_target openEMS nf2ff)
  set_property(TARGET ${_target} PROPERTY VERSION)
  set_property(TARGET ${_target} PROPERTY SOVERSION)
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

# libopenEMS and libCSXCAD are loaded when a plugin is; the RPATH is for ldd
# and the wheel repair tools
if(TARGET openEMS_gpu_hip_amd OR TARGET openEMS_gpu_hip_nvidia)
  set_target_properties(${HIP_TARGET} PROPERTIES
    INSTALL_RPATH "${_origin}/../..;${_origin}/../../../${_csxcad}")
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
