# Copies the libraries of a ROCm installation into the package, see pyproject.toml
cmake_minimum_required(VERSION 3.18)
project(openEMS_rocm_runtime LANGUAGES NONE)

set(ROCM_ROOT "" CACHE PATH "ROCm whose HIP runtime goes into the package")
if(NOT EXISTS "${ROCM_ROOT}/lib")
  message(FATAL_ERROR "set ROCM_ROOT to a ROCm installation (has '${ROCM_ROOT}')")
endif()

find_package(Python COMPONENTS Interpreter REQUIRED)
install(CODE "
  execute_process(COMMAND \"${Python_EXECUTABLE}\" \"${CMAKE_CURRENT_SOURCE_DIR}/bundle_rocm.py\"
      \"${ROCM_ROOT}\" \"\${CMAKE_INSTALL_PREFIX}/openEMS_rocm/lib\"
    RESULT_VARIABLE _result)
  if(NOT _result EQUAL 0)
    message(FATAL_ERROR \"bundling the HIP runtime failed\")
  endif()")
# the license texts that the ROCm packages do not bring along
install(DIRECTORY licenses/ DESTINATION openEMS_rocm/lib/licenses)
