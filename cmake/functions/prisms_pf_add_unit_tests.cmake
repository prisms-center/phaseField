#
# Add unit tests belonging to some module
#

function(add_unit_tests MODULE)
  cmake_parse_arguments(_ARG "" "PROCESSORS" "" ${ARGN})

  if(NOT _ARG_PROCESSORS)
    set(_ARG_PROCESSORS 1)
  endif()

  set(_unit_tests ${_ARG_UNPARSED_ARGUMENTS})

  foreach(_test ${_unit_tests})
    string(
      REGEX REPLACE "\\.cc$"
      ""
      _test_name
      "${_test}_${_ARG_PROCESSORS}_proc"
    )

    if(_ARG_PROCESSORS GREATER MPIEXEC_MAX_NUMPROCS)
      message(
        STATUS
        "Skipping ${_test_name}: needs ${_ARG_PROCESSORS} processors and only ${MPIEXEC_MAX_NUMPROCS} are available."
      )
      continue()
    endif()

    add_executable(
      ${_test_name}
      ${_test}
      ${PROJECT_SOURCE_DIR}/tests/main.cc
    )

    target_compile_features(${_test_name} PRIVATE cxx_std_20)
    set_target_properties(
      ${_test_name}
      PROPERTIES
        CXX_EXTENSIONS
          OFF
    )

    target_link_libraries(
      ${_test_name}
      PRIVATE
        prisms_pf::prisms_pf
        Catch2::Catch2
    )

    if(_ARG_PROCESSORS GREATER 1)
      set_target_properties(
        ${_test_name}
        PROPERTIES
          CROSSCOMPILING_EMULATOR
            "${MPIEXEC_EXECUTABLE};${MPIEXEC_NUMPROC_FLAG};${_ARG_PROCESSORS};${MPIEXEC_PREFLAGS}"
      )
    endif()

    catch_discover_tests(
      ${_test_name}
      TEST_PREFIX "${MODULE}::"
    )
  endforeach()
endfunction()
