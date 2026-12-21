# src/madness/mra

add_definitions(-DMRA_DATA_DIR=\"${CMAKE_CURRENT_SOURCE_DIR}\")

# Set the MRA sources and header files
set(MADMRA_HEADERS
    adquad.h  funcimpl.h  indexit.h  legendre.h  operator.h  vmra.h
    funcdefaults.h  key.h  mra.h  power.h  qmprop.h  twoscale.h lbdeux.h
    mraimpl.h  funcplot.h  function_common_data.h function_factory.h
    function_interface.h gfit.h convolution1d.h simplecache.h derivative.h
    displacements.h functypedefs.h sdf_shape_3D.h sdf_domainmask.h
    leafop.h nonlinsol.h macrotaskq.h macrotaskpartitioner.h QCCalculationParametersBase.h
    commandlineparser.h operatorinfo.h bc.h kernelrange.h mw.h memory_measurement.h composite_product_op.h
    interpolation_1d.h phandler.h applyscreen.h supbound.h
    windowed_quadrature.h windowed_ns_stencil.h windowed_ns_halo.h windowed_ns_sumfact.h windowed_convolution.h)

set(MADMRA_SOURCES
    mra1.cc mra2.cc mra3.cc mra4.cc mra5.cc mra6.cc startup.cc legendre.cc 
    twoscale.cc qmprop.cc QCCalculationParametersBase.cc windowed_convolution.cc)

# Create the MADmra library
add_mad_library(mra MADMRA_SOURCES MADMRA_HEADERS "linalg;tinyxml;muparser" "madness/mra")
install(FILES autocorr coeffs gaussleg ble-first.txt ble-second.txt b-spline-deriv1.txt b-spline-deriv2.txt b-spline-deriv3.txt
    DESTINATION "${MADNESS_INSTALL_DATADIR}"
    COMPONENT mra)

# Create executables
if (NOT MADNESS_BUILD_LIBRARIES_ONLY)
  add_mad_executable(mraplot "mraplot.cc" "MADmra") # installation fails with gnu-8 and gnu-9
  install(TARGETS mraplot DESTINATION "${MADNESS_INSTALL_BINDIR}")
endif()

# Add unit tests    
if(BUILD_TESTING)

  # The list of unit test source files
  add_library(libtest_sepop EXCLUDE_FROM_ALL test_sepop.cc)
  target_link_libraries(libtest_sepop MADmra)
  
  set(MRA_TEST_SOURCES testbsh.cc testproj.cc
      testpdiff.cc testdiff1Db.cc testgconv.cc testopdir.cc testinnerext.cc
      testgaxpyext.cc testvmra.cc test_vectormacrotask.cc test_cloud.cc test_tree_state.cc test_verify_tree.cc testsolver.cc
      test_macrotaskpartitioner.cc test_QCCalculationParametersBase.cc test_memory_measurement.cc
      test_keybox.cc test_eval.cc test_mul_sparse.cc test_halo.cc interp3.cc test_displacements.cc
      test_truncate_tol.cc test_periodic_truncation.cc test_images_operator.cc
      test_anisotropic_reach.cc test_lbdeux.cc test_apply_screen.cc test_windowed_convolution.cc
      test_windowed_env.cc)
  add_unittests(mra "${MRA_TEST_SOURCES}" "MADmra;MADgtest" "unittests;short")
  set(_wconv_parity_file "${CMAKE_CURRENT_BINARY_DIR}/test_windowed_convolution_parity.txt")
  set_tests_properties(madness/test/mra/test_windowed_convolution/run
      PROPERTIES
          ENVIRONMENT "MAD_SMALL_TESTS=1;MAD_WINDOWED_WRITE_PARITY=${_wconv_parity_file}"
          FIXTURES_SETUP madness_windowed_convolution_parity)
  set(MRA_SEPOP_TEST_SOURCES testsuite.cc
      testper.cc)
  add_unittests(mra_sepop "${MRA_SEPOP_TEST_SOURCES}" "libtest_sepop;MADgtest" "unittests;short")
  
  # Add MPI tests for test_memory_measurement
  # MPI options can be set at runtime via MADNESS_MPI_NODE_OPTIONS environment variable
  # Example: MADNESS_MPI_NODE_OPTIONS="--hostfile /path/to/hostfile --map-by node" ctest -R mpi
  # use with more processes as:
  # add_mpi_tests(mra test_memory_measurement "2;4;8" "MADmra;MADgtest" "unittests;short")
  add_mpi_tests(mra test_memory_measurement "2" "MADmra;MADgtest" "unittests;short")
  add_mpi_tests(mra test_cloud "2" "MADmra;MADgtest" "unittests;short")
  add_mpi_tests(mra test_vectormacrotask "2" "MADmra;MADgtest" "unittests;short")
  add_mpi_tests(mra test_eval "2" "MADmra;MADgtest" "unittests;short")
  # the tree-state and norm checkpoints use gop.max/gop.sum and branch on a
  # replicated state, so only a multi-rank run exercises them
  add_mpi_tests(mra test_mul_sparse "2" "MADmra;MADgtest" "unittests;short")
  # the halo only carries data between ranks, so the single-rank run above cannot exercise it
  add_mpi_tests(mra test_halo "2" "MADmra;MADgtest" "unittests;short")
  add_mpi_tests(mra test_verify_tree "2" "MADmra;MADgtest" "unittests;short")
  add_mpi_tests(mra test_lbdeux "2" "MADmra;MADgtest" "unittests;short")
  # the screen answers only for boxes local to the rank; a remote box must screen nothing
  add_mpi_tests(mra test_apply_screen "2" "MADmra;MADgtest" "unittests;short")
  add_mpi_tests(mra test_windowed_env "2" "MADmra;MADgtest" "unittests;short")
  add_mpi_tests(mra test_windowed_convolution "2" "MADmra;MADgtest" "unittests;short")
  if(ENABLE_MPI AND MPIEXEC_EXECUTABLE)
    set_tests_properties(madness/test/mra/test_windowed_convolution_mpi2/run
        PROPERTIES
            ENVIRONMENT "MAD_SMALL_TESTS=1;MAD_WINDOWED_CHECK_PARITY=${_wconv_parity_file}"
            FIXTURES_REQUIRED madness_windowed_convolution_parity)
  else()
    set_tests_properties(madness/test/mra/test_windowed_convolution_mpi2/run
        PROPERTIES ENVIRONMENT "MAD_SMALL_TESTS=1")
  endif()

  # Test executables that are not run with unit tests ... consider these executables (unlike unit tests)
  if (NOT MADNESS_BUILD_LIBRARIES_ONLY)
    set(MRA_OTHER_TESTS testperiodic testbc testqm test6
        testdiff1D testdiff2D testdiff3D test_composite_product)
  
    foreach(_test ${MRA_OTHER_TESTS})
      add_mad_executable(${_test} "${_test}.cc" "MADmra")
    endforeach()
  endif()
  
endif()
