# Unit testing
set(blas_tests
    "pic_blas_sgemm"
    "pic_blas_dgemm"
    "pic_blas_dgemv"
    "pic_blas_sgemv"
    "pic_blas_asum"
    "pic_blas_axpy"
    "pic_blas_copy"
    "pic_blas_dot"
    "pic_blas_scal"
    "pic_blas_iamax"
    "pic_blas_symm"
    "pic_blas_trsm"
    "pic_blas_ger"
    "pic_blas_level1_x"
    "pic_blas_explicit_x")

set(lapack_tests
    "pic_lapack_syev"
    "pic_lapack_syevd"
    "pic_lapack_gesvd"
    "pic_lapack_tpttr"
    "pic_lapack_unpack"
    "pic_lapack_getrf"
    "pic_lapack_potrf"
    "pic_lapack_heev"
    "pic_lapack_complex_lu"
    "pic_lapack_explicit_x"
    "pic_lapack_eigen_x")

find_package(Threads REQUIRED)
set(blas-test-srcs "main_tests.f90")
foreach(t IN LISTS blas_tests)
  string(MAKE_C_IDENTIFIER ${t} t)
  list(APPEND blas-test-srcs "test_${t}.f90")
endforeach()
foreach(t IN LISTS lapack_tests)
  string(MAKE_C_IDENTIFIER ${t} t)
  list(APPEND blas-test-srcs "test_${t}.f90")
endforeach()

add_executable("${project_name}-blas-tester" "${blas-test-srcs}")

set_target_properties(
  "${project_name}-blas-tester"
  PROPERTIES ARCHIVE_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/lib"
             Fortran_MODULE_DIRECTORY "${PROJECT_BINARY_DIR}/test/modules")
target_link_libraries(
  "${project_name}-blas-tester" PRIVATE "${main_lib}" test-drive::test-drive
                                        Threads::Threads)

message(STATUS "Adding the following tests to ctests...")
message(STATUS "Adding the following blas tests to ctests...")
foreach(t IN LISTS blas_tests)
  message(STATUS "${project_name}-blas/${t} ${project_name}-blas-tester ${t}")
  add_test("${project_name}-blas/${t}" "${project_name}-blas-tester" "${t}")
endforeach()
message(STATUS "Adding the following lapack tests to ctests...")
foreach(t IN LISTS lapack_tests)
  message(STATUS "${project_name}-lapack/${t} ${project_name}-blas-tester ${t}")
  add_test("${project_name}-lapack/${t}" "${project_name}-blas-tester" "${t}")
endforeach()
