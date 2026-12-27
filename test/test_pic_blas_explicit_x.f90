module test_pic_blas_interfaces_explicit_x
   !! Tests for the BLAS entries with explicit dimensions that came after the
   !! first level 1 set. Vectors are strided and matrices are pieces of larger
   !! arrays, passed as an array element, and everything around them has to stay
   !! as it was.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_blas_interfaces, only: pic_dswap_x, pic_drot_x, pic_dnrm2_x, pic_dasum_x, pic_idamax_x, &
                                  pic_dsymv_x, pic_dspmv_x, pic_dtrsm_x, pic_dsymm_x, &
                                  pic_dsyrk_x, pic_dsyr2k_x, &
                                  pic_swap_x, pic_rot_x, pic_nrm2_x, pic_asum_x, pic_iamax_x, &
                                  pic_symv_x, pic_spmv_x, pic_trsm_x, pic_symm_x, pic_syrk_x, pic_syr2k_x
   use pic_types, only: sp, dp, default_int
   implicit none
   private
   public :: collect_pic_blas_explicit_x_tests

   integer(default_int), parameter :: n = 4, m = 3, ld = 6, start = 3
   integer(default_int), parameter :: one = 1_default_int, two = 2_default_int, three = 3_default_int
   real(dp), parameter :: tol = 1.0e-12_dp
   real(dp), parameter :: untouched = -77.0_dp

contains

   subroutine collect_pic_blas_explicit_x_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("swap_x_strided", test_swap), &
                  new_unittest("rot_x_strided", test_rot), &
                  new_unittest("nrm2_asum_iamax_x_strided", test_reductions), &
                  new_unittest("symv_x_reads_one_triangle", test_symv), &
                  new_unittest("spmv_x_is_symv_x", test_spmv), &
                  new_unittest("trsm_x_solves", test_trsm), &
                  new_unittest("symm_x_reads_one_triangle", test_symm), &
                  new_unittest("syrk_x_writes_one_triangle", test_syrk), &
                  new_unittest("syr2k_x_writes_one_triangle", test_syr2k), &
                  new_unittest("generic_names_single_precision", test_single) &
                  ]
   end subroutine collect_pic_blas_explicit_x_tests

   pure subroutine make_matrix(A, shift)
      real(dp), intent(out) :: A(:, :)
      real(dp), intent(in) :: shift
      integer :: i, j

      do j = 1, size(A, 2)
         do i = 1, size(A, 1)
            A(i, j) = sin(real(3*i + 7*j*j, dp) + shift)
         end do
      end do
   end subroutine make_matrix

   pure subroutine make_symmetric(A)
      real(dp), intent(out) :: A(n, n)
      call make_matrix(A, 0.3_dp)
      A = A + transpose(A)
   end subroutine make_symmetric

   pure subroutine embed(A, x)
      !! Put A into x from element start on, with leading dimension ld
      real(dp), intent(in) :: A(:, :)
      real(dp), intent(out) :: x(:)
      integer :: j

      x = untouched
      do j = 1, size(A, 2)
         x(start + (j - 1)*ld:start + (j - 1)*ld + size(A, 1) - 1) = A(:, j)
      end do
   end subroutine embed

   pure subroutine extract(x, A)
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: A(:, :)
      integer :: j

      do j = 1, size(A, 2)
         A(:, j) = x(start + (j - 1)*ld:start + (j - 1)*ld + size(A, 1) - 1)
      end do
   end subroutine extract

   subroutine test_swap(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nx = 7, ny = 4
      real(dp) :: x(nx), y(ny)

      x = [1.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, 0.0_dp, 3.0_dp]
      y = [4.0_dp, 5.0_dp, 6.0_dp, 7.0_dp]
      call pic_dswap_x(three, x(1), three, y(2), one)
      call check(error, all(abs(x - [5.0_dp, 0.0_dp, 0.0_dp, 6.0_dp, 0.0_dp, 0.0_dp, 7.0_dp]) < tol), "x")
      if (allocated(error)) return
      call check(error, all(abs(y - [4.0_dp, 1.0_dp, 2.0_dp, 3.0_dp]) < tol), "y")
   end subroutine test_swap

   subroutine test_rot(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: x(3), y(2)

      x = [1.0_dp, 9.0_dp, 2.0_dp]
      y = [3.0_dp, 4.0_dp]
      call pic_drot_x(two, x(1), two, y(1), one, 0.6_dp, 0.8_dp)
      call check(error, all(abs(x - [3.0_dp, 9.0_dp, 4.4_dp]) < tol), "c*x + s*y")
      if (allocated(error)) return
      call check(error, all(abs(y - [1.0_dp, 0.8_dp]) < tol), "c*y - s*x")
   end subroutine test_rot

   subroutine test_reductions(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nx = 6
      real(dp) :: x(nx)

      x = [50.0_dp, 3.0_dp, 60.0_dp, -4.0_dp, 70.0_dp, 0.0_dp]
      call check(error, abs(pic_dnrm2_x(three, x(2), two) - 5.0_dp) < tol, "nrm2")
      if (allocated(error)) return
      call check(error, abs(pic_dasum_x(three, x(2), two) - 7.0_dp) < tol, "asum")
      if (allocated(error)) return
      call check(error, pic_idamax_x(three, x(2), two) == 2, "iamax")
   end subroutine test_reductions

   subroutine test_symv(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), U(n, n), x(start + ld*n), v(2*n), y(n), expected(n)
      integer :: i, j

      call make_symmetric(A)
      v = [(real(i, dp), i=1, 2*n)]
      expected = 2.0_dp*matmul(A, v(1:2*n:2)) + 3.0_dp
      U = A
      do j = 1, n - 1
         U(j + 1:, j) = 1000.0_dp
      end do
      call embed(U, x)
      y = 1.0_dp
      call pic_dsymv_x("U", n, 2.0_dp, x(start), ld, v(1), two, 3.0_dp, y(1), one)
      call check(error, maxval(abs(y - expected)) < tol)
   end subroutine test_symv

   subroutine test_spmv(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), packed(n*(n + 1)/2), v(n), y(n), expected(n)
      integer :: i, j

      call make_symmetric(A)
      do j = 1, n
         packed(j*(j - 1)/2 + 1:j*(j + 1)/2) = A(1:j, j)
      end do
      v = [(real(i, dp), i=1, n)]
      expected = 2.0_dp*matmul(A, v) + 3.0_dp
      y = 1.0_dp
      call pic_dspmv_x("U", n, 2.0_dp, packed(1), v(1), one, 3.0_dp, y(1), one)
      call check(error, maxval(abs(y - expected)) < tol)
   end subroutine test_spmv

   subroutine test_trsm(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: T(n, n), full(n, n), x(start + ld*n), b(start + ld*m), sol(n, m), expected(n, m)
      integer :: j

      call make_matrix(T, 0.0_dp)
      do j = 1, n
         T(j + 1:, j) = 0.0_dp
         T(j, j) = T(j, j) + 3.0_dp
      end do
      full = T
      do j = 1, n - 1
         full(j + 1:, j) = 1000.0_dp
      end do
      call make_matrix(expected, 0.5_dp)
      call embed(full, x)
      call embed(matmul(T, expected), b)
      call pic_dtrsm_x("L", "U", "N", "N", n, m, 1.0_dp, x(start), ld, b(start), ld)
      call extract(b, sol)
      call check(error, maxval(abs(sol - expected)) < tol, "solution")
      if (allocated(error)) return
      call check(error, count(b == untouched) == size(b) - n*m, "wrote outside the matrix")
   end subroutine test_trsm

   subroutine test_symm(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), U(n, n), B(n, m), C(start + ld*m), x(start + ld*n), res(n, m)
      integer :: j

      call make_symmetric(A)
      call make_matrix(B, 0.7_dp)
      U = A
      do j = 1, n - 1
         U(j + 1:, j) = 1000.0_dp
      end do
      call embed(U, x)
      call embed(B, C)
      call pic_dsymm_x("L", "U", n, m, 2.0_dp, x(start), ld, B(1, 1), n, 3.0_dp, C(start), ld)
      call extract(C, res)
      call check(error, maxval(abs(res - 2.0_dp*matmul(A, B) - 3.0_dp*B)) < tol, "product")
      if (allocated(error)) return
      call check(error, count(C == untouched) == size(C) - n*m, "wrote outside the matrix")
   end subroutine test_symm

   subroutine check_upper(error, C, expected)
      !! The upper triangle holds expected, and nothing else was written
      type(error_type), allocatable, intent(out) :: error
      real(dp), intent(in) :: C(:), expected(n, n)
      real(dp) :: res(n, n)
      integer :: i, j

      call extract(C, res)
      do j = 1, n
         do i = 1, j
            call check(error, abs(res(i, j) - expected(i, j)) < tol, "upper triangle")
            if (allocated(error)) return
         end do
      end do
      call check(error, count(C == untouched) == size(C) - n*(n + 1)/2, "wrote outside the triangle")
   end subroutine check_upper

   subroutine test_syrk(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, m), x(start + ld*m), C(start + ld*n)

      call make_matrix(A, 0.0_dp)
      call embed(A, x)
      C = untouched
      call pic_dsyrk_x("U", "N", n, m, 2.0_dp, x(start), ld, 0.0_dp, C(start), ld)
      call check_upper(error, C, 2.0_dp*matmul(A, transpose(A)))
   end subroutine test_syrk

   subroutine test_syr2k(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, m), B(n, m), x(start + ld*m), C(start + ld*n)

      call make_matrix(A, 0.0_dp)
      call make_matrix(B, 0.7_dp)
      call embed(A, x)
      C = untouched
      call pic_dsyr2k_x("U", "N", n, m, 2.0_dp, x(start), ld, B(1, 1), n, 0.0_dp, C(start), ld)
      call check_upper(error, C, 2.0_dp*(matmul(A, transpose(B)) + matmul(B, transpose(A))))
   end subroutine test_syr2k

   subroutine test_single(error)
      type(error_type), allocatable, intent(out) :: error
      real(sp), parameter :: loose = 1.0e-5_sp
      real(sp) :: A(2, 2), B(2, 2), C(2, 2), x(2), y(2), packed(3)

      x = [3.0_sp, -4.0_sp]
      y = [1.0_sp, 2.0_sp]
      call check(error, abs(pic_nrm2_x(two, x, one) - 5.0_sp) < loose, "nrm2_x")
      if (allocated(error)) return
      call check(error, abs(pic_asum_x(two, x, one) - 7.0_sp) < loose, "asum_x")
      if (allocated(error)) return
      call check(error, pic_iamax_x(two, x, one) == 2, "iamax_x")
      if (allocated(error)) return
      call pic_swap_x(two, x, one, y, one)
      call check(error, all(abs(x - [1.0_sp, 2.0_sp]) < loose), "swap_x")
      if (allocated(error)) return
      call pic_rot_x(two, x, one, y, one, 0.0_sp, 1.0_sp)
      call check(error, all(abs(x - [3.0_sp, -4.0_sp]) < loose), "rot_x")
      if (allocated(error)) return

      A = reshape([2.0_sp, 0.0_sp, 1.0_sp, 4.0_sp], [2, 2])
      packed = [2.0_sp, 1.0_sp, 4.0_sp]
      x = [1.0_sp, 2.0_sp]
      call pic_symv_x("U", two, 1.0_sp, A, two, x, one, 0.0_sp, y, one)
      call check(error, all(abs(y - [4.0_sp, 9.0_sp]) < loose), "symv_x")
      if (allocated(error)) return
      call pic_spmv_x("U", two, 1.0_sp, packed, x, one, 0.0_sp, y, one)
      call check(error, all(abs(y - [4.0_sp, 9.0_sp]) < loose), "spmv_x")
      if (allocated(error)) return

      B = reshape([1.0_sp, 0.0_sp, 0.0_sp, 1.0_sp], [2, 2])
      call pic_symm_x("L", "U", two, two, 1.0_sp, A, two, B, two, 0.0_sp, C, two)
      call check(error, abs(C(2, 1) - 1.0_sp) < loose, "symm_x")
      if (allocated(error)) return
      call pic_syrk_x("U", "N", two, two, 1.0_sp, A, two, 0.0_sp, C, two)
      call check(error, abs(C(1, 1) - 5.0_sp) < loose .and. abs(C(1, 2) - 4.0_sp) < loose, "syrk_x")
      if (allocated(error)) return
      call pic_syr2k_x("U", "N", two, two, 1.0_sp, A, two, B, two, 0.0_sp, C, two)
      call check(error, abs(C(1, 1) - 4.0_sp) < loose .and. abs(C(1, 2) - 1.0_sp) < loose, "syr2k_x")
      if (allocated(error)) return
      call pic_trsm_x("L", "U", "N", "N", two, two, 1.0_sp, A, two, B, two)
      call check(error, abs(B(1, 1) - 0.5_sp) < loose .and. abs(B(1, 2) + 0.125_sp) < loose, "trsm_x")
   end subroutine test_single

end module test_pic_blas_interfaces_explicit_x
