module test_pic_lapack_interfaces_explicit_x
   !! Tests for the LAPACK entries with explicit dimensions. Every matrix here
   !! is a piece of a larger array with a leading dimension above its order, and
   !! the calls pass an array element, which is what these entries are for.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_lapack_interfaces, only: pic_dgetrf_x, pic_dgetrs_x, pic_dgetri_x, pic_dgecon_x, &
                                    pic_dpotrf_x, pic_dpptrf_x, pic_dpptrs_x, &
                                    pic_getrf_x, pic_getrs_x, pic_getri_x, pic_gecon_x, &
                                    pic_potrf_x, pic_pptrf_x, pic_pptrs_x, &
                                    pic_getrf, pic_gecon
   use pic_types, only: sp, dp, default_int
   implicit none
   private
   public :: collect_pic_lapack_explicit_x_tests

   integer(default_int), parameter :: n = 5, ld = 7, start = 4
   integer(default_int), parameter :: one = 1_default_int
   real(dp), parameter :: tol = 1.0e-11_dp
   real(dp), parameter :: untouched = -77.0_dp

contains

   subroutine collect_pic_lapack_explicit_x_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("getrf_x_getrs_x_solve", test_solve), &
                  new_unittest("getri_x_inverts", test_inverse), &
                  new_unittest("gecon_x_is_gecon", test_condition), &
                  new_unittest("singular_reports_info", test_singular), &
                  new_unittest("potrf_x_factorises", test_cholesky), &
                  new_unittest("pptrf_x_pptrs_x_solve", test_packed), &
                  new_unittest("pptrf_x_indefinite_reports_info", test_indefinite), &
                  new_unittest("generic_names_single_precision", test_single) &
                  ]
   end subroutine collect_pic_lapack_explicit_x_tests

   subroutine make_general(A)
      real(dp), intent(out) :: A(n, n)
      integer(default_int) :: i, j

      do j = 1, n
         do i = 1, n
            A(i, j) = sin(real(3*i + 7*j*j, dp))
         end do
         A(j, j) = A(j, j) + 0.5_dp
      end do
   end subroutine make_general

   subroutine make_positive(A)
      real(dp), intent(out) :: A(n, n)
      real(dp) :: B(n, n)
      integer(default_int) :: i

      call make_general(B)
      A = matmul(transpose(B), B)
      do i = 1, n
         A(i, i) = A(i, i) + 1.0_dp
      end do
   end subroutine make_positive

   pure subroutine embed(A, x)
      !! Put A into x from element start on, with leading dimension ld
      real(dp), intent(in) :: A(n, n)
      real(dp), intent(out) :: x(:)
      integer(default_int) :: j

      x = untouched
      do j = 1, n
         x(start + (j - 1)*ld:start + (j - 1)*ld + n - 1) = A(:, j)
      end do
   end subroutine embed

   pure subroutine extract(x, A)
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: A(n, n)
      integer(default_int) :: j

      do j = 1, n
         A(:, j) = x(start + (j - 1)*ld:start + (j - 1)*ld + n - 1)
      end do
   end subroutine extract

   subroutine test_solve(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), x(start + ld*n), b(n, 2), expected(n, 2)
      integer(default_int) :: ipiv(n), info, i

      call make_general(A)
      expected(:, 1) = [(real(i, dp), i=1, n)]
      expected(:, 2) = [(real(i*i, dp), i=1, n)]
      call embed(A, x)
      call pic_dgetrf_x(n, n, x(start), ld, ipiv, info)
      call check(error, info == 0, "factorisation")
      if (allocated(error)) return
      call check(error, count(x == untouched) == size(x) - n*n, "wrote outside the matrix")
      if (allocated(error)) return

      b = matmul(A, expected)
      call pic_dgetrs_x("N", n, 2_default_int, x(start), ld, ipiv, b(1, 1), n, info)
      call check(error, info == 0 .and. maxval(abs(b - expected)) < tol, "A*X = B")
      if (allocated(error)) return

      b = matmul(transpose(A), expected)
      call pic_dgetrs_x("T", n, 2_default_int, x(start), ld, ipiv, b(1, 1), n, info)
      call check(error, info == 0 .and. maxval(abs(b - expected)) < tol, "A**T*X = B")
   end subroutine test_solve

   subroutine test_inverse(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), inverse(n, n), x(start + ld*n), unit(n, n)
      integer(default_int) :: ipiv(n), info, i

      call make_general(A)
      call embed(A, x)
      call pic_dgetrf_x(n, n, x(start), ld, ipiv, info)
      call pic_dgetri_x(n, x(start), ld, ipiv, info)
      call check(error, info == 0)
      if (allocated(error)) return
      call extract(x, inverse)
      unit = 0.0_dp
      do i = 1, n
         unit(i, i) = 1.0_dp
      end do
      call check(error, maxval(abs(matmul(A, inverse) - unit)) < tol)
      if (allocated(error)) return
      call check(error, count(x == untouched) == size(x) - n*n, "wrote outside the matrix")
   end subroutine test_inverse

   subroutine test_condition(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), x(start + ld*n), anorm, rcond, expected
      integer(default_int) :: ipiv(n), info

      call make_general(A)
      anorm = maxval(sum(abs(A), dim=1))
      call embed(A, x)
      call pic_dgetrf_x(n, n, x(start), ld, ipiv, info)
      call pic_dgecon_x("1", n, x(start), ld, anorm, rcond, info)
      call check(error, info == 0)
      if (allocated(error)) return
      call pic_getrf(A, ipiv, info)
      call pic_gecon(A, anorm, expected)
      call check(error, abs(rcond - expected) < tol .and. rcond > 0.0_dp)
   end subroutine test_condition

   subroutine test_singular(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), x(start + ld*n)
      integer(default_int) :: ipiv(n), info

      call make_general(A)
      A(:, 3) = 0.0_dp
      call embed(A, x)
      call pic_dgetrf_x(n, n, x(start), ld, ipiv, info)
      call check(error, info == 3)
   end subroutine test_singular

   subroutine test_cholesky(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), U(n, n), x(start + ld*n)
      integer(default_int) :: info, j

      call make_positive(A)
      call embed(A, x)
      call pic_dpotrf_x("U", n, x(start), ld, info)
      call check(error, info == 0)
      if (allocated(error)) return
      call extract(x, U)
      do j = 1, n - 1
         U(j + 1:, j) = 0.0_dp
      end do
      call check(error, maxval(abs(matmul(transpose(U), U) - A)) < tol)
   end subroutine test_cholesky

   subroutine pack_upper(A, packed)
      real(dp), intent(in) :: A(n, n)
      real(dp), intent(out) :: packed(n*(n + 1)/2)
      integer(default_int) :: j

      do j = 1, n
         packed(j*(j - 1)/2 + 1:j*(j + 1)/2) = A(1:j, j)
      end do
   end subroutine pack_upper

   subroutine test_packed(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), x(start + n*(n + 1)/2), b(n), expected(n)
      integer(default_int) :: info, i

      call make_positive(A)
      x = untouched
      call pack_upper(A, x(start:start + n*(n + 1)/2 - 1))
      call pic_dpptrf_x("U", n, x(start), info)
      call check(error, info == 0, "factorisation")
      if (allocated(error)) return
      expected = [(real(i, dp), i=1, n)]
      b = matmul(A, expected)
      call pic_dpptrs_x("U", n, one, x(start), b(1), n, info)
      call check(error, info == 0 .and. maxval(abs(b - expected)) < tol, "solution")
      if (allocated(error)) return
      call check(error, count(x == untouched) == start, "wrote outside the matrix")
   end subroutine test_packed

   subroutine test_indefinite(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), x(n*(n + 1)/2)
      integer(default_int) :: info

      call make_positive(A)
      A(2, 2) = -1.0_dp
      call pack_upper(A, x)
      call pic_dpptrf_x("U", n, x(1), info)
      call check(error, info == 2)
   end subroutine test_indefinite

   subroutine test_single(error)
      type(error_type), allocatable, intent(out) :: error
      real(sp) :: A(2, 2), F(2, 2), b(2, 1), packed(3), rcond
      real(sp), parameter :: loose = 1.0e-5_sp
      integer(default_int) :: ipiv(2), info
      integer(default_int), parameter :: two = 2_default_int

      A = reshape([4.0_sp, 1.0_sp, 1.0_sp, 3.0_sp], [2, 2])
      F = A
      call pic_getrf_x(two, two, F, two, ipiv, info)
      b(:, 1) = [6.0_sp, 7.0_sp]
      call pic_getrs_x("N", two, one, F, two, ipiv, b, two, info)
      call check(error, maxval(abs(b(:, 1) - [1.0_sp, 2.0_sp])) < loose, "getrs_x")
      if (allocated(error)) return
      call pic_gecon_x("1", two, F, two, 5.0_sp, rcond, info)
      call check(error, abs(rcond - 11.0_sp/25.0_sp) < loose, "gecon_x")
      if (allocated(error)) return
      call pic_getri_x(two, F, two, ipiv, info)
      call check(error, abs(F(1, 1) - 3.0_sp/11.0_sp) < loose, "getri_x")
      if (allocated(error)) return

      F = A
      call pic_potrf_x("U", two, F, two, info)
      call check(error, abs(F(1, 1) - 2.0_sp) < loose, "potrf_x")
      if (allocated(error)) return
      packed = [4.0_sp, 1.0_sp, 3.0_sp]
      b(:, 1) = [6.0_sp, 7.0_sp]
      call pic_pptrf_x("U", two, packed, info)
      call pic_pptrs_x("U", two, one, packed, b, two, info)
      call check(error, maxval(abs(b(:, 1) - [1.0_sp, 2.0_sp])) < loose, "pptrs_x")
   end subroutine test_single

end module test_pic_lapack_interfaces_explicit_x
