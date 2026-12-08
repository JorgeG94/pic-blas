module test_pic_lapack_interfaces_complex_lu
   !! Tests for the complex kinds of pic_getrf / pic_getrs / pic_getri and
   !! pic_potrf.
   !!
   !! Each check builds the right-hand side from a known solution, so the
   !! reference is exact and needs no external library. The trans="C" case
   !! is the one most easily got wrong: for complex A it solves with the
   !! conjugate transpose, and "T" is a plain transpose.
   use pic_lapack_interfaces, only: pic_getrf, pic_getrs, pic_getri, pic_potrf
   use pic_types, only: sp, dp, default_int
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private
   public :: collect_pic_lapack_complex_lu_tests

   real(dp), parameter :: tol = 1.0e-12_dp

contains

   subroutine collect_pic_lapack_complex_lu_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("zgetrf_zgetrs_solves", test_solve), &
                  new_unittest("zgetrs_conjugate_transpose", test_solve_conj), &
                  new_unittest("zgetrs_plain_transpose", test_solve_trans), &
                  new_unittest("zgetri_inverts", test_inverse), &
                  new_unittest("zgetrf_singular_reports_info", test_singular), &
                  new_unittest("zpotrf_hermitian_factor", test_potrf), &
                  new_unittest("zpotrf_not_positive_definite", test_potrf_fail), &
                  new_unittest("cgetrf_single_precision", test_single) &
                  ]

   end subroutine collect_pic_lapack_complex_lu_tests

   subroutine make_a(A)
      !! A non-Hermitian complex 3x3, well conditioned.
      complex(dp), intent(out) :: A(3, 3)
      A(1, :) = [(2.0_dp, 1.0_dp), (1.0_dp, 0.0_dp), (0.0_dp, -1.0_dp)]
      A(2, :) = [(4.0_dp, 0.0_dp), (-6.0_dp, 2.0_dp), (1.0_dp, 1.0_dp)]
      A(3, :) = [(-2.0_dp, 0.5_dp), (7.0_dp, 0.0_dp), (2.0_dp, -3.0_dp)]
   end subroutine make_a

   subroutine make_x(X)
      complex(dp), intent(out) :: X(3, 2)
      X(:, 1) = [(1.0_dp, 0.0_dp), (0.0_dp, 2.0_dp), (3.0_dp, -1.0_dp)]
      X(:, 2) = [(-1.0_dp, 1.0_dp), (2.0_dp, 0.0_dp), (0.0_dp, 0.5_dp)]
   end subroutine make_x

   subroutine test_solve(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: A(3, 3), X(3, 2), B(3, 2)
      integer(default_int) :: ipiv(3), info

      call make_a(A)
      call make_x(X)
      B = matmul(A, X)
      call pic_getrf(A, ipiv, info)
      call check(error, info == 0, "zgetrf info")
      if (allocated(error)) return
      call pic_getrs(A, ipiv, B, info=info)
      call check(error, info == 0, "zgetrs info")
      if (allocated(error)) return
      call check(error, maxval(abs(B - X)) < tol, "A X = B not solved")
   end subroutine test_solve

   subroutine test_solve_conj(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: A(3, 3), X(3, 2), B(3, 2)
      integer(default_int) :: ipiv(3), info

      call make_a(A)
      call make_x(X)
      B = matmul(conjg(transpose(A)), X)
      call pic_getrf(A, ipiv, info)
      call pic_getrs(A, ipiv, B, trans="C", info=info)
      call check(error, info == 0, "zgetrs info")
      if (allocated(error)) return
      call check(error, maxval(abs(B - X)) < tol, "A**H X = B not solved")
   end subroutine test_solve_conj

   subroutine test_solve_trans(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: A(3, 3), X(3, 2), B(3, 2)
      integer(default_int) :: ipiv(3), info

      call make_a(A)
      call make_x(X)
      B = matmul(transpose(A), X)
      call pic_getrf(A, ipiv, info)
      call pic_getrs(A, ipiv, B, trans="T", info=info)
      call check(error, info == 0, "zgetrs info")
      if (allocated(error)) return
      call check(error, maxval(abs(B - X)) < tol, "A**T X = B not solved")
   end subroutine test_solve_trans

   subroutine test_inverse(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: A(3, 3), Ainv(3, 3), P(3, 3)
      integer(default_int) :: ipiv(3), info, k

      call make_a(A)
      Ainv = A
      call pic_getrf(Ainv, ipiv, info)
      call pic_getri(Ainv, ipiv, info)
      call check(error, info == 0, "zgetri info")
      if (allocated(error)) return
      P = matmul(A, Ainv)
      do k = 1, 3
         P(k, k) = P(k, k) - 1.0_dp
      end do
      call check(error, maxval(abs(P)) < tol, "A A^-1 /= 1")
   end subroutine test_inverse

   subroutine test_singular(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: A(3, 3)
      integer(default_int) :: ipiv(3), info

      call make_a(A)
      ! A zero column is singular whatever the rounding. A row that is a
      ! complex multiple of another is singular only in exact arithmetic:
      ! elimination rounds, leaves a pivot near 1e-16, and getrf reports
      ! success -- that case needs a condition number, not info.
      A(:, 3) = (0.0_dp, 0.0_dp)
      call pic_getrf(A, ipiv, info)
      call check(error, info > 0, "singular matrix not reported")
   end subroutine test_singular

   subroutine test_potrf(error)
      !! H = M**H M + 1 is Hermitian positive definite; U**H U must give it back.
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: M(3, 3), H(3, 3), U(3, 3)
      integer(default_int) :: info, i, j

      call make_a(M)
      H = matmul(conjg(transpose(M)), M)
      do i = 1, 3
         H(i, i) = H(i, i) + 1.0_dp
      end do
      U = H
      call pic_potrf(U, uplo="U", info=info)
      call check(error, info == 0, "zpotrf info")
      if (allocated(error)) return
      ! LAPACK leaves the strict lower triangle alone; clear it before use.
      do j = 1, 3
         do i = j + 1, 3
            U(i, j) = (0.0_dp, 0.0_dp)
         end do
      end do
      call check(error, maxval(abs(matmul(conjg(transpose(U)), U) - H)) < tol, "U**H U /= H")
   end subroutine test_potrf

   subroutine test_potrf_fail(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: H(2, 2)
      integer(default_int) :: info

      ! Hermitian, eigenvalues 1 +- sqrt(5): indefinite
      H(1, 1) = 1.0_dp
      H(2, 2) = 1.0_dp
      H(1, 2) = (1.0_dp, 2.0_dp)
      H(2, 1) = (1.0_dp, -2.0_dp)
      call pic_potrf(H, info=info)
      call check(error, info > 0, "indefinite matrix not reported")
   end subroutine test_potrf_fail

   subroutine test_single(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: Ad(3, 3), Xd(3, 2)
      complex(sp) :: A(3, 3), A0(3, 3), X(3, 2), B(3, 2), Ainv(3, 3)
      integer(default_int) :: ipiv(3), info

      call make_a(Ad)
      call make_x(Xd)
      A0 = cmplx(Ad, kind=sp)
      X = cmplx(Xd, kind=sp)
      A = A0
      B = matmul(A, X)
      call pic_getrf(A, ipiv, info)
      call check(error, info == 0, "cgetrf info")
      if (allocated(error)) return
      call pic_getrs(A, ipiv, B, info=info)
      call check(error, maxval(abs(B - X)) < 1.0e-4_sp, "cgetrs")
      if (allocated(error)) return
      Ainv = A
      call pic_getri(Ainv, ipiv, info)
      call check(error, info == 0, "cgetri info")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(A0, Ainv) - reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3]))) &
                 < 1.0e-4_sp, "cgetri")
      if (allocated(error)) return
      A = A0
      A = matmul(conjg(transpose(A)), A)
      call pic_potrf(A, info=info)
      call check(error, info == 0, "cpotrf info")
   end subroutine test_single

end module test_pic_lapack_interfaces_complex_lu
