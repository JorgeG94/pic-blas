module test_pic_lapack_interfaces_eigen_x
   !! Tests for the LAPACK entries with explicit dimensions that allocate their
   !! own work space, and for the triangular ones next to them. Matrices are
   !! pieces of larger arrays, passed as an array element.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_lapack_interfaces, only: pic_dsyev_x, pic_dsyevd_x, pic_zheev_x, pic_dgesvd_x, pic_dgeev_x, &
                                    pic_dgels_x, pic_dgeqrf_x, pic_dtrtri_x, pic_dsygst_x, pic_dpotrf_x, &
                                    pic_syev_x, pic_syevd_x, pic_heev_x, pic_gesvd_x, pic_geev_x, &
                                    pic_gels_x, pic_geqrf_x, pic_trtri_x, pic_sygst_x
   use pic_types, only: sp, dp, default_int
   implicit none
   private
   public :: collect_pic_lapack_eigen_x_tests

   integer(default_int), parameter :: n = 5, m = 3, ld = 7, start = 4
   integer(default_int), parameter :: one = 1_default_int, two = 2_default_int
   real(dp), parameter :: tol = 1.0e-11_dp
   real(dp), parameter :: untouched = -77.0_dp

contains

   subroutine collect_pic_lapack_eigen_x_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("syev_x_eigenpairs", test_syev), &
                  new_unittest("syevd_x_eigenpairs", test_syevd), &
                  new_unittest("heev_x_eigenpairs", test_heev), &
                  new_unittest("gesvd_x_rebuilds_the_matrix", test_gesvd), &
                  new_unittest("geev_x_real_eigenpairs", test_geev), &
                  new_unittest("geev_x_complex_pair", test_geev_complex), &
                  new_unittest("gels_x_normal_equations", test_gels), &
                  new_unittest("geqrf_x_r_factor", test_geqrf), &
                  new_unittest("trtri_x_inverts", test_trtri), &
                  new_unittest("sygst_x_generalized_problem", test_sygst), &
                  new_unittest("generic_names_single_precision", test_single) &
                  ]
   end subroutine collect_pic_lapack_eigen_x_tests

   pure subroutine make_general(A)
      real(dp), intent(out) :: A(:, :)
      integer :: i, j

      ! The diagonal gives full rank: sin(x + y) alone has rank two.

      do j = 1, size(A, 2)
         do i = 1, size(A, 1)
            A(i, j) = sin(real(3*i + 7*j*j, dp))
         end do
         A(j, j) = A(j, j) + 0.5_dp
      end do
   end subroutine make_general

   pure subroutine make_positive(A)
      real(dp), intent(out) :: A(n, n)
      real(dp) :: B(n, n)
      integer :: i

      call make_general(B)
      A = matmul(transpose(B), B)
      do i = 1, n
         A(i, i) = A(i, i) + 1.0_dp
      end do
   end subroutine make_positive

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

   pure function residual(A, V, w) result(res)
      !! Largest element of A*V - V*diag(w)
      real(dp), intent(in) :: A(:, :), V(:, :), w(:)
      real(dp) :: res
      real(dp) :: D(size(A, 1), size(V, 2))
      integer :: j

      D = matmul(A, V)
      do j = 1, size(V, 2)
         D(:, j) = D(:, j) - w(j)*V(:, j)
      end do
      res = maxval(abs(D))
   end function residual

   pure function departure_from_unit(A) result(res)
      real(dp), intent(in) :: A(:, :)
      real(dp) :: res
      real(dp) :: D(size(A, 1), size(A, 2))
      integer :: i

      D = A
      do i = 1, size(A, 1)
         D(i, i) = D(i, i) - 1.0_dp
      end do
      res = maxval(abs(D))
   end function departure_from_unit

   subroutine check_symmetric(error, A, x, w, info)
      type(error_type), allocatable, intent(out) :: error
      real(dp), intent(in) :: A(n, n), x(:), w(n)
      integer(default_int), intent(in) :: info
      real(dp) :: V(n, n)

      call check(error, info == 0, "info")
      if (allocated(error)) return
      call extract(x, V)
      call check(error, residual(A, V, w) < tol, "A*v = w*v")
      if (allocated(error)) return
      call check(error, departure_from_unit(matmul(transpose(V), V)) < tol, "orthonormal")
      if (allocated(error)) return
      call check(error, all(w(2:) >= w(:n - 1)), "ascending")
      if (allocated(error)) return
      call check(error, count(x == untouched) == size(x) - n*n, "wrote outside the matrix")
   end subroutine check_symmetric

   subroutine test_syev(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), x(start + ld*n), w(n)
      integer(default_int) :: info

      call make_positive(A)
      call embed(A, x)
      call pic_dsyev_x("V", "U", n, x(start), ld, w(1), info)
      call check_symmetric(error, A, x, w, info)
   end subroutine test_syev

   subroutine test_syevd(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), x(start + ld*n), w(n)
      integer(default_int) :: info

      call make_positive(A)
      call embed(A, x)
      call pic_dsyevd_x("V", "L", n, x(start), ld, w(1), info)
      call check_symmetric(error, A, x, w, info)
   end subroutine test_syevd

   subroutine test_heev(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: S(n, n), G(n, n), w(n)
      complex(dp) :: A(n, n), x(ld, n), V(n, n), D(n, n)
      integer(default_int) :: info
      integer :: j

      call make_positive(S)
      call make_general(G)
      A = cmplx(S, G - transpose(G), kind=dp)
      x = cmplx(untouched, 0.0_dp, kind=dp)
      x(2:n + 1, :) = A
      call pic_zheev_x("V", "L", n, x(2, 1), ld, w(1), info)
      call check(error, info == 0, "info")
      if (allocated(error)) return
      V = x(2:n + 1, :)
      D = matmul(A, V)
      do j = 1, n
         D(:, j) = D(:, j) - w(j)*V(:, j)
      end do
      call check(error, maxval(abs(D)) < tol, "A*v = w*v")
   end subroutine test_heev

   subroutine test_gesvd(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, m), x(start + ld*m), s(m), U(n, n), VT(m, m), US(n, m)
      integer(default_int) :: info
      integer :: j

      call make_general(A)
      call embed(A, x)
      call pic_dgesvd_x("A", "A", n, m, x(start), ld, s(1), U(1, 1), n, VT(1, 1), m, info)
      call check(error, info == 0, "info")
      if (allocated(error)) return
      do j = 1, m
         US(:, j) = U(:, j)*s(j)
      end do
      call check(error, maxval(abs(matmul(US, VT) - A)) < tol, "U*S*VT = A")
      if (allocated(error)) return
      call check(error, departure_from_unit(matmul(transpose(U), U)) < tol, "U is orthogonal")
   end subroutine test_gesvd

   subroutine test_geev(error)
      !! B**-1 * S with S symmetric and B positive has real eigenvalues; here B
      !! is diagonal
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), x(start + ld*n), wr(n), wi(n), VL(n, n), VR(n, n)
      integer(default_int) :: info
      integer :: i

      call make_positive(A)
      do i = 1, n
         A(i, :) = A(i, :)/real(i, dp)
      end do
      call embed(A, x)
      call pic_dgeev_x("V", "V", n, x(start), ld, wr(1), wi(1), VL(1, 1), n, VR(1, 1), n, info)
      call check(error, info == 0 .and. maxval(abs(wi)) < tol, "real eigenvalues")
      if (allocated(error)) return
      call check(error, residual(A, VR, wr) < tol, "right eigenvectors")
      if (allocated(error)) return
      call check(error, residual(transpose(A), VL, wr) < tol, "left eigenvectors")
   end subroutine test_geev

   subroutine test_geev_complex(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(2, 2), wr(2), wi(2), none(1, 1)
      integer(default_int) :: info

      A = reshape([1.0_dp, 2.0_dp, -2.0_dp, 1.0_dp], [2, 2])
      call pic_dgeev_x("N", "N", two, A, two, wr, wi, none, one, none, one, info)
      call check(error, info == 0 .and. maxval(abs(wr - 1.0_dp)) < tol, "real part")
      if (allocated(error)) return
      call check(error, abs(wi(1) - 2.0_dp) < tol .and. abs(wi(2) + 2.0_dp) < tol, "imaginary part")
   end subroutine test_geev_complex

   subroutine test_gels(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, m), x(start + ld*m), b(n), rhs(n)
      integer(default_int) :: info
      integer :: i

      call make_general(A)
      call embed(A, x)
      rhs = [(real(i*i, dp), i=1, n)]
      b = rhs
      call pic_dgels_x("N", n, m, one, x(start), ld, b(1), n, info)
      call check(error, info == 0, "info")
      if (allocated(error)) return
      call check(error, maxval(abs(matmul(transpose(A), matmul(A, b(1:m)) - rhs))) < tol, "normal equations")
   end subroutine test_gels

   subroutine test_geqrf(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, m), x(start + ld*m), F(n, m), R(m, m), tau(m)
      integer(default_int) :: info
      integer :: j

      call make_general(A)
      call embed(A, x)
      call pic_dgeqrf_x(n, m, x(start), ld, tau(1), info)
      call check(error, info == 0, "info")
      if (allocated(error)) return
      call extract(x, F)
      R = 0.0_dp
      do j = 1, m
         R(1:j, j) = F(1:j, j)
      end do
      call check(error, maxval(abs(matmul(transpose(R), R) - matmul(transpose(A), A))) < tol, "R**T*R = A**T*A")
   end subroutine test_geqrf

   subroutine test_trtri(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: T(n, n), x(start + ld*n), inverse(n, n)
      integer(default_int) :: info
      integer :: j

      call make_general(T)
      do j = 1, n
         T(j + 1:, j) = 0.0_dp
         T(j, j) = T(j, j) + 3.0_dp
      end do
      call embed(T, x)
      call pic_dtrtri_x("U", "N", n, x(start), ld, info)
      call extract(x, inverse)
      call check(error, info == 0 .and. departure_from_unit(matmul(T, inverse)) < tol)
   end subroutine test_trtri

   subroutine test_sygst(error)
      !! B = 4 times the unit matrix: the problem scales by 1/4
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: A(n, n), B(n, n), x(start + ld*n), w(n), reference(n)
      integer(default_int) :: info
      integer :: i

      call make_positive(A)
      B = 0.0_dp
      do i = 1, n
         B(i, i) = 4.0_dp
      end do
      call pic_dpotrf_x("U", n, B(1, 1), n, info)
      call embed(A, x)
      call pic_dsygst_x(one, "U", n, x(start), ld, B(1, 1), n, info)
      call check(error, info == 0, "info")
      if (allocated(error)) return
      call pic_dsyev_x("N", "U", n, x(start), ld, w(1), info)
      call pic_dsyev_x("N", "U", n, A(1, 1), n, reference(1), info)
      call check(error, maxval(abs(w - reference/4.0_dp)) < tol, "eigenvalues")
   end subroutine test_sygst

   subroutine test_single(error)
      type(error_type), allocatable, intent(out) :: error
      real(sp), parameter :: loose = 1.0e-5_sp
      real(sp) :: A(2, 2), F(2, 2), U(2, 2), VT(2, 2), w(2), wi(2), b(2, 1)
      complex(sp) :: Z(2, 2)
      integer(default_int) :: info

      A = reshape([2.0_sp, 1.0_sp, 1.0_sp, 2.0_sp], [2, 2])
      F = A
      call pic_syev_x("V", "U", two, F, two, w, info)
      call check(error, all(abs(w - [1.0_sp, 3.0_sp]) < loose), "syev_x")
      if (allocated(error)) return
      F = A
      call pic_syevd_x("N", "U", two, F, two, w, info)
      call check(error, all(abs(w - [1.0_sp, 3.0_sp]) < loose), "syevd_x")
      if (allocated(error)) return
      Z = cmplx(A, 0.0_sp, kind=sp)
      call pic_heev_x("N", "U", two, Z, two, w, info)
      call check(error, all(abs(w - [1.0_sp, 3.0_sp]) < loose), "heev_x")
      if (allocated(error)) return
      F = A
      call pic_gesvd_x("A", "A", two, two, F, two, w, U, two, VT, two, info)
      call check(error, all(abs(w - [3.0_sp, 1.0_sp]) < loose), "gesvd_x")
      if (allocated(error)) return
      F = A
      call pic_geev_x("N", "V", two, F, two, w, wi, VT, two, U, two, info)
      call check(error, abs(sum(w) - 4.0_sp) < loose .and. all(abs(wi) < loose), "geev_x")
      if (allocated(error)) return
      F = A
      b(:, 1) = [4.0_sp, 5.0_sp]
      call pic_gels_x("N", two, two, one, F, two, b, two, info)
      call check(error, all(abs(b(:, 1) - [1.0_sp, 2.0_sp]) < loose), "gels_x")
      if (allocated(error)) return
      F = A
      call pic_geqrf_x(two, two, F, two, w, info)
      call check(error, abs(abs(F(1, 1)) - sqrt(5.0_sp)) < loose, "geqrf_x")
      if (allocated(error)) return
      F = A
      call pic_trtri_x("U", "N", two, F, two, info)
      call check(error, abs(F(1, 2) + 0.25_sp) < loose, "trtri_x")
      if (allocated(error)) return
      F = A
      U = reshape([2.0_sp, 0.0_sp, 0.0_sp, 2.0_sp], [2, 2])
      call pic_sygst_x(one, "U", two, F, two, U, two, info)
      call check(error, abs(F(1, 2) - 0.25_sp) < loose, "sygst_x")
   end subroutine test_single

end module test_pic_lapack_interfaces_eigen_x
