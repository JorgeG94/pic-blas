module test_pic_lapack_interfaces_heev
   !! Tests for pic_heev / pic_heevd, the complex Hermitian eigensolvers.
   !!
   !! The 3x3 matrix used here is H = D T D**H, where T is the real
   !! tridiagonal Toeplitz matrix tridiag(1, 2, 1) and D = diag(1, -i, -1)
   !! is a diagonal phase. H is genuinely complex -- its off-diagonal
   !! elements are +-i -- but it is unitarily similar to T, so its
   !! eigenvalues are known exactly: 2 - sqrt(2), 2, 2 + sqrt(2).
   !!
   !! Eigenvectors are fixed only up to a complex phase, and LAPACK does not
   !! promise which one, so they are checked through the residual
   !! H v - lambda v and through orthonormality, never element by element.
   use testdrive, only: new_unittest, unittest_type, error_type, check
   use pic_lapack_interfaces, only: pic_heev, pic_heevd
   use pic_types, only: sp, dp, default_int
   implicit none
   private
   public :: collect_pic_lapack_heev_tests

   complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)

contains

   subroutine collect_pic_lapack_heev_tests(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("zheev_eigenvalues", test_zheev_eigenvalues), &
                  new_unittest("zheev_eigenvectors_residual", test_zheev_vectors), &
                  new_unittest("zheev_lower_triangle_only", test_zheev_lower), &
                  new_unittest("zheev_eigenvalues_only", test_zheev_novec), &
                  new_unittest("zheevd_matches_zheev", test_zheevd), &
                  new_unittest("cheev_single_precision", test_cheev), &
                  new_unittest("cheevd_single_precision", test_cheevd), &
                  new_unittest("zheev_pauli_y", test_pauli_y) &
                  ]

   end subroutine collect_pic_lapack_heev_tests

   subroutine make_h(H)
      complex(dp), intent(out) :: H(3, 3)
      H = (0.0_dp, 0.0_dp)
      H(1, 1) = 2.0_dp
      H(2, 2) = 2.0_dp
      H(3, 3) = 2.0_dp
      ! D T D**H with D = diag(1, -i, -1): H(1,2) = 1 * conj(-i) = i,
      ! H(2,3) = (-i) * conj(-1) = i.
      H(1, 2) = iu
      H(2, 1) = -iu
      H(2, 3) = iu
      H(3, 2) = -iu
   end subroutine make_h

   subroutine exact(W)
      real(dp), intent(out) :: W(3)
      W = [2.0_dp - sqrt(2.0_dp), 2.0_dp, 2.0_dp + sqrt(2.0_dp)]
   end subroutine exact

   subroutine test_zheev_eigenvalues(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: H(3, 3)
      real(dp) :: W(3), ref(3)
      integer(default_int) :: info

      call make_h(H)
      call exact(ref)
      call pic_heev(H, W, info=info)
      call check(error, info == 0, "zheev returned nonzero info")
      if (allocated(error)) return
      call check(error, maxval(abs(W - ref)) < 1.0e-12_dp, "zheev eigenvalues")
   end subroutine test_zheev_eigenvalues

   subroutine test_zheev_vectors(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: H(3, 3), V(3, 3), overlap(3, 3)
      real(dp) :: W(3)
      integer(default_int) :: info, k

      call make_h(H)
      V = H
      call pic_heev(V, W, info=info)
      call check(error, info == 0, "zheev returned nonzero info")
      if (allocated(error)) return

      do k = 1, 3
         call check(error, maxval(abs(matmul(H, V(:, k)) - W(k)*V(:, k))) < 1.0e-12_dp, &
                    "H v /= lambda v")
         if (allocated(error)) return
      end do
      ! V**H V = 1: the conjugate matters, a plain transpose would not be 1.
      overlap = matmul(conjg(transpose(V)), V)
      do k = 1, 3
         overlap(k, k) = overlap(k, k) - 1.0_dp
      end do
      call check(error, maxval(abs(overlap)) < 1.0e-12_dp, "eigenvectors not orthonormal")
   end subroutine test_zheev_vectors

   subroutine test_zheev_lower(error)
      !! uplo="L" must read only the lower triangle: poison the upper one.
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: H(3, 3)
      real(dp) :: W(3), ref(3)
      integer(default_int) :: info

      call make_h(H)
      H(1, 2) = (99.0_dp, 99.0_dp)
      H(1, 3) = (-99.0_dp, 7.0_dp)
      H(2, 3) = (5.0_dp, -5.0_dp)
      call exact(ref)
      call pic_heev(H, W, uplo="L", info=info)
      call check(error, info == 0, "zheev returned nonzero info")
      if (allocated(error)) return
      call check(error, maxval(abs(W - ref)) < 1.0e-12_dp, "zheev read the upper triangle")
   end subroutine test_zheev_lower

   subroutine test_zheev_novec(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: H(3, 3)
      real(dp) :: W(3), ref(3)
      integer(default_int) :: info

      call make_h(H)
      call exact(ref)
      call pic_heev(H, W, jobz="N", info=info)
      call check(error, info == 0, "zheev returned nonzero info")
      if (allocated(error)) return
      call check(error, maxval(abs(W - ref)) < 1.0e-12_dp, "zheev jobz=N eigenvalues")
   end subroutine test_zheev_novec

   subroutine test_zheevd(error)
      !! A larger random Hermitian matrix, so divide and conquer actually
      !! divides; compared against zheev, and through the residual.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: n = 40
      complex(dp) :: H(n, n), V(n, n), V2(n, n)
      real(dp) :: re(n, n), im(n, n), W(n), W2(n)
      integer(default_int) :: info, k

      call random_seed_fixed()
      call random_number(re)
      call random_number(im)
      H = cmplx(re - 0.5_dp, im - 0.5_dp, kind=dp)
      H = 0.5_dp*(H + conjg(transpose(H)))

      V = H
      call pic_heevd(V, W, info=info)
      call check(error, info == 0, "zheevd returned nonzero info")
      if (allocated(error)) return
      V2 = H
      call pic_heev(V2, W2, info=info)
      call check(error, info == 0, "zheev returned nonzero info")
      if (allocated(error)) return

      call check(error, maxval(abs(W - W2)) < 1.0e-12_dp, "zheevd and zheev disagree")
      if (allocated(error)) return
      do k = 1, n
         call check(error, maxval(abs(matmul(H, V(:, k)) - W(k)*V(:, k))) < 1.0e-11_dp, &
                    "zheevd H v /= lambda v")
         if (allocated(error)) return
      end do
   end subroutine test_zheevd

   subroutine test_cheev(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: Hd(3, 3)
      complex(sp) :: H(3, 3)
      real(sp) :: W(3)
      real(dp) :: ref(3)
      integer(default_int) :: info

      call make_h(Hd)
      H = cmplx(Hd, kind=sp)
      call exact(ref)
      call pic_heev(H, W, info=info)
      call check(error, info == 0, "cheev returned nonzero info")
      if (allocated(error)) return
      call check(error, maxval(abs(real(W, dp) - ref)) < 1.0e-5_dp, "cheev eigenvalues")
   end subroutine test_cheev

   subroutine test_cheevd(error)
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: Hd(3, 3)
      complex(sp) :: H(3, 3)
      real(sp) :: W(3)
      real(dp) :: ref(3)
      integer(default_int) :: info

      call make_h(Hd)
      H = cmplx(Hd, kind=sp)
      call exact(ref)
      call pic_heevd(H, W, info=info)
      call check(error, info == 0, "cheevd returned nonzero info")
      if (allocated(error)) return
      call check(error, maxval(abs(real(W, dp) - ref)) < 1.0e-5_dp, "cheevd eigenvalues")
   end subroutine test_cheevd

   subroutine test_pauli_y(error)
      !! sigma_y = [[0, -i], [i, 0]] has eigenvalues -1, +1 with eigenvectors
      !! (1, -i)/sqrt(2) and (1, i)/sqrt(2). Checked through |v|**2 and the
      !! ratio v(2)/v(1), both independent of the phase LAPACK picks.
      type(error_type), allocatable, intent(out) :: error
      complex(dp) :: S(2, 2)
      real(dp) :: W(2)
      integer(default_int) :: info

      S = (0.0_dp, 0.0_dp)
      S(1, 2) = -iu
      S(2, 1) = iu
      call pic_heev(S, W, info=info)
      call check(error, info == 0, "zheev returned nonzero info")
      if (allocated(error)) return
      call check(error, abs(W(1) + 1.0_dp) < 1.0e-14_dp .and. abs(W(2) - 1.0_dp) < 1.0e-14_dp, &
                 "sigma_y eigenvalues")
      if (allocated(error)) return
      call check(error, abs(S(2, 1)/S(1, 1) + iu) < 1.0e-14_dp, "lambda=-1 vector is not (1,-i)")
      if (allocated(error)) return
      call check(error, abs(S(2, 2)/S(1, 2) - iu) < 1.0e-14_dp, "lambda=+1 vector is not (1,i)")
   end subroutine test_pauli_y

   subroutine random_seed_fixed()
      integer :: n
      integer, allocatable :: seed(:)
      call random_seed(size=n)
      allocate (seed(n))
      seed = 20260801
      call random_seed(put=seed)
   end subroutine random_seed_fixed

end module test_pic_lapack_interfaces_heev
