! SPDX-License-Identifier: MIT
! Copyright (c) 2025 Jorge Luis Galvez Vallejo
!! This file contains the interfaces for LAPACK eigenvalue and SVD routines
!! Following the same pattern as pic_blas_interfaces.F90

module pic_lapack_interfaces
   !! pic_lapack_interfaces.F90 provides the interfaces for LAPACK routines
   !! the idea is to have a two level interface, first pic_lapack_xyz which
   !! is the way programmers will use LAPACK, it'll do some checks and then
   !! call the "overloaded" LAPACK interfaces to call the correct routine
   use pic_types, only: sp, dp, default_int
   implicit none
   private

   !> Size dispatch for UNPACK. Three regimes, each measured against the
   !> obvious interleaved loop -- the one LAPACK does not provide and every
   !> legacy code writes by hand, storing A(i,j) and A(j,i) in the same
   !> iteration. All figures are single-threaded gfortran -O2, which is how
   !> this library is normally built.
   !>
   !>   n < 56     nothing beats the loop itself. It is two stores per
   !>              element running at about one store per cycle, which is the
   !>              store port's limit, so there is no headroom to trade.
   !>              Eight variants were tried: unrolling two columns at a time
   !>              (0.93-1.01x), filling rows before mirroring (0.86-0.99x),
   !>              walking the destination column (0.44-0.61x) and tiling the
   !>              mirror (0.40-0.60x), the last two because a loop nest costs
   !>              more than a 16x16 matrix is worth. So this range runs the
   !>              same loop, and the only thing that matters here is not
   !>              spending anything around it -- see the note on the diagonal
   !>              in the small branch below.
   !>
   !>   n < 2560   walk the destination column instead of the source triangle.
   !>              Every store is then contiguous and only the load is
   !>              strided, which the prefetcher handles far better than a
   !>              scattered store handles anything. 1.1x at n=56, 1.6x at
   !>              64-96, 4.5x at 128, 8.5x at 256, 11.0x at 512, 10.4x at
   !>              1024, 7.0x at 2048.
   !>
   !>   otherwise  fill the stored triangle contiguously, then mirror it
   !>              in tiles. Past about 2560 the column walk's strided load
   !>              spans more than cache can hold and decays -- 3.1x at 4096,
   !>              2.6x at 6144 -- while this holds 4.1-4.9x.
   !>
   !> Block size for the mirror. 8 doubles is one 64-byte cache line, so an
   !> 8x8 tile fills each line of the transposed stream completely before it
   !> can be evicted. Measured against 16/24/32/48/64/128/256 at n from 256 to
   !> 4096: 8 wins at every size, and the penalty for getting this wrong is
   !> large -- 128 gives only 1.03x where 8 gives 2.6x.
   integer, parameter, private :: unpack_small_max = 56
   integer, parameter, private :: unpack_colwise_max = 2560
   integer, parameter, private :: unpack_nb = 8

   !> Threading pays only well above the serial crossovers, and pic is
   !> usually built without OpenMP, so the serial paths above are what
   !> normally runs. Applied through the if() clause so there is one code
   !> path rather than two, and so it degrades to a comment without -fopenmp.
   integer, parameter, private :: unpack_par_min = 256

   ! Public overloaded interfaces
   public :: pic_syev, pic_syevd, pic_gesvd
   public :: pic_heev, pic_heevd
   public :: pic_tpttr, pic_trttp, pic_unpack, pic_unpack_x
   public :: pic_getrf, pic_getrs, pic_getri, pic_gecon
   public :: pic_potrf
   ! The same with explicit dimensions, and their specific names for calls that
   ! pass an array element
   public :: pic_getrf_x, pic_getrs_x, pic_getri_x, pic_gecon_x
   public :: pic_potrf_x, pic_pptrf_x, pic_pptrs_x
   public :: pic_sgetrf_x, pic_dgetrf_x, pic_sgetrs_x, pic_dgetrs_x
   public :: pic_sgetri_x, pic_dgetri_x, pic_sgecon_x, pic_dgecon_x
   public :: pic_spotrf_x, pic_dpotrf_x, pic_spptrf_x, pic_dpptrf_x
   public :: pic_spptrs_x, pic_dpptrs_x
   public :: pic_syev_x, pic_syevd_x, pic_gesvd_x, pic_geev_x, pic_gels_x, pic_geqrf_x, pic_trtri_x
   public :: pic_sygst_x, pic_heev_x
   public :: pic_ssyev_x, pic_dsyev_x, pic_ssyevd_x, pic_dsyevd_x, pic_sgesvd_x, pic_dgesvd_x
   public :: pic_sgeev_x, pic_dgeev_x, pic_sgels_x, pic_dgels_x, pic_sgeqrf_x, pic_dgeqrf_x
   public :: pic_strtri_x, pic_dtrtri_x, pic_ssygst_x, pic_dsygst_x, pic_cheev_x, pic_zheev_x

   interface pic_syev
      !! General interface for LAPACK SYEV routines (symmetric eigenvalue problem)
      !!
      !! Usage: call pic_syev(A, W, [optional] jobz, [optional] uplo, [optional] info)
      !!
      !! where A is a symmetric matrix, W is the output eigenvalue array.
      !! If jobz='V' (default), A is overwritten with eigenvectors on output.
      !! If jobz='N', only eigenvalues are computed.
      !! uplo='U' (default) means upper triangle of A is stored.
      !!
      module procedure :: pic_ssyev
      module procedure :: pic_dsyev
   end interface pic_syev

   interface pic_syevd
      !! General interface for LAPACK SYEVD routines (divide-and-conquer eigenvalue)
      !!
      !! Usage: call pic_syevd(A, W, [optional] jobz, [optional] uplo, [optional] info)
      !!
      !! Same as pic_syev but uses divide-and-conquer algorithm.
      !! Faster for large matrices but uses more memory.
      !!
      module procedure :: pic_ssyevd
      module procedure :: pic_dsyevd
   end interface pic_syevd

   interface pic_gesvd
      !! General interface for LAPACK GESVD routines (singular value decomposition)
      !!
      !! Usage: call pic_gesvd(A, S, [optional] U, [optional] VT, [optional] jobu, [optional] jobvt, [optional] info)
      !!
      !! Computes the SVD of A: A = U * SIGMA * VT
      !! where S contains the singular values (diagonal of SIGMA).
      !! A is destroyed on output. U and VT are optional outputs.
      !!
      module procedure :: pic_sgesvd
      module procedure :: pic_dgesvd
   end interface pic_gesvd

   interface pic_heev
      !! Hermitian eigenvalue problem, the complex counterpart of pic_syev
      !!
      !! Usage: call pic_heev(A, W, [jobz], [uplo], [info])
      !!
      !! A is complex and Hermitian; only the triangle named by uplo is read.
      !! W is real and returned in ascending order. With jobz="V" (the
      !! default) the columns of A are overwritten by the orthonormal
      !! eigenvectors; with jobz="N" A is destroyed.
      !!
      !! Each eigenvector is fixed only up to a complex phase, and LAPACK's
      !! choice of phase is not part of its contract: compare eigenvectors
      !! through quantities that do not depend on it, |v_i|**2 or a projector.
      module procedure :: pic_cheev
      module procedure :: pic_zheev
   end interface pic_heev

   interface pic_heevd
      !! Hermitian divide-and-conquer eigenvalue problem, the complex
      !! counterpart of pic_syevd
      !!
      !! Usage: call pic_heevd(A, W, [jobz], [uplo], [info])
      !!
      !! Same arguments and results as pic_heev.
      module procedure :: pic_cheevd
      module procedure :: pic_zheevd
   end interface pic_heevd

   interface pic_tpttr
      !! packed triangular storage -> full storage
      !!
      !! Usage: call pic_tpttr(AP, A, [uplo], [info])
      !!
      !! Note what this does *not* do: it writes only the triangle named by
      !! uplo, and leaves the rest of A alone. It does not mirror into a full
      !! symmetric matrix.
      !!
      !! That is usually what you want. Code that unpacks a symmetric matrix
      !! and mirrors it is generally doing so because the next call is a GEMM,
      !! which needs every element. Reach for pic_symm, pic_syrk or pic_syr2k
      !! instead and only one triangle is ever read, so the mirror is wasted
      !! work on top of a multiply that was already doing twice what it needed.
      module procedure :: pic_stpttr
      module procedure :: pic_dtpttr
   end interface pic_tpttr

   interface pic_trttp
      !! full storage -> packed triangular storage
      !!
      !! Usage: call pic_trttp(A, AP, [uplo], [info])
      !!
      !! The inverse of pic_tpttr; reads the uplo triangle of A.
      module procedure :: pic_strttp
      module procedure :: pic_dtrttp
   end interface pic_trttp

   interface pic_unpack
      !! packed triangular storage -> a *full* matrix, mirrored
      !!
      !! Usage: call pic_unpack(AP, A, [mode], [uplo], [nb])
      !!
      !!   mode "S"  symmetric:     A(j,i) =  A(i,j)
      !!   mode "A"  antisymmetric: A(j,i) = -A(i,j), diagonal zeroed
      !!
      !! LAPACK has no equivalent -- TPTTR fills one triangle and stops, which
      !! is the right thing when the result feeds SYMM/SYRK/SYR2K. This is for
      !! the cases that genuinely need every element, and for the
      !! antisymmetric case, which has no packed BLAS operation at all.
      !!
      !! Dispatches on n across three regimes; see unpack_small_max for what
      !! each does and what it was measured at. Against the loop it replaces,
      !! serial: parity to n=48, then 1.1x at 56, 1.6x at 64-96, 4.5x at 128,
      !! 8.5x at 256, 11.0x at 512, 10.4x at 1024, 4.1x at 4096.
      !!
      !! At n below about 32 the array descriptors this interface builds cost
      !! more than the kernel does, and it runs at 0.7-0.97x. pic_unpack_x
      !! takes explicit dimensions instead and holds 0.93x at n=4 and 1.0x
      !! from n=8; call that one from a loop over small blocks.
      module procedure :: pic_sunpack
      module procedure :: pic_dunpack
   end interface pic_unpack

   interface pic_unpack_x
      !! pic_unpack with explicit dimensions, in the shape the BLAS uses
      !!
      !! Usage: call pic_unpack_x(n, AP, A, lda, mode, uplo, [nb])
      !!
      !! Same operation and same size dispatch, but order and leading
      !! dimension are passed and nothing is optional, so no array descriptor
      !! is built at the call. Worth about 5 ns a call, which matters only
      !! when n is small enough for that to be a large share of the work: at
      !! n=4 it is the difference between 0.69x and 0.93x, and by n=64 the
      !! two are indistinguishable.
      module procedure :: pic_sunpack_x
      module procedure :: pic_dunpack_x
   end interface pic_unpack_x

   interface pic_getrf
      !! LU factorisation with partial pivoting: A = P*L*U
      !!
      !! Usage: call pic_getrf(A, ipiv, [info])
      !!
      !! A is overwritten by L and U; the unit diagonal of L is not stored.
      !! ipiv(i) is the row interchanged with row i.
      !!
      !! Note for anyone replacing LINPACK's DGEFA with this: DGEFA stores the
      !! *negated* multipliers in L, because it forms -1/pivot and scales.
      !! LAPACK stores them unnegated. The factorisations are otherwise the
      !! same and U is identical, but any routine that reads the factored
      !! array -- a solve, an inverse, a determinant -- has to be moved at the
      !! same time or it will read L with the wrong sign and fail silently.
      module procedure :: pic_sgetrf
      module procedure :: pic_dgetrf
      module procedure :: pic_cgetrf
      module procedure :: pic_zgetrf
   end interface pic_getrf

   interface pic_potrf
      !! Cholesky factorisation of a symmetric positive definite matrix
      !!
      !! Usage: call pic_potrf(A, [uplo], [info])
      !!
      !! A is overwritten by the requested triangle of its factor: U with
      !! A = U**T*U for uplo="U", L with A = L*L**T for uplo="L". The other
      !! triangle is left as it was -- LAPACK neither reads nor writes it.
      !!
      !! **`info` is a result, not only an error.** A positive value says the
      !! leading minor of that order is not positive definite, which for a
      !! matrix that should be is the useful signal that it has gone singular.
      !! Callers that can fall back on something slower and more forgiving --
      !! an eigendecomposition, typically -- want to branch on it rather than
      !! stop. Pass `info` and check it; without it a failed factorisation is
      !! silent and A is left partly overwritten.
      !!
      !! For complex A the matrix must be Hermitian positive definite, and the
      !! factor is A = U**H*U or A = L*L**H.
      module procedure :: pic_spotrf
      module procedure :: pic_dpotrf
      module procedure :: pic_cpotrf
      module procedure :: pic_zpotrf
   end interface pic_potrf

   interface pic_getrs
      !! solve A*X = B or A**T*X = B from the factors pic_getrf produced
      !!
      !! Usage: call pic_getrs(A, ipiv, B, [trans], [info])
      !!
      !! For complex A, trans="C" solves A**H*X = B; trans="T" is the plain
      !! transpose, without conjugation.
      module procedure :: pic_sgetrs
      module procedure :: pic_dgetrs
      module procedure :: pic_cgetrs
      module procedure :: pic_zgetrs
   end interface pic_getrs

   interface pic_getri
      !! invert a matrix from the factors pic_getrf produced, in place
      !!
      !! Usage: call pic_getri(A, ipiv, [info])
      !!
      !! There is no LAPACK determinant routine. The determinant is the
      !! product of U's diagonal times the sign of the pivot permutation, and
      !! U is the same whichever way L was signed, so a caller computing it
      !! from the factored array needs no change.
      module procedure :: pic_sgetri
      module procedure :: pic_dgetri
      module procedure :: pic_cgetri
      module procedure :: pic_zgetri
   end interface pic_getri

   interface pic_gecon
      !! estimate the reciprocal condition number from pic_getrf's factors
      !!
      !! Usage: call pic_gecon(A, anorm, rcond, [norm], [info])
      !!
      !! anorm must be the norm of the *original* matrix, in the same norm as
      !! the -norm- argument, taken before it was factorised.
      module procedure :: pic_sgecon
      module procedure :: pic_dgecon
   end interface pic_gecon

   interface pic_getrf_x
      !! GETRF with explicit dimensions
      !!
      !! Usage: call pic_getrf_x(m, n, A, lda, ipiv, info)
      !!
      !! For a matrix that is a piece of a larger array. As with the _x entries
      !! of pic_blas_interfaces, a call that passes an array element has to name
      !! the specific procedure, pic_dgetrf_x.
      module procedure :: pic_sgetrf_x
      module procedure :: pic_dgetrf_x
   end interface pic_getrf_x

   interface pic_getrs_x
      !! GETRS with explicit dimensions
      !!
      !! Usage: call pic_getrs_x(trans, n, nrhs, A, lda, ipiv, B, ldb, info)
      module procedure :: pic_sgetrs_x
      module procedure :: pic_dgetrs_x
   end interface pic_getrs_x

   interface pic_getri_x
      !! GETRI with explicit dimensions; the work space is allocated here
      !!
      !! Usage: call pic_getri_x(n, A, lda, ipiv, info)
      module procedure :: pic_sgetri_x
      module procedure :: pic_dgetri_x
   end interface pic_getri_x

   interface pic_gecon_x
      !! GECON with explicit dimensions; the work space is allocated here
      !!
      !! Usage: call pic_gecon_x(norm, n, A, lda, anorm, rcond, info)
      module procedure :: pic_sgecon_x
      module procedure :: pic_dgecon_x
   end interface pic_gecon_x

   interface pic_potrf_x
      !! POTRF with explicit dimensions
      !!
      !! Usage: call pic_potrf_x(uplo, n, A, lda, info)
      module procedure :: pic_spotrf_x
      module procedure :: pic_dpotrf_x
   end interface pic_potrf_x

   interface pic_pptrf_x
      !! Cholesky factorisation of a symmetric positive definite matrix in
      !! packed storage
      !!
      !! Usage: call pic_pptrf_x(uplo, n, AP, info)
      !!
      !! AP is overwritten by the factor, U or L as in pic_potrf. info > 0 is the
      !! order of the leading minor that is not positive definite.
      module procedure :: pic_spptrf_x
      module procedure :: pic_dpptrf_x
   end interface pic_pptrf_x

   interface pic_pptrs_x
      !! solve A*X = B from the factor pic_pptrf_x produced
      !!
      !! Usage: call pic_pptrs_x(uplo, n, nrhs, AP, B, ldb, info)
      module procedure :: pic_spptrs_x
      module procedure :: pic_dpptrs_x
   end interface pic_pptrs_x

   interface pic_syev_x
      !! SYEV with explicit dimensions: eigenvalues and eigenvectors of a symmetric matrix
      !!
      !! Usage: call pic_syev_x(jobz, uplo, n, A, lda, w, info)
      module procedure :: pic_ssyev_x
      module procedure :: pic_dsyev_x
   end interface pic_syev_x

   interface pic_syevd_x
      !! SYEVD with explicit dimensions: as pic_syev_x, by divide and conquer
      !!
      !! Usage: call pic_syevd_x(jobz, uplo, n, A, lda, w, info)
      module procedure :: pic_ssyevd_x
      module procedure :: pic_dsyevd_x
   end interface pic_syevd_x

   interface pic_gesvd_x
      !! GESVD with explicit dimensions: singular value decomposition A = U*SIGMA*VT
      !!
      !! Usage: call pic_gesvd_x(jobu, jobvt, m, n, A, lda, s, U, ldu, VT, ldvt, info)
      module procedure :: pic_sgesvd_x
      module procedure :: pic_dgesvd_x
   end interface pic_gesvd_x

   interface pic_geev_x
      !! GEEV with explicit dimensions: eigenvalues and eigenvectors of a general matrix
      !!
      !! Usage: call pic_geev_x(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, info)
      module procedure :: pic_sgeev_x
      module procedure :: pic_dgeev_x
   end interface pic_geev_x

   interface pic_gels_x
      !! GELS with explicit dimensions: least squares solution of A*X = B, by QR or LQ
      !!
      !! Usage: call pic_gels_x(trans, m, n, nrhs, A, lda, B, ldb, info)
      module procedure :: pic_sgels_x
      module procedure :: pic_dgels_x
   end interface pic_gels_x

   interface pic_geqrf_x
      !! GEQRF with explicit dimensions: QR factorisation
      !!
      !! Usage: call pic_geqrf_x(m, n, A, lda, tau, info)
      module procedure :: pic_sgeqrf_x
      module procedure :: pic_dgeqrf_x
   end interface pic_geqrf_x

   interface pic_trtri_x
      !! TRTRI with explicit dimensions: inverse of a triangular matrix
      !!
      !! Usage: call pic_trtri_x(uplo, diag, n, A, lda, info)
      module procedure :: pic_strtri_x
      module procedure :: pic_dtrtri_x
   end interface pic_trtri_x

   interface pic_sygst_x
      !! SYGST with explicit dimensions: reduce A*x = w*B*x to standard form, with the Cholesky factor of B
      !!
      !! Usage: call pic_sygst_x(itype, uplo, n, A, lda, B, ldb, info)
      module procedure :: pic_ssygst_x
      module procedure :: pic_dsygst_x
   end interface pic_sygst_x

   interface pic_heev_x
      !! HEEV with explicit dimensions: eigenvalues and eigenvectors of a Hermitian matrix
      !!
      !! Usage: call pic_heev_x(jobz, uplo, n, A, lda, w, info)
      module procedure :: pic_cheev_x
      module procedure :: pic_zheev_x
   end interface pic_heev_x

   interface lapack_geev
      !! Explicit interface for LAPACK GEEV routines
      subroutine sgeev(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, work, lwork, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: jobvl, jobvr
         integer(default_int), intent(in) :: n, lda, ldvl, ldvr
         real(sp), intent(inout) :: A(lda, *)
         real(sp), intent(out) :: wr(*), wi(*)
         real(sp), intent(inout) :: VL(ldvl, *), VR(ldvr, *)
         real(sp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine sgeev
      subroutine dgeev(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, work, lwork, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: jobvl, jobvr
         integer(default_int), intent(in) :: n, lda, ldvl, ldvr
         real(dp), intent(inout) :: A(lda, *)
         real(dp), intent(out) :: wr(*), wi(*)
         real(dp), intent(inout) :: VL(ldvl, *), VR(ldvr, *)
         real(dp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine dgeev
   end interface lapack_geev

   interface lapack_gels
      !! Explicit interface for LAPACK GELS routines
      subroutine sgels(trans, m, n, nrhs, A, lda, B, ldb, work, lwork, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: trans
         integer(default_int), intent(in) :: m, n, nrhs, lda, ldb
         real(sp), intent(inout) :: A(lda, *)
         real(sp), intent(inout) :: B(ldb, *)
         real(sp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine sgels
      subroutine dgels(trans, m, n, nrhs, A, lda, B, ldb, work, lwork, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: trans
         integer(default_int), intent(in) :: m, n, nrhs, lda, ldb
         real(dp), intent(inout) :: A(lda, *)
         real(dp), intent(inout) :: B(ldb, *)
         real(dp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine dgels
   end interface lapack_gels

   interface lapack_geqrf
      !! Explicit interface for LAPACK GEQRF routines
      subroutine sgeqrf(m, n, A, lda, tau, work, lwork, info)
         import :: sp, default_int
         implicit none
         integer(default_int), intent(in) :: m, n, lda
         real(sp), intent(inout) :: A(lda, *)
         real(sp), intent(out) :: tau(*)
         real(sp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine sgeqrf
      subroutine dgeqrf(m, n, A, lda, tau, work, lwork, info)
         import :: dp, default_int
         implicit none
         integer(default_int), intent(in) :: m, n, lda
         real(dp), intent(inout) :: A(lda, *)
         real(dp), intent(out) :: tau(*)
         real(dp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine dgeqrf
   end interface lapack_geqrf

   interface lapack_trtri
      !! Explicit interface for LAPACK TRTRI routines
      subroutine strtri(uplo, diag, n, A, lda, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: uplo, diag
         integer(default_int), intent(in) :: n, lda
         real(sp), intent(inout) :: A(lda, *)
         integer(default_int), intent(out) :: info
      end subroutine strtri
      subroutine dtrtri(uplo, diag, n, A, lda, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: uplo, diag
         integer(default_int), intent(in) :: n, lda
         real(dp), intent(inout) :: A(lda, *)
         integer(default_int), intent(out) :: info
      end subroutine dtrtri
   end interface lapack_trtri

   interface lapack_sygst
      !! Explicit interface for LAPACK SYGST routines
      subroutine ssygst(itype, uplo, n, A, lda, B, ldb, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: itype, n, lda, ldb
         real(sp), intent(inout) :: A(lda, *)
         real(sp), intent(in) :: B(ldb, *)
         integer(default_int), intent(out) :: info
      end subroutine ssygst
      subroutine dsygst(itype, uplo, n, A, lda, B, ldb, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: itype, n, lda, ldb
         real(dp), intent(inout) :: A(lda, *)
         real(dp), intent(in) :: B(ldb, *)
         integer(default_int), intent(out) :: info
      end subroutine dsygst
   end interface lapack_sygst

   interface lapack_pptrf
      !! Explicit interface for LAPACK PPTRF routines
      subroutine spptrf(uplo, n, ap, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         real(sp), intent(inout) :: ap(*)
         integer(default_int), intent(out) :: info
      end subroutine spptrf
      subroutine dpptrf(uplo, n, ap, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         real(dp), intent(inout) :: ap(*)
         integer(default_int), intent(out) :: info
      end subroutine dpptrf
   end interface lapack_pptrf

   interface lapack_pptrs
      !! Explicit interface for LAPACK PPTRS routines
      subroutine spptrs(uplo, n, nrhs, ap, b, ldb, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n, nrhs, ldb
         real(sp), intent(in) :: ap(*)
         real(sp), intent(inout) :: b(ldb, *)
         integer(default_int), intent(out) :: info
      end subroutine spptrs
      subroutine dpptrs(uplo, n, nrhs, ap, b, ldb, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n, nrhs, ldb
         real(dp), intent(in) :: ap(*)
         real(dp), intent(inout) :: b(ldb, *)
         integer(default_int), intent(out) :: info
      end subroutine dpptrs
   end interface lapack_pptrs

   interface lapack_getrf
      !! Explicit interface for LAPACK GETRF routines
      subroutine sgetrf(m, n, a, lda, ipiv, info)
         import :: sp, default_int
         implicit none
         integer(default_int), intent(in) :: m, n, lda
         real(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: ipiv(*)
         integer(default_int), intent(out) :: info
      end subroutine sgetrf
      subroutine dgetrf(m, n, a, lda, ipiv, info)
         import :: dp, default_int
         implicit none
         integer(default_int), intent(in) :: m, n, lda
         real(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: ipiv(*)
         integer(default_int), intent(out) :: info
      end subroutine dgetrf
      subroutine cgetrf(m, n, a, lda, ipiv, info)
         import :: sp, default_int
         implicit none
         integer(default_int), intent(in) :: m, n, lda
         complex(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: ipiv(*)
         integer(default_int), intent(out) :: info
      end subroutine cgetrf
      subroutine zgetrf(m, n, a, lda, ipiv, info)
         import :: dp, default_int
         implicit none
         integer(default_int), intent(in) :: m, n, lda
         complex(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: ipiv(*)
         integer(default_int), intent(out) :: info
      end subroutine zgetrf
   end interface lapack_getrf

   interface lapack_potrf
      !! Explicit interface for LAPACK POTRF routines
      subroutine spotrf(uplo, n, a, lda, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n, lda
         real(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: info
      end subroutine spotrf
      subroutine dpotrf(uplo, n, a, lda, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n, lda
         real(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: info
      end subroutine dpotrf
      subroutine cpotrf(uplo, n, a, lda, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n, lda
         complex(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: info
      end subroutine cpotrf
      subroutine zpotrf(uplo, n, a, lda, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n, lda
         complex(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: info
      end subroutine zpotrf
   end interface lapack_potrf

   interface lapack_getrs
      !! Explicit interface for LAPACK GETRS routines
      subroutine sgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: trans
         integer(default_int), intent(in) :: n, nrhs, lda, ldb
         real(sp), intent(in) :: a(lda, *)
         integer(default_int), intent(in) :: ipiv(*)
         real(sp), intent(inout) :: b(ldb, *)
         integer(default_int), intent(out) :: info
      end subroutine sgetrs
      subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: trans
         integer(default_int), intent(in) :: n, nrhs, lda, ldb
         real(dp), intent(in) :: a(lda, *)
         integer(default_int), intent(in) :: ipiv(*)
         real(dp), intent(inout) :: b(ldb, *)
         integer(default_int), intent(out) :: info
      end subroutine dgetrs
      subroutine cgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: trans
         integer(default_int), intent(in) :: n, nrhs, lda, ldb
         complex(sp), intent(in) :: a(lda, *)
         integer(default_int), intent(in) :: ipiv(*)
         complex(sp), intent(inout) :: b(ldb, *)
         integer(default_int), intent(out) :: info
      end subroutine cgetrs
      subroutine zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: trans
         integer(default_int), intent(in) :: n, nrhs, lda, ldb
         complex(dp), intent(in) :: a(lda, *)
         integer(default_int), intent(in) :: ipiv(*)
         complex(dp), intent(inout) :: b(ldb, *)
         integer(default_int), intent(out) :: info
      end subroutine zgetrs
   end interface lapack_getrs

   interface lapack_getri
      !! Explicit interface for LAPACK GETRI routines
      subroutine sgetri(n, a, lda, ipiv, work, lwork, info)
         import :: sp, default_int
         implicit none
         integer(default_int), intent(in) :: n, lda, lwork
         real(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: ipiv(*)
         real(sp), intent(out) :: work(*)
         integer(default_int), intent(out) :: info
      end subroutine sgetri
      subroutine dgetri(n, a, lda, ipiv, work, lwork, info)
         import :: dp, default_int
         implicit none
         integer(default_int), intent(in) :: n, lda, lwork
         real(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: ipiv(*)
         real(dp), intent(out) :: work(*)
         integer(default_int), intent(out) :: info
      end subroutine dgetri
      subroutine cgetri(n, a, lda, ipiv, work, lwork, info)
         import :: sp, default_int
         implicit none
         integer(default_int), intent(in) :: n, lda, lwork
         complex(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: ipiv(*)
         complex(sp), intent(out) :: work(*)
         integer(default_int), intent(out) :: info
      end subroutine cgetri
      subroutine zgetri(n, a, lda, ipiv, work, lwork, info)
         import :: dp, default_int
         implicit none
         integer(default_int), intent(in) :: n, lda, lwork
         complex(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: ipiv(*)
         complex(dp), intent(out) :: work(*)
         integer(default_int), intent(out) :: info
      end subroutine zgetri
   end interface lapack_getri

   interface lapack_gecon
      !! Explicit interface for LAPACK GECON routines
      subroutine sgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: norm
         integer(default_int), intent(in) :: n, lda
         real(sp), intent(in) :: a(lda, *)
         real(sp), intent(in) :: anorm
         real(sp), intent(out) :: rcond
         real(sp), intent(out) :: work(*)
         integer(default_int), intent(out) :: iwork(*)
         integer(default_int), intent(out) :: info
      end subroutine sgecon
      subroutine dgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: norm
         integer(default_int), intent(in) :: n, lda
         real(dp), intent(in) :: a(lda, *)
         real(dp), intent(in) :: anorm
         real(dp), intent(out) :: rcond
         real(dp), intent(out) :: work(*)
         integer(default_int), intent(out) :: iwork(*)
         integer(default_int), intent(out) :: info
      end subroutine dgecon
   end interface lapack_gecon

   ! Low-level LAPACK interfaces (not public)
   interface lapack_syev
      !! Explicit interface for LAPACK SYEV routines
      subroutine ssyev(jobz, uplo, n, a, lda, w, work, lwork, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: jobz
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         real(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: lda
         real(sp), intent(out) :: w(*)
         real(sp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine ssyev
      subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: jobz
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         real(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: lda
         real(dp), intent(out) :: w(*)
         real(dp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine dsyev
   end interface lapack_syev

   interface lapack_syevd
      !! Explicit interface for LAPACK SYEVD routines
      subroutine ssyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: jobz
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         real(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: lda
         real(sp), intent(out) :: w(*)
         real(sp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: iwork(*)
         integer(default_int), intent(in) :: liwork
         integer(default_int), intent(out) :: info
      end subroutine ssyevd
      subroutine dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: jobz
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         real(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: lda
         real(dp), intent(out) :: w(*)
         real(dp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: iwork(*)
         integer(default_int), intent(in) :: liwork
         integer(default_int), intent(out) :: info
      end subroutine dsyevd
   end interface lapack_syevd

   interface lapack_heev
      !! Explicit interface for LAPACK HEEV routines
      subroutine cheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: jobz
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         integer(default_int), intent(in) :: lda
         complex(sp), intent(inout) :: a(lda, *)
         real(sp), intent(out) :: w(*)
         complex(sp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         real(sp), intent(out) :: rwork(*)
         integer(default_int), intent(out) :: info
      end subroutine cheev
      subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: jobz
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         integer(default_int), intent(in) :: lda
         complex(dp), intent(inout) :: a(lda, *)
         real(dp), intent(out) :: w(*)
         complex(dp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         real(dp), intent(out) :: rwork(*)
         integer(default_int), intent(out) :: info
      end subroutine zheev
   end interface lapack_heev

   interface lapack_heevd
      !! Explicit interface for LAPACK HEEVD routines
      subroutine cheevd(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: jobz
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         integer(default_int), intent(in) :: lda
         complex(sp), intent(inout) :: a(lda, *)
         real(sp), intent(out) :: w(*)
         complex(sp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         real(sp), intent(out) :: rwork(*)
         integer(default_int), intent(in) :: lrwork
         integer(default_int), intent(out) :: iwork(*)
         integer(default_int), intent(in) :: liwork
         integer(default_int), intent(out) :: info
      end subroutine cheevd
      subroutine zheevd(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: jobz
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         integer(default_int), intent(in) :: lda
         complex(dp), intent(inout) :: a(lda, *)
         real(dp), intent(out) :: w(*)
         complex(dp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         real(dp), intent(out) :: rwork(*)
         integer(default_int), intent(in) :: lrwork
         integer(default_int), intent(out) :: iwork(*)
         integer(default_int), intent(in) :: liwork
         integer(default_int), intent(out) :: info
      end subroutine zheevd
   end interface lapack_heevd

   interface lapack_gesvd
      !! Explicit interface for LAPACK GESVD routines
      subroutine sgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: jobu
         character(len=1), intent(in) :: jobvt
         integer(default_int), intent(in) :: m
         integer(default_int), intent(in) :: n
         real(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: lda
         real(sp), intent(out) :: s(*)
         real(sp), intent(out) :: u(ldu, *)
         integer(default_int), intent(in) :: ldu
         real(sp), intent(out) :: vt(ldvt, *)
         integer(default_int), intent(in) :: ldvt
         real(sp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine sgesvd
      subroutine dgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: jobu
         character(len=1), intent(in) :: jobvt
         integer(default_int), intent(in) :: m
         integer(default_int), intent(in) :: n
         real(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(in) :: lda
         real(dp), intent(out) :: s(*)
         real(dp), intent(out) :: u(ldu, *)
         integer(default_int), intent(in) :: ldu
         real(dp), intent(out) :: vt(ldvt, *)
         integer(default_int), intent(in) :: ldvt
         real(dp), intent(out) :: work(*)
         integer(default_int), intent(in) :: lwork
         integer(default_int), intent(out) :: info
      end subroutine dgesvd
   end interface lapack_gesvd

   interface lapack_tpttr
      !! not a public interface, used internally by pic_tpttr
      pure subroutine stpttr(uplo, n, ap, a, lda, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         integer(default_int), intent(in) :: lda
         real(sp), intent(in) :: ap(*)
         real(sp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: info
      end subroutine stpttr
      pure subroutine dtpttr(uplo, n, ap, a, lda, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         integer(default_int), intent(in) :: lda
         real(dp), intent(in) :: ap(*)
         real(dp), intent(inout) :: a(lda, *)
         integer(default_int), intent(out) :: info
      end subroutine dtpttr
   end interface lapack_tpttr

   interface lapack_trttp
      !! not a public interface, used internally by pic_trttp
      pure subroutine strttp(uplo, n, a, lda, ap, info)
         import :: sp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         integer(default_int), intent(in) :: lda
         real(sp), intent(in) :: a(lda, *)
         real(sp), intent(out) :: ap(*)
         integer(default_int), intent(out) :: info
      end subroutine strttp
      pure subroutine dtrttp(uplo, n, a, lda, ap, info)
         import :: dp, default_int
         implicit none
         character(len=1), intent(in) :: uplo
         integer(default_int), intent(in) :: n
         integer(default_int), intent(in) :: lda
         real(dp), intent(in) :: a(lda, *)
         real(dp), intent(out) :: ap(*)
         integer(default_int), intent(out) :: info
      end subroutine dtrttp
   end interface lapack_trttp

contains

   ! ============================================================================
   ! SYEV wrappers (symmetric eigenvalue problem)
   ! ============================================================================

   subroutine pic_ssyev(A, W, jobz, uplo, info)
      !! Single precision symmetric eigenvalue problem
      !! Computes eigenvalues (and optionally eigenvectors) of symmetric matrix A
      real(sp), intent(inout) :: A(:, :)
      real(sp), intent(out) :: W(:)
      character(len=1), intent(in), optional :: jobz
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobz, l_uplo
      integer(default_int) :: n, lda, lwork, l_info
      real(sp), allocatable :: work(:)
      real(sp) :: work_query(1)

      ! Set defaults
      l_jobz = "V"
      if (present(jobz)) l_jobz = jobz
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo

      ! Get dimensions
      n = size(A, 1)
      lda = max(1, n)

      ! Query optimal workspace size
      lwork = -1
      call lapack_syev(l_jobz, l_uplo, n, A, lda, W, work_query, lwork, l_info)
      lwork = int(work_query(1))

      ! Allocate workspace and compute
      allocate (work(lwork))
      call lapack_syev(l_jobz, l_uplo, n, A, lda, W, work, lwork, l_info)

      if (present(info)) info = l_info
   end subroutine pic_ssyev

   subroutine pic_dsyev(A, W, jobz, uplo, info)
      !! Double precision symmetric eigenvalue problem
      !! Computes eigenvalues (and optionally eigenvectors) of symmetric matrix A
      real(dp), intent(inout) :: A(:, :)
      real(dp), intent(out) :: W(:)
      character(len=1), intent(in), optional :: jobz
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobz, l_uplo
      integer(default_int) :: n, lda, lwork, l_info
      real(dp), allocatable :: work(:)
      real(dp) :: work_query(1)

      ! Set defaults
      l_jobz = "V"
      if (present(jobz)) l_jobz = jobz
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo

      ! Get dimensions
      n = size(A, 1)
      lda = max(1, n)

      ! Query optimal workspace size
      lwork = -1
      call lapack_syev(l_jobz, l_uplo, n, A, lda, W, work_query, lwork, l_info)
      lwork = int(work_query(1))

      ! Allocate workspace and compute
      allocate (work(lwork))
      call lapack_syev(l_jobz, l_uplo, n, A, lda, W, work, lwork, l_info)

      if (present(info)) info = l_info
   end subroutine pic_dsyev

   ! ============================================================================
   ! SYEVD wrappers (divide-and-conquer eigenvalue problem)
   ! ============================================================================

   subroutine pic_ssyevd(A, W, jobz, uplo, info)
      !! Single precision divide-and-conquer eigenvalue problem
      !! Computes eigenvalues (and optionally eigenvectors) of symmetric matrix A
      real(sp), intent(inout) :: A(:, :)
      real(sp), intent(out) :: W(:)
      character(len=1), intent(in), optional :: jobz
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobz, l_uplo
      integer(default_int) :: n, lda, lwork, liwork, l_info
      real(sp), allocatable :: work(:)
      integer(default_int), allocatable :: iwork(:)
      real(sp) :: work_query(1)
      integer(default_int) :: iwork_query(1)

      ! Set defaults
      l_jobz = "V"
      if (present(jobz)) l_jobz = jobz
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo

      ! Get dimensions
      n = size(A, 1)
      lda = max(1, n)

      ! Query optimal workspace size
      lwork = -1
      liwork = -1
      call lapack_syevd(l_jobz, l_uplo, n, A, lda, W, work_query, lwork, iwork_query, liwork, l_info)
      lwork = int(work_query(1))
      liwork = iwork_query(1)

      ! Allocate workspace and compute
      allocate (work(lwork), iwork(liwork))
      call lapack_syevd(l_jobz, l_uplo, n, A, lda, W, work, lwork, iwork, liwork, l_info)

      if (present(info)) info = l_info
   end subroutine pic_ssyevd

   subroutine pic_dsyevd(A, W, jobz, uplo, info)
      !! Double precision divide-and-conquer eigenvalue problem
      !! Computes eigenvalues (and optionally eigenvectors) of symmetric matrix A
      real(dp), intent(inout) :: A(:, :)
      real(dp), intent(out) :: W(:)
      character(len=1), intent(in), optional :: jobz
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobz, l_uplo
      integer(default_int) :: n, lda, lwork, liwork, l_info
      real(dp), allocatable :: work(:)
      integer(default_int), allocatable :: iwork(:)
      real(dp) :: work_query(1)
      integer(default_int) :: iwork_query(1)

      ! Set defaults
      l_jobz = "V"
      if (present(jobz)) l_jobz = jobz
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo

      ! Get dimensions
      n = size(A, 1)
      lda = max(1, n)

      ! Query optimal workspace size
      lwork = -1
      liwork = -1
      call lapack_syevd(l_jobz, l_uplo, n, A, lda, W, work_query, lwork, iwork_query, liwork, l_info)
      lwork = int(work_query(1))
      liwork = iwork_query(1)

      ! Allocate workspace and compute
      allocate (work(lwork), iwork(liwork))
      call lapack_syevd(l_jobz, l_uplo, n, A, lda, W, work, lwork, iwork, liwork, l_info)

      if (present(info)) info = l_info
   end subroutine pic_dsyevd

   ! ============================================================================
   ! GESVD wrappers (singular value decomposition)
   ! ============================================================================

   subroutine pic_sgesvd(A, S, U, VT, jobu, jobvt, info)
      !! Single precision SVD: A = U * SIGMA * VT
      !! A is destroyed on output
      real(sp), intent(inout) :: A(:, :)
      real(sp), intent(out) :: S(:)
      real(sp), intent(out), optional :: U(:, :)
      real(sp), intent(out), optional :: VT(:, :)
      character(len=1), intent(in), optional :: jobu
      character(len=1), intent(in), optional :: jobvt
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobu, l_jobvt
      integer(default_int) :: m, n, lda, ldu, ldvt, lwork, l_info
      real(sp), allocatable :: work(:), u_local(:, :), vt_local(:, :)
      real(sp) :: work_query(1)

      ! Get dimensions
      m = size(A, 1)
      n = size(A, 2)
      lda = max(1, m)

      ! Set defaults for job options based on presence of output arrays
      if (present(jobu)) then
         l_jobu = jobu
      else if (present(U)) then
         l_jobu = "S"  ! Compute first min(m,n) columns of U
      else
         l_jobu = "N"  ! Don't compute U
      end if

      if (present(jobvt)) then
         l_jobvt = jobvt
      else if (present(VT)) then
         l_jobvt = "S"  ! Compute first min(m,n) rows of VT
      else
         l_jobvt = "N"  ! Don't compute VT
      end if

      ! Set up U workspace
      if (present(U)) then
         ldu = max(1, size(U, 1))
      else
         ldu = 1
         allocate (u_local(1, 1))
      end if

      ! Set up VT workspace
      if (present(VT)) then
         ldvt = max(1, size(VT, 1))
      else
         ldvt = 1
         allocate (vt_local(1, 1))
      end if

      ! Query optimal workspace size
      lwork = -1
      if (present(U) .and. present(VT)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, U, ldu, VT, ldvt, &
              & work_query, lwork, l_info)
      else if (present(U)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, U, ldu, vt_local, ldvt, &
              & work_query, lwork, l_info)
      else if (present(VT)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, u_local, ldu, VT, ldvt, &
              & work_query, lwork, l_info)
      else
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, u_local, ldu, vt_local, ldvt, &
              & work_query, lwork, l_info)
      end if
      lwork = int(work_query(1))

      ! Allocate workspace and compute
      allocate (work(lwork))
      if (present(U) .and. present(VT)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, U, ldu, VT, ldvt, &
              & work, lwork, l_info)
      else if (present(U)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, U, ldu, vt_local, ldvt, &
              & work, lwork, l_info)
      else if (present(VT)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, u_local, ldu, VT, ldvt, &
              & work, lwork, l_info)
      else
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, u_local, ldu, vt_local, ldvt, &
              & work, lwork, l_info)
      end if

      if (present(info)) info = l_info
   end subroutine pic_sgesvd

   subroutine pic_dgesvd(A, S, U, VT, jobu, jobvt, info)
      !! Double precision SVD: A = U * SIGMA * VT
      !! A is destroyed on output
      real(dp), intent(inout) :: A(:, :)
      real(dp), intent(out) :: S(:)
      real(dp), intent(out), optional :: U(:, :)
      real(dp), intent(out), optional :: VT(:, :)
      character(len=1), intent(in), optional :: jobu
      character(len=1), intent(in), optional :: jobvt
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobu, l_jobvt
      integer(default_int) :: m, n, lda, ldu, ldvt, lwork, l_info
      real(dp), allocatable :: work(:), u_local(:, :), vt_local(:, :)
      real(dp) :: work_query(1)

      ! Get dimensions
      m = size(A, 1)
      n = size(A, 2)
      lda = max(1, m)

      ! Set defaults for job options based on presence of output arrays
      if (present(jobu)) then
         l_jobu = jobu
      else if (present(U)) then
         l_jobu = "S"  ! Compute first min(m,n) columns of U
      else
         l_jobu = "N"  ! Don't compute U
      end if

      if (present(jobvt)) then
         l_jobvt = jobvt
      else if (present(VT)) then
         l_jobvt = "S"  ! Compute first min(m,n) rows of VT
      else
         l_jobvt = "N"  ! Don't compute VT
      end if

      ! Set up U workspace
      if (present(U)) then
         ldu = max(1, size(U, 1))
      else
         ldu = 1
         allocate (u_local(1, 1))
      end if

      ! Set up VT workspace
      if (present(VT)) then
         ldvt = max(1, size(VT, 1))
      else
         ldvt = 1
         allocate (vt_local(1, 1))
      end if

      ! Query optimal workspace size
      lwork = -1
      if (present(U) .and. present(VT)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, U, ldu, VT, ldvt, &
              & work_query, lwork, l_info)
      else if (present(U)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, U, ldu, vt_local, ldvt, &
              & work_query, lwork, l_info)
      else if (present(VT)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, u_local, ldu, VT, ldvt, &
              & work_query, lwork, l_info)
      else
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, u_local, ldu, vt_local, ldvt, &
              & work_query, lwork, l_info)
      end if
      lwork = int(work_query(1))

      ! Allocate workspace and compute
      allocate (work(lwork))
      if (present(U) .and. present(VT)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, U, ldu, VT, ldvt, &
              & work, lwork, l_info)
      else if (present(U)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, U, ldu, vt_local, ldvt, &
              & work, lwork, l_info)
      else if (present(VT)) then
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, u_local, ldu, VT, ldvt, &
              & work, lwork, l_info)
      else
         call lapack_gesvd(l_jobu, l_jobvt, m, n, A, lda, S, u_local, ldu, vt_local, ldvt, &
              & work, lwork, l_info)
      end if

      if (present(info)) info = l_info
   end subroutine pic_dgesvd

   subroutine pic_stpttr(AP, A, uplo, info)
      !! packed triangular -> full storage; writes only the uplo triangle
      real(sp), intent(in) :: AP(:)
      real(sp), intent(inout) :: A(:, :)
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_uplo
      integer(default_int) :: n, lda, l_info

      if (present(uplo)) then
         l_uplo = uplo
      else
         l_uplo = "U"
      end if

      n = size(A, 2)
      lda = max(1, size(A, 1))

      call lapack_tpttr(l_uplo, n, AP, A, lda, l_info)

      if (present(info)) info = l_info

   end subroutine pic_stpttr

   subroutine pic_dtpttr(AP, A, uplo, info)
      !! packed triangular -> full storage; writes only the uplo triangle
      real(dp), intent(in) :: AP(:)
      real(dp), intent(inout) :: A(:, :)
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_uplo
      integer(default_int) :: n, lda, l_info

      if (present(uplo)) then
         l_uplo = uplo
      else
         l_uplo = "U"
      end if

      n = size(A, 2)
      lda = max(1, size(A, 1))

      call lapack_tpttr(l_uplo, n, AP, A, lda, l_info)

      if (present(info)) info = l_info

   end subroutine pic_dtpttr

   subroutine pic_strttp(A, AP, uplo, info)
      !! full storage -> packed triangular; reads only the uplo triangle
      real(sp), intent(in) :: A(:, :)
      real(sp), intent(out) :: AP(:)
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_uplo
      integer(default_int) :: n, lda, l_info

      if (present(uplo)) then
         l_uplo = uplo
      else
         l_uplo = "U"
      end if

      n = size(A, 2)
      lda = max(1, size(A, 1))

      call lapack_trttp(l_uplo, n, A, lda, AP, l_info)

      if (present(info)) info = l_info

   end subroutine pic_strttp

   subroutine pic_dtrttp(A, AP, uplo, info)
      !! full storage -> packed triangular; reads only the uplo triangle
      real(dp), intent(in) :: A(:, :)
      real(dp), intent(out) :: AP(:)
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_uplo
      integer(default_int) :: n, lda, l_info

      if (present(uplo)) then
         l_uplo = uplo
      else
         l_uplo = "U"
      end if

      n = size(A, 2)
      lda = max(1, size(A, 1))

      call lapack_trttp(l_uplo, n, A, lda, AP, l_info)

      if (present(info)) info = l_info

   end subroutine pic_dtrttp

   subroutine pic_sunpack_x(n, AP, A, lda, mode, uplo, nb)
      !! expand packed triangular storage into a full mirrored matrix,
      !! explicit dimensions
      !!
      !! The same operation as pic_unpack, in the shape the BLAS uses: order
      !! and leading dimension passed, arrays assumed-size, nothing optional.
      !! That costs the caller a little clarity and saves an array descriptor
      !! at every call, which is the whole runtime at small n -- the friendly
      !! interface is about 9 ns slower per call, against a kernel that is
      !! only 13 ns at n=4. Call this one from inside a loop over small
      !! blocks; call pic_unpack everywhere else.
      integer(default_int), intent(in) :: n, lda
      real(sp), intent(in) :: AP(*)
      real(sp), intent(out) :: A(lda, *)
      character(len=1), intent(in) :: mode, uplo
      integer(default_int), intent(in), optional :: nb
      logical :: upper, anti
      integer(default_int) :: l_nb, ii, jj, ihi, jhi, i, j, ij, base
      real(sp) :: v, sgn

      if (n <= 0) return

      !  Optional so a caller does not have to carry this library's tuning
      !  constant around. The present() check is a couple of ns against the
      !  5 ns of array descriptor this entry point exists to avoid, so it
      !  does not give back what _x is for.
      l_nb = unpack_nb
      if (present(nb)) l_nb = nb

      upper = (uplo == "U" .or. uplo == "u")
      anti = (mode == "A" .or. mode == "a")

      !  The sign is carried as a multiply rather than by duplicating every
      !  loop. Measured: identical to two decimal places at every size and
      !  every block size, because these loops are bound by stores and not by
      !  arithmetic. Two code paths here would buy nothing.
      sgn = 1.0_sp
      if (anti) sgn = -1.0_sp

      if (n < unpack_small_max) then
         !
         !  Small. The interleaved loop, which is what the hand-written
         !  version does. Kept deliberately: at this size it already runs at
         !  the store port's limit and nothing measured beat it.
         !
         !  Four loops rather than two with a branch inside. At n of a few
         !  the branch per column and the separately written diagonal were
         !  enough to lose 30% against the hand-written loop; hoisted out,
         !  the symmetric case below is that loop exactly, including writing
         !  the diagonal twice rather than special-casing it.
         ij = 0
         if (upper .and. .not. anti) then
            do j = 1, n
               do i = 1, j - 1
                  ij = ij + 1
                  v = AP(ij)
                  A(i, j) = v
                  A(j, i) = v
               end do
               ij = ij + 1
               A(j, j) = AP(ij)
            end do
         else if (upper) then
            do j = 1, n
               do i = 1, j - 1
                  ij = ij + 1
                  v = AP(ij)
                  A(i, j) = v
                  A(j, i) = -v
               end do
               ij = ij + 1
               A(j, j) = 0.0_sp
            end do
         else if (.not. anti) then
            do j = 1, n
               ij = ij + 1
               A(j, j) = AP(ij)
               do i = j + 1, n
                  ij = ij + 1
                  v = AP(ij)
                  A(i, j) = v
                  A(j, i) = v
               end do
            end do
         else
            do j = 1, n
               ij = ij + 1
               A(j, j) = 0.0_sp
               do i = j + 1, n
                  ij = ij + 1
                  v = AP(ij)
                  A(i, j) = v
                  A(j, i) = -v
               end do
            end do
         end if

      else if (n < unpack_colwise_max) then
         !
         !  Medium. Walk the destination column rather than the source
         !  triangle. Part of each column comes from a contiguous run of AP
         !  and the rest from a strided one, but every store is contiguous
         !  either way -- which is what matters, since a scattered store
         !  cannot be combined in the write buffer the way a strided load can
         !  be prefetched.
         !
         if (upper) then
            !$omp parallel do private(i, j, base) schedule(static) &
            !$omp             if(n >= unpack_par_min)
            do i = 1, n
               base = (i*(i - 1))/2
               do j = 1, i - 1
                  A(j, i) = AP(base + j)
               end do
               if (anti) then
                  A(i, i) = 0.0_sp
               else
                  A(i, i) = AP(base + i)
               end if
               do j = i + 1, n
                  A(j, i) = sgn*AP((j*(j - 1))/2 + i)
               end do
            end do
            !$omp end parallel do
         else
            !$omp parallel do private(i, j, base) schedule(static) &
            !$omp             if(n >= unpack_par_min)
            do i = 1, n
               base = ((i - 1)*(2*n - i))/2
               do j = 1, i - 1
                  A(j, i) = sgn*AP(((j - 1)*(2*n - j))/2 + i)
               end do
               if (anti) then
                  A(i, i) = 0.0_sp
               else
                  A(i, i) = AP(base + i)
               end if
               do j = i + 1, n
                  A(j, i) = AP(base + j)
               end do
            end do
            !$omp end parallel do
         end if

      else
         !
         !  Large. Past the point where the column walk's strided load
         !  outruns cache, fill the stored triangle contiguously and then
         !  mirror it in tiles, so both streams of the mirror stay resident.
         !
         if (upper) then
            !$omp parallel do private(i, j, base) schedule(static) &
            !$omp             if(n >= unpack_par_min)
            do j = 1, n
               base = (j*(j - 1))/2
               do i = 1, j
                  A(i, j) = AP(base + i)
               end do
            end do
            !$omp end parallel do
            !$omp parallel do private(ii, jhi, ihi, i, j) &
            !$omp             schedule(dynamic) if(n >= unpack_par_min)
            do jj = 1, n, l_nb
               jhi = min(jj + l_nb - 1, n)
               do ii = 1, jhi, l_nb
                  ihi = min(ii + l_nb - 1, n)
                  do j = jj, jhi
                     do i = ii, min(ihi, j - 1)
                        A(j, i) = sgn*A(i, j)
                     end do
                  end do
               end do
            end do
            !$omp end parallel do
         else
            !$omp parallel do private(i, j, base) schedule(static) &
            !$omp             if(n >= unpack_par_min)
            do j = 1, n
               base = ((j - 1)*(2*n - j))/2
               do i = j, n
                  A(i, j) = AP(base + i)
               end do
            end do
            !$omp end parallel do
            !$omp parallel do private(ii, jhi, ihi, i, j) &
            !$omp             schedule(dynamic) if(n >= unpack_par_min)
            do jj = 1, n, l_nb
               jhi = min(jj + l_nb - 1, n)
               do ii = jj, n, l_nb
                  ihi = min(ii + l_nb - 1, n)
                  do j = jj, jhi
                     do i = max(ii, j + 1), ihi
                        A(j, i) = sgn*A(i, j)
                     end do
                  end do
               end do
            end do
            !$omp end parallel do
         end if

         if (anti) then
            do j = 1, n
               A(j, j) = 0.0_sp
            end do
         end if
      end if

   end subroutine pic_sunpack_x

   subroutine pic_sunpack(AP, A, mode, uplo, nb)
      !! expand packed triangular storage into a full mirrored matrix
      real(sp), intent(in), contiguous :: AP(:)
      real(sp), intent(out), contiguous :: A(:, :)
      character(len=1), intent(in), optional :: mode
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(in), optional :: nb
      character(len=1) :: l_mode, l_uplo
      integer(default_int) :: l_nb

      l_mode = "S"
      if (present(mode)) l_mode = mode
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo
      l_nb = unpack_nb
      if (present(nb)) l_nb = nb

      call pic_sunpack_x(size(A, 2, kind=default_int), AP, A, &
                         size(A, 1, kind=default_int), l_mode, l_uplo, l_nb)

   end subroutine pic_sunpack

   subroutine pic_dunpack_x(n, AP, A, lda, mode, uplo, nb)
      !! expand packed triangular storage into a full mirrored matrix,
      !! explicit dimensions
      !!
      !! The same operation as pic_unpack, in the shape the BLAS uses: order
      !! and leading dimension passed, arrays assumed-size, nothing optional.
      !! That costs the caller a little clarity and saves an array descriptor
      !! at every call, which is the whole runtime at small n -- the friendly
      !! interface is about 9 ns slower per call, against a kernel that is
      !! only 13 ns at n=4. Call this one from inside a loop over small
      !! blocks; call pic_unpack everywhere else.
      integer(default_int), intent(in) :: n, lda
      real(dp), intent(in) :: AP(*)
      real(dp), intent(out) :: A(lda, *)
      character(len=1), intent(in) :: mode, uplo
      integer(default_int), intent(in), optional :: nb
      logical :: upper, anti
      integer(default_int) :: l_nb, ii, jj, ihi, jhi, i, j, ij, base
      real(dp) :: v, sgn

      if (n <= 0) return

      !  Optional so a caller does not have to carry this library's tuning
      !  constant around. The present() check is a couple of ns against the
      !  5 ns of array descriptor this entry point exists to avoid, so it
      !  does not give back what _x is for.
      l_nb = unpack_nb
      if (present(nb)) l_nb = nb

      upper = (uplo == "U" .or. uplo == "u")
      anti = (mode == "A" .or. mode == "a")

      !  The sign is carried as a multiply rather than by duplicating every
      !  loop. Measured: identical to two decimal places at every size and
      !  every block size, because these loops are bound by stores and not by
      !  arithmetic. Two code paths here would buy nothing.
      sgn = 1.0_dp
      if (anti) sgn = -1.0_dp

      if (n < unpack_small_max) then
         !
         !  Small. The interleaved loop, which is what the hand-written
         !  version does. Kept deliberately: at this size it already runs at
         !  the store port's limit and nothing measured beat it.
         !
         !  Four loops rather than two with a branch inside. At n of a few
         !  the branch per column and the separately written diagonal were
         !  enough to lose 30% against the hand-written loop; hoisted out,
         !  the symmetric case below is that loop exactly, including writing
         !  the diagonal twice rather than special-casing it.
         ij = 0
         if (upper .and. .not. anti) then
            do j = 1, n
               do i = 1, j - 1
                  ij = ij + 1
                  v = AP(ij)
                  A(i, j) = v
                  A(j, i) = v
               end do
               ij = ij + 1
               A(j, j) = AP(ij)
            end do
         else if (upper) then
            do j = 1, n
               do i = 1, j - 1
                  ij = ij + 1
                  v = AP(ij)
                  A(i, j) = v
                  A(j, i) = -v
               end do
               ij = ij + 1
               A(j, j) = 0.0_dp
            end do
         else if (.not. anti) then
            do j = 1, n
               ij = ij + 1
               A(j, j) = AP(ij)
               do i = j + 1, n
                  ij = ij + 1
                  v = AP(ij)
                  A(i, j) = v
                  A(j, i) = v
               end do
            end do
         else
            do j = 1, n
               ij = ij + 1
               A(j, j) = 0.0_dp
               do i = j + 1, n
                  ij = ij + 1
                  v = AP(ij)
                  A(i, j) = v
                  A(j, i) = -v
               end do
            end do
         end if

      else if (n < unpack_colwise_max) then
         !
         !  Medium. Walk the destination column rather than the source
         !  triangle. Part of each column comes from a contiguous run of AP
         !  and the rest from a strided one, but every store is contiguous
         !  either way -- which is what matters, since a scattered store
         !  cannot be combined in the write buffer the way a strided load can
         !  be prefetched.
         !
         if (upper) then
            !$omp parallel do private(i, j, base) schedule(static) &
            !$omp             if(n >= unpack_par_min)
            do i = 1, n
               base = (i*(i - 1))/2
               do j = 1, i - 1
                  A(j, i) = AP(base + j)
               end do
               if (anti) then
                  A(i, i) = 0.0_dp
               else
                  A(i, i) = AP(base + i)
               end if
               do j = i + 1, n
                  A(j, i) = sgn*AP((j*(j - 1))/2 + i)
               end do
            end do
            !$omp end parallel do
         else
            !$omp parallel do private(i, j, base) schedule(static) &
            !$omp             if(n >= unpack_par_min)
            do i = 1, n
               base = ((i - 1)*(2*n - i))/2
               do j = 1, i - 1
                  A(j, i) = sgn*AP(((j - 1)*(2*n - j))/2 + i)
               end do
               if (anti) then
                  A(i, i) = 0.0_dp
               else
                  A(i, i) = AP(base + i)
               end if
               do j = i + 1, n
                  A(j, i) = AP(base + j)
               end do
            end do
            !$omp end parallel do
         end if

      else
         !
         !  Large. Past the point where the column walk's strided load
         !  outruns cache, fill the stored triangle contiguously and then
         !  mirror it in tiles, so both streams of the mirror stay resident.
         !
         if (upper) then
            !$omp parallel do private(i, j, base) schedule(static) &
            !$omp             if(n >= unpack_par_min)
            do j = 1, n
               base = (j*(j - 1))/2
               do i = 1, j
                  A(i, j) = AP(base + i)
               end do
            end do
            !$omp end parallel do
            !$omp parallel do private(ii, jhi, ihi, i, j) &
            !$omp             schedule(dynamic) if(n >= unpack_par_min)
            do jj = 1, n, l_nb
               jhi = min(jj + l_nb - 1, n)
               do ii = 1, jhi, l_nb
                  ihi = min(ii + l_nb - 1, n)
                  do j = jj, jhi
                     do i = ii, min(ihi, j - 1)
                        A(j, i) = sgn*A(i, j)
                     end do
                  end do
               end do
            end do
            !$omp end parallel do
         else
            !$omp parallel do private(i, j, base) schedule(static) &
            !$omp             if(n >= unpack_par_min)
            do j = 1, n
               base = ((j - 1)*(2*n - j))/2
               do i = j, n
                  A(i, j) = AP(base + i)
               end do
            end do
            !$omp end parallel do
            !$omp parallel do private(ii, jhi, ihi, i, j) &
            !$omp             schedule(dynamic) if(n >= unpack_par_min)
            do jj = 1, n, l_nb
               jhi = min(jj + l_nb - 1, n)
               do ii = jj, n, l_nb
                  ihi = min(ii + l_nb - 1, n)
                  do j = jj, jhi
                     do i = max(ii, j + 1), ihi
                        A(j, i) = sgn*A(i, j)
                     end do
                  end do
               end do
            end do
            !$omp end parallel do
         end if

         if (anti) then
            do j = 1, n
               A(j, j) = 0.0_dp
            end do
         end if
      end if

   end subroutine pic_dunpack_x

   subroutine pic_dunpack(AP, A, mode, uplo, nb)
      !! expand packed triangular storage into a full mirrored matrix
      real(dp), intent(in), contiguous :: AP(:)
      real(dp), intent(out), contiguous :: A(:, :)
      character(len=1), intent(in), optional :: mode
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(in), optional :: nb
      character(len=1) :: l_mode, l_uplo
      integer(default_int) :: l_nb

      l_mode = "S"
      if (present(mode)) l_mode = mode
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo
      l_nb = unpack_nb
      if (present(nb)) l_nb = nb

      call pic_dunpack_x(size(A, 2, kind=default_int), AP, A, &
                         size(A, 1, kind=default_int), l_mode, l_uplo, l_nb)

   end subroutine pic_dunpack

   subroutine pic_sgetrf(A, ipiv, info)
      !! LU factorisation with partial pivoting
      real(sp), intent(inout) :: A(:, :)
      integer(default_int), intent(out) :: ipiv(:)
      integer(default_int), intent(out), optional :: info
      integer(default_int) :: m, n, lda, l_info

      m = size(A, 1, kind=default_int)
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, m)
      call lapack_getrf(m, n, A, lda, ipiv, l_info)
      if (present(info)) info = l_info
   end subroutine pic_sgetrf

   subroutine pic_sgetrs(A, ipiv, B, trans, info)
      !! solve using the factors from pic_getrf
      real(sp), intent(in) :: A(:, :)
      integer(default_int), intent(in) :: ipiv(:)
      real(sp), intent(inout) :: B(:, :)
      character(len=1), intent(in), optional :: trans
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_trans
      integer(default_int) :: n, nrhs, lda, ldb, l_info

      l_trans = "N"
      if (present(trans)) l_trans = trans
      n = size(A, 2, kind=default_int)
      nrhs = size(B, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      ldb = max(1_default_int, size(B, 1, kind=default_int))
      call lapack_getrs(l_trans, n, nrhs, A, lda, ipiv, B, ldb, l_info)
      if (present(info)) info = l_info
   end subroutine pic_sgetrs

   subroutine pic_sgetri(A, ipiv, info)
      !! invert in place using the factors from pic_getrf
      real(sp), intent(inout) :: A(:, :)
      integer(default_int), intent(in) :: ipiv(:)
      integer(default_int), intent(out), optional :: info
      integer(default_int) :: n, lda, lwork, l_info
      real(sp), allocatable :: work(:)
      real(sp) :: work_query(1)

      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))

      !  Ask LAPACK for the block size rather than guessing one. A fixed
      !  guess is what makes this kind of wrapper slow on one machine and
      !  wrong on the next.
      call lapack_getri(n, A, lda, ipiv, work_query, -1_default_int, l_info)
      if (l_info /= 0) then
         if (present(info)) info = l_info
         return
      end if
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_getri(n, A, lda, ipiv, work, lwork, l_info)
      deallocate (work)
      if (present(info)) info = l_info
   end subroutine pic_sgetri

   subroutine pic_sgecon(A, anorm, rcond, norm, info)
      !! reciprocal condition number estimate from pic_getrf's factors
      real(sp), intent(in) :: A(:, :)
      real(sp), intent(in) :: anorm
      real(sp), intent(out) :: rcond
      character(len=1), intent(in), optional :: norm
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_norm
      integer(default_int) :: n, lda, l_info
      real(sp), allocatable :: work(:)
      integer(default_int), allocatable :: iwork(:)

      l_norm = "1"
      if (present(norm)) l_norm = norm
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      allocate (work(max(1_default_int, 4*n)), iwork(max(1_default_int, n)))
      call lapack_gecon(l_norm, n, A, lda, anorm, rcond, work, iwork, l_info)
      deallocate (work, iwork)
      if (present(info)) info = l_info
   end subroutine pic_sgecon

   subroutine pic_dgetrf(A, ipiv, info)
      !! LU factorisation with partial pivoting
      real(dp), intent(inout) :: A(:, :)
      integer(default_int), intent(out) :: ipiv(:)
      integer(default_int), intent(out), optional :: info
      integer(default_int) :: m, n, lda, l_info

      m = size(A, 1, kind=default_int)
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, m)
      call lapack_getrf(m, n, A, lda, ipiv, l_info)
      if (present(info)) info = l_info
   end subroutine pic_dgetrf

   subroutine pic_dpotrf(A, uplo, info)
      !! Cholesky factorisation, double precision
      real(dp), intent(inout) :: A(:, :)
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_uplo
      integer(default_int) :: n, lda, l_info

      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      call lapack_potrf(l_uplo, n, A, lda, l_info)
      if (present(info)) info = l_info
   end subroutine pic_dpotrf

   subroutine pic_spotrf(A, uplo, info)
      !! Cholesky factorisation, single precision
      real(sp), intent(inout) :: A(:, :)
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_uplo
      integer(default_int) :: n, lda, l_info

      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      call lapack_potrf(l_uplo, n, A, lda, l_info)
      if (present(info)) info = l_info
   end subroutine pic_spotrf

   subroutine pic_dgetrs(A, ipiv, B, trans, info)
      !! solve using the factors from pic_getrf
      real(dp), intent(in) :: A(:, :)
      integer(default_int), intent(in) :: ipiv(:)
      real(dp), intent(inout) :: B(:, :)
      character(len=1), intent(in), optional :: trans
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_trans
      integer(default_int) :: n, nrhs, lda, ldb, l_info

      l_trans = "N"
      if (present(trans)) l_trans = trans
      n = size(A, 2, kind=default_int)
      nrhs = size(B, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      ldb = max(1_default_int, size(B, 1, kind=default_int))
      call lapack_getrs(l_trans, n, nrhs, A, lda, ipiv, B, ldb, l_info)
      if (present(info)) info = l_info
   end subroutine pic_dgetrs

   subroutine pic_dgetri(A, ipiv, info)
      !! invert in place using the factors from pic_getrf
      real(dp), intent(inout) :: A(:, :)
      integer(default_int), intent(in) :: ipiv(:)
      integer(default_int), intent(out), optional :: info
      integer(default_int) :: n, lda, lwork, l_info
      real(dp), allocatable :: work(:)
      real(dp) :: work_query(1)

      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))

      !  Ask LAPACK for the block size rather than guessing one. A fixed
      !  guess is what makes this kind of wrapper slow on one machine and
      !  wrong on the next.
      call lapack_getri(n, A, lda, ipiv, work_query, -1_default_int, l_info)
      if (l_info /= 0) then
         if (present(info)) info = l_info
         return
      end if
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_getri(n, A, lda, ipiv, work, lwork, l_info)
      deallocate (work)
      if (present(info)) info = l_info
   end subroutine pic_dgetri

   subroutine pic_dgecon(A, anorm, rcond, norm, info)
      !! reciprocal condition number estimate from pic_getrf's factors
      real(dp), intent(in) :: A(:, :)
      real(dp), intent(in) :: anorm
      real(dp), intent(out) :: rcond
      character(len=1), intent(in), optional :: norm
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_norm
      integer(default_int) :: n, lda, l_info
      real(dp), allocatable :: work(:)
      integer(default_int), allocatable :: iwork(:)

      l_norm = "1"
      if (present(norm)) l_norm = norm
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      allocate (work(max(1_default_int, 4*n)), iwork(max(1_default_int, n)))
      call lapack_gecon(l_norm, n, A, lda, anorm, rcond, work, iwork, l_info)
      deallocate (work, iwork)
      if (present(info)) info = l_info
   end subroutine pic_dgecon

   ! ============================================================================
   ! Explicit dimensions, for matrices that are pieces of larger arrays
   ! ============================================================================

   subroutine pic_dgetrf_x(m, n, A, lda, ipiv, info)
      !! GETRF with explicit dimensions; forwards to LAPACK unchanged
      integer(default_int), intent(in) :: m, n, lda
      real(dp), intent(inout) :: A(lda, *)
      integer(default_int), intent(out) :: ipiv(*)
      integer(default_int), intent(out) :: info

      call lapack_getrf(m, n, A, lda, ipiv, info)
   end subroutine pic_dgetrf_x

   subroutine pic_dgetrs_x(trans, n, nrhs, A, lda, ipiv, B, ldb, info)
      !! GETRS with explicit dimensions; forwards to LAPACK unchanged
      character(len=1), intent(in) :: trans
      integer(default_int), intent(in) :: n, nrhs, lda, ldb
      real(dp), intent(in) :: A(lda, *)
      integer(default_int), intent(in) :: ipiv(*)
      real(dp), intent(inout) :: B(ldb, *)
      integer(default_int), intent(out) :: info

      call lapack_getrs(trans, n, nrhs, A, lda, ipiv, B, ldb, info)
   end subroutine pic_dgetrs_x

   subroutine pic_dgetri_x(n, A, lda, ipiv, info)
      !! GETRI with explicit dimensions
      integer(default_int), intent(in) :: n, lda
      real(dp), intent(inout) :: A(lda, *)
      integer(default_int), intent(in) :: ipiv(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(dp), allocatable :: work(:)
      real(dp) :: work_query(1)

      call lapack_getri(n, A, lda, ipiv, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_getri(n, A, lda, ipiv, work, lwork, info)
   end subroutine pic_dgetri_x

   subroutine pic_dgecon_x(norm, n, A, lda, anorm, rcond, info)
      !! GECON with explicit dimensions
      character(len=1), intent(in) :: norm
      integer(default_int), intent(in) :: n, lda
      real(dp), intent(in) :: A(lda, *)
      real(dp), intent(in) :: anorm
      real(dp), intent(out) :: rcond
      integer(default_int), intent(out) :: info
      real(dp), allocatable :: work(:)
      integer(default_int), allocatable :: iwork(:)

      allocate (work(max(1_default_int, 4*n)), iwork(max(1_default_int, n)))
      call lapack_gecon(norm, n, A, lda, anorm, rcond, work, iwork, info)
   end subroutine pic_dgecon_x

   subroutine pic_dpotrf_x(uplo, n, A, lda, info)
      !! POTRF with explicit dimensions; forwards to LAPACK unchanged
      character(len=1), intent(in) :: uplo
      integer(default_int), intent(in) :: n, lda
      real(dp), intent(inout) :: A(lda, *)
      integer(default_int), intent(out) :: info

      call lapack_potrf(uplo, n, A, lda, info)
   end subroutine pic_dpotrf_x

   subroutine pic_dpptrf_x(uplo, n, AP, info)
      !! Cholesky factorisation in packed storage
      character(len=1), intent(in) :: uplo
      integer(default_int), intent(in) :: n
      real(dp), intent(inout) :: AP(*)
      integer(default_int), intent(out) :: info

      call lapack_pptrf(uplo, n, AP, info)
   end subroutine pic_dpptrf_x

   subroutine pic_dpptrs_x(uplo, n, nrhs, AP, B, ldb, info)
      !! solve from a packed Cholesky factor
      character(len=1), intent(in) :: uplo
      integer(default_int), intent(in) :: n, nrhs, ldb
      real(dp), intent(in) :: AP(*)
      real(dp), intent(inout) :: B(ldb, *)
      integer(default_int), intent(out) :: info

      call lapack_pptrs(uplo, n, nrhs, AP, B, ldb, info)
   end subroutine pic_dpptrs_x

   subroutine pic_sgetrf_x(m, n, A, lda, ipiv, info)
      !! GETRF with explicit dimensions; forwards to LAPACK unchanged
      integer(default_int), intent(in) :: m, n, lda
      real(sp), intent(inout) :: A(lda, *)
      integer(default_int), intent(out) :: ipiv(*)
      integer(default_int), intent(out) :: info

      call lapack_getrf(m, n, A, lda, ipiv, info)
   end subroutine pic_sgetrf_x

   subroutine pic_sgetrs_x(trans, n, nrhs, A, lda, ipiv, B, ldb, info)
      !! GETRS with explicit dimensions; forwards to LAPACK unchanged
      character(len=1), intent(in) :: trans
      integer(default_int), intent(in) :: n, nrhs, lda, ldb
      real(sp), intent(in) :: A(lda, *)
      integer(default_int), intent(in) :: ipiv(*)
      real(sp), intent(inout) :: B(ldb, *)
      integer(default_int), intent(out) :: info

      call lapack_getrs(trans, n, nrhs, A, lda, ipiv, B, ldb, info)
   end subroutine pic_sgetrs_x

   subroutine pic_sgetri_x(n, A, lda, ipiv, info)
      !! GETRI with explicit dimensions
      integer(default_int), intent(in) :: n, lda
      real(sp), intent(inout) :: A(lda, *)
      integer(default_int), intent(in) :: ipiv(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(sp), allocatable :: work(:)
      real(sp) :: work_query(1)

      call lapack_getri(n, A, lda, ipiv, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_getri(n, A, lda, ipiv, work, lwork, info)
   end subroutine pic_sgetri_x

   subroutine pic_sgecon_x(norm, n, A, lda, anorm, rcond, info)
      !! GECON with explicit dimensions
      character(len=1), intent(in) :: norm
      integer(default_int), intent(in) :: n, lda
      real(sp), intent(in) :: A(lda, *)
      real(sp), intent(in) :: anorm
      real(sp), intent(out) :: rcond
      integer(default_int), intent(out) :: info
      real(sp), allocatable :: work(:)
      integer(default_int), allocatable :: iwork(:)

      allocate (work(max(1_default_int, 4*n)), iwork(max(1_default_int, n)))
      call lapack_gecon(norm, n, A, lda, anorm, rcond, work, iwork, info)
   end subroutine pic_sgecon_x

   subroutine pic_spotrf_x(uplo, n, A, lda, info)
      !! POTRF with explicit dimensions; forwards to LAPACK unchanged
      character(len=1), intent(in) :: uplo
      integer(default_int), intent(in) :: n, lda
      real(sp), intent(inout) :: A(lda, *)
      integer(default_int), intent(out) :: info

      call lapack_potrf(uplo, n, A, lda, info)
   end subroutine pic_spotrf_x

   subroutine pic_spptrf_x(uplo, n, AP, info)
      !! Cholesky factorisation in packed storage
      character(len=1), intent(in) :: uplo
      integer(default_int), intent(in) :: n
      real(sp), intent(inout) :: AP(*)
      integer(default_int), intent(out) :: info

      call lapack_pptrf(uplo, n, AP, info)
   end subroutine pic_spptrf_x

   subroutine pic_spptrs_x(uplo, n, nrhs, AP, B, ldb, info)
      !! solve from a packed Cholesky factor
      character(len=1), intent(in) :: uplo
      integer(default_int), intent(in) :: n, nrhs, ldb
      real(sp), intent(in) :: AP(*)
      real(sp), intent(inout) :: B(ldb, *)
      integer(default_int), intent(out) :: info

      call lapack_pptrs(uplo, n, nrhs, AP, B, ldb, info)
   end subroutine pic_spptrs_x

   ! ============================================================================
   ! HEEV / HEEVD wrappers (Hermitian eigenvalue problem)
   ! ============================================================================

   subroutine pic_cheev(A, W, jobz, uplo, info)
      !! Single precision Hermitian eigenvalue problem
      complex(sp), intent(inout) :: A(:, :)
      real(sp), intent(out) :: W(:)
      character(len=1), intent(in), optional :: jobz
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobz, l_uplo
      integer(default_int) :: n, lda, lwork, l_info
      complex(sp), allocatable :: work(:)
      real(sp), allocatable :: rwork(:)
      complex(sp) :: work_query(1)

      l_jobz = "V"
      if (present(jobz)) l_jobz = jobz
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo

      n = size(A, 1, kind=default_int)
      lda = max(1_default_int, n)

      ! rwork has a fixed size, 3n-2, so only work needs a query.
      allocate (rwork(max(1_default_int, 3*n - 2)))
      lwork = -1
      call lapack_heev(l_jobz, l_uplo, n, A, lda, W, work_query, lwork, rwork, l_info)
      if (l_info /= 0) then
         if (present(info)) info = l_info
         return
      end if
      lwork = max(1_default_int, int(real(work_query(1)), default_int))

      allocate (work(lwork))
      call lapack_heev(l_jobz, l_uplo, n, A, lda, W, work, lwork, rwork, l_info)

      if (present(info)) info = l_info
   end subroutine pic_cheev

   subroutine pic_zheev(A, W, jobz, uplo, info)
      !! Double precision Hermitian eigenvalue problem
      complex(dp), intent(inout) :: A(:, :)
      real(dp), intent(out) :: W(:)
      character(len=1), intent(in), optional :: jobz
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobz, l_uplo
      integer(default_int) :: n, lda, lwork, l_info
      complex(dp), allocatable :: work(:)
      real(dp), allocatable :: rwork(:)
      complex(dp) :: work_query(1)

      l_jobz = "V"
      if (present(jobz)) l_jobz = jobz
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo

      n = size(A, 1, kind=default_int)
      lda = max(1_default_int, n)

      ! rwork has a fixed size, 3n-2, so only work needs a query.
      allocate (rwork(max(1_default_int, 3*n - 2)))
      lwork = -1
      call lapack_heev(l_jobz, l_uplo, n, A, lda, W, work_query, lwork, rwork, l_info)
      if (l_info /= 0) then
         if (present(info)) info = l_info
         return
      end if
      lwork = max(1_default_int, int(real(work_query(1)), default_int))

      allocate (work(lwork))
      call lapack_heev(l_jobz, l_uplo, n, A, lda, W, work, lwork, rwork, l_info)

      if (present(info)) info = l_info
   end subroutine pic_zheev

   subroutine pic_cheevd(A, W, jobz, uplo, info)
      !! Single precision Hermitian divide-and-conquer eigenvalue problem
      complex(sp), intent(inout) :: A(:, :)
      real(sp), intent(out) :: W(:)
      character(len=1), intent(in), optional :: jobz
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobz, l_uplo
      integer(default_int) :: n, lda, lwork, lrwork, liwork, l_info
      complex(sp), allocatable :: work(:)
      real(sp), allocatable :: rwork(:)
      integer(default_int), allocatable :: iwork(:)
      complex(sp) :: work_query(1)
      real(sp) :: rwork_query(1)
      integer(default_int) :: iwork_query(1)

      l_jobz = "V"
      if (present(jobz)) l_jobz = jobz
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo

      n = size(A, 1, kind=default_int)
      lda = max(1_default_int, n)

      ! One query sizes all three workspaces.
      lwork = -1
      lrwork = -1
      liwork = -1
      call lapack_heevd(l_jobz, l_uplo, n, A, lda, W, work_query, lwork, rwork_query, lrwork, &
                        iwork_query, liwork, l_info)
      if (l_info /= 0) then
         if (present(info)) info = l_info
         return
      end if
      lwork = max(1_default_int, int(real(work_query(1)), default_int))
      lrwork = max(1_default_int, int(rwork_query(1), default_int))
      liwork = max(1_default_int, iwork_query(1))

      allocate (work(lwork), rwork(lrwork), iwork(liwork))
      call lapack_heevd(l_jobz, l_uplo, n, A, lda, W, work, lwork, rwork, lrwork, iwork, liwork, l_info)

      if (present(info)) info = l_info
   end subroutine pic_cheevd

   subroutine pic_zheevd(A, W, jobz, uplo, info)
      !! Double precision Hermitian divide-and-conquer eigenvalue problem
      complex(dp), intent(inout) :: A(:, :)
      real(dp), intent(out) :: W(:)
      character(len=1), intent(in), optional :: jobz
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_jobz, l_uplo
      integer(default_int) :: n, lda, lwork, lrwork, liwork, l_info
      complex(dp), allocatable :: work(:)
      real(dp), allocatable :: rwork(:)
      integer(default_int), allocatable :: iwork(:)
      complex(dp) :: work_query(1)
      real(dp) :: rwork_query(1)
      integer(default_int) :: iwork_query(1)

      l_jobz = "V"
      if (present(jobz)) l_jobz = jobz
      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo

      n = size(A, 1, kind=default_int)
      lda = max(1_default_int, n)

      ! One query sizes all three workspaces.
      lwork = -1
      lrwork = -1
      liwork = -1
      call lapack_heevd(l_jobz, l_uplo, n, A, lda, W, work_query, lwork, rwork_query, lrwork, &
                        iwork_query, liwork, l_info)
      if (l_info /= 0) then
         if (present(info)) info = l_info
         return
      end if
      lwork = max(1_default_int, int(real(work_query(1)), default_int))
      lrwork = max(1_default_int, int(rwork_query(1), default_int))
      liwork = max(1_default_int, iwork_query(1))

      allocate (work(lwork), rwork(lrwork), iwork(liwork))
      call lapack_heevd(l_jobz, l_uplo, n, A, lda, W, work, lwork, rwork, lrwork, iwork, liwork, l_info)

      if (present(info)) info = l_info
   end subroutine pic_zheevd

   ! ============================================================================
   ! Complex LU and Cholesky wrappers
   ! ============================================================================

   subroutine pic_cgetrf(A, ipiv, info)
      !! LU factorisation with partial pivoting, single complex
      complex(sp), intent(inout) :: A(:, :)
      integer(default_int), intent(out) :: ipiv(:)
      integer(default_int), intent(out), optional :: info
      integer(default_int) :: m, n, lda, l_info

      m = size(A, 1, kind=default_int)
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, m)
      call lapack_getrf(m, n, A, lda, ipiv, l_info)
      if (present(info)) info = l_info
   end subroutine pic_cgetrf

   subroutine pic_cpotrf(A, uplo, info)
      !! Cholesky factorisation of a Hermitian positive definite matrix, single complex
      complex(sp), intent(inout) :: A(:, :)
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_uplo
      integer(default_int) :: n, lda, l_info

      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      call lapack_potrf(l_uplo, n, A, lda, l_info)
      if (present(info)) info = l_info
   end subroutine pic_cpotrf

   subroutine pic_cgetrs(A, ipiv, B, trans, info)
      !! solve using the factors from pic_getrf, single complex
      complex(sp), intent(in) :: A(:, :)
      integer(default_int), intent(in) :: ipiv(:)
      complex(sp), intent(inout) :: B(:, :)
      character(len=1), intent(in), optional :: trans
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_trans
      integer(default_int) :: n, nrhs, lda, ldb, l_info

      l_trans = "N"
      if (present(trans)) l_trans = trans
      n = size(A, 2, kind=default_int)
      nrhs = size(B, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      ldb = max(1_default_int, size(B, 1, kind=default_int))
      call lapack_getrs(l_trans, n, nrhs, A, lda, ipiv, B, ldb, l_info)
      if (present(info)) info = l_info
   end subroutine pic_cgetrs

   subroutine pic_cgetri(A, ipiv, info)
      !! invert in place using the factors from pic_getrf, single complex
      complex(sp), intent(inout) :: A(:, :)
      integer(default_int), intent(in) :: ipiv(:)
      integer(default_int), intent(out), optional :: info
      integer(default_int) :: n, lda, lwork, l_info
      complex(sp), allocatable :: work(:)
      complex(sp) :: work_query(1)

      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))

      call lapack_getri(n, A, lda, ipiv, work_query, -1_default_int, l_info)
      if (l_info /= 0) then
         if (present(info)) info = l_info
         return
      end if
      lwork = max(1_default_int, int(real(work_query(1)), default_int))
      allocate (work(lwork))
      call lapack_getri(n, A, lda, ipiv, work, lwork, l_info)
      deallocate (work)
      if (present(info)) info = l_info
   end subroutine pic_cgetri

   subroutine pic_zgetrf(A, ipiv, info)
      !! LU factorisation with partial pivoting, double complex
      complex(dp), intent(inout) :: A(:, :)
      integer(default_int), intent(out) :: ipiv(:)
      integer(default_int), intent(out), optional :: info
      integer(default_int) :: m, n, lda, l_info

      m = size(A, 1, kind=default_int)
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, m)
      call lapack_getrf(m, n, A, lda, ipiv, l_info)
      if (present(info)) info = l_info
   end subroutine pic_zgetrf

   subroutine pic_zpotrf(A, uplo, info)
      !! Cholesky factorisation of a Hermitian positive definite matrix, double complex
      complex(dp), intent(inout) :: A(:, :)
      character(len=1), intent(in), optional :: uplo
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_uplo
      integer(default_int) :: n, lda, l_info

      l_uplo = "U"
      if (present(uplo)) l_uplo = uplo
      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      call lapack_potrf(l_uplo, n, A, lda, l_info)
      if (present(info)) info = l_info
   end subroutine pic_zpotrf

   subroutine pic_zgetrs(A, ipiv, B, trans, info)
      !! solve using the factors from pic_getrf, double complex
      complex(dp), intent(in) :: A(:, :)
      integer(default_int), intent(in) :: ipiv(:)
      complex(dp), intent(inout) :: B(:, :)
      character(len=1), intent(in), optional :: trans
      integer(default_int), intent(out), optional :: info
      character(len=1) :: l_trans
      integer(default_int) :: n, nrhs, lda, ldb, l_info

      l_trans = "N"
      if (present(trans)) l_trans = trans
      n = size(A, 2, kind=default_int)
      nrhs = size(B, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))
      ldb = max(1_default_int, size(B, 1, kind=default_int))
      call lapack_getrs(l_trans, n, nrhs, A, lda, ipiv, B, ldb, l_info)
      if (present(info)) info = l_info
   end subroutine pic_zgetrs

   subroutine pic_zgetri(A, ipiv, info)
      !! invert in place using the factors from pic_getrf, double complex
      complex(dp), intent(inout) :: A(:, :)
      integer(default_int), intent(in) :: ipiv(:)
      integer(default_int), intent(out), optional :: info
      integer(default_int) :: n, lda, lwork, l_info
      complex(dp), allocatable :: work(:)
      complex(dp) :: work_query(1)

      n = size(A, 2, kind=default_int)
      lda = max(1_default_int, size(A, 1, kind=default_int))

      call lapack_getri(n, A, lda, ipiv, work_query, -1_default_int, l_info)
      if (l_info /= 0) then
         if (present(info)) info = l_info
         return
      end if
      lwork = max(1_default_int, int(real(work_query(1)), default_int))
      allocate (work(lwork))
      call lapack_getri(n, A, lda, ipiv, work, lwork, l_info)
      deallocate (work)
      if (present(info)) info = l_info
   end subroutine pic_zgetri

   subroutine pic_ssyev_x(jobz, uplo, n, A, lda, w, info)
      !! SYEV with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobz, uplo
      integer(default_int), intent(in) :: n, lda
      real(sp), intent(inout) :: A(lda, *)
      real(sp), intent(out) :: w(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(sp), allocatable :: work(:)
      real(sp) :: work_query(1)

      call lapack_syev(jobz, uplo, n, A, lda, w, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_syev(jobz, uplo, n, A, lda, w, work, lwork, info)
   end subroutine pic_ssyev_x

   subroutine pic_dsyev_x(jobz, uplo, n, A, lda, w, info)
      !! SYEV with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobz, uplo
      integer(default_int), intent(in) :: n, lda
      real(dp), intent(inout) :: A(lda, *)
      real(dp), intent(out) :: w(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(dp), allocatable :: work(:)
      real(dp) :: work_query(1)

      call lapack_syev(jobz, uplo, n, A, lda, w, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_syev(jobz, uplo, n, A, lda, w, work, lwork, info)
   end subroutine pic_dsyev_x

   subroutine pic_ssyevd_x(jobz, uplo, n, A, lda, w, info)
      !! SYEVD with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobz, uplo
      integer(default_int), intent(in) :: n, lda
      real(sp), intent(inout) :: A(lda, *)
      real(sp), intent(out) :: w(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork, liwork, iwork_query(1)
      real(sp), allocatable :: work(:)
      integer(default_int), allocatable :: iwork(:)
      real(sp) :: work_query(1)

      call lapack_syevd(jobz, uplo, n, A, lda, w, work_query, -1_default_int, iwork_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      liwork = max(1_default_int, iwork_query(1))
      allocate (work(lwork), iwork(liwork))
      call lapack_syevd(jobz, uplo, n, A, lda, w, work, lwork, iwork, liwork, info)
   end subroutine pic_ssyevd_x

   subroutine pic_dsyevd_x(jobz, uplo, n, A, lda, w, info)
      !! SYEVD with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobz, uplo
      integer(default_int), intent(in) :: n, lda
      real(dp), intent(inout) :: A(lda, *)
      real(dp), intent(out) :: w(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork, liwork, iwork_query(1)
      real(dp), allocatable :: work(:)
      integer(default_int), allocatable :: iwork(:)
      real(dp) :: work_query(1)

      call lapack_syevd(jobz, uplo, n, A, lda, w, work_query, -1_default_int, iwork_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      liwork = max(1_default_int, iwork_query(1))
      allocate (work(lwork), iwork(liwork))
      call lapack_syevd(jobz, uplo, n, A, lda, w, work, lwork, iwork, liwork, info)
   end subroutine pic_dsyevd_x

   subroutine pic_sgesvd_x(jobu, jobvt, m, n, A, lda, s, U, ldu, VT, ldvt, info)
      !! GESVD with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobu, jobvt
      integer(default_int), intent(in) :: m, n, lda, ldu, ldvt
      real(sp), intent(inout) :: A(lda, *)
      real(sp), intent(out) :: s(*)
      real(sp), intent(inout) :: U(ldu, *), VT(ldvt, *)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(sp), allocatable :: work(:)
      real(sp) :: work_query(1)

      call lapack_gesvd(jobu, jobvt, m, n, A, lda, s, U, ldu, VT, ldvt, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_gesvd(jobu, jobvt, m, n, A, lda, s, U, ldu, VT, ldvt, work, lwork, info)
   end subroutine pic_sgesvd_x

   subroutine pic_dgesvd_x(jobu, jobvt, m, n, A, lda, s, U, ldu, VT, ldvt, info)
      !! GESVD with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobu, jobvt
      integer(default_int), intent(in) :: m, n, lda, ldu, ldvt
      real(dp), intent(inout) :: A(lda, *)
      real(dp), intent(out) :: s(*)
      real(dp), intent(inout) :: U(ldu, *), VT(ldvt, *)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(dp), allocatable :: work(:)
      real(dp) :: work_query(1)

      call lapack_gesvd(jobu, jobvt, m, n, A, lda, s, U, ldu, VT, ldvt, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_gesvd(jobu, jobvt, m, n, A, lda, s, U, ldu, VT, ldvt, work, lwork, info)
   end subroutine pic_dgesvd_x

   subroutine pic_sgeev_x(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, info)
      !! GEEV with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobvl, jobvr
      integer(default_int), intent(in) :: n, lda, ldvl, ldvr
      real(sp), intent(inout) :: A(lda, *)
      real(sp), intent(out) :: wr(*), wi(*)
      real(sp), intent(inout) :: VL(ldvl, *), VR(ldvr, *)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(sp), allocatable :: work(:)
      real(sp) :: work_query(1)

      call lapack_geev(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_geev(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, work, lwork, info)
   end subroutine pic_sgeev_x

   subroutine pic_dgeev_x(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, info)
      !! GEEV with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobvl, jobvr
      integer(default_int), intent(in) :: n, lda, ldvl, ldvr
      real(dp), intent(inout) :: A(lda, *)
      real(dp), intent(out) :: wr(*), wi(*)
      real(dp), intent(inout) :: VL(ldvl, *), VR(ldvr, *)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(dp), allocatable :: work(:)
      real(dp) :: work_query(1)

      call lapack_geev(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_geev(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, work, lwork, info)
   end subroutine pic_dgeev_x

   subroutine pic_sgels_x(trans, m, n, nrhs, A, lda, B, ldb, info)
      !! GELS with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: trans
      integer(default_int), intent(in) :: m, n, nrhs, lda, ldb
      real(sp), intent(inout) :: A(lda, *)
      real(sp), intent(inout) :: B(ldb, *)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(sp), allocatable :: work(:)
      real(sp) :: work_query(1)

      call lapack_gels(trans, m, n, nrhs, A, lda, B, ldb, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_gels(trans, m, n, nrhs, A, lda, B, ldb, work, lwork, info)
   end subroutine pic_sgels_x

   subroutine pic_dgels_x(trans, m, n, nrhs, A, lda, B, ldb, info)
      !! GELS with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: trans
      integer(default_int), intent(in) :: m, n, nrhs, lda, ldb
      real(dp), intent(inout) :: A(lda, *)
      real(dp), intent(inout) :: B(ldb, *)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(dp), allocatable :: work(:)
      real(dp) :: work_query(1)

      call lapack_gels(trans, m, n, nrhs, A, lda, B, ldb, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_gels(trans, m, n, nrhs, A, lda, B, ldb, work, lwork, info)
   end subroutine pic_dgels_x

   subroutine pic_sgeqrf_x(m, n, A, lda, tau, info)
      !! GEQRF with explicit dimensions; the work space is allocated here
      integer(default_int), intent(in) :: m, n, lda
      real(sp), intent(inout) :: A(lda, *)
      real(sp), intent(out) :: tau(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(sp), allocatable :: work(:)
      real(sp) :: work_query(1)

      call lapack_geqrf(m, n, A, lda, tau, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_geqrf(m, n, A, lda, tau, work, lwork, info)
   end subroutine pic_sgeqrf_x

   subroutine pic_dgeqrf_x(m, n, A, lda, tau, info)
      !! GEQRF with explicit dimensions; the work space is allocated here
      integer(default_int), intent(in) :: m, n, lda
      real(dp), intent(inout) :: A(lda, *)
      real(dp), intent(out) :: tau(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      real(dp), allocatable :: work(:)
      real(dp) :: work_query(1)

      call lapack_geqrf(m, n, A, lda, tau, work_query, -1_default_int, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(work_query(1), default_int))
      allocate (work(lwork))
      call lapack_geqrf(m, n, A, lda, tau, work, lwork, info)
   end subroutine pic_dgeqrf_x

   subroutine pic_strtri_x(uplo, diag, n, A, lda, info)
      !! TRTRI with explicit dimensions; forwards to LAPACK unchanged
      character(len=1), intent(in) :: uplo, diag
      integer(default_int), intent(in) :: n, lda
      real(sp), intent(inout) :: A(lda, *)
      integer(default_int), intent(out) :: info

      call lapack_trtri(uplo, diag, n, A, lda, info)
   end subroutine pic_strtri_x

   subroutine pic_dtrtri_x(uplo, diag, n, A, lda, info)
      !! TRTRI with explicit dimensions; forwards to LAPACK unchanged
      character(len=1), intent(in) :: uplo, diag
      integer(default_int), intent(in) :: n, lda
      real(dp), intent(inout) :: A(lda, *)
      integer(default_int), intent(out) :: info

      call lapack_trtri(uplo, diag, n, A, lda, info)
   end subroutine pic_dtrtri_x

   subroutine pic_ssygst_x(itype, uplo, n, A, lda, B, ldb, info)
      !! SYGST with explicit dimensions; forwards to LAPACK unchanged
      character(len=1), intent(in) :: uplo
      integer(default_int), intent(in) :: itype, n, lda, ldb
      real(sp), intent(inout) :: A(lda, *)
      real(sp), intent(in) :: B(ldb, *)
      integer(default_int), intent(out) :: info

      call lapack_sygst(itype, uplo, n, A, lda, B, ldb, info)
   end subroutine pic_ssygst_x

   subroutine pic_dsygst_x(itype, uplo, n, A, lda, B, ldb, info)
      !! SYGST with explicit dimensions; forwards to LAPACK unchanged
      character(len=1), intent(in) :: uplo
      integer(default_int), intent(in) :: itype, n, lda, ldb
      real(dp), intent(inout) :: A(lda, *)
      real(dp), intent(in) :: B(ldb, *)
      integer(default_int), intent(out) :: info

      call lapack_sygst(itype, uplo, n, A, lda, B, ldb, info)
   end subroutine pic_dsygst_x

   subroutine pic_cheev_x(jobz, uplo, n, A, lda, w, info)
      !! HEEV with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobz, uplo
      integer(default_int), intent(in) :: n, lda
      complex(sp), intent(inout) :: A(lda, *)
      real(sp), intent(out) :: w(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      complex(sp), allocatable :: work(:)
      real(sp), allocatable :: rwork(:)
      complex(sp) :: work_query(1)

      allocate (rwork(max(1_default_int, 3*n - 2)))
      call lapack_heev(jobz, uplo, n, A, lda, w, work_query, -1_default_int, rwork, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(real(work_query(1)), default_int))
      allocate (work(lwork))
      call lapack_heev(jobz, uplo, n, A, lda, w, work, lwork, rwork, info)
   end subroutine pic_cheev_x

   subroutine pic_zheev_x(jobz, uplo, n, A, lda, w, info)
      !! HEEV with explicit dimensions; the work space is allocated here
      character(len=1), intent(in) :: jobz, uplo
      integer(default_int), intent(in) :: n, lda
      complex(dp), intent(inout) :: A(lda, *)
      real(dp), intent(out) :: w(*)
      integer(default_int), intent(out) :: info
      integer(default_int) :: lwork
      complex(dp), allocatable :: work(:)
      real(dp), allocatable :: rwork(:)
      complex(dp) :: work_query(1)

      allocate (rwork(max(1_default_int, 3*n - 2)))
      call lapack_heev(jobz, uplo, n, A, lda, w, work_query, -1_default_int, rwork, info)
      if (info /= 0) return
      lwork = max(1_default_int, int(real(work_query(1)), default_int))
      allocate (work(lwork))
      call lapack_heev(jobz, uplo, n, A, lda, w, work, lwork, rwork, info)
   end subroutine pic_zheev_x

end module pic_lapack_interfaces
