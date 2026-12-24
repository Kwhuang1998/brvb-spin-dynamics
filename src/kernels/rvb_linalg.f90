module rvb_linalg
   use rvb_precision
   implicit none
   private
   public :: symmetric_eigh, hermitian_eigh, hermitize, sr_direction, matrix_cross
   interface
      subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
         import dp
         character, intent(in) :: jobz, uplo
         integer, intent(in) :: n, lda, lwork
         real(dp), intent(inout) :: a(lda, *), work(*)
         real(dp), intent(out) :: w(*)
         integer, intent(out) :: info
      end subroutine
      subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
         import dp
         character, intent(in) :: jobz, uplo
         integer, intent(in) :: n, lda, lwork
         complex(dp), intent(inout) :: a(lda, *), work(*)
         real(dp), intent(out) :: w(*), rwork(*)
         integer, intent(out) :: info
      end subroutine
      subroutine zgemm(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
         import dp
         character, intent(in) :: ta, tb
         integer, intent(in) :: m, n, k, lda, ldb, ldc
         complex(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
         complex(dp), intent(inout) :: c(ldc, *)
      end subroutine
   end interface
contains
   subroutine symmetric_eigh(a, w)
      real(dp), intent(inout) :: a(:, :)
      real(dp), intent(out) :: w(:)
      real(dp), allocatable :: work(:)
      real(dp) :: query(1)
      integer :: n, info, lwork
      n = size(a, 1)
      if (n == 0) return
      call dsyev('V', 'U', n, a, n, w, query, -1, info)
      call require(info == 0, 'DSYEV workspace query')
      lwork = max(1, int(query(1)))
      allocate (work(lwork))
      call dsyev('V', 'U', n, a, n, w, work, lwork, info)
      call require(info == 0, 'DSYEV failed')
   end subroutine
   subroutine hermitian_eigh(a, w, ok)
      complex(dp), intent(inout) :: a(:, :)
      real(dp), intent(out) :: w(:)
      logical, intent(out), optional :: ok
      complex(dp), allocatable :: work(:)
      complex(dp) :: query(1)
      real(dp), allocatable :: rwork(:)
      integer :: n, info, lwork
      n = size(a, 1)
      if (present(ok)) ok = .true.
      if (n == 0) return
      allocate (rwork(max(1, 3*n - 2)))
      call zheev('V', 'U', n, a, n, w, query, -1, rwork, info)
      if (info /= 0) then
         if (present(ok)) then
            ok = .false.
            return
         end if
         call require(.false., 'ZHEEV workspace query')
      end if
      lwork = max(1, int(real(query(1), dp)))
      allocate (work(lwork))
      call zheev('V', 'U', n, a, n, w, work, lwork, rwork, info)
      if (present(ok)) then
         ok = info == 0
      else
         call require(info == 0, 'ZHEEV failed')
      end if
   end subroutine
   subroutine hermitize(a)
      complex(dp), intent(inout) :: a(:, :)
      integer :: i, j
      complex(dp) :: v
      do i = 1, size(a, 1)
         a(i, i) = cmplx(real(a(i, i), dp), 0.0_dp, dp)
         do j = i + 1, size(a, 1)
            v = .5_dp*(a(i, j) + conjg(a(j, i)))
            a(i, j) = v
            a(j, i) = conjg(v)
         end do
      end do
   end subroutine
   subroutine matrix_cross(left, right, k, out, add)
      ! out += conj(left(:,1:k)) * transpose(right(:,1:k)); column-major BLAS.
      complex(dp), intent(in), contiguous :: left(:, :), right(:, :)
      integer, intent(in) :: k
      complex(dp), intent(inout), contiguous :: out(:, :)
      logical, intent(in) :: add
      complex(dp) :: cl(size(left, 1), k), beta
      integer :: d
      d = size(left, 1)
      beta = czero
      if (add) beta = cone
      if (d == 0) return
      if (k == 0) then
         if (.not. add) out = czero
         return
      end if
      cl = conjg(left(:, :k))
      call zgemm('N', 'T', d, d, k, cone, cl, d, right, size(right, 1), beta, out, d)
   end subroutine
   subroutine sr_direction(s, g, fisher, dt, shift, abs_floor, relative_floor, max_step, trust, delta, eigenvalues)
      real(dp), intent(in) :: s(:, :), g(:), fisher(:, :), dt, shift, abs_floor, relative_floor, max_step, trust
      real(dp), intent(out) :: delta(:), eigenvalues(:)
      real(dp) :: u(size(g), size(g)), w(size(g)), v(size(g)), floorv, dist, scale
      integer :: i, p
      p = size(g)
      if (p == 0) return
      u = .5_dp*(s + transpose(s))
      call symmetric_eigh(u, eigenvalues)
      ! Only the SR preconditioner is regularized. Never apply this to spectral O.
      u = .5_dp*(s + transpose(s))
      do i = 1, p
         u(i, i) = u(i, i) + shift*max(s(i, i), abs_floor)
      end do
      call symmetric_eigh(u, w)
      floorv = max(abs_floor, relative_floor*max(maxval(w), 0.0_dp))
      v = matmul(transpose(u), g)/max(w, floorv)
      delta = -.5_dp*dt*matmul(u, v)
      scale = min(1.0_dp, max_step/max(maxval(abs(delta)), tiny(1.0_dp)))
      delta = delta*scale
      dist = .5_dp*dot_product(delta, matmul(fisher, delta))
      if (dist > trust .and. trust > 0) delta = delta*sqrt(trust/dist)
      call require(all(ieee_is_finite(delta)), 'nonfinite SR update')
   end subroutine
end module
