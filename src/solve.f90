module solve
   use common, only: dp
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
contains
   subroutine diag(a, v)
      real(dp), intent(inout) :: a(:, :)
      real(dp), intent(out) :: v(:)
      real(dp), allocatable :: buf(:)
      integer n, info
      n = size(a, 1)
      if (n < 1 .or. size(a, 2) /= n .or. size(v) < n) error stop 'bad DSYEV dimensions'
      if (.not. all(ieee_is_finite(a))) error stop 'nonfinite real Hamiltonian or metric'
      allocate (buf(70*n))
      a = .5_dp*(a + transpose(a))
      call dsyev('V', 'U', n, a, n, v, buf, size(buf), info)
      if (info /= 0) error stop 'DSYEV failed'
   end subroutine
   subroutine gevp(o, h, src, relative, noise, b5, rank, omega, weight, tau)
      ! Solve with <i|source> = (O src)_i. H is already relative to the parent.
      real(dp), intent(in) :: o(:, :), h(:, :), src(:), relative, noise
      logical, intent(in) :: b5
      integer, intent(out) :: rank
      real(dp), intent(out) :: omega(:), weight(:), tau
      real(dp), allocatable :: u(:, :), b(:, :), p(:, :), small(:, :), a(:), v(:), s(:), ev(:)
      real(dp) norm
      integer n, i
      n = size(src)
      if (n < 1 .or. any(shape(o) /= [n, n]) .or. any(shape(h) /= [n, n])) error stop 'GEVP input dimensions'
      if (size(weight) < n .or. size(omega) < n) error stop 'GEVP output dimensions'
      if (.not. all(ieee_is_finite([relative, noise])) .or. min(relative, noise) < 0) error stop 'bad cutoff'
      if (.not. all(ieee_is_finite(src)) .or. .not. all(ieee_is_finite(h))) error stop 'nonfinite source or Hamiltonian'
      omega = 0
      weight = 0
      allocate (u(n, n), b(n, n), a(n), s(n))
      u = o
      call diag(u, a)
      if (a(n) <= 0) error stop 'overlap is not positive in any direction'
      ! The numerical floor excludes a roundoff copy of the projected-out
      ! source direction when the requested physical cutoffs are both zero.
      tau = max(relative*a(n), noise, n*epsilon(1._dp)*a(n))
      if (b5) tau = max(tau, -5*a(1))
      s = matmul(o, src)
      norm = dot_product(s, src)
      rank = 0
      if (b5 .and. any(src /= 0)) then
         if (norm <= 0) error stop 'nonpositive norm of physical source'
         rank = 1
         b(:, 1) = src/sqrt(norm)
         allocate (p(n, n))
         do i = 1, n
            p(:, i) = -src*s(i)/norm
            p(i, i) = p(i, i) + 1
         end do
         u = matmul(transpose(p), matmul(o, p))
         call diag(u, a)
         ! All complement columns are orthogonal to the source in the O metric.
         u = matmul(p, u)
      end if
      do i = 1, n
         if (a(i) <= tau) cycle
         if (rank == n) error stop 'metric rank exceeds basis size'
         rank = rank + 1
         b(:, rank) = u(:, i)/sqrt(a(i))
      end do
      ! Empty sectors are possible for the zero spin source. Never insert an
      ! arbitrary pole below the requested threshold.
      if (rank == 0) return
      allocate (small(rank, rank), ev(rank), v(rank))
      small = matmul(transpose(b(:, :rank)), matmul(h, b(:, :rank)))
      call diag(small, ev)
      v = matmul(transpose(b(:, :rank)), s)
      omega(:rank) = ev
      weight(:rank) = matmul(transpose(small), v)**2
      if (.not. all(ieee_is_finite(weight(:rank)))) error stop 'nonfinite GEVP weight'
      if (b5 .and. abs(sum(weight(:rank)) - norm) > 1.e-7_dp*max(1._dp, norm)) error stop 'source sum rule'
   end subroutine
   subroutine solve4(o, h, n, e, w, rank)
      ! Column 1 is the physical S^z source; columns 2:n+1 are variational.
      integer, intent(in) :: n
      real(dp), intent(in) :: o(:, :), h(:, :)
      integer, intent(out) :: rank
      real(dp), intent(out) :: e(:), w(:)
      real(dp), allocatable :: b(:, :), d(:), u(:, :), k(:, :), scale(:), s(:)
      integer i, j
      allocate (b(n, n), d(n), u(n, n), scale(n))
      do i = 1, n
         if (o(i + 1, i + 1) <= 0) error stop 'nonpositive diagonal'
         scale(i) = 1/sqrt(o(i + 1, i + 1))
      end do
      do i = 1, n
         u(:, i) = scale*o(2:n + 1, i + 1)*scale(i)
      end do
      call diag(u, d)
      rank = 0
      do j = 1, n
         if (d(j) <= d(n)*1.e-10_dp) cycle
         if (rank == n) error stop 'metric rank exceeds basis size'
         rank = rank + 1
         b(:, rank) = scale*u(:, j)/sqrt(d(j))
      end do
      allocate (k(rank, rank), s(rank))
      k = matmul(transpose(b(:, :rank)), matmul(h(2:n + 1, 2:n + 1), b(:, :rank)))
      call diag(k, e)
      s = matmul(transpose(b(:, :rank)), o(2:n + 1, 1))
      w(1:rank) = matmul(transpose(k), s)**2
   end subroutine
end module
