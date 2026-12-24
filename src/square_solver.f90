module square_solver
   use common, only: dp
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
contains
   subroutine solve_q(o, h, src, ev, x, se, n, e, w)
      complex(dp), intent(in) :: o(:, :), h(:, :), src(:), x(:, :)
      real(dp), intent(in) :: ev(:), se(:)
      integer, intent(out) :: n
      real(dp), intent(out) :: e(:), w(:)
      integer i, d
      real(dp), allocatable :: a(:)
      complex(dp), allocatable :: v(:, :), z(:, :), m(:, :), y(:, :), p(:)
      d = size(ev)
      if (d == 0 .or. size(se) /= d .or. size(src) /= d .or. min(size(e), size(w)) < d) error stop 'square vector dimensions'
      if (any(shape(o) /= [d, d]) .or. any(shape(h) /= [d, d]) .or. any(shape(x) /= [d, d])) error stop 'square matrix dimensions'
      if (.not. all(ieee_is_finite(se)) .or. any(se < 0) .or. .not. all(ieee_is_finite(ev))) error stop 'bad overlap uncertainties'
      allocate (v(d, d))
      n = 0
      e = 0
      w = 0
      do i = 1, d
         if (ev(i) <= max(1.e-12_dp, 1.e-6_dp*ev(d), 5*se(i))) cycle
         n = n + 1
         v(:, n) = x(:, i)
      end do
      if (n == 0) return
      allocate (a(n), z(d, n), m(n, n), y(n, n), p(n))
      m = matmul(conjg(transpose(v(:, :n))), matmul(o, v(:, :n)))
      call diag_complex(m, a)
      if (minval(a) <= 0) error stop 'retained metric not positive'
      z = matmul(v(:, :n), m)
      do i = 1, n
         z(:, i) = z(:, i)/sqrt(a(i))
      end do
      y = matmul(conjg(transpose(z)), matmul(h, z))
      call diag_complex(y, e(1:n))
      p = matmul(conjg(transpose(y)), matmul(conjg(transpose(z)), matmul(o, src)))
      w(:n) = abs(p)**2
   end subroutine
   subroutine diag_complex(a, e)
      complex(dp) a(:, :)
      real(dp) e(:)
      complex(dp), allocatable :: tmp(:)
      real(dp), allocatable :: rt(:)
      integer n, info
      n = size(a, 1)
      if (n < 1 .or. size(a, 2) /= n .or. size(e) < n) error stop 'bad ZHEEV dimensions'
      if (.not. all(ieee_is_finite(real(a))) .or. .not. all(ieee_is_finite(aimag(a)))) error stop 'nonfinite complex matrix'
      allocate (tmp(70*n), rt(3*n))
      a = (a + conjg(transpose(a)))/2
      call zheev('V', 'U', n, a, n, e, tmp, size(tmp), rt, info)
      if (info /= 0) error stop 'ZHEEV'
   end subroutine
end module
