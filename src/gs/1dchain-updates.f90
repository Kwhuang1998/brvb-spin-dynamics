! Positive AB amplitudes h(r), r=1,3,...,127. Fix the scale by h(1)=1.
module chain_updates
   use common, only: dp, pi, ieee_is_finite
   use rvb_linalg, only: symmetric_eigh
   implicit none
   integer, parameter :: ndim = 63, memory = 10
   type history
      integer :: used = 0
      real(dp) :: s(ndim, memory) = 0, y(ndim, memory) = 0, rho(memory) = 0
   end type
contains
   subroutine mf_start(twos, mode, amp)
      integer, intent(in)::twos
      character(*), intent(in)::mode
      real(dp), intent(out)::amp(64)
      real(dp) :: k(256), v(256), rho, lo, hi
      integer i
      k = [(i*pi/128, i=0, 255)]
      rho = 0
      if (mode == 'mf') then
         ! Finite-size number equation. This path reads no optimized data.
         lo = 0
         hi = 1
         do i = 1, 80
            rho = (lo + hi)/2
            if (sum(1/sqrt(sin(k)**2 + (rho*cos(k))**2))/256 > twos + 1) then
               lo = rho
            else
               hi = rho
            end if
         end do
      else if (mode /= 'c1') then
         error stop 'start = mf, c1 or paper'
      end if
      v = cos(k)/(1 + sqrt(sin(k)**2 + (rho*cos(k))**2))
      do i = 1, 64
         amp(i) = dot_product(cos((2*i - 1)*k), v)
      end do
      amp = amp/amp(1)
      if (minval(amp) <= 0 .or. .not. all(ieee_is_finite(amp))) error stop 'nonpositive mean-field seed'
   end subroutine

   subroutine direction(metric, g, method, b, step)
      real(dp), intent(in)::metric(ndim, ndim), g(ndim)
      character(*), intent(in)::method
      type(history), intent(in)::b
      real(dp), intent(out)::step(ndim)
      real(dp)::u(ndim, ndim), ev(ndim), alpha(memory), gamma
      integer i, j, info
      if (method == 'sr') then
         ! Regularize the Hermitian bra-ket metric before solving for the step.
         u = metric
         call symmetric_eigh(u, ev)
         do i = 1, ndim
            u(:, i) = u(:, i)*sqrt(max(ev(i), 1.e-4_dp))
         end do
         u = matmul(u, transpose(u))
         do i = 1, ndim
            u(i, i) = u(i, i) + .02_dp*max(metric(i, i), 0._dp)
         end do
         step = -.25_dp*g
         call dposv('U', ndim, 1, u, ndim, step, ndim, info)
         if (info /= 0) error stop 'SR solve failed'
      else if (method == 'lbfgs') then
         step = g
         do i = b%used, 1, -1
            alpha(i) = b%rho(i)*dot_product(b%s(:, i), step)
            step = step - alpha(i)*b%y(:, i)
         end do
         j = b%used
         gamma = 1
         if (j > 0) gamma = 1/(b%rho(j)*sum(b%y(:, j)**2))
         step = step*gamma
         do i = 1, j
            step = step + b%s(:, i)*(alpha(i) - b%rho(i)*dot_product(b%y(:, i), step))
         end do
         step = -step
      else
         error stop 'method = sr or lbfgs'
      end if
      if (.not. all(ieee_is_finite(step))) error stop 'nonfinite search direction'
      step = step*min(1._dp, .04_dp/max(1.e-30_dp, maxval(abs(step))))
   end subroutine

   subroutine update_history(b, step, y)
      type(history), intent(inout)::b
      real(dp), intent(in)::step(ndim), y(ndim)
      real(dp) sy
      integer j
      sy = dot_product(step, y)
      if (sy <= max(1.e-16_dp, 1.e-8_dp*norm2(step)*norm2(y))) return
      if (b%used == memory) then
         b%s(:, 1:memory - 1) = b%s(:, 2:)
         b%y(:, 1:memory - 1) = b%y(:, 2:)
         b%rho(1:memory - 1) = b%rho(2:)
      end if
      j = min(memory, b%used + 1)
      b%used = j
      b%s(:, j) = step
      b%y(:, j) = y
      b%rho(j) = 1/sy
   end subroutine

   subroutine derivatives(e, bra, ket, g, metric)
      real(dp), intent(in)::e(:), bra(:, :), ket(:, :)
      real(dp), intent(out)::g(ndim), metric(ndim, ndim)
      real(dp) n, mu(ndim), nu(ndim)
      integer i
      n = real(size(e), dp)
      mu = sum(bra, dim=2)/n
      nu = sum(ket, dim=2)/n
      metric = matmul(bra, transpose(ket))/n
      do i = 1, ndim
         metric(:, i) = metric(:, i) - mu*nu(i)
      end do
      metric = (metric + transpose(metric))/2
      g = matmul(bra + ket, e - sum(e)/n)/n
   end subroutine
end module
