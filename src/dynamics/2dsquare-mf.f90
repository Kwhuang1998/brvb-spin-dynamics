! Thermodynamic-limit square lattice. Midpoint integration and singular-cell correction.
program square_mf
   use common
   implicit none
   integer, parameter :: m = 192, nf = 16384, nw = 3000
   real(dp), parameter :: step = .0005_dp, width = .10_dp
   real(dp) :: s1, s2, inv, rbar, n0, lam, amp, x, y, g, r, err, t, im
   real(dp) :: ref(7), bp(7), peaks(0:575), rw(0:575), freq(0:nw)
   real(dp), allocatable :: z(:, :), cont(:, :)
   complex(dp) :: ker(0:nf - 1)
   integer j, i, f, h, n, full
   full = opt(1, 0)
   n = 3072
   if (full /= 0 .and. full /= 1) error stop '2dsquare-mf 0 (cached) or 1 (full)'
   call integral(n/2, s1, s2)
   call integral(n, im, rbar)
   inv = 2*im - s1
   rbar = (8*rbar - s2)/7
   n0 = 2 - inv
   lam = 2*(2 - rbar)
   amp = lam/sqrt(8._dp)
   call open_data(f, 'table/square_MF')
   read (f, *) ref
   close (f)
   bp = [amp, lam, n0, n0/2, inv, rbar, -1.5_dp*amp**2]
   call check('square bulk saddle', maxval(abs(ref - bp)), 1.e-9_dp)
   call output(h, 'square_MF', 'A, lambda/J, condensate n0, m_s, average 1/r, average r, energy/(NJ)')
   write (h, '(7es25.16)') bp
   close (h)
   allocate (z(0:nw, 0:575), cont(0:nw, 0:575))
   freq = [(i*.002_dp, i=0, nw)]
   call open_data(f, 'F13/SBMFT_path')
   err = 0
   do j = 0, 575
      read (f, *) ref
      call position(j, x, y)
      g = (cos(pi*x) + cos(pi*y))*.5_dp
      r = sqrt((1 - g)*(1 + g))
      peaks(j) = lam*r
      rw(j) = (1 - g)/r
      err = max(err, abs(peaks(j) - ref(5)), abs(rw(j)*n0/4 - ref(6)), abs(ref(2) - x), abs(ref(3) - y))
   end do
   close (f)
   call check('F13b coherent modes', err, 1.e-8_dp)
   if (full == 0) then
      call open_data(f, 'F13/SBMFT_continuum')
      do i = 0, nw
         read (f, *) t, cont(i, :)
         if (abs(t - i*.002_dp) > 1.e-10_dp) error stop 'continuum frequency grid'
      end do
      close (f)
   else
      do i = 0, nf - 1
         ker(i) = gauss/width*exp(-.5_dp*(min(i, nf - i)*step/width)**2)
      end do
      call fft(ker, -1)
      !$omp parallel do schedule(dynamic)
      do j = 0, 575
         call continuum(j, cont(:, j))
      end do
      !$omp end parallel do
   end if
   do j = 0, 575
      z(:, j) = cont(:, j) + rw(j)*n0/4*gauss/width*exp(-.5_dp*((freq - peaks(j))/width)**2)
   end do
   if (full /= 0) call grid('F13/SBMFT_continuum', cont, .002_dp, 2.e-6_dp)
   call grid('F13/SBMFT_grid', z, .002_dp, 2.e-6_dp)
contains
   subroutine position(j, a, b)
      integer j
      real(dp) a, b, u
      u = (mod(j, m) + .5_dp)/m
      select case (j/m)
      case (0)
         a = u
         b = 0
      case (1)
         a = 1
         b = u
      case (2)
         a = 1 - u
         b = 1 - u
      case default
         error stop 'invalid square path segment'
      end select
   end subroutine
   subroutine integral(nn, v, w)
      integer nn, i, j
      real(dp) v, w, ct(nn), z, u, t1, t2
      ct = [(cos((i - .5_dp)*(2*pi/nn)), i=1, nn)]
      v = 0
      w = 0
      do i = 1, nn/2
         t1 = 0
         t2 = 0
         do j = 1, nn
            z = (ct(i) + ct(j))/2
            u = sqrt((1 - z)*(1 + z))
            t1 = t1 + 1/u
            t2 = t2 + u
         end do
         v = v + t1
         w = w + t2
      end do
      v = 2*v/nn**2
      w = 2*w/nn**2
   end subroutine
   subroutine continuum(j, res)
      integer j, i, l, ix, iy, ix0
      real(dp) res(0:nw), ct(0:2*n - 1), a, b, g, gp, r, rp, p, val, frac, fact, scale, xx, yy
      complex(dp), allocatable :: buf(:)
      allocate (buf(0:nf - 1))
      buf = 0
      call position(j, xx, yy)
      ix = nint(n*xx/2)
      iy = nint(n*yy/2)
      ct(0:n - 1) = [(cos((i + .5_dp)*(2*pi/n)), i=0, n - 1)]
      ct(n:) = ct(0:n - 1)
      fact = lam/step
      scale = 1._dp/(8*n*n)
      do i = 0, n/2 - 1
         a = ct(i)
         b = ct(i + ix)
         do l = 0, n - 1
            g = (a + ct(l))/2
            gp = (b + ct(l + iy))/2
            r = sqrt((1 - g)*(1 + g))
            rp = sqrt((1 - gp)*(1 + gp))
            p = fact*(r + rp)
            val = ((g - gp)**2 + (r - rp)**2)/(r*rp)*scale
            ix0 = int(p)
            frac = p - ix0
            buf(ix0) = buf(ix0) + (1 - frac)*val
            buf(ix0 + 1) = buf(ix0 + 1) + frac*val
         end do
      end do
      call fft(buf, -1)
      buf = buf*ker
      call fft(buf, 1)
      res = max(0._dp, real(buf(0:4*nw:4), dp)/nf + (inv - im)*rw(j)/4*gauss/width*exp(-.5_dp*((freq - peaks(j))/width)**2))
   end subroutine
   subroutine fft(buf, signum)
      complex(dp) buf(0:), tmp, p, w
      integer signum, len, i, j, k, l, span
      len = size(buf)
      j = 0
      do i = 0, len - 1
         if (i < j) then
            tmp = buf(i)
            buf(i) = buf(j)
            buf(j) = tmp
         end if
         k = len/2
         do while (k > 0 .and. j >= k)
            j = j - k
            k = k/2
         end do
         j = j + k
      end do
      span = 1
      do while (span < len)
         p = exp(cmplx(0._dp, signum*pi/span, dp))
         w = 1
         do l = 0, span - 1
            do i = l, len - 1, 2*span
               tmp = w*buf(i + span)
               buf(i + span) = buf(i) - tmp
               buf(i) = buf(i) + tmp
            end do
            w = w*p
         end do
         span = span*2
      end do
   end subroutine
end program
