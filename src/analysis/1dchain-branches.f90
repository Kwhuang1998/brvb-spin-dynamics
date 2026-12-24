program branches
   use common
   implicit none
   integer g, i, j, k, m, f, ios, nc(0:128), ks(0:128)
   real(dp) en(64, 0:128), w(64, 0:128), row(17), s(0:255), lo(0:255), hi(0:255), sm(0:255), l3(0:255), h3(0:255), d(0:255)
   real(dp) peak, maxw, mx, tot, window, err, z(0:128), x, xx, y, y0, v, dy, r0, xi, wt, ss(0:2), tt(0:1), pp(6, 6)
   real(dp), parameter :: big = 1.e20_dp
   do m = 2, 4, 2
      call open_data(f, fig(m)//'/BRVB_poles')
      nc = 0
      en = 0
      w = 0
      do
         read (f, *, iostat=ios) row(:8)
         if (ios < 0) exit
         if (ios /= 0) error stop 'pole format'
         j = nint(row(1))
         if (j < 0 .or. j > 128) error stop 'q index in branch analysis'
         if (nc(j) >= size(en, 1)) error stop 'too many poles at one momentum'
         nc(j) = nc(j) + 1
         en(nc(j), j) = row(4)
         w(nc(j), j) = row(5)
      end do
      close (f)
      s = big
      z = 0
      call output(g, fig(m)//'_bright', &
                  'One momentum: j, q/pi, brightest energy/J, broadened peak/J, single-pole fraction, window fraction (+/-0.18J)')
      if (m == 2) then
         call open_data(f, 'F04/bright_weights')
         read (f, *) row(:13)
      else
         call open_data(f, 'F06/branch')
      end if
      err = 0
      do j = 1, 128
         tot = sum(w(:, j))
         k = maxloc(w(:, j), dim=1, mask=en(:, j) > 0)
         if (k < 1 .or. tot <= 0) error stop 'no positive pole'
         s(j) = en(k, j)
         s(256 - j) = s(j)
         maxw = w(k, j)
         peak = s(j)
         if (nc(j) > 1 .or. m == 2) then
            mx = -1
            do i = 0, 600
               v = val(.01_dp*i)
               if (v > mx) then
                  peak = .01_dp*i
                  mx = v
               end if
            end do
            r0 = max(0._dp, peak - .011_dp)
            dy = (min(6._dp, peak + .011_dp) - r0)/220
            mx = -1
            do i = 0, 220
               v = val(r0 + i*dy)
               if (v > mx) then
                  peak = r0 + i*dy
                  mx = v
               end if
            end do
         end if
         window = sum(w(:, j), mask=abs(en(:, j) - peak) <= .18_dp .and. en(:, j) > 0)
         z(j) = window/tot
         write (g, '(i5,5es25.16)') j, j/128._dp, s(j), peak, maxw/tot, z(j)
         if (m == 2) then
            read (f, *) row(:13)
            err = max(err, abs(z(j) - row(12)), abs(row(3) - peak))
         else
            read (f, *) row
            err = max(err, abs(z(j) - row(14)), abs(row(8) - s(j)))
         end if
      end do
      close (f)
      close (g)
      call check(fig(m)//' peak window', err, 1.e-8_dp)
      call env(s, s, lo, hi)
      d = lo - s
      do j = 2, 64
         if (d(j - 1) < 0 .and. minval(d(j:j + 2)) >= 0) exit
      end do
      if (j > 64) error stop 'no stable crossing'
      ! Energy crossing. The approximate weight-based onset is a separate diagnostic.
      print '(a,i1,a,f13.9)', 'S=', m/2, ' kinematic crossing q/pi ', (j - 1 - d(j - 1)/(d(j) - d(j - 1)))/128
      if (m == 4) cycle
      ! The archived lower-envelope construction starts at j=36.
      if (j /= 36) error stop 'crossing'
      do i = 0, 255
         if (min(i, 256 - i) < j) s(i) = big
      end do
      call env(s, s, lo, hi)
      call env(lo, s, l3, h3)
      sm = min(s, lo, l3)
      call env(sm, sm, lo, hi)
      call env(lo, sm, l3, s)
      call env(hi, sm, d, h3)
      call open_data(f, 'F04/thresholds')
      call output(g, 'F04_edges', 'q/pi, lower 2, lower 3, upper 2, upper 3, lower envelope (energies /J)')
      err = 0
      do i = 0, 128
         read (f, *) row(:6)
         err = max(err, maxval(abs([lo(i), l3(i), hi(i), h3(i)] - row(2:5))))
         write (g, '(6es25.16)') i/128._dp, lo(i), l3(i), hi(i), h3(i), min(lo(i), l3(i))
      end do
      close (f)
      close (g)
      call check('F04 thresholds', err, 1.e-10_dp)
      call open_data(f, 'F04/screening')
      do i = 0, 128
         read (f, *) row(:10)
         ks(i) = nint(row(4))
      end do
      close (f)
      if (sum(ks(36:)) /= 90) error stop 'retained sectors'
      ! Locally weighted regression of the unsmoothed window intensities.
      call open_data(f, 'F04/LOESS')
      call output(g, 'F04_loess', 'One plot point: q/pi, local-linear Z')
      err = 0
      do k = 0, 1104
         x = 36 + k/12._dp
         ss = 0
         tt = 0
         do i = 36, 128
            if (ks(i) == 0) cycle
            xi = (i - x)/3
            wt = exp(-.5_dp*xi*xi)
            ss = ss + wt*[1._dp, xi, xi*xi]
            tt = tt + wt*z(i)*[1._dp, xi]
         end do
         y = (ss(2)*tt(0) - ss(1)*tt(1))/(ss(0)*ss(2) - ss(1)**2)
         read (f, *) xx, y0
         err = max(err, abs(y - y0))
         write (g, '(2es25.16)') x/128, y
      end do
      close (g)
      close (f)
      call check('F04 LOESS', err, 1.e-9_dp)
      ! The last, graphics-only smoothing step uses the archived piecewise cubic.
      call open_data(f, 'F04/spline')
      do k = 1, 6
         read (f, *) pp(:, k)
      end do
      close (f)
      call open_data(f, 'F04/Z_curve')
      call output(g, 'F04_Z', 'One display point: q/pi, Z, archived cubic')
      k = 1
      err = 0
      do i = 1, 1500
         read (f, *) x, y0
         if (x > pp(2, k)) k = k + 1
         xx = x - pp(1, k)
         y = pp(3, k) + xx*(pp(4, k) + xx*(pp(5, k) + xx*pp(6, k)))
         write (g, '(2es25.16)') x, y
         err = max(err, abs(y0 - y))
      end do
      close (f)
      close (g)
      call check('F04 spline', err, 1.e-11_dp)
   end do
   do m = 1, 4
      if (m == 2) cycle
      call output(f, fig(m)//'_guides', 'One q: q/pi, LSWT/J or lower/J and upper/J for S=1/2')
      do i = 0, 1024
         x = i/1024._dp
         if (m == 1) then
            write (f, '(3es25.16)') x, .5_dp*pi*abs(sin(pi*x)), pi*abs(sin(.5_dp*pi*x))
         else
            write (f, '(2es25.16)') x, sqrt(real(m*(m + 2), dp))*abs(sin(pi*x))
         end if
      end do
      close (f)
   end do
contains
   real(dp) function val(x)
      real(dp) x
      val = sum(w(:, j)*exp(-.5_dp*((en(:, j) - x)/.08_dp)**2), mask=en(:, j) > 0)
   end function
   subroutine env(x, y, emin, emax)
      real(dp) x(0:255), y(0:255), emin(0:255), emax(0:255), a(0:255)
      integer i, j
      do i = 0, 255
         a = x + [(y(modulo(i - j, 256)), j=0, 255)]
         emin(i) = minval(a)
         emax(i) = maxval(a)
      end do
   end subroutine
end program
