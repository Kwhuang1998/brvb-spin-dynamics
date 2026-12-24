! Schwinger bosons. Momentum shifted by pi/2 from the sine convention.
program chain_mf
   use common
   implicit none
   integer, parameter :: L = 256
   integer i, j, k, r, m, f, g, h, a, b, p, t, n
   real(dp) rho, lam, A0, s, x, gap, lg, err, chi, ref(7), row(7), wr(4), vec(6)
   real(dp) ck(0:L - 1), wk(0:L - 1), u(0:L - 1), v(0:L - 1), ep(0:L - 1), sig(0:L - 1)
   real(dp) gr(0:L - 1), fr(0:L - 1), corr(0:L - 1), cr, sp, energy, w, pair(7), str
   ck = cos([(2*pi*i/L, i=0, L - 1)])
   call open_data(f, 'F01/gap_bulk')
   call output(g, 'F01_gap', 'One spin per row: S, bulk spin gap/J, large-S approximation/J')
   err = 0
   do i = 0, 300
      read (f, *) s, gap, lg
      call saddle(2*s, .true.)
      x = 16*s*exp(-pi*(s + .5_dp))
      err = max(err, abs(gap - 2*lam*rho), abs(lg - x))
      write (g, '(3es25.16)') s, 2*lam*rho, x
   end do
   close (f)
   close (g)
   call check('F01 bulk gap and asymptote', err, 1.e-10_dp)
   call open_data(f, 'table/mf_saddles')
   call output(g, 'MF_saddles', 'One saddle: 2S, L (0=bulk), A in paper, lambda/J, rho, spin gap/J, E/(NJ)')
   do m = 1, 4
      do n = 1, 2
         read (f, *) ref
         call saddle(real(m, dp), n == 2)
         row = [real(m, dp), ref(2), A0, lam, rho, 2*lam*rho, -.75_dp*A0*A0]
         call check('chain saddle '//tag(m), maxval(abs(row - ref)), 2.e-10_dp)
         write (g, '(7es25.16)') row
         if (n == 2) cycle
         wk = sqrt((1 - ck)*(1 + ck) + (rho*ck)**2)
         u = sqrt((1 + wk)/(2*wk))
         v = sqrt(1 - rho**2)*ck/(2*wk*u)
         ep = lam*wk
         call open_data(h, fig(m)//'/SBMFT_poles')
         call output(p, fig(m)//'_MF_modes', 'One ordered pair: j=qL/(2pi), k index, omega/J, Wmp, Wzz, Wdot')
         sig = 0
         err = 0
         chi = 0
         do j = 0, L - 1
            do k = 0, L - 1
               t = mod(k + j, L)
               energy = ep(k) + ep(t)
               w = (u(t)*v(k) - v(t)*u(k))**2/(2*L)
               sig(j) = sig(j) + w
               if (j == 128) chi = chi + w/energy
               if (j > 128) cycle
               read (h, *) pair
               err = max(err, abs(pair(4) - energy), abs(pair(5) - w))
               write (p, '(2i6,4es25.16)') j, k, energy, w, w*.5_dp, w*1.5_dp
            end do
         end do
         close (h)
         close (p)
         call check('MF mode energy and weight '//tag(m), err, 1.e-9_dp)
         if (m == 2) print '(a,f12.8)', 'S=1 finite-chain g_c using longitudinal response = ', 1/(2*chi)
         call output(p, stat(m)//'_MF_static', 'One common r or j: r=j, q/pi, Cdot(r), (-1)^r Cdot, Sdot(q)')
         call open_data(a, stat(m)//'/correlation')
         call open_data(b, stat(m)//'/structure')
         err = 0
         do r = 0, L - 1
            wk = cos([(2*pi*r*i/L, i=0, L - 1)])
            gr(r) = sum(wk*v*v)/L
            fr(r) = sum(wk*u*v)/L
            corr(r) = 1.5_dp*(gr(r)**2 - fr(r)**2 + merge(gr(r), 0._dp, r == 0))
            if (r > 128) cycle
            if (m == 2) then
               read (a, *) vec
               cr = vec(4)
               read (b, *) vec(1:5)
               sp = vec(5)
            else
               read (a, *) vec(1:5)
               cr = vec(3)
               read (b, *) vec(1:4)
               sp = vec(4)
            end if
            err = max(err, abs(cr - corr(r)), abs(sp - 1.5_dp*sig(r)))
            write (p, '(i6,4es25.16)') r, r/128._dp, corr(r), (-1)**r*corr(r), sig(r)*1.5_dp
         end do
         close (a)
         close (b)
         close (p)
         call check('MF Cdot, Sdot '//tag(m), err, 1.e-8_dp)
         if (m == 2) then
            call open_data(a, 'F03/string')
            call output(b, 'F03_MF_string', 'One separation: r, O_string_z(r,pi) in SBMFT')
            err = 0
            do r = 1, 128
               read (a, *) wr
               call string_corr(r, gr, fr, str)
               write (b, '(i6,es25.16)') r, str
               err = max(err, abs(wr(4) - str))
            end do
            close (a)
            close (b)
            call check('F03 MF string determinant', err, 2.e-10_dp)
         end if
      end do
   end do
   close (f)
   close (g)
contains
   subroutine saddle(twos, bulk)
      real(dp) twos
      logical bulk
      real(dp) lo, hi, den, aa, bb, dd, sumc, fac
      integer it
      lo = 1.e-11_dp
      hi = 1
      do it = 1, 80
         rho = (lo + hi)/2
         if (bulk) then
            aa = 1
            bb = rho
            fac = 1
            sumc = .5_dp*(1 - rho**2)
            do while (abs(aa - bb) > epsilon(aa)*aa)
               dd = (aa - bb)/2
               sumc = sumc + fac*dd*dd
               fac = fac*2
               bb = sqrt(aa*bb)
               aa = aa - dd
            end do
            den = 1/aa
            lam = den*sumc/(1 - rho**2)
         else
            wk = sqrt((1 - ck)*(1 + ck) + (rho*ck)**2)
            den = sum(1/wk)/L
            lam = sum(ck*ck/wk)/L
         end if
         if (den > twos + 1) then
            lo = rho
         else
            hi = rho
         end if
      end do
      A0 = lam*sqrt((1 - rho*rho)*.5_dp)
   end subroutine
   subroutine string_corr(r, g, f, value)
      integer r
      real(dp) g(0:), f(0:), value
      integer n, i, j, u, v, k, ix(4), info
      integer, allocatable :: piv(:)
      complex(dp), allocatable :: cov(:, :), mat(:, :), rhs(:, :)
      complex(dp) det, phi(2), dl, dr, mix, z
      n = r + 1
      allocate (piv(2*n), cov(2*n, 2*n), mat(2*n, 2*n), rhs(2*n, 4))
      phi = [(0._dp, .5_dp), (0._dp, -.5_dp)]
      do j = 1, n
         do i = 1, n
            k = modulo(i - j, size(g))
            cov(i, j) = g(k)
            cov(n + i, n + j) = g(k)
            cov(i, n + j) = (-1)**(i - 1)*f(k)
            cov(n + j, i) = cov(i, n + j)
         end do
      end do
      do j = 1, 2*n
         k = mod(j - 1, n)
         z = 0
         if (k > 0 .and. k < r) z = 1 - exp(pi*phi(1 + (j - 1)/n))
         mat(:, j) = z*cov(:, j)
         mat(j, j) = mat(j, j) + 1
      end do
      ix = [1, n + 1, n, 2*n]
      rhs = cov(:, ix)
      call zgesv(2*n, 4, mat, 2*n, piv, rhs, 2*n, info)
      if (info /= 0) error stop 'string matrix'
      det = 1
      do j = 1, 2*n
         det = det*mat(j, j)*merge(1, -1, piv(j) == j)
      end do
      dl = 0
      dr = 0
      mix = 0
      do u = 1, 2
         dl = dl + rhs(ix(u), u)*phi(u)
         dr = dr + rhs(ix(u + 2), u + 2)*phi(u)
         do v = 1, 2
            mix = mix + rhs(ix(u), v + 2)*rhs(ix(v + 2), u)*phi(u)*phi(v)
         end do
      end do
      value = real((dl*dr + mix)/det, dp)
   end subroutine
end program
