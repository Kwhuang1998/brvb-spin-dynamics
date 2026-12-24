program replay
   use common
   implicit none
   integer i, j, k, s, h, p, f, ios, n, x, y, b, r, nq, ns, typ, mu, u, v
   integer, parameter :: nt(4) = [1800, 3000, 3600, 5000], nch(5) = [8, 12, 12, 64, 64]
   real(dp), parameter :: base(5) = [-.44_dp, -1.4_dp, -2.83_dp, -4.76_dp, -.67_dp]
   real(dp), allocatable :: m(:, :), A(:, :), tmp(:, :), ec(:), wc(:)
   real(dp) row(16), aux(15), err, et, ef, col(0:128), xx, yy, zz, lw, rw, dd, peak, v0, var, sev, u0, u2, sp, dt, jk(64), st(3, 64)
   integer map(0:36, 2), nr
   character(32) style, fn
   character(6), parameter :: model_names(5) = [character(6) :: tag, 'square']
   do s = 1, 4
      do typ = 1, merge(3, 2, s == 1)
         select case (typ)
         case (1)
            style = 'BRVB'
            n = nt(s)
            mu = 5
         case (2)
            style = 'SBMFT'
            n = nt(s)
            mu = 5
         case (3)
            style = 'FGRPA'
            n = 1750
            mu = 6
         end select
         allocate (m(0:n, 0:128))
         m = 0
         call open_data(f, fig(s)//'/'//trim(style)//'_poles')
         do
            read (f, *, iostat=ios) row(:mu)
            if (ios < 0) exit
            if (ios /= 0) error stop 'pole format'
            j = nint(row(1))
            if (j < 0 .or. j > 128) error stop 'invalid momentum index'
            call add_peak(m(:, j), .002_dp, .08_dp, row(4), row(mu))
         end do
         close (f)
         call grid(fig(s)//'/'//trim(style)//'_grid', m, .002_dp, 3.e-9_dp)
         deallocate (m)
      end do
      call open_data(f, stat(s)//'/correlation')
      call open_data(p, stat(s)//'/structure')
      call output(h, stat(s)//'_BRVB_static', 'One q: j, q/pi, Sdot(q) from real-space Cdot')
      do i = 0, 128
         read (f, *) xx, col(i)
      end do
      close (f)
      err = 0
      do j = 0, 128
         sp = col(0) + (-1)**j*col(128)
         do i = 1, 127
            sp = sp + 2*col(i)*cos(pi*j*i/128)
         end do
         read (p, *) xx, yy, zz
         err = max(err, abs(sp - zz))
         write (h, '(i5,2es25.16)') j, yy, sp
      end do
      call check(stat(s)//' C(r) to Sdot', err, 2.e-9_dp)
      close (p)
      close (h)
   end do
   call open_data(f, 'F09/BRVB_poles')
   allocate (m(0:3141, 14))
   m = 0
   do
      read (f, *, iostat=ios) row(:7)
      if (ios < 0) exit
      if (ios /= 0) error stop 'L30 input'
      j = nint(row(1))
      r = nint(row(3))
      if (r /= 0 .and. r /= 8) cycle
      call add_peak(m(:, j - 2 + r/8), .001_dp, .05_dp, row(5), row(6))
   end do
   close (f)
   err = 0
   call open_data(f, 'F09/BRVB_curves')
   call output(h, 'F09_Branches', 'One n and frequency: n, omega/J, JSzz(2), JSzz(2+4,R=8)')
   do j = 3, 15, 2
      do i = 0, 3141
         read (f, *) row(:5)
         err = max(err, maxval(abs(row(4:5) - m(i, j - 2:j - 1))))
         write (h, '(i4,3es24.15)') j, .001_dp*i, m(i, j - 2:j - 1)
      end do
   end do
   close (f)
   close (h)
   deallocate (m)
   call check('F09 R=0 and R=8', err, 1.e-10_dp)
   ! Explicit D4 orbit lookup. The color map uses the native path, not orbit averages.
   call open_data(f, 'F13/BRVB_path')
   do j = 0, 36
      read (f, *) i, map(j, :), xx
   end do
   close (f)
   allocate (m(0:3000, 0:36), tmp(0:5600, 2), a(0:100000, 4))
   m = 0
   tmp = 0
   call open_data(f, 'F13/BRVB_poles')
   nr = 0
   do
      read (f, *, iostat=ios) row(:10)
      if (ios < 0) exit
      if (ios /= 0) error stop 'square input'
      if (row(6) < .5_dp) cycle
      x = nint(row(1))
      y = nint(row(2))
      xx = row(4)
      yy = row(5)
      do j = 0, 36
         if (all(map(j, :) == [x, y])) call add_peak(m(:, j), .002_dp, .10_dp, xx, yy)
      end do
      u = min(x, 24 - x)
      v = min(y, 24 - y)
      if (max(u, v) == 12 .and. min(u, v) == 0) call add_peak(tmp(:, 1), .001_dp, .05_dp, xx, yy*.5_dp)
      if (u == 6 .and. v == 6) call add_peak(tmp(:, 2), .001_dp, .05_dp, xx, yy*.25_dp)
      if (xx <= -.05_dp .or. xx > 7.2_dp .or. yy <= 0) cycle
      if (nr >= ubound(a, 1)) error stop 'square pole storage exhausted'
      nr = nr + 1
      a(nr, :) = [real(max(u, v), dp), real(min(u, v), dp), xx, yy]
   end do
   close (f)
   call grid('F13/BRVB_grid', m, .002_dp, 2.e-5_dp)
   deallocate (m)
   call open_data(f, 'F15/BRVB_XD')
   call output(h, 'F15_XD', 'One frequency: omega/J, JSzz(X), JSzz(D), sigma/J=.05, D4 average')
   err = 0
   do i = 0, 5600
      read (f, *) xx, yy, zz
      err = max(err, maxval(abs(tmp(i, :) - [yy, zz])))
      write (h, '(3es25.16)') xx, tmp(i, :)
   end do
   close (f)
   close (h)
   deallocate (tmp)
   call check('F15 cuts', err, 2.e-10_dp)
   call open_data(f, 'F14/BRVB_peak')
   call output(h, 'F14_peak', 'One j: j, qx/pi, qy/pi, E_peak/J, peak intensity JSzz for .10J, E_peak/J for .05J')
   allocate (ec(nr), wc(nr))
   err = 0
   do j = 0, 24
      read (f, *) row(:11)
      x = nint(row(2))
      y = nint(row(3))
      nq = 0
      do i = 1, nr
         if (a(i, 1) == max(x, y) .and. a(i, 2) == min(x, y)) then
            nq = nq + 1
            ec(nq) = a(i, 3)
            wc(nq) = a(i, 4)/row(6)
         end if
      end do
      do k = 1, 2
         dt = .10_dp/k
         if (nq == 0) then
            peak = ieee_value(0._dp, ieee_quiet_nan)
            v0 = 0
         else
            v0 = -1
            do i = 0, 600
               zz = value(.01_dp*i)
               if (zz > v0) then
                  peak = .01_dp*i
                  v0 = zz
               end if
            end do
            lw = max(0._dp, peak - .02_dp)
            rw = peak + .02_dp
            do i = 1, 64
               xx = (2*lw + rw)/3
               yy = (lw + 2*rw)/3
               if (value(xx) > value(yy)) then
                  rw = yy
               else
                  lw = xx
               end if
            end do
            peak = (lw + rw)/2
            v0 = value(peak)
            err = max(err, abs(row(7 + 2*k) - peak))
         end if
         if (k == 1) then
            aux(1:2) = [peak, v0]
            err = max(err, abs(v0 - row(10)))
         end if
      end do
      write (h, '(i4,5es25.16)') j, row(4:5), aux(1:2), peak
   end do
   close (f)
   close (h)
   call check('F14 D4 peaks', err, 2.e-6_dp)
   ! Statistical reconstruction of the independent frozen-state runs.
   call open_data(p, 'table/ground')
   call output(h, 'ground', 'Each row: model ID, E/N, SE, var(H)/N, SE, relative error (%), overlap bound')
   do i = 1, 5
      read (p, *) row(:13)
      fn = model_names(i)
      call open_data(f, 'table/'//trim(fn)//'_blocks')
      st = 0
      ns = nch(i)
      do
         read (f, *, iostat=ios) j, b, xx, yy, zz
         if (ios < 0) exit
         if (ios /= 0) error stop 'block row'
         if (j < 0 .or. j >= ns) error stop 'invalid chain number in block file'
         st(:, j + 1) = st(:, j + 1) + [xx, yy, zz]
      end do
      close (f)
      n = nint(row(2))
      if (abs(sum(st(1, :ns)) - row(12)) > .5_dp) error stop 'sample count'
      if (any(st(1, :ns) <= 0)) error stop 'empty chain in block file'
      st(2, :ns) = st(2, :ns)/st(1, :ns)
      st(3, :ns) = st(3, :ns)/st(1, :ns)
      u0 = sum(st(2, :ns))/ns
      u2 = sum(st(3, :ns))/ns
      et = sqrt(sum((st(2, :ns) - u0)**2)/(ns*(ns - 1)))
      var = (u2 - u0*u0 + et*et)/n
      jk(:ns) = (ns*u2 - st(3, :ns))/(ns - 1) - ((ns*u0 - st(2, :ns))/(ns - 1))**2
      sev = sqrt(sum((jk(:ns) - sum(jk(:ns))/ns)**2)*(ns - 1)/ns)/n
      ef = base(i) + u0/n
      dd = ef - row(5)
      aux(:6) = [ef, et/n, var, sev, abs(100*dd/row(5)), var/(var + n*dd*dd)]
      write (h, '(i4,6es25.16)') i, aux(:6)
      call check('energy/variance '//fn(:6), maxval(abs(aux(:6) - row([3, 4, 8, 9, 7, 10]))), 1.e-9_dp)
   end do
   close (h)
   close (p)
contains
   real(dp) function value(t)
      real(dp) t
      value = gauss/dt*sum(wc(:nq)*exp(-.5_dp*((t - ec(:nq))/dt)**2))
   end function
end program
