program statistics
   use common
   implicit none
   integer i, j, k, t, r, f, g, u, idx, b, ix, iy
   real(dp) sumx(128, 0:7), nobs(0:7), row(131), mean(128), se(128), blocks(0:7), x, y, err
   real(dp) sample(512), e0, sigma, gridq(0:23, 0:23), corr(0:23, 0:23), cur, tot
   character(3) path
   character(3), parameter :: panels(6) = [fig, 'F13', 'F08']
   do t = 1, 2
      path = merge('F03', 'F05', t == 1)
      call open_data(f, path//'/string_blocks')
      sumx = 0
      nobs = 0
      do
         read (f, *, iostat=u) idx, b, x, row(:128)
         if (u < 0) exit
         if (u /= 0) error stop 'string block'
         if (idx < 0 .or. idx > 7) error stop 'invalid string chain index'
         sumx(:, idx) = sumx(:, idx) + row(:128)
         nobs(idx) = nobs(idx) + x
      end do
      close (f)
      if (any(nobs <= 0)) error stop 'empty string block'
      do i = 0, 7
         sumx(:, i) = sumx(:, i)/nobs(i)
      end do
      mean = sum(sumx, dim=2)/8
      se = sqrt(sum((sumx - spread(mean, 2, 8))**2, dim=2)/56)
      call open_data(f, path//'/string')
      call output(g, path//'_string', 'One distance: r, O_z, SE across eight independent chains')
      err = 0
      do i = 1, 128
         read (f, *) r, x, y
         err = max(err, abs(x - mean(i)), abs(y - se(i)))
         write (g, '(i6,2es25.16)') i, mean(i), se(i)
      end do
      call check(path//' string blocks', err, 3.e-13_dp)
      if (t == 1) then
         blocks = sum(sumx(96:128, :), dim=1)/33
         x = sum(blocks)/8
         y = sqrt(sum((blocks - x)**2)/56)
         print '(a,2es24.15)', 'S=1 string plateau r=96:128, SE ', x, y
      end if
      close (f)
      close (g)
   end do
   call open_data(f, 'F04/pi_bootstrap')
   read (f, *) i, j, k, e0
   do i = 1, 512
      read (f, *) idx, j, k, sample(i)
      if (idx /= i) error stop 'bootstrap order'
   end do
   close (f)
   sigma = sqrt(sum((sample - sum(sample)/512)**2)/511)
   call check('pi bootstrap SE S=1', abs(sigma - .002299961773386_dp), 1.e-11_dp)
   print '(a,2es24.15)', 'S=1 main pole and SE [J] ', e0, sigma
   call open_data(f, 'F12/static_full')
   do k = 1, 576
      read (f, *) ix, iy, x, y
      gridq(ix, iy) = y
      corr(ix, iy) = x
   end do
   close (f)
   call output(g, 'F12_static', 'One displacement: x, y, Cdot, (-1)^(x+y) Cdot, Sdot/N at (x,y)*pi/12')
   err = 0
   do iy = 0, 23
      do ix = 0, 23
         cur = 0
         do j = 0, 23
            do i = 0, 23
               cur = cur + gridq(i, j)*cos(pi*(i*ix + j*iy)/12)
            end do
         end do
         cur = cur/576
         err = max(err, abs(cur - corr(ix, iy)))
         write (g, '(2i6,3es25.16)') ix, iy, cur, (-1)**(ix + iy)*cur, gridq(ix, iy)/576
      end do
   end do
   close (g)
   call check('F12 inverse Fourier', err, 1.e-11_dp)
   ! Total transverse or longitudinal weight and first moment, independent of display masks.
   call output(g, 'moments', &
              'One q: model (1...4 chain,5 square,6 UFS), nx, ny, integral, first moment/J. Wmp on chains, Wzz for square and UFS.')
   do t = 1, 6
      select case (t)
      case (1:4)
         call open_data(f, panels(t)//'/BRVB_poles')
      case (5)
         call open_data(f, 'F13/BRVB_poles')
      case (6)
         call open_data(f, 'F08/FGRPA_poles')
      end select
      cur = 0
      tot = 0
      ix = -1
      iy = 0
      do
         read (f, *, iostat=u) row(:5)
         if (u < 0) exit
         if (u /= 0) error stop 'moment table'
         i = nint(row(1))
         j = 0
         if (t == 5) j = nint(row(2))
         if (i /= ix .or. j /= iy) then
            if (ix >= 0) write (g, '(3i6,2es25.16)') t, ix, iy, tot, cur
            ix = i
            iy = j
            tot = 0
            cur = 0
         end if
         tot = tot + row(5)
         cur = cur + row(4)*row(5)
      end do
      write (g, '(3i6,2es25.16)') t, ix, iy, tot, cur
      close (f)
   end do
   close (g)
end program
