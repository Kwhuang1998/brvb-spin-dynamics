! Compare a complete-amplitude run at any subset of the seven momenta with archived poles.
program check30
   use common
   implicit none
   integer u, v, s, j, r, k, n, count, nsector
   real(dp) ref(7), out(6), errw, erre, errz, z(0:3141), old(0:3141)
   character(30) :: mode
   mode = 'L30_exact_sum'
   if (command_argument_count() == 1) then
      call get_command_argument(1, mode)
      if (mode /= 'F09_matrix_poles') error stop '1dchain-l30-check [F09_matrix_poles]'
   end if
   open (newunit=u, file=table_path(trim(mode), .true.), status='old', action='read')
   read (u, *)
   call open_data(v, 'F09/BRVB_poles')
   errw = 0
   erre = 0
   errz = 0
   count = 0
   nsector = 0
   do
      read (u, *, iostat=s) out
      if (s < 0) exit
      if (s /= 0) error stop 'bad L30 row'
      j = nint(out(1))
      r = nint(out(2))
      n = 15 + r*(r - 1)*(r - 2)/2
      if (.not. all(ieee_is_finite(out))) error stop 'nonfinite L30 row'
      if (.not. any(r == [0, 3, 4, 5, 6, 7, 8])) error stop 'L30 span'
      if (nint(out(3)) /= 1) error stop 'bad first mode'
      do
         read (v, *) ref
         if (nint(ref(1)) == j .and. nint(ref(3)) == r) exit
      end do
      z = 0
      old = 0
      do k = 1, n
         if (k > 1) then
            read (u, *) out
            read (v, *) ref
         end if
         if (.not. all(ieee_is_finite(out))) error stop 'nonfinite L30 mode'
         if (any(nint(out(:3)) /= [j, r, k]) .or. any(nint(ref([1, 3, 4])) /= [j, r, k])) error stop 'mode order'
         erre = max(erre, abs(out(4) - ref(5)))
         errw = max(errw, abs(out(5) - ref(6)))
         call add_peak(z, .001_dp, .05_dp, out(4), out(5))
         call add_peak(old, .001_dp, .05_dp, ref(5), ref(6))
      end do
      errz = max(errz, maxval(abs(z - old)))
      count = count + n
      if (r == 8) nsector = nsector + 1
   end do
   close (u)
   close (v)
   if (count == 0 .or. nsector < 1 .or. count /= nsector*483) error stop 'incomplete R scan'
   print *, 'L30 sectors and modes: ', nsector, count
   call check('L30 largest energy error', erre, 5.e-6_dp)
   call check('L30 largest weight error', errw, 2.e-6_dp)
   call check('L30 largest density error', errz, 1.e-6_dp)
end program
