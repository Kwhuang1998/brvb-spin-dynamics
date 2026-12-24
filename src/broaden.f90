! Export tabular broadened spectra at user-selected resolution from retained poles.
program broaden
   use common
   implicit none
   character(16) panel, method, channel, txt
   character(100) label
   real(dp) width, hi, step, fac, r(10), s0
   logical sq, short, fermi
   integer i, k, h, j, f, ios, ng, nq, ncol, jp(0:36, 2), rad
   real(dp), allocatable :: z(:, :)
   if (command_argument_count() < 6 .or. command_argument_count() > 7) error stop 'broaden F04 BRVB mp 0.08 6 0.002'
   call get_command_argument(1, panel)
   call get_command_argument(2, method)
   call get_command_argument(3, channel)
   width = positive_arg(4)
   hi = positive_arg(5)
   step = positive_arg(6)
   if (step > hi) error stop 'frequency step exceeds frequency range'
   if (hi/step > 1000000) error stop 'more than one million frequencies'
   sq = panel == 'F13'
   short = panel == 'F09'
   fermi = method == 'FGRPA'
   rad = opt(7, 8)
   if (.not. short .and. command_argument_count() == 7) error stop 'R only applies to F09'
   if (.not. any(panel == fig) .and. .not. sq .and. .not. short) error stop 'unknown figure'
   if ((sq .or. short) .and. method /= 'BRVB') error stop 'only BRVB poles here'
   if (fermi .and. panel /= 'F08') error stop 'FGRPA only for F08'
   if (.not. fermi .and. method /= 'BRVB' .and. method /= 'SBMFT') error stop 'unknown method'
   if (short .and. rad /= 0 .and. (rad < 3 .or. rad > 8)) error stop 'R = 0 or 3 through 8'
   select case (channel)
   case ('mp')
      fac = 1
   case ('zz')
      fac = .5_dp
   case ('dot')
      fac = 1.5_dp
   case default
      error stop 'channel = mp, zz or dot'
   end select
   nq = 129
   ng = floor(hi/step + 1.e-9_dp)
   if (sq) then
      nq = 37
      call open_data(f, 'F13/BRVB_path')
      do i = 0, 36
         read (f, *) k, jp(i, :), s0
         if (k /= i) error stop 'wrong path index'
      end do
      close (f)
   end if
   if (short) nq = 7
   allocate (z(0:ng, 0:nq - 1))
   z = 0
   call open_data(f, trim(panel)//'/'//trim(method)//'_poles')
   ncol = 5
   if (fermi .or. sq .or. short) ncol = 6
   do
      read (f, *, iostat=ios) r(:ncol)
      if (ios < 0) exit
      if (ios /= 0) error stop 'invalid pole row'
      if (.not. all(ieee_is_finite(r(:ncol)))) error stop 'nonfinite pole data'
      if (sq) then
         if (r(6) == 0) cycle
         do j = 0, 36
            if (all(jp(j, :) == nint(r(1:2)))) call add_peak(z(:, j), step, width, r(4), 2*fac*r(5))
         end do
      else if (short) then
         if (nint(r(3)) /= rad) cycle
         if (r(1) < 3 .or. r(1) > 15 .or. mod(nint(r(1)), 2) /= 1) error stop 'invalid short-chain momentum'
         j = (nint(r(1)) - 3)/2
         call add_peak(z(:, j), step, width, r(5), 2*fac*r(6))
      else
         if (r(1) < 0 .or. r(1) > 128) error stop 'invalid chain momentum'
         call add_peak(z(:, nint(r(1))), step, width, r(4), fac*r(ncol))
      end if
   end do
   close (f)
   label = trim(panel)//'_'//trim(method)//'_'//trim(channel)
   if (short) then
      write (txt, '(i0)') rad
      label = trim(label)//'_R'//trim(txt)
   end if
   call output(h, trim(label)//'_custom', &
               'Each row is one frequency. Column 1: omega/J. Remaining columns: J S_'//trim(channel)//'(q,omega).')
   write (h, '(a,es17.9)') '# sigma/J = ', width
   if (sq) then
      write (h, '(a)') '# columns 2:38 use indices 0:36 of data/F13/BRVB_path.dat'
   else if (short) then
      write (h, '(a,i2)') '# columns 2:8 are q=2pi*n/30 with n=3,5,7,9,11,13,15. R=', rad
   else
      write (h, '(a)') '# columns 2:130 are j=0:128 with q=j*pi/128'
   end if
   do k = 0, ng
      write (h, '(*(es24.15e3,1x))') k*step, z(k, :)
   end do
   close (h)
   print '(a)', table_path(trim(label)//'_custom', .true.)
end program
