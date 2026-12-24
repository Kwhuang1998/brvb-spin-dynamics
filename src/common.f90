module common
   use iso_fortran_env, only: dp => real64
   use ieee_arithmetic
   implicit none
   real(dp), parameter :: pi = acos(-1.0_dp), gauss = 1/sqrt(2*pi)
   character(3), parameter :: fig(4) = ['F08', 'F04', 'F11', 'F06'], stat(4) = ['F07', 'F02', 'F10', 'F05']
   character(3), parameter :: tag(4) = ['S12', 'S1 ', 'S32', 'S2 ']
contains
   ! Paths are independent of the working directory when the environment is set.
   function table_path(name, writing) result(path)
      character(*), intent(in) :: name
      logical, intent(in) :: writing
      character(:), allocatable :: path, env
      character(4096) :: folder
      integer :: rc
      ! Use a new set of amplitudes only for a fresh parent or spectrum.
      ! Archived matrix reconstruction reads the original tables as usual.
      if (.not. writing .and. index(name, 'inputs/') == 1) then
         call get_environment_variable('BRVB_AMPLITUDES', folder, status=rc)
         if (rc == -1) error stop 'amplitude filename too long'
         if (rc == 0 .and. len_trim(folder) > 0) then
            path = trim(folder)
            return
         end if
      end if
      if (writing) then
         env = 'BRVB_RESULTS_DIR'
      else
         env = 'BRVB_DATA_DIR'
      end if
      call get_environment_variable(env, folder, status=rc)
      if (rc == -1) error stop 'directory path longer than 4096 characters'
      if (rc /= 0 .or. len_trim(folder) == 0) then
         if (writing) then
            folder = 'results'
         else
            folder = 'data'
         end if
      end if
      path = trim(folder)//'/'//trim(name)//'.dat'
   end function
   subroutine open_data(f, name)
      integer, intent(out) :: f
      character(*), intent(in) :: name
      character(1) ch
      integer ios
      open (newunit=f, file=table_path(name, .false.), status='old', action='read')
      do
         read (f, '(a1)', iostat=ios) ch
         if (ios /= 0) error stop 'Empty table'
         if (ch /= '#') exit
      end do
      backspace (f)
   end subroutine
   subroutine output(f, name, descr)
      integer, intent(out) :: f
      character(*), intent(in) :: name, descr
      open (newunit=f, file=table_path(name, .true.), status='replace', action='write')
      write (f, '(a)') '# '//descr
   end subroutine
   subroutine check(name, err, bound)
      character(*) name
      real(dp) err, bound
      write (*, '(a,1x,es13.5,1x,a,es10.3)') name, err, ' max_allowed=', bound
      if (.not. ieee_is_finite(err) .or. err > bound) error stop 'Mismatch'
   end subroutine
   integer function opt(k, def)
      integer, intent(in) :: k, def
      integer :: ios
      character(64) s
      opt = def
      if (command_argument_count() >= k) then
         call get_command_argument(k, s, status=ios)
         if (ios /= 0 .or. len_trim(s) == 0 .or. verify(trim(s), '+-0123456789') /= 0) error stop 'expected an integer argument'
         read (s, *, iostat=ios) opt
         if (ios /= 0) error stop 'invalid integer argument'
      end if
   end function
   real(dp) function positive_arg(k)
      integer, intent(in) :: k
      integer ios
      character(64) s
      call get_command_argument(k, s, status=ios)
  if (ios /= 0 .or. len_trim(s) == 0 .or. verify(trim(s), '+-0123456789.eEdD') /= 0) error stop 'expected positive numeric argument'
      read (s, *, iostat=ios) positive_arg
      if (ios /= 0) error stop 'invalid numeric argument'
      if (.not. ieee_is_finite(positive_arg) .or. positive_arg <= 0) error stop 'expected a finite positive value'
   end function
   ! Truncate the Gaussian outside 12 standard deviations. Clip the support
   ! before conversion to integers, including for very small grid spacings.
   subroutine add_peak(col, step, width, energy, w)
      real(dp), intent(inout) :: col(0:)
      real(dp), intent(in) :: step, width, energy, w
      integer lo, hi, i
      if (w == 0) return
      if (energy + 12*width < 0 .or. energy - 12*width > step*ubound(col, 1)) return
      lo = floor(max(0._dp, energy - 12*width)/step)
      hi = min(ubound(col, 1), ceiling(min(energy + 12*width, step*ubound(col, 1))/step))
      do i = lo, hi
         col(i) = col(i) + w*gauss/width*exp(-.5_dp*((i*step - energy)/width)**2)
      end do
   end subroutine
   subroutine grid(name, M, step, limit)
      character(*) name
      real(dp) M(0:, 0:), step, limit
      integer f, g, i
      real(dp) row(0:ubound(M, 2)), freq, err
      call open_data(f, name)
      call output(g, name(:3)//'_'//name(5:), &
                  'one row per frequency. omega/J then J*S(q,omega) in input momentum order. See data/'//name//'.dat')
      err = 0
      do i = 0, ubound(M, 1)
         read (f, *) freq, row
         if (.not. ieee_is_finite(freq) .or. .not. all(ieee_is_finite(row))) error stop 'nonfinite grid data'
         if (abs(freq - step*i) > 1.e-10_dp) error stop 'frequency axis'
         if (.not. all(ieee_is_finite(M(i, :)))) error stop 'nonfinite intensity'
         err = max(err, maxval(abs(M(i, :) - row)))
         write (g, '(*(es24.15e3,1x))') freq, M(i, :)
      end do
      close (f)
      close (g)
      call check(name, err, limit)
   end subroutine
end module
