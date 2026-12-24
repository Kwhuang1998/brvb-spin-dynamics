module rvb_precision
   use iso_fortran_env, only: real64, int64, int32, error_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: dp = real64, i8 = int64, i4 = int32
   real(dp), parameter :: pi = acos(-1.0_dp)
   complex(dp), parameter :: zi = (0.0_dp, 1.0_dp), cone = (1.0_dp, 0.0_dp), czero = (0.0_dp, 0.0_dp)
contains
   subroutine require(ok, message)
      logical, intent(in) :: ok
      character(*), intent(in) :: message
      if (.not. ok) then
         write (error_unit, '(a)') 'ERROR: '//trim(message)
         error stop 1
      end if
   end subroutine
   function intstr(i) result(s)
      integer, intent(in) :: i
      character(:), allocatable :: s
      character(40) :: buf
      write (buf, '(i0)') i
      s = trim(buf)
   end function
end module
