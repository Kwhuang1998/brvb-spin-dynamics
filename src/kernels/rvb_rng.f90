! xoshiro256++ state transition. Unsigned addition is implemented using
! 32-bit limbs: no signed-integer overflow or compiler wraparound is required.
! Seeding uses a portable Park-Miller recurrence, followed by 64 warm-up draws.
module rvb_rng
   use rvb_precision
   implicit none
   private
   public :: rng_t
   ! Explicit decimal int64 avoids Intel 17 BOZ PARAMETER sign-extension.
   integer(i8), parameter :: mask32 = 4294967295_i8
   type :: rng_t
      integer(i8) :: s(4) = [1_i8, 2_i8, 3_i8, 4_i8]
   contains
      procedure :: seed => rng_seed
      procedure :: uniform => rng_uniform
      procedure :: integer => rng_integer
      procedure :: bits => rng_bits
   end type
contains
   pure function add64(a, b) result(c)
      integer(i8), intent(in) :: a, b
      integer(i8) :: c, lo, hi
      lo = iand(a, mask32) + iand(b, mask32)
      hi = shiftr(a, 32) + shiftr(b, 32) + shiftr(lo, 32)
      c = ior(shiftl(iand(hi, mask32), 32), iand(lo, mask32))
   end function
   pure function rotl(x, k) result(y)
      integer(i8), intent(in) :: x
      integer, intent(in) :: k
      integer(i8) :: y
      y = ior(shiftl(x, k), shiftr(x, 64 - k))
   end function
   function rng_bits(this) result(out)
      class(rng_t), intent(inout) :: this
      integer(i8) :: out, t
      out = add64(rotl(add64(this%s(1), this%s(4)), 23), this%s(1))
      t = shiftl(this%s(2), 17)
      this%s(3) = ieor(this%s(3), this%s(1))
      this%s(4) = ieor(this%s(4), this%s(2))
      this%s(2) = ieor(this%s(2), this%s(3))
      this%s(1) = ieor(this%s(1), this%s(4))
      this%s(3) = ieor(this%s(3), t)
      this%s(4) = rotl(this%s(4), 45)
   end function
   subroutine rng_seed(this, seed)
      class(rng_t), intent(inout) :: this
      integer(i8), intent(in) :: seed
      integer(i8) :: z, a, b, dummy
      integer :: k
      z = 1_i8 + modulo(seed, 2147483646_i8)
      do k = 1, 4
         z = modulo(16807_i8*z, 2147483647_i8)
         a = z
         z = modulo(16807_i8*z, 2147483647_i8)
         b = z
         this%s(k) = ior(shiftl(a, 32), b)
      end do
      do k = 1, 64
         dummy = this%bits()
      end do
   end subroutine
   function rng_uniform(this) result(u)
      class(rng_t), intent(inout) :: this
      real(dp) :: u
      u = real(shiftr(this%bits(), 11), dp)*2.0_dp**(-53)
   end function
   function rng_integer(this, n) result(k)
      class(rng_t), intent(inout) :: this
      integer, intent(in) :: n
      integer :: k
      k = 1 + int(this%uniform()*real(n, dp))
   end function
end module
