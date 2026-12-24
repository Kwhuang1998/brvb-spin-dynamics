! xoshiro256** with exact unsigned modular operations implemented by bits.
! No signed overflow assumptions or compiler-dependent random_number state.
! Streams separated by official 2^128 jump; stream 0 uses seeded base state.
module lg_rng
   use, intrinsic :: iso_fortran_env, only: int64, real64
   implicit none
   private
   public :: rng_state, rng_seed, rng_uniform, rng_next, rng_jump
   type rng_state
      integer(int64) :: s(4) = 0_int64, draws = 0_int64
   end type
contains
   pure function add64(a, b) result(c)
      integer(int64), intent(in) :: a, b
      integer(int64) :: c, x, y, t
      x = a
      y = b
      do while (y /= 0_int64)
         t = iand(x, y)
         x = ieor(x, y)
         y = shiftl(t, 1)
      end do
      c = x
   end function
   pure function mul64(a, b) result(c)
      integer(int64), intent(in) :: a, b
      integer(int64) :: c, x
      integer :: i
      c = 0_int64
      x = a
      do i = 0, 63
         if (btest(b, i)) c = add64(c, x)
         x = shiftl(x, 1)
      end do
   end function
   pure function rotl(x, k) result(y)
      integer(int64), intent(in) :: x
      integer, intent(in) :: k
      integer(int64) :: y
      y = ior(shiftl(x, k), shiftr(x, 64 - k))
   end function
   function rng_next(rng) result(value)
      type(rng_state), intent(inout) :: rng
      integer(int64) :: value, t, x
      x = add64(rng%s(2), shiftl(rng%s(2), 2))
      x = rotl(x, 7)
      value = add64(x, shiftl(x, 3))
      t = shiftl(rng%s(2), 17)
      rng%s(3) = ieor(rng%s(3), rng%s(1))
      rng%s(4) = ieor(rng%s(4), rng%s(2))
      rng%s(2) = ieor(rng%s(2), rng%s(3))
      rng%s(1) = ieor(rng%s(1), rng%s(4))
      rng%s(3) = ieor(rng%s(3), t)
      rng%s(4) = rotl(rng%s(4), 45)
      rng%draws = rng%draws + 1_int64
   end function
   function rng_uniform(rng) result(value)
      type(rng_state), intent(inout) :: rng
      real(real64) :: value
      integer(int64) :: bits
      bits = rng_next(rng)
      value = real(shiftr(bits, 11), real64)*2._real64**(-53)
   end function
   subroutine rng_seed(rng, seed, stream_id)
      type(rng_state), intent(out) :: rng
      integer(int64), intent(in) :: seed
      integer, intent(in) :: stream_id
      integer(int64) :: x, z
      integer :: i
      if (stream_id < 0 .or. stream_id > 65535) error stop 'invalid RNG stream_id'
      x = seed
      do i = 1, 4
         x = add64(x, int(z'9E3779B97F4A7C15', int64))
         z = x
         z = mul64(ieor(z, shiftr(z, 30)), int(z'BF58476D1CE4E5B9', int64))
         z = mul64(ieor(z, shiftr(z, 27)), int(z'94D049BB133111EB', int64))
         rng%s(i) = ieor(z, shiftr(z, 31))
      end do
      if (all(rng%s == 0_int64)) error stop 'zero RNG state'
      rng%draws = 0_int64
      do i = 1, stream_id
         call rng_jump(rng)
      end do
      rng%draws = 0_int64
   end subroutine
   subroutine rng_jump(rng)
      type(rng_state), intent(inout) :: rng
      integer(int64), parameter :: jump(4) = [int(z'180EC6D33CFD0ABA', int64), int(z'D5A61266F0C9392C', int64), &
                                              int(z'A9582618E03FC9AA', int64), int(z'39ABDC4529B1661C', int64)]
      integer(int64) :: s(4), discard, original_draws
      integer :: i, b
      s = 0_int64
      original_draws = rng%draws
      do i = 1, 4
         do b = 0, 63
            if (btest(jump(i), b)) s = ieor(s, rng%s)
            discard = rng_next(rng)
         end do
      end do
      rng%s = s
      rng%draws = original_draws
   end subroutine
end module
