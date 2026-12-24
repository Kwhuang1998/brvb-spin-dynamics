! Physical SU(2) spin-S periodic chain, represented by twos labelled spin-1/2 legs/site.
! Summing all AB leg coverings with flavour-independent h automatically gives
! onsite symmetry. This is a projected RVB kernel, not a Gaussian MF saddle.
module chain_geometry
   use, intrinsic :: iso_fortran_env, only: real64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: dp = real64
contains
   subroutine build_chain(nphys, twos, file, kernel, A, B, bi, bj, coords, shell)
      integer, intent(in) :: nphys, twos
      character(len=*), intent(in) :: file
      real(dp), intent(out) :: kernel(twos*nphys, twos*nphys), shell(0:nphys/2)
      integer, intent(out) :: A(twos*nphys/2), B(twos*nphys/2), bi(twos*twos*nphys), bj(twos*twos*nphys), coords(twos*nphys)
      integer :: u, ios, r, expected, x, y, i, j, aa, bb, k, la, lb, delta
      real(dp) :: value
      if (nphys < 4 .or. mod(nphys, 2) /= 0) error stop 'S=1 periodic chain requires even Nphys>=4'
      if (twos < 1 .or. twos > 4) error stop 'supported twos=1,2,3,4'
      shell = 0._dp
      open (newunit=u, file=trim(file), status='old', action='read', iostat=ios)
      if (ios /= 0) error stop 'cannot open frozen amplitude shell file'
      ! Accept the self-documented tables in data/inputs.
      block
         character(1) ch
         do
            read (u, '(a1)', iostat=ios) ch
            if (ios /= 0) error stop 'empty amplitude file'
            if (ch /= '#') exit
         end do
         backspace (u)
      end block
      do expected = 1, nphys/2, 2
         read (u, *, iostat=ios) r, value
         if (ios /= 0) error stop 'missing optimized shell amplitude'
         if (r /= expected .or. value <= 0._dp .or. .not. ieee_is_finite(value)) error stop 'invalid positive odd shell table'
         shell(r) = value
      end do
      read (u, *, iostat=ios) r, value
      if (ios >= 0) error stop 'unexpected extra amplitude shell row'
      close (u)
      if (shell(1) /= 1._dp) error stop 'frozen normalization requires h(1)=1 exactly'
      aa = 0
      bb = 0
      k = 0
      kernel = 0._dp
      do x = 0, nphys - 1
         do la = 1, twos
            i = twos*x + la
            coords(i) = x
            if (mod(x, 2) == 0) then
               aa = aa + 1
               A(aa) = i
            else
               bb = bb + 1
               B(bb) = i
            end if
            y = modulo(x + 1, nphys)
            do lb = 1, twos
               k = k + 1
               bi(k) = i
               bj(k) = twos*y + lb
            end do
         end do
      end do
    if (aa /= twos*nphys/2 .or. bb /= twos*nphys/2 .or. k /= twos*twos*nphys) error stop 'invalid physical/virtual geometry mapping'
      do j = 1, twos*nphys
         do i = 1, twos*nphys
            if (mod(coords(i) + coords(j), 2) == 0) cycle
            delta = modulo(coords(i) - coords(j), nphys)
            r = min(delta, nphys - delta)
            kernel(i, j) = real(1 - 2*mod(coords(i), 2), dp)*shell(r)
         end do
      end do
      if (any(kernel(A, B) <= 0._dp)) error stop 'strictly positive virtual AB kernel required'
      if (maxval(abs(kernel + transpose(kernel))) /= 0._dp) error stop 'virtual singlet kernel is not antisymmetric'
   end subroutine
   subroutine chain_reps(nphys, qindex, ndim, reps)
      integer, intent(in) :: nphys, qindex
      integer, intent(out) :: ndim, reps(:)
      integer :: r, ri
      real(dp) :: q
      if (qindex < 0 .or. qindex >= nphys) error stop 'invalid physical chain momentum'
      q = 2*acos(-1._dp)*qindex/nphys + acos(-1._dp)
      ndim = 0
      reps = 0
      do r = 1, nphys - 1, 2
         ri = nphys - r
         if (r > ri) cycle
         if (r == ri) then
            if (abs(exp(cmplx(0._dp, q*r, dp)) - 1._dp) > 1.e-10_dp) cycle
         end if
         ndim = ndim + 1
         if (ndim > size(reps)) error stop 'chain representative storage too small'
         reps(ndim) = r
      end do
   end subroutine
   subroutine chain_source(nphys, qindex, shell, ndim, reps, source)
      integer, intent(in) :: nphys, qindex, ndim, reps(ndim)
      real(dp), intent(in) :: shell(0:nphys/2)
      complex(dp), intent(out) :: source(ndim)
      real(dp) :: q
      integer :: k, r
      q = 2*acos(-1._dp)*qindex/nphys + acos(-1._dp)
      if (qindex == 0) then
         source = cmplx(0._dp, 0._dp, dp)
         return ! exact total S^+ annihilates a singlet; remove only roundoff.
      end if
      do k = 1, ndim
         ! Basis convention W=+sum_mark F_mark s^+_{B_mark}|cover>.
         ! s_B^+ on an oriented normalized AB singlet gives +|up up>/sqrt(2).
         ! This global basis sign fixes the positive h source convention below.
         r = reps(k)
         source(k) = cmplx(shell(r), 0._dp, dp)
         if (nphys - r /= r) then
            if (qindex == nphys/2) then
               source(k) = source(k) + shell(r)
            else
               source(k) = source(k) + shell(r)*exp(cmplx(0._dp, q*r, dp))
            end if
         end if
      end do
   end subroutine
end module
