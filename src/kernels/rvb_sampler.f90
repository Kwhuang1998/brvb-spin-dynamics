module rvb_sampler
   use rvb_precision
   use rvb_rng
   use rvb_lattice
   implicit none
   private
   public :: sampler_t, measure_ground, ground_statistics, statistic_width
   type :: sampler_t
      integer :: na = 0, nloop = 0
      integer, allocatable :: ket(:), bra(:), iket(:), ibra(:), perm(:), la(:), lb(:), ls(:)
      real(dp), allocatable :: hmat(:, :)
      integer(i8) :: proposed = 0_i8, accepted = 0_i8
      type(rng_t) :: rng
   contains
      procedure :: init => sampler_init
      procedure :: set_h => sampler_set_h
      procedure :: sweep => sampler_sweep
      procedure :: label => sampler_label
      procedure :: energy => sampler_energy
      procedure :: set_covers => sampler_set_covers
   end type
contains
   subroutine sampler_init(s, g, h, seed, variant)
      class(sampler_t), intent(inout) :: s
      type(lattice_t), intent(in) :: g
      real(dp), intent(in) :: h(:)
      integer(i8), intent(in) :: seed
      integer, intent(in) :: variant
      integer :: a, i, j, x, y, dx, dy
      s%na = g%na
      if (allocated(s%ket)) deallocate (s%ket, s%bra, s%iket, s%ibra, s%perm, s%la, s%lb, s%ls, s%hmat)
      allocate (s%ket(s%na), s%bra(s%na), s%iket(s%na), s%ibra(s%na), s%perm(s%na))
      allocate (s%la(s%na), s%lb(s%na), s%ls(g%n), s%hmat(s%na, s%na))
      call s%rng%seed(seed)
      call s%set_h(g, h)
      do a = 1, s%na
         i = g%asite(a)
         x = g%x(i)
         y = g%y(i)
         dx = 1
         dy = 0
         if (modulo(variant, 2) == 1) then
            dx = 0
            dy = 1
         end if
         j = 1 + modulo(x + dx, g%nx) + g%nx*modulo(y + dy, g%ny)
         s%ket(a) = g%ib(j)
         j = 1 + modulo(x - dy, g%nx) + g%nx*modulo(y + dx, g%ny)
         s%bra(a) = g%ib(j)
      end do
      do a = 1, s%na
         s%iket(s%ket(a)) = a
         s%ibra(s%bra(a)) = a
      end do
      s%proposed = 0
      s%accepted = 0
      call s%label(g)
   end subroutine
   subroutine sampler_set_h(s, g, h)
      class(sampler_t), intent(inout) :: s
      type(lattice_t), intent(in) :: g
      real(dp), intent(in) :: h(:)
      call require(all(h > 0) .and. all(ieee_is_finite(h)), 'sampler h positive finite')
      call expand_h(g, h, s%hmat)
   end subroutine
   subroutine sampler_set_covers(s, g, bra, ket)
      class(sampler_t), intent(inout) :: s
      type(lattice_t), intent(in) :: g
      integer, intent(in) :: bra(:), ket(:)
      integer :: a
      call require(size(bra) == s%na .and. size(ket) == s%na, 'cover size')
      s%bra = bra
      s%ket = ket
      s%ibra = 0
      s%iket = 0
      do a = 1, s%na
         call require(bra(a) >= 1 .and. bra(a) <= s%na .and. ket(a) >= 1 .and. ket(a) <= s%na, 'cover range')
         call require(s%ibra(bra(a)) == 0 .and. s%iket(ket(a)) == 0, 'cover must be a permutation')
         s%ibra(bra(a)) = a
         s%iket(ket(a)) = a
      end do
      call s%label(g)
   end subroutine
   logical function same_loop(s, i, j) result(same)
      class(sampler_t), intent(in) :: s
      integer, intent(in) :: i, j
      integer :: a
      a = i
      same = .false.
      do
         if (a == j) then
            same = .true.
            return
         end if
         a = s%ibra(s%ket(a))
         if (a == i) exit
      end do
   end function
   subroutine sampler_sweep(s, g, nsweep, local_probability)
      class(sampler_t), intent(inout) :: s
      type(lattice_t), intent(in) :: g
      integer, intent(in) :: nsweep
      real(dp), intent(in), optional :: local_probability
      integer :: sweep, step, i, j, bi, bj
      logical :: isket
      real(dp) :: ratio, u, plocal
      plocal = .75_dp
      if (present(local_probability)) plocal = local_probability
      do sweep = 1, nsweep
         do step = 1, 2*s%na
            i = s%rng%integer(s%na)
            if (s%rng%uniform() < plocal) then
               j = g%near_a(s%rng%integer(8), i)
            else
               j = s%rng%integer(s%na)
            end if
            if (i == j) cycle
            isket = s%rng%uniform() < .5_dp
            if (isket) then
               bi = s%ket(i)
               bj = s%ket(j)
            else
               bi = s%bra(i)
               bj = s%bra(j)
            end if
            ratio = (s%hmat(i, bj)/s%hmat(i, bi))*(s%hmat(j, bi)/s%hmat(j, bj))
            s%proposed = s%proposed + 1
            u = s%rng%uniform()
            if (u >= 2*ratio) cycle
            if (same_loop(s, i, j)) then
               ratio = 2*ratio
            else
               ratio = .5_dp*ratio
            end if
            if (u >= ratio) cycle
            s%accepted = s%accepted + 1
            if (isket) then
               s%ket(i) = bj
               s%ket(j) = bi
               s%iket(bi) = j
               s%iket(bj) = i
            else
               s%bra(i) = bj
               s%bra(j) = bi
               s%ibra(bi) = j
               s%ibra(bj) = i
            end if
         end do
      end do
   end subroutine
   subroutine sampler_label(s, g)
      class(sampler_t), intent(inout) :: s
      type(lattice_t), intent(in) :: g
      integer :: a, i, first
      s%la = 0
      s%nloop = 0
      do a = 1, s%na
         s%perm(a) = s%ibra(s%ket(a))
      end do
      do first = 1, s%na
         if (s%la(first) /= 0) cycle
         s%nloop = s%nloop + 1
         a = first
         do
            s%la(a) = s%nloop
            s%lb(s%ket(a)) = s%nloop
            a = s%perm(a)
            if (a == first) exit
         end do
      end do
      do i = 1, g%n
         if (g%eta(i) == 1) then
            s%ls(i) = s%la(g%ia(i))
         else
            s%ls(i) = s%lb(g%ib(i))
         end if
      end do
   end subroutine
   function sampler_energy(s, g, j1, j2) result(e)
      class(sampler_t), intent(in) :: s
      type(lattice_t), intent(in) :: g
      real(dp), intent(in) :: j1, j2
      real(dp) :: e, jc
      integer :: b, i, j
      e = 0
      do b = 1, g%nhbond
         i = g%bi(b)
         j = g%bj(b)
         if (s%ls(i) /= s%ls(j)) cycle
         jc = j1
         if (g%bkind(b) == 2) jc = j2
         e = e + .75_dp*jc*g%eta(i)*g%eta(j)
      end do
   end function
   integer function statistic_width(p) result(w)
      integer, intent(in) :: p
      w = 1 + 2*p + 2*p*p
   end function
   subroutine measure_ground(s, g, j1, j2, row)
      type(sampler_t), intent(inout) :: s
      type(lattice_t), intent(in) :: g
      real(dp), intent(in) :: j1, j2
      real(dp), intent(out) :: row(:)
      real(dp) :: nb(g%nclass - 1), nk(g%nclass - 1), q(g%nclass - 1), e
      integer :: a, c, p, i, j, k
      p = g%nclass - 1
      nb = 0
      nk = 0
      call s%label(g)
      e = s%energy(g, j1, j2)
      do a = 1, g%na
         c = g%pclass(a, s%bra(a)) - 1
         if (c > 0) nb(c) = nb(c) + 1
         c = g%pclass(a, s%ket(a)) - 1
         if (c > 0) nk(c) = nk(c) + 1
      end do
      q = nb + nk
      row(1) = e
      row(2:1 + p) = q
      row(2 + p:1 + 2*p) = e*q
      k = 1 + 2*p
      do j = 1, p
         do i = 1, p
            k = k + 1
            row(k) = .5_dp*(nb(i)*nk(j) + nb(j)*nk(i))
            row(k + p*p) = q(i)*q(j)
         end do
      end do
   end subroutine
   subroutine ground_statistics(mean, p, e, gradient, metric, fisher)
      real(dp), intent(in) :: mean(:)
      integer, intent(in) :: p
      real(dp), intent(out) :: e, gradient(:), metric(:, :), fisher(:, :)
      real(dp) :: q(p)
      integer :: i, j, k
      e = mean(1)
      q = mean(2:1 + p)
      gradient = mean(2 + p:1 + 2*p) - e*q
      k = 1 + 2*p
      do j = 1, p
         do i = 1, p
            k = k + 1
            metric(i, j) = mean(k) - .25_dp*q(i)*q(j)
            fisher(i, j) = mean(k + p*p) - q(i)*q(j)
         end do
      end do
   end subroutine
end module
