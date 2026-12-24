! Fig. 9. Variational GRPA in the physical Sz=0 sector. No Lanczos states are needed.
! Site labels 0:29. For all odd n the inversion adapted basis has real Gram matrices.
module finite_chain
   use common
   implicit none
   integer, parameter :: m = 15, L = 30, full = 2**L - 1, allm = 2**m - 1, nrep = 1297879, dim = 184, ng = 56
   integer, parameter :: lanes = 4, width = 226 + 30*ng
   integer map(0:allm), ix(15, 0:allm), prev(15, 0:allm), offset(0:16), cluster(3, ng), mask(0:29, ng), pair(ng)
   real(dp) kernel(0:L - 1, 0:L - 1), f(1:m)
   complex(dp) ph(0:29), ph2(0:29), factor(0:dim - 1), iu
   real(dp) check_source(m)
contains
   integer function rot(x, t)
      integer x, t
      rot = ishftc(x, t, L)
   end function
   integer function refl(x)
      integer x, i
      refl = iand(x, 1)
      do i = 1, 29
         if (btest(x, i)) refl = ibset(refl, 30 - i)
      end do
   end function
   subroutine prepare()
      integer i, j, u, k, p, t, z, r, a, b, c
      call open_data(u, 'inputs/L30_pair')
      kernel = 0
      iu = (0._dp, 1._dp)
      do r = 1, 15
         read (u, *) i, f(r)
         if (i /= r .or. .not. ieee_is_finite(f(r))) error stop 'L30 amplitudes'
         if (r == 1 .and. f(r) /= 1._dp) error stop 'L30 requires f(1) = 1'
      end do
      close (u)
      do i = 0, 29
         do r = 1, 15
            j = mod(i + r, L)
            kernel(i, j) = (-1)**i*f(r)
            kernel(j, i) = -kernel(i, j)
         end do
      end do
      offset = 0
      do i = 0, allm
         k = popcnt(i)
         offset(k + 1) = offset(k + 1) + 1
      end do
      do k = 1, 16
         offset(k) = offset(k) + offset(k - 1)
      end do
      do k = 0, 15
         p = offset(k)
         do i = 0, allm
            if (popcnt(i) /= k) cycle
            map(i) = p
            z = i
            do j = 1, k
               t = trailz(z)
               ix(j, p) = t + 1
               prev(j, p) = map(ibclr(i, t))
               z = ibclr(z, t)
            end do
            p = p + 1
         end do
      end do
      k = 0
      do c = 3, 8
         do a = 1, c - 2
            do b = a + 1, c - 1
               k = k + 1
               cluster(:, k) = [a, b, c]
               z = 1 + 2**a + 2**b + 2**c
               do t = 0, 29
                  mask(t, k) = rot(z, t)
               end do
            end do
         end do
      end do
      do i = 1, ng
         a = cluster(1, i)
         b = cluster(2, i)
         c = cluster(3, i)
         do k = 1, ng
            if (all(cluster(:, k) == [c - b, c - a, c])) exit
         end do
         if (k > ng) error stop 'reflection partner'
         pair(i) = k
      end do
   end subroutine
   complex(dp) function root(k)
      integer k, r
      r = modulo(k, 60)
      if (mod(r, 15) == 0) then
         root = iu**(r/15)
      else
         root = exp(iu*(pi*r/30))
      end if
   end function
   subroutine plan(n)
      integer n, t, r, j, a, b, c, h
      do t = 0, 29
         ph(t) = root(2*n*t)
         ph2(t) = root(2*(n + 15)*t)
      end do
      do r = 1, m
         factor(r) = root((n + 15)*r)*iu**mod(1 + r, 2)/sqrt(merge(30._dp, 60._dp, r == 15))
         check_source(r) = real(f(r)*(1 - ph(r))/(2*sqrt(30._dp)*factor(r)), dp)
      end do
      do h = 1, ng
         a = cluster(1, h)
         b = cluster(2, h)
         c = cluster(3, h)
         do j = 0, 2
            factor(16 + 3*(h - 1) + j) = root(n*c)*iu**mod(a + b + c + merge(1, 0, j /= 2), 2)/sqrt(60._dp)
         end do
      end do
   end subroutine
   subroutine minors(states, bank, counts)
      integer, intent(in) :: states(lanes)
      real(dp), intent(out) :: bank(width, lanes)
      integer, intent(out) :: counts(lanes)
      real(dp), allocatable :: mem(:, :), two(:, :, :)
      real(dp) a(lanes, m, m), one(lanes, m, m), base(lanes)
      integer up(lanes, m), dn(lanes, m), bits(0:29), i, j, z, l1, l2, p, h, y, w, ib, jb
      allocate (mem(lanes, 0:allm), two(lanes, 0:104, 0:104))
      mem(:, 0) = 1
      do z = 1, lanes
         l1 = 0
         l2 = 0
         do i = 0, 29
            if (btest(states(z), i)) then
               l1 = l1 + 1
               up(z, l1) = i
            else
               l2 = l2 + 1
               dn(z, l2) = i
            end if
         end do
         do i = 1, m
            do j = 1, m
               a(z, j, i) = kernel(up(z, i), dn(z, j))
            end do
         end do
      end do
      call rec(0, 0)
      do z = 1, lanes
         bank(1, z) = base(z)
         p = 1
         do i = 1, m
            bits(up(z, i)) = 2**(i - 1)
            bits(dn(z, i)) = 2**(i - 1)
            do j = 1, m
               p = p + 1
               bank(p, z) = one(z, j, i)
            end do
         end do
         do h = 1, ng
            do i = 0, 29
               y = iand(states(z), mask(i, h))
               if (popcnt(y) /= 2) cycle
               w = ieor(y, mask(i, h))
               ib = map(allm - bits(trailz(y)) - bits(31 - leadz(y))) - offset(13)
               jb = map(allm - bits(trailz(w)) - bits(31 - leadz(w))) - offset(13)
               p = p + 1
               bank(p, z) = two(z, jb, ib)
            end do
         end do
         counts(z) = p
      end do
   contains
      recursive subroutine rec(r, skip)
         integer, intent(in) :: r, skip
         integer k, j, b, t
         real(dp) val(lanes)
         k = r - popcnt(skip)
         if (r == m) then
            select case (k)
            case (13)
               b = map(allm - skip) - offset(13)
               two(:, :, b) = mem(:, offset(13):offset(14) - 1)
            case (14)
               b = trailz(skip) + 1
               do j = 1, 15
                  one(:, j, b) = mem(:, map(ibclr(allm, j - 1)))
               end do
            case (15)
               base = mem(:, allm)
            end select
            return
         end if
         do t = offset(k + 1), offset(k + 2) - 1
            val = 0
            do j = 1, k + 1
               val = val + mem(:, prev(j, t))*a(:, ix(j, t), r + 1)
            end do
            mem(:, t) = val
         end do
         call rec(r + 1, skip)
         if (r - k < 2) call rec(r + 1, ibset(skip, r))
      end subroutine
   end subroutine
   subroutine evaluate(x, bk, z)
      integer, intent(in) :: x
      real(dp), intent(in) :: bk(:)
      complex(dp), intent(out) :: z(0:dim - 1)
      integer i, j, idx(0:29), a, b, c, h, p, r, off, ii, jj
      complex(dp) tmp
      z = 0
      a = 0
      b = 0
      do i = 0, 29
         if (btest(x, i)) then
            idx(i) = a
            a = a + 1
            z(0) = z(0) + ph(i)
         else
            idx(i) = b
            b = b + 1
         end if
      end do
      z(0) = z(0)*bk(1)/sqrt(30._dp)
      do r = 1, 15
         do i = 0, merge(14, 29, r == 15)
            j = mod(i + r, 30)
            if (btest(x, i) .eqv. btest(x, j)) cycle
            off = merge(15*idx(i) + idx(j), 15*idx(j) + idx(i), btest(x, i))
            z(r) = z(r) + ph2(i)*bk(2 + off)
         end do
         z(r) = z(r)*factor(r)
      end do
      p = 226
      do h = 1, ng
         a = cluster(1, h)
         b = cluster(2, h)
         do i = 0, 29
            if (popcnt(iand(x, mask(i, h))) /= 2) cycle
            c = 2
            if (btest(x, i) .eqv. btest(x, mod(i + a, 30))) then
               c = 0
            else if (btest(x, i) .eqv. btest(x, mod(i + b, 30))) then
               c = 1
            end if
            j = 16 + 3*(h - 1) + c
            p = p + 1
            z(j) = z(j) + ph(i)*merge(bk(p), -bk(p), btest(x, i))
         end do
      end do
      if (p /= size(bk)) error stop 'minor count'
      z(16:) = z(16:)*factor(16:)
      do h = 1, ng
         if (pair(h) <= h) cycle
         do c = 0, 2
            ii = 16 + 3*(h - 1) + c
            jj = 16 + 3*(pair(h) - 1) + c
            tmp = z(ii)
            z(ii) = (tmp + z(jj))/sqrt(2._dp)
            z(jj) = iu*(tmp - z(jj))/sqrt(2._dp)
         end do
      end do
      if (abs(sum(check_source*z(1:15)) - z(0)) > 2.e-10_dp) error stop 'physical source check'
   end subroutine
   subroutine dry_run()
      integer x(lanes), ct(lanes), i, n, k, t
      real(dp) bk(width, lanes), err, peak
      complex(dp) z(0:dim - 1, lanes)
      err = 0
      peak = 0
      do k = 1, 4
         x(1) = int(z'15555555')
         if (k > 1) x(1) = ieor(x(1), 2**(k*2) + 2**(k*2 + 1))
         t = 3*k + 1
         x(2) = rot(x(1), t)
         x(3) = refl(x(1))
         x(4) = full - x(1)
         call minors(x, bk, ct)
         do n = 3, 15, 2
            call plan(n)
            do i = 1, lanes
               call evaluate(x(i), bk(:ct(i), i), z(:, i))
            end do
            peak = max(peak, maxval(abs(z)))
        err = max(err, maxval(abs(z(:, 2) - ph2(t)*z(:, 1))), maxval(abs(z(:, 3) - conjg(z(:, 1)))), maxval(abs(z(:, 4) - z(:, 1))))
         end do
      end do
      if (peak < 1.e-8_dp) error stop 'empty test'
      call check('L30: all 184 source/basis components, 7 momenta, symmetry', err, 1.e-10_dp)
   end subroutine
end module
