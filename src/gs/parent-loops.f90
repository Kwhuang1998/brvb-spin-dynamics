! Labelled spin-half legs and two AB coverings shared by the projected
! parent measurement and 256-site radial optimization. One geometry per run.
module parent_loops
   use common
   use lg_rng
   use iso_fortran_env, only: int64
   implicit none
   type(rng_state) rng
   integer nx, ny, n, m, legs, nb
   integer, allocatable :: shell(:, :), a(:), b(:), ib(:), ia(:), p(:), q(:), ip(:), iq(:), sa(:), sb(:)
   integer, allocatable :: ja(:), jb(:), lab(:), lb(:), pos(:), pb(:)
   real(dp), allocatable :: h(:, :), cdf(:, :, :)
   real(dp) offset
   character(10) name
contains
   subroutine setup_parent(model, seed, initial_radii)
      real(dp), intent(in), optional::initial_radii(64)
      integer, intent(in)::model, seed
      integer i, j, k, it, ax, ay, bx, by, dx, dy, f
      real(dp) rv(0:128, 0:128), z
      real(dp), parameter :: ref(5) = [-.44_dp, -1.4_dp, -2.83_dp, -4.76_dp, -.67_dp]
      if (model < 1 .or. model > 5) error stop 'unknown parent model'
      if (model == 5) then
         nx = 24
         ny = 24
         legs = 1
         name = 'square'
      else
         nx = 256
         ny = 1
         legs = model
         name = tag(model)
      end if
      call rng_seed(rng, int(seed, int64), 0)
      n = nx*ny
      m = n*legs/2
      offset = ref(model)*n
      allocate (a(m), b(m), ib(0:n*legs - 1), ia(0:n*legs - 1), p(m), q(m), ip(m), iq(m), sa(m), sb(m), lab(m), lb(m), pos(m), pb(m))
      allocate (h(m, m), cdf(0:m, -1:1, m), ja(4*legs*m), jb(4*legs*m))
      allocate (shell(m, m))
      if (present(initial_radii)) then
         if (ny /= 1) error stop 'radial initial state needs a chain'
         rv = 0
         rv(1:127:2, 0) = initial_radii
      else
         call open_data(f, 'inputs/'//trim(name)//'_h')
         rv = 0
         if (model == 5) then
            do i = 1, 42
               read (f, *) j, dx, dy, z
               if (dx < 1 .or. dx > 12 .or. dy < 0 .or. dy > dx .or. j /= i) error stop 'bad square class'
               if (.not. ieee_is_finite(z) .or. z <= 0) error stop 'invalid amplitude'
               rv(dx, dy) = z
               rv(dy, dx) = z
            end do
         else
            do i = 1, 64
               read (f, *) dx, z
               if (dx /= 2*i - 1 .or. .not. ieee_is_finite(z) .or. z <= 0) error stop 'invalid radial input'
               rv(dx, 0) = z
            end do
         end if
         close (f)
      end if
      if (rv(1, 0) /= 1) error stop 'nearest-neighbor amplitude must equal one'

      j = 0
      k = 0
      do i = 0, n*legs - 1
         it = i/legs
         if (mod(it/nx + mod(it, nx), 2) == 0) then
            j = j + 1
            a(j) = i
            ia(i) = j
         else
            k = k + 1
            b(k) = i
            ib(i) = k
         end if
      end do
      nb = 0
      do i = 1, m
         ax = mod(a(i)/legs, nx)
         ay = a(i)/legs/nx
         do j = 1, m
            bx = mod(b(j)/legs, nx)
            by = b(j)/legs/nx
            dx = abs(ax - bx)
            dy = abs(ay - by)
            dx = min(nx - dx, dx)
            dy = min(ny - dy, dy)
            shell(i, j) = (dx + 1)/2
            h(i, j) = rv(dx, dy)
            if (dx + dy == 1) then
               nb = nb + 1
               ja(nb) = i
               jb(nb) = j
            end if
         end do
         p(i) = ib(shift(a(i)))
         ip(p(i)) = i
      end do
      if (minval(h) <= 0) error stop 'frozen AB amplitude'
      q = p
      iq = ip
      call colors()
   end subroutine
   subroutine reset_chain(amplitudes, seed)
      real(dp), intent(in)::amplitudes(64)
      integer(int64), intent(in)::seed
      integer i, j
      if (ny /= 1 .or. any(amplitudes <= 0) .or. .not. all(ieee_is_finite(amplitudes))) error stop 'invalid radial state'
      call rng_seed(rng, seed, 0)
      do i = 1, m
         do j = 1, m
            h(i, j) = amplitudes(shell(i, j))
         end do
         p(i) = ib(shift(a(i)))
         ip(p(i)) = i
      end do
      q = p
      iq = ip
      call colors()
   end subroutine
   integer function shift(i)
      integer i, loc
      loc = i/legs
      shift = (loc - mod(loc, nx) + mod(loc + 1, nx))*legs + mod(i, legs)
   end function
   subroutine colors()
      integer i, j, k, d, signa, t
      lab = 0
      t = 0
      d = 0
      do i = 1, m
         if (lab(i) > 0) cycle
         j = i
         d = d + 1
         signa = merge(1, -1, rng_uniform(rng) < .5_dp)
         do
            k = p(j)
            lab(j) = d
            lb(k) = d
            sa(j) = signa
            sb(k) = -signa
            pos(j) = t
            pb(k) = t + 1
            t = t + 2
            j = iq(k)
            if (j == i) exit
         end do
      end do
   end subroutine
   subroutine sweep()
      integer i, j, pp(m), qq(m)
      cdf(0, :, :) = 0
      do i = 1, m
         do j = 1, m
            cdf(j, -1, i) = cdf(j - 1, -1, i)
            cdf(j, 1, i) = cdf(j - 1, 1, i)
            cdf(j, sb(j), i) = cdf(j, sb(j), i) + h(i, j)
         end do
      end do
      do i = 1, 64
         call worm(p, ip)
         call worm(q, iq)
      end do
      ! A unit translation is a symmetry of these frozen amplitudes.
      if (rng_uniform(rng) < .5_dp) then
         do i = 1, m
            j = ib(shift(a(i)))
            pp(ia(shift(b(p(i))))) = j
            qq(ia(shift(b(q(i))))) = j
         end do
         p = pp
         q = qq
         do i = 1, m
            ip(p(i)) = i
            iq(q(i)) = i
         end do
      end if
      call colors()
   end subroutine
   subroutine worm(c, iv)
      integer c(:), iv(:), free, hole, lo, hi, bmid, j, oldc(m), oldiv(m), nxt
      real(dp) r
      oldc = c
      oldiv = iv
      free = 1 + int(rng_uniform(rng)*m)
      hole = c(free)
      do j = 1, 100*m
         r = rng_uniform(rng)*cdf(m, -sa(free), free)
         lo = 0
         hi = m
         do while (hi - lo > 1)
            bmid = (lo + hi)/2
            if (cdf(bmid, -sa(free), free) > r) then
               hi = bmid
            else
               lo = bmid
            end if
         end do
         nxt = iv(hi)
         c(free) = hi
         iv(hi) = free
         if (hi == hole) return
         free = nxt
      end do
      c = oldc
      iv = oldiv
   end subroutine
   real(dp) function incoming(c)
      integer c(:), i, j, k, a1, b1
      real(dp) inv(m), s
      do i = 1, m
         inv(i) = 1/h(i, c(i))
      end do
      incoming = .25_dp*nb
      do k = 1, nb
         a1 = ja(k)
         b1 = jb(k)
         if (c(a1) /= b1) cycle
         s = 0
         do j = 1, m
            s = s + h(a1, c(j))*h(j, b1)*inv(j)
         end do
         incoming = incoming - .5_dp*(1 + s*inv(a1))
      end do
   end function
   subroutine double_insert(de, h2)
      real(dp) de, h2
      integer i, j, u, v, lo, hi, merges, splits, same, conn(m, m)
      logical one, other
      conn = 0
      splits = 0
      same = 0
      merges = 0
      do i = 1, nb
         u = lab(ja(i))
         v = lb(jb(i))
         if (u /= v) then
            lo = min(u, v)
            hi = max(u, v)
            merges = merges + 2*conn(lo, hi) + 1
            conn(lo, hi) = conn(lo, hi) + 1
         else
            same = same + 1
            u = pos(ja(i))
            v = pos(ip(jb(i)))
            lo = min(u, v) + 1
            hi = max(u, v)
            do j = 1, nb
               if (lab(ja(j)) /= lb(jb(j))) cycle
               one = pos(ja(j)) >= lo .and. pos(ja(j)) <= hi
               other = pb(jb(j)) >= lo .and. pb(jb(j)) <= hi
               if (one .neqv. other) splits = splits + 1
            end do
         end if
      end do
      de = -.75_dp*same - offset
      h2 = de**2 + 3._dp*merges/16 - .75_dp*splits
   end subroutine
end module
