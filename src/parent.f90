! Optional independent frozen-parent measurement (the states used in GRPA).
! Two moment estimators: loop double insertion for S=1/2 chain,
! incoming bond-cover coefficients on the other four parent states.
program parent_run
   use common
   use lg_rng
   use iso_fortran_env, only: int64
   implicit none
   type(rng_state) rng
   integer i, j, it, k, model, nx, ny, n, m, legs, nblock, bs, warm, seed, f, g, nb, ax, ay, bx, by, dy, dx
integer, allocatable :: a(:), b(:), ib(:), ia(:), p(:), q(:), ip(:), iq(:), sa(:), sb(:), ja(:), jb(:), lab(:), lb(:), pos(:), pb(:)
   real(dp), allocatable :: h(:, :), cdf(:, :, :)
   real(dp) rv(0:128, 0:128), offset, se, s2, en, second, u, v, ee, hh, z
   real(dp), parameter :: ref(5) = [-.44_dp, -1.4_dp, -2.83_dp, -4.76_dp, -.67_dp]
   character(10) name
   model = opt(1, 2)
   nblock = opt(2, 8)
   bs = opt(3, 512)
   warm = opt(4, 128)
   seed = opt(5, 5231)
  if (model < 1 .or. model > 5 .or. nblock < 1 .or. bs < 1 .or. warm < 0) error stop 'parent model nblocks block_length warmup seed'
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
   call open_data(f, 'inputs/'//trim(name)//'_h')
   rv = 0
   if (model == 5) then
      do i = 1, 42
         read (f, *) j, dx, dy, z
         rv(dx, dy) = z
         rv(dy, dx) = z
      end do
   else
      do i = 1, 64
         read (f, *) dx, z
         rv(dx, 0) = z
      end do
   end if
   close (f)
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
   do it = 1, warm
      call sweep()
   end do
   call output(g, trim(name)//'_blocks_mc', &
               'One block: block, samples, sum(E-offset)/J, sum[(H-offset)^2]/J^2; offset per site in usage guide')
   ee = 0
   hh = 0
   do it = 1, nblock
      se = 0
      s2 = 0
      do j = 1, bs
         call sweep()
         if (model == 1) then
            call double_insert(en, second)
         else
            u = incoming(p) - offset
            v = incoming(q) - offset
            en = .5_dp*(u + v)
            second = u*v
         end if
         se = se + en
         s2 = s2 + second
      end do
      ee = ee + se
      hh = hh + s2
      write (g, '(2i10,2es26.16)') it, bs, se, s2
   end do
   close (g)
   ee = ee/bs/nblock
   hh = hh/bs/nblock
   print '(a,2es21.11)', 'frozen parent: E/(NJ), raw variance/(NJ^2) ', (ee + offset)/n, (hh - ee*ee)/n
contains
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
end program
