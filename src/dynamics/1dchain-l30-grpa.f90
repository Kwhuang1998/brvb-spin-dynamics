! No argument: test translation, inversion, spin flip and the source.
! 0: all seven momenta. 3,5,...,15: just one momentum. -2: test all orbits.
program l30
   use finite_chain
   use solve, only: solve4
   use iso_fortran_env, only: int64
   implicit none
   integer, parameter :: nstate = 155117520, chunk = 2048
   integer, allocatable :: reps(:), weights(:), links(:, :), nb(:), look(:), lengths(:)
   real(dp), allocatable :: bank(:, :), psi(:), sw(:), state(:, :, :), v(:, :, :), o(:, :), h(:, :)
   integer arg, nlo, nhi, i, j, k, ib, en, n, u, g, r, ns, keep, si
   integer choose(0:30, 0:15), masks(lanes)
   complex(dp) wave(0:dim - 1)
   real(dp) scalar, energy, norm, e(183), w(183), anti
   call prepare()
   arg = opt(1, -1)
   if (arg == -1) then
      call dry_run()
      stop
   end if
   if (arg /= -2 .and. arg /= 0 .and. (arg < 3 .or. arg > 15 .or. mod(arg, 2) == 0)) error stop 'use 0 or 3,5,7,9,11,13,15'
   call graph()
   if (arg == -2) stop
   nlo = merge(3, arg, arg == 0)
   nhi = merge(15, arg, arg == 0)
   allocate (bank(width, chunk), lengths(chunk), psi(nrep), sw(nrep), o(dim, dim), h(dim, dim))
   sw = sqrt(real(weights, dp))
   open (newunit=g, status='scratch', form='unformatted', access='stream', action='readwrite')
   do ib = 1, nrep, chunk
      en = min(chunk, nrep - ib + 1)
      !$omp parallel do private(masks,j) schedule(dynamic,4)
      do i = 1, en, lanes
         do j = 1, lanes
            masks(j) = reps(min(nrep, ib + i + j - 2))
         end do
         call minors(masks, bank(:, i:i + lanes - 1), lengths(i:i + lanes - 1))
      end do
      !$omp end parallel do
      if (ib == 1 .or. ib + en - 1 == nrep) then
         call plan(3)
         do i = 1, en
            call evaluate(reps(ib + i - 1), bank(:lengths(i), i), wave)
         end do
      end if
      psi(ib:ib + en - 1) = bank(1, :en)
      write (g) lengths(:en)
      do i = 1, en
         write (g) bank(:lengths(i), i)
      end do
      if (mod(ib - 1, chunk*32) == 0) then
         print *, 'representatives ', ib + en - 1, ' / ', nrep
         flush (6)
      end if
   end do
   norm = sum(weights*psi**2)
   energy = 0
   do i = 1, nrep
      scalar = (7.5_dp - .5_dp*nb(i))*psi(i)
      do j = 1, nb(i)
         k = links(j, i)
         si = merge(1, -1, btest(k, 21) .eqv. btest(k, 27))
         scalar = scalar + .5_dp*si*psi(ibits(k, 0, 21) + 1)
      end do
      energy = energy + weights(i)*psi(i)*scalar
   end do
   energy = energy/norm
   if (.not. ieee_is_finite(energy)) error stop 'nonfinite L30 energy'
   block
      integer :: nchars
      call get_environment_variable('BRVB_AMPLITUDES', length=nchars)
      if (nchars == 0) then
         call check('L30 energy', abs(energy + 13.319331958260456_dp), 2.e-9_dp)
      else
         print *, 'L30 energy for supplied amplitudes [J]', energy
      end if
   end block
   allocate (state(dim, 2, nrep), v(dim, 2, chunk))
   call output(u, 'L30_exact_sum', 'One mode: n, R, mode, omega/J, Wzz, fraction of Szz. Complete summation in variational basis.')
   do n = nlo, nhi, 2
      call plan(n)
      rewind (g)
      do ib = 1, nrep, chunk
         en = min(chunk, nrep - ib + 1)
         read (g) lengths(:en)
         do i = 1, en
            read (g) bank(:lengths(i), i)
         end do
         !$omp parallel do private(wave,k)
         do i = 1, en
            k = ib + i - 1
            call evaluate(reps(k), bank(:lengths(i), i), wave)
            state(:, 1, k) = real(wave, dp)*sw(k)
            state(:, 2, k) = aimag(wave)*sw(k)
         end do
         !$omp end parallel do
      end do
      call dsyrk('U', 'N', dim, nrep*2, 1/norm, state, dim, 0._dp, o, dim)
      do j = 1, dim
         o(j, 1:j - 1) = o(1:j - 1, j)
      end do
      h = 0
      do ib = 1, nrep, chunk
         en = min(chunk, nrep - ib + 1)
         !$omp parallel do
         do i = 1, en
            call act(ib + i - 1, v(:, :, i))
         end do
         !$omp end parallel do
         call dgemm('N', 'T', dim, dim, 2*en, 1/norm, state(1, 1, ib), dim, v, dim, 1._dp, h, dim)
      end do
      anti = maxval(abs(h - transpose(h)))
      call check('L30 anti-H', anti, 1.e-8_dp)
      h = (h + transpose(h))/2
      do r = 0, 8
         if (r == 1 .or. r == 2) cycle
         ns = 15 + 3*choose(r, 3)
         call solve4(o, h, ns, e, w, keep)
         call check('L30 source norm', abs(sum(w(:keep)) - o(1, 1)), 1.e-7_dp)
         do i = 1, keep
            write (u, '(3i6,3es25.16)') n, r, i, e(i), w(i), w(i)/o(1, 1)
         end do
      end do
      print *, 'n, Szz, m1/J = ', n, o(1, 1), h(1, 1)
      flush (u)
   end do
   close (u)
   close (g)
contains
   subroutine act(ii, y)
      integer ii, j, k, l, t
      real(dp) y(dim, 2), a, b, c
      complex(dp) phase
      y = (7.5_dp - .5_dp*nb(ii) - energy)*state(:, :, ii)
      do j = 1, nb(ii)
         k = links(j, ii)
         l = ibits(k, 0, 21) + 1
         t = ibits(k, 21, 6)
         phase = ph2(mod(t, 30))*(.5_dp*sw(ii)/sw(l))
         a = real(phase, dp)
         b = aimag(phase)
         c = merge(1._dp, -1._dp, t < 30)
         y(:, 1) = y(:, 1) + a*state(:, 1, l) - b*c*state(:, 2, l)
         y(:, 2) = y(:, 2) + b*state(:, 1, l) + a*c*state(:, 2, l)
      end do
   end subroutine
   integer function key(x)
      integer x, b, k, t
      b = x
      k = 0
      key = 1
      do while (b /= 0)
         t = trailz(b)
         k = k + 1
         key = key + choose(t, k)
         b = ibclr(b, t)
      end do
   end function
   subroutine graph()
      integer i, j, l, x, y, p, t, b, k, code, lo, idx, cnt
      integer(int64) total
      choose = 0
      choose(:, 0) = 1
      do i = 1, 30
         do j = 1, min(i, 15)
            choose(i, j) = choose(i - 1, j) + choose(i - 1, j - 1)
         end do
      end do
      allocate (reps(nrep), weights(nrep), links(30, nrep), nb(nrep), look(nstate))
      look = -1
      x = allm
      idx = 0
      do i = 1, nstate/2
         if (look(i) == -1) then
            idx = idx + 1
            if (idx > nrep) error stop "orbit overflow"
            reps(idx) = x
            cnt = 0
            do p = 0, 1
               y = merge(x, refl(x), p == 0)
               do t = 0, 29
                  b = rot(y, t)
                  if (b == x .or. b == full - x) cnt = cnt + 1
                  k = key(b)
                  code = ior(idx - 1, ishft(t + 30*p, 21))
                  look(k) = code
                  look(nstate + 1 - k) = ibset(code, 27)
               end do
            end do
            weights(idx) = 120/cnt
         end if
         lo = iand(x, -x)
         y = x + lo
         x = ior(y, ishft(ieor(x, y), -2 - trailz(lo)))
      end do
      if (idx /= nrep .or. sum(weights) /= nstate .or. any(look < 0)) error stop 'orbit count'
      !$omp parallel do private(x,b,j,l,y)
      do i = 1, nrep
         x = reps(i)
         b = ieor(x, rot(x, 1))
         j = 0
         do while (b /= 0)
            l = trailz(b)
            b = ibclr(b, l)
            y = ieor(x, ior(ibset(0, l), ibset(0, mod(l + 29, 30))))
            j = j + 1
            links(j, i) = look(key(y))
         end do
         nb(i) = j
      end do
      !$omp end parallel do
      deallocate (look)
      total = sum(int(weights, int64)*nb)
      if (total /= 2406996000_int64 .or. sum(nb) /= 20141762) error stop 'graph size'
      print *, 'L30 Hilbert dimension, symmetry orbits, directed flips: ', sum(weights), idx, total
   end subroutine
end program
