! Fig. 9 uses signed pairing amplitudes, including same-sublattice pairs.
! Match the original fixed-first SR and importance-weighted search.
program optimize_ring
   use common
   use iso_fortran_env, only: int64
   use ti_model, only: ti_sample, ti_correlated
   use sr_numeric, only: full_statistics, full_sr_fixed_first
   implicit none
   integer, parameter :: L = 30, k = 15, nc = 4, eta = -1
   real(dp), parameter :: j2 = 0._dp
   integer steps, per, warm, seed, ns, blocksize, u, j, it, r, code, ok, logfile
   integer(int64) base
   real(dp) f(k), best(k), candidate(k), g(k), metric(k, k), step(k), info(7), diag(5), scale
   real(dp) en, se, newen, newse, besten, bestse, training, trainse, gradnorm
   real(dp), allocatable :: rows(:, :), verify(:, :)
   character(32) start
   steps = opt(1, 1)
   per = opt(2, 32)
   warm = opt(3, 16)
   seed = opt(4, 110420261)
   start = 'initial'
   if (command_argument_count() >= 5) call get_command_argument(5, start)
   if (steps < 0 .or. per < 8 .or. per > 65536 .or. mod(per, 8) /= 0 .or. warm < 0 .or. seed < 1 .or. command_argument_count() > 5) &
      error stop '1dchain-l30-opt steps samples_per_chain warmup seed [initial|paper]'
   ns = nc*per
   blocksize = min(per/8, 64)
   if (mod(per, blocksize) /= 0) error stop 'incomplete sample blocks'
   select case (start)
   case ('initial')
      call open_data(u, 'inputs/L30_initial')
   case ('paper')
      call open_data(u, 'inputs/L30_pair')
   case default
      error stop 'start = initial or paper'
   end select
   do j = 1, k
      read (u, *) r, f(j)
      if (r /= j .or. .not. ieee_is_finite(f(j))) error stop 'bad signed amplitudes'
   end do
   close (u)
   if (f(1) /= 1) error stop 'f(1) must equal one'
   allocate (rows(k + 4, ns), verify(k + 4, ns))
   call sample(f, int(seed, int64), verify, en, se)
   best = f
   besten = en
   bestse = se
   call output(logfile, 'L30_opt_history', 'iteration E_per_site SE gradient_norm accepted best_E_per_site best_SE')
   do it = 1, steps
      base = int(seed, int64) + 10000_int64*it
      call sample(f, base, rows, training, trainse)
      gradnorm = norm2(g(2:))
      code = full_sr_fixed_first(k, L, metric, g, .12_dp, 1.e-5_dp, .001_dp, .15_dp, .15_dp, step, info)
      if (code /= 0 .or. .not. all(ieee_is_finite(step))) error stop 'SR failed'
      ok = 0
      do j = 0, 3
         scale = .5_dp**j
         candidate = f + scale*step
         code = ti_correlated(L, eta, ns, rows, candidate, j2, nc, blocksize, diag)
         if (code /= 0) cycle
         if (.not. all(ieee_is_finite(diag))) cycle
         if (diag(4) < .6_dp .or. diag(5) > .05_dp) cycle
         if (diag(2) >= min(0._dp, .0001_dp*scale*info(7))) cycle
         call sample(candidate, base + 5000 + nc*j, verify, newen, newse)
         if (newen > en + hypot(newse, se)) cycle
         f = candidate
         en = newen
         se = newse
         ok = 1
         if (en < besten - .5_dp*hypot(bestse, se)) then
            best = f
            besten = en
            bestse = se
         end if
         exit
      end do
      write (logfile, '(i6,3es25.15,i4,2es25.15)') it, en, se, gradnorm, ok, besten, bestse
      flush (logfile)
   end do
   close (logfile)
   call output(u, 'L30_opt', 'r f(r), signed coefficients of the best verified candidate')
   do j = 1, k
      write (u, '(i4,es27.17)') j, best(j)
   end do
   close (u)
   print '(a,2es18.9)', 'L30 selected candidate E/(LJ), block SE ', besten, bestse
contains
   subroutine sample(pair, key, bank, energy, err)
      real(dp), intent(in)::pair(k)
      integer(int64), intent(in)::key
      real(dp), intent(out)::bank(:, :), energy, err
      real(dp) out(6), gse(k), cmean(nc), dmean(k), status(4)
      integer c, rc
      do c = 1, nc
         rc = ti_sample(L, eta, pair, per, warm, 1, key + c, mod(c, 3), bank(:, 1 + (c - 1)*per:c*per), status)
         if (rc /= 0) error stop 'L30 permanent sampling failed'
      end do
      rc = full_statistics(ns, k, bank, j2, nc, blocksize, out, g, gse, metric, cmean, dmean)
      if (rc /= 0) error stop 'bad statistics'
      if (.not. all(ieee_is_finite(out))) error stop 'nonfinite statistics'
      energy = out(1)
      err = out(2)
   end subroutine
end program
