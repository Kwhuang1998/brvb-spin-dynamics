! Serial radial AP optimizer for the periodic 256-site chain.
! Each proposal uses a training sample, a separate baseline and a fresh trial.
program optimize_chain
   use parent_loops
   use chain_updates
   implicit none
   integer twos, steps, ns, warm, seed, it, i, k, logfile, accepted
   integer(int64) base
   real(dp), allocatable::e(:), bra(:, :), ket(:, :), total(:, :), w(:), bestw(:)
   real(dp) amp(64), candidate(64), step(ndim), g(ndim), metric(ndim, ndim), newg(ndim)
   real(dp) best, scale, chosen, ess, trial, mean, se, newmean, newse, spin, train
   character(32) method, start
   type(history) curvature
   twos = opt(1, 2)
   steps = opt(2, 3)
   ns = opt(3, 256)
   warm = opt(4, 128)
   seed = opt(5, 31415)
   method = 'sr'
   start = 'c1'
   if (twos >= 3) start = 'mf'
   if (command_argument_count() >= 6) call get_command_argument(6, method)
   if (command_argument_count() >= 7) call get_command_argument(7, start)
   if(command_argument_count()>7.or.twos<1.or.twos>4.or.steps<0.or.ns<16.or.mod(ns,8)/=0.or.warm<0.or.seed<1) &
      error stop '1dchain-opt 2S steps samples warmup seed [sr|lbfgs] [c1|mf|paper]'
   if (method /= 'sr' .and. method /= 'lbfgs') error stop 'unknown method'
   if (ns > 1000000) error stop 'serial sample bank exceeds one million draws'
   spin = .5_dp*twos
   if (start == 'paper') then
      call setup_parent(twos, seed)
      do i = 1, 64
         amp(i) = h(1, (i - 1)*twos + 1)
      end do
      if (amp(1) /= 1) error stop 'expected h(1)=1'
   else
      call mf_start(twos, start, amp)
      call setup_parent(twos, seed, amp)
   end if
   allocate (e(ns), bra(ndim, ns), ket(ndim, ns), total(ndim, ns), w(ns), bestw(ns))
   call output(logfile, trim(name)//'_opt_history', &
               'iteration baseline_E_per_site SE train_E_per_site norm_gradient selected_scale trial_E_per_site trial_SE accepted')
   do it = 1, steps
      base = int(seed, int64) + 3_int64*(it - 1)
      call sample(amp, base + 1, mean, se, .false.)
      call sample(amp, base, train, newse, .true.)
      call derivatives(e, bra, ket, g, metric)
      call direction(metric, g, method, curvature, step)
      total = bra + ket
      best = train
      chosen = 0
      do k = 0, 3
         scale = .5_dp**k
         w = matmul(transpose(total), scale*step)
         w = exp(w - maxval(w))
         w = w/sum(w)
         ess = 1/(ns*sum(w*w))
         if (ess < .8_dp) cycle
         trial = dot_product(e, w)
         if (trial >= best) cycle
         chosen = scale
         best = trial
         bestw = w
      end do
      accepted = 0
      newmean = ieee_value(0._dp, ieee_quiet_nan)
      newse = newmean
      if (chosen > 0) then
         candidate = amp
         candidate(2:) = amp(2:)*exp(chosen*step)
         ! Estimate both gradients on the same configurations.
         newg = matmul(total, bestw*(e - best))
         call sample(candidate, base + 2, newmean, newse, .false.)
         if (newmean + hypot(se, newse) < mean) then
            accepted = 1
            amp = candidate
            if (method == 'lbfgs') call update_history(curvature, chosen*step, newg - g)
         end if
      end if
      write (logfile, '(i8,7es25.15,i4)') it, mean, se, train, norm2(g), chosen, newmean, newse, accepted
      flush (logfile)
      call save()
   end do
   close (logfile)
   call save()
   call sample(amp, int(seed, int64) + 3_int64*steps, mean, se, .false.)
   print '(a,i1,a,2es18.9)', 'Radial AP, 2S=', twos, ' final E/(NJ), block SE ', mean, se
contains
   subroutine save()
      integer u, r
      call output(u, trim(name)//'_opt', 'r h(r), positive odd distances, fixed h(1)=1')
      do r = 1, 64
         write (u, '(i5,es27.17)') 2*r - 1, amp(r)
      end do
      close (u)
   end subroutine
   subroutine sample(h0, key, av, err, training)
      real(dp), intent(in)::h0(64)
      integer(int64), intent(in)::key
      real(dp), intent(out)::av, err
      logical, intent(in)::training
      integer r, j, c, idx, same, onsite, leg, other
      real(dp) blocks(8), obs
      call reset_chain(h0, key)
      do r = 1, warm
         call sweep()
      end do
      blocks = 0
      do r = 1, ns
         call sweep()
         same = count(lab(ja(1:nb)) == lb(jb(1:nb)))
         onsite = 0
         do j = 1, m
            leg = ((j - 1)/legs)*legs
            do other = leg + 1, leg + legs
               if (lab(j) == lab(other)) onsite = onsite + 1
               if (lb(j) == lb(other)) onsite = onsite + 1
            end do
         end do
         ! The on-site S(S+1) identity supplies a fixed control variate.
         obs = -.75_dp*same/n + 1.25_dp*(.75_dp*onsite/n - spin*(spin + 1))
         if (training) then
            e(r) = obs
            bra(:, r) = 0
            ket(:, r) = 0
            do j = 1, m
               idx = shell(j, p(j)) - 1
               if (idx > 0) bra(idx, r) = bra(idx, r) + 1
               idx = shell(j, q(j)) - 1
               if (idx > 0) ket(idx, r) = ket(idx, r) + 1
            end do
         end if
         c = 1 + (r - 1)/(ns/8)
         blocks(c) = blocks(c) + obs/(ns/8)
      end do
      av = sum(blocks)/8
      err = sqrt(sum((blocks - av)**2)/56)
      if (.not. ieee_is_finite(av + err)) error stop 'invalid energy'
   end subroutine
end program
