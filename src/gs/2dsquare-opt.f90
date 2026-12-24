! Serial D4-symmetric AP optimization for the 24 x 24 nearest-neighbor model.
! Step sizes follow the production stages. Block counts are local run settings.
program optimize_square
   use common, only: opt, open_data, output
   use rvb_precision
   use rvb_lattice
   use rvb_sampler
   use rvb_linalg, only: sr_direction
   implicit none
   integer, parameter :: p = 41
   type(lattice_t) g
   type(sampler_t) s
   integer steps, ns, warm, seed, stage, nkeep, u, i, k, it, j, dx, dy, f
   real(dp), parameter::rates(7) = [.01_dp, .005_dp, .002_dp, .001_dp, .0005_dp, .0005_dp, .00025_dp]
   real(dp), parameter::caps(7) = [.03_dp, .015_dp, .008_dp, .004_dp, .002_dp, .002_dp, .001_dp]
   real(dp) amp(p + 1), theta(p), grad(p), metric(p, p), fisher(p, p), step(p), eig(p), dt
   real(dp) tail(p, 128), en, se
   real(dp), allocatable::row(:), mean(:)
   character(32) start
   steps = opt(1, 4)
   ns = opt(2, 512)
   warm = opt(3, 256)
   seed = opt(4, 27183)
   stage = opt(5, 1)
   start = 'mf'
   if (command_argument_count() >= 6) call get_command_argument(6, start)
   if(command_argument_count()>6.or.steps<0.or.ns<16.or.mod(ns,8)/=0.or.warm<0.or.seed<1.or.stage<1.or.stage>7) &
      error stop '2dsquare-opt steps samples warmup seed stage [mf|paper]'
   call build_lattice(g, 24, 24, 2)
   call require(g%nclass == p + 1, 'expected 42 D4 classes')
   allocate (row(statistic_width(p)), mean(statistic_width(p)))
   select case (start)
   case ('mf')
      call initialize_h(g, amp, 3._dp, 0._dp, .true.)
   case ('paper')
      call open_data(f, 'inputs/square_h')
      do i = 1, p + 1
         read (f, *) j, dx, dy, amp(i)
         call require(j == i .and. dx == g%cx(i) .and. dy == g%cy(i), 'bad D4 table')
      end do
      close (f)
   case default
      error stop 'start = mf or paper'
   end select
   call require(amp(1) == 1 .and. all(amp > 0) .and. all(ieee_is_finite(amp)), 'invalid initial state')
   call s%init(g, amp, int(seed, i8), 0)
   theta = log(amp(2:))
   call output(u, 'square_opt_history', 'iteration E_per_site block_SE gradient_rms_per_site max_log_step min_metric_eigenvalue')
   do it = 1, steps
      call s%sweep(g, warm)
      call sample()
      dt = rates(stage)/sqrt(1 + .002_dp*(it - 1))
      call sr_direction(metric, grad, fisher, dt, .05_dp, .001_dp, .001_dp, caps(stage), .02_dp, step, eig)
      step = max(-18._dp, min(2._dp, theta + step)) - theta
      write (u, '(i8,5es25.15)') it, en/g%n, se/g%n, norm2(grad)/(sqrt(real(p, dp))*g%n), maxval(abs(step)), minval(eig)
      theta = theta + step
      tail(:, 1 + mod(it - 1, 128)) = theta
      amp(2:) = exp(theta)
      call s%set_h(g, amp)
   end do
   close (u)
   nkeep = min(steps, 128)
   if (nkeep > 0) amp(2:) = exp(sum(tail(:, :nkeep), dim=2)/nkeep)
   call output(u, 'square_opt', 'class_id dx dy h, mean in log space of the last up to 128 updates')
   do k = 1, p + 1
      write (u, '(3i6,es27.17)') k, g%cx(k), g%cy(k), amp(k)
   end do
   close (u)
   call s%init(g, amp, int(seed, i8) + 100003_i8, 1)
   call s%sweep(g, warm)
   call sample()
   print '(a,2es18.9)', 'Square AP final E/(NJ), block SE ', en/g%n, se/g%n
contains
   subroutine sample()
      integer r, b
      real(dp) blocks(8)
      mean = 0
      blocks = 0
      do r = 1, ns
         call s%sweep(g, 2)
         call measure_ground(s, g, 1._dp, 0._dp, row)
         mean = mean + row
         b = 1 + (r - 1)/(ns/8)
         blocks(b) = blocks(b) + row(1)/(ns/8)
      end do
      call ground_statistics(mean/ns, p, en, grad, metric, fisher)
      se = sqrt(sum((blocks - en)**2)/56)
      call require(ieee_is_finite(en + se), 'invalid square energy')
   end subroutine
end program
