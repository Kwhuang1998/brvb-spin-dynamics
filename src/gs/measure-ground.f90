! Optional independent frozen-parent measurement (the states used in GRPA).
! Two moment estimators: loop double insertion for S=1/2 chain,
! incoming bond-cover coefficients on the other four parent states.
program parent_run
   use parent_loops
   implicit none
   integer model, nblock, bs, warm, seed, g, j, it
   real(dp) ee, hh, se, s2, en, second, u, v
   model = opt(1, 2)
   nblock = opt(2, 8)
   bs = opt(3, 512)
   warm = opt(4, 128)
   seed = opt(5, 5231)
  if (model < 1 .or. model > 5 .or. nblock < 1 .or. bs < 1 .or. warm < 0) error stop 'measure-ground model nblocks block_length warmup seed'
   call setup_parent(model, seed)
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
end program
