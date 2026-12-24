program test_gs
   use common, only: dp, check
   use chain_updates
   use perm_full, only: full_raw
   use ti_model, only: ti_expand, ti_map
   implicit none
   integer i, j, code, masks(20), n, idx(15), phase(15)
   real(dp) amp(64), e(4), bra(ndim, 4), ket(ndim, 4), grad(ndim), metric(ndim, ndim), d(ndim)
   real(dp) w(4), xp, xm, v(3), h(15), out(18, 20), dv(20), ep, em, g, t
   type(history) cache

   call mf_start(3, 'mf', amp)
   call check('S=3/2 finite saddle seed h(3)', abs(amp(2) - .1677377_dp), 1.e-7_dp)
   call mf_start(4, 'mf', amp)
   call check('S=2 finite saddle seed h(3)', abs(amp(2) - .16792524720624424_dp), 1.e-12_dp)
   ! Compare the energy derivative with an independent centered difference
   ! of a four-configuration reweighted energy.
   e = [-1._dp, .7_dp, .5_dp, -.9_dp]
   bra = 0
   ket = 0
   bra(1, :) = [1, 1, 0, 0]
   ket(1, :) = [1, 0, 1, 0]
   ket(2, :) = [0, 0, 1, 1]
   call derivatives(e, bra, ket, grad, metric)
   t = 1.e-5_dp
   w = exp(t*(bra(1, :) + ket(1, :)))
   xp = dot_product(w, e)/sum(w)
   w = 1/w
   xm = dot_product(w, e)/sum(w)
   call check('AP gradient', abs((xp - xm)/(2*t) - grad(1)), 1.e-9_dp)
   call check('Symmetrized cross metric', abs(metric(1, 2) + .125_dp) + abs(metric(1, 1)), 1.e-14_dp)
   call direction(metric, grad, 'sr', cache, d)
   if (dot_product(grad, d) >= 0 .or. maxval(abs(d)) > .04000001_dp) error stop 'bad SR step'
   d = 0
   d(1) = 1
   call update_history(cache, d, -d)
   if (cache%used /= 0) error stop 'negative curvature accepted'
   call update_history(cache, d, 2*d)
   grad = d*.02_dp
   call direction(metric, grad, 'lbfgs', cache, d)
   call check('L-BFGS secant', abs(d(1) + .01_dp), 1.e-13_dp)

   ! Exact sum over the 20 zero-magnetization configurations of a six-site
   ! ring. Test a signed same-sublattice amplitude, including its orientation.
   n = 0
   do i = 0, 63
      if (popcnt(i) /= 3) cycle
      n = n + 1
      masks(n) = i
   end do
   v = [1._dp, .31_dp, .12_dp]
   call ti_map(6, -1, idx, phase)
   do i = -1, 1
      v(2) = .31_dp + i*t
      code = ti_expand(6, -1, v, h)
      if (code /= 0) error stop 'distance map'
      code = full_raw(6, h, n, masks, out)
      if (code /= 0) error stop 'six-site permanent'
      xp = dot_product(out(1, :), out(2, :))/sum(out(1, :)**2)
      if (i == -1) em = xp
      if (i == 1) ep = xp
      if (i == 0) then
         dv = 0
         do j = 1, 15
            if (idx(j) == 2) dv = dv + phase(j)*out(3 + j, :)
         end do
         g = 2*dot_product(dv, out(2, :) - xp*out(1, :))/sum(out(1, :)**2)
      end if
   end do
   if (abs(g) < 1.e-5_dp) error stop 'trivial signed gradient test'
   call check('Signed permanent gradient, six sites', abs((ep - em)/(2*t) - g), 1.e-7_dp)
end program
