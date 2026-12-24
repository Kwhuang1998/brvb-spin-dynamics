program test_numerics
   use common
   use solve, only: gevp
   use square_solver, only: solve_q
   implicit none
   real(dp) :: a(2, 2), h(2, 2), src(2), e(2), w(2), tau, curve(0:2000), ef(2), se(2)
   complex(dp) :: z(2, 2), ident(2, 2), zh(2, 2), zs(2)
   integer :: r, i
   ! Diagonal problem with known O-orthonormalized energies and residues.
   a = 0
   h = 0
   a(1, 1) = 4
   a(2, 2) = 1
   h(1, 1) = 12
   h(2, 2) = 2
   src = [1._dp, 2._dp]
   call gevp(a, h, src, 0._dp, 0._dp, .false., r, e, w, tau)
   if (r /= 2) error stop 'expected both modes'
   call check('diagonal energies', maxval(abs(e - [2._dp, 3._dp])), 1.e-12_dp)
   call check('diagonal residues', maxval(abs(w - 4)), 1.e-12_dp)
   ! The protected-source rank-one case is the single-mode approximation.
   call gevp(a, h, src, 0._dp, 9._dp, .true., r, e, w, tau)
   if (r /= 1) error stop 'expected only source'
   call check('SMA and source norm', abs(e(1) - 2.5_dp) + abs(w(1) - 8), 1.e-12_dp)
   call gevp(a, h, src, 0._dp, 0._dp, .true., r, e, w, tau)
   if (r /= 2) error stop 'zero physical cutoff double-counted source'
   call check('B5 first moment', abs(sum(e*w) - dot_product(src, matmul(h, src))), 1.e-11_dp)
   ! Drop a negative direction while protecting a positive physical source.
   a(2, 2) = -.1_dp
   src = [1._dp, 0._dp]
   call gevp(a, h, src, 0._dp, 0._dp, .true., r, e, w, tau)
   if (r /= 1) error stop 'indefinite overlap'
   call check('adaptive floor', abs(tau - .5_dp), 1.e-12_dp)
   ! The zero source must not cause an arbitrary subthreshold pole.
   src = 0
   call gevp(a, h, src, 0._dp, 10._dp, .true., r, e, w, tau)
   if (r /= 0 .or. any(w /= 0) .or. any(e /= 0)) error stop 'unexpected pole in empty sector'
   ! Independent square-lattice complex metric test.
   ident = 0
   ident(1, 1) = 1
   ident(2, 2) = 1
   z = ident
   zh = ident
   zh(1, 2) = (0._dp, 0.5_dp)
   zh(2, 1) = conjg(zh(1, 2))
   zs = ident(:, 1)
   ef = 1
   se = 0
   call solve_q(z, zh, zs, ef, ident, se, r, e, w)
   if (r /= 2) error stop 'complex rank'
   call check('complex roots', maxval(abs(e - [.5_dp, 1.5_dp])), 1.e-12_dp)
   call check('complex weights', maxval(abs(w - .5_dp)), 1.e-12_dp)
   se = 1
   call solve_q(z, zh, zs, ef, ident, se, r, e, w)
   if (r /= 0) error stop 'unresolved square sector must be empty'
   curve = 0
   call add_peak(curve, .001_dp, .05_dp, 1._dp, 2._dp)
   call check('Gaussian integral', abs(sum(curve)*.001_dp - 2), 1.e-11_dp)
   call check('Gaussian first moment', abs(sum(curve*[(real(i, dp), i=0, 2000)])*1.e-6_dp - 2), 1.e-11_dp)
end program
