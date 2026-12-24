! Projected uniform Fermi sea. Translated from the production estimator.
! Physical spins periodic, auxiliary spinons antiperiodic. All internal site labels start at 0.
program fermi_grpa
   use common
   use solve, only: gevp
   use iso_fortran_env, only: int64
   use lg_rng, only: rng_seed, rng_uniform, rng_state
   implicit none
   integer, parameter :: L = 256, M = 128, nd = 64
   real(dp), parameter :: shift = .442_dp*L
   integer i, j, a, b, t, q, n1, n2, ns, seed, warm, j0, j1, d, u, v, id, io, rank
   integer spin(0:L - 1), sgn(0:M - 1), c(0:M - 1), s(0:M - 1), idx(0:L - 1), piv(M)
   real(dp) len(0:M - 1), logsin(0:L - 1, 0:L - 1), orb(0:L - 1, 0:M - 1), inv(0:M - 1, 0:M - 1), aa(0:M - 1, 0:M - 1)
   real(dp) down(0:M - 1, 0:M - 1), y(0:M - 1, 0:M - 1), rmat(0:M - 1, 0:M - 1), trans(0:M - 1, 0:M - 1), coef(0:L - 1)
   real(dp) hop(0:M - 1, 0:M - 1), hmat(0:M - 1, 0:M - 1), work(M*80), esum, eloc, cc, ee, worst, threshold
   real(dp) ec(nd), wt(nd), src(nd)
   real(dp), allocatable :: overlap(:, :, :), hs(:, :, :)
   complex(dp) z(0:nd - 1), hz(0:nd - 1), ph(0:L - 1), f0, h0
   type(rng_state) rng
   ns = opt(1, 512)
   j0 = opt(2, 128)
   j1 = opt(3, j0)
   seed = opt(4, 9757418)
   warm = opt(5, 2176)
   if (ns < 1 .or. j0 < 1 .or. j0 > j1 .or. j1 > 128 .or. warm < 0) error stop '1dchain-fgrpa samples jmin jmax seed warmup'
   call rng_seed(rng, int(seed, int64), 0)
   allocate (overlap(nd, nd, j0:j1), hs(nd, nd, j0:j1))
   overlap = 0
   hs = 0
   do a = 0, m - 1
      u = 2*a - m + 1
      sgn(a) = sign(1, u)
      c(a) = min(a, m - 1 - a)
      s(a) = max(a, m - 1 - a)
      len(a) = sqrt(.5_dp)
      do i = 0, L - 1
         orb(i, a) = sqrt(2._dp)*merge(cos(-pi*u*i/L), sin(pi*u*i/L), u < 0)
      end do
   end do
   do i = 0, L - 1
      spin(i) = 1 - mod(i, 2)
      ph(i) = exp(cmplx(0._dp, 2*pi*i/L, dp))
      do j = 0, L - 1
         logsin(i, j) = 0
         if (i /= j) logsin(i, j) = log(abs(sin(pi*(i - j)/L)))
      end do
   end do
   do i = 1, warm
      call sweep
   end do
   esum = 0
   worst = 0
   do t = 1, ns
      call sweep
      n1 = 0
      n2 = 0
      do i = 0, L - 1
         if (spin(i) == 1) then
            idx(i) = n1
            inv(n1, :) = orb(i, :)
            aa(n1, :) = (-1)**i*orb(i, :)
            n1 = n1 + 1
         else
            idx(i) = n2
            down(n2, :) = orb(i, :)
            y(n2, :) = (-1)**i*orb(i, :)
            n2 = n2 + 1
         end if
      end do
      call dgetrf(m, m, inv, m, piv, io)
      if (io /= 0) error stop 'singular Fermi sea'
      call dgetri(m, inv, m, piv, work, size(work), io)
      if (io /= 0) error stop 'inverse'
      call dgemm('N', 'N', m, m, m, 1._dp, inv, m, aa, m, 0._dp, rmat, m)
      call dgemm('N', 'N', m, m, m, 1._dp, down, m, inv, m, 0._dp, trans, m)
      call dgemm('N', 'N', m, m, m, -1._dp, down, m, rmat, m, 1._dp, y, m)
      hop = 0
      coef = 0
      eloc = .25_dp*L
      do i = 0, L - 1
         u = i
         v = mod(i + 1, L)
         if (spin(u) == spin(v)) cycle
         if (spin(u) == 0) then
            u = v
            v = i
         end if
         a = idx(u)
         b = idx(v)
         cc = trans(b, a)
         eloc = eloc - .5_dp*(1 + cc*cc)
         coef(u) = coef(u) + .5_dp*cc*cc
         coef(v) = coef(v) - .5_dp*cc*cc
         hop(a, :) = hop(a, :) - .5_dp*cc*y(b, :)
      end do
      esum = esum + eloc
      hmat = rmat
      call dgemm('N', 'N', m, m, m, 1._dp, inv, m, hop, m, eloc + shift, hmat, m)
      do q = j0, j1
         d = (q + 1)/2
         do i = 0, d - 1
            a = m - q + i
            u = q - 1 - i
            z(i) = gen(rmat, a, i)
            hz(i) = gen(hmat, a, i)
            if (i /= u) then
               z(i) = z(i) + gen(rmat, m - 1 - i, u)
               hz(i) = hz(i) + gen(hmat, m - 1 - i, u)
            end if
         end do
         if (t <= 8) then
            f0 = 0
            h0 = 0
            do i = 0, L - 1
               f0 = f0 + spin(i)*ph(mod(q*i, L))
               h0 = h0 + coef(i)*ph(mod(q*i, L))
            end do
            worst = max(worst, abs(f0 - sum(z(:d - 1))), abs(h0 + (eloc + shift)*f0 - sum(hz(:d - 1))))
            if (worst > 1.e-6_dp) error stop 'UFS particle-hole source check'
         end if
         do j = 1, d
            overlap(:d, j, q) = overlap(:d, j, q) + real(conjg(z(:d - 1))*z(j - 1), dp)
            hs(:d, j, q) = hs(:d, j, q) + real(conjg(z(:d - 1))*hz(j - 1), dp)
         end do
      end do
   end do
   src = 1/sqrt(real(L, dp))
   ee = esum/ns
   call output(id, 'UFS_mc', 'One mode: j, q/pi, mode, omega/J, Wzz, Wmp, E0/(LJ), samples')
   do q = j0, j1
      d = (q + 1)/2
      overlap(:, :, q) = overlap(:, :, q)/ns
      hs(:, :, q) = hs(:, :, q)/ns - (ee + shift)*overlap(:, :, q)
      call gevp(overlap(:d, :d, q), hs(:d, :d, q), src(:d), 1.e-8_dp, 0._dp, .false., rank, ec, wt, threshold)
      do i = 1, rank
         write (id, '(i5,es23.14,i5,4es24.15,i15)') q, q/128._dp, i, ec(i), wt(i), 2*wt(i), ee/L, ns
      end do
   end do
   close (id)
   print '(a,2es20.10)', 'UFS: E0/site, source residual ', ee/L, worst
contains
   subroutine sweep()
      integer j, a, b, x
      real(dp) logr
      do j = 1, L
         a = int(rng_uniform(rng)*L)
         b = mod(a + 1, L)
         if (rng_uniform(rng) < .2_dp) b = int(rng_uniform(rng)*L)
         if (spin(a) == spin(b)) cycle
         if (spin(a) == 0) then
            x = a
            a = b
            b = x
         end if
         logr = -logsin(b, a) + sum(spin*(logsin(b, :) - logsin(a, :)))
         if (logr >= 0) then
            spin(a) = 0
            spin(b) = 1
         else if (rng_uniform(rng) < exp(4*logr)) then
            spin(a) = 0
            spin(b) = 1
         end if
      end do
   end subroutine
   complex(dp) function gen(mat, i, j)
      real(dp) mat(0:, 0:)
      integer i, j
     gen = len(i)*len(j)*cmplx(mat(c(i), c(j)) + sgn(i)*sgn(j)*mat(s(i), s(j)), sgn(j)*mat(c(i), s(j)) - sgn(i)*mat(s(i), c(j)), dp)
   end function
end program
