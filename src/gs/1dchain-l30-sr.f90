! Production statistics, gauge balancing, correlated sampling and SR in Fortran.
module sr_numeric
   use iso_c_binding
   use perm_full, only: fail
   implicit none
contains
   real(c_double) function conservative_se(x, n, chains, base) result(se)
      integer, intent(in) :: n, chains, base
      real(c_double), intent(in) :: x(n)
      integer :: lengths(4), b, nb, z, k, lo, hi
      real(c_double) :: av, v, one, mu
      lengths = [base, 2*base, 4*base, n/chains]
      se = 0
      mu = sum(x)/n
      do z = 1, 4
         b = lengths(z)
         if (b < 1) cycle
         if (mod(n, b) /= 0 .or. n/b < 2) cycle
         nb = n/b
         v = 0
         do k = 1, nb
            lo = (k - 1)*b + 1
            hi = k*b
            av = sum(x(lo:hi))/b
            v = v + (av - mu)**2
         end do
         one = sqrt(v/real(nb - 1, c_double)/nb)
         se = max(se, one)
      end do
   end function
   integer(c_int) function full_statistics(n, k, rows, j2, chains, base, scalar, g, gse, S, cmean, dmean) &
      bind(C, name='full_statistics') result(code)
      integer(c_int), value :: n, k, chains, base
      real(c_double), value :: j2
      real(c_double), intent(in) :: rows(k + 4, n)
      real(c_double), intent(out) :: scalar(6), g(k), gse(k), S(k, k), cmean(chains), dmean(k)
      real(c_double), allocatable :: ec(:), dc(:, :), influence(:)
      real(c_double) :: mu, var, se, independent
      integer :: a, c, per
      code = 1
      if (mod(n, chains) /= 0 .or. mod(n, base) /= 0 .or. n/chains < base) then
         call fail('insufficient or incomplete statistical blocks')
         return
      end if
      allocate (ec(n), dc(n, k), influence(n))
      ec = rows(1, :) + j2*rows(2, :)
      mu = sum(ec)/n
      per = n/chains
      do c = 1, chains
         cmean(c) = sum(ec((c - 1)*per + 1:c*per))/per
      end do
      se = conservative_se(ec, n, chains, base)
      ec = ec - mu
      var = dot_product(ec, ec)/n
      do a = 1, k
         dmean(a) = sum(rows(a + 2, :))/n
         dc(:, a) = rows(a + 2, :) - dmean(a)
      end do
      call dgemv('T', n, k, 2._c_double/n, dc, n, ec, 1, 0._c_double, g, 1)
      call dgemm('T', 'N', k, k, n, 1._c_double/n, dc, n, dc, n, 0._c_double, S, k)
      do a = 1, k
         influence = 2*ec*dc(:, a) - g(a)
         gse(a) = conservative_se(influence, n, chains, base)
      end do
      independent = sqrt(var/max(1, n - 1))
      scalar = [mu, se, var, min(real(n, c_double), n*(independent/max(se, 1.e-30_c_double))**2), &
                sum(rows(1, :))/n, sum(rows(2, :))/n]
      code = 0
   end function
   integer(c_int) function full_sr(k, L, S, g, tau, cut, shift, amax, dmax, step, diag) bind(C, name='full_sr') result(code)
      integer(c_int), value :: k, L
      real(c_double), intent(in) :: S(k, k), g(k)
      real(c_double), value :: tau, cut, shift, amax, dmax
      real(c_double), intent(out) :: step(k), diag(7)
      real(c_double) :: U(k, k), ev(k), work(max(1, 4*k)), largest, coefficient, factor, dist, sz
      integer :: info, a, rank
      U = S
      call dsyev('V', 'U', k, U, k, ev, work, size(work), info)
      code = info
      if (info /= 0) then
         call fail('LAPACK dsyev SR failed')
         return
      end if
      largest = max(ev(k), 1.e-20_c_double)
      rank = 0
      step = 0
      do a = 1, k
         if (ev(a) <= max(cut*largest, 1.e-12_c_double)) cycle
         rank = rank + 1
         coefficient = dot_product(U(:, a), g)/(ev(a) + shift*largest)
         step = step - tau*L/2*coefficient*U(:, a)
      end do
      dist = sqrt(max(0._c_double, dot_product(step, matmul(S, step))))
      sz = maxval(abs(step))
      factor = min(1._c_double, amax/max(sz, 1.e-30_c_double), dmax/max(dist, 1.e-30_c_double))
      step = step*factor
      diag = [real(rank, c_double), real(k - rank, c_double), ev(1), largest, maxval(abs(step)), &
              sqrt(max(0._c_double, dot_product(step, matmul(S, step)))), dot_product(g, step)]
      code = 0
   end function
   integer(c_int) function full_sr_fixed_first(k, L, S, g, tau, cut, shift, amax, dmax, step, diag) &
      bind(C, name='full_sr_fixed_first') result(code)
      integer(c_int), value :: k, L
      real(c_double), intent(in) :: S(k, k), g(k)
      real(c_double), value :: tau, cut, shift, amax, dmax
      real(c_double), intent(out) :: step(k), diag(7)
      step = 0
      diag = 0
      code = 1
      if (k < 2) then
         call fail('fixed-reference SR requires at least two distance classes')
         return
      end if
      ! a(1) is not an optimization variable. Solve in the tangent space
      ! da(1)=0, rather than solving all coordinates and renormalizing later.
      code = full_sr(k - 1, L, S(2:k, 2:k), g(2:k), tau, cut, shift, amax, dmax, step(2:k), diag)
      step(1) = 0._c_double
   end function
end module

module ti_model
   use iso_c_binding
   use perm_full
   use sr_numeric, only: conservative_se
   implicit none
contains
   pure integer function ti_dimension(L, eta) result(p)
      integer, intent(in) :: L, eta
      p = L/2 - 1
      if (eta**(L/2) == -1) p = p + 1
   end function
   subroutine ti_map(L, eta, index, weight)
      integer, intent(in) :: L, eta
      integer, intent(out) :: index(L*(L - 1)/2), weight(L*(L - 1)/2)
      integer :: i, j, k, r, p
      p = ti_dimension(L, eta)
      k = 0
      do i = 0, L - 2
         do j = i + 1, L - 1
            k = k + 1
            r = j - i
            weight(k) = eta**i
            if (r > L/2) then
               r = L - r
               weight(k) = -eta**j
            end if
            index(k) = r
            if (r > p) then
               index(k) = 0
               weight(k) = 0
            end if
         end do
      end do
   end subroutine
   integer(c_int) function ti_expand(L, eta, f, h) bind(C, name='ti_expand') result(code)
      integer(c_int), value :: L, eta
      real(c_double), intent(in) :: f(*)
      real(c_double), intent(out) :: h(L*(L - 1)/2)
      integer :: idx(L*(L - 1)/2), w(L*(L - 1)/2), k
      code = 1
      if (abs(eta) /= 1 .or. mod(L, 2) /= 0 .or. L < 6 .or. L > 30) then
         call fail('invalid translation sector')
         return
      end if
      call ti_map(L, eta, idx, w)
      h = 0
      do k = 1, size(h)
         if (idx(k) > 0) h(k) = w(k)*f(idx(k))
      end do
      code = 0
   end function
   integer(c_int) function ti_sample(L, eta, f, ns, thermal, thin, seed, init, out, diag) bind(C, name='ti_sample') result(code)
      integer(c_int), value :: L, eta, ns, thermal, thin, init
      integer(c_int64_t), value :: seed
      real(c_double), intent(in) :: f(*)
      real(c_double), intent(out) :: out(ti_dimension(L, eta) + 4, ns), diag(4)
      real(c_double), allocatable :: full(:, :)
      real(c_double) :: h(L*(L - 1)/2)
      integer :: idx(L*(L - 1)/2), w(L*(L - 1)/2), p, k, s
      p = ti_dimension(L, eta)
      allocate (full(size(h) + 4, ns))
      code = ti_expand(L, eta, f, h)
      if (code /= 0) return
      code = full_sample_chain(L, h, ns, thermal, thin, seed, init, full, diag)
      if (code /= 0) return
      call ti_map(L, eta, idx, w)
      out = 0
      out(1:2, :) = full(1:2, :)
      do s = 1, ns
         do k = 1, size(h)
            if (idx(k) > 0) out(2 + idx(k), s) = out(2 + idx(k), s) + w(k)*full(2 + k, s)
         end do
      end do
      out(p + 3:p + 4, :) = full(size(h) + 3:size(h) + 4, :)
   end function
   integer(c_int) function ti_correlated(L, eta, n, rows, f, j2, chains, base, diag) bind(C, name='ti_correlated') result(code)
      integer(c_int), value :: L, eta, n, chains, base
      real(c_double), intent(in) :: rows(ti_dimension(L, eta) + 4, n), f(*)
      real(c_double), value :: j2
      real(c_double), intent(out) :: diag(5)
      type(model_t) :: model
      real(c_double) :: h(L*(L - 1)/2), ratio(n), hn(n), w(n), num(n), old(n), infl(n), scale, norm, energy, oldmean
      real(rk) :: hp(2)
      integer :: s, p
      p = ti_dimension(L, eta)
      code = ti_expand(L, eta, f, h)
      if (code /= 0) return
      code = 1
      if (.not. initialize(model, L, h)) return
      do s = 1, n
         if (.not. set_state(model, int(rows(p + 4, s), c_int32_t))) return
         hp = hpsi(model)
         ratio(s) = model%psi/rows(p + 3, s)
         hn(s) = (hp(1) + j2*hp(2))/rows(p + 3, s)/L
      end do
      scale = max(maxval(abs(ratio)), 1.e-300_c_double)
      ratio = ratio/scale
      hn = hn/scale
      w = ratio**2
      num = ratio*hn
      norm = sum(w)/n
      if (norm <= 0) then
         call fail('zero TI correlated overlap')
         return
      end if
      energy = sum(num)/n/norm
      old = rows(1, :) + j2*rows(2, :)
      oldmean = sum(old)/n
      infl = (num - energy*w)/norm - (old - oldmean)
      diag = [energy, energy - oldmean, conservative_se(infl, n, chains, base), sum(w)**2/(n*dot_product(w, w)), maxval(w)/sum(w)]
      code = 0
   end function
end module
