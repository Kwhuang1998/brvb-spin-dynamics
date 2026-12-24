! Signed, antisymmetric singlets on the 30-site ring.
! DP permanent and reverse derivatives; shared Glynn Hpsi contraction with
! division-free products and a direct dynamic-programming fallback.
module perm_full
   use iso_c_binding
   use, intrinsic :: ieee_arithmetic
   use lg_rng, only: rng_state, rng_seed, rng_uniform
   implicit none
   integer, parameter :: rk = c_double, qk = selected_real_kind(30, 4000), maxm = 15, maxl = 30
   integer(c_int64_t), save :: fallback_count = 0, hfallback_count = 0
   character(c_char), target :: error_text(256) = c_null_char
   type model_t
      integer :: L = 0, m = 0, k = 0, eta = 0, up(maxm) = 0, down(maxm) = 0, idx(0:maxl - 1, 0:maxl - 1) = 0
      integer(c_int32_t) :: mask = 0
      real(rk) :: a(0:maxl - 1, 0:maxl - 1) = 0, b(maxm, maxm) = 0, g(maxm, maxm) = 0, psi = 0, condition = 1
      real(rk), allocatable :: f(:), ab(:), back(:), abback(:)
   end type
contains
   logical function symmetry_node(L, eta, mask) result(node)
      integer, intent(in) :: L, eta
      integer(c_int32_t), intent(in) :: mask
      integer(c_int32_t) :: shifted, reflected, allbits
      integer :: i, r, lt, lr, spin_flip
      node = .false.
      if (eta == 0) return
      lt = eta**(L/2)
      lr = (-1)**(L/2)
      spin_flip = (-1)**(L/2)
      if (eta == -1) lr = 1
      allbits = 2_c_int32_t**L - 1
      shifted = mask
      reflected = 0
      do i = 0, L - 1
         if (btest(mask, i)) reflected = ibset(reflected, modulo(-i, L))
      end do
      do r = 0, L - 1
         if ((shifted == mask .and. lt**r == -1) .or. (reflected == mask .and. lr*lt**r == -1)) then
            node = .true.
            return
         end if
         ! perm(-B^T)=(-1)^(L/2)*perm(B). Include stabilizers combining
         ! global spin inversion with translation/reflection. These are exact
         ! nodes of the entire TI family, even when floating arithmetic leaves
         ! a tiny residual. Do not classify generic small amplitudes as zero.
         if ((ieor(shifted, allbits) == mask .and. spin_flip*lt**r == -1) .or. &
             (ieor(reflected, allbits) == mask .and. spin_flip*lr*lt**r == -1)) then
            node = .true.
            return
         end if
         shifted = ior(iand(shiftl(shifted, 1), allbits), shiftr(shifted, L - 1))
         reflected = ior(iand(shiftl(reflected, 1), allbits), shiftr(reflected, L - 1))
      end do
   end function
   subroutine fail(message)
      character(*), intent(in) :: message
      integer :: i
      error_text = c_null_char
      do i = 1, min(255, len_trim(message))
         error_text(i) = message(i:i)
      end do
   end subroutine
   logical function initialize(model, L, h)
      type(model_t), intent(out) :: model
      integer, intent(in) :: L
      real(c_double), intent(in) :: h(*)
      integer :: i, j, k, last
      logical :: is_ti
      initialize = .false.
      if (L < 6 .or. L > 30 .or. mod(L, 2) /= 0) then
         call fail('require even 6 <= L <= 30')
         return
      end if
      model%L = L
      model%m = L/2
      model%k = L*(L - 1)/2
      k = 0
      do i = 0, L - 2
         do j = i + 1, L - 1
            k = k + 1
            if (.not. ieee_is_finite(h(k))) then
               call fail('nonfinite amplitude')
               return
            end if
            model%a(i, j) = h(k)
            model%a(j, i) = -h(k)
            model%idx(i, j) = k
            model%idx(j, i) = -k
         end do
      end do
      do k = 1, -1, -2
         is_ti = .true.
         do j = 0, L - 1
            do i = 0, L - 1
               if (model%a(modulo(i + 1, L), modulo(j + 1, L)) /= k*model%a(i, j)) is_ti = .false.
            end do
         end do
         if (is_ti) then
            model%eta = k
            exit
         end if
      end do
      last = 2**model%m - 1
      allocate (model%f(0:last), model%ab(0:last), model%back(0:last), model%abback(0:last))
      initialize = .true.
   end function
   subroutine permanent(model, b, derivatives, value, g, condition)
      type(model_t), intent(inout) :: model
      real(rk), intent(in) :: b(maxm, maxm)
      logical, intent(in) :: derivatives
      real(rk), intent(out) :: value, g(maxm, maxm), condition
      real(rk) :: ag(maxm, maxm), v, av, mincond
      integer :: last, mask, bits, r, j, prev
      last = 2**model%m - 1
      model%f(0) = 1
      model%ab(0) = 1
      g = 0
      ag = 0
      do mask = 1, last
         r = popcnt(mask)
         bits = mask
         v = 0
         av = 0
         do while (bits /= 0)
            j = trailz(bits)
            prev = ibclr(mask, j)
            v = v + b(r, j + 1)*model%f(prev)
            av = av + abs(b(r, j + 1))*model%ab(prev)
            bits = ibclr(bits, j)
         end do
         model%f(mask) = v
         model%ab(mask) = av
      end do
      value = model%f(last)
      condition = 1
      if (model%ab(last) > 0) condition = abs(value)/model%ab(last)
      mincond = condition
      if (derivatives) then
         model%back = 0
         model%back(last) = 1
         model%abback = 0
         model%abback(last) = 1
         do mask = last, 1, -1
            r = popcnt(mask)
            bits = mask
            do while (bits /= 0)
               j = trailz(bits)
               prev = ibclr(mask, j)
               g(r, j + 1) = g(r, j + 1) + model%back(mask)*model%f(prev)
               ag(r, j + 1) = ag(r, j + 1) + model%abback(mask)*model%ab(prev)
               model%back(prev) = model%back(prev) + model%back(mask)*b(r, j + 1)
               model%abback(prev) = model%abback(prev) + model%abback(mask)*abs(b(r, j + 1))
               bits = ibclr(bits, j)
            end do
         end do
         do j = 1, model%m
            do r = 1, model%m
               if (ag(r, j) > 0) mincond = min(mincond, abs(g(r, j))/ag(r, j))
            end do
         end do
      end if
      if (mincond < 1.e-8_rk) call permanent_quad(model%m, b, derivatives, value, g, condition)
   end subroutine
   subroutine permanent_quad(n, b, derivatives, value, g, condition)
      integer, intent(in) :: n
      real(rk), intent(in) :: b(maxm, maxm)
      logical, intent(in) :: derivatives
      real(rk), intent(out) :: value, g(maxm, maxm), condition
      real(qk), allocatable :: f(:), back(:), ab(:)
      real(qk) :: a(maxm, maxm), grad(maxm, maxm), v, av
      integer :: last, mask, bits, r, j, prev
      fallback_count = fallback_count + 1
      last = 2**n - 1
      allocate (f(0:last), ab(0:last))
      f(0) = 1
      ab(0) = 1
      a = real(b, qk)
      grad = 0
      do mask = 1, last
         r = popcnt(mask)
         bits = mask
         v = 0
         av = 0
         do while (bits /= 0)
            j = trailz(bits)
            prev = ibclr(mask, j)
            v = v + a(r, j + 1)*f(prev)
            av = av + abs(a(r, j + 1))*ab(prev)
            bits = ibclr(bits, j)
         end do
         f(mask) = v
         ab(mask) = av
      end do
      value = real(f(last), rk)
      condition = 1
      if (ab(last) > 0) condition = real(abs(f(last))/ab(last), rk)
      if (derivatives) then
         allocate (back(0:last))
         back = 0
         back(last) = 1
         do mask = last, 1, -1
            r = popcnt(mask)
            bits = mask
            do while (bits /= 0)
               j = trailz(bits)
               prev = ibclr(mask, j)
               grad(r, j + 1) = grad(r, j + 1) + back(mask)*f(prev)
               back(prev) = back(prev) + back(mask)*a(r, j + 1)
               bits = ibclr(bits, j)
            end do
         end do
      end if
      g = real(grad, rk)
   end subroutine
   logical function set_state(model, mask)
      type(model_t), intent(inout) :: model
      integer(c_int32_t), intent(in) :: mask
      real(rk) :: b(maxm, maxm), g(maxm, maxm), v, c
      integer :: i, j, nu, nd
      set_state = .false.
      if (popcnt(mask) /= model%m .or. shiftr(mask, model%L) /= 0) then
         call fail('invalid Sz=0 configuration')
         return
      end if
      model%mask = mask
      nu = 0
      nd = 0
      do i = 0, model%L - 1
         if (btest(mask, i)) then
            nu = nu + 1
            model%up(nu) = i
         else
            nd = nd + 1
            model%down(nd) = i
         end if
      end do
      b = 0
      do j = 1, model%m
         do i = 1, model%m
            b(i, j) = model%a(model%up(i), model%down(j))
         end do
      end do
      call permanent(model, b, .false., v, g, c)
      model%b = b
      model%psi = v
      model%condition = c
      if (symmetry_node(model%L, model%eta, mask)) model%psi = 0
      set_state = .true.
   end function
   subroutine derivatives(model)
      type(model_t), intent(inout) :: model
      real(rk) :: b(maxm, maxm), g(maxm, maxm), v, c
      b = model%b
      call permanent(model, b, .true., v, g, c)
      model%psi = v
      model%g = g
      model%condition = c
      if (symmetry_node(model%L, model%eta, model%mask)) model%psi = 0
   end subroutine
   subroutine exchange(model, r, s, b, value, condition)
      type(model_t), intent(inout) :: model
      integer, intent(in) :: r, s
      real(rk), intent(out) :: b(maxm, maxm), value, condition
      real(rk) :: g(maxm, maxm)
      integer :: i, j
      b = model%b
      if (symmetry_node(model%L, model%eta, ieor(ieor(model%mask, shiftl(1_c_int32_t, model%up(r))), &
                                                 shiftl(1_c_int32_t, model%down(s))))) then
         value = 0
         condition = 1
         return
      end if
      do j = 1, model%m
         b(r, j) = model%a(model%down(s), model%down(j))
      end do
      do i = 1, model%m
         b(i, s) = model%a(model%up(i), model%up(r))
      end do
      b(r, s) = model%a(model%down(s), model%up(r))
      call permanent(model, b, .false., value, g, condition)
   end subroutine
   subroutine glynn_x(model, x, err)
      type(model_t), intent(in) :: model
      real(rk), intent(out) :: x(2), err(2)
      real(rk) :: u(maxm, maxm), v(maxm, maxm), ls(maxm), vs(maxm), qs(maxm, 2), fs(maxm, 2)
      real(rk) :: pre(0:maxm), suf(maxm + 1), mid, p, term(2), acc(2), comp(2), y(2), z(2), abst(2)
      integer :: eps(maxm), jr(4*maxm, 2), js(4*maxm, 2), nb(2), d, n, i, j, r, s, t, h, step, sgn, dist
      n = model%m
      nb = 0
      u = 0
      v = 0
      do j = 1, n
         do i = 1, n
            u(i, j) = model%a(model%up(i), model%up(j))
            v(i, j) = model%a(model%down(i), model%down(j))
            dist = abs(model%up(i) - model%down(j))
            dist = min(dist, model%L - dist)
            if (dist == 1 .or. dist == 2) then
               nb(dist) = nb(dist) + 1
               jr(nb(dist), dist) = i
               js(nb(dist), dist) = j
            end if
         end do
      end do
      eps = 1
      sgn = 1
      acc = 0
      comp = 0
      err = 0
      ls = 0
      vs = 0
      do step = 0, 2**(n - 1) - 1
         if (step > 0) then
            h = trailz(step) + 2
            ls(1:n) = ls(1:n) - 2*eps(h)*model%b(h, 1:n)
            vs(1:n) = vs(1:n) - 2*eps(h)*u(h, 1:n)
            eps(h) = -eps(h)
            sgn = -sgn
         end if
         ! Periodic exact refresh bounds Gray-code roundoff drift.
         if (mod(step, 64) == 0) then
            ls = 0
            vs = 0
            do i = 1, n
               ls(1:n) = ls(1:n) + eps(i)*model%b(i, 1:n)
               vs(1:n) = vs(1:n) + eps(i)*u(i, 1:n)
            end do
         end if
         qs = 0
         fs = 0
         do d = 1, 2
            do i = 1, nb(d)
               r = jr(i, d)
               s = js(i, d)
               qs(s, d) = qs(s, d) + eps(r)*model%b(r, s)
               fs(s, d) = fs(s, d) + eps(r)*vs(r)
            end do
         end do
         pre(0) = 1
         suf(n + 1) = 1
         do s = 1, n
            pre(s) = pre(s - 1)*ls(s)
         end do
         do s = n, 1, -1
            suf(s) = suf(s + 1)*ls(s)
         end do
         term = 0
         abst = 0
         do s = 1, n
            p = pre(s - 1)*suf(s + 1)
            z = -qs(s, :)*p
            term = term + z
            abst = abst + abs(z)
            mid = 1
            do t = s + 1, n
               p = pre(s - 1)*mid*suf(t + 1)
               z = v(s, t)*(fs(s, :) - fs(t, :))*p
               term = term + z
               abst = abst + abs(z)
               mid = mid*ls(t)
            end do
         end do
         y = sgn*term - comp
         z = acc + y
         comp = (z - acc) - y
         acc = z
         err = err + abst
      end do
      x = acc/real(2**(n - 1), rk)
      err = err/real(2**(n - 1), rk)*epsilon(1._rk)*1024
   end subroutine
   function hpsi(model) result(hp)
      type(model_t), intent(inout) :: model
      real(rk) :: hp(2), x(2), err(2), hz(2), b(maxm, maxm), value, c
      integer :: d, i, j, r, s, dist
      hz = 0
      do d = 1, 2
         do i = 0, model%L - 1
            j = mod(i + d, model%L)
            if (btest(model%mask, i) .eqv. btest(model%mask, j)) then
               hz(d) = hz(d) + 0.25_rk
            else
               hz(d) = hz(d) - 0.25_rk
            end if
         end do
      end do
      call glynn_x(model, x, err)
      do d = 1, 2
         if (err(d) > 1.e-9_rk*(abs(model%psi) + abs(x(d))) .or. .not. ieee_is_finite(x(d))) then
            hfallback_count = hfallback_count + 1
            x(d) = 0
            do s = 1, model%m
               do r = 1, model%m
                  dist = abs(model%up(r) - model%down(s))
                  dist = min(dist, model%L - dist)
                  if (dist /= d) cycle
                  call exchange(model, r, s, b, value, c)
                  x(d) = x(d) + value
               end do
            end do
         end if
      end do
      hp = hz*model%psi + 0.5_rk*x
      if (symmetry_node(model%L, model%eta, model%mask)) hp = 0
   end function
   subroutine raw_row(model, out)
      type(model_t), intent(inout) :: model
      real(c_double), intent(out) :: out(*)
      real(rk) :: hp(2)
      integer :: r, s, k
      call derivatives(model)
      hp = hpsi(model)
      out(1) = model%psi
      out(2:3) = hp
      out(4:3 + model%k) = 0
      do s = 1, model%m
         do r = 1, model%m
            k = model%idx(model%up(r), model%down(s))
            out(3 + abs(k)) = sign(1._rk, real(k, rk))*model%g(r, s)
         end do
      end do
   end subroutine
   logical function safe_state(model)
      type(model_t), intent(in) :: model
      character(256) :: message
      safe_state = .false.
      if (model%psi == 0 .or. .not. ieee_is_finite(model%psi)) then
         call fail('zero or nonfinite sampled permanent')
         return
      end if
      if (model%condition < 1.e-20_rk) then
         write (message, '(a,i0,a,es22.14,a,es22.14)') &
            'permanent cancellation exceeds certified precision; mask=', model%mask, &
            ' psi=', model%psi, ' condition=', model%condition
         call fail(trim(message))
         return
      end if
      safe_state = .true.
   end function
   subroutine observation(model, out)
      type(model_t), intent(inout) :: model
      real(c_double), intent(out) :: out(*)
      real(c_double) :: raw(3 + model%k)
      call raw_row(model, raw)
      out(1:2) = raw(2:3)/model%psi/model%L
      out(3:2 + model%k) = raw(4:3 + model%k)/model%psi
      out(3 + model%k) = model%psi
      out(4 + model%k) = real(model%mask, c_double)
   end subroutine
   integer(c_int) function full_raw(L, h, count, masks, out) bind(C, name='full_raw') result(code)
      integer(c_int), value :: L, count
      real(c_double), intent(in) :: h(*)
      integer(c_int32_t), intent(in) :: masks(count)
      real(c_double), intent(out) :: out(3 + L*(L - 1)/2, count)
      type(model_t) :: model
      integer :: s
      code = 1
      if (.not. initialize(model, L, h)) return
      do s = 1, count
         if (.not. set_state(model, masks(s))) return
         call raw_row(model, out(:, s))
      end do
      code = 0
   end function
   logical function sweep(model, rng, proposals, accepts)
      type(model_t), intent(inout) :: model
      type(rng_state), intent(inout) :: rng
      integer(c_int64_t), intent(inout) :: proposals, accepts
      real(rk) :: b(maxm, maxm), value, c, ratio
      integer :: z, r, s, i, j
      sweep = .false.
      do z = 1, model%L
         r = 1 + int(rng_uniform(rng)*model%m)
         s = 1 + int(rng_uniform(rng)*model%m)
         call exchange(model, r, s, b, value, c)
         ratio = value/model%psi
         proposals = proposals + 1
         if (rng_uniform(rng) < min(1._rk, ratio*ratio)) then
            i = model%up(r)
            j = model%down(s)
            model%up(r) = j
            model%down(s) = i
            model%mask = ieor(ieor(model%mask, shiftl(1_c_int32_t, i)), shiftl(1_c_int32_t, j))
            model%b = b
            model%psi = value
            model%condition = c
            accepts = accepts + 1
            if (.not. safe_state(model)) return
         end if
      end do
      sweep = .true.
   end function
   integer(c_int) function full_sample_chain(L, h, ns, thermal, thin, seed, init, out, diag) &
      bind(C, name='full_sample_chain') result(code)
      integer(c_int), value :: L, ns, thermal, thin, init
      integer(c_int64_t), value :: seed
      real(c_double), intent(in) :: h(*)
      real(c_double), intent(out) :: out(4 + L*(L - 1)/2, ns), diag(4)
      type(model_t) :: model
      type(rng_state) :: rng
      integer :: sites(maxl), attempt, i, j, tmp, t, s
      integer(c_int32_t) :: mask
      integer(c_int64_t) :: proposals, accepts
      real(rk) :: minimum_condition
      logical :: ready
      code = 1
      proposals = 0
      accepts = 0
      minimum_condition = 1
      if (.not. initialize(model, L, h)) return
      call rng_seed(rng, seed, 0)
      ready = .false.
      do attempt = 0, 999
         mask = 0
         if (attempt == 0 .and. (init == 1 .or. init == 2)) then
            do i = 0, model%m - 1
               mask = ibset(mask, 2*i + init - 1)
            end do
         else
            do i = 1, L
               sites(i) = i - 1
            end do
            do i = L, 2, -1
               j = 1 + int(rng_uniform(rng)*i)
               tmp = sites(i)
               sites(i) = sites(j)
               sites(j) = tmp
            end do
            do i = 1, model%m
               mask = ibset(mask, sites(i))
            end do
         end if
         if (.not. set_state(model, mask)) return
         if (model%psi /= 0) then
            if (.not. safe_state(model)) return
            ready = .true.
            exit
         end if
      end do
      if (.not. ready) then
         call fail('no nonzero initial configuration')
         return
      end if
      do t = 1, thermal
         if (.not. sweep(model, rng, proposals, accepts)) return
      end do
      do s = 1, ns
         do t = 1, thin
            if (.not. sweep(model, rng, proposals, accepts)) return
         end do
         call observation(model, out(:, s))
         if (.not. safe_state(model)) return
         minimum_condition = min(minimum_condition, model%condition)
      end do
      diag = [real(proposals, rk), real(accepts, rk), minimum_condition, real(model%mask, rk)]
      code = 0
   end function
end module
