! Exact singlet loop traces for a physical SU(2) spin-S chain.
! lg_graph/four-token reference algebra is copied unchanged from frozen square core.
! The physical Hamiltonian has Nphys NN edges, each J=1.
module chain_loop_core
   use chain_geometry, only: dp
   implicit none
   private
   public :: lg_graph, lg_four_nn, lg_contractions_reference, lg_contractions, chain_setup, chain_measure
   integer, save :: cached_twos = 0, cached_nphys = 0, cached_nq = 0, cached_d = 0
   integer, allocatable, save :: pair_distance(:, :), pair_origin(:, :), rep_lookup(:, :), q_saved(:)
   real(dp), allocatable, save :: inverse_h(:, :)
   complex(dp), allocatable, save :: phases(:, :)
contains
   subroutine lg_graph(n, A, B, left, right, labels, positions, lengths, nloops)
      integer, intent(in) :: n, A(n/2), B(n/2), left(n/2), right(n/2)
      integer, intent(out) :: labels(n), positions(n), lengths(n/2), nloops
      integer :: inverse(n/2), root, current, following, k, m, seen(n/2), lcheck(n/2), rcheck(n/2)
      m = n/2
      labels = 0
      positions = 0
      lengths = 0
      seen = 0
      lcheck = 0
      rcheck = 0
      do k = 1, m
         if (left(k) < 1 .or. left(k) > m .or. right(k) < 1 .or. right(k) > m) error stop 'bad loop partner'
         lcheck(left(k)) = lcheck(left(k)) + 1
         rcheck(right(k)) = rcheck(right(k)) + 1
         inverse(left(k)) = k
      end do
      if (any(lcheck /= 1) .or. any(rcheck /= 1)) error stop 'covering is not a permutation'
      nloops = 0
      do root = 1, m
         if (seen(root) /= 0) cycle
         nloops = nloops + 1
         current = root
         k = 0
         do
            if (seen(current) /= 0) exit
            seen(current) = nloops
            labels(A(current)) = nloops
            positions(A(current)) = k
            labels(B(right(current))) = nloops
            positions(B(right(current))) = k + 1
            k = k + 2
            following = inverse(right(current))
            current = following
         end do
         if (current /= root) error stop 'invalid overlap cycle'
         lengths(nloops) = k
      end do
      if (any(labels == 0) .or. sum(lengths) /= n) error stop 'incomplete loop graph'
   end subroutine

   pure real(dp) function lg_four_nn(u, v, a, b, labels, positions, in_a) result(value)
      ! sum_alpha <Sz_u Sa_alpha Sb_alpha Sz_v>/G0, u,v in B; a,b opposite sublattices.
      ! Closed-loop spin traces: all four tokens on one loop yield -3/16 except
      ! alternating z,alpha,z,alpha, which yields +1/16. On-site physical order is
      ! u(z),a(alpha),b(alpha),v(z); epsilon O_B^T epsilon^T reverses B-site tokens.
      integer, intent(in) :: u, v, a, b, labels(:), positions(:)
      logical, intent(in) :: in_a(:)
      integer :: lu, lv, la, lb, ku, kv, ka, kb, lo, hi
      logical :: inside_a, inside_b
      lu = labels(u)
      lv = labels(v)
      la = labels(a)
      lb = labels(b)
      value = 0._dp
      if (lu == lv .and. lu == la .and. lu == lb) then
         ku = 5*positions(u) + 4 ! insertion 1, B-site reversed order
         kv = 5*positions(v) + 1 ! insertion 4, B-site reversed order
         ka = 5*positions(a) + merge(2, 3, in_a(a))
         kb = 5*positions(b) + merge(3, 2, in_a(b))
         lo = min(ku, kv)
         hi = max(ku, kv)
         inside_a = ka > lo .and. ka < hi
         inside_b = kb > lo .and. kb < hi
         if (inside_a .neqv. inside_b) then
            value = 1._dp/16
         else
            value = -3._dp/16
         end if
      else if (lu == lv .and. la == lb) then
         value = -3._dp/16
      else if ((lu == la .and. lv == lb) .or. (lu == lb .and. lv == la)) then
         value = -1._dp/16
      end if
   end function

   subroutine lg_contractions_reference(n, labels, positions, B, bi, bj, ospin, hspin, eground)
      integer, intent(in) :: n, labels(n), positions(n), B(n/2), bi(:), bj(:)
      real(dp), intent(out) :: ospin(n/2, n/2), hspin(n/2, n/2), eground
      logical :: in_a(n)
      integer :: u, v, k
      if (size(bi) /= size(bj)) error stop 'inconsistent bond arrays'
      in_a = .true.
      in_a(B) = .false.
      eground = 0._dp
      do k = 1, size(bi)
         if (in_a(bi(k)) .eqv. in_a(bj(k))) error stop 'loop core requires AB Hamiltonian bonds'
         if (labels(bi(k)) == labels(bj(k))) eground = eground - .75_dp
      end do
      do v = 1, n/2
         do u = 1, n/2
            ospin(u, v) = 0._dp
            if (labels(B(u)) == labels(B(v))) ospin(u, v) = .25_dp
            hspin(u, v) = 0._dp
            do k = 1, size(bi)
               hspin(u, v) = hspin(u, v) + lg_four_nn(B(u), B(v), bi(k), bj(k), labels, positions, in_a)
            end do
         end do
      end do
   end subroutine

   subroutine lg_contractions(n, labels, positions, B, bi, bj, ospin, hspin, eground)
      ! Exact reformulation of every four-token trace; reference above is retained
      ! for independent comparisons. Diagonal B token order is kept explicitly.
      integer, intent(in) :: n, labels(n), positions(n), B(n/2), bi(:), bj(:)
      real(dp), intent(out) :: ospin(n/2, n/2), hspin(n/2, n/2), eground
      integer :: m, nloops, same_total, k, la, lb, L, len, i, j, u, v, pu, pv, lo, hi, cut, p, q
      integer :: cross(n/2, n/2), first(n/2), nextedge(size(bi)), members(n/2, n/2), counts(n/2)
      integer :: prefix(0:n, 0:n), degree(0:n - 1), dprefix(0:n), lengths(n/2)
      logical :: in_a(n)
      m = n/2
      nloops = maxval(labels)
      cross = 0
      first = 0
      nextedge = 0
      counts = 0
      lengths = 0
      same_total = 0
      if (size(bi) /= size(bj)) error stop 'inconsistent complete virtual bond arrays'
      in_a = .true.
      in_a(B) = .false.
      do i = 1, n
         lengths(labels(i)) = max(lengths(labels(i)), positions(i) + 1)
      end do
      do u = 1, m
         L = labels(B(u))
         counts(L) = counts(L) + 1
         members(counts(L), L) = u
      end do
      do k = 1, size(bi)
         if (in_a(bi(k)) .eqv. in_a(bj(k))) error stop 'physical NN Hamiltonian must connect AB virtual legs'
         la = labels(bi(k))
         lb = labels(bj(k))
         if (la == lb) then
            same_total = same_total + 1
            nextedge(k) = first(la)
            first(la) = k
         else
            cross(la, lb) = cross(la, lb) + 1
            cross(lb, la) = cross(lb, la) + 1
         end if
      end do
      eground = -.75_dp*same_total
      ospin = 0._dp
      do v = 1, m
         do u = 1, m
            hspin(u, v) = -real(cross(labels(B(u)), labels(B(v))), dp)/16
         end do
      end do
      do L = 1, nloops
         len = lengths(L)
         prefix(0:len, 0:len) = 0
         degree(0:len - 1) = 0
         k = first(L)
         do while (k /= 0)
            p = positions(bi(k))
            q = positions(bj(k))
            prefix(p + 1, q + 1) = prefix(p + 1, q + 1) + 1
            prefix(q + 1, p + 1) = prefix(q + 1, p + 1) + 1
            degree(p) = degree(p) + 1
            degree(q) = degree(q) + 1
            k = nextedge(k)
         end do
         do j = 1, len
            do i = 1, len
               prefix(i, j) = prefix(i, j) + prefix(i - 1, j) + prefix(i, j - 1) - prefix(i - 1, j - 1)
            end do
         end do
         dprefix(0) = 0
         do i = 0, len - 1
            dprefix(i + 1) = dprefix(i) + degree(i)
         end do
         do j = 1, counts(L)
            v = members(j, L)
            pv = positions(B(v))
            do i = 1, counts(L)
               u = members(i, L)
               pu = positions(B(u))
               ospin(u, v) = .25_dp
               if (pu == pv) then
                  cut = degree(pu)
               else
                  if (pu > pv) then
                     lo = pv
                     hi = pu
                  else
                     lo = pu + 1
                     hi = pv - 1
                  end if
                  if (lo > hi) then
                     cut = 0
                  else
           cut = dprefix(hi + 1) - dprefix(lo) - (prefix(hi + 1, hi + 1) - prefix(lo, hi + 1) - prefix(hi + 1, lo) + prefix(lo, lo))
                  end if
               end if
               hspin(u, v) = -3._dp*same_total/16 + real(cut, dp)/4
            end do
         end do
      end do
   end subroutine

   subroutine chain_setup(nphys, twos, kernel, A, B, coords, nq, qix, ndims, reps, dmax)
      integer,intent(in)::nphys,twos,nq,dmax,A(twos*nphys/2),B(twos*nphys/2),coords(twos*nphys),qix(nq),ndims(nq),reps(dmax,nq)
      real(dp), intent(in) :: kernel(twos*nphys, twos*nphys)
      integer :: u, v, r, ri, q, k, x
      real(dp) :: qi, pi
      if (allocated(pair_distance)) deallocate (pair_distance, pair_origin, rep_lookup, q_saved, inverse_h, phases)
allocate (pair_distance(twos*nphys/2, twos*nphys/2), pair_origin(twos*nphys/2, twos*nphys/2), inverse_h(twos*nphys/2, twos*nphys/2))
      allocate (rep_lookup(0:nphys - 1, nq), q_saved(nq), phases(0:nphys - 1, nq))
      pi = acos(-1._dp)
      rep_lookup = 0
      do q = 1, nq
         qi = 2*pi*qix(q)/nphys + pi
         do x = 0, nphys - 1
            if (qix(q) == 0) then
               phases(x, q) = cmplx(real(1 - 2*mod(x, 2), dp), 0._dp, dp)
            else if (qix(q) == twos*nphys/2) then
               phases(x, q) = cmplx(1._dp, 0._dp, dp)
            else
               phases(x, q) = exp(cmplx(0._dp, qi*x, dp))
            end if
         end do
         do k = 1, ndims(q)
            rep_lookup(reps(k, q), q) = k
         end do
      end do
      do v = 1, twos*nphys/2
         do u = 1, twos*nphys/2
            if (kernel(A(u), B(v)) <= 0._dp) error stop 'strict positive virtual AB mother required'
            r = modulo(coords(A(u)) - coords(B(v)), nphys)
            ri = nphys - r
            pair_distance(u, v) = min(r, ri)
            if (r <= ri) then
               pair_origin(u, v) = coords(B(v))
            else
               pair_origin(u, v) = coords(A(u))
            end if
            inverse_h(u, v) = 1/kernel(A(u), B(v))
            ! A self-inverse AB displacement contributes both flavour-endpoint terms.
            if (r == ri) inverse_h(u, v) = 2*inverse_h(u, v)
         end do
      end do
      cached_twos = twos
      cached_nphys = nphys
      cached_nq = nq
      cached_d = dmax
      q_saved = qix
   end subroutine

 subroutine chain_measure(nphys, twos, kernel, A, B, coords, left, right, bi, bj, nq, qix, ndims, reps, dmax, O, H, Eground, Sq, C0)
    integer,intent(in)::nphys,twos,nq,dmax,A(twos*nphys/2),B(twos*nphys/2),coords(twos*nphys),left(twos*nphys/2),right(twos*nphys/2)
      integer, intent(in) :: bi(:), bj(:), qix(nq), ndims(nq), reps(dmax, nq)
      real(dp), intent(in) :: kernel(twos*nphys, twos*nphys)
      complex(dp), intent(out) :: O(dmax, dmax, nq), H(dmax, dmax, nq)
      real(dp), intent(out) :: Eground, Sq(nq), C0
      integer :: n, m, nloops, u, v, q, ii, jj, lb, rb, delta, site, leg1, leg2
      integer :: labels(twos*nphys), positions(twos*nphys), lengths(twos*nphys/2), lindex(twos*nphys/2), rindex(twos*nphys/2)
      integer :: lorigin(twos*nphys/2), rorigin(twos*nphys/2), ldist(twos*nphys/2), rdist(twos*nphys/2)
      real(dp)::ospin(twos*nphys/2,twos*nphys/2),hspin(twos*nphys/2,twos*nphys/2),lfac(twos*nphys/2),rfac(twos*nphys/2),wo,wh,factor
      complex(dp) :: phase, amplitudes(twos*nphys/2)
      logical :: must_setup
      n = twos*nphys
      m = twos*nphys/2
      O = cmplx(0._dp, 0._dp, dp)
      H = O
      must_setup = cached_twos /= twos .or. cached_nphys /= nphys .or. cached_nq /= nq .or. cached_d /= dmax
      if (.not. must_setup) must_setup = any(q_saved /= qix)
      if (must_setup) call chain_setup(nphys, twos, kernel, A, B, coords, nq, qix, ndims, reps, dmax)
      call lg_graph(n, A, B, left, right, labels, positions, lengths, nloops)
      call lg_contractions(n, labels, positions, B, bi, bj, ospin, hspin, Eground)
      do u = 1, m
         ldist(u) = pair_distance(u, left(u))
         rdist(u) = pair_distance(u, right(u))
         lorigin(u) = pair_origin(u, left(u))
         rorigin(u) = pair_origin(u, right(u))
         lfac(u) = inverse_h(u, left(u))
         rfac(u) = inverse_h(u, right(u))
      end do
      do q = 1, nq
         do u = 1, m
            lindex(u) = rep_lookup(ldist(u), q)
            rindex(u) = rep_lookup(rdist(u), q)
         end do
         do v = 1, m
            rb = right(v)
            jj = rindex(v)
            if (jj == 0) cycle
            do u = 1, m
               lb = left(u)
               ii = lindex(u)
               if (ii == 0) cycle
               if (ospin(lb, rb) == 0._dp .and. hspin(lb, rb) == 0._dp) cycle
               factor = 2*lfac(u)*rfac(v)/nphys
               wo = factor*ospin(lb, rb)
               wh = factor*hspin(lb, rb)
               delta = modulo(rorigin(v) - lorigin(u), nphys)
               phase = phases(delta, q)
               O(ii, jj, q) = O(ii, jj, q) + wo*phase
               H(ii, jj, q) = H(ii, jj, q) + wh*phase
            end do
         end do
         amplitudes = cmplx(0._dp, 0._dp, dp)
         do site = 1, n
            ! phases includes q+pi, exactly (-1)^physical_x * exp(iq physical_x).
            amplitudes(labels(site)) = amplitudes(labels(site)) + phases(coords(site), q)
         end do
         Sq(q) = sum(abs(amplitudes(:nloops))**2)/(2*nphys)
      end do
      C0 = .75_dp*twos
      do site = 0, nphys - 1
         do leg1 = 1, twos
            do leg2 = leg1 + 1, twos
               if (labels(twos*site + leg1) == labels(twos*site + leg2)) C0 = C0 + 1.5_dp/nphys
            end do
         end do
      end do
   end subroutine
end module
