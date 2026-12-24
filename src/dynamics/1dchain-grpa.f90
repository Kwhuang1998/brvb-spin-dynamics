! Standalone single-process version of chain_mpi with the same loop estimators.
program chain_mc
   use common, only: fig, tag, open_data, output, opt, pi, table_path
   use solve, only: gevp
   use iso_fortran_env, only: int64
   use ieee_arithmetic
   use chain_geometry
   use chain_loop_core, only: lg_graph, chain_setup, chain_measure
   use lg_rng, only: rng_state, rng_seed, rng_uniform
   implicit none
   integer, parameter :: nphys = 256, d = 64
   integer :: twos, nq, j0, j1, n, m, k, step, i, j, unit, iq, nloops, thin, ns, warm, rank, seed, io
   integer(int64) :: proposed = 0, accepted = 0, compatible = 0
   integer, allocatable :: A(:), B(:), bi(:), bj(:), coords(:), left(:), right(:), &
                           spins(:), labels(:), positions(:), lengths(:), q(:), nd(:), reps(:, :)
   real(dp), allocatable :: kernel(:, :), h(:, :), sq(:), ss(:)
   real(dp) :: shell(0:128), zleft, zright, eg, c0, rw, sw, se, tau, es(d), ws(d), ro(d, d), rh(d, d), src(d), err
   real(dp) :: floorq(0:128), buf(15), ca(0:128), ostr(0:128), xx
   complex(dp), allocatable :: o(:, :, :), hm(:, :, :), oavg(:, :, :), havg(:, :, :)
   complex(dp) :: source(d), phase(d), gauge
   type(rng_state) :: rng
   character(:), allocatable :: path
   twos = opt(1, 2)
   j0 = opt(2, 128)
   j1 = opt(3, j0)
   ns = opt(4, 128)
   warm = opt(5, 256)
   seed = opt(6, 25619)
   thin = opt(7, 4)
   if (twos < 1 .or. twos > 4 .or. j0 < 0 .or. j1 > 128 .or. j1 < j0 .or. ns < 1 .or. thin < 1 .or. warm < 0) &
      error stop '1dchain-grpa 2S jmin jmax samples warmup seed thin'
   n = nphys*twos
   m = n/2
   nq = j1 - j0 + 1
   allocate (A(m), B(m), bi(twos*n), bj(twos*n), coords(n), left(m), right(m), spins(n), labels(n), positions(n), lengths(m))
   allocate(kernel(n,n),h(m,m),sq(nq),ss(nq),q(nq),nd(nq),reps(d,nq),o(d,d,nq),hm(d,d,nq),oavg(d,d,nq),havg(d,d,nq))
   path = table_path('inputs/'//trim(tag(twos))//'_h', .false.)
   call build_chain(nphys, twos, path, kernel, A, B, bi, bj, coords, shell)
   h = kernel(A, B)
   call open_data(io, fig(twos)//'/BRVB_sectors')
   do k = 0, 128
      read (io, *) buf
      if (nint(buf(1)) /= k) error stop 'incorrect order of cutoff table'
      floorq(k) = buf(9)
      ! Updated high-spin blocks only carry the final historical cutoff.
      if (.not. ieee_is_finite(floorq(k))) floorq(k) = buf(10)
      if (.not. ieee_is_finite(floorq(k)) .or. floorq(k) < 0) error stop 'missing noise floor'
   end do
   close (io)
   do k = 1, nq
      q(k) = j0 + k - 1
      call chain_reps(nphys, q(k), nd(k), reps(:, k))
      if (nd(k) /= d) error stop 'unexpected dimension'
   end do
   ! The archive supplies a noise floor, not a new-chain uncertainty estimate.
   call chain_setup(nphys, twos, kernel, A, B, coords, nq, q, nd, reps, d)
   call rng_seed(rng, int(seed, int64), 0)
   do i = 1, m
      left(i) = i
   end do
   right = left
   spins(A) = 1
   spins(B) = -1
   zleft = cover_z(left)
   zright = cover_z(right)
   do i = 1, warm
      call sweep()
   end do
   sw = 0
   se = 0
   ss = 0
   oavg = 0
   havg = 0
   ca = 0
   ostr = 0
   do k = 1, ns
      do step = 1, thin
         call sweep()
      end do
      call chain_measure(nphys, twos, kernel, A, B, coords, left, right, bi, bj, nq, q, nd, reps, d, o, hm, eg, sq, c0)
      rw = 1/(zleft*zright)
      sw = sw + rw
      se = se + rw*eg
      ss = ss + rw*sq
      oavg = oavg + rw*o
      havg = havg + rw*hm
      call realspace()
   end do
   oavg = oavg/sw
   se = se/sw
   havg = havg/sw - se*oavg
   ss = ss/sw
   call output(unit, trim(tag(twos))//'_mc', 'One pole: 2S, j, mode, omega/J, Wmp, total Smp, E0/(LJ), cutoff, samples')
   do iq = 1, nq
      call chain_source(nphys, q(iq), shell, d, reps(:, iq), source)
      phase = exp(cmplx(0._dp, .5_dp*(pi*q(iq)/128 - pi)*reps(:, iq), kind=dp))
      src = real(conjg(phase)*source, dp)
      do j = 1, d
         do i = 1, d
            gauge = conjg(phase(i))*phase(j)
            ro(i, j) = real(oavg(i, j, iq)*gauge, dp)
            rh(i, j) = real(havg(i, j, iq)*gauge, dp)
         end do
      end do
      ro = (ro + transpose(ro))/2
      rh = (rh + transpose(rh))/2
      err = abs(dot_product(src, matmul(ro, src)) - ss(iq))
      if (err > 1.e-7_dp*max(1._dp, ss(iq))) error stop 'source/static identity'
      call gevp(ro, rh, src, 1.e-3_dp, floorq(q(iq)), .true., rank, es, ws, tau)
      if (rank == 0) write (*, '(a,i0)') 'No resolved direction at j=', q(iq)
      do i = 1, rank
         write (unit, '(3i6,5es25.15,i14)') twos, q(iq), i, es(i), ws(i), ss(iq), se/nphys, tau, ns
      end do
   end do
   close (unit)
   call output(unit, trim(tag(twos))//'_mc_static', &
               'One distance: r, Cdot(r), staggered Cdot, Ostring_z (NaN at r=0 or half-odd S); pi for S=1, pi/2 for S=2')
   do i = 0, 128
      xx = ieee_value(0._dp, ieee_quiet_nan)
      if (i > 0 .and. mod(twos, 2) == 0) xx = ostr(i)/sw
      write (unit, '(i6,3es25.15)') i, ca(i)/sw, (-1)**i*ca(i)/sw, xx
   end do
   close (unit)
   print *, '2S, jmin,jmax, n, E/(LJ), acceptance: ', twos, j0, j1, ns, se/nphys, real(accepted, dp)/proposed
contains
   subroutine realspace()
      ! Sample a compatible Ising configuration. Loop flips are uniform.
      real(dp) sz(0:255), between
      integer a, r, b
      sz = .5_dp*sum(reshape(spins, [twos, nphys]), dim=1)
      do a = 0, 255
         between = 0
         do r = 0, 128
            b = mod(a + r, 256)
            ca(r) = ca(r) + rw*3*sz(a)*sz(b)/256
            if (r == 0 .or. mod(twos, 2) == 1) cycle
            ostr(r) = ostr(r) - rw*sz(a)*sz(b)*cos((2*pi/twos)*between)/256
            between = between + sz(b)
         end do
      end do
   end subroutine
   subroutine fail(msg)
      character(*) msg
      print *, msg
      error stop
   end subroutine
   subroutine sweep()
      integer :: which, attempt, aa, cc, bb, dd, loop_index
      real(dp) :: ratio, zold, znew
      do which = 1, 2
         do attempt = 1, m
            aa = 1 + int(rng_uniform(rng)*m)
            cc = 1 + int(rng_uniform(rng)*m)
            if (aa == cc) cycle
            proposed = proposed + 1_int64
            if (spins(A(aa)) /= spins(A(cc))) cycle
            compatible = compatible + 1_int64
            if (which == 1) then
               bb = left(aa)
               dd = left(cc)
               zold = zleft
            else
               bb = right(aa)
               dd = right(cc)
               zold = zright
            end if
            ratio = h(aa, dd)*h(cc, bb)/(h(aa, bb)*h(cc, dd))
            znew = zold + (1/h(aa, dd) + 1/h(cc, bb) - 1/h(aa, bb) - 1/h(cc, dd))/m
            if (znew <= 0 .or. .not. ieee_is_finite(znew)) call fail('invalid endpoint marginal proposal')
            ratio = ratio*znew/zold
            if (rng_uniform(rng) < min(1._dp, ratio)) then
               accepted = accepted + 1_int64
               if (which == 1) then
                  left(aa) = dd
                  left(cc) = bb
                  zleft = znew
               else
                  right(aa) = dd
                  right(cc) = bb
                  zright = znew
               end if
            end if
         end do
      end do
      zleft = cover_z(left)
      zright = cover_z(right)
      call lg_graph(n, A, B, left, right, labels, positions, lengths, nloops)
      do loop_index = 1, nloops
         if (rng_uniform(rng) < .5_dp) then
            where (labels == loop_index) spins = -spins
         end if
      end do
      do aa = 1, m
      if (spins(A(aa)) /= -spins(B(left(aa))) .or. spins(A(aa)) /= -spins(B(right(aa)))) call fail('lost shared spin compatibility')
      end do
   end subroutine
   real(dp) function cover_z(cover) result(z)
      integer, intent(in) :: cover(:)
      integer :: aa
      z = 0._dp
      do aa = 1, m
         z = z + 1/h(aa, cover(aa))
      end do
      z = z/m
   end function
end program
