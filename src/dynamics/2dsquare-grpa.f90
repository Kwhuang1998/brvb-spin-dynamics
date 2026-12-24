program square_mc
   use common, only: output, opt, open_data
   use rvb_precision
   use square_solver, only: diag_complex, solve_q
   use rvb_lattice
   use rvb_sampler
   use rvb_triplet
   implicit none
   type(lattice_t) g
   type(sampler_t) s
   type(triplet_basis_t) b
   type(triplet_work_t) work
   integer ix, iy, nc, ns, nw, i, j, c, idx, dx, dy, d, u, t, f, seed, rank, ia, ib, r1, r2
   real(dp), allocatable :: amp(:), energy(:), eig(:), errors(:), omega(:), weight(:), sectors(:)
   real(dp) :: e0, sz, eref, en, sumz, val, ca(0:23, 0:23)
   complex(dp), allocatable :: o(:, :), h(:, :), oo(:, :, :), kk(:, :), x(:, :), src(:)
   ix = opt(1, 12)
   iy = opt(2, 0)
   ns = opt(3, 256)
   nc = opt(4, 8)
   nw = opt(5, 256)
   seed = opt(6, 100022)
   if(min(ix,iy)<0.or.max(ix,iy)>23.or.ns<1.or.nc<2.or.nw<0)error stop '2dsquare-grpa nx ny samples_per_chain chains warmup seed'
   call build_lattice(g, 24, 24, 2)
   call open_data(f, 'inputs/square_h')
   allocate (amp(g%nclass))
   do i = 1, g%nclass
      read (f, *) idx, dx, dy, amp(i)
      if (idx /= i .or. dx /= g%cx(i) .or. dy /= g%cy(i)) error stop 'h order'
   end do
   close (f)
   call require(amp(1)==1.and.all(amp>0).and.all(ieee_is_finite(amp)),'invalid square amplitudes')
   call build_triplet_basis(g, ix, iy, b)
   call work%init(g, b)
   d = b%d
   allocate (o(d, d), h(d, d), oo(d, d, nc), kk(d, d), x(d, d), energy(nc), eig(d), errors(d), sectors(nc), src(d))
   oo = 0
   kk = 0
   energy = 0
   sumz = 0
   ca = 0
   eref = -.67_dp*g%n
   do c = 1, nc
      call s%init(g, amp, int(seed, i8) + 100003_i8*c, c)
      call s%sweep(g, nw)
      do t = 1, ns
         call s%sweep(g, 2)
         call measure_triplet(s, g, b, work, 1._dp, 0._dp, eref, o, h, e0, sz)
         oo(:, :, c) = oo(:, :, c) + o
         kk = kk + h
         energy(c) = energy(c) + e0
         sumz = sumz + sz
         ! Translate both endpoints over the torus, same-loop estimator.
         do ia = 1, g%n
            do ib = 1, g%n
               if (s%ls(ia) /= s%ls(ib)) cycle
               r1 = modulo(g%x(ia) - g%x(ib), 24)
               r2 = modulo(g%y(ia) - g%y(ib), 24)
               ca(r1, r2) = ca(r1, r2) + .75_dp*g%eta(ia)*g%eta(ib)
            end do
         end do
      end do
   end do
   oo = oo/ns
   en = sum(energy)/nc/ns
   sumz = sumz/nc/ns
   o = sum(oo, dim=3)/nc
   o = (o + conjg(transpose(o)))/2
   kk = kk/nc/ns + (eref - en)*o
   kk = (kk + conjg(transpose(kk)))/2
   src = matmul(o, b%source)
   if (abs(dot_product(b%source, src) - sumz) > 1.e-7_dp*max(1._dp, sumz)) error stop 'source/static identity'
   x = o
   call diag_complex(x, eig)
   allocate (omega(d), weight(d))
   do i = 1, d
      do c = 1, nc
         sectors(c) = real(dot_product(x(:, i), matmul(oo(:, :, c), x(:, i))), dp)
      end do
      errors(i) = sqrt(sum((sectors - eig(i))**2)/(nc*(nc - 1._dp)))
   end do
   call solve_q(o, kk, b%source, eig, x, errors, rank, omega, weight)
   print *, 'nx, ny, samples, e0/site, Szz, retained ', ix, iy, ns*int(nc, i8), en/g%n, sumz, rank
   call output(u, 'square_modes', &
               'One mode at a single q: nx, ny, mode, omega/J, Wzz, Szz, E0/(NJ), rank. Raw roots without display mask.')
   if (rank > 0) then
      do i = 1, rank
         write (u, '(3i6,4es25.15,i6)') ix, iy, i, omega(i), weight(i), sumz, en/g%n, rank
      end do
   else
      print *, 'No significant direction. Increase samples / chains.'
   end if
   close (u)
   call output(u, 'square_static', 'One lattice displacement: dx,dy,Cdot; last col is Sdot(q)/N for q=(dx,dy)*pi/12')
   ca = ca/g%n/ns/nc
   do i = 0, 23
      do j = 0, 23
         val = 0
         do ia = 0, 23
            do ib = 0, 23
               val = val + ca(ia, ib)*cos(pi*(i*ia + j*ib)/12)
            end do
         end do
         write (u, '(2i5,2es25.15)') i, j, ca(i, j), val/g%n
      end do
   end do
   close (u)
end program
