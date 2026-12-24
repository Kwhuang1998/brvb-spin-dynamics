! Reconstruct all released chain spectra from the sampled matrix pairs.
! No sampler is executed. The stored absolute tau already includes noise.
program reconstruct
   use common
   use solve, only: gevp
   implicit none
   integer, parameter :: d = 64
   integer :: s, j, i, r, rank, jread, u, p, f, ios, nmodes
   real(dp) :: overlap(d, d), centered(d, d), source(d), omega(d), weight(d)
   real(dp) :: tau, saved_cut, ref(8), err_e, err_w, err_norm, src_norm
   do s = 1, 4
      call open_data(u, fig(s)//'/BRVB_matrices')
      call open_data(p, fig(s)//'/BRVB_poles')
      call output(f, fig(s)//'_reconstructed', 'j, q/pi, mode, omega/J, Wmp, tau, rank')
      nmodes = 0
      err_e = 0
      err_w = 0
      err_norm = 0
      do j = 0, 128
         read (u, *) jread, saved_cut, source, (overlap(1:i, i), i=1, d), (centered(1:i, i), i=1, d)
         if (jread /= j) error stop 'matrix momentum out of order'
         do i = 2, d
            overlap(i, 1:i - 1) = overlap(1:i - 1, i)
            centered(i, 1:i - 1) = centered(1:i - 1, i)
         end do
         call gevp(overlap, centered, source, 0._dp, saved_cut, .true., rank, omega, weight, tau)
         if (abs(tau - saved_cut) > 1.e-10_dp) error stop 'cutoff drift'
         src_norm = dot_product(source, matmul(overlap, source))
         err_norm = max(err_norm, abs(sum(weight(:rank)) - src_norm))
         do r = 1, rank
            read (p, *) ref
            if (nint(ref(1)) /= j .or. nint(ref(3)) /= r) error stop 'retained mode mismatch'
            if (.not. all(ieee_is_finite(ref(4:5)))) error stop 'invalid reference pole'
            err_e = max(err_e, abs(omega(r) - ref(4)))
            err_w = max(err_w, abs(weight(r) - ref(5)))
            write (f, '(i5,es24.15,i5,3es24.15,i5)') j, j/128._dp, r, omega(r), weight(r), tau, rank
         end do
         nmodes = nmodes + rank
      end do
      read (p, *, iostat=ios) ref
      if (.not. is_iostat_end(ios)) error stop 'trailing reference modes'
      read (u, *, iostat=ios) jread
      if (.not. is_iostat_end(ios)) error stop 'trailing matrix data'
      close (f)
      close (p)
      close (u)
      print '(a,i6)', fig(s)//' sectors=129, retained modes=', nmodes
      call check(fig(s)//' reconstructed energies', err_e, 1.e-7_dp)
      call check(fig(s)//' reconstructed weights', err_w, 1.e-7_dp)
      call check(fig(s)//' source sum rule', err_norm, 1.e-8_dp)
   end do
end program
