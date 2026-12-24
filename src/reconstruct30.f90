! Full spin-configuration enumeration is expensive. This path starts from
! the archived exact O and centered H matrices and exercises the same solver.
program reconstruct30
   use common
   use solve, only: solve4
   implicit none
   integer, parameter :: dim = 184
   integer :: j, r, i, n, k, f, u, rank
   real(dp) :: o(dim, dim), h(dim, dim), e(dim - 1), w(dim - 1)
   character(2) :: momentum
   call output(u, 'F09_matrix_poles', 'n, R, mode, omega/J, Wzz, fraction of Szz')
   do j = 3, 15, 2
      write (momentum, '(i0)') j
      call open_data(f, 'F09/matrix_'//trim(momentum))
      do i = 1, dim
         read (f, *) o(i, :), h(i, :)
      end do
      close (f)
      call check('F09 Hermiticity', maxval(abs(h - transpose(h))), 1.e-10_dp)
      if (o(1, 1) <= 0) error stop 'invalid longitudinal norm'
      do r = 0, 8
         if (r == 1 .or. r == 2) cycle
         n = 15 + r*(r - 1)*(r - 2)/2
         call solve4(o, h, n, e, w, rank)
         call check('F09 source sum', abs(sum(w(:rank)) - o(1, 1)), 1.e-7_dp)
         do k = 1, rank
            write (u, '(3i6,3es25.16)') j, r, k, e(k), w(k), w(k)/o(1, 1)
         end do
      end do
   end do
   close (u)
end program
