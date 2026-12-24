! Marked-triplet loop contractions, using normalized t0=(up down+down up)/sqrt(2).
! SU(2) makes the matrices identical to normalized t+ insertions. Wplus=2 Wzz.
! A fixed full-lattice momentum is enforced, not merely a magnetic-cell momentum.
module rvb_triplet
   use rvb_precision
   use rvb_lattice
   use rvb_sampler
   use rvb_linalg
   implicit none
   private
   public :: triplet_basis_t, triplet_work_t, build_triplet_basis, measure_triplet
   type :: triplet_basis_t
      integer :: d = 0, qx = 0, qy = 0
      integer, allocatable :: rep(:), disp_basis(:), edge_id(:, :)
      complex(dp), allocatable :: disp_factor(:), phase_site(:), source(:), edge_coef(:, :)
   end type
   type :: triplet_work_t
      complex(dp), allocatable :: fl(:, :), fr(:, :), left(:, :), right(:, :), cl(:), cr(:)
      complex(dp), allocatable :: l1(:), l2(:), r1(:), r2(:), lsum(:)
      integer, allocatable :: idl(:), idr(:)
   contains
      procedure :: init => work_init
   end type
contains
   subroutine build_triplet_basis(g, qx, qy, b)
      type(lattice_t), intent(in) :: g
      integer, intent(in) :: qx, qy
      type(triplet_basis_t), intent(out) :: b
      integer :: k, inv, d, i, a, j, disp
      integer :: representatives(g%ndisp)
      complex(dp) :: phase, ss(g%ndisp)
      b%qx = modulo(qx, g%nx)
      b%qy = modulo(qy, g%ny)
      allocate (b%disp_basis(g%ndisp), b%disp_factor(g%ndisp), b%phase_site(g%n))
      allocate (b%edge_id(g%na, g%na), b%edge_coef(g%na, g%na))
      b%disp_basis = 0
      b%disp_factor = czero
      d = 0
      do i = 1, g%n
         b%phase_site(i) = exp(zi*2*pi*(real(b%qx*g%x(i), dp)/g%nx + real(b%qy*g%y(i), dp)/g%ny))
      end do
      do k = 1, g%ndisp
         inv = g%inverse_disp(k)
         if (k > inv) cycle
         phase = exp(zi*2*pi*(real(b%qx*g%dx(k), dp)/g%nx + real(b%qy*g%dy(k), dp)/g%ny))
         if (k == inv) then
            if (real(phase, dp) > 0) cycle ! self-inverse displacement: q-parity forbids this basis vector
            d = d + 1
            representatives(d) = k
            b%disp_basis(k) = d
            b%disp_factor(k) = cone
            ss(d) = .5_dp*(1 - phase)
         else
            d = d + 1
            representatives(d) = k
            b%disp_basis(k) = d
            b%disp_basis(inv) = d
            b%disp_factor(k) = cone
            b%disp_factor(inv) = -conjg(phase)
            ss(d) = .5_dp*(1 - phase)
         end if
      end do
      b%d = d
      allocate (b%rep(d), b%source(d))
      b%rep = representatives(:d)
      b%source = ss(:d)
      do j = 1, g%na
         do a = 1, g%na
            disp = g%pdisp(a, j)
            b%edge_id(a, j) = b%disp_basis(disp)
            b%edge_coef(a, j) = b%phase_site(g%asite(a))*b%disp_factor(disp)/sqrt(real(g%n, dp))
         end do
      end do
   end subroutine
   subroutine work_init(w, g, b)
      class(triplet_work_t), intent(inout) :: w
      type(lattice_t), intent(in) :: g
      type(triplet_basis_t), intent(in) :: b
      integer :: d, cap
      d = b%d
      cap = 2*g%nhbond
      if (allocated(w%fl)) then
         deallocate (w%fl, w%fr, w%left, w%right, w%cl, w%cr, w%l1, w%l2, w%r1, w%r2, w%lsum, w%idl, w%idr)
      end if
      allocate (w%fl(d, g%na), w%fr(d, g%na), w%left(d, cap), w%right(d, cap))
      allocate (w%cl(g%na), w%cr(g%na), w%idl(g%na), w%idr(g%na))
      allocate (w%l1(d), w%l2(d), w%r1(d), w%r2(d), w%lsum(g%na))
   end subroutine
   subroutine measure_triplet(s, g, b, w, j1, j2, eref, overlap, kcenter, e0, szz, h_bond_samples)
      type(sampler_t), intent(inout) :: s
      type(lattice_t), intent(in) :: g
      type(triplet_basis_t), intent(in) :: b
      type(triplet_work_t), intent(inout) :: w
      real(dp), intent(in) :: j1, j2, eref
      complex(dp), intent(out), contiguous :: overlap(:, :), kcenter(:, :)
      real(dp), intent(out) :: e0, szz
      integer, intent(in), optional :: h_bond_samples
      integer :: a, i, j, ell, k, m, nb, bond, a1, a2, lx, ly, mode, ncol, nsample
      real(dp) :: jc, eps, factor, scale
      call s%label(g)
      e0 = s%energy(g, j1, j2)
      w%fl = czero
      w%fr = czero
      w%lsum = czero
      do a = 1, g%na
         ell = s%la(a)
         w%idl(a) = b%edge_id(a, s%bra(a))
         w%idr(a) = b%edge_id(a, s%ket(a))
         w%cl(a) = b%edge_coef(a, s%bra(a))
         w%cr(a) = b%edge_coef(a, s%ket(a))
         k = w%idl(a)
         if (k > 0) w%fl(k, ell) = w%fl(k, ell) + w%cl(a)
         k = w%idr(a)
         if (k > 0) w%fr(k, ell) = w%fr(k, ell) + w%cr(a)
      end do
      do i = 1, g%n
         ell = s%ls(i)
         w%lsum(ell) = w%lsum(ell) + g%eta(i)*b%phase_site(i)
      end do
      szz = .25_dp*sum(abs(w%lsum(:s%nloop))**2)/g%n
      if (b%d == 0) return
      call matrix_cross(w%fl, w%fr, s%nloop, overlap, .false.)
      kcenter = (e0 - eref)*overlap
      ncol = 0
      nb = g%nhbond
      scale = 1.0_dp
      nsample = 0
      if (present(h_bond_samples)) nsample = h_bond_samples
      call require(nsample >= 0 .and. nsample <= g%nhbond, 'h_bond_samples range')
      if (nsample > 0) then
         nb = nsample
         scale = real(g%nhbond, dp)/nb
      end if
      do m = 1, nb
         bond = m
         if (nsample > 0) bond = s%rng%integer(g%nhbond)
         jc = j1*scale
         if (g%bkind(bond) == 2) jc = j2*scale
         if (jc == 0) cycle
         i = g%bi(bond)
         j = g%bj(bond)
         eps = real(g%eta(i)*g%eta(j), dp)
         if (eps < 0) then
            mode = 1 ! A-B: project i,j into a singlet; involved triplet goes to the residual bond.
            if (g%eta(i) == 1) then
               a1 = g%ia(i)
               a2 = s%iket(g%ib(j))
            else
               a1 = g%ia(j)
               a2 = s%iket(g%ib(i))
            end if
         else if (g%eta(i) == 1) then
            mode = 2 ! A-A physical permutation: exchange the two marked-A labels as well.
            a1 = g%ia(i)
            a2 = g%ia(j)
         else
            mode = 3 ! B-B physical permutation: marked-A labels remain unchanged.
            a1 = s%iket(g%ib(i))
            a2 = s%iket(g%ib(j))
         end if
         lx = s%la(a1)
         ly = s%la(a2)
         if (a1 == a2) then
            ! Existing A-B bond: H acts with -3/4 on a singlet and +1/4 on its triplet.
            call require(mode == 1, 'unexpected same-A interaction')
            k = w%idr(a1)
            if (k == 0) cycle
            ncol = ncol + 1
            w%left(:, ncol) = w%fl(:, lx)
            w%right(:, ncol) = czero
            w%right(k, ncol) = jc*w%cr(a1)
         else if (lx /= ly) then
            ! Reconnection merges two loops; overlap ratio is 1/2.
            factor = .25_dp*eps*jc
            ncol = ncol + 1
            w%left(:, ncol) = w%fl(:, lx)
            w%right(:, ncol) = factor*w%fr(:, ly)
            ncol = ncol + 1
            w%left(:, ncol) = w%fl(:, ly)
            w%right(:, ncol) = factor*w%fr(:, lx)
         else
            ! Reconnection splits one loop; overlap ratio is 2. Traverse one new component.
            w%l1 = czero
            w%r1 = czero
            a = a1
            do
               k = w%idl(a)
               if (k > 0) w%l1(k) = w%l1(k) + w%cl(a)
               k = w%idr(a)
               if (k > 0) w%r1(k) = w%r1(k) + w%cr(a)
               if (a == a1) then
                  a = s%perm(a2)
               else
                  a = s%perm(a)
               end if
               if (a == a1) exit
            end do
            if (mode == 1 .or. mode == 2) then
               k = w%idr(a1)
               if (k > 0) w%r1(k) = w%r1(k) - w%cr(a1)
            end if
            if (mode == 2) then
               k = w%idr(a2)
               if (k > 0) w%r1(k) = w%r1(k) + w%cr(a2)
            end if
            w%l2 = w%fl(:, lx) - w%l1
            w%r2 = w%fr(:, lx) - w%r1
            factor = -eps*jc
            ncol = ncol + 1
            w%left(:, ncol) = w%l1
            w%right(:, ncol) = factor*w%r2
            ncol = ncol + 1
            w%left(:, ncol) = w%l2
            w%right(:, ncol) = factor*w%r1
         end if
      end do
      call matrix_cross(w%left, w%right, ncol, kcenter, .true.)
   end subroutine
end module
