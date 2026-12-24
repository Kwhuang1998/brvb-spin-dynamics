module rvb_lattice
   use rvb_precision
   implicit none
   private
   public :: lattice_t, build_lattice, initialize_h, write_h, read_h, expand_h
   type :: lattice_t
      integer :: nx = 0, ny = 0, n = 0, na = 0, nclass = 0, ndisp = 0, nhbond = 0, symmetry = 2
      integer, allocatable :: x(:), y(:), eta(:), asite(:), bsite(:), ia(:), ib(:)
      integer, allocatable :: dx(:), dy(:), inverse_disp(:), cx(:), cy(:)
      integer, allocatable :: disp_grid(:, :), class_grid(:, :), pclass(:, :), pdisp(:, :), near_a(:, :)
      integer, allocatable :: bi(:), bj(:), bkind(:)
   end type
contains
   integer function site(g, x, y) result(s)
      type(lattice_t), intent(in) :: g
      integer, intent(in) :: x, y
      s = 1 + modulo(x, g%nx) + g%nx*modulo(y, g%ny)
   end function
   subroutine build_lattice(g, nx, ny, symmetry)
      type(lattice_t), intent(out) :: g
      integer, intent(in) :: nx, ny, symmetry
      integer :: i, j, a, b, x, y, dx, dy, rx, ry, c, nc, t, code, invcode, bond, k
      integer, allocatable :: codes(:), keys(:), tmpx(:), tmpy(:)
      integer, parameter :: ox(8) = [2, -2, 0, 0, 1, 1, -1, -1], oy(8) = [0, 0, 2, -2, 1, -1, 1, -1]
      call require(nx >= 2 .and. ny >= 2 .and. mod(nx, 2) == 0 .and. mod(ny, 2) == 0, 'even nx,ny >= 2 required')
      call require(symmetry == 1 .or. symmetry == 2, 'symmetry=1 (inversion) or 2 (D4)')
      call require(symmetry /= 2 .or. nx == ny, 'D4 requires nx=ny')
      g%nx = nx
      g%ny = ny
      g%n = nx*ny
      g%na = g%n/2
      g%ndisp = g%na
      g%nhbond = 4*g%n
      g%symmetry = symmetry
      allocate (g%x(g%n), g%y(g%n), g%eta(g%n), g%ia(g%n), g%ib(g%n), g%asite(g%na), g%bsite(g%na))
      allocate (g%dx(g%na), g%dy(g%na), g%inverse_disp(g%na))
      allocate (g%disp_grid(0:nx - 1, 0:ny - 1), g%class_grid(0:nx - 1, 0:ny - 1))
      allocate (g%pclass(g%na, g%na), g%pdisp(g%na, g%na), g%near_a(8, g%na))
      allocate (g%bi(g%nhbond), g%bj(g%nhbond), g%bkind(g%nhbond))
      g%ia = 0
      g%ib = 0
      a = 0
      b = 0
      do y = 0, ny - 1
         do x = 0, nx - 1
            i = site(g, x, y)
            g%x(i) = x
            g%y(i) = y
            if (mod(x + y, 2) == 0) then
               a = a + 1
               g%asite(a) = i
               g%ia(i) = a
               g%eta(i) = 1
            else
               b = b + 1
               g%bsite(b) = i
               g%ib(i) = b
               g%eta(i) = -1
            end if
         end do
      end do
      g%disp_grid = 0
      g%class_grid = 0
      k = 0
      allocate (codes(g%na), keys(g%na), tmpx(g%na), tmpy(g%na))
      nc = 0
      do dy = 0, ny - 1
         do dx = 0, nx - 1
            if (mod(dx + dy, 2) == 0) cycle
            k = k + 1
            g%dx(k) = dx
            g%dy(k) = dy
            g%disp_grid(dx, dy) = k
            if (symmetry == 2) then
               rx = max(min(dx, nx - dx), min(dy, ny - dy))
               ry = min(min(dx, nx - dx), min(dy, ny - dy))
            else
               code = dx + nx*dy
               invcode = modulo(-dx, nx) + nx*modulo(-dy, ny)
               if (code <= invcode) then
                  rx = dx
                  ry = dy
               else
                  rx = modulo(-dx, nx)
                  ry = modulo(-dy, ny)
               end if
            end if
            code = rx + nx*ry
            c = 0
            do i = 1, nc
               if (codes(i) == code) c = i
            end do
            if (c == 0) then
               nc = nc + 1
               codes(nc) = code
               tmpx(nc) = rx
               tmpy(nc) = ry
               keys(nc) = (min(rx, nx - rx)**2 + min(ry, ny - ry)**2)*(g%n + 1) + code + 1
               if (rx == 1 .and. ry == 0) keys(nc) = 0
            end if
         end do
      end do
      do i = 1, nc - 1
         do j = i + 1, nc
            if (keys(j) >= keys(i)) cycle
            t = keys(i)
            keys(i) = keys(j)
            keys(j) = t
            t = codes(i)
            codes(i) = codes(j)
            codes(j) = t
            t = tmpx(i)
            tmpx(i) = tmpx(j)
            tmpx(j) = t
            t = tmpy(i)
            tmpy(i) = tmpy(j)
            tmpy(j) = t
         end do
      end do
      g%nclass = nc
      allocate (g%cx(nc), g%cy(nc))
      g%cx = tmpx(:nc)
      g%cy = tmpy(:nc)
      do k = 1, g%ndisp
         dx = g%dx(k)
         dy = g%dy(k)
         g%inverse_disp(k) = g%disp_grid(modulo(-dx, nx), modulo(-dy, ny))
         if (symmetry == 2) then
            rx = max(min(dx, nx - dx), min(dy, ny - dy))
            ry = min(min(dx, nx - dx), min(dy, ny - dy))
         else
            code = dx + nx*dy
            invcode = modulo(-dx, nx) + nx*modulo(-dy, ny)
            rx = modulo(min(code, invcode), nx)
            ry = min(code, invcode)/nx
         end if
         do c = 1, nc
            if (rx == g%cx(c) .and. ry == g%cy(c)) exit
         end do
         call require(c <= nc, 'internal displacement class error')
         g%class_grid(dx, dy) = c
      end do
      do a = 1, g%na
         i = g%asite(a)
         do b = 1, g%na
            j = g%bsite(b)
            dx = modulo(g%x(j) - g%x(i), nx)
            dy = modulo(g%y(j) - g%y(i), ny)
            g%pclass(a, b) = g%class_grid(dx, dy)
            g%pdisp(a, b) = g%disp_grid(dx, dy)
         end do
         do k = 1, 8
            g%near_a(k, a) = g%ia(site(g, g%x(i) + ox(k), g%y(i) + oy(k)))
         end do
      end do
      bond = 0
      do i = 1, g%n
         x = g%x(i)
         y = g%y(i)
         bond = bond + 1
         g%bi(bond) = i
         g%bj(bond) = site(g, x + 1, y)
         g%bkind(bond) = 1
         bond = bond + 1
         g%bi(bond) = i
         g%bj(bond) = site(g, x, y + 1)
         g%bkind(bond) = 1
         bond = bond + 1
         g%bi(bond) = i
         g%bj(bond) = site(g, x + 1, y + 1)
         g%bkind(bond) = 2
         bond = bond + 1
         g%bi(bond) = i
         g%bj(bond) = site(g, x + 1, y - 1)
         g%bkind(bond) = 2
      end do
      ! For side length 2, this explicitly retains periodic bond multiplicities.
   end subroutine
   subroutine initialize_h(g, h, power, master_g, use_master)
      type(lattice_t), intent(in) :: g
      real(dp), intent(out) :: h(:)
      real(dp), intent(in) :: power, master_g
      logical, intent(in) :: use_master
      real(dp) :: gamma, lam, fq, qx, qy, v, scale, rad, disc
      integer :: c, kx, ky
      call require(size(h) == g%nclass, 'h size')
      if (.not. use_master) then
         do c = 1, g%nclass
            rad = real(min(g%cx(c), g%nx - g%cx(c))**2 + min(g%cy(c), g%ny - g%cy(c))**2, dp)
            h(c) = rad**(-0.5_dp*power)
         end do
      else
         call require(master_g > -.5_dp .and. master_g < .5_dp, 'master_g must be inside (-.5,.5)')
         do c = 1, g%nclass
            v = 0
            do ky = 0, g%ny - 1
               qy = 2*pi*ky/g%ny
               do kx = 0, g%nx - 1
                  qx = 2*pi*kx/g%nx
                  gamma = .5_dp*(cos(qx) + cos(qy))
                  lam = 1 + master_g*(1 - cos(qx)*cos(qy))
                  disc = lam*lam - gamma*gamma
                  call require(disc >= -1e-12_dp, 'non-real master seed')
                  fq = gamma/(lam + sqrt(max(0.0_dp, disc)))
                  v = v + fq*cos(qx*g%cx(c) + qy*g%cy(c))
               end do
            end do
            h(c) = v/g%n
         end do
      end if
      call require(all(h > 0) .and. all(ieee_is_finite(h)), 'seed has nonpositive h; do not silently floor it')
      scale = h(1)
      h = h/scale
   end subroutine
   subroutine expand_h(g, h, hmat)
      type(lattice_t), intent(in) :: g
      real(dp), intent(in) :: h(:)
      real(dp), intent(out) :: hmat(:, :)
      integer :: a, b
      do b = 1, g%na
         do a = 1, g%na
            hmat(a, b) = h(g%pclass(a, b))
         end do
      end do
   end subroutine
   subroutine write_h(filename, g, h, j1, j2, e0, e0_se, label)
      character(*), intent(in) :: filename, label
      type(lattice_t), intent(in) :: g
      real(dp), intent(in) :: h(:), j1, j2, e0, e0_se
      integer :: u, c, ios
      open (newunit=u, file=filename, status='replace', action='write', iostat=ios)
      call require(ios == 0, 'cannot write '//trim(filename))
      write (u, '(a)') 'SQUARE_RVB_H_V1'
      write (u, *) g%nx, g%ny, g%symmetry, g%nclass
      write (u, '(4(es25.16,1x))') j1, j2, e0, e0_se
      write (u, '(a)') trim(label)
      do c = 1, g%nclass
         write (u, '(3(i6,1x),es25.16)') c, g%cx(c), g%cy(c), h(c)
      end do
      close (u)
   end subroutine
   subroutine read_h(filename, g, h, j1, j2, e0, e0_se)
      character(*), intent(in) :: filename
      type(lattice_t), intent(in) :: g
      real(dp), intent(out) :: h(:), j1, j2, e0, e0_se
      integer :: u, ios, nx, ny, sym, nc, c, idx, dx, dy
      character(256) :: line
      open (newunit=u, file=filename, status='old', action='read', iostat=ios)
      call require(ios == 0, 'cannot read '//trim(filename))
      read (u, '(a)', iostat=ios) line
      call require(ios == 0 .and. trim(line) == 'SQUARE_RVB_H_V1', 'h file magic')
      read (u, *) nx, ny, sym, nc
      call require(nx == g%nx .and. ny == g%ny .and. sym == g%symmetry .and. nc == g%nclass, 'h lattice/symmetry mismatch')
      read (u, *) j1, j2, e0, e0_se
      read (u, '(a)') line
      do c = 1, nc
         read (u, *, iostat=ios) idx, dx, dy, h(c)
         call require(ios == 0, 'truncated h file')
         call require(idx == c .and. dx == g%cx(c) .and. dy == g%cy(c), 'h class order mismatch')
      end do
      close (u)
      call require(all(h > 0) .and. all(ieee_is_finite(h)), 'h must be strictly positive and finite')
      h = h/h(1)
   end subroutine
end module
