!-------------------------------------------------------------------------
! This file is part of the tenstream solver.
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.
!
! Copyright (C) 2010-2015  Fabian Jakub, <fabian@jakub.com>
!-------------------------------------------------------------------------

!> @brief SOR sweeps and halo exchange for the diffuse system, on the CPU (with OpenMP threads) or on a GPU
!> @details The loops are in pprts_explicit_kernels.F90, which is compiled for the CPU and for the GPU.
!> This module prepares their input, which is the same for both:
!>  - The columns are sorted into groups without neighbors, i.e. the columns of a group can be updated in parallel.
!>    ncolors=2: two groups as on a checkerboard, i+j even and odd.
!>    ncolors=1: each diagonal i+j=const is a group. This gives the same result as one column after the other,
!>    because a column only depends on its neighbors, but the groups are small, i.e. it is slow on GPUs
!>  - Buildings, topography, etc. are already part of solver%diff2diff
!>  - 1D layers: the twostream coefficients are written to the (otherwise unused) entries of solver%diff2diff
!>  - Open boundaries with ghost cells (-pprts_open_bc_2d): the ghost columns are ordinary columns, the zero gradient
!>    condition on their outer faces is eliminated from their coefficients, see eliminate_outer_faces
!> Halos are exchanged after the sweeps, MPI is never called from within a parallel region (MPI_THREAD_FUNNELED).
!> On the CPU, fields and coefficients are pointers to the arrays of the solver, on the GPU they are copies.
module m_pprts_sor

  use mpi

  use m_data_parameters, only: &
    & i0, i1, &
    & iintegers, ireal_dp, mpiint, &
    & ireals, imp_ireals, irealLUT, &
    & zero, one

  use m_helper_functions, only: CHKERR, get_petsc_opt, toStr

  use m_optprop_base, only: t_op_config

  use m_optprop_LUT, only: t_optprop_LUT

  use m_pprts_base, only: atmk, inv_dof, t_solver

  use m_tenstr_kernel_kinds, only: max_dof

  use m_tenstream_interpolation, only: interpolation_lattice_snapping

  use m_tenstream_log, only: ts_log_begin, ts_log_end

  implicit none

  private
  public :: &
    & edir_sweep, &
    & lookup_coeffs, &
    & sor_alloc_field, &
    & sor_axpby, &
    & sor_copy, &
    & sor_destroy, &
    & sor_dot, &
    & sor_exchange, &
    & sor_free_field, &
    & sor_get_field, &
    & sor_init, &
    & sor_put_field, &
    & sor_sweep, &
    & sor_update_norm, &
    & t_sor

  external :: &
    & tenstr_cpu_axpby, tenstr_gpu_axpby, &
    & tenstr_cpu_dot, tenstr_gpu_dot, &
    & tenstr_cpu_edir_sweep, &
    & tenstr_cpu_permute, &
    & tenstr_cpu_copy_field, tenstr_gpu_copy_field, &
    & tenstr_cpu_lut_interp, tenstr_gpu_lut_interp, &
    & tenstr_cpu_move_face, tenstr_gpu_move_face, &
    & tenstr_cpu_pack_face, tenstr_gpu_pack_face, &
    & tenstr_cpu_sweep, tenstr_gpu_sweep, &
    & tenstr_cpu_unpack_face, tenstr_gpu_unpack_face, &
    & tenstr_cpu_update_norm, tenstr_gpu_update_norm, &
    & tenstr_gpu_get_field, &
    & tenstr_gpu_lut_get_row, &
    & tenstr_gpu_lut_map, &
    & tenstr_gpu_lut_put_row, &
    & tenstr_gpu_lut_unmap, &
    & tenstr_gpu_map_columns, &
    & tenstr_gpu_map_field, &
    & tenstr_gpu_map_streams, &
    & tenstr_gpu_put_coeffs, &
    & tenstr_gpu_put_field, &
    & tenstr_gpu_unmap_columns, &
    & tenstr_gpu_unmap_field, &
    & tenstr_gpu_unmap_streams

  !> columns, sorted by group
  type t_columns
    integer(iintegers) :: ncol = 0, ngroups = 0
    integer(iintegers), allocatable :: group_start(:) ! columns of group n: group_start(n):group_start(n+1)-1
    integer(iintegers), allocatable :: ci(:), cj(:)   ! location of each column
    integer(iintegers), allocatable :: di(:), dj(:)   ! from a ghost column to its edge column, otherwise 0
    integer(iintegers), allocatable :: ic(:)          ! index of the column in host_coeffs
    real(ireals), allocatable :: albedo(:)
    real(ireals), pointer, contiguous :: host_coeffs(:, :, :, :) => null() ! CPU layout, the last dim may be split in two
    real(ireals), pointer, contiguous :: coeffs(:, :, :, :) => null()      ! on the GPU, otherwise the same as host_coeffs
  end type

  !> Cells of the local domain are 1:nx, 1:ny, 0:nz-1, halo and ghost cells are at 0 and n+1
  type t_sor
    logical :: lgpu
    integer(iintegers) :: nx, ny, nz, ndof, ntop, nside, ncolors
    integer(iintegers), allocatable :: soff(:)    ! 0: stream goes in positive direction, 1: negative
    integer(iintegers), allocatable :: inv(:)     ! vertical stream in the opposite direction
    integer(iintegers), allocatable :: nupdate(:) ! number of streams to update in each layer, ntop in 1D layers
    type(t_columns) :: inner, ghost
    real(ireals), pointer, contiguous :: ghost_coeffs(:, :, :, :) => null() ! dim(src, dst, k, column)
    ! CPU or GPU version of the kernels
    procedure(), pointer, nopass :: axpby, dot, copy_field, move_face, pack_face, sweep, unpack_face, update_norm
  end type

contains

  !> @brief prepare the columns and coefficients, and copy them to the device if lgpu
  subroutine sor_init(solver, lgpu, ncolors, g)
    class(t_solver), target, intent(inout) :: solver
    logical, intent(in) :: lgpu
    integer(iintegers), intent(in) :: ncolors
    type(t_sor), intent(out) :: g
    integer(mpiint) :: ierr

    call ts_log_begin(solver%logs%sor_setup, ierr); call CHKERR(ierr)
    g%lgpu = lgpu
    g%ncolors = ncolors
    if (lgpu) then
      g%axpby => tenstr_gpu_axpby
      g%copy_field => tenstr_gpu_copy_field
      g%dot => tenstr_gpu_dot
      g%move_face => tenstr_gpu_move_face
      g%pack_face => tenstr_gpu_pack_face
      g%sweep => tenstr_gpu_sweep
      g%unpack_face => tenstr_gpu_unpack_face
      g%update_norm => tenstr_gpu_update_norm
    else
      g%axpby => tenstr_cpu_axpby
      g%copy_field => tenstr_cpu_copy_field
      g%dot => tenstr_cpu_dot
      g%move_face => tenstr_cpu_move_face
      g%pack_face => tenstr_cpu_pack_face
      g%sweep => tenstr_cpu_sweep
      g%unpack_face => tenstr_cpu_unpack_face
      g%update_norm => tenstr_cpu_update_norm
    end if

    call setup_streams(solver, g)
    call set_1d_coeffs(solver, g)
    call setup_columns(solver, g, .false., g%inner)
    g%inner%host_coeffs => solver%diff2diff
    if (solver%lopen_bc .and. solver%lopen_bc_2d) then
      call setup_columns(solver, g, .true., g%ghost)
      call setup_ghost_coeffs(solver, g)
      g%ghost%host_coeffs => g%ghost_coeffs
    end if
    call ts_log_end(solver%logs%sor_setup, ierr); call CHKERR(ierr)

    g%inner%coeffs => g%inner%host_coeffs
    g%ghost%coeffs => g%ghost%host_coeffs
    if (lgpu) then
      call ts_log_begin(solver%logs%gpu_put_coeffs, ierr); call CHKERR(ierr)
      call tenstr_gpu_map_streams(g%nz, g%ndof, g%ntop, g%soff, g%inv, g%nupdate)
      call put_columns(g, g%inner)
      call put_columns(g, g%ghost)
      call ts_log_end(solver%logs%gpu_put_coeffs, ierr); call CHKERR(ierr)
    end if
  end subroutine

  subroutine sor_destroy(g)
    type(t_sor), intent(inout) :: g

    if (g%lgpu) then
      call remove_columns(g, g%inner)
      call remove_columns(g, g%ghost)
      call tenstr_gpu_unmap_streams(g%nz, g%ndof, g%ntop, g%soff, g%inv, g%nupdate)
    end if
    if (associated(g%ghost_coeffs)) deallocate (g%ghost_coeffs)
  end subroutine

  subroutine setup_streams(solver, g)
    class(t_solver), intent(in) :: solver
    type(t_sor), intent(inout) :: g
    integer(iintegers) :: s, k

    associate (C => solver%C_diff)
      g%nx = C%xm
      g%ny = C%ym
      g%nz = C%zm - 1
      g%ndof = C%dof
      g%ntop = solver%difftop%dof
      g%nside = solver%diffside%dof
      if (g%ndof .gt. max_dof) call CHKERR(int(g%ndof, mpiint), 'too many streams, increase max_dof >= '//toStr(g%ndof))

      allocate (g%soff(0:g%ndof - 1), g%inv(0:g%ntop - 1), g%nupdate(0:g%nz - 1))
      do s = 0, g%ntop - 1
        g%soff(s) = merge(i0, i1, solver%difftop%is_inward(i1 + s))
        g%inv(s) = inv_dof(solver%difftop, s)
      end do
      do s = 0, g%nside - 1
        g%soff(g%ntop + s) = merge(i0, i1, solver%diffside%is_inward(i1 + s))
        g%soff(g%ntop + g%nside + s) = g%soff(g%ntop + s)
      end do
      do k = 0, g%nz - 1
        g%nupdate(k) = merge(g%ntop, g%ndof, solver%atm%l1d(atmk(solver%atm, C%zs + k)))
      end do
    end associate
  end subroutine

  !> @brief list of the columns of the domain or of the ghost columns, sorted by group
  subroutine setup_columns(solver, g, lghost, cols)
    class(t_solver), intent(in) :: solver
    type(t_sor), intent(in) :: g
    logical, intent(in) :: lghost
    type(t_columns), intent(inout) :: cols
    integer(iintegers) :: i, j, n, igroup, i1st, ilast, j1st, jlast, nmax

    i1st = 1; ilast = g%nx
    j1st = 1; jlast = g%ny
    if (lghost) then
      if (allocated(solver%diff2diff_ghost_w)) i1st = 0
      if (allocated(solver%diff2diff_ghost_e)) ilast = g%nx + 1
      if (allocated(solver%diff2diff_ghost_s)) j1st = 0
      if (allocated(solver%diff2diff_ghost_n)) jlast = g%ny + 1
    end if

    nmax = (ilast - i1st + 1) * (jlast - j1st + 1)
    if (lghost) nmax = nmax - g%nx * g%ny
    allocate (cols%ci(nmax), cols%cj(nmax), cols%di(nmax), cols%dj(nmax), cols%ic(nmax), cols%albedo(nmax))
    cols%ncol = nmax
    cols%ngroups = merge(ilast + jlast + 1, 2_iintegers, g%ncolors .eq. 1) ! the former is larger than any i+j
    allocate (cols%group_start(cols%ngroups + 1))

    n = 0
    do igroup = 1, cols%ngroups ! columns with modulo(i+j, ngroups) = igroup-1
      cols%group_start(igroup) = n + 1
      do j = j1st, jlast
        do i = i1st + modulo(igroup - 1 - i1st - j, cols%ngroups), ilast, cols%ngroups
          if (lghost .and. i .ge. 1 .and. i .le. g%nx .and. j .ge. 1 .and. j .le. g%ny) cycle
          n = n + 1
          cols%ci(n) = i
          cols%cj(n) = j
          cols%di(n) = min(max(i, i1), g%nx) - i
          cols%dj(n) = min(max(j, i1), g%ny) - j
          cols%ic(n) = merge(n, i + (j - 1) * g%nx, lghost)
          cols%albedo(n) = solver%atm%albedo(solver%C_diff%xs + i + cols%di(n) - 1, solver%C_diff%ys + j + cols%dj(n) - 1)
        end do
      end do
    end do
    cols%group_start(cols%ngroups + 1) = n + 1
  end subroutine

  !> @brief twostream coefficients of the 1D layers, the sweep only uses the vertical streams there
  subroutine set_1d_coeffs(solver, g)
    class(t_solver), intent(inout) :: solver
    type(t_sor), intent(in) :: g
    integer(iintegers) :: k, i, j

    associate (C => solver%C_diff)
      do j = C%ys, C%ye
        do i = C%xs, C%xe
          do k = C%zs, C%ze - 1
            if (g%nupdate(k - C%zs) .eq. g%ntop) call coeff_1d(solver, g, k, i, j, solver%diff2diff(:, k, i, j))
          end do
        end do
      end do
    end associate
  end subroutine

  subroutine coeff_1d(solver, g, k, i, j, c)
    class(t_solver), intent(in) :: solver
    type(t_sor), intent(in) :: g
    integer(iintegers), intent(in) :: k, i, j
    real(ireals), intent(inout) :: c(0:g%ndof - 1, 0:g%ndof - 1) ! dim(src, dst)
    integer(iintegers) :: d

    associate (ak => atmk(solver%atm, k))
      do d = 0, g%ntop - 1
        c(0:g%ntop - 1, d) = zero
        c(d, d) = solver%atm%a11(ak, i, j)
        c(g%inv(d), d) = solver%atm%a12(ak, i, j)
      end do
    end associate
  end subroutine

  subroutine setup_ghost_coeffs(solver, g)
    class(t_solver), intent(in) :: solver
    type(t_sor), intent(inout) :: g
    integer(iintegers) :: n, k, i, j

    allocate (g%ghost_coeffs(0:g%ndof - 1, 0:g%ndof - 1, 0:g%nz - 1, g%ghost%ncol))
    associate (C => solver%C_diff)
      do n = 1, g%ghost%ncol
        i = C%xs + g%ghost%ci(n) - 1
        j = C%ys + g%ghost%cj(n) - 1
        select case (3 * g%ghost%dj(n) + g%ghost%di(n)) ! the edge column is to the ...
        case (1) ! east
          call set_coeffs(solver%diff2diff_ghost_w(:, :, j))
        case (-1) ! west
          call set_coeffs(solver%diff2diff_ghost_e(:, :, j))
        case (3) ! north
          call set_coeffs(solver%diff2diff_ghost_s(:, :, i))
        case (-3) ! south
          call set_coeffs(solver%diff2diff_ghost_n(:, :, i))
        case (4) ! north east
          call set_coeffs(solver%diff2diff_ghost_sw)
        case (2) ! north west
          call set_coeffs(solver%diff2diff_ghost_se)
        case (-2) ! south east
          call set_coeffs(solver%diff2diff_ghost_nw)
        case (-4) ! south west
          call set_coeffs(solver%diff2diff_ghost_ne)
        end select
      end do
    end associate

  contains

    subroutine set_coeffs(coeffs)
      real(ireals), intent(in) :: coeffs(:, 0:)
      do k = 0, g%nz - 1
        if (g%nupdate(k) .eq. g%ntop) then
          call coeff_1d(solver, g, solver%C_diff%zs + k, i + g%ghost%di(n), j + g%ghost%dj(n), g%ghost_coeffs(:, :, k, n))
        else
          g%ghost_coeffs(:, :, k, n) = reshape(coeffs(:, k), [g%ndof, g%ndof])
          call eliminate_outer_faces(g, n, g%ghost_coeffs(:, :, k, n))
        end if
      end do
    end subroutine
  end subroutine

  !> @brief eliminate the streams that enter a ghost column through its outer faces
  !> @details Zero gradient: such a stream p is equal to what the cell emits in the same direction,
  !> \n x_p = b_p + sum_s x_s c(s,p)  ->  x_p = (b_p + sum_{s/=p} x_s c(s,p)) / (1 - c(p,p)).
  !> \n Inserted in all dst streams, this changes the coefficients as below, and the sweep has to use b_p instead of x_p
  subroutine eliminate_outer_faces(g, n, c)
    type(t_sor), intent(in) :: g
    integer(iintegers), intent(in) :: n
    real(ireals), intent(inout) :: c(0:, 0:) ! dim(src, dst)
    integer(iintegers) :: p

    do p = g%ntop, g%ndof - 1
      if (merge(g%ghost%di(n), g%ghost%dj(n), p .lt. g%ntop + g%nside) .eq. 1 - 2 * g%soff(p)) then
        c = c + spread(c(:, p), 2, int(g%ndof)) * spread(c(p, :), 1, int(g%ndof)) / (one - c(p, p))
      end if
    end do
  end subroutine

  subroutine put_columns(g, cols)
    type(t_sor), intent(in) :: g
    type(t_columns), intent(inout) :: cols
    integer(iintegers) :: n, nmax
    integer(iintegers), allocatable :: idx(:)

    if (cols%ncol .eq. 0) return
    allocate (cols%coeffs(cols%ncol, 0:g%nz - 1, 0:g%ndof - 1, 0:g%ndof - 1))
    call tenstr_gpu_map_columns(g%nz, g%ndof, cols%ncol, cols%ci, cols%cj, cols%di, cols%dj, cols%albedo, cols%coeffs)

    allocate (idx(cols%ncol)) ! column on the device for each column of host_coeffs
    idx(cols%ic) = [(n, n=1, cols%ncol)]
    do n = 1, cols%ncol, g%nx ! in parts, so that the device never holds a second copy
      nmax = min(n + g%nx - 1, cols%ncol)
      call put_coeffs(nmax - n + 1, idx(n:nmax), n, cols%host_coeffs)
    end do

  contains

    subroutine put_coeffs(m, idx_part, first, c)
      integer(iintegers), intent(in) :: m, idx_part(m), first
      real(ireals), intent(in) :: c(0:g%ndof - 1, 0:g%ndof - 1, 0:g%nz - 1, cols%ncol)
      call tenstr_gpu_put_coeffs(m, idx_part, c(:, :, :, first:first + m - 1), cols%ncol, g%nz, g%ndof, cols%coeffs)
    end subroutine
  end subroutine

  subroutine remove_columns(g, cols)
    type(t_sor), intent(in) :: g
    type(t_columns), intent(inout) :: cols

    if (cols%ncol .eq. 0) return
    call tenstr_gpu_unmap_columns(g%nz, g%ndof, cols%ncol, cols%ci, cols%cj, cols%di, cols%dj, cols%albedo, cols%coeffs)
    deallocate (cols%coeffs)
  end subroutine

  !> @brief allocate a field for the kernels, in the layout of the CPU or on the GPU
  subroutine sor_alloc_field(g, x)
    type(t_sor), intent(in) :: g
    real(ireals), pointer, contiguous, intent(out) :: x(:, :, :, :)

    if (g%lgpu) then
      allocate (x(0:g%nx + 1, 0:g%ny + 1, 0:g%nz, 0:g%ndof - 1))
      call tenstr_gpu_map_field(g%nx, g%ny, g%nz, g%ndof, x)
    else
      allocate (x(0:g%ndof - 1, 0:g%nz, 0:g%nx + 1, 0:g%ny + 1))
    end if
  end subroutine

  subroutine sor_free_field(g, x)
    type(t_sor), intent(in) :: g
    real(ireals), pointer, contiguous, intent(inout) :: x(:, :, :, :)

    if (g%lgpu) call tenstr_gpu_unmap_field(g%nx, g%ny, g%nz, g%ndof, x)
    deallocate (x)
  end subroutine

  !> @brief make a ghosted field v of the host available for the kernels: x points to v, or to a copy on the GPU
  subroutine sor_put_field(g, v, x)
    type(t_sor), intent(in) :: g
    real(ireals), target, contiguous, intent(inout) :: v(:, :, :, :)
    real(ireals), pointer, contiguous, intent(out) :: x(:, :, :, :)

    if (g%lgpu) then
      call sor_alloc_field(g, x)
      call tenstr_gpu_put_field(g%nx, g%ny, g%nz, g%ndof, v, x)
    else
      x => v
    end if
  end subroutine

  !> @brief the end of sor_put_field, copies x back to v if v is present
  subroutine sor_get_field(g, x, v)
    type(t_sor), intent(in) :: g
    real(ireals), pointer, contiguous, intent(inout) :: x(:, :, :, :)
    real(ireals), contiguous, optional, intent(inout) :: v(:, :, :, :)

    if (g%lgpu) then
      if (present(v)) call tenstr_gpu_get_field(g%nx, g%ny, g%nz, g%ndof, x, v)
      call sor_free_field(g, x)
    else
      nullify (x)
    end if
  end subroutine

  subroutine sor_copy(g, src, dst)
    type(t_sor), intent(in) :: g
    real(ireals), contiguous, intent(in) :: src(:, :, :, :)
    real(ireals), contiguous, intent(inout) :: dst(:, :, :, :)
    call g%copy_field(size(src, kind=iintegers), src, dst)
  end subroutine

  !> @brief y = a * x + b * y
  subroutine sor_axpby(g, a, x, b, y)
    type(t_sor), intent(in) :: g
    real(ireals), intent(in) :: a, b
    real(ireals), contiguous, intent(in) :: x(:, :, :, :)
    real(ireals), contiguous, intent(inout) :: y(:, :, :, :)
    call g%axpby(size(x, kind=iintegers), a, x, b, y)
  end subroutine

  !> @brief inner product of x and y on this rank, in double precision
  !> @details runs over the cells of the domain and, at open domain edges, over the ghost cells,
  !> which hold unknowns that no other rank owns
  function sor_dot(solver, g, x, y) result(r)
    class(t_solver), intent(in) :: solver
    type(t_sor), intent(in) :: g
    real(ireals), contiguous, intent(in) :: x(:, :, :, :), y(:, :, :, :)
    real(ireal_dp) :: r
    integer(iintegers) :: lo(4), hi(4)

    associate (C => solver%C_diff)
      lo = [i1, i1, 1 + merge(i0, i1, solver%lopen_bc_x .and. C%xs .eq. i0), &
        & 1 + merge(i0, i1, solver%lopen_bc_y .and. C%ys .eq. i0)]
      hi = [g%ndof, g%nz + 1, g%nx + merge(2_iintegers, i1, solver%lopen_bc_x .and. C%xe + 1 .eq. C%glob_xm), &
        & g%ny + merge(2_iintegers, i1, solver%lopen_bc_y .and. C%ye + 1 .eq. C%glob_ym)]
    end associate
    if (g%lgpu) then ! x, y, z, stream
      lo = lo([3, 4, 2, 1])
      hi = hi([3, 4, 2, 1])
    end if
    call g%dot(shape(x, kind=iintegers), lo, hi, x, y, r)
  end function

  !> @brief 2-norm of x - xold on this rank
  function sor_update_norm(g, x, xold) result(r)
    type(t_sor), intent(in) :: g
    real(ireals), contiguous, intent(in) :: x(:, :, :, :), xold(:, :, :, :)
    real(ireals) :: r
    integer(iintegers) :: halo(4)
    halo = [0, 0, 1, 1] ! x and y are the last dimensions on the CPU and the first ones on the GPU
    if (g%lgpu) halo = [1, 1, 0, 0]
    call g%update_norm(shape(x, kind=iintegers), halo, x, xold, r)
  end function

  !> @brief one SOR sweep through all columns, either downward or upward
  !> @details the ghost columns feed the domain, they are updated before, in both directions and without relaxation
  subroutine sor_sweep(g, ldownward, omega, b, x)
    type(t_sor), intent(in) :: g
    logical, intent(in) :: ldownward
    real(ireals), intent(in) :: omega
    real(ireals), contiguous, intent(in) :: b(:, :, :, :)
    real(ireals), contiguous, intent(inout) :: x(:, :, :, :)

    call sweep_columns(g%ghost, .true., one)
    call sweep_columns(g%ghost, .false., one)
    call sweep_columns(g%inner, ldownward, omega)

  contains

    subroutine sweep_columns(cols, ldown, w)
      type(t_columns), intent(in) :: cols
      logical, intent(in) :: ldown
      real(ireals), intent(in) :: w
      integer(iintegers) :: n, igroup, n1, n2

      do n = 1, cols%ngroups
        igroup = merge(cols%ngroups + 1 - n, n, g%ncolors .eq. 1 .and. .not. ldown)
        n1 = cols%group_start(igroup)
        n2 = cols%group_start(igroup + 1) - 1
        if (n2 .lt. n1) cycle
        call g%sweep(g%nx, g%ny, g%nz, g%ndof, g%ntop, g%nside, cols%ncol, n1, n2, merge(i1, i0, ldown), w, &
          & cols%ci, cols%cj, cols%di, cols%dj, cols%ic, g%soff, g%inv, g%nupdate, cols%albedo, cols%coeffs, b, x)
      end do
    end subroutine
  end subroutine

  !> @brief exchange the halo of x and set the inflow at open boundaries
  !> @details Open boundaries without ghost cells (-pprts_open_bc_2d no): zero gradient across the domain edges,
  !> what enters an edge cell through the domain edge is what leaves this cell in the same direction
  subroutine sor_exchange(solver, g, x, ierr)
    class(t_solver), intent(in) :: solver
    type(t_sor), intent(in) :: g
    real(ireals), contiguous, intent(inout) :: x(:, :, :, :)
    integer(mpiint), intent(out) :: ierr

    ierr = 0
    if (g%nside .eq. 0) return
    associate (C => solver%C_diff)
      call exchange_axis(i1, g%nx, g%ny, g%ntop, int(C%neighbors(10), mpiint), int(C%neighbors(16), mpiint), &
        & solver%lopen_bc_x .and. C%xs .eq. i0, solver%lopen_bc_x .and. C%xe + 1 .eq. C%glob_xm)
      call exchange_axis(2_iintegers, g%ny, g%nx, g%ntop + g%nside, int(C%neighbors(4), mpiint), int(C%neighbors(22), mpiint), &
        & solver%lopen_bc_y .and. C%ys .eq. i0, solver%lopen_bc_y .and. C%ye + 1 .eq. C%glob_ym)
    end associate

  contains

    subroutine exchange_axis(axis, n, ncross, s0, lo, hi, lopen_lo, lopen_hi)
      integer(iintegers), intent(in) :: axis, n, ncross ! 1: x, 2: y, number of cells along and across the axis
      integer(iintegers), intent(in) :: s0              ! first stream of this axis
      integer(mpiint), intent(in) :: lo, hi             ! neighbors
      logical, intent(in) :: lopen_lo, lopen_hi         ! open domain edge at the low/high side

      real(ireals), allocatable, dimension(:, :, :) :: send_lo, send_hi, recv_lo, recv_hi
      integer(iintegers) :: pos(g%nside / 2), neg(g%nside / 2) ! streams in positive/negative direction
      integer(iintegers) :: l, m
      integer(mpiint) :: cnt, requests(4), statuses(MPI_STATUS_SIZE, 4)

      m = g%nside / 2
      pos = pack([(s0 + l, l=0, g%nside - 1)], g%soff(s0:s0 + g%nside - 1) .eq. 0)
      neg = pack([(s0 + l, l=0, g%nside - 1)], g%soff(s0:s0 + g%nside - 1) .eq. 1)

      if (lo .eq. solver%myid .and. hi .eq. solver%myid) then ! no need for MPI
        if (.not. lopen_lo) call move_face(axis, n + 1, i1, ncross, pos)
        if (.not. lopen_hi) call move_face(axis, i1, n + 1, ncross, neg)
      else
        allocate (send_lo(m, 0:g%nz, 0:ncross + 1))
        allocate (send_hi, recv_lo, recv_hi, mold=send_lo)
        cnt = size(send_lo, kind=mpiint)
        call MPI_Irecv(recv_lo, cnt, imp_ireals, lo, 1_mpiint, solver%comm, requests(1), ierr); call CHKERR(ierr)
        call MPI_Irecv(recv_hi, cnt, imp_ireals, hi, 2_mpiint, solver%comm, requests(2), ierr); call CHKERR(ierr)
        call g%pack_face(axis, n + 1, ncross, m, pos, g%nx, g%ny, g%nz, g%ndof, x, send_hi)
        call g%pack_face(axis, i1, ncross, m, neg, g%nx, g%ny, g%nz, g%ndof, x, send_lo)
        call MPI_Isend(send_hi, cnt, imp_ireals, hi, 1_mpiint, solver%comm, requests(3), ierr); call CHKERR(ierr)
        call MPI_Isend(send_lo, cnt, imp_ireals, lo, 2_mpiint, solver%comm, requests(4), ierr); call CHKERR(ierr)
        call MPI_Waitall(4_mpiint, requests, statuses, ierr); call CHKERR(ierr)
        if (.not. lopen_lo) call g%unpack_face(axis, i1, ncross, m, pos, g%nx, g%ny, g%nz, g%ndof, recv_lo, x)
        if (.not. lopen_hi) call g%unpack_face(axis, n + 1, ncross, m, neg, g%nx, g%ny, g%nz, g%ndof, recv_hi, x)
      end if

      if (.not. solver%lopen_bc_2d) then ! zero gradient, otherwise the ghost columns set the inflow
        if (lopen_lo) call move_face(axis, 2_iintegers, i1, ncross, pos)
        if (lopen_hi) call move_face(axis, n, n + 1, ncross, neg)
      end if
    end subroutine

    subroutine move_face(axis, isrc, idst, ncross, streams)
      integer(iintegers), intent(in) :: axis, isrc, idst, ncross, streams(:)
      call g%move_face(axis, isrc, idst, ncross, size(streams, kind=iintegers), streams, g%nx, g%ny, g%nz, g%ndof, x)
    end subroutine
  end subroutine

  !> @brief one sweep of the direct radiation, with OpenMP threads
  !> @details dx, dy: start, end and increment of the sweep. Open boundaries have to be set before, see pprts_explicit
  subroutine edir_sweep(solver, dx, dy, coeffs, x)
    class(t_solver), intent(in) :: solver
    integer(iintegers), intent(in) :: dx(3), dy(3)
    real(ireals), contiguous, intent(in) :: coeffs(:, :, :, :) ! dim(dof**2, k, i, j)
    real(ireals), contiguous, intent(inout) :: x(:, :, :, :)   ! ghosted

    integer(iintegers) :: k1d(solver%C_dir%zm - 1), k, ak

    associate (C => solver%C_dir, atm => solver%atm)
      associate (nz => C%zm - 1)
        if (C%dof .gt. max_dof) call CHKERR(int(C%dof, mpiint), 'too many streams, increase max_dof >= '//toStr(C%dof))
        do k = 1, nz
          ak = atmk(atm, C%zs + k - 1)
          k1d(k) = merge(ak - lbound(atm%a33, 1, kind=iintegers) + 1, i0, atm%l1d(ak))
        end do
        call tenstr_cpu_edir_sweep(C%xm, C%ym, nz, C%dof, solver%dirtop%dof, solver%dirside%dof, &
          & dx(1) - C%xs + 1, dx(3), dy(1) - C%ys + 1, dy(3), solver%sun%xinc, solver%sun%yinc, &
          & k1d, size(atm%a33, 1, kind=iintegers), atm%a33, coeffs, x)
      end associate
    end associate
  end subroutine

  !> @brief look up the coefficients of all 3D cells in the LUT, with OpenMP threads
  !> @details ctype is dir2dir, dir2diff or diff2diff. The same as calling get_coeff for each cell.
  !> With -pprts_gpu_coeffs, the diffuse coefficients are looked up on the GPU and copied to the host, where other parts
  !> need them, e.g. for absorption, thermal emission, buildings and ghost cells. The direct tables are too large for that.
  !> ldone is false if this case is not supported, e.g. without a LUT, use get_coeff then
  subroutine lookup_coeffs(solver, ctype, coeffs, ldone, ierr)
    class(t_solver), target, intent(in) :: solver
    character(len=*), intent(in) :: ctype
    real(ireals), contiguous, intent(inout) :: coeffs(:, :, :, :) ! dim(src*dst, k, i, j)
    logical, intent(out) :: ldone
    integer(mpiint), intent(out) :: ierr

    real(irealLUT), pointer :: tab(:, :)
    type(t_op_config), pointer :: config
    integer(iintegers), allocatable :: perm(:)
    logical :: lgpu, ldirect, lbmc_online, lflg

    ldone = .false.
    ldirect = ctype .ne. 'diff2diff'
    lbmc_online = .false.
    call get_petsc_opt('', "-bmc_online", lbmc_online, lflg, ierr); call CHKERR(ierr)
    if (lbmc_online) return
    lgpu = .false.
    if (.not. ldirect) then
      call get_petsc_opt('', "-pprts_gpu_coeffs", lgpu, lflg, ierr); call CHKERR(ierr)
      call get_petsc_opt(solver%prefix, "-pprts_gpu_coeffs", lgpu, lflg, ierr); call CHKERR(ierr)
    end if

    select type (LUT => solver%OPP%dev)
    class is (t_optprop_LUT)
      if (ldirect .and. LUT%lsun_cache) return
      select case (ctype)
      case ('dir2dir')
        tab => LUT%Tdir%c
      case ('dir2diff')
        tab => LUT%Sdir%c
      case default
        tab => LUT%Sdiff%c
      end select
      config => LUT%diffconfig
      if (ldirect) config => LUT%dirconfig
    class default
      return
    end select

    if (.not. associated(tab)) return
    if (size(tab, 1) .ne. size(coeffs, 1)) return
    if (size(config%dims) .ne. merge(6, 4, ldirect)) return

    allocate (perm(size(coeffs, 1)))
    call sun_permutation(perm)
    if (any(perm .lt. 1)) return

    call interpolate(size(config%dims, kind=iintegers), size(coeffs, 1, kind=iintegers))

  contains

    !> depending on the quadrant of the sun, get_coeff swaps some of the direct coefficients, apply this to their indices
    subroutine sun_permutation(p)
      integer(iintegers), intent(out) :: p(:)
      real(irealLUT) :: c(size(p))
      integer(iintegers) :: m

      p = [(m, m=1, size(p))]
      if (.not. ldirect) return
      c = real(p, irealLUT)
      associate (least => solver%sun%xinc .eq. 0, lnorth => solver%sun%yinc .eq. 0)
        if (ctype .eq. 'dir2dir') then
          call solver%OPP%dir2dir_coeff_symmetry(c, least, lnorth)
        else
          call solver%OPP%dir2diff_coeff_symmetry(c, least, lnorth)
        end if
      end associate
      p = nint(c, iintegers)
      do m = 1, size(p)
        if (count(p .eq. m) .ne. 1 .or. c(m) .ne. real(p(m), irealLUT)) then ! more than a permutation
          p = 0
          return
        end if
      end do
    end subroutine

    subroutine interpolate(ndim, nv)
      integer(iintegers), intent(in) :: ndim, nv ! number of table dimensions and coefficients
      real(irealLUT), allocatable :: axes(:, :), pts(:, :, :)
      integer(iintegers) :: n(ndim), d, k, i, j, ak, nmax, ntab, nz
      real(ireals) :: ext

      associate (C => solver%C_diff, atm => solver%atm, dims => config%dims, ofs => config%offsets)
        do d = 1, ndim
          n(d) = size(dims(d)%v, kind=iintegers)
          if (dims(d)%v(1) .gt. dims(d)%v(n(d))) return
        end do
        nmax = maxval(n)
        ntab = size(tab, 2, kind=iintegers)
        nz = C%zm - 1

        allocate (axes(nmax, ndim), source=0._ireallut)
        do d = 1, ndim
          axes(1:n(d), d) = dims(d)%v
        end do

        allocate (pts(ndim, nz, C%xm))
        if (lgpu) call tenstr_gpu_lut_map(ndim, nmax, n, axes, ofs, nv, ntab, tab)
        do j = 1, C%ym ! row by row, so that the device never holds all coefficients
          do i = 1, C%xm
            do k = 1, nz
              ak = atmk(atm, C%zs + k - 1)
              if (atm%l1d(ak)) then
                pts(:, k, i) = -1 ! skip
              else ! as in get_coeff
                associate (ia => C%xs + i - 1, ja => C%ys + j - 1)
                  ext = atm%kabs(ak, ia, ja) + atm%ksca(ak, ia, ja)
                  pts(1, k, i) = real(ext * atm%dz(ak, ia, ja), irealLUT)
                  pts(2, k, i) = real(atm%ksca(ak, ia, ja) / max(ext, epsilon(ext)), irealLUT)
                  pts(3, k, i) = max(dims(3)%vrange(1), real(atm%dz(ak, ia, ja) / atm%dx, irealLUT))
                  pts(4, k, i) = real(atm%g(ak, ia, ja), irealLUT)
                end associate
                do d = 1, 2
                  pts(d, k, i) = max(dims(d)%vrange(1), min(dims(d)%vrange(2), pts(d, k, i)))
                end do
                if (ldirect) pts(5:6, k, i) = [real(solver%sun%symmetry_phi, irealLUT), real(solver%sun%theta, irealLUT)]
              end if
            end do
          end do

          if (lgpu) then
            call ts_log_begin(solver%logs%gpu_lookup_put, ierr); call CHKERR(ierr)
            call tenstr_gpu_lut_put_row(ndim, nv, nz, C%xm, pts, coeffs(:, :, :, j))
            call ts_log_end(solver%logs%gpu_lookup_put, ierr); call CHKERR(ierr)
          end if
          call ts_log_begin(solver%logs%lookup, ierr); call CHKERR(ierr)
          if (lgpu) then
            call tenstr_gpu_lut_interp(ndim, nmax, n, axes, ofs, interpolation_lattice_snapping, &
              & nv, ntab, tab, nz, C%xm, pts, coeffs(:, :, :, j))
          else
            call tenstr_cpu_lut_interp(ndim, nmax, n, axes, ofs, interpolation_lattice_snapping, &
              & nv, ntab, tab, nz, C%xm, pts, coeffs(:, :, :, j))
          end if
          call ts_log_end(solver%logs%lookup, ierr); call CHKERR(ierr)
          if (lgpu) then
            call ts_log_begin(solver%logs%gpu_lookup_get, ierr); call CHKERR(ierr)
            call tenstr_gpu_lut_get_row(ndim, nv, nz, C%xm, pts, coeffs(:, :, :, j))
            call ts_log_end(solver%logs%gpu_lookup_get, ierr); call CHKERR(ierr)
          end if
        end do
        if (lgpu) call tenstr_gpu_lut_unmap(ndim, nmax, n, axes, ofs, nv, ntab, tab)

        if (any(perm .ne. [(d, d=1, nv)])) call tenstr_cpu_permute(nv, nz * C%xm * C%ym, perm, coeffs)
        ldone = .true.
      end associate
    end subroutine
  end subroutine
end module
