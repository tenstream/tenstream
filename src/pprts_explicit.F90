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

module m_pprts_explicit

  use mpi

  use m_data_parameters, only: &
    & default_str_len, &
    & imp_real_dp, &
    & ireal_dp, &
    & i0, i1, &
    & iintegers, mpiint, &
    & ireals, imp_ireals, &
    & zero, one

  use m_helper_functions, only: &
    & approx, &
    & CHKERR, &
    & get_petsc_opt, &
    & imp_allreduce_mean, &
    & mpi_logical_and, &
    & toStr

  use m_pprts_base, only: &
    & atmk, &
    & determine_ksp_tolerances, &
    & t_coord, &
    & t_solver, &
    & t_state_container

  use m_pprts_sor, only: &
    & edir_sweep, &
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

  use m_tenstream_log, only: ts_log_begin, ts_log_end

  implicit none

  private
  public :: &
    & exchange_direct_boundary, &
    & explicit_ediff, &
    & explicit_edir, &
    & explicit_edir_forward_sweep

  logical, parameter :: ldebug = .false.

  external :: tenstr_cpu_copy_field, tenstr_cpu_update_norm, tenstr_cpu_max_threads ! see pprts_explicit_kernels.F90

contains

  subroutine explicit_edir(solver, prefix, edirTOA, vedir, lb, v0, solution, ierr)
    class(t_solver), target, intent(in) :: solver
    character(len=*), intent(in) :: prefix
    real(ireals), intent(in) :: edirTOA
    real(ireals), target, contiguous, intent(inout) :: vedir(:, :, :, :) ! (0:dof-1, zs:ze, xs:xe, ys:ye)
    real(ireals), target, contiguous, intent(in) :: lb(:, :, :, :) ! incSolar, ghost-extended
    real(ireals), target, contiguous, intent(inout) :: v0(:, :, :, :) ! working copy, ghost-extended
    type(t_state_container), target, intent(inout) :: solution
    integer(mpiint), intent(out) :: ierr

    real(ireals), pointer, dimension(:, :, :, :) :: x0, xg
    real(ireals), allocatable :: vold(:, :, :, :) ! previous iterate
    integer(iintegers), dimension(3) :: dx, dy ! start, end, increment for each dimension
    integer(iintegers) :: iter, maxiter, maxit_ignore

    real(ireals), allocatable :: residual(:)
    real(ireals) :: residual_mean, rel_residual, atol, rtol, atol_default, rtol_default

    integer(iintegers), parameter :: default_max_it = 1000
    real(ireals) :: ignore_max_it ! Ignore max iter setting if time is less

    logical :: lksp_view, lcomplete_initial_run
    logical :: lsun_north, lsun_east, lpermute, lskip_residual, lmonitor_residual, lflg
    logical :: laccept_incomplete_solve, lconverged_atol, lconverged_rtol, lconverged_reason

    x0 => null()
    xg => null()
    ierr = 0

    associate ( &
        & sun => solver%sun, &
        & atm => solver%atm, &
        & C => solver%C_dir)

      maxiter = default_max_it
      call get_petsc_opt(prefix, "-ksp_max_it", maxiter, lflg, ierr); call CHKERR(ierr)

      lskip_residual = .false.
      call get_petsc_opt(prefix, "-ksp_skip_residual", lskip_residual, lflg, ierr); call CHKERR(ierr)

      ignore_max_it = -huge(ignore_max_it)
      call get_petsc_opt(prefix, "-ksp_ignore_max_it", ignore_max_it, lflg, ierr); call CHKERR(ierr)
      if (solution%time(1) .lt. ignore_max_it) then
        maxiter = default_max_it + 1
        lskip_residual = .false.
      end if

      call determine_ksp_tolerances(C, atm%unconstrained_fraction, &
        & rtol_default, atol_default, maxit_ignore)
      rtol = rtol_default
      atol = atol_default
      call get_petsc_opt(prefix, "-ksp_rtol", rtol, lflg, ierr); call CHKERR(ierr)
      call get_petsc_opt(prefix, "-ksp_atol", atol, lflg, ierr); call CHKERR(ierr)

      lcomplete_initial_run = .true.
      call get_petsc_opt(prefix, "-ksp_complete_initial_run", lcomplete_initial_run, lflg, ierr); call CHKERR(ierr)
      if (lcomplete_initial_run .and. solution%dir_ksp_residual_history(1) .lt. 0) then
        maxiter = default_max_it + 2
        lskip_residual = .false.
        rtol = min(rtol, rtol_default)
        atol = min(atol, atol_default)
      end if

      allocate (residual(maxiter))

      lmonitor_residual = .false.
      call get_petsc_opt(prefix, "-ksp_monitor", lmonitor_residual, lflg, ierr); call CHKERR(ierr)
      if (.not. lmonitor_residual) then
        call get_petsc_opt(prefix, "-ksp_monitor_true_residual", lmonitor_residual, lflg, ierr); call CHKERR(ierr)
      end if

      lconverged_reason = lmonitor_residual
      call get_petsc_opt(prefix, "-ksp_converged_reason", lconverged_reason, lflg, ierr); call CHKERR(ierr)

      laccept_incomplete_solve = .false.
      call get_petsc_opt('', "-accept_incomplete_solve", laccept_incomplete_solve, lflg, ierr); call CHKERR(ierr)
      call get_petsc_opt(prefix, "-accept_incomplete_solve", laccept_incomplete_solve, lflg, ierr); call CHKERR(ierr)

      lsun_north = sun%yinc .eq. i0
      lsun_east = sun%xinc .eq. i0

      dx = [C%xs, C%xe, i1]
      dy = [C%ys, C%ye, i1]

      lpermute = .true.
      call get_petsc_opt('', "-explicit_edir_permute", lpermute, lflg, ierr); call CHKERR(ierr)
      call get_petsc_opt(prefix, "-explicit_edir_permute", lpermute, lflg, ierr); call CHKERR(ierr)
      if (lpermute) then
        if (lsun_east) dx = [dx(2), dx(1), -dx(3)]
        if (lsun_north) dy = [dy(2), dy(1), -dy(3)]
      end if

      lksp_view = .false.
      call get_petsc_opt(prefix, "-ksp_view", lksp_view, lflg, ierr); call CHKERR(ierr)
      if (solver%myid .eq. 0 .and. lksp_view) then
        print *, '* Using pprts explicit solver for prefix <'//trim(prefix)//'>'
        print *, '  -'//trim(prefix)//'ksp_max_it '//toStr(maxiter)
        print *, '  -'//trim(prefix)//'ksp_atol ', atol
        print *, '  -'//trim(prefix)//'ksp_rtol ', rtol
        print *, '  -'//trim(prefix)//'skip_residual '//toStr(lskip_residual)
        print *, '  -'//trim(prefix)//'accept_incomplete_solve '//toStr(laccept_incomplete_solve)
        print *, '  -'//trim(prefix)//'explicit_edir_permute '//toStr(lpermute)// &
          & ' horizontal-xy-iterator: ['//toStr(dx(3))//', '//toStr(dy(3))//']'
      end if

      allocate (vold, mold=v0)
      call tenstr_cpu_copy_field(size(v0, kind=iintegers), v0, vold)

      ! warm-start ghost from previous solution before the iteration loop
      call exchange_direct_boundary(solver, lsun_north, lsun_east, v0, ierr); call CHKERR(ierr)

      ! 2D open boundaries iterate on the inflow, start with the inflow of the single column solves
      if (solver%lopen_bc .and. solver%lopen_bc_2d) call set_open_bc_inflow(solver, lb, v0)

      do iter = 1, maxiter

        call explicit_edir_forward_sweep(solver, solver%dir2dir, dx, dy, lb, v0)

        call exchange_direct_boundary(solver, lsun_north, lsun_east, v0, ierr); call CHKERR(ierr)

        ! Residual computations
        if (.not. lskip_residual) then
          call tenstr_cpu_update_norm(shape(v0, kind=iintegers), [i0, i0, i1, i1], v0, vold, residual(iter))
          residual(iter) = max(tiny(one), residual(iter))
          call tenstr_cpu_copy_field(size(v0, kind=iintegers), v0, vold)

          call imp_allreduce_mean(solver%comm, residual(iter), residual_mean)
          residual(iter) = residual_mean

          if (residual(1) .le. sqrt(tiny(residual))) then
            rel_residual = 0
          else
            rel_residual = residual(iter) / residual(1)
          end if

          if (solver%myid .eq. 0 .and. lmonitor_residual) then
            print *, trim(prefix)//" iter "//toStr(iter)//' residual', residual_mean, 'rel res', rel_residual
          end if
          solution%dir_ksp_residual_history(min(size(solution%dir_ksp_residual_history, kind=iintegers), iter)) = residual(iter)

          lconverged_atol = residual(iter) .lt. atol
          lconverged_rtol = rel_residual .lt. rtol

          if (lconverged_atol .or. lconverged_rtol) then
            if (solver%myid .eq. 0 .and. lconverged_reason) then
              if (lconverged_atol) then
                print *, trim(prefix)//' solve converged due to CONVERGED_ATOL iterations', iter
              else
                print *, trim(prefix)//' solve converged due to CONVERGED_RTOL iterations', iter
              end if
            end if
            exit
          end if
        else
          solution%dir_ksp_residual_history(min(size(solution%dir_ksp_residual_history, kind=iintegers), iter)) = zero
        end if

        if (iter .eq. maxiter) then
          if (.not. laccept_incomplete_solve) then
            call CHKERR(int(iter, mpiint), trim(prefix)//" did not converge")
          end if
        end if
      end do ! iter

      ! update solution vec
      xg(0:C%dof - 1, C%zs:C%ze, C%xs:C%xe, C%ys:C%ye) => vedir
      x0(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => v0
      xg = x0(:, :, C%xs:C%xe, C%ys:C%ye)
      nullify (xg, x0)
    end associate

    solution%lchanged = .true.
    solution%lWm2_dir = .false.

  end subroutine

  subroutine exchange_direct_boundary(solver, lsun_north, lsun_east, x, ierr)
    class(t_solver), intent(in) :: solver
    logical, intent(in) :: lsun_north, lsun_east
    real(ireals), target, contiguous, intent(inout) :: x(:, :, :, :)
    integer(mpiint), intent(out) :: ierr

    real(ireals), pointer :: x0(:, :, :, :)

    integer(mpiint), parameter :: tag_x = 1, tag_y = 2
    integer(mpiint) :: neigh_s, neigh_r, requests(4), statuses(mpi_status_size, 4)
    integer(iintegers) :: dofstart, dofend

    real(ireals), allocatable :: mpi_send_bfr_x(:, :, :), mpi_send_bfr_y(:, :, :)
    real(ireals), allocatable :: mpi_recv_bfr_x(:, :, :), mpi_recv_bfr_y(:, :, :)

    x0 => null()

    associate ( &
        & C => solver%C_dir)

      ! including the ghost rows/columns, with open boundaries they hold the ghost cells outside of the sunward edges
      allocate (mpi_send_bfr_x(solver%dirside%dof, C%zm, C%gys:C%gye), mpi_recv_bfr_x(solver%dirside%dof, C%zm, C%gys:C%gye))
      allocate (mpi_send_bfr_y(solver%dirside%dof, C%zm, C%gxs:C%gxe), mpi_recv_bfr_y(solver%dirside%dof, C%zm, C%gxs:C%gxe))

      x0(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => x

      ! Boundary exchanges
      ! x direction scatters
      dofstart = solver%dirtop%dof
      dofend = -1 + solver%dirtop%dof + solver%dirside%dof
      if (lsun_east) then
        if (solver%lopen_bc_x .and. C%xs .eq. i0) then
          mpi_send_bfr_x = 0
        else
          mpi_send_bfr_x = x0(dofstart:dofend, :, C%xs, C%gys:C%gye)
        end if
        neigh_s = int(C%neighbors(10), mpiint) ! neigh west
        neigh_r = int(C%neighbors(16), mpiint) ! neigh east
      else
        if (solver%lopen_bc_x .and. C%xe + 1 .eq. C%glob_xm) then
          mpi_send_bfr_x = 0
        else
          mpi_send_bfr_x = x0(dofstart:dofend, :, C%xe + 1, C%gys:C%gye)
        end if
        neigh_s = int(C%neighbors(16), mpiint) ! neigh east
        neigh_r = int(C%neighbors(10), mpiint) ! neigh west
      end if
      call MPI_Irecv(mpi_recv_bfr_x, size(mpi_recv_bfr_x, kind=mpiint), &
        & imp_ireals, neigh_r, tag_x, solver%comm, requests(1), ierr); call CHKERR(ierr)
      call MPI_Isend(mpi_send_bfr_x, size(mpi_send_bfr_x, kind=mpiint), &
        & imp_ireals, neigh_s, tag_x, solver%comm, requests(2), ierr); call CHKERR(ierr)

      ! y direction scatters
      dofstart = solver%dirtop%dof + solver%dirside%dof
      dofend = -1 + solver%dirtop%dof + solver%dirside%dof * 2
      if (lsun_north) then
        if (solver%lopen_bc_y .and. C%ys .eq. i0) then
          mpi_send_bfr_y = 0
        else
          mpi_send_bfr_y = x0(dofstart:dofend, :, C%gxs:C%gxe, C%ys)
        end if
        neigh_s = int(C%neighbors(4), mpiint) ! neigh south
        neigh_r = int(C%neighbors(22), mpiint) ! neigh north
      else
        if (solver%lopen_bc_y .and. C%ye + 1 .eq. C%glob_ym) then
          mpi_send_bfr_y = 0
        else
          mpi_send_bfr_y = x0(dofstart:dofend, :, C%gxs:C%gxe, C%ye + 1)
        end if
        neigh_s = int(C%neighbors(22), mpiint) ! neigh north
        neigh_r = int(C%neighbors(4), mpiint) ! neigh south
      end if
      call MPI_Irecv(mpi_recv_bfr_y, size(mpi_recv_bfr_y, kind=mpiint), &
        & imp_ireals, neigh_r, tag_y, solver%comm, requests(3), ierr); call CHKERR(ierr)
      call MPI_Isend(mpi_send_bfr_y, size(mpi_send_bfr_y, kind=mpiint), &
        & imp_ireals, neigh_s, tag_y, solver%comm, requests(4), ierr); call CHKERR(ierr)

      call MPI_Waitall(4_mpiint, requests, statuses, ierr); call CHKERR(ierr)

      dofstart = solver%dirtop%dof
      dofend = -1 + solver%dirtop%dof + solver%dirside%dof
      ! with open boundaries, the inflow face at the domain edge holds the boundary condition, dont overwrite it.
      ! With -pprts_open_bc_2d, the ghost cells outside of the domain edge set it in the sweep
      if (lsun_east) then
        if (.not. (solver%lopen_bc_x .and. C%xe + 1 .eq. C%glob_xm)) then
          x0(dofstart:dofend, :, C%xe + 1, C%gys:C%gye) = mpi_recv_bfr_x
        end if
      else
        if (.not. (solver%lopen_bc_x .and. C%xs .eq. i0)) then
          x0(dofstart:dofend, :, C%xs, C%gys:C%gye) = mpi_recv_bfr_x
        end if
      end if

      dofstart = solver%dirtop%dof + solver%dirside%dof
      dofend = -1 + solver%dirtop%dof + solver%dirside%dof * 2
      if (lsun_north) then
        if (.not. (solver%lopen_bc_y .and. C%ye + 1 .eq. C%glob_ym)) then
          x0(dofstart:dofend, :, C%gxs:C%gxe, C%ye + 1) = mpi_recv_bfr_y
        end if
      else
        if (.not. (solver%lopen_bc_y .and. C%ys .eq. i0)) then
          x0(dofstart:dofend, :, C%gxs:C%gxe, C%ys) = mpi_recv_bfr_y
        end if
      end if
      nullify (x0)
    end associate
    ierr = 0
  end subroutine

  !> @brief copy the inflow at the sunward open domain edges from the source term b into x
  subroutine set_open_bc_inflow(solver, b, x)
    class(t_solver), intent(in) :: solver
    real(ireals), target, contiguous, intent(in) :: b(:, :, :, :)
    real(ireals), target, contiguous, intent(inout) :: x(:, :, :, :)

    real(ireals), pointer :: x0(:, :, :, :), xb(:, :, :, :)
    logical :: lsun_north, lsun_east

    associate ( &
        & C => solver%C_dir, &
        & xinc => solver%sun%xinc, &
        & yinc => solver%sun%yinc)

      x0(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => x
      xb(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => b

      lsun_north = yinc .eq. i0
      lsun_east = xinc .eq. i0

      if (solver%lopen_bc_y .and. lsun_north .and. C%ye + 1 .eq. C%glob_ym) then
        x0(solver%dirtop%dof + solver%dirside%dof:C%dof - 1, :, C%xs:C%xe, C%ye + 1) = &
          & xb(solver%dirtop%dof + solver%dirside%dof:C%dof - 1, :, C%xs:C%xe, C%ye + 1)
      end if
      if (solver%lopen_bc_y .and. .not. lsun_north .and. C%ys .eq. i0) then
        x0(solver%dirtop%dof + solver%dirside%dof:C%dof - 1, :, C%xs:C%xe, C%ys) = &
          & xb(solver%dirtop%dof + solver%dirside%dof:C%dof - 1, :, C%xs:C%xe, C%ys)
      end if
      if (solver%lopen_bc_x .and. lsun_east .and. C%xe + 1 .eq. C%glob_xm) then
        x0(solver%dirtop%dof:solver%dirtop%dof + solver%dirside%dof - 1, :, C%xe + 1, C%ys:C%ye) = &
          & xb(solver%dirtop%dof:solver%dirtop%dof + solver%dirside%dof - 1, :, C%xe + 1, C%ys:C%ye)
      end if
      if (solver%lopen_bc_x .and. .not. lsun_east .and. C%xs .eq. i0) then
        x0(solver%dirtop%dof:solver%dirtop%dof + solver%dirside%dof - 1, :, C%xs, C%ys:C%ye) = &
          & xb(solver%dirtop%dof:solver%dirtop%dof + solver%dirside%dof - 1, :, C%xs, C%ys:C%ye)
      end if
      nullify (x0, xb)
    end associate
  end subroutine

  subroutine explicit_edir_forward_sweep(solver, coeffs, dx, dy, b, x)
    class(t_solver), intent(in) :: solver
    real(ireals), contiguous, intent(in) :: coeffs(:, :, :, :)
    integer(iintegers), dimension(3), intent(in) :: dx, dy ! start, end, increment for each dimension
    real(ireals), target, contiguous, intent(in) :: b(:, :, :, :)
    real(ireals), target, contiguous, intent(inout) :: x(:, :, :, :)

    real(ireals), pointer :: x0(:, :, :, :), xb(:, :, :, :)

    integer(iintegers) :: i, j, k
    logical :: lghost_x, lghost_y, lghost_corner
    integer(iintegers) :: ig, jg, ie, je

    x0 => null()
    xb => null()

    associate ( &
        & atm => solver%atm, &
        & C => solver%C_dir, &
        & xinc => solver%sun%xinc, &
        & yinc => solver%sun%yinc)

      x0(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => x
      xb(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => b

      x0(0:solver%dirtop%dof - 1, C%zs, C%xs:C%xe, C%ys:C%ye) = xb(0:solver%dirtop%dof - 1, C%zs, C%xs:C%xe, C%ys:C%ye)

      if (solver%lopen_bc .and. .not. solver%lopen_bc_2d) call set_open_bc_inflow(solver, b, x)
      nullify (xb)

      ! ghost cells outside of the sunward open domain edges
      lghost_x = solver%lopen_bc_2d .and. allocated(solver%dir2dir_ghost_x)
      lghost_y = solver%lopen_bc_2d .and. allocated(solver%dir2dir_ghost_y)
      ig = merge(C%xs - 1, C%xe + 1, xinc .eq. i1) ! ghost column
      jg = merge(C%ys - 1, C%ye + 1, yinc .eq. i1) ! ghost row
      ie = merge(C%xs, C%xe, xinc .eq. i1) ! edge column next to it
      je = merge(C%ys, C%ye, yinc .eq. i1)
      lghost_corner = solver%lopen_bc_2d .and. allocated(solver%dir2dir_ghost_corner)
      if (lghost_x) x0(0:solver%dirtop%dof - 1, C%zs, ig, C%ys:C%ye) = x0(0:solver%dirtop%dof - 1, C%zs, ie, C%ys:C%ye)
      if (lghost_y) x0(0:solver%dirtop%dof - 1, C%zs, C%xs:C%xe, jg) = x0(0:solver%dirtop%dof - 1, C%zs, C%xs:C%xe, je)
      if (lghost_corner) x0(0:solver%dirtop%dof - 1, C%zs, ig, jg) = x0(0:solver%dirtop%dof - 1, C%zs, ie, je)

      ! the ghost columns do not depend on the domain, i.e. we can update them first
      do k = C%zs, C%ze - 1
        if (.not. (lghost_x .or. lghost_y .or. lghost_corner)) exit
        if (atm%l1d(atmk(atm, k))) then
          if (lghost_x) then
            do j = C%ys, C%ye
              x0(0:solver%dirtop%dof - 1, k + i1, ig, j) = x0(0:solver%dirtop%dof - 1, k, ig, j) * atm%a33(atmk(atm, k), ie, j)
            end do
          end if
          if (lghost_y) then
            do i = C%xs, C%xe
              x0(0:solver%dirtop%dof - 1, k + i1, i, jg) = x0(0:solver%dirtop%dof - 1, k, i, jg) * atm%a33(atmk(atm, k), i, je)
            end do
          end if
          if (lghost_corner) then
            x0(0:solver%dirtop%dof - 1, k + i1, ig, jg) = x0(0:solver%dirtop%dof - 1, k, ig, jg) * atm%a33(atmk(atm, k), ie, je)
          end if
        else
          ! the ghost cells: zero gradient across the domain edge, i.e. what enters a ghost cell from the outside
          ! is what leaves it towards the domain. Along the edge, they see their neighbours,
          ! in the sunward corner of the domain this is the corner ghost cell
          if (lghost_corner) then
            call ghost_cell(solver, solver%dir2dir_ghost_corner(:, k), x0, k, ig, jg, ig + xinc, jg + yinc)
          end if
          if (lghost_x) then
            do j = dy(1), dy(2), dy(3)
              call ghost_cell(solver, solver%dir2dir_ghost_x(:, k, j), x0, k, ig, j, ig + xinc, j + 1 - yinc)
            end do
          end if
          if (lghost_y) then
            do i = dx(1), dx(2), dx(3)
              call ghost_cell(solver, solver%dir2dir_ghost_y(:, k, i), x0, k, i, jg, i + 1 - xinc, jg + yinc)
            end do
          end if
        end if
      end do

      call edir_sweep(solver, dx, dy, coeffs, x)
      nullify (x0)
    end associate

  end subroutine

  !> @brief transport through a ghost cell i,j of the explicit direct sweep
  !> @details side inflow is read from faces ix (x) and iy (y). If a face is also the outflow face of the ghost cell
  !> (zero gradient across a domain edge), inflow and outflow are equal and we solve for them directly
  subroutine ghost_cell(solver, coeff, x0, k, i, j, ix, iy)
    class(t_solver), intent(in) :: solver
    real(ireals), intent(in) :: coeff(:)
    real(ireals), intent(inout) :: x0(0:, solver%C_dir%zs:, solver%C_dir%gxs:, solver%C_dir%gys:)
    integer(iintegers), intent(in) :: k, i, j, ix, iy

    real(ireals) :: c(solver%C_dir%dof, solver%C_dir%dof) ! dim(src, dst)
    real(ireals) :: xin(solver%C_dir%dof), xout(solver%C_dir%dof)
    real(ireals), allocatable :: A(:, :), rhs(:)
    logical :: lself(solver%C_dir%dof)
    integer(iintegers), allocatable :: idx(:)
    integer(iintegers) :: ntop, nside, dof, xinc, yinc, n, m, p, q

    ntop = solver%dirtop%dof
    nside = solver%dirside%dof
    dof = solver%C_dir%dof
    xinc = solver%sun%xinc
    yinc = solver%sun%yinc
    c = reshape(coeff, [dof, dof])

    lself = .false.
    lself(ntop + 1:ntop + nside) = ix .eq. i + xinc
    lself(ntop + nside + 1:dof) = iy .eq. j + yinc

    xin(1:ntop) = x0(0:ntop - 1, k, i, j)
    xin(ntop + 1:ntop + nside) = x0(ntop:ntop + nside - 1, k, ix, j)
    xin(ntop + nside + 1:dof) = x0(ntop + nside:dof - 1, k, i, iy)

    if (any(lself)) then
      ! outflow of the self coupled streams: (I - C_ss^T) o_s = C_ns^T x_n
      idx = pack([(m, m=1, dof)], lself)
      n = size(idx)
      allocate (A(n, n), rhs(n))
      do p = 1, n
        rhs(p) = zero
        do m = 1, dof
          if (.not. lself(m)) rhs(p) = rhs(p) + xin(m) * c(m, idx(p))
        end do
        do q = 1, n
          A(p, q) = -c(idx(q), idx(p))
        end do
        A(p, p) = A(p, p) + one
      end do
      call solve_small(A, rhs)
      xin(idx) = rhs
    end if

    xout = matmul(xin, c)
    x0(0:ntop - 1, k + i1, i, j) = xout(1:ntop)
    x0(ntop:ntop + nside - 1, k, i + xinc, j) = xout(ntop + 1:ntop + nside)
    x0(ntop + nside:dof - 1, k, i, j + yinc) = xout(ntop + nside + 1:dof)
  contains
    !> gaussian elimination, the system is diagonally dominant
    subroutine solve_small(A, b)
      real(ireals), intent(inout) :: A(:, :), b(:)
      integer(iintegers) :: r, s
      real(ireals) :: f
      do r = 1, size(b)
        do s = r + 1, size(b)
          f = A(s, r) / A(r, r)
          A(s, r:) = A(s, r:) - f * A(r, r:)
          b(s) = b(s) - f * b(r)
        end do
      end do
      do r = size(b), 1, -1
        b(r) = (b(r) - dot_product(A(r, r + 1:), b(r + 1:))) / A(r, r)
      end do
    end subroutine
  end subroutine

  subroutine explicit_ediff(solver, prefix, vb, vediff, solution, ierr)
    class(t_solver), intent(inout) :: solver
    character(len=*), intent(in) :: prefix
    real(ireals), target, intent(in) :: vb(:, :, :, :)
    real(ireals), target, contiguous, intent(inout) :: vediff(:, :, :, :) ! (0:dof-1, zs:ze, xs:xe, ys:ye)
    type(t_state_container), target, intent(inout) :: solution
    integer(mpiint), intent(out) :: ierr

    real(ireals), pointer, dimension(:, :, :, :) :: x0, xg
    real(ireals), allocatable, target :: lvb(:, :, :, :), v0(:, :, :, :)

    integer(iintegers) :: iter, isub, maxiter, sub_iter, maxit_ignore

    real(ireals), allocatable :: residual(:)
    real(ireals) :: residual_mean, rel_residual, atol, rtol, atol_default, rtol_default

    integer(iintegers), parameter :: default_max_it = 10000
    real(ireals) :: ignore_max_it ! Ignore max iter setting if time is less

    logical :: lksp_view, lcomplete_initial_run
    logical :: lskip_residual, lmonitor_residual, lconverged_atol, lconverged_rtol, lflg
    logical :: laccept_incomplete_solve, lconverged_reason

    logical :: lomega_set, ladaptive_omega, lomega_frozen
    real(ireals) :: omega, omega_adaptive, omega_increment, omega_min, omega_max, omega_stagnation
    real(ireals) :: omega_dir, omega_step, omega_save, log_rate, log_rate_prev
    real(ireals) :: best_residual_solve
    integer(iintegers) :: iter_at_best
    integer(iintegers), parameter :: stagnation_window = 50
    logical :: ldivergence_guard
    real(ireals) :: divergence_factor, omega_diverged
    integer(iintegers) :: ndivergences
    integer(iintegers), parameter :: max_divergences = 4
    character(len=default_str_len) :: ksp_type
    integer(iintegers) :: niter_bcgs, ncolors
    logical :: lgpu
    type(t_sor) :: sor
    real(ireals), pointer, contiguous, dimension(:, :, :, :) :: x, xold, b ! fields on the CPU or GPU, see sor_put_field

    x0 => null()
    xg => null()
    ierr = 0

    associate ( &
        & atm => solver%atm, &
        & C => solver%C_diff)

      maxiter = default_max_it
      call get_petsc_opt(prefix, "-ksp_max_it", maxiter, lflg, ierr); call CHKERR(ierr)

      lskip_residual = .false.
      call get_petsc_opt(prefix, "-ksp_skip_residual", lskip_residual, lflg, ierr); call CHKERR(ierr)

      ignore_max_it = -huge(ignore_max_it)
      call get_petsc_opt(prefix, "-ksp_ignore_max_it", ignore_max_it, lflg, ierr); call CHKERR(ierr)
      if (solution%time(1) .lt. ignore_max_it) then
        maxiter = default_max_it + 1
        lskip_residual = .false.
      end if

      call determine_ksp_tolerances(C, atm%unconstrained_fraction, &
        & rtol_default, atol_default, maxit_ignore)
      rtol = rtol_default
      atol = atol_default
      call get_petsc_opt(prefix, "-ksp_rtol", rtol, lflg, ierr); call CHKERR(ierr)
      call get_petsc_opt(prefix, "-ksp_atol", atol, lflg, ierr); call CHKERR(ierr)

      laccept_incomplete_solve = .false.
      call get_petsc_opt('', "-accept_incomplete_solve", laccept_incomplete_solve, lflg, ierr); call CHKERR(ierr)
      call get_petsc_opt(prefix, "-accept_incomplete_solve", laccept_incomplete_solve, lflg, ierr); call CHKERR(ierr)

      omega = 1
      call get_petsc_opt(prefix, "-pc_sor_omega", omega, lomega_set, ierr); call CHKERR(ierr)
      omega_adaptive = omega
      ladaptive_omega = .true.
      call get_petsc_opt(prefix, "-pc_sor_omega_adaptive", ladaptive_omega, lflg, ierr); call CHKERR(ierr)
      omega_increment = .1_ireals
      call get_petsc_opt(prefix, "-pc_sor_omega_increment", omega_increment, lflg, ierr); call CHKERR(ierr)
      omega_min = 1._ireals
      call get_petsc_opt(prefix, "-pc_sor_omega_min", omega_min, lflg, ierr); call CHKERR(ierr)
      omega_max = 1.25_ireals
      call get_petsc_opt(prefix, "-pc_sor_omega_max", omega_max, lflg, ierr); call CHKERR(ierr)
      omega_stagnation = 0.5_ireals
      call get_petsc_opt(prefix, "-pc_sor_omega_stagnation", omega_stagnation, lflg, ierr); call CHKERR(ierr)
      ldivergence_guard = .true.
      call get_petsc_opt(prefix, "-pc_sor_divergence_guard", ldivergence_guard, lflg, ierr); call CHKERR(ierr)
      divergence_factor = 1e2_ireals
      call get_petsc_opt(prefix, "-pc_sor_divergence_factor", divergence_factor, lflg, ierr); call CHKERR(ierr)
      omega_diverged = 0.8_ireals
      call get_petsc_opt(prefix, "-pc_sor_omega_diverged", omega_diverged, lflg, ierr); call CHKERR(ierr)
      ndivergences = 0
      omega_dir = 1._ireals
      omega_step = omega_increment * 0.5_ireals
      log_rate_prev = 0._ireals
      if (ladaptive_omega .and. solution%diff_sor_omega .gt. zero) then
        omega_adaptive = solution%diff_sor_omega ! warm-start from previous solve for this g-point
      end if
      omega_save = omega_adaptive
      best_residual_solve = huge(best_residual_solve)
      iter_at_best = 1
      lomega_frozen = .false.

      lcomplete_initial_run = .true.
      call get_petsc_opt(prefix, "-ksp_complete_initial_run", lcomplete_initial_run, lflg, ierr); call CHKERR(ierr)
      if (lcomplete_initial_run .and. (solution%diff_ksp_residual_history(1) .lt. 0)) then
        maxiter = default_max_it + 2
        lskip_residual = .false.
        laccept_incomplete_solve = .false.
        rtol = min(rtol, rtol_default)
        atol = min(atol, atol_default)
      end if

      allocate (residual(maxiter))
      sub_iter = 1
      call get_petsc_opt(prefix, "-pc_sub_it", sub_iter, lflg, ierr); call CHKERR(ierr)

      lmonitor_residual = .false.
      call get_petsc_opt(prefix, "-ksp_monitor", lmonitor_residual, lflg, ierr); call CHKERR(ierr)
      if (.not. lmonitor_residual) then
        call get_petsc_opt(prefix, "-ksp_monitor_true_residual", lmonitor_residual, lflg, ierr); call CHKERR(ierr)
      end if

      lconverged_reason = lmonitor_residual
      call get_petsc_opt(prefix, "-ksp_converged_reason", lconverged_reason, lflg, ierr); call CHKERR(ierr)

      lksp_view = .false.
      call get_petsc_opt(prefix, "-ksp_view", lksp_view, lflg, ierr); call CHKERR(ierr)
      if (solver%myid .eq. 0 .and. lksp_view) then
        print *, '* Using pprts explicit solver for prefix <'//trim(prefix)//'>'
        print *, '  -'//trim(prefix)//'ksp_max_it '//toStr(maxiter)
        print *, '  -'//trim(prefix)//'pc_sub_it '//toStr(sub_iter)
        print *, '  -'//trim(prefix)//'ksp_atol ', atol
        print *, '  -'//trim(prefix)//'ksp_rtol ', rtol
        print *, '  -'//trim(prefix)//'pc_sor_omega '//toStr(omega)
        print *, '  -'//trim(prefix)//'skip_residual '//toStr(lskip_residual)
        print *, '  -'//trim(prefix)//'accept_incomplete_solve '//toStr(laccept_incomplete_solve)
      end if

      allocate (v0(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye)); v0 = zero
      v0(:, :, C%xs:C%xe, C%ys:C%ye) = vediff
      ! warm-start ghost from previous solution
      call fill_ghost(solver%comm, C, v0, ierr); call CHKERR(ierr)

      allocate (lvb(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye)); lvb = zero
      lvb(:, :, C%xs:C%xe, C%ys:C%ye) = vb
      ! RHS ghost cells are used by the sweep for incoming diffuse at boundaries
      call fill_ghost(solver%comm, C, lvb, ierr); call CHKERR(ierr)

      ! -<prefix>ksp_type bcgs: BiCGStab, any other type (e.g. one meant for the PETSc solvers): SOR
      ! -<prefix>initial_ksp_type: the same, but only for the first solve of a solution, i.e. without a previous one.
      ! The first solve is done with BiCGStab unless -<prefix>ksp_type is set,
      ! warm restarts with loose tolerances are cheaper with SOR
      ! -<prefix>explicit_gpu: SOR on the GPU, also for the first solve.
      ! BiCGStab only runs on the CPU, i.e. solves that explicitly ask for it are done there
      lgpu = .false.
      call get_petsc_opt(prefix, "-explicit_gpu", lgpu, lflg, ierr); call CHKERR(ierr)
      ksp_type = 'richardson'
      call get_petsc_opt(prefix, "-ksp_type", ksp_type, lflg, ierr); call CHKERR(ierr)
      if (solution%diff_ksp_residual_history(1) .lt. 0) then
        if (.not. lflg .and. .not. lgpu) ksp_type = 'bcgs'
        call get_petsc_opt(prefix, "-initial_ksp_type", ksp_type, lflg, ierr); call CHKERR(ierr)
      end if
      if (trim(ksp_type) .eq. 'bcgs') lgpu = .false.
      ! -<prefix>pc_sor_colors: order of the columns in a sweep, 1: one after the other, 2: checkerboard
      ! 2 on the GPU and with several threads: it needs more iterations, but each sweep has only two parallel loops
      call tenstr_cpu_max_threads(ncolors)
      ncolors = merge(2_iintegers, i1, lgpu .or. ncolors .gt. 1)
      call get_petsc_opt(prefix, "-pc_sor_colors", ncolors, lflg, ierr); call CHKERR(ierr)
      if (ncolors .lt. 1 .or. ncolors .gt. 2) &
        & call CHKERR(1_mpiint, '-'//trim(prefix)//'pc_sor_colors has to be 1 or 2, not '//toStr(ncolors))

      call sor_init(solver, lgpu, ncolors, sor)
      call ts_log_begin(solver%logs%gpu_put_fields, ierr); call CHKERR(ierr)
      call sor_put_field(sor, v0, x)
      call sor_put_field(sor, lvb, b)
      call ts_log_end(solver%logs%gpu_put_fields, ierr); call CHKERR(ierr)
      call exchange_boundary() ! sets the inflow at open boundaries

      if (trim(ksp_type) .eq. 'bcgs') then
        call explicit_ediff_bicgstab(solver, sor, prefix, b, x, rtol, atol, maxiter, &
          & lmonitor_residual, lconverged_reason, laccept_incomplete_solve, solution, niter_bcgs, ierr)
        call CHKERR(ierr)
        solution%Niter_diff = niter_bcgs
      else
        call sor_alloc_field(sor, xold) ! previous iterate
        call sor_copy(sor, x, xold)
      end if

      sorloop: do iter = 1, maxiter
        if (trim(ksp_type) .eq. 'bcgs') exit sorloop
        call ts_log_begin(solver%logs%ediff_sweep, ierr); call CHKERR(ierr)
        do isub = 1, sub_iter
          call sor_sweep(sor, modulo(iter + isub, 2_iintegers) .eq. 0, omega_adaptive, b, x)
        end do
        call ts_log_end(solver%logs%ediff_sweep, ierr); call CHKERR(ierr)

        call exchange_boundary()

        ! Residual computations
        if (.not. lskip_residual) then
          call ts_log_begin(solver%logs%ediff_norm, ierr); call CHKERR(ierr)
          residual(iter) = sor_update_norm(sor, x, xold)
          call imp_allreduce_mean(solver%comm, residual(iter), residual_mean)
          call ts_log_end(solver%logs%ediff_norm, ierr); call CHKERR(ierr)
          residual(iter) = residual_mean

          ! Divergence guard: the iterate before this sweep is still in xold, i.e. we can restore it.
          ! If the update blew up (non-finite or far above the best update so far), go back one iteration and continue
          ! with a fixed, under-relaxed omega; if it diverges again, halve omega. The negated comparison is also true for NaN.
          if (ldivergence_guard .and. iter .ge. 2) then
            if (.not. (residual(iter) .le. divergence_factor * best_residual_solve)) then
              ndivergences = ndivergences + 1
              if (ndivergences .gt. max_divergences) then
                call CHKERR(1_mpiint, trim(prefix)//' diverged '//toStr(ndivergences)//' times, last omega '// &
                  & toStr(omega_adaptive)//' (switch off the guard with -'//trim(prefix)//'pc_sor_divergence_guard 0)')
              end if
              call sor_copy(sor, xold, x)
              omega_adaptive = min(omega_adaptive, omega_diverged) * 0.5_ireals**(ndivergences - 1)
              omega_save = omega_adaptive
              lomega_frozen = .true.
              if (solver%myid .eq. 0 .and. lmonitor_residual) then
                print *, trim(prefix), ' iter ', toStr(iter), ' diverged (residual', residual(iter), &
                  & '), restored previous iterate, continue with fixed omega', omega_adaptive
              end if
              residual(iter) = residual(iter - 1)
              residual_mean = residual(iter)
            end if
          end if

          call ts_log_begin(solver%logs%ediff_norm, ierr); call CHKERR(ierr)
          call sor_copy(sor, x, xold)
          call ts_log_end(solver%logs%ediff_norm, ierr); call CHKERR(ierr)

          if (residual(1) .le. sqrt(tiny(residual))) then
            rel_residual = 0
          else
            rel_residual = residual(iter) / residual(1)
          end if

          if (solver%myid .eq. 0 .and. lmonitor_residual) then
            print *, trim(prefix), ' iter ', toStr(iter), &
              & ' residual', residual_mean, &
              & 'rel res', rel_residual, &
              & 'omega', omega_adaptive
          end if
          solution%diff_ksp_residual_history(min(size(solution%diff_ksp_residual_history, kind=iintegers), iter)) = residual(iter)

          lconverged_atol = residual(iter) .lt. atol
          lconverged_rtol = rel_residual .lt. rtol

          if (lconverged_atol .or. lconverged_rtol) then
            if (solver%myid .eq. 0 .and. lconverged_reason) then
              if (lconverged_atol) then
                print *, trim(prefix)//' solve converged due to CONVERGED_ATOL iterations', iter
              else
                print *, trim(prefix)//' solve converged due to CONVERGED_RTOL iterations', iter
              end if
            end if
            exit sorloop
          end if

          if (residual(iter) .lt. best_residual_solve) then
            best_residual_solve = residual(iter)
            iter_at_best = iter
          end if

          if (ladaptive_omega .and. iter .ge. 3) then
            ! Stagnation guard: if no new best for stagnation_window iters while omega > 1,
            ! under-relax (omega < 1) for the rest of the solve to escape a limit cycle
            if (.not. lomega_frozen &
              & .and. omega_adaptive .gt. omega_min &
              & .and. (iter - iter_at_best) .gt. stagnation_window) then
              omega_adaptive = omega_stagnation
              omega_save = omega_adaptive
              lomega_frozen = .true.
            end if
            if (.not. lomega_frozen) then
              if (residual(iter) .gt. zero .and. residual(iter - 2) .gt. zero) then
                log_rate = 0.5_ireals * log(residual(iter) / residual(iter - 2))
                if (log_rate .lt. log_rate_prev) then
                  omega_step = min(omega_step * 1.3_ireals, omega_max - omega_min)
                else
                  omega_dir = -omega_dir
                  omega_step = max(omega_step * 0.5_ireals, 0.01_ireals)
                end if
                log_rate_prev = log_rate
                omega_adaptive = min(max(omega_adaptive + omega_dir * omega_step, omega_min), omega_max)
                omega_save = omega_adaptive
              end if
            end if
          end if

        else
          solution%diff_ksp_residual_history(min(size(solution%diff_ksp_residual_history, kind=iintegers), iter)) = zero
        end if

        if (iter .eq. maxiter) then
          if (.not. laccept_incomplete_solve) then
            call CHKERR(int(iter, mpiint), trim(prefix)//" did not converge")
          end if
        end if
      end do sorloop
      if (trim(ksp_type) .ne. 'bcgs') solution%Niter_diff = min(iter, maxiter)

      call ts_log_begin(solver%logs%gpu_get_fields, ierr); call CHKERR(ierr)
      call sor_get_field(sor, x, .true.)
      call sor_get_field(sor, b, .false.)
      if (trim(ksp_type) .ne. 'bcgs') call sor_free_field(sor, xold)
      call ts_log_end(solver%logs%gpu_get_fields, ierr); call CHKERR(ierr)
      call sor_destroy(sor)

      if (ladaptive_omega) solution%diff_sor_omega = omega_save

      xg(0:C%dof - 1, C%zs:C%ze, C%xs:C%xe, C%ys:C%ye) => vediff
      x0(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => v0

      ! update solution vec
      xg = x0(:, :, C%xs:C%xe, C%ys:C%ye)

      ! keep the fluxes through the east/north open boundary, they live on a ghost face and are not part of ediff.
      ! A periodic halo exchange would replace them with the fluxes through the opposite edge
      if (allocated(solution%ediff_open_bc_x)) deallocate (solution%ediff_open_bc_x)
      if (allocated(solution%ediff_open_bc_y)) deallocate (solution%ediff_open_bc_y)
      if (solver%lopen_bc_x .and. C%xe + 1 .eq. C%glob_xm) then
        allocate (solution%ediff_open_bc_x(0:C%dof - 1, C%zs:C%ze, C%ys:C%ye), source=x0(:, :, C%xe + 1, C%ys:C%ye))
      end if
      if (solver%lopen_bc_y .and. C%ye + 1 .eq. C%glob_ym) then
        allocate (solution%ediff_open_bc_y(0:C%dof - 1, C%zs:C%ze, C%xs:C%xe), source=x0(:, :, C%xs:C%xe, C%ye + 1))
      end if

      nullify (xg, x0)
      deallocate (v0, lvb)
    end associate

    solution%lchanged = .true.
    solution%lWm2_diff = .false.

  contains

    subroutine exchange_boundary()
      call ts_log_begin(solver%logs%ediff_exchange, ierr); call CHKERR(ierr)
      call sor_exchange(solver, sor, x, ierr); call CHKERR(ierr)
      call ts_log_end(solver%logs%ediff_exchange, ierr); call CHKERR(ierr)
    end subroutine
  end subroutine

  !> @brief BiCGStab acceleration of the SOR iteration for the diffuse system
  !> @details One SOR iteration (ghost columns at open boundaries, pc_sor_its sweeps with alternating directions and
  !> fixed omega, halo exchange and zero gradient open boundaries) is an affine map phi(x) = G x + c; its fixed point,
  !> the SOR solution, solves (1 - G) x = c, which we solve with BiCGStab, i.e. BiCGStab left-preconditioned with SOR.
  !> The operator reuses the SOR code, so all boundary conditions are the same as for the SOR solver.
  !> The residual c - (1 - G) x = phi(x) - x is the SOR update, convergence is checked relative to the initial one.
  !> Vectors carry the same ghost cells as x; inner products run over the owned entries and over the ghost cells at
  !> open domain edges, which hold unknowns that no other rank owns. Needs six additional diffuse vectors.
  !> Used for the first solve of a solution by default (unless -<prefix>ksp_type is set) and with -<prefix>ksp_type bcgs;
  !> -<prefix>initial_ksp_type richardson keeps SOR for the first solve as well.
  !> -<prefix>pc_sor_its (default 8), -<prefix>pc_sor_omega (default 1)
  !> One iteration costs 2 * pc_sor_its SOR sweeps, plus pc_sor_its for the initial residual.
  subroutine explicit_ediff_bicgstab(solver, sor, prefix, b, x, rtol, atol, maxiter, &
      & lmonitor_residual, lconverged_reason, laccept_incomplete_solve, solution, niter, ierr)
    class(t_solver), intent(inout) :: solver
    type(t_sor), intent(in) :: sor
    character(len=*), intent(in) :: prefix
    real(ireals), contiguous, intent(in) :: b(:, :, :, :)
    real(ireals), contiguous, intent(inout) :: x(:, :, :, :)
    real(ireals), intent(in) :: rtol, atol
    integer(iintegers), intent(in) :: maxiter
    logical, intent(in) :: lmonitor_residual, lconverged_reason, laccept_incomplete_solve
    type(t_state_container), intent(inout) :: solution
    integer(iintegers), intent(out) :: niter
    integer(mpiint), intent(out) :: ierr

    real(ireals), allocatable, dimension(:, :, :, :) :: r, rhat, p, v, t, b0
    real(ireals) :: alpha, beta, omg, rho, rho_old, omega_pc
    real(ireals) :: rnorm, rnorm0
    real(ireal_dp) :: dots(3)
    integer(iintegers) :: iter, pc_its, nhist
    logical :: lflg, lconverged

    ierr = 0
    pc_its = 8
    call get_petsc_opt(prefix, "-pc_sor_its", pc_its, lflg, ierr); call CHKERR(ierr)
    omega_pc = 1
    call get_petsc_opt(prefix, "-pc_sor_omega", omega_pc, lflg, ierr); call CHKERR(ierr)
    nhist = size(solution%diff_ksp_residual_history, kind=iintegers)

    allocate (r, rhat, p, v, t, mold=x)
    allocate (b0, mold=x); b0 = zero

    ! r = phi(x) - x
    call sor_copy(sor, x, r)
    call sor_iteration(b, r)
    call sor_axpby(sor, -one, x, one, r)
    call sor_copy(sor, r, rhat)
    call sor_copy(sor, b0, p)
    call sor_copy(sor, b0, v)
    alpha = one
    omg = one
    rho_old = one

    dots(1:2) = [sor_dot(solver, sor, r, r), sor_dot(solver, sor, rhat, r)]
    call allreduce_dots(dots(1:2))
    rnorm0 = real(sqrt(dots(1)), ireals)
    rnorm = rnorm0
    rho = real(dots(2), ireals)
    lconverged = rnorm0 .lt. atol .or. rnorm0 .le. sqrt(tiny(rnorm0))

    if (solver%myid .eq. 0 .and. lmonitor_residual) then
      print *, trim(prefix), ' bcgs iter 0 residual', rnorm0, ' pc_sor_its', pc_its, ' omega', omega_pc
    end if

    iter = 0
    do while (.not. lconverged)
      iter = iter + 1
      if (iter .gt. maxiter) then
        if (.not. laccept_incomplete_solve) call CHKERR(int(iter, mpiint), trim(prefix)//" bcgs did not converge")
        exit
      end if

      if (abs(rho) .le. tiny(rho)) then ! breakdown: restart with the current residual as shadow residual
        call sor_copy(sor, r, rhat)
        call sor_copy(sor, b0, p)
        call sor_copy(sor, b0, v)
        dots(1) = sor_dot(solver, sor, r, r)
        call allreduce_dots(dots(1:1))
        rho = real(dots(1), ireals)
        alpha = one; omg = one; rho_old = one
        if (solver%myid .eq. 0 .and. lmonitor_residual) print *, trim(prefix), ' bcgs iter', iter, ' restart'
      end if

      beta = (rho / rho_old) * (alpha / omg)
      call sor_axpby(sor, -omg, v, one, p)
      call sor_axpby(sor, one, r, beta, p) ! p = r + beta * (p - omg * v)
      call matmult(p, v)

      dots(1) = sor_dot(solver, sor, rhat, v)
      call allreduce_dots(dots(1:1))
      alpha = rho / real(dots(1), ireals)

      call sor_axpby(sor, alpha, p, one, x)
      call sor_axpby(sor, -alpha, v, one, r) ! r holds s from here on
      call matmult(r, t)

      dots = [sor_dot(solver, sor, t, r), sor_dot(solver, sor, t, t), sor_dot(solver, sor, r, r)]
      call allreduce_dots(dots)
      rnorm = real(sqrt(dots(3)), ireals)
      if (dots(2) .gt. 0) then
        omg = real(dots(1) / dots(2), ireals)
      else
        omg = zero
      end if

      if (rnorm .lt. atol .or. rnorm / rnorm0 .lt. rtol .or. omg .eq. zero) then ! s is small enough, x is done
        lconverged = .true.
      else
        call sor_axpby(sor, omg, r, one, x)
        call sor_axpby(sor, -omg, t, one, r)
        rho_old = rho
        dots(1:2) = [sor_dot(solver, sor, r, r), sor_dot(solver, sor, rhat, r)]
        call allreduce_dots(dots(1:2))
        rnorm = real(sqrt(dots(1)), ireals)
        rho = real(dots(2), ireals)
        lconverged = rnorm .lt. atol .or. rnorm / rnorm0 .lt. rtol
      end if

      solution%diff_ksp_residual_history(min(nhist, iter)) = rnorm
      if (solver%myid .eq. 0 .and. lmonitor_residual) then
        print *, trim(prefix), ' bcgs iter ', toStr(iter), ' residual', rnorm, 'rel res', rnorm / rnorm0
      end if
      if (.not. (rnorm .eq. rnorm)) call CHKERR(1_mpiint, trim(prefix)//' bcgs residual is NaN')
    end do

    if (solver%myid .eq. 0 .and. lconverged_reason .and. lconverged) then
      if (rnorm .lt. atol) then
        print *, trim(prefix)//' solve converged due to CONVERGED_ATOL iterations', iter
      else
        print *, trim(prefix)//' solve converged due to CONVERGED_RTOL iterations', iter
      end if
    end if
    niter = min(iter, maxiter)

  contains

    !> y = (1 - G) xin = xin - phi_0(xin), with phi_0 the SOR iteration without source
    subroutine matmult(xin, y)
      real(ireals), contiguous, intent(in) :: xin(:, :, :, :)
      real(ireals), contiguous, intent(inout) :: y(:, :, :, :)
      call sor_copy(sor, xin, y)
      call sor_iteration(b0, y)
      call sor_axpby(sor, one, xin, -one, y)
    end subroutine

    !> one SOR iteration in place, as in the loop of explicit_ediff, but with fixed omega
    subroutine sor_iteration(bb, xx)
      real(ireals), contiguous, intent(in) :: bb(:, :, :, :)
      real(ireals), contiguous, intent(inout) :: xx(:, :, :, :)
      integer(iintegers) :: isweep
      do isweep = 1, pc_its
        call ts_log_begin(solver%logs%ediff_sweep, ierr); call CHKERR(ierr)
        call sor_sweep(sor, modulo(isweep, 2_iintegers) .eq. 1, omega_pc, bb, xx)
        call ts_log_end(solver%logs%ediff_sweep, ierr); call CHKERR(ierr)
        call ts_log_begin(solver%logs%ediff_exchange, ierr); call CHKERR(ierr)
        call sor_exchange(solver, sor, xx, ierr); call CHKERR(ierr)
        call ts_log_end(solver%logs%ediff_exchange, ierr); call CHKERR(ierr)
      end do
    end subroutine

    subroutine allreduce_dots(d)
      real(ireal_dp), intent(inout) :: d(:)
      call MPI_Allreduce(MPI_IN_PLACE, d, size(d, kind=mpiint), imp_real_dp, MPI_SUM, solver%comm, ierr)
      call CHKERR(ierr)
    end subroutine
  end subroutine

  !> Fill ghost cells of v from neighboring MPI ranks.
  !> v must have ghost extent 1: shape (dof, zm, gxm=xm+2, gym=ym+2).
  subroutine fill_ghost(comm, C, v, ierr)
    integer(mpiint), intent(in) :: comm
    type(t_coord), intent(in) :: C
    real(ireals), intent(inout) :: v(:, :, :, :)
    integer(mpiint), intent(out) :: ierr

    ! v is (1:dof, 1:zm, 1:gxm, 1:gym) in 1-based assumed-shape indexing:
    !   interior x: 2..gxm-1, ghost west: 1, ghost east: gxm
    !   interior y: 2..gym-1, ghost south: 1, ghost north: gym

    real(ireals), allocatable :: se(:, :, :), sw(:, :, :), sn(:, :, :), ss(:, :, :)
    real(ireals), allocatable :: re(:, :, :), rw(:, :, :), rn(:, :, :), rs(:, :, :)
    integer(mpiint) :: rqs(8), sts(MPI_STATUS_SIZE, 8)
    integer(mpiint) :: nw, ne, ns, nn
    integer(iintegers) :: gxm, gym

    nw = int(C%neighbors(10), mpiint)
    ne = int(C%neighbors(16), mpiint)
    ns = int(C%neighbors(4), mpiint)
    nn = int(C%neighbors(22), mpiint)

    gxm = size(v, 3, kind=iintegers)
    gym = size(v, 4, kind=iintegers)

    allocate (se(size(v, 1), size(v, 2), size(v, 4) - 2)); se = zero
    allocate (sw(size(v, 1), size(v, 2), size(v, 4) - 2)); sw = zero
    allocate (re(size(v, 1), size(v, 2), size(v, 4) - 2)); re = zero
    allocate (rw(size(v, 1), size(v, 2), size(v, 4) - 2)); rw = zero
    allocate (sn(size(v, 1), size(v, 2), size(v, 3) - 2)); sn = zero
    allocate (ss(size(v, 1), size(v, 2), size(v, 3) - 2)); ss = zero
    allocate (rn(size(v, 1), size(v, 2), size(v, 3) - 2)); rn = zero
    allocate (rs(size(v, 1), size(v, 2), size(v, 3) - 2)); rs = zero

    se = v(:, :, gxm - 1, 2:gym - 1) ! east interior edge, interior y only
    sw = v(:, :, 2, 2:gym - 1)        ! west interior edge, interior y only
    sn = v(:, :, 2:gxm - 1, gym - 1) ! north interior edge
    ss = v(:, :, 2:gxm - 1, 2)       ! south interior edge

    ! Tag convention: sender uses its own neighbor index as tag so receiver
    ! can post Irecv with the same tag.
    call MPI_Irecv(rw, size(rw, kind=mpiint), imp_ireals, nw, 16, comm, rqs(1), ierr)
    call MPI_Irecv(re, size(re, kind=mpiint), imp_ireals, ne, 10, comm, rqs(2), ierr)
    call MPI_Irecv(rs, size(rs, kind=mpiint), imp_ireals, ns, 22, comm, rqs(3), ierr)
    call MPI_Irecv(rn, size(rn, kind=mpiint), imp_ireals, nn, 4, comm, rqs(4), ierr)
    call MPI_Isend(se, size(se, kind=mpiint), imp_ireals, ne, 16, comm, rqs(5), ierr)
    call MPI_Isend(sw, size(sw, kind=mpiint), imp_ireals, nw, 10, comm, rqs(6), ierr)
    call MPI_Isend(sn, size(sn, kind=mpiint), imp_ireals, nn, 22, comm, rqs(7), ierr)
    call MPI_Isend(ss, size(ss, kind=mpiint), imp_ireals, ns, 4, comm, rqs(8), ierr)
    call MPI_Waitall(8_mpiint, rqs, sts, ierr)

    v(:, :, 1, 2:gym - 1) = rw
    v(:, :, gxm, 2:gym - 1) = re
    v(:, :, 2:gxm - 1, 1) = rs
    v(:, :, 2:gxm - 1, gym) = rn
  end subroutine

end module
