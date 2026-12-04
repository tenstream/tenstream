module m_pprts_base
#ifdef HAVE_PETSC
#include "petsc/finclude/petsc.h"
  use petsc
#endif

  use iso_fortran_env, only: int16, int32, int64, real32

  use m_data_parameters, only: &
    & ireals, irealLUT, iintegers, mpiint, &
    & imp_ireals, &
    & zero, one, &
    & i0, i1, i2, &
    & default_str_len

  use m_helper_functions, only: &
    & CHKWARN, CHKERR, &
    & cstr, &
    & deallocate_allocatable, &
    & get_arg, &
    & get_petsc_opt, &
    & is_inrange, &
    & rel_approx, &
    & toStr

#ifdef HAVE_PETSC
  use m_petsc_helpers, only: &
    & getvecpointer, restorevecpointer, is_local_vec
#endif

  use m_options_database, only: opts_has
  use m_optprop, only: t_optprop_cube
  use m_tenstream_log, only: &
    & t_ts_log_event, &
    & t_ts_log_stage, &
    & ts_log_event_register, &
    & ts_log_begin, &
    & ts_log_end, &
    & ts_log_view

  implicit none

  private
  public :: &
    & allocate_pprts_solver_from_commandline, &
    & atmk, &
    & compress_solution, &
    & convolve_ediff_srfc, &
    & decompress_solution, &
    & destroy_pprts, &
    & destroy_solution, &
    & determine_ksp_tolerances, &
    & get_coeff, &
    & get_solution_uid, &
    & halo_fill_5pt, &
    & halo_fill_edir, &
    & halo_fill_ediff, &
    & deallocate_diff2diff_ghost, &
    & inv_dof, &
    & halo_reduce_5pt, &
    & prepare_solution, &
    & print_solution, &
    & setup_coord_native, &
    & setup_incSolar, &
    & setup_log_events, &
    & solver_to_str, &
    & t_atmosphere, &
    & t_coord, &
    & t_dof, &
    & t_mat_permute_info, &
    & t_pprts_shell_ctx, &
    & t_solver, &
    & t_solver_1_2, &
    & t_solver_2str, &
    & t_solver_3_10, &
    & t_solver_3_16, &
    & t_solver_3_24, &
    & t_solver_3_30, &
    & t_solver_3_6, &
    & t_solver_8_10, &
    & t_solver_8_16, &
    & t_solver_8_18, &
    & t_solver_disort, &
    & t_solver_log_events, &
    & t_solver_mcdmda, &
    & t_solver_rayli, &
    & t_state_container, &
    & t_suninfo
#ifdef HAVE_PETSC
  public :: &
    & interpolate_cell_values_to_vertices, &
    & prepare_solution_dm, &
    & set_dmda_cell_coordinates
#endif

  type t_coord
    integer(iintegers) :: xs, xe                   ! local domain start and end indices
    integer(iintegers) :: ys, ye                   ! local domain start and end indices
    integer(iintegers) :: zs, ze                   ! local domain start and end indices
    integer(iintegers) :: xm, ym, zm                ! size of local domain
    integer(iintegers) :: gxs, gys, gzs             ! domain indices including ghost points
    integer(iintegers) :: gxe, gye, gze             !
    integer(iintegers) :: gxm, gym, gzm             ! size of local domain including ghosts

    integer(iintegers) :: glob_xm, glob_ym, glob_zm ! global domain size

    integer(iintegers) :: dof, dim                 ! degrees of freedom of Petsc Domain, dimension of dmda
#ifdef HAVE_PETSC
    type(tDM) :: da                      ! The Domain Decomposition Object
#endif
    integer(mpiint) :: comm                    ! mpi communicatior for this DMDA
    integer(mpiint), allocatable :: neighbors(:)        ! all 3d neighbours((x=-1,y=-1,z=-1), (x=0,y=-1,z=-1) ...), i.e. 14 is one self
  end type

  type t_atmosphere
    real(ireals), allocatable, dimension(:, :, :) :: planck, kabs, ksca, g
    real(ireals), allocatable, dimension(:, :, :) :: a11, a12, a21, a22, a13, a23, a33
    real(ireals), allocatable, dimension(:, :, :) :: dz
    logical, allocatable, dimension(:) :: l1d
    real(ireals) :: unconstrained_fraction ! fraction of 3D voxels
    real(ireals), allocatable, dimension(:, :) :: albedo
    real(ireals), allocatable, dimension(:, :) :: Btop, Bbot ! TOA layer planck emissions, special case memory for icollapse
    real(ireals), allocatable, dimension(:, :) :: Bsrfc      ! Srfc planck emissions
    real(ireals) :: dx, dy
    integer(iintegers) :: icollapse = 1
    logical :: lcollapse = .false.
    real(ireals), allocatable :: vert_heights(:, :, :, :) ! vertex heights, (0:0, zs:ze, gxs:gxe, gys:gye)
    real(ireals), allocatable :: hhl(:, :, :, :)          ! (0:0, zs:ze, gxs:gxe, gys:gye) on C_one_atm1_box
    real(ireals), pointer :: hgrad(:, :, :, :) => null()  ! (0:1, zs:ze, xs:xe, ys:ye) x/y gradient on C_two1
  end type

  type t_suninfo
    !type(t_sunangles),allocatable :: angles(:,:,:) ! defined on DMDA grid
    real(ireals) :: sundir(3)
    real(ireals) :: symmetry_phi, theta, phi, costheta ! note that phi/theta may be rounded or overwritten
    real(ireals) :: mu ! original cos(theta) used for normalization of incoming solar
    integer(iintegers) :: xinc, yinc
    logical :: luse_topography = .false.
  end type

  type t_state_container
    integer(iintegers) :: uid ! dirty hack to give the solution a unique hash for example to write it out to disk -- this should be the same as the index in global solutions array
    real(ireals), allocatable :: edir(:, :, :, :)   ! (0:dof-1, zs:ze, xs:xe, ys:ye)
    real(ireals), allocatable :: ediff(:, :, :, :)  ! (0:dof-1, zs:ze, xs:xe, ys:ye)
    real(ireals), allocatable :: abso(:, :, :, :)   ! (0:dof-1, zs:ze, xs:xe, ys:ye)

    ! with open boundaries, the direct flux [W] through the east/north domain edge lives on the ghost face xe+1/ye+1,
    ! i.e. it has no place in edir and the periodic halo would give the flux through the opposite edge instead.
    ! it is the inflow boundary condition if the sun is in the east/north and the outflow of the edge cells otherwise
    real(ireals), allocatable :: edir_open_bc_x(:, :, :) ! (0:dof-1, zs:ze, ys:ye) flux through the east domain edge
    real(ireals), allocatable :: edir_open_bc_y(:, :, :) ! (0:dof-1, zs:ze, xs:xe) flux through the north domain edge
    ! same for the diffuse fluxes [W], these hold the inflow as well as the outflow of the edge cells
    real(ireals), allocatable :: ediff_open_bc_x(:, :, :) ! (0:dof-1, zs:ze, ys:ye) flux through the east domain edge
    real(ireals), allocatable :: ediff_open_bc_y(:, :, :) ! (0:dof-1, zs:ze, xs:xe) flux through the north domain edge
#ifdef HAVE_PETSC
    type(tVec), allocatable :: edir_petsc   ! PETSc Vec wrapping edir's memory on C_dir DMDA
    type(tVec), allocatable :: ediff_petsc  ! PETSc Vec wrapping ediff's memory on C_diff DMDA
    type(tVec), allocatable :: abso_petsc   ! PETSc Vec wrapping abso's memory on C_one DMDA
#endif

    integer(int16), allocatable :: edir_bf16(:, :, :, :)   ! bfloat16 compressed edir
    integer(int16), allocatable :: ediff_bf16(:, :, :, :)  ! bfloat16 compressed ediff
    logical :: lcompressed = .false.  ! .true. when edir/ediff are stored in bf16

    logical :: lset = .false. ! initialized?
    logical :: lsolar_rad = .false. ! direct radiation calculated?
    logical :: lthermal_rad = .false. ! thermal radiation calculated?
    logical :: lchanged = .true.  ! did the flux change recently? -- call restore_solution to bring it in a coherent state

    ! save state of solution vectors... they are either in [W](false) or [W/m**2](true)
    logical :: lWm2_dir = .false., lWm2_diff = .false.

    !save error statistics
    real(ireals) :: time(30) = -one
    real(ireals) :: maxnorm(30) = zero
    real(ireals) :: dir_ksp_residual_history(100) = -one
    real(ireals) :: diff_ksp_residual_history(100) = -one

    integer(iintegers) :: Niter_dir = 0, Niter_diff = 0

    real(ireals) :: diff_sor_omega = -one  ! warm-start omega for adaptive SOR (-1 = unset)
  end type

  type t_dof
    integer(iintegers) :: dof, area_divider, streams
    logical, allocatable :: is_inward(:)
  end type

  type t_solver_log_events
    type(t_ts_log_event) :: set_optprop
    type(t_ts_log_event) :: setup_dir_src
    type(t_ts_log_event) :: compute_edir
    type(t_ts_log_event) :: solve_Mdir
    type(t_ts_log_event) :: setup_Mdir
    type(t_ts_log_event) :: permute_mat_dir
    type(t_ts_log_event) :: permute_mat_gen_dir
    type(t_ts_log_event) :: permute_mat_diff
    type(t_ts_log_event) :: permute_mat_gen_diff
    type(t_ts_log_event) :: setup_diff_src
    type(t_ts_log_event) :: compute_ediff
    type(t_ts_log_event) :: solve_Mdiff
    type(t_ts_log_event) :: setup_Mdiff
    type(t_ts_log_event) :: compute_absorption

    type(t_ts_log_event) :: solve_twostream
    type(t_ts_log_event) :: solve_schwarzschild
    type(t_ts_log_event) :: solve_rayli
    type(t_ts_log_event) :: solve_mcrts
    type(t_ts_log_event) :: solve_disort
    type(t_ts_log_event) :: rayli_tracing
    type(t_ts_log_event) :: get_coeff_dir2dir
    type(t_ts_log_event) :: get_coeff_dir2diff
    type(t_ts_log_event) :: get_coeff_diff2diff
    type(t_ts_log_event) :: get_result

    type(t_ts_log_event) :: scatter_to_Zero
    type(t_ts_log_event) :: scale_flx
    type(t_ts_log_event) :: compute_orientation
    type(t_ts_log_event) :: orient_face_normals
    type(t_ts_log_event) :: debug_output
    type(t_ts_log_event) :: setup_initial_guess

    ! explicit diffuse solver and lookup of coefficients, on the CPU or GPU
    type(t_ts_log_event) :: sor_setup
    type(t_ts_log_event) :: ediff_sweep
    type(t_ts_log_event) :: ediff_exchange
    type(t_ts_log_event) :: ediff_norm
    type(t_ts_log_event) :: lookup
    ! copies to (put) and from (get) the GPU
    type(t_ts_log_event) :: gpu_put_fields
    type(t_ts_log_event) :: gpu_put_coeffs
    type(t_ts_log_event) :: gpu_get_fields
    type(t_ts_log_event) :: gpu_lookup_put
    type(t_ts_log_event) :: gpu_lookup_get
  end type

  type t_pprts_shell_ctx
    class(t_solver), pointer :: solver
  end type

  type t_mat_permute_info
#ifdef HAVE_PETSC
    type(tIS) :: is ! col/row permutations
#endif
    logical :: rev_x, rev_y, rev_z
    logical :: zlast, switch_xy
  end type

  type, abstract :: t_solver
    character(len=default_str_len) :: prefix = '' ! name to prefix options
    character(len=default_str_len) :: solvername = '' ! name to prefix e.g. log stages. If you create more than one solver, make sure that it has a unique name
    integer(mpiint) :: comm, myid, numnodes     ! mpi communicator, my rank and number of ranks in comm
    ! open instead of cyclic boundaries for direct radiation
    logical :: lopen_bc = .false.   ! any of the two below
    logical :: lopen_bc_x = .false. ! open at the west/east domain edges
    logical :: lopen_bc_y = .false. ! open at the south/north domain edges
    ! if true (default): the inflow of a sunward edge cell is the outflow of this very cell (zero gradient across the edge),
    !           i.e. the edge columns continue outwards but they do see their neighbours along the edge
    !           (as if we solve a 2D cross section along the edge). Only available with the explicit solver
    ! if false: the inflow of a sunward edge column is what it would get if this column is repeated in x and y
    logical :: lopen_bc_2d = .true.
    type(t_coord), allocatable :: C_dir
    type(t_coord), allocatable :: C_diff
    type(t_coord), allocatable :: C_one
    type(t_coord), allocatable :: C_one1
    type(t_coord), allocatable :: C_one_atm
    type(t_coord), allocatable :: C_one_atm1
    type(t_coord), allocatable :: C_one_atm1_box
    type(t_coord), allocatable :: C_two1
    type(t_coord), allocatable :: Cvert_one_atm1
    type(t_coord), allocatable :: Csrfc_one
    type(t_atmosphere), allocatable :: atm
    type(t_suninfo) :: sun
#ifdef HAVE_PETSC
    type(tMat), allocatable :: Mdir, Mdiff, Mth
    type(tMat), allocatable :: Mdir_perm, Mdiff_perm, Mth_perm
    type(t_mat_permute_info), allocatable :: perm_dir, perm_diff ! col/row permutations
    type(tKSP), allocatable :: ksp_solar_dir
    type(tKSP), allocatable :: ksp_solar_diff
    type(tKSP), allocatable :: ksp_thermal_diff
#endif
    class(t_optprop_cube), allocatable :: OPP
    class(t_optprop_cube), allocatable :: OPP1d

    type(t_dof) :: difftop, diffside, dirtop, dirside
    real(ireals), allocatable, dimension(:, :, :, :) :: dir2dir, dir2diff, diff2diff
    logical :: lpinned_diff2diff = .false. ! page-locked for the GPU, see sor_init in m_pprts_sor
    ! open boundaries: direct transport coeffs of the ghost cells outside of the sunward domain edges,
    ! regular (undistorted) boxes that continue the edge columns, (1:dof**2, zs:ze-1, ys:ye) and (1:dof**2, zs:ze-1, xs:xe)
    real(ireals), allocatable, dimension(:, :, :) :: dir2dir_ghost_x, dir2dir_ghost_y
    ! and of the ghost cell in the sunward corner of the domain, a regular box (1:dof**2, zs:ze-1)
    real(ireals), allocatable, dimension(:, :) :: dir2dir_ghost_corner
    ! and the diffuse transport coeffs of the ghost cells outside of all open domain edges and corners,
    ! (1:dof**2, zs:ze-1, ys:ye) at the west/east edges, (1:dof**2, zs:ze-1, xs:xe) south/north, (1:dof**2, zs:ze-1) corners
    real(ireals), allocatable, dimension(:, :, :) :: diff2diff_ghost_w, diff2diff_ghost_e, diff2diff_ghost_s, diff2diff_ghost_n
    real(ireals), allocatable, dimension(:, :) :: diff2diff_ghost_sw, diff2diff_ghost_se, diff2diff_ghost_nw, diff2diff_ghost_ne

    logical :: lenable_solutions_err_estimates = .true.  ! if enabled, we can save and load solutions.... just pass an unique identifer to solve()... beware, this may use lots of memory
    real(ireals), allocatable :: incSolar(:, :, :, :)         ! (0:dof-1, zs:ze, xs:xe, ys:ye) on C_dir
    real(ireals), allocatable :: b(:, :, :, :)                ! (0:dof-1, zs:ze, xs:xe, ys:ye) on C_diff
    real(ireals), allocatable :: dir_scalevec_Wm2_to_W(:, :, :, :)
    real(ireals), allocatable :: diff_scalevec_Wm2_to_W(:, :, :, :)
    real(ireals), allocatable :: dir_scalevec_W_to_Wm2(:, :, :, :)
    real(ireals), allocatable :: diff_scalevec_W_to_Wm2(:, :, :, :)
    real(ireals), allocatable :: abso_scalevec(:, :, :, :)

    logical :: linitialized = .false.
    logical :: lcompress_solutions = .false.  ! store solutions as bfloat16 when not in use
    type(t_solver_log_events) :: logs
    type(t_pprts_shell_ctx) :: shell_ctx
    type(t_state_container), allocatable :: solutions(:)
  end type

  type, extends(t_solver) :: t_solver_2str
  end type
  type, extends(t_solver) :: t_solver_disort
  end type
  type, extends(t_solver) :: t_solver_rayli
  end type
  type, extends(t_solver) :: t_solver_mcdmda
  end type
  type, extends(t_solver) :: t_solver_1_2
  end type
  type, extends(t_solver) :: t_solver_3_6
  end type
  type, extends(t_solver) :: t_solver_3_10
  end type
  type, extends(t_solver) :: t_solver_3_16
  end type
  type, extends(t_solver) :: t_solver_3_24
  end type
  type, extends(t_solver) :: t_solver_3_30
  end type
  type, extends(t_solver) :: t_solver_8_10
  end type
  type, extends(t_solver) :: t_solver_8_16
  end type
  type, extends(t_solver) :: t_solver_8_18
  end type

contains
  subroutine prepare_solution(C_dir, C_diff, C_one, lsolar, lthermal, solution, uid)
    type(t_coord), intent(in) :: C_dir, C_diff, C_one
    logical, intent(in) :: lsolar, lthermal
    type(t_state_container), intent(inout) :: solution
    integer(iintegers), optional, intent(in) :: uid
#ifdef HAVE_PETSC
    integer(mpiint) :: ierr
#endif

    if (solution%lset) call CHKERR(1_mpiint, 'solution has already been prepared before')

    solution%lsolar_rad = lsolar
    solution%lthermal_rad = lthermal

    solution%lchanged = .true.
    solution%lWm2_dir = .true.
    solution%lWm2_diff = .true.

    solution%uid = get_arg(i0, uid)

    if (solution%lsolar_rad) then
      allocate (solution%edir(0:C_dir%dof - 1, C_dir%zs:C_dir%ze, C_dir%xs:C_dir%xe, C_dir%ys:C_dir%ye))
      solution%edir = zero
    end if
    allocate (solution%ediff(0:C_diff%dof - 1, C_diff%zs:C_diff%ze, C_diff%xs:C_diff%xe, C_diff%ys:C_diff%ye))
    solution%ediff = zero
    allocate (solution%abso(0:C_one%dof - 1, C_one%zs:C_one%ze, C_one%xs:C_one%xe, C_one%ys:C_one%ye))
    solution%abso = zero
#ifdef HAVE_PETSC
    if (solution%lsolar_rad) then
      allocate (solution%edir_petsc)
      call VecCreateMPIWithArray(C_dir%comm, i1, int(size(solution%edir), iintegers), PETSC_DETERMINE, &
        & solution%edir, solution%edir_petsc, ierr); call CHKERR(ierr)
      call VecSetDM(solution%edir_petsc, C_dir%da, ierr); call CHKERR(ierr)
    end if
    allocate (solution%ediff_petsc)
    call VecCreateMPIWithArray(C_diff%comm, i1, int(size(solution%ediff), iintegers), PETSC_DETERMINE, &
      & solution%ediff, solution%ediff_petsc, ierr); call CHKERR(ierr)
    call VecSetDM(solution%ediff_petsc, C_diff%da, ierr); call CHKERR(ierr)
    allocate (solution%abso_petsc)
    call VecCreateMPIWithArray(C_one%comm, i1, int(size(solution%abso), iintegers), PETSC_DETERMINE, &
      & solution%abso, solution%abso_petsc, ierr); call CHKERR(ierr)
    call VecSetDM(solution%abso_petsc, C_one%da, ierr); call CHKERR(ierr)
#endif

    solution%lset = .true.
  end subroutine

#ifdef HAVE_PETSC
  subroutine prepare_solution_dm(edir_dm, ediff_dm, abso_dm, lsolar, lthermal, solution, uid)
    type(tDM), intent(in) :: edir_dm, ediff_dm, abso_dm
    logical, intent(in) :: lsolar, lthermal
    type(t_state_container), intent(inout) :: solution
    integer(iintegers), optional, intent(in) :: uid
    integer(mpiint) :: ierr

    if (solution%lset) call CHKERR(1_mpiint, 'solution has already been prepared before')

    solution%lsolar_rad = lsolar
    solution%lthermal_rad = lthermal

    solution%lchanged = .true.
    solution%lWm2_dir = .true.
    solution%lWm2_diff = .true.

    solution%uid = get_arg(i0, uid)

    if (solution%lsolar_rad) then
      allocate (solution%edir_petsc)
      call DMCreateGlobalVector(edir_dm, solution%edir_petsc, ierr); call CHKERR(ierr)
      call VecSet(solution%edir_petsc, zero, ierr); call CHKERR(ierr)
    end if
    allocate (solution%ediff_petsc)
    call DMCreateGlobalVector(ediff_dm, solution%ediff_petsc, ierr); call CHKERR(ierr)
    call VecSet(solution%ediff_petsc, zero, ierr); call CHKERR(ierr)
    allocate (solution%abso_petsc)
    call DMCreateGlobalVector(abso_dm, solution%abso_petsc, ierr); call CHKERR(ierr)
    call VecSet(solution%abso_petsc, zero, ierr); call CHKERR(ierr)

    solution%lset = .true.
  end subroutine
#endif
  subroutine destroy_solution(solution)
    type(t_state_container), intent(inout) :: solution
#ifdef HAVE_PETSC
    integer(mpiint) :: ierr
#endif
    if (solution%lset) then
#ifdef HAVE_PETSC
      if (allocated(solution%edir_petsc)) then
        call VecDestroy(solution%edir_petsc, ierr); call CHKERR(ierr)
        deallocate (solution%edir_petsc)
      end if
      if (allocated(solution%ediff_petsc)) then
        call VecDestroy(solution%ediff_petsc, ierr); call CHKERR(ierr)
        deallocate (solution%ediff_petsc)
      end if
      if (allocated(solution%abso_petsc)) then
        call VecDestroy(solution%abso_petsc, ierr); call CHKERR(ierr)
        deallocate (solution%abso_petsc)
      end if
#endif
      call deallocate_allocatable(solution%edir)
      call deallocate_allocatable(solution%ediff)
      call deallocate_allocatable(solution%abso)
      if (allocated(solution%edir_open_bc_x)) deallocate (solution%edir_open_bc_x)
      if (allocated(solution%edir_open_bc_y)) deallocate (solution%edir_open_bc_y)
      if (allocated(solution%ediff_open_bc_x)) deallocate (solution%ediff_open_bc_x)
      if (allocated(solution%ediff_open_bc_y)) deallocate (solution%ediff_open_bc_y)
      if (allocated(solution%edir_bf16)) deallocate (solution%edir_bf16)
      if (allocated(solution%ediff_bf16)) deallocate (solution%ediff_bf16)
      solution%lcompressed = .false.
      solution%lsolar_rad = .false.
      solution%lthermal_rad = .false.
      solution%lset = .false.
    end if
  end subroutine
  elemental function real_to_bf16(v) result(b)
    real(real32), intent(in) :: v
    integer(int16) :: b
    integer(int32) :: top16
    top16 = ishft(transfer(v, 0_int32), -16)
    b = int(top16 - merge(65536_int32, 0_int32, top16 >= 32768_int32), int16)
  end function

  elemental function bf16_to_real(b) result(v)
    integer(int16), intent(in) :: b
    real(real32) :: v
    v = transfer(ishft(int(b, int32) + merge(65536_int32, 0_int32, b < 0_int16), 16), 0._real32)
  end function

  subroutine compress_solution(solution, ierr)
    type(t_state_container), intent(inout) :: solution
    integer(mpiint), intent(out) :: ierr
    ierr = 0
    if (.not. solution%lset .or. solution%lcompressed) return

    if (allocated(solution%edir)) then
#ifdef HAVE_PETSC
      if (allocated(solution%edir_petsc)) then
        call VecDestroy(solution%edir_petsc, ierr); call CHKERR(ierr)
        deallocate (solution%edir_petsc)
      end if
#endif
      allocate (solution%edir_bf16( &
                lbound(solution%edir, 1):ubound(solution%edir, 1), &
                lbound(solution%edir, 2):ubound(solution%edir, 2), &
                lbound(solution%edir, 3):ubound(solution%edir, 3), &
                lbound(solution%edir, 4):ubound(solution%edir, 4)))
      solution%edir_bf16 = real_to_bf16(real(solution%edir, real32))
      deallocate (solution%edir)
    end if

#ifdef HAVE_PETSC
    if (allocated(solution%ediff_petsc)) then
      call VecDestroy(solution%ediff_petsc, ierr); call CHKERR(ierr)
      deallocate (solution%ediff_petsc)
    end if
#endif
    allocate (solution%ediff_bf16( &
              lbound(solution%ediff, 1):ubound(solution%ediff, 1), &
              lbound(solution%ediff, 2):ubound(solution%ediff, 2), &
              lbound(solution%ediff, 3):ubound(solution%ediff, 3), &
              lbound(solution%ediff, 4):ubound(solution%ediff, 4)))
    solution%ediff_bf16 = real_to_bf16(real(solution%ediff, real32))
    deallocate (solution%ediff)

    solution%lcompressed = .true.
  end subroutine

  subroutine decompress_solution(C_dir, C_diff, solution, ierr)
    type(t_coord), intent(in) :: C_dir, C_diff
    type(t_state_container), intent(inout) :: solution
    integer(mpiint), intent(out) :: ierr
    ierr = 0
    if (.not. solution%lset .or. .not. solution%lcompressed) return

    if (allocated(solution%edir_bf16)) then
      allocate (solution%edir( &
                lbound(solution%edir_bf16, 1):ubound(solution%edir_bf16, 1), &
                lbound(solution%edir_bf16, 2):ubound(solution%edir_bf16, 2), &
                lbound(solution%edir_bf16, 3):ubound(solution%edir_bf16, 3), &
                lbound(solution%edir_bf16, 4):ubound(solution%edir_bf16, 4)))
      solution%edir = real(bf16_to_real(solution%edir_bf16), ireals)
      deallocate (solution%edir_bf16)
#ifdef HAVE_PETSC
      allocate (solution%edir_petsc)
      call VecCreateMPIWithArray(C_dir%comm, i1, int(size(solution%edir), iintegers), PETSC_DETERMINE, &
        & solution%edir, solution%edir_petsc, ierr); call CHKERR(ierr)
      call VecSetDM(solution%edir_petsc, C_dir%da, ierr); call CHKERR(ierr)
#endif
    end if

    allocate (solution%ediff( &
              lbound(solution%ediff_bf16, 1):ubound(solution%ediff_bf16, 1), &
              lbound(solution%ediff_bf16, 2):ubound(solution%ediff_bf16, 2), &
              lbound(solution%ediff_bf16, 3):ubound(solution%ediff_bf16, 3), &
              lbound(solution%ediff_bf16, 4):ubound(solution%ediff_bf16, 4)))
    solution%ediff = real(bf16_to_real(solution%ediff_bf16), ireals)
    deallocate (solution%ediff_bf16)
#ifdef HAVE_PETSC
    allocate (solution%ediff_petsc)
    call VecCreateMPIWithArray(C_diff%comm, i1, int(size(solution%ediff), iintegers), PETSC_DETERMINE, &
      & solution%ediff, solution%ediff_petsc, ierr); call CHKERR(ierr)
    call VecSetDM(solution%ediff_petsc, C_diff%da, ierr); call CHKERR(ierr)
#endif

    solution%lcompressed = .false.
  end subroutine

  subroutine print_solution(solution)
    type(t_state_container), intent(inout) :: solution
    character(len=30) :: header
    header = cstr('Solution('//toStr(solution%uid)//') ', 'blue')
    print *, trim(header)//'is initialized?', solution%lset
    if (.not. solution%lset) return
    print *, trim(header)//'is a solar solution?', solution%lsolar_rad
    print *, trim(header)//'has changed?', solution%lchanged
    print *, trim(header)//'direct  radiation is in W/m2?', solution%lWm2_dir
    print *, trim(header)//'diffuse radiation is in W/m2?', solution%lWm2_diff

    call investigate_arr(solution%edir, 'Edir ')
    call investigate_arr(solution%ediff, 'Ediff')
    call investigate_arr(solution%abso, 'Abso ')
  contains
    subroutine investigate_arr(v, title)
      real(ireals), allocatable, intent(in) :: v(:, :, :, :)
      character(len=*), intent(in) :: title
      real(ireals) :: n2
      n2 = -1
      if (allocated(v)) n2 = norm2(v)
      print *, trim(header)//title// &
        ' (alloc='//toStr(allocated(v))//' 2-norm = '//toStr(n2)
    end subroutine
  end subroutine

  !> @brief vertical diffuse stream in the opposite direction, streams are counted from 0
  pure function inv_dof(difftop, dof)
    type(t_dof), intent(in) :: difftop
    integer(iintegers), intent(in) :: dof
    integer(iintegers) :: inv_dof
    ! upward and downward streams are stored in pairs
    inv_dof = dof + merge(1_iintegers, -1_iintegers, difftop%is_inward(1) .eqv. difftop%is_inward(1 + dof))
  end function

  subroutine setup_log_events(logs, solvername)
    type(t_solver_log_events), intent(inout) :: logs
    character(len=*), optional :: solvername
#ifdef HAVE_PETSC
    PetscClassId :: cid
#endif
    integer(mpiint) :: ierr
    character(len=default_str_len) :: s

    s = get_arg('pprts.', solvername)
#ifdef HAVE_PETSC
    call PetscClassIdRegister(trim(s), cid, ierr); call CHKERR(ierr)
#endif

    call reg(trim(s)//'set_optprop', logs%set_optprop)
    call reg(trim(s)//'setup_dir_src', logs%setup_dir_src)
    call reg(trim(s)//'comp_Edir', logs%compute_Edir)
    call reg(trim(s)//'solve_Mdir', logs%solve_Mdir)
    call reg(trim(s)//'setup_Mdir', logs%setup_Mdir)
    call reg(trim(s)//'perm_mat_dir', logs%permute_mat_dir)
    call reg(trim(s)//'perm_mat_gen_dir', logs%permute_mat_gen_dir)
    call reg(trim(s)//'perm_mat_diff', logs%permute_mat_diff)
    call reg(trim(s)//'perm_mat_gen_diff', logs%permute_mat_gen_diff)
    call reg(trim(s)//'setup_diff_src', logs%setup_diff_src)
    call reg(trim(s)//'comp_Ediff', logs%compute_Ediff)
    call reg(trim(s)//'solve_Mdiff', logs%solve_Mdiff)
    call reg(trim(s)//'setup_Mdiff', logs%setup_Mdiff)
    call reg(trim(s)//'comp_abso', logs%compute_absorption)
    call reg(trim(s)//'solve_twostr', logs%solve_twostream)
    call reg(trim(s)//'solve_schwarz', logs%solve_schwarzschild)
    call reg(trim(s)//'solve_rayli', logs%solve_rayli)
    call reg(trim(s)//'solve_disort', logs%solve_disort)
    call reg(trim(s)//'solve_mcrts', logs%solve_mcrts)
    call reg(trim(s)//'rayli_tracing', logs%rayli_tracing)
    call reg(trim(s)//'dir2dir', logs%get_coeff_dir2dir)
    call reg(trim(s)//'dir2diff', logs%get_coeff_dir2diff)
    call reg(trim(s)//'diff2diff', logs%get_coeff_diff2diff)
    call reg(trim(s)//'get_result', logs%get_result)
    call reg(trim(s)//'scttr2Zero', logs%scatter_to_Zero)
    call reg(trim(s)//'scale_flx', logs%scale_flx)
    call reg(trim(s)//'compute_orientation', logs%compute_orientation)
    call reg(trim(s)//'orient_face_normals', logs%orient_face_normals)
    call reg(trim(s)//'debug_output', logs%debug_output)
    call reg(trim(s)//'setup_initial_guess', logs%setup_initial_guess)
    call reg(trim(s)//'Ediff_sweep', logs%ediff_sweep)
    call reg(trim(s)//'Ediff_exchange', logs%ediff_exchange)
    call reg(trim(s)//'Ediff_norm', logs%ediff_norm)
    call reg(trim(s)//'sor_setup', logs%sor_setup)
    call reg(trim(s)//'gpu_put_fields', logs%gpu_put_fields)
    call reg(trim(s)//'gpu_put_coeffs', logs%gpu_put_coeffs)
    call reg(trim(s)//'gpu_get_fields', logs%gpu_get_fields)
    call reg(trim(s)//'gpu_lookup_put', logs%gpu_lookup_put)
    call reg(trim(s)//'lookup', logs%lookup)
    call reg(trim(s)//'gpu_lookup_get', logs%gpu_lookup_get)
  contains
    subroutine reg(name, event)
      character(len=*), intent(in) :: name
      type(t_ts_log_event), intent(inout) :: event
      call ts_log_event_register(name, event, ierr); call CHKERR(ierr)
#ifdef HAVE_PETSC
      call PetscLogEventRegister(name, cid, event%petsc_id, ierr); call CHKERR(ierr)
#endif
    end subroutine
  end subroutine

  subroutine allocate_pprts_solver_from_commandline(pprts_solver, default_solver, ierr, prefix)
    class(t_solver), intent(inout), allocatable :: pprts_solver
    character(len=*), intent(in) :: default_solver
    integer(mpiint), intent(out) :: ierr
    character(len=*), intent(in), optional :: prefix

    logical :: lflg
    character(len=default_str_len) :: solver_str, pref

    ierr = 0

    if (allocated(pprts_solver)) then
      call CHKWARN(1_mpiint, 'called allocate_pprts_solver_from_commandline on an already allocated solver...'// &
                   'have you been trying to change the solver type on the fly?'// &
                   'this is not possible, please destroy the old one and create a new one')
      return
    end if

    solver_str = get_arg('none', trim(default_solver))
    pref = get_arg('', prefix)
    call get_petsc_opt(pref, '-solver', solver_str, lflg, ierr); call CHKERR(ierr)

    select case (solver_str)
    case ('2str')
      allocate (t_solver_2str :: pprts_solver)

    case ('disort')
      allocate (t_solver_disort :: pprts_solver)

    case ('rayli')
      allocate (t_solver_rayli :: pprts_solver)

    case ('mcdmda')
      allocate (t_solver_mcdmda :: pprts_solver)

    case ('1_2')
      allocate (t_solver_1_2 :: pprts_solver)

    case ('3_6')
      allocate (t_solver_3_6 :: pprts_solver)

    case ('3_10')
      allocate (t_solver_3_10 :: pprts_solver)

    case ('8_10')
      allocate (t_solver_8_10 :: pprts_solver)

    case ('3_16')
      allocate (t_solver_3_16 :: pprts_solver)

    case ('3_24')
      allocate (t_solver_3_24 :: pprts_solver)

    case ('3_30')
      allocate (t_solver_3_30 :: pprts_solver)

    case ('8_16')
      allocate (t_solver_8_16 :: pprts_solver)

    case ('8_18')
      allocate (t_solver_8_18 :: pprts_solver)

    case default
      print *, 'error, have to provide solver type as argument, e.g. call with'
      print *, '-'//trim(pref)//'solver 2str'
      print *, '-'//trim(pref)//'solver disort'
      print *, '-'//trim(pref)//'solver 1_2'
      print *, '-'//trim(pref)//'solver 3_6'
      print *, '-'//trim(pref)//'solver 3_10'
      print *, '-'//trim(pref)//'solver 3_16'
      print *, '-'//trim(pref)//'solver 3_24'
      print *, '-'//trim(pref)//'solver 8_10'
      print *, '-'//trim(pref)//'solver 8_16'
      ierr = 1
      call CHKERR(ierr, 'have to provide valid solver type, '// &
        & 'given <'//trim(solver_str)//'> (prefix='//trim(pref)//')')
    end select

    pprts_solver%prefix = pref
  end subroutine

  function solver_to_str(solver) result(s)
    character(len=default_str_len) :: s
    class(t_solver), intent(in) :: solver

    select type (solver)
    type is (t_solver_2str)
      s = '2str'

    type is (t_solver_disort)
      s = 'disort'

    type is (t_solver_rayli)
      s = 'rayli'

    type is (t_solver_mcdmda)
      s = 'mcdmda'

    type is (t_solver_1_2)
      s = '1_2'

    type is (t_solver_3_6)
      s = '3_6'

    type is (t_solver_3_10)
      s = '3_10'

    type is (t_solver_8_10)
      s = '8_10'

    type is (t_solver_3_16)
      s = '3_16'

    type is (t_solver_3_24)
      s = '3_24'

    type is (t_solver_3_30)
      s = '3_30'

    type is (t_solver_8_16)
      s = '8_16'

    type is (t_solver_8_18)
      s = '8_18'

    class default
      s = 'NaN'
      call CHKERR(1_mpiint, 'could not determine description str for solver')
    end select
  end function

  !> @brief Fill a t_coord without PETSc using MPI Cartesian topology.
  !> @details Replaces DMDACreate3d+setup_coords for non-PETSc builds.
  !>   Domain layout mirrors DMDA: z is never decomposed (each rank owns full column).
  !>   Ghost stencil width is 1 in x and y.  neighbors() uses the same index
  !>   formula as DMDAGetNeighbors: idx = (1+diz) + (1+dix)*3 + (1+diy)*9.
  subroutine setup_coord_native(icomm, Nz, Nx, Ny, dof, C, nxproc, nyproc)
    use mpi
    integer(mpiint), intent(in) :: icomm
    integer(iintegers), intent(in) :: Nz, Nx, Ny, dof
    type(t_coord), allocatable, intent(inout) :: C
    integer(iintegers), optional, intent(in) :: nxproc(:), nyproc(:)

    integer(mpiint) :: cart_comm, ierr, myid, nproc
    integer(mpiint) :: dims(2), coords(2)
    logical :: periods(2)
    integer(mpiint) :: rank_west, rank_east, rank_south, rank_north
    integer(iintegers) :: nxp, nyp, xi, yi

    if (allocated(C)) deallocate (C)
    allocate (C)

    C%comm = icomm
    C%dof = dof
    C%dim = 3
    C%glob_zm = Nz

    call mpi_comm_rank(icomm, myid, ierr); call CHKERR(ierr)

    if (present(nxproc) .and. present(nyproc)) then
      nxp = size(nxproc, kind=iintegers)
      nyp = size(nyproc, kind=iintegers)
      ! PETSc DMDA assigns ranks xi-fastest: rank = xi + yi*nxp.
      ! MPI_Cart_create with dims=[nyp,nxp] (y first, x last) also gives rank = yi*nxp + xi
      ! with the last dimension varying fastest (C row-major), matching PETSc.
      dims = int([nyp, nxp], mpiint)
      ! When nxproc/nyproc are given, Nx/Ny are local sizes (PETSc convention);
      ! compute global from the distribution arrays.
      C%glob_xm = sum(nxproc)
      C%glob_ym = sum(nyproc)
    else
      call mpi_comm_size(icomm, nproc, ierr); call CHKERR(ierr)
      dims = 0_mpiint
      call MPI_Dims_create(nproc, 2_mpiint, dims, ierr); call CHKERR(ierr)
      ! MPI_Dims_create returns factors in non-increasing order: dims(1) >= dims(2).
      ! Interpret directly as [nyp, nxp]: more procs along y, fewer along x (matches PETSc DMDA).
      nyp = int(dims(1), iintegers)
      nxp = int(dims(2), iintegers)
      C%glob_xm = Nx
      C%glob_ym = Ny
    end if

    periods = .true.  ! match PETSc DM_BOUNDARY_PERIODIC in x and y
    call MPI_Cart_create(icomm, 2_mpiint, dims, periods, .false., cart_comm, ierr); call CHKERR(ierr)
    call MPI_Cart_get(cart_comm, 2_mpiint, dims, periods, coords, ierr); call CHKERR(ierr)

    ! dims = [nyp, nxp]: first dim = y, last dim = x (fastest, C row-major).
    ! This gives rank = yi*nxp + xi = xi + yi*nxp, matching PETSc DMDA xi-fastest ordering.
    yi = int(coords(1), iintegers)
    xi = int(coords(2), iintegers)

    ! z: never decomposed — full column on every rank
    C%zs = i0
    C%zm = Nz
    C%ze = Nz - i1
    C%gzs = i0
    C%gzm = Nz
    C%gze = Nz - i1

    ! x: use provided distribution or even split
    if (present(nxproc)) then
      C%xs = int(sum(nxproc(1:xi)), iintegers)
      C%xm = nxproc(xi + i1)
    else
      C%xs = (xi * C%glob_xm) / nxp
      C%xm = ((xi + i1) * C%glob_xm) / nxp - C%xs
    end if
    C%xe = C%xs + C%xm - i1

    ! y: use provided distribution or even split
    if (present(nyproc)) then
      C%ys = int(sum(nyproc(1:yi)), iintegers)
      C%ym = nyproc(yi + i1)
    else
      C%ys = (yi * C%glob_ym) / nyp
      C%ym = ((yi + i1) * C%glob_ym) / nyp - C%ys
    end if
    C%ye = C%ys + C%ym - i1

    ! ghost bounds: 1-cell stencil in x and y
    C%gxs = C%xs - i1
    C%gxe = C%xe + i1
    C%gxm = C%gxe - C%gxs + i1
    C%gys = C%ys - i1
    C%gye = C%ye + i1
    C%gym = C%gye - C%gys + i1

    ! neighbors(0:26): DMDA-compatible layout
    !   idx = (1+diz)*1 + (1+dix)*3 + (1+diy)*9
    !   self=13, west=10, east=16, south=4, north=22
    allocate (C%neighbors(0:3**C%dim - 1))
    C%neighbors = int(MPI_PROC_NULL, mpiint)
    C%neighbors(13) = int(myid, mpiint)

    call MPI_Cart_shift(cart_comm, 1_mpiint, 1_mpiint, rank_west, rank_east, ierr); call CHKERR(ierr)   ! dim 1 = x
    call MPI_Cart_shift(cart_comm, 0_mpiint, 1_mpiint, rank_south, rank_north, ierr); call CHKERR(ierr) ! dim 0 = y

    C%neighbors(10) = int(rank_west, mpiint)
    C%neighbors(16) = int(rank_east, mpiint)
    C%neighbors(4) = int(rank_south, mpiint)
    C%neighbors(22) = int(rank_north, mpiint)

    call MPI_Comm_free(cart_comm, ierr); call CHKERR(ierr)
  end subroutine

  subroutine destroy_coord(C)
    type(t_coord), allocatable, intent(inout) :: C
#ifdef HAVE_PETSC
    integer(mpiint) :: ierr
#endif
    if (allocated(C)) then
#ifdef HAVE_PETSC
      call DMDestroy(C%da, ierr); call CHKERR(ierr)
#endif
      if (allocated(C%neighbors)) deallocate (C%neighbors)
      deallocate (C)
    end if
  end subroutine
  subroutine destroy_atm(atm)
    type(t_atmosphere), intent(inout) :: atm
    call deallocate_allocatable(atm%planck)
    call deallocate_allocatable(atm%kabs)
    call deallocate_allocatable(atm%ksca)
    call deallocate_allocatable(atm%g)
    call deallocate_allocatable(atm%a11)
    call deallocate_allocatable(atm%a12)
    call deallocate_allocatable(atm%a21)
    call deallocate_allocatable(atm%a22)
    call deallocate_allocatable(atm%a13)
    call deallocate_allocatable(atm%a23)
    call deallocate_allocatable(atm%a33)
    call deallocate_allocatable(atm%dz)
    call deallocate_allocatable(atm%l1d)
    call deallocate_allocatable(atm%albedo)
    call deallocate_allocatable(atm%Btop)
    call deallocate_allocatable(atm%Bbot)
    call deallocate_allocatable(atm%Bsrfc)
    call deallocate_allocatable(atm%vert_heights)
    call deallocate_allocatable(atm%hhl)
    if (associated(atm%hgrad)) then
      deallocate (atm%hgrad)
      nullify (atm%hgrad)
    end if
  end subroutine
  subroutine show_ts_log(comm)
    integer(mpiint), intent(in) :: comm
    logical :: lflg
    integer(mpiint) :: ierr
    call opts_has('', '-ts_log_view', lflg)
    if (lflg) call ts_log_view(comm, ierr)
  end subroutine

  subroutine destroy_pprts(solver, lfinalizepetsc)
    class(t_solver) :: solver
    logical, optional :: lfinalizepetsc
    logical :: lfinalize
#ifdef HAVE_PETSC
    PetscBool :: lpetsc_is_initialized
#endif
    integer(iintegers) :: uid, ierr_pin
    integer(mpiint) :: ierr, comm_save
    external :: tenstr_gpu_pin

    comm_save = solver%comm
    if (solver%linitialized) then
#ifdef HAVE_PETSC
      call deallocate_allocatable(solver%ksp_solar_dir)
      call deallocate_allocatable(solver%ksp_solar_diff)
      call deallocate_allocatable(solver%ksp_thermal_diff)
#endif

      call deallocate_allocatable(solver%incSolar)
      call deallocate_allocatable(solver%b)

      call destroy_matrices(solver)

      if (allocated(solver%solutions)) then
        do uid = lbound(solver%solutions, 1), ubound(solver%solutions, 1)
          call destroy_solution(solver%solutions(uid))
        end do
        deallocate (solver%solutions)
      end if

      call deallocate_allocatable(solver%dir_scalevec_Wm2_to_W)
      call deallocate_allocatable(solver%diff_scalevec_Wm2_to_W)
      call deallocate_allocatable(solver%dir_scalevec_W_to_Wm2)
      call deallocate_allocatable(solver%diff_scalevec_W_to_Wm2)
      call deallocate_allocatable(solver%abso_scalevec)

      if (allocated(solver%atm)) then
        call destroy_atm(solver%atm)
        deallocate (solver%atm)
      end if

#ifdef HAVE_PETSC
      if (allocated(solver%perm_dir)) then
        call ISDestroy(solver%perm_dir%is, ierr); call CHKERR(ierr)
        deallocate (solver%perm_dir)
      end if
      if (allocated(solver%perm_diff)) then
        call ISDestroy(solver%perm_diff%is, ierr); call CHKERR(ierr)
        deallocate (solver%perm_diff)
      end if
#endif

      if (allocated(solver%OPP)) then
        call solver%OPP%destroy(ierr); call CHKERR(ierr)
        deallocate (solver%OPP)
      end if
      if (allocated(solver%OPP1d)) then
        call solver%OPP1d%destroy(ierr); call CHKERR(ierr)
        deallocate (solver%OPP1d)
      end if

      call deallocate_allocatable(solver%dir2dir)
      if (allocated(solver%dir2dir_ghost_x)) deallocate (solver%dir2dir_ghost_x)
      if (allocated(solver%dir2dir_ghost_y)) deallocate (solver%dir2dir_ghost_y)
      if (allocated(solver%dir2dir_ghost_corner)) deallocate (solver%dir2dir_ghost_corner)
      call deallocate_diff2diff_ghost(solver)
      call deallocate_allocatable(solver%dir2diff)
      if (solver%lpinned_diff2diff) then
        call tenstr_gpu_pin(0_iintegers, size(solver%diff2diff, kind=int64), solver%diff2diff, ierr_pin)
        solver%lpinned_diff2diff = .false.
      end if
      call deallocate_allocatable(solver%diff2diff)

      call destroy_coord(solver%C_dir)
      call destroy_coord(solver%C_diff)
      call destroy_coord(solver%C_one)
      call destroy_coord(solver%C_one1)
      call destroy_coord(solver%C_one_atm)
      call destroy_coord(solver%C_one_atm1)
      call destroy_coord(solver%C_one_atm1_box)
      call destroy_coord(solver%C_two1)
      call destroy_coord(solver%Cvert_one_atm1)
      call destroy_coord(solver%Csrfc_one)

      call deallocate_allocatable(solver%difftop%is_inward)
      call deallocate_allocatable(solver%diffside%is_inward)
      call deallocate_allocatable(solver%dirtop%is_inward)
      call deallocate_allocatable(solver%dirside%is_inward)

      solver%comm = -1
      solver%linitialized = .false.
    end if

    lfinalize = get_arg(.false., lfinalizepetsc)

    if (lfinalize) call show_ts_log(comm_save)

#ifdef HAVE_PETSC
    if (lfinalize) then
      call PetscInitialized(lpetsc_is_initialized, ierr); call CHKERR(ierr)
      if (lpetsc_is_initialized) call PetscFinalize(ierr); call CHKERR(ierr)
    end if
#endif
  end subroutine

  subroutine destroy_matrices(solver)
    class(t_solver) :: solver
#ifdef HAVE_PETSC
    call deallocate_allocatable(solver%Mdir)
    call deallocate_allocatable(solver%Mdiff)
    call deallocate_allocatable(solver%Mth)
    call deallocate_allocatable(solver%Mdir_perm)
    call deallocate_allocatable(solver%Mdiff_perm)
    call deallocate_allocatable(solver%Mth_perm)
#endif
  end subroutine

#ifdef HAVE_PETSC
  !> @brief define physical coordinates for DMDA to allow for geometric multigrid
  subroutine set_dmda_cell_coordinates(solver, atm, da, ierr)
    class(t_solver), intent(in) :: solver
    type(t_atmosphere), intent(in) :: atm
    type(tDM), intent(in) :: da
    integer(mpiint), intent(out) :: ierr

    type(tVec) :: coordinates
    real(ireals), pointer, dimension(:, :, :, :) :: xv
    real(ireals), pointer, dimension(:) :: xv1d

    type(tDM) :: coordDA
    integer(iintegers) :: zs, zm, xs, xm, ys, ym, k, i, j

    xv => null()
    xv1d => null()

    call DMGetCoordinatesLocal(da, coordinates, ierr); call CHKERR(ierr)
    if (coordinates .ne. PETSC_NULL_VEC) return

    if (.not. allocated(solver%atm%hhl)) &
      & call CHKERR(1_mpiint, 'solver%atm%hhl has to be allocated')

    call DMDASetUniformCoordinates(da, &
                                   zero, one, &
                                   zero, one, &
                                   zero, one, ierr); call CHKERR(ierr)
    call DMGetCoordinateDM(da, coordDA, ierr); call CHKERR(ierr)
    call DMDAGetGhostCorners(coordDA, zs, xs, ys, zm, xm, ym, ierr); call CHKERR(ierr)

    call DMGetCoordinatesLocal(da, coordinates, ierr); call CHKERR(ierr)
    call VecGetArray(coordinates, xv1d, ierr); call CHKERR(ierr)
    xv(0:2, zs:zs + zm - 1, xs:xs + xm - 1, ys:ys + ym - 1) => xv1d

    do j = ys, ys + ym - 1
      do i = xs, xs + xm - 1
        do k = zs, zs + zm - 1
          xv(i0, k, i, j) = atm%hhl(i0, atmk(solver%atm, k), i, j)
          xv(i1, k, i, j) = (real(i, ireals) + 0.5_ireals) * atm%dx
          xv(i2, k, i, j) = (real(j, ireals) + 0.5_ireals) * atm%dy
        end do
      end do
    end do
    nullify (xv)
    call VecRestoreArray(coordinates, xv1d, ierr); call CHKERR(ierr)

    call PetscObjectViewFromOptions(PetscObjectCast(coordinates), PetscObjectCast(da), "-pprts_show_coordinates", ierr)
    call CHKERR(ierr)
  end subroutine
#endif

#ifdef HAVE_PETSC
  !> @brief horizontally interpolate/average cell values onto vertices
  !> @details averages the 4 adjacent cell values onto a vertex.
  !>          C_cells should be a box stencil da
  !>          dof on C_cells has to be the same as on C_verts
  !>          and C_verts has to have Nz, Nx+1 and Ny+1 entries
  subroutine interpolate_cell_values_to_vertices(C_cells, cell_vals, C_verts, vert_vals)
    type(t_coord), intent(in) :: C_cells
    real(ireals), contiguous, target, intent(in) :: cell_vals(:, :, :, :)
    type(t_coord), intent(in) :: C_verts
    type(tVec), intent(inout) :: vert_vals

    real(ireals), pointer :: xc(:, :, :, :)
    real(ireals), pointer :: xv(:, :, :, :), xv1d(:)
    integer(iintegers) :: k, i, j
    integer(mpiint) :: ierr

    xc => null()
    xv => null()
    xv1d => null()

    call CHKERR(int(C_cells%glob_xm - C_verts%glob_xm + i1, mpiint), &
      & 'nonconforming size: cells/verts %xe ', C_cells%glob_xm, C_verts%glob_xm)
    call CHKERR(int(C_cells%glob_ym - C_verts%glob_ym + i1, mpiint), &
      & 'nonconforming size: cells/verts %ye ', C_cells%glob_ym, C_verts%glob_ym)
    call CHKERR(int(C_cells%ze - C_verts%ze, mpiint), &
      & 'nonconforming size: cells/verts %ze ', C_cells%ze, C_verts%ze)

    call CHKERR(int(C_cells%dof - C_verts%dof, mpiint), &
      & 'nonconforming size: cells/verts %dof ', C_cells%dof, C_verts%dof)

    xc(0:C_cells%dof - 1, C_cells%zs:C_cells%ze, C_cells%gxs:C_cells%gxe, C_cells%gys:C_cells%gye) &
      & => cell_vals

    call getVecPointer(C_verts%da, vert_vals, xv1d, xv)

    do j = C_verts%ys, C_verts%ye
      do i = C_verts%xs, C_verts%xe
        do k = C_verts%zs, C_verts%ze
          xv(:, k, i, j) = (xc(:, k, i - 1, j - 1) + xc(:, k, i, j - 1) &
                      & + xc(:, k, i - 1, j) + xc(:, k, i, j))*.25_ireals
        end do
      end do
    end do

    nullify (xc)
    call restoreVecPointer(C_verts%da, vert_vals, xv1d, xv)
  end subroutine
#endif

  pure function atmk(atm, k) ! return vertical index value for DMDA grid on atmosphere grid
    integer(iintegers) :: atmk
    integer(iintegers), intent(in) :: k
    type(t_atmosphere), intent(in) :: atm
    atmk = k + atm%icollapse - 1
  end function

  !> @brief: determine tolerances for solvers
#ifdef HAVE_PETSC
  subroutine determine_ksp_tolerances(C, unconstrained_fraction, rtol, atol, maxit, ksp)
    type(tKSP), intent(in), allocatable, optional :: ksp
#else
    subroutine determine_ksp_tolerances(C, unconstrained_fraction, rtol, atol, maxit)
#endif
      type(t_coord), intent(in) :: C
      real(ireals), intent(in) :: unconstrained_fraction
      real(ireals), intent(out) :: rtol, atol
      integer(iintegers), intent(out) :: maxit
      real(ireals) :: rel_atol = 1e-4_ireals
      integer(mpiint) :: myid, ierr
#ifdef HAVE_PETSC
      real(ireals) :: dtol
#endif
      logical, parameter :: ldebug = .false.

      integer(iintegers), parameter :: maxiter = 1000

#ifdef HAVE_PETSC
      if (present(ksp)) then
        if (allocated(ksp)) then
          call KSPGetTolerances(ksp, rtol, atol, dtol, maxit, ierr); call CHKERR(ierr)
          if (ldebug) then
            call mpi_comm_rank(C%comm, myid, ierr); call CHKERR(ierr)
            if (myid .eq. 0) print *, cstr('Read tolerances from ksp', 'red'), rtol, atol, dtol, maxit
          end if
          return
        end if
      end if
#endif

      maxit = maxiter
      rtol = 1e-5_ireals
      atol = rel_atol * real(C%glob_xm * C%glob_ym * C%glob_zm, ireals) * unconstrained_fraction
      atol = max(1e-8_ireals, atol)

      if (ldebug) then
        call mpi_comm_rank(C%comm, myid, ierr); call CHKERR(ierr)
        if (myid .eq. 0) &
          print *, 'KSP ', &
          & '-- tolerances:', rtol, atol, &
          & ':: rel_atol', rel_atol, &
          & ':: total dof', C%dof * C%glob_xm * C%glob_ym * C%glob_zm, &
          & ':: unconstrained fraction', unconstrained_fraction
      end if
    end subroutine

    !> @brief set solar incoming radiation at Top_of_Atmosphere
    !> @details todo: in case we do not have periodic boundaries, we should shine light in from the side of the domain...
    subroutine setup_incSolar(solver, edirTOA, incSolar)
      class(t_solver), target, intent(in) :: solver
      real(ireals), intent(in) :: edirTOA
      real(ireals), target, contiguous, intent(inout) :: incSolar(:, :, :, :)

      real(ireals) :: fac
      integer(iintegers) :: i, j, src
      logical, parameter :: ldebug = .false.
      real(ireals), pointer :: x4d(:, :, :, :)

      associate ( &
          & atm => solver%atm, &
          & sun => solver%sun, &
          & C_dir => solver%C_dir)

        fac = edirTOA * atm%dx * atm%dy / real(solver%dirtop%area_divider, ireals)

        incSolar = zero
        x4d => null()
        x4d(0:C_dir%dof - 1, C_dir%zs:C_dir%ze, C_dir%xs:C_dir%xe, C_dir%ys:C_dir%ye) => incSolar

        do j = C_dir%ys, C_dir%ye
          do i = C_dir%xs, C_dir%xe
            do src = 0, solver%dirtop%dof - 1
              x4d(src, C_dir%zs, i, j) = fac
            end do
          end do
        end do
        nullify (x4d)

        if (solver%myid .eq. 0 .and. ldebug) print *, solver%myid, 'Setup of IncSolar done', edirTOA, &
          & '(', fac, ')'
      end associate

      call set_open_bc()

    contains

      !> @brief with open boundaries, shine light into the sunlit side faces at the domain edges
      !> @details the inflow is that of a horizontally homogeneous surrounding, i.e. of the edge column repeated periodically.
      !>   This includes buildings in the edge column, i.e. there is no inflow into or beneath them.
      !>   Side values are put on the upwind face of the edge column, which, if the sun is in the east/north, is a ghost face
      !>   and hence is moved to its periodic image by adding up the halo
      subroutine set_open_bc()
        logical :: lsun_north, lsun_east
        integer(mpiint) :: ierr
        integer(iintegers) :: i, j, k, src, ioff
        real(ireals), allocatable :: xcol(:, :)
        real(ireals), allocatable, target :: local_incSolar(:, :, :, :)
        real(ireals), pointer :: x4d(:, :, :, :)

        if (.not. solver%lopen_bc) return

        associate ( &
            & sun => solver%sun, &
            & C_dir => solver%C_dir)

          if (C_dir%xs .eq. i0 .or. &
            & C_dir%ys .eq. i0 .or. &
            & C_dir%xe + 1 .eq. C_dir%glob_xm .or. &
            & C_dir%ye + 1 .eq. C_dir%glob_ym) then ! have an outer domain boundary

            allocate (local_incSolar(C_dir%dof, C_dir%zm, C_dir%xm + 2, C_dir%ym + 2), source=zero)
            x4d(0:C_dir%dof - 1, C_dir%zs:C_dir%ze, C_dir%xs - 1:C_dir%xe + 1, C_dir%ys - 1:C_dir%ye + 1) => local_incSolar
            allocate (xcol(0:C_dir%dof - 1, C_dir%zs:C_dir%ze))

            lsun_north = sun%yinc .eq. i0
            lsun_east = sun%xinc .eq. i0

            ! only the ranks that own the upwind domain edge provide inflow
            if (solver%lopen_bc_y .and. &
              & ((lsun_north .and. C_dir%ye + 1 .eq. C_dir%glob_ym) .or. (.not. lsun_north .and. C_dir%ys .eq. i0))) then
              if (lsun_north) then
                j = C_dir%ye
              else
                j = C_dir%ys
              end if
              do i = C_dir%xs, C_dir%xe
                call single_column_solve(solver%OPP, C_dir, i, j, 2_iintegers, xcol)
                do k = C_dir%zs, C_dir%ze - 1
                  do src = 0, solver%dirside%dof - 1
                    ioff = solver%dirtop%dof + solver%dirside%dof + src
                    x4d(ioff, k, i, j + 1 - sun%yinc) = fac * xcol(ioff, k)
                  end do
                end do
              end do
            end if

            if (solver%lopen_bc_x .and. &
              & ((lsun_east .and. C_dir%xe + 1 .eq. C_dir%glob_xm) .or. (.not. lsun_east .and. C_dir%xs .eq. i0))) then
              if (lsun_east) then
                i = C_dir%xe
              else
                i = C_dir%xs
              end if
              do j = C_dir%ys, C_dir%ye
                call single_column_solve(solver%OPP, C_dir, i, j, 1_iintegers, xcol)
                do k = C_dir%zs, C_dir%ze - 1
                  do src = 0, solver%dirside%dof - 1
                    ioff = solver%dirtop%dof + src
                    x4d(ioff, k, i + 1 - sun%xinc, j) = fac * xcol(ioff, k)
                  end do
                end do
              end do
            end if
          end if ! have an outer domain boundary

          ! note: this is collective, ranks without an outer boundary may still own the periodic image of a ghost face
          if (.not. allocated(local_incSolar)) then
            allocate (local_incSolar(C_dir%dof, C_dir%zm, C_dir%xm + 2, C_dir%ym + 2), source=zero)
          end if
          call halo_reduce_5pt(solver%comm, C_dir, local_incSolar, ierr); call CHKERR(ierr)
          incSolar = incSolar + local_incSolar(:, :, 2:C_dir%xm + 1, 2:C_dir%ym + 1)
        end associate
      end subroutine

      !> @brief direct radiation in a single column with periodic boundaries onto itself, for unit incoming flux on each top stream
      subroutine single_column_solve(OPP, C_dir, i, j, iedge_dir, xcol)
        class(t_optprop_cube), intent(in) :: OPP
        type(t_coord), intent(in) :: C_dir
        integer(iintegers), intent(in) :: i, j
        integer(iintegers), intent(in) :: iedge_dir ! 1: column at the x edge, 2: at the y edge
        real(ireals), intent(out) :: xcol(0:, C_dir%zs:)

        integer(iintegers) :: k, ak, src, dst, ntop, nside
        real(ireals) :: dtau
        real(irealLUT) :: lutcoeff(C_dir%dof**2)
        real(ireals), target :: coeff(C_dir%dof**2)
        real(ireals), pointer :: cdir2dir(:, :)
        real(ireals) :: M(C_dir%dof - solver%dirtop%dof, C_dir%dof - solver%dirtop%dof)
        real(ireals) :: rhs(C_dir%dof - solver%dirtop%dof)
        logical :: lsingular

        associate ( &
            & atm => solver%atm, &
            & sun => solver%sun)

          ntop = solver%dirtop%dof
          nside = C_dir%dof - ntop

          xcol = zero
          xcol(0:ntop - 1, C_dir%zs) = one

          do k = C_dir%zs, C_dir%ze - 1
            ak = atmk(atm, k)

            if (atm%l1d(ak)) then

              dtau = atm%kabs(ak, i, j) * atm%dz(ak, i, j) / sun%costheta
              xcol(0:ntop - 1, k + 1) = xcol(0:ntop - 1, k) * exp(-dtau)

            else

              if (iedge_dir .eq. 1 .and. allocated(solver%dir2dir_ghost_x)) then
                ! the column outside of the domain is a regular box that continues the edge column, including its buildings
                coeff = solver%dir2dir_ghost_x(:, k, j)
              else if (iedge_dir .eq. 2 .and. allocated(solver%dir2dir_ghost_y)) then
                coeff = solver%dir2dir_ghost_y(:, k, i)
              else if (allocated(solver%dir2dir)) then
                ! use the coeffs of the solver, they know about buildings in the edge column
                coeff = solver%dir2dir(:, k, i, j)
              else
                call get_coeff( &
                  & OPP, &
                  & atm%kabs(ak, i, j), &
                  & atm%ksca(ak, i, j), &
                  & atm%g(ak, i, j), &
                  & atm%dz(ak, i, j), &
                  & atm%dx, &
                  & .true., &
                  & lutcoeff, &
                  & [real(sun%symmetry_phi, irealLUT), real(sun%theta, irealLUT)], &
                  & lswitch_east=sun%xinc .eq. 0, &
                  & lswitch_north=sun%yinc .eq. 0 &
                  & )
                coeff = real(lutcoeff, ireals)
              end if
              cdir2dir(0:C_dir%dof - 1, 0:C_dir%dof - 1) => coeff(:)

              ! what leaves the column through a side face comes in again at the opposite one,
              ! i.e. the side streams s of a layer obey s = top2side * t + side2side * s
              do dst = 1, nside
                do src = 1, nside
                  M(dst, src) = -cdir2dir(ntop + src - 1, ntop + dst - 1)
                end do
                M(dst, dst) = M(dst, dst) + one
                rhs(dst) = dot_product(cdir2dir(0:ntop - 1, ntop + dst - 1), xcol(0:ntop - 1, k))
              end do
              call solve_dense(M, rhs, lsingular)
              if (lsingular) then
                ! sun close to the horizon and a nearly transparent layer: what leaves through a side comes in again
                ! unattenuated at the opposite one, i.e. the horizontal beam never reaches the bottom of the layer.
                ! Treat the layer as 1D instead, the direct flux at such low sun is negligible anyway.
                dtau = (atm%kabs(ak, i, j) + atm%ksca(ak, i, j)) * atm%dz(ak, i, j) / max(sun%costheta, epsilon(dtau))
                xcol(ntop:C_dir%dof - 1, k) = zero
                xcol(0:ntop - 1, k + 1) = xcol(0:ntop - 1, k) * exp(-dtau)
              else
                xcol(ntop:C_dir%dof - 1, k) = rhs

                do dst = 0, ntop - 1 ! top2bot and side2bot
                  xcol(dst, k + 1) = dot_product(cdir2dir(:, dst), xcol(:, k))
                end do
              end if
            end if
          end do
        end associate
      end subroutine

      !> @brief solve A x = b by gaussian elimination with partial pivoting, solution is returned in b
      !> @details lsingular is set if a pivot is negligible compared to the O(1) entries of A, b is then undefined
      subroutine solve_dense(A, b, lsingular)
        real(ireals), intent(inout) :: A(:, :), b(:)
        logical, intent(out) :: lsingular
        integer(iintegers) :: n, p, r, ipiv
        real(ireals) :: f, tmp(size(b)), tmpb

        lsingular = .false.
        n = size(b, kind=iintegers)
        do p = 1, n
          ipiv = p - 1 + maxloc(abs(A(p:n, p)), dim=1, kind=iintegers)
          if (abs(A(ipiv, p)) .le. 100 * epsilon(f)) then
            lsingular = .true.
            return
          end if
          if (ipiv .ne. p) then
            tmp = A(p, :); A(p, :) = A(ipiv, :); A(ipiv, :) = tmp
            tmpb = b(p); b(p) = b(ipiv); b(ipiv) = tmpb
          end if
          do r = p + 1, n
            f = A(r, p) / A(p, p)
            A(r, p:n) = A(r, p:n) - f * A(p, p:n)
            b(r) = b(r) - f * b(p)
          end do
        end do
        do p = n, 1, -1
          b(p) = (b(p) - dot_product(A(p, p + 1:n), b(p + 1:n))) / A(p, p)
        end do
      end subroutine

    end subroutine

    function get_solution_uid(solutions, opt_solution_uid) result(uid)
      type(t_state_container), allocatable :: solutions(:)
      integer(iintegers), optional, intent(in) :: opt_solution_uid
      integer(iintegers) :: uid
      logical :: lflg1, lflg2
      integer(mpiint) :: ierr

      uid = get_arg(0_iintegers, opt_solution_uid)
      call get_petsc_opt('', '-override_solution_uid', uid, lflg1, ierr); call CHKERR(ierr)
      call get_petsc_opt('', '-pprts_override_solution_uid', uid, lflg2, ierr); call CHKERR(ierr)
      !if (lflg1 .or. lflg2) then
      !  print *, 'Override solutions uid, returning '//toStr(uid)//' instead of '//toStr(get_arg(0_iintegers, opt_solution_uid))
      !end if

      if (.not. is_inrange(uid, lbound(solutions, 1, kind=iintegers), ubound(solutions, 1, kind=iintegers))) then
        call CHKWARN(int(uid, mpiint), "uid ("//toStr(uid)//") is not in range of "// &
          & "preallocated solutions container [ "//&
          & toStr(lbound(solutions, 1))//", "//&
          & toStr(ubound(solutions, 1))//" ]."//new_line('')// &
          & "I will set it to 0 but this has some implications"//new_line('')// &
          & "If you are not sure what you are doing, "// &
          & "you can increase the size of the solutions container to fit all spectral bands")
        uid = 0
      end if
    end function

    !> @brief retrieve transport coefficients from optprop module
    !> @detail this may get the coeffs from a LUT or ANN or whatever and return diff2diff or dir2diff or dir2dir coeffs
    subroutine get_coeff(OPP, kabs, ksca, g, dz, dx, ldir, coeff, &
                         angles, lswitch_east, lswitch_north, opt_vertices)
      class(t_optprop_cube), intent(in) :: OPP
      real(ireals), intent(in) :: kabs, ksca, g, dz, dx
      logical, intent(in) :: ldir
      real(irealLUT), intent(out) :: coeff(:)

      real(irealLUT), intent(in), optional :: angles(2)
      logical, intent(in), optional :: lswitch_east, lswitch_north
      real(ireals), intent(in), optional :: opt_vertices(:)

      logical, parameter :: lenable_cache = .false.
      real(irealLUT), save :: coeff_cache(1000)
      logical :: lcurrent

      real(irealLUT) :: aspect_zx, tauz, w0
      integer(mpiint) :: ierr

      if (lenable_cache) then
        call check_cache(lcurrent)
        if (lcurrent) then
          coeff = coeff_cache(1:size(coeff))
          return
        end if
      end if

      aspect_zx = real(dz / dx, irealLUT)
      w0 = real(ksca / max(kabs + ksca, epsilon(kabs)), irealLUT)
      tauz = real((kabs + ksca) * dz, irealLUT)

      if (present(angles)) then
        aspect_zx = max(OPP%dev%dirconfig%dims(3)%vrange(1), aspect_zx)
        tauz = max(OPP%dev%dirconfig%dims(1)%vrange(1), &
             & min(OPP%dev%dirconfig%dims(1)%vrange(2), tauz))
        w0 = max(OPP%dev%dirconfig%dims(2)%vrange(1), &
             & min(OPP%dev%dirconfig%dims(2)%vrange(2), w0))
      else
        aspect_zx = max(OPP%dev%diffconfig%dims(3)%vrange(1), aspect_zx)
        tauz = max(OPP%dev%diffconfig%dims(1)%vrange(1), &
             & min(OPP%dev%diffconfig%dims(1)%vrange(2), tauz))
        w0 = max(OPP%dev%diffconfig%dims(2)%vrange(1), &
             & min(OPP%dev%diffconfig%dims(2)%vrange(2), w0))
      end if
      !print *,'hit cache'//new_line(''),  &
      !  & 'kabs', kabs,new_line(''), &
      !  & 'ksca', ksca,new_line(''), &
      !  & 'g',    g   ,new_line(''), &
      !  & 'dz',   dz  ,new_line(''), &
      !  & 'ldir', ldir

      call OPP%get_coeff(tauz, w0, real(g, irealLUT), aspect_zx, ldir, coeff, ierr, &
                         angles, lswitch_east, lswitch_north, opt_vertices); call CHKERR(ierr)

      if (lenable_cache) then
        coeff_cache(1:size(coeff)) = coeff
      end if

    contains
      subroutine check_cache(lcurrent)
        logical, intent(out) :: lcurrent

        logical, save :: lpresent_angles = .false.
        logical, save :: c_ldir = .false., c_lswitch_east = .false., c_lswitch_north = .false.
        real(ireals), save :: c_kabs = -1, c_ksca = -1, c_g = -1, c_dz = -1, c_vertices(24) = -1
        real(irealLUT), save :: c_angles(2) = -1

        real(ireals), parameter :: cache_limit = 1e-3 ! rel change cache limit
        real(irealLUT), parameter :: cache_limit2 = cache_limit ! rel change cache limit

        if (.not. lenable_cache) then
          lcurrent = .false.
          return
        end if

        if (.not. rel_approx(c_kabs, kabs, cache_limit)) goto 99
        if (.not. rel_approx(c_ksca, ksca, cache_limit)) goto 99
        if (.not. rel_approx(c_g, g, cache_limit)) goto 99
        if (.not. rel_approx(c_dz, dz, cache_limit)) goto 99
        if (lpresent_angles .neqv. present(angles)) goto 99

        if (present(opt_vertices)) then
          if (any(.not. rel_approx(c_vertices, opt_vertices, cache_limit))) goto 99
        end if

        if (present(angles)) then
          if (any(.not. rel_approx(c_angles, angles, cache_limit2))) goto 99
        end if

        if (c_ldir .neqv. ldir) goto 99
        if (present(lswitch_east)) then
          if (c_lswitch_east .neqv. lswitch_east) goto 99
        end if
        if (present(lswitch_north)) then
          if (c_lswitch_north .neqv. lswitch_north) goto 99
        end if
        lcurrent = .true.
        !print *,'hit cache'//new_line(''),  &
        !  & 'kabs', c_kabs, kabs,new_line(''), &
        !  & 'ksca', c_ksca, ksca,new_line(''), &
        !  & 'g',    c_g   , g   ,new_line(''), &
        !  & 'dz',   c_dz  , dz  ,new_line(''), &
        !  & 'ldir', c_ldir, ldir
        !call CHKERR(1_mpiint, 'DEBUG')
        return

99      continue ! update sample pts and go on to compute them
        !print *,'missed cache'//new_line(''),  &
        !  & 'kabs', c_kabs, kabs,new_line(''), &
        !  & 'ksca', c_ksca, ksca,new_line(''), &
        !  & 'g',    c_g   , g   ,new_line(''), &
        !  & 'dz',   c_dz  , dz  ,new_line(''), &
        !  & 'ldir', c_ldir, ldir

        lcurrent = .false.
        c_kabs = kabs
        c_ksca = ksca
        c_g = g
        c_dz = dz
        c_ldir = ldir
        lpresent_angles = present(angles)
        if (present(angles)) c_angles = angles
        if (present(opt_vertices)) c_vertices = opt_vertices
        if (present(lswitch_east)) c_lswitch_east = lswitch_east
        if (present(lswitch_north)) c_lswitch_north = lswitch_north

      end subroutine
    end subroutine

    !> @brief halo fill for direct radiation [W], i.e. halo_fill_5pt plus the inflow at open domain boundaries
    !> @details v is dim(0:dof-1, zs:ze, gxs:gxe, gys:gye) with the owned part set to solution%edir
    subroutine halo_fill_edir(solver, solution, v, ierr)
      class(t_solver), intent(in) :: solver
      type(t_state_container), intent(in) :: solution
      real(ireals), target, contiguous, intent(inout) :: v(:, :, :, :)
      integer(mpiint), intent(out) :: ierr

      real(ireals), pointer :: x(:, :, :, :)

      call halo_fill_5pt(solver%comm, solver%C_dir, v, ierr); call CHKERR(ierr)
      if (.not. solver%lopen_bc) return

      associate (C => solver%C_dir, dtop => solver%dirtop%dof, dside => solver%dirside%dof)
        x(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => v
        if (allocated(solution%edir_open_bc_x)) then
          x(dtop:dtop + dside - 1, :, C%xe + 1, C%ys:C%ye) = solution%edir_open_bc_x(dtop:dtop + dside - 1, :, :)
        end if
        if (allocated(solution%edir_open_bc_y)) then
          x(dtop + dside:C%dof - 1, :, C%xs:C%xe, C%ye + 1) = solution%edir_open_bc_y(dtop + dside:C%dof - 1, :, :)
        end if
      end associate
    end subroutine

    subroutine deallocate_diff2diff_ghost(solver)
      class(t_solver), intent(inout) :: solver
      if (allocated(solver%diff2diff_ghost_w)) deallocate (solver%diff2diff_ghost_w)
      if (allocated(solver%diff2diff_ghost_e)) deallocate (solver%diff2diff_ghost_e)
      if (allocated(solver%diff2diff_ghost_s)) deallocate (solver%diff2diff_ghost_s)
      if (allocated(solver%diff2diff_ghost_n)) deallocate (solver%diff2diff_ghost_n)
      if (allocated(solver%diff2diff_ghost_sw)) deallocate (solver%diff2diff_ghost_sw)
      if (allocated(solver%diff2diff_ghost_se)) deallocate (solver%diff2diff_ghost_se)
      if (allocated(solver%diff2diff_ghost_nw)) deallocate (solver%diff2diff_ghost_nw)
      if (allocated(solver%diff2diff_ghost_ne)) deallocate (solver%diff2diff_ghost_ne)
    end subroutine

    !> @brief halo fill for diffuse radiation, i.e. halo_fill_5pt plus the fluxes through the open domain boundaries
    !> @details v is dim(0:dof-1, zs:ze, gxs:gxe, gys:gye) with the owned part set to solution%ediff
    !> the edge fluxes are stored in [W], if the solution is in [W/m2] convert them with the scaling of the adjacent edge cells
    subroutine halo_fill_ediff(solver, solution, v, ierr)
      class(t_solver), intent(in) :: solver
      type(t_state_container), intent(in) :: solution
      real(ireals), target, contiguous, intent(inout) :: v(:, :, :, :)
      integer(mpiint), intent(out) :: ierr

      real(ireals), pointer :: x(:, :, :, :)

      call halo_fill_5pt(solver%comm, solver%C_diff, v, ierr); call CHKERR(ierr)
      if (.not. solver%lopen_bc) return

      if (solution%lWm2_diff .and. .not. allocated(solver%diff_scalevec_W_to_Wm2)) &
        & call CHKERR(1_mpiint, 'expected the diff flux scaling vector to be allocated')

      associate (C => solver%C_diff, dtop => solver%difftop%dof, dside => solver%diffside%dof)
        x(0:C%dof - 1, C%zs:C%ze, C%gxs:C%gxe, C%gys:C%gye) => v
        if (allocated(solution%ediff_open_bc_x)) then
          x(dtop:dtop + dside - 1, :, C%xe + 1, C%ys:C%ye) = solution%ediff_open_bc_x(dtop:dtop + dside - 1, :, :)
          if (solution%lWm2_diff) then
            x(dtop:dtop + dside - 1, :, C%xe + 1, C%ys:C%ye) = x(dtop:dtop + dside - 1, :, C%xe + 1, C%ys:C%ye) &
                                                              & * solver%diff_scalevec_W_to_Wm2(dtop + 1:dtop + dside, :, C%xm, :)
          end if
        end if
        if (allocated(solution%ediff_open_bc_y)) then
          x(dtop + dside:C%dof - 1, :, C%xs:C%xe, C%ye + 1) = solution%ediff_open_bc_y(dtop + dside:C%dof - 1, :, :)
          if (solution%lWm2_diff) then
            x(dtop + dside:C%dof - 1, :, C%xs:C%xe, C%ye + 1) = x(dtop + dside:C%dof - 1, :, C%xs:C%xe, C%ye + 1) &
                                                               & * solver%diff_scalevec_W_to_Wm2(dtop + dside + 1:C%dof, :, :, C%ym)
          end if
        end if
      end associate
    end subroutine

    !> Forward halo fill (interior → ghost). Mirrors DMGlobalToLocal.
    !> v is (1:dof, 1:zm, 1:gxm, 1:gym) in assumed-shape (1-based).
    !> Interior: 2..gxm-1 (x), 2..gym-1 (y). Ghosts: 1 and gxm (x), 1 and gym (y).
    subroutine halo_fill_5pt(comm, C, v, ierr)
      use mpi
      integer(mpiint), intent(in) :: comm
      type(t_coord), intent(in) :: C
      real(ireals), intent(inout) :: v(:, :, :, :)
      integer(mpiint), intent(out) :: ierr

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

      allocate (se(size(v, 1), size(v, 2), size(v, 4))); se = zero
      allocate (sw(size(v, 1), size(v, 2), size(v, 4))); sw = zero
      allocate (re(size(v, 1), size(v, 2), size(v, 4))); re = zero
      allocate (rw(size(v, 1), size(v, 2), size(v, 4))); rw = zero
      allocate (sn(size(v, 1), size(v, 2), size(v, 3) - 2)); sn = zero
      allocate (ss(size(v, 1), size(v, 2), size(v, 3) - 2)); ss = zero
      allocate (rn(size(v, 1), size(v, 2), size(v, 3) - 2)); rn = zero
      allocate (rs(size(v, 1), size(v, 2), size(v, 3) - 2)); rs = zero

      se = v(:, :, gxm - 1, :)
      sw = v(:, :, 2, :)
      sn = v(:, :, 2:gxm - 1, gym - 1)
      ss = v(:, :, 2:gxm - 1, 2)

      call MPI_Irecv(rw, size(rw, kind=mpiint), imp_ireals, nw, 16, comm, rqs(1), ierr)
      call MPI_Irecv(re, size(re, kind=mpiint), imp_ireals, ne, 10, comm, rqs(2), ierr)
      call MPI_Irecv(rs, size(rs, kind=mpiint), imp_ireals, ns, 22, comm, rqs(3), ierr)
      call MPI_Irecv(rn, size(rn, kind=mpiint), imp_ireals, nn, 4, comm, rqs(4), ierr)
      call MPI_Isend(se, size(se, kind=mpiint), imp_ireals, ne, 16, comm, rqs(5), ierr)
      call MPI_Isend(sw, size(sw, kind=mpiint), imp_ireals, nw, 10, comm, rqs(6), ierr)
      call MPI_Isend(sn, size(sn, kind=mpiint), imp_ireals, nn, 22, comm, rqs(7), ierr)
      call MPI_Isend(ss, size(ss, kind=mpiint), imp_ireals, ns, 4, comm, rqs(8), ierr)
      call MPI_Waitall(8_mpiint, rqs, sts, ierr)

      v(:, :, 1, :) = rw
      v(:, :, gxm, :) = re
      v(:, :, 2:gxm - 1, 1) = rs
      v(:, :, 2:gxm - 1, gym) = rn
    end subroutine

    !> Reverse halo reduce (ghost → interior, ADD_VALUES). Mirrors DMLocalToGlobal(ADD_VALUES).
    !> Sends ghost cell values to neighbors who add them onto their interior boundary cells,
    !> then zeros own ghost cells.
    subroutine halo_reduce_5pt(comm, C, v, ierr)
      use mpi
      integer(mpiint), intent(in) :: comm
      type(t_coord), intent(in) :: C
      real(ireals), intent(inout) :: v(:, :, :, :)
      integer(mpiint), intent(out) :: ierr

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

      allocate (se(size(v, 1), size(v, 2), size(v, 4))); se = zero
      allocate (sw(size(v, 1), size(v, 2), size(v, 4))); sw = zero
      allocate (re(size(v, 1), size(v, 2), size(v, 4))); re = zero
      allocate (rw(size(v, 1), size(v, 2), size(v, 4))); rw = zero
      allocate (sn(size(v, 1), size(v, 2), size(v, 3) - 2)); sn = zero
      allocate (ss(size(v, 1), size(v, 2), size(v, 3) - 2)); ss = zero
      allocate (rn(size(v, 1), size(v, 2), size(v, 3) - 2)); rn = zero
      allocate (rs(size(v, 1), size(v, 2), size(v, 3) - 2)); rs = zero

      ! Send ghost cells to owners; use same tag scheme as halo_fill_5pt.
      se = v(:, :, gxm, :)
      sw = v(:, :, 1, :)
      sn = v(:, :, 2:gxm - 1, gym)
      ss = v(:, :, 2:gxm - 1, 1)

      call MPI_Irecv(rw, size(rw, kind=mpiint), imp_ireals, nw, 16, comm, rqs(1), ierr)
      call MPI_Irecv(re, size(re, kind=mpiint), imp_ireals, ne, 10, comm, rqs(2), ierr)
      call MPI_Irecv(rs, size(rs, kind=mpiint), imp_ireals, ns, 22, comm, rqs(3), ierr)
      call MPI_Irecv(rn, size(rn, kind=mpiint), imp_ireals, nn, 4, comm, rqs(4), ierr)
      call MPI_Isend(se, size(se, kind=mpiint), imp_ireals, ne, 16, comm, rqs(5), ierr)
      call MPI_Isend(sw, size(sw, kind=mpiint), imp_ireals, nw, 10, comm, rqs(6), ierr)
      call MPI_Isend(sn, size(sn, kind=mpiint), imp_ireals, nn, 22, comm, rqs(7), ierr)
      call MPI_Isend(ss, size(ss, kind=mpiint), imp_ireals, ns, 4, comm, rqs(8), ierr)
      call MPI_Waitall(8_mpiint, rqs, sts, ierr)

      v(:, :, 2, :) = v(:, :, 2, :) + rw
      v(:, :, gxm - 1, :) = v(:, :, gxm - 1, :) + re
      v(:, :, 2:gxm - 1, 2) = v(:, :, 2:gxm - 1, 2) + rs
      v(:, :, 2:gxm - 1, gym - 1) = v(:, :, 2:gxm - 1, gym - 1) + rn

      v(:, :, 1, :) = zero
      v(:, :, gxm, :) = zero
      v(:, :, 2:gxm - 1, 1) = zero
      v(:, :, 2:gxm - 1, gym) = zero
    end subroutine

    !> Separable box-blur convolution on a 2D surface array, pure-MPI version.
    !> Replicates dmda_convolve_ediff_srfc from petsc_helpers.F90 without PETSc.
    !> arr(dof, xm, ym) — local interior values (no ghost cells on input/output).
    subroutine convolve_ediff_srfc(comm, C, kernel_width, arr)
      use mpi
      integer(mpiint), intent(in) :: comm
      type(t_coord), intent(in) :: C
      integer(iintegers), intent(in) :: kernel_width
      real(ireals), intent(inout) :: arr(:, :, :)

      integer(iintegers) :: dof, xm, ym, kw, idof
      integer(mpiint) :: nw, ne, ns, nn, mpierr
      integer(mpiint) :: rqs(4), sts(MPI_STATUS_SIZE, 4)
      real(ireals), allocatable :: wg(:, :, :)
      real(ireals), allocatable :: se(:, :, :), sw(:, :, :), sn(:, :, :), ss(:, :, :)
      real(ireals), allocatable :: re(:, :, :), rw(:, :, :), rn(:, :, :), rs(:, :, :)

      dof = size(arr, 1, kind=iintegers)
      xm = size(arr, 2, kind=iintegers)
      ym = size(arr, 3, kind=iintegers)
      kw = kernel_width

      nw = int(C%neighbors(10), mpiint)
      ne = int(C%neighbors(16), mpiint)
      ns = int(C%neighbors(4), mpiint)
      nn = int(C%neighbors(22), mpiint)

      ! Allocate extended array: kw ghost cells on each side in x and y.
      ! Interior at wg(:, kw+1:kw+xm, kw+1:kw+ym).
      allocate (wg(dof, xm + 2 * kw, ym + 2 * kw), source=zero)
      wg(:, kw + 1:xm + kw, kw + 1:ym + kw) = arr

      ! Pass 1: fill x-ghosts using periodic MPI exchange (interior y rows only).
      allocate (se(dof, kw, ym)); allocate (re(dof, kw, ym)); re = zero
      allocate (sw(dof, kw, ym)); allocate (rw(dof, kw, ym)); rw = zero
      se = wg(:, xm + 1:xm + kw, kw + 1:ym + kw)
      sw = wg(:, kw + 1:2 * kw, kw + 1:ym + kw)
      call MPI_Irecv(rw, size(rw, kind=mpiint), imp_ireals, nw, 16, comm, rqs(1), mpierr)
      call MPI_Irecv(re, size(re, kind=mpiint), imp_ireals, ne, 10, comm, rqs(2), mpierr)
      call MPI_Isend(se, size(se, kind=mpiint), imp_ireals, ne, 16, comm, rqs(3), mpierr)
      call MPI_Isend(sw, size(sw, kind=mpiint), imp_ireals, nw, 10, comm, rqs(4), mpierr)
      call MPI_Waitall(4_mpiint, rqs, sts, mpierr)
      wg(:, 1:kw, kw + 1:ym + kw) = rw
      wg(:, xm + kw + 1:xm + 2 * kw, kw + 1:ym + kw) = re
      deallocate (se, sw, re, rw)

      ! Pass 2: fill y-ghosts including corner positions (full x with x-ghosts now populated).
      allocate (sn(dof, xm + 2 * kw, kw)); allocate (rn(dof, xm + 2 * kw, kw)); rn = zero
      allocate (ss(dof, xm + 2 * kw, kw)); allocate (rs(dof, xm + 2 * kw, kw)); rs = zero
      sn = wg(:, :, ym + 1:ym + kw)
      ss = wg(:, :, kw + 1:2 * kw)
      call MPI_Irecv(rs, size(rs, kind=mpiint), imp_ireals, ns, 22, comm, rqs(1), mpierr)
      call MPI_Irecv(rn, size(rn, kind=mpiint), imp_ireals, nn, 4, comm, rqs(2), mpierr)
      call MPI_Isend(sn, size(sn, kind=mpiint), imp_ireals, nn, 22, comm, rqs(3), mpierr)
      call MPI_Isend(ss, size(ss, kind=mpiint), imp_ireals, ns, 4, comm, rqs(4), mpierr)
      call MPI_Waitall(4_mpiint, rqs, sts, mpierr)
      wg(:, :, 1:kw) = rs
      wg(:, :, ym + kw + 1:ym + 2 * kw) = rn
      deallocate (sn, ss, rn, rs)

      do idof = 1, dof
        call box_filter(wg(idof, :, :), kw)
      end do

      arr = wg(:, kw + 1:xm + kw, kw + 1:ym + kw)

    contains

      subroutine box_filter(im, kernel_width)
        real(ireals), intent(inout) :: im(:, :)
        integer(iintegers), intent(in) :: kernel_width

        real(ireals), dimension(size(im, 1), size(im, 2)) :: tmp
        real(ireals), dimension(size(im, 2), size(im, 1)) :: tmp_T, im_T
        integer(iintegers), parameter :: iter = 1

        im_T = transpose(im)
        call box_blur_1d(im_T, kernel_width, iter, tmp_T)
        tmp = transpose(tmp_T)
        call box_blur_1d(tmp, kernel_width, iter, im)
      end subroutine

      subroutine box_blur_1d(im, k, iter, img)
        real(ireals), intent(in) :: im(:, :)
        real(ireals), dimension(size(im, 1), size(im, 2)), intent(out) :: img
        integer(iintegers), intent(in) :: k, iter

        real(ireals), dimension(size(im, 1), size(im, 2)) :: tmp
        integer(iintegers) :: inc, l, r, ki, x, i, lb, ub

        img = im

        do x = 1, iter
          lb = 1
          ub = size(img, 2)
          tmp(:, lb) = img(:, lb)
          inc = -1
          l = lb
          do ki = 1, k
            l = l + inc
            if (l .eq. lb - 1) then; l = lb; inc = 1; end if
            if (l .eq. ub + 1) then; l = ub; inc = -1; end if
            tmp(:, lb) = tmp(:, lb) + img(:, l)
          end do
          r = lb
          inc = 1
          do ki = 1, k
            r = r + inc
            if (r .eq. ub + 1) then; r = ub; inc = -1; end if
            if (r .eq. lb - 1) then; r = lb; inc = 1; end if
            tmp(:, lb) = tmp(:, lb) + img(:, r)
          end do
          do i = lb + 1, ub
            l = i - 1
            inc = -1
            do ki = 1, k
              l = l + inc
              if (l .eq. lb - 1) then; l = lb; inc = 1; end if
              if (l .eq. ub + 1) then; l = ub; inc = -1; end if
            end do
            r = i
            inc = 1
            do ki = 1, k
              r = r + inc
              if (r .eq. ub + 1) then; r = ub; inc = -1; end if
              if (r .eq. lb - 1) then; r = lb; inc = 1; end if
            end do
            tmp(:, i) = tmp(:, i - 1) + img(:, r) - img(:, l)
          end do
          img = tmp
        end do

        img = img * (1.0_ireals / real(2 * k + 1, ireals))**iter
      end subroutine

    end subroutine

    end module
