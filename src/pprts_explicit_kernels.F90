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

!> OpenMP kernels of the explicit diffuse solver, see m_pprts_sor
!> This file is compiled twice: as it is, for the CPU, and through pprts_explicit_gpu_kernels.F90, for the GPU.
!> All loops are the same, the differences are defined here:
!>  - the names of the routines
!>  - the OpenMP directive; without OpenMP, the CPU version is serial
!> The arrays have the same layout on the host and on the device, streams first: x(d, k, i, j) is stream d of x at the
!> top face of layer k, coeffs(s, d, k, n) the coefficient from stream s to d in column n. A column is contiguous, which is
!> what the sweep reads, and the host arrays can be copied to the device as they are.
!> It only uses the module m_tenstr_kernel_kinds and only has external procedures with explicit shape arrays, so that it can be
!> compiled with a different compiler than the rest of TenStream, see GPU_Fortran_COMPILER in CMakeLists.txt.
!> Arrays stay on the device between the tenstr_gpu_ routines that map and unmap them, kernels just use them there.
!> COLLAPSE_NEST(n) parallelizes a nest of n loops: all of them on the GPU, only the outer two on the CPU,
!> where the compiler can then still vectorize the inner ones (4-5 times faster for the norm with gfortran)
!> The sweep updates each column with a thread on the CPU and with a team of threads on the GPU, which share the
!> streams of each layer (TEAM_DO, empty on the CPU): a thread per column is too few threads for a GPU.
!> The loop construct maps teams and threads directly to CUDA blocks and threads, a parallel region per column with
!> worksharing loops instead was not faster than a thread per column (nvfortran 25.11)
#define FIELD_SHAPE 0:ndof - 1, 0:nz, 0:nx + 1, 0:ny + 1
#define COEFF_SHAPE 0:ndof - 1, 0:ndof - 1, 0:nz - 1, ncol
#ifdef TENSTR_GPU
#define SWEEP tenstr_gpu_sweep
#define COPY_FIELD tenstr_gpu_copy_field
#define UPDATE_NORM tenstr_gpu_update_norm
#define AXPBY tenstr_gpu_axpby
#define DOT tenstr_gpu_dot
#define PACK_FACE tenstr_gpu_pack_face
#define UNPACK_FACE tenstr_gpu_unpack_face
#define MOVE_FACE tenstr_gpu_move_face
#define LUT_INTERP tenstr_gpu_lut_interp
#define PARALLEL_DO target teams distribute parallel do
#define COLLAPSE_NEST(n) collapse(n)
#define FROM_DEVICE(v) map(from: v)
#define TO_DEVICE(v) map(to: v)
#define COLUMNS target teams loop thread_limit(32) private(xin, i, j, ib, jb, l, k, nd, w)
#ifdef __NVCOMPILER
#define TEAM_DO !$omp loop bind(parallel) private(s, sigma, ii, jj, kk)
#else
! other compilers run it on the CPU, gfortran does not allow bind(parallel) here
#define TEAM_DO !$omp loop private(s, sigma, ii, jj, kk)
#endif
#else
#define SWEEP tenstr_cpu_sweep
#define COPY_FIELD tenstr_cpu_copy_field
#define UPDATE_NORM tenstr_cpu_update_norm
#define AXPBY tenstr_cpu_axpby
#define DOT tenstr_cpu_dot
#define PACK_FACE tenstr_cpu_pack_face
#define UNPACK_FACE tenstr_cpu_unpack_face
#define MOVE_FACE tenstr_cpu_move_face
#define LUT_INTERP tenstr_cpu_lut_interp
#define PARALLEL_DO parallel do
#define COLLAPSE_NEST(n) collapse(2)
#define FROM_DEVICE(v)
#define TO_DEVICE(v)
#define COLUMNS parallel do private(xin, i, j, ib, jb, l, k, s, d, nd, w, sigma, ii, jj, kk)
#define TEAM_DO
#endif

!> update the columns n1:n2, no two of them are neighbors, i.e. the order does not matter
!> ghost columns (di or dj are not 0) use the sources and the incoming streams at the top of their edge column.
!> Incoming streams on their outer faces were eliminated, see eliminate_outer_faces in m_pprts_sor
subroutine SWEEP(nx, ny, nz, ndof, ntop, nside, ncol, n1, n2, idown, omega, &
    & ci, cj, di, dj, ic, soff, inv, nupdate, albedo, coeffs, b, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nx, ny, nz, ndof, ntop, nside, ncol, n1, n2
  integer(iintegers), intent(in) :: idown ! 1: downward sweep, 0: upward
  real(ireals), intent(in) :: omega
  integer(iintegers), intent(in) :: ci(ncol), cj(ncol), di(ncol), dj(ncol), ic(ncol)
  integer(iintegers), intent(in) :: soff(0:ndof - 1), inv(0:ntop - 1), nupdate(0:nz - 1)
  real(ireals), intent(in) :: albedo(ncol)
  real(ireals), intent(in) :: coeffs(COEFF_SHAPE)
  real(ireals), intent(in) :: b(FIELD_SHAPE)
  real(ireals), intent(inout) :: x(FIELD_SHAPE)

  integer(iintegers) :: n, l, k, s, d, i, j, ib, jb, ii, jj, kk, nd
  real(ireals) :: xin(0:max_dof - 1), sigma, w

!$omp COLUMNS
  do n = n1, n2
    i = ci(n)
    j = cj(n)
    ib = i + di(n)
    jb = j + dj(n)

    if (ib .ne. i .or. jb .ne. j) then
      do s = 0, ntop - 1
        if (soff(s) .eq. 0) x(s, 0, i, j) = x(s, 0, ib, jb)
      end do
    end if

    do l = 0, nz ! nz layers and the surface, which is either the last or the first one
      k = merge(l, nz - l, idown .eq. 1)

      if (k .eq. nz) then
        TEAM_DO
        do d = 0, ntop - 1
          if (soff(d) .eq. 1) x(d, nz, i, j) = b(d, nz, ib, jb) + x(inv(d), nz, i, j) * albedo(n)
        end do
        cycle
      end if

      nd = nupdate(k)
      w = merge(omega, 1._ireals, nd .eq. ndof) ! no relaxation in 1D layers

      ! incoming streams, or b for those that were eliminated
      TEAM_DO
      do s = 0, nd - 1
        if (s .lt. ntop) then
          xin(s) = x(s, k + soff(s), i, j)
        else if (s .lt. ntop + nside) then
          if (di(n) .eq. 1 - 2 * soff(s)) then
            xin(s) = b(s, k, ib + 1 - soff(s), jb)
          else
            xin(s) = x(s, k, i + soff(s), j)
          end if
        else if (dj(n) .eq. 1 - 2 * soff(s)) then
          xin(s) = b(s, k, ib, jb + 1 - soff(s))
        else
          xin(s) = x(s, k, i, j + soff(s))
        end if
      end do

      TEAM_DO
      do d = 0, nd - 1
        sigma = 0._ireals
        do s = 0, nd - 1
          sigma = sigma + xin(s) * coeffs(s, d, k, ic(n))
        end do
        ii = 0; jj = 0; kk = 0 ! offset of the face where the stream leaves the cell
        if (d .lt. ntop) then
          kk = 1 - soff(d)
        else if (d .lt. ntop + nside) then
          ii = 1 - soff(d)
        else
          jj = 1 - soff(d)
        end if
        if (i + ii .le. nx + 1 .and. j + jj .le. ny + 1) then ! x does not have the outer faces of the ghost columns
          x(d, k + kk, i + ii, j + jj) = (1._ireals - w) * x(d, k + kk, i + ii, j + jj) &
            & + w * (b(d, k + kk, ib + ii, jb + jj) + sigma)
        end if
      end do
    end do
  end do
end subroutine

!> copy some streams on the face iface (x index if axis is 1, otherwise y index) to a buffer on the host
subroutine PACK_FACE(axis, iface, ncross, m, streams, nx, ny, nz, ndof, x, buf)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: axis, iface, ncross, m, nx, ny, nz, ndof, streams(m)
  real(ireals), intent(in) :: x(FIELD_SHAPE)
  real(ireals), intent(out) :: buf(m, 0:nz, 0:ncross + 1)
  integer(iintegers) :: l, k, c, i, j
!$omp PARALLEL_DO COLLAPSE_NEST(3) private(i, j) TO_DEVICE(streams) FROM_DEVICE(buf)
  do c = 0, ncross + 1
    do k = 0, nz
      do l = 1, m
        i = merge(iface, c, axis .eq. 1)
        j = merge(c, iface, axis .eq. 1)
        buf(l, k, c) = x(streams(l), k, i, j)
      end do
    end do
  end do
end subroutine

!> the other way round
subroutine UNPACK_FACE(axis, iface, ncross, m, streams, nx, ny, nz, ndof, buf, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: axis, iface, ncross, m, nx, ny, nz, ndof, streams(m)
  real(ireals), intent(in) :: buf(m, 0:nz, 0:ncross + 1)
  real(ireals), intent(inout) :: x(FIELD_SHAPE)
  integer(iintegers) :: l, k, c, i, j
!$omp PARALLEL_DO COLLAPSE_NEST(3) private(i, j) TO_DEVICE(streams) TO_DEVICE(buf)
  do c = 0, ncross + 1
    do k = 0, nz
      do l = 1, m
        i = merge(iface, c, axis .eq. 1)
        j = merge(c, iface, axis .eq. 1)
        x(streams(l), k, i, j) = buf(l, k, c)
      end do
    end do
  end do
end subroutine

!> copy some streams from face isrc to face idst
subroutine MOVE_FACE(axis, isrc, idst, ncross, m, streams, nx, ny, nz, ndof, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: axis, isrc, idst, ncross, m, nx, ny, nz, ndof, streams(m)
  real(ireals), intent(inout) :: x(FIELD_SHAPE)
  integer(iintegers) :: l, k, c
!$omp PARALLEL_DO COLLAPSE_NEST(3) TO_DEVICE(streams)
  do c = 0, ncross + 1
    do k = 0, nz
      do l = 1, m
        if (axis .eq. 1) then
          x(streams(l), k, idst, c) = x(streams(l), k, isrc, c)
        else
          x(streams(l), k, c, idst) = x(streams(l), k, c, isrc)
        end if
      end do
    end do
  end do
end subroutine

!> 2-norm of x - xold without the halo, accumulated in double precision:
!> in single precision, a sum stagnates once it is 2**24 times larger than the terms, i.e. for large domains
!> The loops are in the order of the storage, so it does not matter which dimension is which,
!> n is the size of each dimension and h the width of its halo
subroutine UPDATE_NORM(n, h, x, xold, r)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: n(4), h(4)
  real(ireals), intent(in), dimension(n(1), n(2), n(3), n(4)) :: x, xold
  real(ireals), intent(out) :: r
  real(real64) :: s
  integer(iintegers) :: i1, i2, i3, i4
  s = 0
!$omp PARALLEL_DO COLLAPSE_NEST(4) reduction(+:s)
  do i4 = 1 + h(4), n(4) - h(4)
    do i3 = 1 + h(3), n(3) - h(3)
      do i2 = 1 + h(2), n(2) - h(2)
        do i1 = 1 + h(1), n(1) - h(1)
          s = s + (real(x(i1, i2, i3, i4), real64) - xold(i1, i2, i3, i4))**2
        end do
      end do
    end do
  end do
  r = real(sqrt(s), ireals)
end subroutine

subroutine COPY_FIELD(n, src, dst)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: n
  real(ireals), intent(in) :: src(n)
  real(ireals), intent(inout) :: dst(n)
  integer(iintegers) :: i
!$omp PARALLEL_DO
  do i = 1, n
    dst(i) = src(i)
  end do
end subroutine

!> y = a * x + b * y
subroutine AXPBY(n, a, x, b, y)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: n
  real(ireals), intent(in) :: a, b, x(n)
  real(ireals), intent(inout) :: y(n)
  integer(iintegers) :: i
!$omp PARALLEL_DO
  do i = 1, n
    y(i) = a * x(i) + b * y(i)
  end do
end subroutine

!> inner product of x and y in the index range lo:hi, in double precision and in the order of the storage, see UPDATE_NORM
subroutine DOT(n, lo, hi, x, y, r)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: n(4), lo(4), hi(4)
  real(ireals), intent(in), dimension(n(1), n(2), n(3), n(4)) :: x, y
  real(real64), intent(out) :: r
  real(real64) :: s
  integer(iintegers) :: i1, i2, i3, i4
  s = 0
!$omp PARALLEL_DO COLLAPSE_NEST(4) reduction(+:s)
  do i4 = lo(4), hi(4)
    do i3 = lo(3), hi(3)
      do i2 = lo(2), hi(2)
        do i1 = lo(1), hi(1)
          s = s + real(x(i1, i2, i3, i4), real64) * y(i1, i2, i3, i4)
        end do
      end do
    end do
  end do
  r = s
end subroutine

!> multilinear interpolation in a lookup table for one row of cells, on the GPU, see tenstr_gpu_lut_map and tenstr_gpu_lut_put_row
!> does the same as find_real_location and interp_vec_bilinear_iterative, the axes have to be ascending
!> cells where the first coordinate is negative are skipped, their result is zero
subroutine LUT_INTERP(ndim, nmax, n, axes, offsets, snap, nv, ntab, lut, nz, nx, pts, c)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: ndim, nmax, nv, ntab, nz, nx
  integer(iintegers), intent(in) :: n(ndim), offsets(ndim)
  real(irealLUT), intent(in) :: axes(nmax, ndim), snap
  real(irealLUT), intent(in) :: lut(nv, ntab)
  real(irealLUT), intent(in) :: pts(ndim, nz, nx)
  real(ireals), intent(inout) :: c(nv, nz, nx)

  integer(iintegers) :: k, i, d, m, lo, hi, mid, ninterp, base, ofs, ib
  integer(iintegers) :: step(max_dim)
  real(irealLUT) :: whi(max_dim), val, p, w

!$omp PARALLEL_DO collapse(2) private(d, m, lo, hi, mid, ninterp, base, ofs, ib, step, whi, val, p, w)
  do i = 1, nx
    do k = 1, nz
      do m = 1, nv
        c(m, k, i) = 0._ireals
      end do
      if (pts(1, k, i) .ge. 0._ireallut) then

        ninterp = 0
        base = 1
        do d = 1, ndim
          val = pts(d, k, i)
          lo = 1
          hi = n(d)
          do while (hi - lo .gt. 1)
            mid = (lo + hi) / 2
            if (val .lt. axes(mid, d)) then
              hi = mid
            else
              lo = mid
            end if
          end do
          p = real(lo, irealLUT)
          if (hi .gt. lo) p = p + (val - axes(lo, d)) / (axes(hi, d) - axes(lo, d))
          p = min(max(1._ireallut, p), real(n(d), irealLUT))

          lo = int(p)
          w = p - real(lo, irealLUT)
          if (w .lt. snap .or. w .gt. 1._ireallut - snap) then
            base = base + offsets(d) * (nint(p) - 1)
          else
            base = base + offsets(d) * (lo - 1)
            ninterp = ninterp + 1
            step(ninterp) = offsets(d)
            whi(ninterp) = w
          end if
        end do

        do ib = 0, 2**ninterp - 1
          ofs = base
          w = 1._ireallut
          do d = 1, ninterp
            if (btest(ib, d - 1)) then
              ofs = ofs + step(d)
              w = w * whi(d)
            else
              w = w * (1._ireallut - whi(d))
            end if
          end do
          do m = 1, nv
            c(m, k, i) = c(m, k, i) + w * lut(m, ofs)
          end do
        end do
      end if
    end do
  end do
end subroutine

! the rest moves data between the host and the device
#ifdef TENSTR_GPU

subroutine tenstr_gpu_map_streams(nz, ndof, ntop, soff, inv, nupdate)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nz, ndof, ntop, soff(0:ndof - 1), inv(0:ntop - 1), nupdate(0:nz - 1)
!$omp target enter data map(to: soff, inv, nupdate)
end subroutine

subroutine tenstr_gpu_unmap_streams(nz, ndof, ntop, soff, inv, nupdate)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nz, ndof, ntop, soff(0:ndof - 1), inv(0:ntop - 1), nupdate(0:nz - 1)
!$omp target exit data map(delete: soff, inv, nupdate)
end subroutine

!> copies the columns and their coefficients to the device, as they are on the host
subroutine tenstr_gpu_map_columns(nz, ndof, ncol, ci, cj, di, dj, ic, albedo, coeffs)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nz, ndof, ncol, ci(ncol), cj(ncol), di(ncol), dj(ncol), ic(ncol)
  real(ireals), intent(in) :: albedo(ncol), coeffs(COEFF_SHAPE)
!$omp target enter data map(to: ci, cj, di, dj, ic, albedo, coeffs)
end subroutine

subroutine tenstr_gpu_unmap_columns(nz, ndof, ncol, ci, cj, di, dj, ic, albedo, coeffs)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nz, ndof, ncol, ci(ncol), cj(ncol), di(ncol), dj(ncol), ic(ncol)
  real(ireals), intent(in) :: albedo(ncol), coeffs(COEFF_SHAPE)
!$omp target exit data map(delete: ci, cj, di, dj, ic, albedo, coeffs)
end subroutine

!> allocates a field on the device, without copying it
subroutine tenstr_gpu_map_field(nx, ny, nz, ndof, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nx, ny, nz, ndof
  real(ireals), intent(in) :: x(FIELD_SHAPE)
!$omp target enter data map(alloc: x)
end subroutine

subroutine tenstr_gpu_unmap_field(nx, ny, nz, ndof, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nx, ny, nz, ndof
  real(ireals), intent(in) :: x(FIELD_SHAPE)
!$omp target exit data map(delete: x)
end subroutine

!> copies a field to the device, see tenstr_gpu_get_field
subroutine tenstr_gpu_put_field(nx, ny, nz, ndof, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nx, ny, nz, ndof
  real(ireals), intent(in) :: x(FIELD_SHAPE)
!$omp target enter data map(to: x)
end subroutine

!> copies a field back to the host and frees it on the device
subroutine tenstr_gpu_get_field(nx, ny, nz, ndof, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nx, ny, nz, ndof
  real(ireals), intent(inout) :: x(FIELD_SHAPE)
!$omp target exit data map(from: x)
end subroutine

!> page-locks (mode 1) or releases (mode 0) the host memory of x, which makes copies to and from the device faster.
!> It is expensive, i.e. for arrays that are copied many times, call it after the device is in use. ierr: 0 on success, -1 without CUDA driver, otherwise the CUresult of the driver.
!> The driver is looked up at runtime, so that the library does not depend on it and other compilers can compile this file.
subroutine tenstr_gpu_pin(mode, n, x, ierr)
  use iso_c_binding
  use iso_fortran_env, only: int64
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: mode
  integer(int64), intent(in) :: n ! number of elements, can be more than huge(iintegers)
  real(ireals), intent(in) :: x(n) ! passed by reference to the driver: no target, callers need no explicit interface
  integer(iintegers), intent(out) :: ierr

  interface
    function dlopen(name, flags) bind(c, name='dlopen')
      import :: c_ptr, c_char, c_int
      character(kind=c_char), intent(in) :: name(*)
      integer(c_int), value :: flags
      type(c_ptr) :: dlopen
    end function
    function dlsym(handle, name) bind(c, name='dlsym')
      import :: c_ptr, c_funptr, c_char
      type(c_ptr), value :: handle
      character(kind=c_char), intent(in) :: name(*)
      type(c_funptr) :: dlsym
    end function
    function cu_register(p, nbytes, flags) bind(c)
      import :: c_size_t, c_int
      type(*), intent(in) :: p(*)
      integer(c_size_t), value :: nbytes
      integer(c_int), value :: flags
      integer(c_int) :: cu_register
    end function
    function cu_unregister(p) bind(c)
      import :: c_int
      type(*), intent(in) :: p(*)
      integer(c_int) :: cu_unregister
    end function
  end interface
  integer(c_int), parameter :: rtld_now = 2
  procedure(cu_register), pointer :: register
  procedure(cu_unregister), pointer :: unregister
  type(c_ptr) :: lib
  type(c_funptr) :: f

  ierr = -1
  lib = dlopen('libcuda.so.1'//c_null_char, rtld_now)
  if (.not. c_associated(lib)) return
  if (mode .eq. 1) then
    f = dlsym(lib, 'cuMemHostRegister_v2'//c_null_char)
    if (.not. c_associated(f)) return
    call c_f_procpointer(f, register)
    ierr = register(x, int(n, c_size_t) * storage_size(x) / 8, 0_c_int)
  else
    f = dlsym(lib, 'cuMemHostUnregister'//c_null_char)
    if (.not. c_associated(f)) return
    call c_f_procpointer(f, unregister)
    ierr = unregister(x)
  end if
end subroutine

!> copy a lookup table to the device
subroutine tenstr_gpu_lut_map(ndim, nmax, n, axes, offsets, nv, ntab, lut)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: ndim, nmax, nv, ntab
  integer(iintegers), intent(in) :: n(ndim), offsets(ndim)
  real(irealLUT), intent(in) :: axes(nmax, ndim), lut(nv, ntab)
!$omp target enter data map(to: n, axes, offsets, lut)
end subroutine

subroutine tenstr_gpu_lut_unmap(ndim, nmax, n, axes, offsets, nv, ntab, lut)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: ndim, nmax, nv, ntab
  integer(iintegers), intent(in) :: n(ndim), offsets(ndim)
  real(irealLUT), intent(in) :: axes(nmax, ndim), lut(nv, ntab)
!$omp target exit data map(delete: n, axes, offsets, lut)
end subroutine

!> copy the coordinates of one row of cells to the device and allocate the result there
subroutine tenstr_gpu_lut_put_row(ndim, nv, nz, nx, pts, c)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: ndim, nv, nz, nx
  real(irealLUT), intent(in) :: pts(ndim, nz, nx)
  real(ireals), intent(in) :: c(nv, nz, nx)
!$omp target enter data map(to: pts) map(alloc: c)
end subroutine

!> copy the result of one row to the host and free the device memory of the row
subroutine tenstr_gpu_lut_get_row(ndim, nv, nz, nx, pts, c)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: ndim, nv, nz, nx
  real(irealLUT), intent(in) :: pts(ndim, nz, nx)
  real(ireals), intent(inout) :: c(nv, nz, nx)
!$omp target exit data map(from: c) map(delete: pts)
end subroutine

! the following is only used on the CPU so far
#else

!> sweep of the direct radiation through all columns, the ghost columns at open boundaries have to be up to date
!> A column only depends on its neighbors, i.e. all columns
!> on a diagonal can be updated at the same time. The result is the same as with one column after the other,
!> starting at ifirst, jfirst and going on with steps of istep, jstep (1 or -1)
subroutine tenstr_cpu_edir_sweep(nx, ny, nz, ndof, ntop, nside, ifirst, istep, jfirst, jstep, xinc, yinc, &
    & k1d, na, a33, coeffs, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nx, ny, nz, ndof, ntop, nside, na
  integer(iintegers), intent(in) :: ifirst, istep, jfirst, jstep
  integer(iintegers), intent(in) :: xinc, yinc ! 1: sun shines in positive direction, otherwise 0
  integer(iintegers), intent(in) :: k1d(0:nz - 1) ! 1D layers: vertical index in a33, 3D layers: 0
  real(ireals), intent(in) :: a33(na, nx, ny)     ! direct transmission
  real(ireals), intent(in) :: coeffs(0:ndof - 1, 0:ndof - 1, 0:nz - 1, nx, ny) ! dim(src, dst, k, i, j)
  real(ireals), intent(inout) :: x(FIELD_SHAPE)

  integer(iintegers) :: diag, l, i, j, k, s, d
  real(ireals) :: xin(0:max_dof - 1), xout

  do diag = 0, nx + ny - 2
!$omp parallel do private(i, j, k, s, d, xin, xout)
    do l = max(0, diag - nx + 1), min(diag, ny - 1)
      i = ifirst + istep * (diag - l)
      j = jfirst + jstep * l

      do k = 0, nz - 1
        if (k1d(k) .gt. 0) then
          do d = 0, ntop - 1
            x(d, k + 1, i, j) = x(d, k, i, j) * a33(k1d(k), i, j)
          end do
          cycle
        end if

        do s = 0, ntop - 1
          xin(s) = x(s, k, i, j)
        end do
        do s = ntop, ntop + nside - 1
          xin(s) = x(s, k, i + 1 - xinc, j)
        end do
        do s = ntop + nside, ndof - 1
          xin(s) = x(s, k, i, j + 1 - yinc)
        end do

        do d = 0, ndof - 1
          xout = 0._ireals
          do s = 0, ndof - 1
            xout = xout + xin(s) * coeffs(s, d, k, i, j)
          end do
          if (d .lt. ntop) then
            x(d, k + 1, i, j) = xout
          else if (d .lt. ntop + nside) then
            x(d, k, i + xinc, j) = xout
          else
            x(d, k, i, j + yinc) = xout
          end if
        end do
      end do
    end do
  end do
end subroutine

!> number of OpenMP threads that a parallel loop in these kernels uses, 1 without OpenMP
subroutine tenstr_cpu_max_threads(n)
!$ use omp_lib, only: omp_get_max_threads
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(out) :: n
  n = 1
!$ n = omp_get_max_threads()
end subroutine

!> reorder the coefficients of each cell, c(m) = c(perm(m))
subroutine tenstr_cpu_permute(nv, ncell, perm, c)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nv, ncell, perm(nv)
  real(ireals), intent(inout) :: c(nv, ncell)
  real(ireals) :: tmp(max_dof**2)
  integer(iintegers) :: n, m
!$omp parallel do private(m, tmp)
  do n = 1, ncell
    do m = 1, nv
      tmp(m) = c(perm(m), n)
    end do
    do m = 1, nv
      c(m, n) = tmp(m)
    end do
  end do
end subroutine
#endif
