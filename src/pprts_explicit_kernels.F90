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
!>  - the layout of the arrays: streams first on the CPU, horizontal dimensions first on the GPU, the other one is slow.
!>    X(d, k, i, j) is stream d of x, COEFF(s, d, k, n) the coefficient from stream s to d in column n
!> It only uses the module m_tenstr_kernel_kinds and only has external procedures with explicit shape arrays, so that it can be
!> compiled with a different compiler than the rest of TenStream, see GPU_Fortran_COMPILER in CMakeLists.txt.
!> Arrays stay on the device between the tenstr_gpu_ routines that map and unmap them, kernels just use them there.
!> COLLAPSE_NEST(n) parallelizes a nest of n loops: all of them on the GPU, only the outer two on the CPU,
!> where the compiler can then still vectorize the inner ones (4-5 times faster for the norm with gfortran)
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
#define X(d,k,i,j) x(i,j,k,d)
#define B(d,k,i,j) b(i,j,k,d)
#define FIELD_SHAPE 0:nx + 1, 0:ny + 1, 0:nz, 0:ndof - 1
#define COEFF(s,d,k,n) coeffs(n,k,s,d)
#define COEFF_SHAPE ncol, 0:nz - 1, 0:ndof - 1, 0:ndof - 1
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
#define X(d,k,i,j) x(d,k,i,j)
#define B(d,k,i,j) b(d,k,i,j)
#define FIELD_SHAPE 0:ndof - 1, 0:nz, 0:nx + 1, 0:ny + 1
#define COEFF(s,d,k,n) coeffs(s,d,k,ic(n))
#define COEFF_SHAPE 0:ndof - 1, 0:ndof - 1, 0:nz - 1, ncol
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

!$omp PARALLEL_DO private(xin, sigma, w, l, k, s, d, i, j, ib, jb, ii, jj, kk, nd)
  do n = n1, n2
    i = ci(n)
    j = cj(n)
    ib = i + di(n)
    jb = j + dj(n)

    if (ib .ne. i .or. jb .ne. j) then
      do s = 0, ntop - 1
        if (soff(s) .eq. 0) X(s, 0, i, j) = X(s, 0, ib, jb)
      end do
    end if

    do l = 0, nz ! nz layers and the surface, which is either the last or the first one
      k = merge(l, nz - l, idown .eq. 1)

      if (k .eq. nz) then
        do d = 0, ntop - 1
          if (soff(d) .eq. 1) X(d, nz, i, j) = B(d, nz, ib, jb) + X(inv(d), nz, i, j) * albedo(n)
        end do
        cycle
      end if

      nd = nupdate(k)
      w = merge(omega, 1._ireals, nd .eq. ndof) ! no relaxation in 1D layers

      ! incoming streams, or b for those that were eliminated
      do s = 0, ntop - 1
        xin(s) = X(s, k + soff(s), i, j)
      end do
      do s = ntop, min(nd, ntop + nside) - 1
        if (di(n) .eq. 1 - 2 * soff(s)) then
          xin(s) = B(s, k, ib + 1 - soff(s), jb)
        else
          xin(s) = X(s, k, i + soff(s), j)
        end if
      end do
      do s = ntop + nside, nd - 1
        if (dj(n) .eq. 1 - 2 * soff(s)) then
          xin(s) = B(s, k, ib, jb + 1 - soff(s))
        else
          xin(s) = X(s, k, i, j + soff(s))
        end if
      end do

      do d = 0, nd - 1
        sigma = 0._ireals
        do s = 0, nd - 1
          sigma = sigma + xin(s) * COEFF(s, d, k, n)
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
          X(d, k + kk, i + ii, j + jj) = (1._ireals - w) * X(d, k + kk, i + ii, j + jj) &
            & + w * (B(d, k + kk, ib + ii, jb + jj) + sigma)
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
        buf(l, k, c) = X(streams(l), k, i, j)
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
        X(streams(l), k, i, j) = buf(l, k, c)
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
          X(streams(l), k, idst, c) = X(streams(l), k, isrc, c)
        else
          X(streams(l), k, c, idst) = X(streams(l), k, c, isrc)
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

!> the coefficients are only allocated, see tenstr_gpu_put_coeffs
subroutine tenstr_gpu_map_columns(nz, ndof, ncol, ci, cj, di, dj, albedo, coeffs)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nz, ndof, ncol, ci(ncol), cj(ncol), di(ncol), dj(ncol)
  real(ireals), intent(in) :: albedo(ncol), coeffs(COEFF_SHAPE)
!$omp target enter data map(to: ci, cj, di, dj, albedo) map(alloc: coeffs)
end subroutine

subroutine tenstr_gpu_unmap_columns(nz, ndof, ncol, ci, cj, di, dj, albedo, coeffs)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nz, ndof, ncol, ci(ncol), cj(ncol), di(ncol), dj(ncol)
  real(ireals), intent(in) :: albedo(ncol), coeffs(COEFF_SHAPE)
!$omp target exit data map(delete: ci, cj, di, dj, albedo, coeffs)
end subroutine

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

!> copy a field from the host (CPU layout) to the device
subroutine tenstr_gpu_put_field(nx, ny, nz, ndof, v, x)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nx, ny, nz, ndof
  real(ireals), intent(in) :: v(0:ndof - 1, 0:nz, 0:nx + 1, 0:ny + 1)
  real(ireals), intent(inout) :: x(FIELD_SHAPE)
  integer(iintegers) :: k, i, j, d
!$omp PARALLEL_DO collapse(4) TO_DEVICE(v)
  do d = 0, ndof - 1
    do k = 0, nz
      do j = 0, ny + 1
        do i = 0, nx + 1
          X(d, k, i, j) = v(d, k, i, j)
        end do
      end do
    end do
  end do
end subroutine

subroutine tenstr_gpu_get_field(nx, ny, nz, ndof, x, v)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: nx, ny, nz, ndof
  real(ireals), intent(in) :: x(FIELD_SHAPE)
  real(ireals), intent(inout) :: v(0:ndof - 1, 0:nz, 0:nx + 1, 0:ny + 1)
  integer(iintegers) :: k, i, j, d
!$omp PARALLEL_DO collapse(4) FROM_DEVICE(v)
  do j = 0, ny + 1
    do i = 0, nx + 1
      do k = 0, nz
        do d = 0, ndof - 1
          v(d, k, i, j) = X(d, k, i, j)
        end do
      end do
    end do
  end do
end subroutine

!> copy the coefficients (CPU layout) of n columns to the columns idx on the device
subroutine tenstr_gpu_put_coeffs(n, idx, c, ncol, nz, ndof, coeffs)
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(in) :: n, ncol, nz, ndof, idx(n)
  real(ireals), intent(in) :: c(0:ndof - 1, 0:ndof - 1, 0:nz - 1, n)
  real(ireals), intent(inout) :: coeffs(COEFF_SHAPE)
  integer(iintegers) :: s, d, k, l
!$omp PARALLEL_DO collapse(4) TO_DEVICE(idx) TO_DEVICE(c)
  do l = 1, n
    do k = 0, nz - 1
      do d = 0, ndof - 1
        do s = 0, ndof - 1
          COEFF(s, d, k, idx(l)) = c(s, d, k, l)
        end do
      end do
    end do
  end do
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

!> reorder the coefficients of each cell, c(m) = c(perm(m))
!> number of OpenMP threads that a parallel loop in these kernels uses, 1 without OpenMP
subroutine tenstr_cpu_max_threads(n)
!$ use omp_lib, only: omp_get_max_threads
  use m_tenstr_kernel_kinds
  implicit none
  integer(iintegers), intent(out) :: n
  n = 1
!$ n = omp_get_max_threads()
end subroutine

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
