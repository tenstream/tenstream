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

!> kinds for pprts_explicit_kernels.F90, the same as in m_data_parameters
module m_tenstr_kernel_kinds
  use iso_fortran_env, only: int32, int64, real32, real64
  implicit none
  ! these have to be the same as in m_data_parameters
#ifdef HAVE_PETSC
  integer, parameter :: iintegers = PETSC_IINTEGERS_KIND
  integer, parameter :: ireals = PETSC_IREALS_KIND
#else
#if TENSTREAM_IINTEGERS_BITS == 64
  integer, parameter :: iintegers = int64
#else
  integer, parameter :: iintegers = int32
#endif
#if TENSTREAM_IREALS_BITS == 64
  integer, parameter :: ireals = real64
#else
  integer, parameter :: ireals = real32
#endif
#endif
  integer, parameter :: irealLUT = real32
  integer(iintegers), parameter :: max_dof = 32 ! fixed size, private arrays of variable size are slow on GPUs
  integer(iintegers), parameter :: max_dim = 8  ! of lookup tables
end module
