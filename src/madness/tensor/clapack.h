/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: 2018 Virginia Tech
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

  
#ifndef MADNESS_LINALG_CLAPACK_H__INCLUDED
#define MADNESS_LINALG_CLAPACK_H__INCLUDED

/// \file clapack.h
/// \brief C++ interface to LAPACK, either directly via Fortran API (see clapack_fortran.h) or via LAPACKE (see clapack_lapacke.h)

#ifdef MADNESS_LINALG_USE_LAPACKE
#  if HAVE_INTEL_MKL
#    if !__has_include(<mkl_lapacke.h>)
#      error "INTEL MKL detected at configure time, and MADNESS_LINALG_USE_LAPACKE defined, but mkl_lapacke.h not found. Provide -I/path/to/mkl/include to the compiler."
#    endif
#    if !__has_include(<mkl_lapack.h>)
#      error "INTEL MKL detected at configure time, and MADNESS_LINALG_USE_LAPACKE defined, but mkl_lapack.h not found. Provide -I/path/to/mkl/include to the compiler."
#    endif
#    include <mkl_lapacke.h>
#    include <mkl_lapack.h>
#  else
#    if !__has_include(<lapacke.h>)
#      error "MADNESS_LINALG_USE_LAPACKE defined, but lapacke.h not found. Provide -I/path/to/lapacke/dot/h to the compiler."
#    endif
#    include <lapacke.h>
#  endif
#  include <madness/tensor/lapacke_types.h>
#else
#  include "clapack_fortran.h"
#endif

#endif // MADNESS_LINALG_CLAPACK_H__INCLUDED
