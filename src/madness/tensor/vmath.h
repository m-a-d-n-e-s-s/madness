/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/
#ifndef MADNESS_TENSOR_VMATH_H__INCLUDED
#define MADNESS_TENSOR_VMATH_H__INCLUDED

#include <madness/madness_config.h>

#ifdef HAVE_INTEL_MKL
#include <mkl.h>

#elif defined(HAVE_ACML)
void vzExp(int n, const double_complex* x, double_complex* y);
#endif

#endif // MADNESS_TENSOR_VMATH_H__INCLUDED

