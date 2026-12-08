/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/


#ifndef MADNESS_MRA_LEGENDRE_H__INCLUDED
#define MADNESS_MRA_LEGENDRE_H__INCLUDED

#include <madness/madness_config.h>
#include <madness/world/MADworld.h>

namespace madness {
    extern void load_quadrature(World& world, const char* dir);
    extern void legendre_polynomials(double x, long order, double *p);
    extern void legendre_scaling_functions(double x, long k, double *p);
    extern void initialize_legendre_stuff();

    extern bool gauss_legendre(int n, double xlo, double xhi, double *x, double *w);
    extern bool gauss_legendre_numeric(int n, double xlo, double xhi, double *x, double *w);
    extern bool gauss_legendre_test(bool print=false);
}

#endif // MADNESS_MRA_LEGENDRE_H__INCLUDED

