/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/


#ifndef MADNESS_MRA_TWOSCALE_H__INCLUDED
#define MADNESS_MRA_TWOSCALE_H__INCLUDED

#include <madness/madness_config.h>
#include <madness/tensor/tensor.h>
#include <madness/world/MADworld.h>

namespace madness {
    extern void load_coeffs(World& world, const char* dir);
    extern bool two_scale_coefficients(int k,
                                           Tensor<double>* h0, Tensor<double>* h1,
                                           Tensor<double>* g0, Tensor<double>* g1);
    extern bool two_scale_hg(int k, Tensor<double>* hg);
    extern bool test_two_scale_coefficients();

    extern bool autoc(int k, Tensor<double>* c);
    extern bool test_autoc();
}

#endif // MADNESS_MRA_TWOSCALE_H__INCLUDED
