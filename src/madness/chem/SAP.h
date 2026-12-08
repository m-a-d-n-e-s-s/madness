/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

//
// Created by Jonathon Misiewicz on 2/11/25.
//

#ifndef MPQC_SAP_INTERPOLATORS_H
#define MPQC_SAP_INTERPOLATORS_H

#include <madness/mra/interpolation_1d.h>

namespace madness {
    extern std::vector<CubicInterpolationTable<double>> SAPCharges;
}

#endif  // MPQC_SAP_INTERPOLATORS_H
