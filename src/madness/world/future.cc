/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file future.cc
 \brief Implementations for \c Future and related functions.
 \ingroup world
*/

#include <madness/world/future.h>
#include <cstdlib>
#include <sstream>

namespace madness {

    const Future<void> Future<void>::value = Future<void>();

    template <>
    std::ostream& operator<<(std::ostream& out, const Future<void>& f) {
        out << "<void>";
        return out;
    }

} // namespace madness
