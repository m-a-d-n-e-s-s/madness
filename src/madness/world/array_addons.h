/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#ifndef MADNESS_WORLD_ARRAY_ADDONS_H__INCLUDED
#define MADNESS_WORLD_ARRAY_ADDONS_H__INCLUDED

/**
 \file array_addons.h
 \brief Supplements to the \c std::array class, such as I/O operations,
    for convenience.
 \ingroup containers
*/

#include <madness/madness_config.h>
#include <madness/world/madness_exception.h>
#include <madness/world/worldhash.h>
#include <array>
#include <iostream>

namespace madness {

    namespace operators {
        /// Output \c std::array to stream for human consumption.

        /// \tparam T The type of data stored in the array.
        /// \tparam N The size of the array.
        /// \param[in,out] s The output stream.
        /// \param[in] a The array to be output.
        /// \return The output stream.
        template <typename T, std::size_t N>
        std::ostream &operator<<(std::ostream &s, const std::array<T, N> &a) {
  s << "[";
  for (std::size_t i = 0; i < N; ++i) {
    s << a[i];
    if (i != (N - 1))
      s << ",";
  }
  s << "]";
  return s;
}
    }  // namespace operators

    /// Hash std::array with madness hash.

    /// \tparam T The type of data stored in the array.
    /// \tparam N The size of the array.
    /// \param[in] a The array.
    /// \return The hash.
    template <typename T, std::size_t N>
    madness::hashT hash_value(const std::array<T,N>& a) {
        // Use this version of range for potential optimization.
        return madness::hash_range(a.data(), N);
    }

} // namespace madness

#endif // MADNESS_WORLD_ARRAY_ADDONS_H__INCLUDED
