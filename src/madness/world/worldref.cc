/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <madness/world/worldref.h>
#include <madness/world/worldmutex.h>
#include <iostream>

namespace madness {
    namespace detail {
        RemoteCounter::pimpl_mapT RemoteCounter::pimpl_map_;

        std::ostream& operator<<(std::ostream& out, const RemoteCounter& counter) {
            out << "RemoteCounter( owner=" << counter.owner() << " worldid=" <<
                    counter.get_worldid() << " use_count=" << counter.use_count() << ")";
            return out;
        }
    } // namespace detail
} // namespace madness

