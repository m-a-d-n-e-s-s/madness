/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#ifndef MADNESS_WORLD_WORLDPAPI_H__INCLUDED
#define MADNESS_WORLD_WORLDPAPI_H__INCLUDED

#include <madness/madness_config.h>

#ifdef HAVE_PAPI
namespace madness {
    const int NUMEVENTS = 1;

    void initialize_papi();
    void begin_papi_measurement();
    void end_papi_measurement();
    void reset_papi_measurement();
    const long long* get_papi_measurement();
}
#else
namespace madness {
    const int NUMEVENTS = 0;

    inline void initialize_papi() {}
    inline void begin_papi_measurement() {}
    inline void end_papi_measurement() {}
    inline void reset_papi_measurement() {}
    inline const long long* get_papi_measurement() {
        return 0;
    }
}
#endif

#endif // MADNESS_WORLD_WORLDPAPI_H__INCLUDED
