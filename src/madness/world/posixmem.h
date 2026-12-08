/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#ifndef MADNESS_WORLD_POSIXMEM_H__INCLUDED
#define MADNESS_WORLD_POSIXMEM_H__INCLUDED

/// \file world/posixmem.h
/// \brief Implement dummy posix_memalign if it is missing on the system.

#include <madness/madness_config.h>

#if !HAVE_POSIX_MEMALIGN
#include <sys/errno.h>
inline int posix_memalign(void **memptr, std::size_t alignment, std::size_t size) {
    *memptr=malloc(size);
    if (*memptr) return 0;
    else return ENOMEM;
}
#elif MISSING_POSIX_MEMALIGN_PROTO
extern "C"  int posix_memalign(void **memptr, std::size_t alignment, std::size_t size);
#endif

#endif // MADNESS_WORLD_POSIXMEM_H__INCLUDED
