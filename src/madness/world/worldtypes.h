/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/** 
 \file worldtypes.h
 \brief Defines types used by the parallel runtime.
 \ingroup parallel_runtime
*/

#ifndef MADNESS_WORLD_WORLDTYPES_H__INCLUDED
#define MADNESS_WORLD_WORLDTYPES_H__INCLUDED

#include <stdint.h>

typedef int ProcessID; ///< Used to clearly identify process number/rank.
typedef int Tag;       ///< Used to clearly identify message tag/type.


#endif // MADNESS_WORLD_WORLDTYPES_H__INCLUDED
