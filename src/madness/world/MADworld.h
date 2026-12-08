/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file MADworld.h
 \brief This header should include pretty much everything needed for the
     parallel runtime.
 \ingroup parallel_runtime
*/

#ifndef MADNESS_WORLD_MADWORLD_H__INCLUDED
#define MADNESS_WORLD_MADWORLD_H__INCLUDED

#include <madness/world/world.h>
// These includes must go after world.h.
#include <madness/world/worldam.h>
#include <madness/world/world_task_queue.h>
#include <madness/world/worldgop.h>
#include <madness/world/worlddc.h>


#endif // MADNESS_WORLD_MADWORLD_H__INCLUDED
