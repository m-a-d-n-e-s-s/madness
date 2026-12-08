/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file world_task_queue.cc
 \brief Implementation of \c TaskInterface and \c WorldTaskQueue functions.
 \ingroup taskq
*/

#include <madness/world/world_task_queue.h>

namespace madness {

    bool TaskInterface::debug = false;

    // This is what thread pool will invoke
    void TaskInterface::run(const TaskThreadEnv& env) {
        MADNESS_ASSERT(world);
        MADNESS_ASSERT(completion);
        World* w = const_cast<World*>(world);
        if (debug) std::cerr << w->rank() << ": Task " << (void*) this << " is now running" << std::endl;
        run(*w, env);
        if (debug) std::cerr << w->rank() << ": Task " << (void*) this << " has completed" << std::endl;
    }

    WorldTaskQueue::WorldTaskQueue(World& world)
            : world(world)
            , me(world.rank()) {
        nregistered = 0;
    }

}  // namespace madness
