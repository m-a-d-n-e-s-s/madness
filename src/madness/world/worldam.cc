/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <madness/world/worldam.h>
#include <madness/world/MADworld.h>
#include <madness/world/worldmpi.h>
#include <sstream>

namespace madness {



    WorldAmInterface::WorldAmInterface(World& world)
            : nsend(DEFAULT_NSEND)
            , send_req(nullptr)
            , worldid(0) // worldid is initialized in the World constructor
            , rank(world.mpi.Get_rank())
            , nproc(world.mpi.Get_size())
            , cur_msg(0)
            , nsent(0)
            , nrecv(0)
            , map_to_comm_world(nproc)
    {
        lock();

        // Initialize the number of send buffers
        const char* mad_send_buffs = getenv("MAD_SEND_BUFFERS");
        if(mad_send_buffs) {
            std::stringstream ss(mad_send_buffs);
            ss >> nsend;
            // Check that the number of send buffers is reasonable.
            if(nsend < 32) {
                nsend = DEFAULT_NSEND;
                std::cerr << "!!! WARNING: MAD_SEND_BUFFERS must be at least 32.\n"
                          << "!!! WARNING: Increasing MAD_SEND_BUFFERS to " << nsend << ".\n";
            }
        }

        // Allocate send buffers and requests
        send_req.reset(new SendReq[nsend]);

        for (int i=0; i<nsend; ++i) send_req[i].set((AmArg*) 0,RMI::Request());

        std::vector<int> fred(nproc);
        for (int i=0; i<nproc; ++i) fred[i] = i;
        world.mpi.comm().Get_group().Translate_ranks(nproc,
                                                     &fred[0], SafeMPI::COMM_WORLD.Get_group(),
                                                     &map_to_comm_world[0]);

        // for (int i=0; i<nproc; ++i) {
        //     std::cout << "map " << i << " " << map_to_comm_world[i] << std::endl;
        // }

        unlock();
    }

    WorldAmInterface::~WorldAmInterface() {
        if(!SafeMPI::Is_finalized()) {
            while (free_managed_buffers() != nsend) myusleep(100);
        }
        // otherwise the send buffers are freed when the WorldAMInterface::send_req is freed
    }

} // namespace madness
