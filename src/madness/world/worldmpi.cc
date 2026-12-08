/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2013 Virginia Tech
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file worldmpi.cc
 \brief Several variables needed for \c WorldMPI.
 \ingroup mpi
*/

#include <madness/world/worldmpi.h>

namespace madness {
    namespace detail {

        /// \addtogroup mpi
        /// @{

        std::shared_ptr<WorldMpi> WorldMpi::world_mpi;

        /// Flag storing if MADNESS is responsible for MPI.

        /// \todo Verify the above brief description.
        bool WorldMpi::own_mpi = false;

#ifdef MADNESS_USE_BSEND_ACKS
        /// MPI buffer.
        char* WorldMpi::mpi_ack_buffer[MADNESS_ACK_BUFF_SIZE];
#endif // MADNESS_USE_BSEND_ACKS

        /// @}

    } // namespace detail
} // namespace madness
