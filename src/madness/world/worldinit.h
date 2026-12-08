/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file worldinit.h
 \brief Declares the functions that initialize the parallel runtime.
 \ingroup world
*/

#ifndef MADNESS_WORLD_WORLDINIT_H__INCLUDED
#define MADNESS_WORLD_WORLDINIT_H__INCLUDED

// Madness world header files needed by world
#include <madness/world/worldmpi.h>

/// \addtogroup world
/// @{

namespace madness {

    class World;
    class WorldTaskQueue;
    class WorldAmInterface;
    class WorldGopInterface;

    /// redirects standard output and error to rank-specific files

    /// @param[in] world the World object that determines rank of this process
    /// @param[in] split if true, write standard output to log.<rank> and standard error to err.<rank>,
    ///            otherwise write both standard output and error to log.<rank>. The default is false.
    void redirectio(const World& world, bool split = false);

    /// Initializes the MADNESS runtime with default MPI communicator and
    /// default number of compute threads

    /// Call this once at the very top of your main program to initialize the
    /// MADNESS runtime. This function should be called instead of \c MPI_Init()
    /// or \c MPI_Init_thread().
    /// \param[in,out] argc Application argument count.
    /// \param[in,out] argv Application argument values.
    /// \param[in] quiet If false, will announce to \c std::cout on rank 0 when
    ///            the runtime has been initialized.
    /// \return A reference to the default \c World, which is constructed with
    ///     \c MPI_COMM_WORLD.
    /// \note The default number of compute threads is read from the environment variable `MAD_NUM_THREADS`;
    ///       if the environment variable is not given the number of compute thread is set to the system-defined number of hardware threads.
    World& initialize(int& argc, char**& argv, bool quiet = false);

    /// Initializes the MADNESS runtime with default MPI communicator and
    /// the given number of compute threads

    /// Call this once at the very top of your main program to initialize the
    /// MADNESS runtime. This function should be called instead of \c MPI_Init()
    /// or \c MPI_Init_thread().
    /// \param[in,out] argc Application argument count.
    /// \param[in,out] argv Application argument values.
    /// \param[in] nthread The total number of compute threads to create
    ///                    (the main thread is counted among the compute threads)
    ///                    if a negative value is given then the default number of compute threads
    ///                    will be used.
    /// \param[in] quiet If false, will announce to \c std::cout on rank 0 when
    ///            the runtime has been initialized.
    /// \return A reference to the default \c World, which is constructed with
    ///     \c MPI_COMM_WORLD.
    /// \note The default number of compute threads is read from the environment variable `MAD_NUM_THREADS`;
    ///       if the environment variable is not given the number of compute thread is set to the system-defined number of hardware threads.
    World& initialize(int& argc, char**& argv, int nthread, bool quiet = false);

    /// Initializes the MADNESS runtime with the given MPI communicator and
    /// the default number of compute threads

    /// Call this once at the very top of your main program to initialize the
    /// MADNESS runtime. This function should be called instead of \c MPI_Init()
    /// or \c MPI_Init_thread().
    /// \param[in,out] argc Application argument count.
    /// \param[in,out] argv Application argument values.
    /// \param comm The communicator that should be used to construct the
    ///     \c World object.
    /// \param[in] quiet If false, will announce to \c std::cout on rank 0 when
    ///            the runtime has been initialized.
    /// \return A reference to the \c World constructed with \c comm.
    /// \note The default number of compute threads is read from the environment variable `MAD_NUM_THREADS`;
    ///       if the environment variable is not given the number of compute thread is set to the system-defined number of hardware threads.
    World& initialize(int& argc, char**& argv, const SafeMPI::Intracomm& comm,
        bool quiet = false);

    /// Initializes the MADNESS runtime with the given MPI communicator and
    /// the given number of compute threads

    /// Call this once at the very top of your main program to initialize the
    /// MADNESS runtime. This function should be called instead of \c MPI_Init()
    /// or \c MPI_Init_thread().
    /// \param[in,out] argc Application argument count.
    /// \param[in,out] argv Application argument values.
    /// \param comm The communicator that should be used to construct the
    ///     \c World object.
    /// \param[in] nthread The total number of compute threads to create
    ///                    (the main thread is counted among the compute threads);
    ///                    if a negative value is given then the default number of compute threads
    ///                    will be used.
    /// \param[in] quiet If false, will announce to \c std::cout on rank 0 when
    ///            the runtime has been initialized.
    /// \return A reference to the \c World constructed with \c comm.
    /// \note The default number of compute threads is read from the environment variable `MAD_NUM_THREADS`;
    ///       if the environment variable is not given the number of compute thread is set to the system-defined number of hardware threads.
    World& initialize(int& argc, char**& argv, const SafeMPI::Intracomm& comm,
                      int nthread,
                      bool quiet = false);

    /// Initializes the MADNESS runtime with the given MPI communicator and
    /// the given number of compute threads

    /// Call this once at the very top of your main program to initialize the
    /// MADNESS runtime. This function should be called instead of \c MPI_Init()
    /// or \c MPI_Init_thread().
    /// \param[in,out] argc Application argument count.
    /// \param[in,out] argv Application argument values.
    /// \param comm The MPI communicator that should be used to construct the
    ///     \c World object.
    /// \param[in] nthread The total number of compute threads to create
    ///                    (the main thread is counted among the compute threads)
    ///                    if a negative value is given then the default number of compute threads
    ///                    will be used.
    /// \param[in] quiet If false, will announce to \c std::cout on rank 0 when
    ///            the runtime has been initialized.
    /// \return A reference to the World constructed with \c comm.
    /// \note The default number of compute threads is read from the environment variable `MAD_NUM_THREADS`;
    ///       if the environment variable is not given the number of compute thread is set to the system-defined number of hardware threads.
    World& initialize(int& argc, char**& argv, const MPI_Comm& comm,
                      int nthread,
                      bool quiet = false);

    /// Call this once at the very end of your main program instead of MPI_Finalize().
    void finalize();

    /// Check if the MADNESS runtime has been initialized (and not subsequently finalized).

    /// @return true if \c madness::initialize had been called more recently than \c madness::finalize, false otherwise.
    bool initialized();

    /// Check if the MADNESS runtime was initialized for quiet operation.

    /// @return true if \c madness::initialize was called with \c quiet=true .
    bool quiet();

} // namespace madness

/// @}

#endif // MADNESS_WORLD_WORLDINIT_H__INCLUDED
