/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

  

/// \file ../tensor/test.cc
/// \brief Test code for LAPACK, Tensor+LAPACK, etc.

#include <madness/tensor/tensor_lapack.h>
#include <iostream>
#include <madness/madness_config.h>

using namespace madness;



int
main(int argc, char* argv[]) {

//vama    const int required = MADNESS_MPI_THREAD_LEVEL;
//vama
//vama
//vama#ifdef MADNESS_HAS_ELEMENTAL
//vama    SafeMPI::Init_thread(argc, argv, required);
//vama    const int myrank = mpi::CommRank( mpi::COMM_WORLD );
//vama#else
//vama    const int myrank = 0;
//vama#endif

    bool testok = test_tensor_lapack();
    std::cout << "Test " << (testok ? "passed" : "did not pass") << std::endl;

    return int(!testok);
}

