/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <madness/world/MADworld.h>

using namespace madness;


void dave(int i) {
    PROFILE_FUNC;
    if (i&1) {
        PROFILE_BLOCK(mary);
    }
    if (i&3) {
        PROFILE_BLOCK(calvin);
    }
}

void fred(int i) {
    PROFILE_FUNC;
    dave(i);
}

void realmain(int argc, char** argv)
{
    World world(SafeMPI::COMM_WORLD);
    for (int i=0; i<1000; ++i)
        fred(i);

    WorldProfile::print(world);

    world.gop.fence();
}

int main(int argc, char** argv) {
    initialize(argc,argv);

    //This programming style guarantees that
    //the world instance is destroyed before
    //MPI_Finalize().
    //It is necessary if the destructor of the
    //class World also takes care of MPI status.
    realmain(argc, argv);

    finalize();
    return 0;
}
