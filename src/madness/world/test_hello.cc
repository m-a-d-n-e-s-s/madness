/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <iostream>
#include <madness/world/MADworld.h>

int main(int argc, char** argv) {
    madness::World& world = madness::initialize(argc,argv);

    std::cout << "Hello from " << world.rank() << std::endl;

    madness::finalize();
    return 0;
}
