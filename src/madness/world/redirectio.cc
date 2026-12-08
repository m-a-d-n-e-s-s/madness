/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/


#include <madness/world/MADworld.h>
#include <iostream>
using std::cout;
using std::endl;
#include <fstream>
#include <cstdio>

static std::ofstream fout;
namespace madness {
    void redirectio(const World& world, bool split) {
        constexpr std::size_t bufsize=256;
        char filename[bufsize];
        std::snprintf(filename,bufsize,"log.%5.5d",world.mpi.rank());
        char errfilename[bufsize];
        std::snprintf(errfilename,bufsize,"%s.%5.5d", (split ? "err" : "log"), world.mpi.rank());
        if (!freopen(   filename, "w", stdout)) MADNESS_EXCEPTION("reopening stdout failed", 0);
        if (!freopen(errfilename, "w", stderr)) MADNESS_EXCEPTION("reopening stderr failed", 0);
	      std::cout.sync_with_stdio(true);
	      std::cerr.sync_with_stdio(true);
    }
}




