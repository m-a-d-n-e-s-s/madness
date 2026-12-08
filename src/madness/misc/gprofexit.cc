/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/
#include <unistd.h>
#include <cstdio>

namespace madness {

    /// Rename gmon.out for each process by ordering process termination

    /// Invoke with id and nproc as rank and size in MPI::COMM_WORLD
    void gprofexit(int id, int nproc) {
        const std::size_t bufsize=64;
        char buf[bufsize];
        if (id == 0) {
            for (int p=nproc-1; p>0; --p) {
                while (access("gmon.out",F_OK)) usleep(1000);
                snprintf(buf,bufsize,"gmon.out.%d",id+1);
                if (rename("gmon.out",buf))
                    fprintf(stderr,"gprofexit: failed renaming gmon.out to %s", buf);
            }
        }
        else if ((id+1) < nproc) {
            // Wait for process id+1 to commence writing
            snprintf(buf,bufsize,"gmon.out.%d",id+1);
            while (access(buf,F_OK)) usleep(10000);
        }
    }

}
