#!/usr/bin/env python3
"""Run a command with the given timer slack (Linux only).

Usage: linux_timerslack.py <nanoseconds> <command> [arguments...]

The timer slack bounds how late the kernel may end a sleep or a timed wait of
a thread; Linux defaults to 50000 ns. The value set here is kept by the
command across exec and inherited by every thread it creates, so it shortens
every short sleep of the command (those of MADNESS, of its task backend and
of the MPI library alike) without changing any code. Shorter sleeps mean more
wakeups, hence more system CPU time.

With MPI, put it between the launcher and the program:

    mpiexec -n 16 linux_timerslack.py 1 ./program

1 ns is the smallest slack; 0 resets it to the default.
"""

import ctypes
import os
import sys

PR_SET_TIMERSLACK = 29  # <linux/prctl.h>


def main(argv):
    prog = os.path.basename(argv[0])
    if len(argv) < 3:
        sys.stderr.write(
            "usage: %s <nanoseconds> <command> [arguments...]\n" % prog)
        return 2
    if not sys.platform.startswith("linux"):
        sys.stderr.write("%s: the timer slack can be set on Linux only\n" % prog)
        return 1
    if not argv[1].isdigit():
        sys.stderr.write('%s: invalid timer slack "%s"\n' % (prog, argv[1]))
        return 2

    libc = ctypes.CDLL(None, use_errno=True)
    libc.prctl.argtypes = [ctypes.c_int] + [ctypes.c_ulong] * 4
    libc.prctl.restype = ctypes.c_int
    if libc.prctl(PR_SET_TIMERSLACK, int(argv[1]), 0, 0, 0) != 0:
        sys.stderr.write("%s: prctl(PR_SET_TIMERSLACK, %s): %s\n" %
                         (prog, argv[1], os.strerror(ctypes.get_errno())))
        return 1

    try:
        os.execvp(argv[2], argv[2:])
    except OSError as e:
        sys.stderr.write("%s: cannot run %s: %s\n" % (prog, argv[2], e.strerror))
        return 127 if isinstance(e, FileNotFoundError) else 126


if __name__ == "__main__":
    sys.exit(main(sys.argv))
