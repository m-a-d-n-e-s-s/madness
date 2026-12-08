# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

# src/apps/cc2

add_mad_executable(cc2 cc2.cc "MADchem")
add_dependencies(applications-madness cc2)

#if (ENABLE_GENTENSOR AND BUILD_TESTING)
#  add_scripted_tests(../madqc/test_callable.py cc2 "short;applications") # runs he with one frozen orbital..
#endif()

install(TARGETS cc2 DESTINATION "${MADNESS_INSTALL_BINDIR}")
