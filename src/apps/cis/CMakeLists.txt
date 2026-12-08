# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

# src/apps/cis

add_mad_executable(cis cis.cpp "MADchem")
add_dependencies(applications-madness cis)

if(BUILD_TESTING)
#  add_scripted_tests(../madqc/test_callable.py cis "short;applications")
#  add_scripted_tests(../madqc/test_energy_he.py cis "medium;applications")
#  add_scripted_tests(../madqc/test_symmetry_h2o.py cis "long;applications")
endif()

install(TARGETS cis DESTINATION "${MADNESS_INSTALL_BINDIR}")
