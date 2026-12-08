# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

# src/apps/moldft

add_mad_executable(nemo nemo.cc "MADchem")
add_dependencies(applications-madness nemo)

#if(BUILD_TESTING)
#  add_scripted_tests(../madqc/test_localization.py nemo "long;applications")
#endif()

install(TARGETS nemo DESTINATION "${MADNESS_INSTALL_BINDIR}")
