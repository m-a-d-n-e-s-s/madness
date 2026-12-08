# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

# src/apps/moldft

add_mad_executable(moldft moldft.cc MADchem)
add_dependencies(applications-madness moldft)

# removed mcpfit since it is likely only of historic interest
#add_mad_executable(mcpfit mcpfit.cc MADchem)
#add_mad_executable(preal preal.cc MADchem)

add_mad_executable(testpg testpg.cc MADchem)

add_mad_executable(testperiodicdft testperiodicdft.cc MADchem)

if(BUILD_TESTING)
#  add_scripted_tests(../madqc/test_energy.py moldft "short;applications")
#  add_scripted_tests(../madqc/test_energy_mpi_parallel.py moldft "short;applications")
endif()


# removed mcpfit since it is likely only of historic interest
install(TARGETS moldft DESTINATION "${MADNESS_INSTALL_BINDIR}")
