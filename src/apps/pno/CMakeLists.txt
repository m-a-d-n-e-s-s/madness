# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

# src/apps/pno

add_mad_executable(pno pno.cpp MADchem)
add_dependencies(applications-madness pno)

install(TARGETS pno DESTINATION "${MADNESS_INSTALL_BINDIR}")
