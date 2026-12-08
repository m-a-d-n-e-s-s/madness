# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

# src

add_subdirectory(madness)
if(NOT (MADNESS_BUILD_MADWORLD_ONLY OR MADNESS_BUILD_LIBRARIES_ONLY) AND LAPACK_FOUND)
	add_subdirectory(apps)
	add_subdirectory(examples)
endif()
if(MADNESS_HAS_PYTHON)
	add_subdirectory(pymadness)
endif()
install(FILES madness.h
    	DESTINATION "${MADNESS_INSTALL_INCLUDEDIR}"
    	COMPONENT madness)

install(FILES madchem.h
		DESTINATION "${MADNESS_INSTALL_INCLUDEDIR}"
		COMPONENT chem)
