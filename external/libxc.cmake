# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

if(ENABLE_LIBXC)

  find_package(Libxc CONFIG)
    
  # Set the output variables
  if(TARGET Libxc::xc)
    set(MADNESS_HAS_LIBXC 1)
  endif()
      
endif()
