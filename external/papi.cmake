# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

if(ENABLE_PAPI)
  
  find_package(Papi REQUIRED)
      
  # Set the output variables
  set(HAVE_PAPI 1)

endif()
