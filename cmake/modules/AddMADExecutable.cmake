# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

macro(add_mad_executable _name _source_files _libs)

  add_executable(${_name} ${_source_files})
  target_link_libraries(${_name} PRIVATE "${_libs}")
  target_link_libraries(${_name} PRIVATE madness_internal_warnings)
  add_dependencies(everything ${_name})

endmacro()
