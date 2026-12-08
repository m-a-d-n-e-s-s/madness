/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#pragma once
#include <madchem.h>
#include <nlohmann/json.hpp>

/// Write out the “molecule” block from a JSON object, in MADNESS .inp format
void write_molecule_json_to_input_file(nlohmann::json const& molecule_json,
                                       std::ostream& output_stream);

/// Write out named blocks (by key) from a JSON object, in MADNESS .inp format
void write_json_to_input_file(nlohmann::json const& input_json,
                              std::vector<std::string> const& keys,
                              std::ostream& output_stream);

/// Top‐level writer of the DFT (.dft) section + molecule block
void write_moldft_input(nlohmann::json const& input_json, std::ostream& out);

/// Top‐level writer of the response section
void write_response_input(nlohmann::json const& input_json, std::ostream& out);
