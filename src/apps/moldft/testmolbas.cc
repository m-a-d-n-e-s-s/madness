/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/
#include <moldft/molecularbasis.h>

using namespace madness;

int main() {
    AtomicBasisSet g("sto-3g");

    g.print_all();

    g.print(Molecule("input"));

    return 0;
}
