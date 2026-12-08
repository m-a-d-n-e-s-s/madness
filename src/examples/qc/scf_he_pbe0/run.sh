#!/bin/sh

# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

exec ${MADQC:-madqc} --wf=scf scf_he_pbe0.in
