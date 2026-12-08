#!/bin/sh

# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

exec ${MADQC:-madqc} --optimize --wf=scf scf_lih_optimize_tight.in
