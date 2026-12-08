#!/bin/sh

# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

exec ${MADQC:-madqc} --wf=oep oep_be_oaep.in
