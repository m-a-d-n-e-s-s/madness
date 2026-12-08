#!/bin/sh

# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

exec ${MADQC:-madqc} --wf=mp2 mp2_he_corr.in
