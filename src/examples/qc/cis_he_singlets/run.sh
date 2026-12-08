#!/bin/sh

# This file is part of MADNESS.
#
# SPDX-FileCopyrightText: The MADNESS developers
# SPDX-License-Identifier: MIT

exec ${MADQC:-madqc} --wf=cis cis_he_singlets.in
