<!--
  This file is part of MADNESS.

  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
-->

# What
This repo contains scripts for building MADNESS containers usable for running applications and for development.

# How
- Authenticate with Docker Hub: `docker login -u <docker.com username>`
- Build and push: `cd docker-images && make push/all`
