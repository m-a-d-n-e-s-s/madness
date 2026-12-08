/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/


#ifndef MADNESS_WORLD_NODEFAULTS_H__INCLUDED
#define MADNESS_WORLD_NODEFAULTS_H__INCLUDED

/// \file nodefaults.h
/// \brief Implements NO_DEFAULTS


/// Disables default copy constructor and assignment operators

/// From http://home.pb.net/~tglenn/CPPNOTES.html. Inherit from this
/// class in order to inhibit the automatic generation of the default
/// copy constructor and the default assignment operator of the
/// derived class.
class NO_DEFAULTS {
public:
    NO_DEFAULTS() {}
    NO_DEFAULTS(const NO_DEFAULTS&) = delete;
    NO_DEFAULTS(NO_DEFAULTS&&) = delete;
    NO_DEFAULTS& operator=(const NO_DEFAULTS&) = delete;
    NO_DEFAULTS& operator=(NO_DEFAULTS&&) = delete;
};

#endif // MADNESS_WORLD_NODEFAULTS_H__INCLUDED
