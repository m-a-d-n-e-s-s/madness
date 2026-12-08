/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file madness_exception.cc
 \brief Implementation of \c madness::MadnessException.
 \ingroup libraries
*/

#include <madness/world/madness_exception.h>
#include <cstdlib>
#include <sstream>
#include <iostream>

namespace madness {

    std::ostream& operator<<(std::ostream& out, const MadnessException& e) {
        out << "--------------------------------------------------------------------------" << std::endl;
        out << "\nMadnessException : \n\n";
        if (e.msg) out << "msg=" << e.msg << " :\n ";
        if (e.assertion) out << "assertion=" << e.assertion << " \n ";
        out << "--------------------------------------------------------------------------" << std::endl;
        out << "value=" << e.value << " : ";
        if (e.line) out << "line=" << e.line << " : ";
        if (e.function) out << "function=" << e.function << " : ";
        if (e.filename) out << "filename='" << e.filename << "'";
        out << std::endl;
        return out;
    }

    void exception_break(bool message) {
        if(message)
            std::cerr << "A madness exception occurred. Place a break point at madness::exception_break to debug.\n";
    }

} // namespace madness
