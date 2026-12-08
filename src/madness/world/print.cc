/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file print.cc
 \brief Implementation of functions defined in print.h.
 \ingroup libraries
*/

#include <madness/world/print.h>
#include <cstring>

namespace madness {

    /// big section heading
    void print_header1(const std::string& s) {
        auto line=std::string(80,'=');
        print("");
        print(line);
        print("  ",s);
        print(line,"\n");
    };


    /// medium section heading
    void print_header2(const std::string& s) {
        auto line=std::string(80,'-');
        print("");
        print(line);
        print("  ",s);
        print(line,"\n");
    };

    /// small section heading
    void print_header3(const std::string& s) {
        auto line=std::string(80,'-');
        print("");
        print("  ",s);
        print(line,"\n");
    };

    void printf_msg_energy_time(const std::string msg, const double energy, const double time) {
        printf("%50s: %12.8f at time %8.1fs\n",msg.c_str(),energy,time);
    }


void print_justified(const char* s, int column, bool underline) {
        for (int i=0; i<column; ++i) std::cout << " ";
        std::cout << s << ENDL;
        if (underline) {
            for (int i=0; i<column; ++i) std::cout << " ";
            for (unsigned int i=0; i<std::strlen(s); ++i) std::cout << "-";
            std::cout << ENDL;
        }
    }

void print_centered(const char* s, int column, bool underline) {
    print_justified(s, column-std::strlen(s)/2, underline);
}

// Used to restore cout after redirection (cf io_redirect and io_redirect_cout)
std::streambuf* madness::io_redirect::stream_buffer_cout_default = nullptr;

} // namespace madness
