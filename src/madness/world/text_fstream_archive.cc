/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file text_fstream_archive.cc
 \brief Implements an archive wrapping text filestream.
 \ingroup serialization
*/

#include <madness/world/text_fstream_archive.h>

namespace madness {
    namespace archive {

        void TextFstreamOutputArchive::store(const char* t, long /*n*/) const {
            // store character string, escaping &, < and > along the way
            while (*t) {
                char c = *t++;
                if (c == '\\') {
                    os.put('\\');
                    os.put('\\');
                }
                else if (c == '<') {
                    os.put('\\');
                    os.put('l');
                }
                else if (c == '>') {
                    os.put('\\');
                    os.put('r');
                }
                else {
                    os.put(c);
                }
            }
            os << std::endl;
        }

        void TextFstreamOutputArchive::open(const char* filename,
                  std::ios_base::openmode mode)
        {
            os.open(filename, mode);
            os.setf(std::ios::scientific);
            os.precision(17);
            const std::size_t bufsize=256;
            char tag[bufsize];
            os << "<?xml version=\"1.0\" encoding=\"ISO-8859-1\"?>" << std::endl;
            snprintf(tag,bufsize,"<archive major_version=\"%d\" minor_version=\"%d\">",
                    ARCHIVE_MAJOR_VERSION, ARCHIVE_MINOR_VERSION);
            os << tag << std::endl;
            os << "<typemap>" << std::endl;
            for (int i=0; i<256; ++i) {
                snprintf(tag,bufsize,"%d \"%s\"",i,archive_type_names[i]);
                store(tag,strlen(tag)); // Must use store to escape characters
            }
            os << "</typemap>" << std::endl;
        }


        void TextFstreamOutputArchive::close() {
            if (os.is_open()) {
                os << "</archive>" << std::endl;
                os.close();
            }
        }


        // Eat EOL after each entry to enable char-by-char read of strings
        void TextFstreamInputArchive::eat_eol() const {
            char eol;
            is.get(eol);
            if (eol != '\n')
                MADNESS_EXCEPTION("TextFstreamInputArchive: eat_eol: indigestion", static_cast<int>(eol));
        }


        void TextFstreamInputArchive::load(unsigned char* t, long n) const {
            for (long i=0; i<n; ++i) {
                unsigned int x;
                is >> x;
                t[i] = (unsigned char) x;
            }
            eat_eol();
        }

        void TextFstreamInputArchive::load(char* t, long n) const {
            for (long i=0; i<n; ++i) {
                char c0;
                is.get(c0);
                if (c0 == '\\') {
                    char c1;
                    is.get(c1);
                    if (c1 == '\\') {
                        t[i] = '\\';
                    }
                    else if (c1 == 'l') {
                        t[i] = '<';
                    }
                    else if (c1 == 'r') {
                        t[i] = '>';
                    }
                    else {
                      MADNESS_EXCEPTION("TextFstreamInputArchive: malformed string?",
                              static_cast<int>(c1));
                    }
                }
                else {
                    t[i] = c0;
                }
            }
            eat_eol();
        }

        void TextFstreamInputArchive::open(const char* filename, std::ios_base::openmode mode) {
            is.open(filename, mode);
            const std::size_t bufsize=256;
            char buf[bufsize];
            is.getline(buf,bufsize);        // skip xml header
            is.getline(buf,bufsize);

            char tag[bufsize];
            snprintf(tag,bufsize,"<archive major_version=\"%d\" minor_version=\"%d\">",
                    ARCHIVE_MAJOR_VERSION, ARCHIVE_MINOR_VERSION);
            if (strcmp(buf,tag)) {
                std::cout << "TextFstreamInputArchive: not an archive/bad version?" << std::endl;
                std::cout << "Found this: " << buf;
                std::cout << "Expected  : " << tag;
                MADNESS_EXCEPTION("TextFstreamInputArchive: not an archive/bad version?", 1);
            }

            // For now just skip over typemap
            for (int i=0; i<258; ++i) is.getline(buf,bufsize);
        }

    }
}
