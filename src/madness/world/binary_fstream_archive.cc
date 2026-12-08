/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file binary_fstream_archive.cc
 \brief Implements an archive wrapping a binary filestream.
 \ingroup serialization
*/

#include <madness/world/binary_fstream_archive.h>
#include <madness/world/madness_exception.h>
#include <cstring>
#include <memory>

namespace madness {
    namespace archive {

        BinaryFstreamOutputArchive::BinaryFstreamOutputArchive(const char* filename, std::ios_base::openmode mode)
                : iobuf()
        {
            if (filename) open(filename, mode);
        }

        void BinaryFstreamOutputArchive::open(const char* filename, std::ios_base::openmode mode) {
            iobuf.reset(new char[IOBUFSIZE], std::default_delete<char[]>() );
            os.open(filename, mode);
#ifndef ON_A_MAC
            os.rdbuf()->pubsetbuf(iobuf.get(), IOBUFSIZE);
#endif

            store(ARCHIVE_COOKIE, strlen(ARCHIVE_COOKIE)+1);
        }

        void BinaryFstreamOutputArchive::close() {
            if (iobuf) {
                os.close();
                iobuf.reset();
            }
        };

        void BinaryFstreamOutputArchive::flush() {
            os.flush();
        }

        BinaryFstreamInputArchive::BinaryFstreamInputArchive(const char* filename, std::ios_base::openmode mode)
                : iobuf() {
            if (filename) open(filename, mode);
        }


        void BinaryFstreamInputArchive::open(const char* filename,  std::ios_base::openmode mode) {
            iobuf.reset(new char[IOBUFSIZE], std::default_delete<char[]>() );
            is.open(filename, mode);
            if (!is) MADNESS_EXCEPTION("BinaryFstreamInputArchive: open: failed", 1);
            is.rdbuf()->pubsetbuf(iobuf.get(), IOBUFSIZE);
            char cookie[255];
            int n = strlen(ARCHIVE_COOKIE)+1;
            load(cookie, n);
            if (strncmp(cookie,ARCHIVE_COOKIE,n) != 0)
                MADNESS_EXCEPTION("BinaryFstreamInputArchive: open: not an archive?", 1);
        }

        void BinaryFstreamInputArchive::close() {
            if (iobuf) {
                is.close();
                iobuf.reset();
            }
        }

    } // namespace archive
} // namespace madness
