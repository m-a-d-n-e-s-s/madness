/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#ifndef MADNESS_WORLD_PRINT_SEQ_H__INCLUDED
#define MADNESS_WORLD_PRINT_SEQ_H__INCLUDED

/**
 \file print_seq.h
 \brief Implements \c print_seq.
 \ingroup libraries
 \todo Can these functions be replaced by a variadic template?
*/

namespace madness {
    /// Sequentially ordered printing of (serializable) data from every process.

    /// Collective, no fence.
    /// \tparam A Type of data 1.
    /// \tparam B Type of data 2.
    /// \tparam C Type of data 3.
    /// \tparam D Type of data 4.
    /// \param[in] world The \c World object.
    /// \param[in] a Data 1.
    /// \param[in] b Data 2.
    /// \param[in] c Data 3.
    /// \param[in] d Data 4.
    template <typename A, typename B, typename C, typename D>
    void print_seq(World& world, const A& a, const B& b, const C& c, const D& d) {
        if (world.rank() == 0) {
            printf("%6d : ",0);
            print(a, b, c, d);
            for (int p=1; p<world.size(); ++p) {
                A aa;
                B bb;
                C cc;
                D dd;
                archive::MPIOutputArchive(world,p) & 1;
                archive::MPIInputArchive(world, p) & aa & bb & cc & dd;
                printf("%6d : ",p);
                print(aa, bb, cc, dd);
            }
        }
        else {
            int i;
            archive::MPIInputArchive(world, 0) & i;
            archive::MPIOutputArchive(world, 0) & a & b & c & d;
        }
    }

    /// Sequentially ordered printing of (serializable) data from every process.

    /// Collective, no fence.
    /// \tparam A Type of data 1.
    /// \tparam B Type of data 2.
    /// \tparam C Type of data 3.
    /// \param[in] world The \c World object.
    /// \param[in] a Data 1.
    /// \param[in] b Data 2.
    /// \param[in] c Data 3.
    template <typename A, typename B, typename C>
    void print_seq(World& world, const A& a, const B& b, const C& c) {
        if (world.rank() == 0) {
            printf("%6d : ",0);
            print(a, b, c);
            for (int p=1; p<world.size(); ++p) {
                A aa;
                B bb;
                C cc;
                archive::MPIOutputArchive(world,p) & 1;
                archive::MPIInputArchive(world, p) & aa & bb & cc;
                printf("%6d : ",p);
                print(aa, bb, cc);
            }
        }
        else {
            int i;
            archive::MPIInputArchive(world, 0) & i;
            archive::MPIOutputArchive(world, 0) & a & b & c;
        }
    }

    /// Sequentially ordered printing of (serializable) data from every process.

    /// Collective, no fence.
    /// \tparam A Type of data 1.
    /// \tparam B Type of data 2.
    /// \param[in] world The \c World object.
    /// \param[in] a Data 1.
    /// \param[in] b Data 2.
    template <typename A, typename B>
    void print_seq(World& world, const A& a, const B& b) {
        if (world.rank() == 0) {
            printf("%6d : ",0);
            print(a, b);
            for (int p=1; p<world.size(); ++p) {
                A aa;
                B bb;
                archive::MPIOutputArchive(world,p) & 1;
                archive::MPIInputArchive(world, p) & aa & bb;
                printf("%6d : ",p);
                print(aa, bb);
            }
        }
        else {
            int i;
            archive::MPIInputArchive(world, 0) & i;
            archive::MPIOutputArchive(world, 0) & a & b;
        }
    }

    /// Sequentially ordered printing of (serializable) data from every process.

    /// Collective, no fence.
    /// \tparam A Type of data 1.
    /// \param[in] world The \c World object.
    /// \param[in] a Data 1.
    template <typename A>
    void print_seq(World& world, const A& a) {
        if (world.rank() == 0) {
            printf("%6d : ",0);
            print(a);
            for (int p=1; p<world.size(); ++p) {
                A aa;
                archive::MPIOutputArchive(world,p) & 1;
                archive::MPIInputArchive(world, p) & aa;
                printf("%6d : ",p);
                print(aa);
            }
        }
        else {
            int i;
            archive::MPIInputArchive(world, 0) & i;
            archive::MPIOutputArchive(world, 0) & a;
        }
    }
}

#endif // MADNESS_WORLD_PRINT_SEQ_H__INCLUDED
