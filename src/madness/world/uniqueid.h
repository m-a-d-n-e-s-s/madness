/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/**
 \file uniqueid.h
 \brief \todo Brief description needed.
 \ingroup world
*/

#ifndef MADNESS_WORLD_UNIQUEID_H__INCLUDED
#define MADNESS_WORLD_UNIQUEID_H__INCLUDED

#include <cstddef>
#include <iostream>
#include <madness/world/worldhash.h>

namespace madness {

    class World;

    /// \addtogroup world
    /// @{

    /// Class for unique global IDs.
    class uniqueidT {
        friend class World;
    private:
        unsigned long worldid; ///< ID of the \c World the object belongs to.
        unsigned long objid; ///< ID of the object.

    public:
        /// Default constructor.
        uniqueidT()
                : worldid(0), objid(0) {};

        /// Constructor that uses the world and object IDs.

        /// \param[in] worldid The ID of the \c World the object belongs to.
        /// \param[in] objid The ID of the object.
        uniqueidT(unsigned long worldid, unsigned long objid)
            : worldid(worldid), objid(objid) {};

        /// nonnull state tester

        /// \return return true if non-default initialized
        explicit operator bool() const {
            return objid!=0;
        }

        /// Serialize a unique ID object.

        /// \tparam Archive The archive type.
        /// \param[in,out] ar The archive.
        template <typename Archive>
        void serialize(Archive& ar) {
            ar & worldid & objid;
        }

        /// Access the \c World ID.

        /// \return The \c World ID.
        unsigned long get_world_id() const {
            return worldid;
        }

        /// Access the object ID.

        /// \return The object ID.
        unsigned long get_obj_id() const {
            return objid;
        }

        /// Stream insertion function for a \c uniqueidT.

        /// \tparam CharT a character type
        /// \tparam Traits a traits type describing \p CharT
        /// \param[in,out] s The output stream.
        /// \param[in] id The \c uniqueidT to be output.
        /// \return The output stream (for chaining).
        template <typename CharT, typename Traits>
        friend std::basic_ostream<CharT, Traits>& operator<<(std::basic_ostream<CharT, Traits>& s, const uniqueidT& id) {
            s << "{" << id.get_world_id() << "," << id.get_obj_id() << "}";
            return s;
        }
    }; // class uniqueidT

    /// Equality comparison operator

    /// \param[in] a a \c uniqueidT object
    /// \param[in] b a \c uniqueidT object
    /// \return True if \p a and \b b refer to the same object in the same world
    inline bool operator==(const uniqueidT& a, const uniqueidT& b) {
        return a.get_obj_id() == b.get_obj_id() && a.get_world_id() == b.get_world_id();
    }

    /// Inequality comparison operator

    /// \param[in] a a \c uniqueidT object
    /// \param[in] b a \c uniqueidT object
    /// \return True if \c a==b is false
    inline bool operator!=(const uniqueidT& a, const uniqueidT& b) {
        return !(a == b);
    }

    /// Ordering operator

    /// \param[in] a a \c uniqueidT object
    /// \param[in] b a \c uniqueidT object
    /// \return True if \c a.get_world_id()<b.get_world_id() or \c a.get_world_id()==b.get_world_id()&&a.get_obj_id()<b.get_obj_id()
    inline bool operator<(const uniqueidT& a, const uniqueidT& b) {
        return a.get_world_id() < b.get_world_id() || (a.get_world_id() == b.get_world_id() && a.get_obj_id() < b.get_obj_id());
    }

    /// Hash a \c uniqueidT.

    /// \param[in] id The \c uniqueidT.
    /// \return The hash.
    inline hashT hash_value(const uniqueidT& id) {
        hashT seed = hash_value(id.get_world_id());
        detail::combine_hash(seed, hash_value(id.get_obj_id()));

        return seed;
    }

    /// @}

}  // namespace madness


#endif // MADNESS_WORLD_UNIQUEID_H__INCLUDED
