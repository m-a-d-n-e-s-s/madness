/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#ifndef MADNESS_WORLD_THREAD_INFO_H__INCLUDED
#define MADNESS_WORLD_THREAD_INFO_H__INCLUDED

/**
 \file thread_info.h
 \brief Implements thread introspection for Pthreads backend
 \ingroup threads
*/

namespace madness {

    /// bitfield describing thread type
    enum ThreadTag {
        ThreadTag_NonMADNESS = 0b0000,
        ThreadTag_MADNESS = 0b0001,
        ThreadTag_Main = 0b0010
    };

    namespace detail {
        inline ThreadTag& thread_tag_accessor() {
            thread_local ThreadTag value = ThreadTag_NonMADNESS;
            return value;
        }
    }   // namespace madness::detail

    /// sets the thread tag for the thread invoking this function
    /// @param tag thread tag for the calling thread
    inline void set_thread_tag(ThreadTag tag) {
        detail::thread_tag_accessor() = tag;
    }

    /// sets the thread tag for the thread invoking this function
    /// @param tag thread tag for the calling thread
    inline void set_thread_tag(int tag) {
        detail::thread_tag_accessor() = static_cast<ThreadTag>(tag);
    }

    /// @return true if this thread is used to execute MADNESS tasks; this is true for the main thread but only true for a non-main thread if the Pthreads backend is used and the thread is part of the ThreadPool
    inline bool is_madness_thread() {
        return detail::thread_tag_accessor() & ThreadTag_MADNESS;
    }

    /// @return true if this is called from the main thread
    inline bool is_main_thread() {
      return detail::thread_tag_accessor() & ThreadTag_Main;
    }

}  // namespace madness

#endif // MADNESS_WORLD_THREAD_INFO_H__INCLUDED
