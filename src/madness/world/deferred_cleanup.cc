/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <madness/world/deferred_cleanup.h>
#include <madness/world/MADworld.h>

namespace madness {
    namespace detail {

        void DeferredCleanup::destroy(bool mode) {
            mutex_.lock();
            destroy_ = mode;
            mutex_.unlock();
        }

        bool DeferredCleanup::destroy() const {
            mutex_.lock();
            bool mode = destroy_;
            mutex_.unlock();
            return mode;
        }

        void DeferredCleanup::add(const void_ptr& obj) {
            ScopedMutex<RecursiveMutex> lock(mutex_);
            // if we do not store obj, it will be destroyed when the calling
            // function (DeferredDeleter::operator()) exits.
            if(! destroy_)
                deferred_.push_back(obj);
        }

        void DeferredCleanup::do_cleanup() {
            std::list<void_ptr> cleaner;

            do {
                cleaner.clear(); // Cleanup memory
                mutex_.lock();
                cleaner.swap(deferred_);
                mutex_.unlock();
            } while(! cleaner.empty());
        }


        std::shared_ptr<DeferredCleanup> DeferredCleanup::get_deferred_cleanup(const World& w) {
            return w.gop.deferred_;
        }

    }  // namespace detail
}  // namespace madness
