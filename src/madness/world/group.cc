/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2013 Virginia Tech
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <iostream>
#include <madness/world/group.h>
#include <madness/world/worldgop.h>

namespace madness {

    namespace {

        /// Group registry container type
        typedef ConcurrentHashMap<DistributedID, Future<Group> >
                group_registry_container;

        /// Group registry container
        group_registry_container group_registry;

    } // namespace

    /// Register a group

    /// Register a group so that it can be used in active messages and tasks
    /// spawned on remote nodes.
    /// \param group The group to be registered
    /// \throw TiledArray::Exception When the group is empty
    /// \throw TiledArray::Exception When the group is already in the registry
    void Group::register_group() const {
        // Get/insert the group into the registry
        group_registry_container::accessor acc;
        if(group_registry.insert(acc, group_registry_container::datumT(pimpl_->id(),
                Future<Group>::default_initializer()))) {
            acc->second = Future<Group>();
        }

        // Initialize the group object that will be used by remote tasks in
        // global operations.
        acc->second.set(Group(pimpl_.get()));
    }

    /// Remove the given group from the registry

    /// Groups are removed via a lazy sync operation, which will only remove the
    /// group from the registry once unregistered has been called on all processes
    /// in the group.
    /// \param group The group to be removed from the registry
    void Group::unregister_group(const DistributedID& did) {
        group_registry_container::accessor acc;
        [[maybe_unused]] auto found = group_registry.find(acc, did);
        MADNESS_ASSERT(found);
        group_registry.erase(acc);
    }

    /// Get a registered group

    /// This function is used to acquire the group in an active message handler.
    /// \param did The id associated with the group
    /// \return A future to the group
    Future<Group> Group::get_group(const DistributedID& did) {
        group_registry_container::accessor acc;
        if(group_registry.insert(acc, group_registry_container::datumT(did,
                Future<Group>::default_initializer())))
        {
            acc->second = Future<Group>();
        }

        return acc->second;
    }

} // namespace madness
