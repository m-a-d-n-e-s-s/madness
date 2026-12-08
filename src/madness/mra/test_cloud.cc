/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

/*
 * test_cloud.cc
 *
 *  Created on: Aug 28, 2020
 *      Author: fbischoff
 */

#include<madness/mra/mra.h>
#include<madness/world/cloud.h>
#include<madness/mra/macrotaskq.h>
#include<madness/world/test_utilities.h>
#include<madness/world/ranks_and_hosts.h>

#include <memory>

#include "memory_measurement.h"

using namespace madness;

template <typename T, typename... Ts>
void print0(const World& world, const T& t, const Ts&... ts) {
    if (world.rank() == 0) {
        using madness::operators::operator<<;
        ScopedMutex<Mutex> safe(detail::printmutex);
        std::cout << t;
        print_helper(std::cout, ts...) << ENDL;
    }
}

struct gaussian {
    double a;

    gaussian() : a() {};

    gaussian(double aa) : a(aa) {}

    double operator()(const coord_4d& r) const {
        double x = r[0], y = r[1], z = r[2], aa = r[3];
        return exp(-a * (x * x + y * y + z * z * aa * aa)); //*abs(sin(abs(2.0*x))) *cos(y);
    }

    double operator()(const coord_3d& r) const {
        double x = r[0], y = r[1], z = r[2];
        return exp(-a * (x * x + y * y + z * z)); //*abs(sin(abs(2.0*x))) *cos(y);
    }
};


/// this class stores different member variables in different records of the cloud
class custom_serialize_tester {
public:
    int i;
    double d;

    custom_serialize_tester() : i(0), d(0.0) {}

    bool operator==(const custom_serialize_tester& other) const {
        return i == other.i && d == other.d;
    }

    /// customized function to store this to the cloud

    /// functions and constant_part can be very large and we want to split them and store them in differenc records
    Recordlist<Cloud::keyT> cloud_store(World& world, Cloud& cloud) const {
        // save bookkeeping stuff in a vector
        std::vector<unsigned char> v;
        archive::VectorOutputArchive arout(v);
        arout & i;

        Recordlist<Cloud::keyT> records;
        records += cloud.store(world, v);
        records += cloud.store(world, d);
        return records;
    }

    void cloud_load(World& world, const Cloud& cloud, Recordlist<Cloud::keyT>& recordlist) {
        std::vector<unsigned char> v = cloud.forward_load<std::vector<unsigned char>>(world, recordlist);
        archive::VectorInputArchive arin(v);
        arin & i;
        d = cloud.forward_load<double>(world, recordlist);
    }
};

template <typename T>
double norm(const T i1) { return fabs(i1); }

template <typename T, std::size_t NDIM>
double norm(const Function<T, NDIM>& f1) { return (f1).norm2(); }

template <typename T>
double norm(const Tensor<T>& t) { return t.normf(); }

template <typename T, std::size_t NDIM>
double norm(const std::vector<Function<T, NDIM>>& f1) { return norm2(f1.front().world(), f1); }

template <typename T>
double norm(const std::vector<T>& v) {
    double result = 0.0;
    for (const auto& e : v) result += double(e);
    return result;
}

/// a simple example for how to use the cloud for inter-world communication

/// Notes:
/// - during the subworld section no universe-wide fence must be invoked, including the
///   creation of universe WorldObjects -- they must be constructed before
/// - Certain operation can be performed between objects living in different world (e.g. Function::operator+=)
///    -- store/lood pointers to these universe-wide world objects
/// - when the subworld is destroyed all subworld objects must have been destroyed
/// - subworld objects will be destroyed only at subworld fences
int simple_example(World& universe) {
    test_output test_simple("simple test");
    // test_simple.set_cout_to_terminal();

    // this function lives in the universe
    real_function_3d f_universe = real_factory_3d(universe).functor(gaussian(1.0));
    double norm_universe = f_universe.norm2();

    // create the cloud
    {
        Cloud cloud(universe);
        cloud.set_storing_policy(Cloud::StoreFunction); // important

        // store f_universal into the cloud, the return value holds the record to find the function again.
        auto recordlist = cloud.store(universe, f_universe);

        // begin subworld section
        auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
        World& subworld = *subworld_ptr;

        // from now on there must be no universe-wide fences!
        //
        // scopes are important because of deferred destruction:
        // when the subworld is destroyed all objects living in it must
        // have been destroyed before
        {
            // reset process map to subworlds
            MacroTaskQ::set_pmap(subworld);

            // load f into the worlds by passing in the recordlist
            real_function_3d f_subworld = real_factory_3d(subworld);
            if (universe.rank() == 0) {
                f_subworld = cloud.load<real_function_3d>(subworld, recordlist); // has a subworld fence, that's ok
            }

            double norm = f_subworld.norm2();
            // this will print 0 often and the actual norm once
            print("norm of f in subworld", subworld.id(), ":", norm);

            // check if the function is the same
            if (universe.rank()==0) test_simple.checkpoint(norm, norm_universe, 1.e-10, "norms");
            else test_simple.checkpoint(norm, 0.0, 1.e-10, "norms on other ranks");

            // end subworld section
            cloud.clear_cache(subworld); // includes subworld fence
        } // f_subworld goes out of scope here
        subworld.gop.fence(); // f_subworld is destroyed here
        universe.gop.fence();
        MacroTaskQ::set_pmap(universe);
    } // subworld is destroyed here
    return test_simple.end();
}


/// given a function in the universe, this function will copy it to a subworld
int test_copy_function_from_other_world(World& universe) {
    test_output t1("testing copy of function from other world", universe.rank() == 0);
    // t1.set_cout_to_terminal();

    // create a function in the universe
    real_function_3d f_universe = real_factory_3d(universe).functor(gaussian(1.0));
    double norm_universe = f_universe.norm2();
    if (universe.rank() == 0) print("norm_universe", universe.id(), ":", norm_universe);
    print("number of coeffs of f_universe on rank", universe.rank(), f_universe.get_impl()->get_coeffs().size());
    universe.gop.fence();
    print0(universe, "");
    universe.gop.fence();

    // create empty function in subworld
    {
        auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
        World& subworld = *subworld_ptr;
        {
            print("universe.size, universe.rank(), subworld.id", universe.size(), universe.rank(), subworld.id());
            double norm_subworld = -1.0;
            MacroTaskQ::set_pmap(subworld);

            // loop and if-statement for clearer output
            for (ProcessID rank = 0; rank < universe.size(); rank++) {
                if (universe.rank() == rank) {
                    print("\nworking on rank/subworld", rank, subworld.id());
                    real_function_3d f_subworld = copy(subworld, f_universe); // copy the function to the subworld
                    norm_subworld = f_subworld.norm2();
                    t1.checkpoint(f_universe.world().id() != f_subworld.world().id(),
                                  "f_universe and f_subworld live in different worlds");
                    t1.checkpoint(norm_universe, norm_subworld, 1.e-10, "norms");
                }
                universe.gop.fence();
            }
            print("norm_subworld, diff", subworld.id(), ":", norm_subworld, norm_subworld - norm_universe);
            universe.gop.fence();
        } // subworld objects are formally destroyed here, but destructor is deferred
        subworld.gop.fence(); // f_subworld is destroyed here
    }
    MacroTaskQ::set_pmap(universe);

    // check if the function is the same
    return t1.end();
}

int test_copy_function_from_other_world_through_cloud(World& universe) {
    universe.gop.fence();
    test_output t1("testing copy of function from other world thru cloud", universe.rank() == 0);
    // t1.set_cout_to_terminal();

    // create a function in the universe
    real_function_3d f_universe = real_factory_3d(universe).functor(gaussian(1.0));
    double norm_universe = f_universe.norm2();
    print0(universe, "norm_universe", universe.id(), ":", norm_universe);
    f_universe.get_impl()->print_size("f_universe");

    // store the universe function or its pointer to the cloud
    for (auto policy : {Cloud::StoreFunctionPointer, Cloud::StoreFunction}) {
        Cloud cloud(universe);
        cloud.set_storing_policy(policy);

        // test storing into the cloud
        auto recordlist = cloud.store(universe, f_universe);
        print0(universe, "the cloud size should be at 10e-8, as it is only a pointer to the function impl");
        auto stats=cloud.gather_memory_statistics(universe);
        auto nrecords=stats["container_size_global"].template get<std::size_t>();
        auto global_memsize=stats["memory_global_GB"].template get<double>();
        double byte2gbyte=1.0/(1024*1024*1024);

        print("nrecord, Gbytes in cloud", nrecords, global_memsize);
        t1.checkpoint(nrecords == 1, "cloud: nrecord==1");
        if (policy == Cloud::StoreFunctionPointer)
            t1.checkpoint(global_memsize < 1.e2*byte2gbyte, "cloud size is small, only a pointer to the function impl");
        else
            t1.checkpoint(global_memsize > 1.e4*byte2gbyte, "cloud size is large, full function impl stored");


        // test loading from the cloud into subworlds
        {
            auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
            World& subworld = *subworld_ptr;
            MacroTaskQ::set_pmap(subworld);
            {
                // loop and if-statement for clearer output
                for (ProcessID rank = 0; rank < universe.size(); rank++) {
                    if (universe.rank() == rank) {
                        print("hello from rank/subworld", rank, subworld.id());
                        real_function_3d f_subworld = cloud.load<real_function_3d>(subworld, recordlist);
                        double norm_subworld = f_subworld.norm2();
                        t1.checkpoint(norm_subworld, norm_universe, 1.e-10, "norms");
                        bool same_id = f_universe.get_impl()->id() == f_subworld.get_impl()->id();
                        if (policy == Cloud::StoreFunctionPointer)
                            t1.checkpoint(same_id, "f_universe.id ==  f_subworld.id for StoreFunctionPointer");
                        else
                            t1.checkpoint(!same_id, "f_universe.id != f_subworld.id for StoreFunction");
                    }
                }
            }
            cloud.clear_cache(subworld);
            subworld.gop.fence(); // f_subworld is destroyed here
        } // subworld is destroyed here
        universe.gop.fence();
    }

    universe.gop.fence();

    auto map = rank_to_host_and_rss_map(universe);
    for (auto& [rank, pair] : map) {
        print("rank", rank, "hostname", pair.first, "rss", pair.second);
    }
    MacroTaskQ::set_pmap(universe);

    return t1.end();
}


/// test the owner-pinned batch store and its point-to-point fetch

/// Two ranks are needed to exercise a remote owner; with one rank only the local leg is
/// reached, which is why the MPI variant of this test carries the coverage.
int test_batch_store_and_fetch(World& universe) {
    universe.gop.fence();
    test_output t1("testing owner-pinned batch store and p2p fetch", universe.rank() == 0);

    const std::size_t nfunc = 3;
    std::vector<real_function_3d> batch;
    std::vector<double> norms;
    for (std::size_t i = 0; i < nfunc; ++i) {
        batch.push_back(real_factory_3d(universe).functor(gaussian(1.0 + double(i))));
        norms.push_back(batch.back().norm2());
    }

    Cloud cloud(universe);
    const Cloud::keyT rec_first = 4711;
    const Cloud::keyT rec_second = 4712;
    cloud.store_batch(universe, batch, 0, rec_first);
    cloud.store_batch(universe, batch, universe.size() > 1 ? 1 : 0, rec_second);

    // the routing is registered collectively, so all ranks must agree on it
    ProcessID owner_here = cloud.batch_owner(rec_second);
    ProcessID owner_min = owner_here, owner_max = owner_here;
    universe.gop.min(owner_min);
    universe.gop.max(owner_max);
    t1.checkpoint(owner_min == owner_max, "every rank agrees on the batch owner");
    t1.checkpoint(cloud.batch_owner(rec_first) == 0, "the owner is the rank we asked for");

    {
        auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
        World& subworld = *subworld_ptr;
        MacroTaskQ::set_pmap(subworld);
        {
            // the round trip reproduces the batch whether the record is owned here (local
            // read) or on another rank (point-to-point transfer)
            for (const auto record : {rec_first, rec_second}) {
                auto got = cloud.fetch_batch_p2p<double, 3>(subworld, record);
                t1.checkpoint(got.size() == nfunc, "batch size survives the round trip");
                for (std::size_t i = 0; i < got.size(); ++i)
                    t1.checkpoint(got[i].norm2(), norms[i], 1.e-10, "batch function norm");
            }

            // the two-phase form must agree with the synchronous one; the trigger is already
            // in flight when request returns
            auto fut = cloud.request_batch_bytes_async(rec_second);
            auto got_async = cloud.deserialize_batch_p2p<double, 3>(subworld, fut, rec_second);
            t1.checkpoint(got_async.size() == nfunc, "async form returns the whole batch");
            for (std::size_t i = 0; i < got_async.size(); ++i)
                t1.checkpoint(got_async[i].norm2(), norms[i], 1.e-10, "async batch function norm");

            // opting into the cloud-side cache must not change the result
            auto got_cached = cloud.fetch_batch_p2p<double, 3>(subworld, rec_first, true);
            t1.checkpoint(got_cached.size() == nfunc, "cached fetch returns the whole batch");
            for (std::size_t i = 0; i < got_cached.size(); ++i)
                t1.checkpoint(got_cached[i].norm2(), norms[i], 1.e-10, "cached batch function norm");
            cloud.clear_cache(subworld);
        }
        subworld.gop.fence();
    }
    universe.gop.fence();
    return t1.end();
}

/// a payload spanning several MPI messages must arrive intact

/// A unit test cannot afford a 2 GiB batch, so it lowers the chunk size instead, and checks the
/// payload really is larger so it cannot pass vacuously. Needs two ranks to leave the local leg.
int test_batch_fetch_chunked(World& universe) {
    universe.gop.fence();
    test_output t1("testing a batch transfer split into several MPI messages",
                   universe.rank() == 0);

    const std::size_t nfunc = 3;
    std::vector<real_function_3d> batch;
    std::vector<double> norms;
    for (std::size_t i = 0; i < nfunc; ++i) {
        batch.push_back(real_factory_3d(universe).functor(gaussian(1.0 + double(i))));
        norms.push_back(batch.back().norm2());
    }

    Cloud cloud(universe);
    const Cloud::keyT record = 4713;
    cloud.store_batch(universe, batch, universe.size() > 1 ? 1 : 0, record);

    const std::size_t chunk = 4096;
    const std::size_t payload =
            cloud.get_statistics(universe)["max_record_size"].get<std::size_t>();
    t1.checkpoint(payload > chunk, "the payload spans more than one chunk");

    const std::size_t saved = BatchTransport::batch_chunk_bytes();
    BatchTransport::set_batch_chunk_bytes(chunk);
    // Fenced because the owner reads the size when it serves. A rank whose own fetch resolves
    // locally would otherwise run ahead and restore the default before serving, leaving the
    // transfer a single chunk -- passing while exercising nothing.
    universe.gop.fence();
    {
        auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
        World& subworld = *subworld_ptr;
        MacroTaskQ::set_pmap(subworld);
        auto got = cloud.fetch_batch_p2p<double, 3>(subworld, record);
        t1.checkpoint(got.size() == nfunc, "a chunked transfer returns the whole batch");
        for (std::size_t i = 0; i < got.size(); ++i)
            t1.checkpoint(got[i].norm2(), norms[i], 1.e-10, "chunked batch function norm");
        subworld.gop.fence();
    }
    universe.gop.fence();

    // The ends must not have to agree on the chunk size, so give them different ones. CI caught
    // this as MPI_ERR_TRUNCATE at np=2 when a rank restored the default before serving.
    BatchTransport::set_batch_chunk_bytes(universe.rank() == 0 ? chunk : saved);
    universe.gop.fence();
    {
        auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
        World& subworld = *subworld_ptr;
        MacroTaskQ::set_pmap(subworld);
        auto got = cloud.fetch_batch_p2p<double, 3>(subworld, record);
        t1.checkpoint(got.size() == nfunc, "the ends need not agree on the chunk size");
        for (std::size_t i = 0; i < got.size(); ++i)
            t1.checkpoint(got[i].norm2(), norms[i], 1.e-10, "mismatched-chunk batch function norm");
        subworld.gop.fence();
    }
    universe.gop.fence();

    BatchTransport::set_batch_chunk_bytes(saved);
    universe.gop.fence();
    return t1.end();
}

/// fetching a record nobody stored must fail where the failure can be attributed

/// The owner discovers it holds no such record inside a comm-thread AM handler, where a
/// throw would escape every task-level handler and abort with no task id and no what().
/// It has to surface here instead, in task context, as a named exception. An abort rather
/// than a caught throw is a real failure of the transport, not a flaky test.
int test_batch_fetch_of_missing_record(World& universe) {
    universe.gop.fence();
    test_output t1("testing that a missing batch record throws where it can be attributed",
                   universe.rank() == 0);

    Cloud cloud(universe);
    const Cloud::keyT never_stored = 9999;
    // register the routing but store no payload: a request aimed at a definite rank that
    // holds nothing, which is the visibility gap made deterministic
    cloud.register_batch_owner(never_stored, universe.size() > 1 ? 1 : 0);

    {
        auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
        World& subworld = *subworld_ptr;
        MacroTaskQ::set_pmap(subworld);
        {
            bool threw = false;
            std::string what;
            try {
                auto got = cloud.fetch_batch_p2p<double, 3>(subworld, never_stored);
                print("fetch of an unstored record returned", got.size(), "functions");
            } catch (const std::exception& e) {
                threw = true;
                what = e.what();
                print("caught, as intended:", what);
            }
            t1.checkpoint(threw, "a missing record throws instead of returning an empty batch");
            // check which failure it was: any exception would satisfy the test above, and
            // one from elsewhere would let it pass for the wrong reason
            t1.checkpoint(what.find("does not hold this batch record") != std::string::npos,
                          "the throw is the transport's missing-record check");
        }
        subworld.gop.fence();
    }
    universe.gop.fence();
    return t1.end();
}


/// test replication of a function and/or cloud over nodes and ranks
int test_replication_policy(World& universe) {
    test_output t1("testing node replication of function and cloud", universe.rank() == 0);
    t1.set_cout_to_terminal();

    // some bookkeeping information: the number of hosts
    auto ranks_per_host1 = ranks_per_host(universe);
    std::vector<int> primary_ranks = primary_ranks_per_host(universe, ranks_per_host1);
    universe.gop.broadcast_serializable(primary_ranks, 0);
    int nhost = primary_ranks.size();
    print("number of hosts", nhost);

    // create a function in the universe
    real_function_3d f_universe = real_factory_3d(universe).functor(gaussian(1.0));
    double norm_universe = f_universe.norm2();
    if (universe.rank() == 0) print("norm_universe", universe.id(), ":", norm_universe);
    print("number of coeffs of f_universe on rank", universe.rank(), f_universe.get_impl()->get_coeffs().size());
    universe.gop.fence();

    // go through all combinations of storing and replication policies
    for (auto storing_policy : {MacroTaskInfo::StorePointerToFunction, MacroTaskInfo::StoreFunction}) {
        for (auto cloud_replication_policy : {
                 DistributionType::NodeReplicated, DistributionType::Distributed, DistributionType::RankReplicated
             }) {
            for (auto target_replication_policy : {
                     DistributionType::NodeReplicated, DistributionType::Distributed, DistributionType::RankReplicated
                 }) {
                universe.gop.fence();

                // some output
                MacroTaskInfo info;
                info.storage_policy = storing_policy;
                info.cloud_distribution_policy = cloud_replication_policy;
                info.ptr_target_distribution_policy = target_replication_policy;
                if (universe.rank() == 0) print(info);

                auto f = copy(f_universe);
                MADNESS_CHECK_THROW(f.get_impl()->get_coeffs().is_distributed(), "function must be distributed");
                // now replicate f according to target_replication_policy
                if (target_replication_policy == DistributionType::NodeReplicated) {
                    f.replicate_on_hosts();
                }
                else if (target_replication_policy == DistributionType::RankReplicated) {
                    f.replicate();
                }

                auto dist_type = validate_distribution_type(f.get_impl()->get_coeffs());
                std::stringstream msg;
                msg << "correct distribution of f:" << dist_type;
                t1.checkpoint(dist_type == target_replication_policy, msg.str());

                Cloud cloud(universe);
                cloud.set_storing_policy(MacroTaskInfo::to_cloud_storage_policy(storing_policy));

                // store the universe function or its pointer to the cloud
                auto recordlist = cloud.store(universe, f);
                cloud.set_replication_policy(cloud_replication_policy);
                cloud.replicate_according_to_policy();
                bool cloud_ok=cloud.validate_replication_policy();
                t1.checkpoint(cloud_ok, "cloud distribution is correct");

                // auto [nrecords,global_memsize,min_memsize,max_memsize,max_record_size] = cloud.get_size(universe);
                auto stats=cloud.gather_memory_statistics(universe);
                auto nrecords=stats["container_size_global"].template get<std::size_t>();
                auto global_memsize=stats["memory_global_GB"].template get<double>();
                int fac=1;
                if (cloud_replication_policy==DistributionType::NodeReplicated) fac=nhost;
                if (cloud_replication_policy==DistributionType::RankReplicated) fac=universe.size();
                print("nrecord, Gbytes in cloud", nrecords, global_memsize);
                double byte2gbyte=1.0/(1024*1024*1024);
                t1.checkpoint(nrecords == static_cast<size_t>(fac), "cloud: nrecord==n_replica");
                if (storing_policy == MacroTaskInfo::StorePointerToFunction)
                    t1.checkpoint(global_memsize < 1.e2*byte2gbyte, "cloud size is small");
                else
                    t1.checkpoint(global_memsize > 1.e4*byte2gbyte, "cloud size is large");

                {
                    // create subworlds
                    auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
                    World& subworld = *subworld_ptr;
                    // print host and rank
                    print("universe.rank(), subworld.id, hostname", universe.rank(), subworld.id(), get_hostname());
                    // universe.gop.set_forbid_fence(true);

                    MacroTaskQ::set_pmap(subworld);
                    {
                        real_function_3d f_subworld = cloud.load<real_function_3d>(subworld, recordlist);
                        // implicit subworld fence

                        if (storing_policy == MacroTaskInfo::StorePointerToFunction) {
                            t1.checkpoint(f.get_impl()->id() == f_subworld.get_impl()->id(),
                                          "f_universe and f_subworld share the same function impl");
                        }
                        else {
                            t1.checkpoint(f.get_impl()->id() != f_subworld.get_impl()->id(),
                                          "f_universe and f_subworld have different function impls");
                        }

                        // if the f is replicated, the norm will be sqrt(nnode) or sqrt(nrank) larger
                        double fac = 1.0;
                        if (target_replication_policy == DistributionType::NodeReplicated) fac = sqrt(double(nhost));
                        if (target_replication_policy == DistributionType::RankReplicated) fac = sqrt(
                            double(universe.size()));
                        // however, we don't care how the function is distributed, if it is stored in the cloud as a full function
                        if (storing_policy == MacroTaskInfo::StoreFunction) fac = 1.0;

                        double norm_subworld = f_subworld.norm2(); // possible universe or subworld fence
                        print("norm_subworld, diff", get_hostname(), ": ", subworld.id(), ":", norm_subworld,
                              norm_subworld - norm_universe);
                        t1.checkpoint(norm_universe * fac, norm_subworld, 1.e-10, "norms -- artifactual");

                        // copy f from universe to subworld, now norms should match
                        auto f_local = copy(subworld, f_subworld); // subworld fence
                        norm_subworld = f_local.norm2(); // subworld fence
                        print("norm_subworld, diff", get_hostname(), ": ", subworld.id(), ":", norm_subworld,
                              norm_subworld - norm_universe);
                        t1.checkpoint(norm_universe, norm_subworld, 1.e-10, "norms -- correct");


                        subworld.gop.fence();
                    } // subworld objects are formally destroyed here, but destructor is deferred
                    subworld.gop.fence(); // f_subworld is destroyed here
                    MacroTaskQ::set_pmap(universe);
                    universe.gop.fence();
                    cloud.clear_cache(subworld); // call this while subworld still exists
                }
            }
        }
    }

    return t1.end();
}

/// test the cloud with message larger than chunk size set in cloud.replicate()
int chunk_example(World& universe) {
    test_output bla("testing replication with chunking", universe.rank() == 0);

    int test_size = 100;
    std::vector<int> testvec(test_size);
    for (int i = 0; i < test_size; i++) testvec[i]=i;
    int sum=0;

    {
        Cloud cloud(universe);
        auto recordlist = cloud.store(universe, testvec);
        cloud.replicate(50);

        auto cloud_vector = cloud.load<std::vector<int>>(universe, recordlist);
        for (size_t i = 0; i < testvec.size(); i++) {
            sum += std::abs(testvec[i] - cloud_vector[i]);
        }
        cloud.clear_cache(universe);
    }
    return bla.end((sum == 0));
}


template <typename T>
using is_world_constructible = std::is_constructible<T, World&>;


/// test storing and loading a custom WorldObject, used e.g. for the scalar output of a macrotask
int test_custom_worldobject(World& universe, World& subworld, Cloud& cloud) {
    test_output t1("testing custom worldobject");
    // t1.set_cout_to_terminal();
    cloud.set_debug(false);
    auto o1 = std::make_shared<ScalarResultImpl<double>>(universe);
    auto o5 = std::make_shared<ScalarResultImpl<double>>(universe);
    *o1 = 1.2;
    // if (universe.rank() == 0) gaxpy(1.0,*o1,2.0,2.8);
    if (universe.rank() == 0) o1->gaxpy(1.0, 2.0, 2.8);

    auto adrecords = cloud.store(universe, o1);
    MacroTaskQ::set_pmap(subworld);
    print("world constructible", is_world_constructible<ScalarResultImpl<double>>::value);

    cloud.set_force_load_from_cache(false);
    auto o2 = cloud.load<std::shared_ptr<ScalarResultImpl<double>>>(subworld, adrecords);
    cloud.set_force_load_from_cache(true);
    auto o3 = cloud.load<std::shared_ptr<ScalarResultImpl<double>>>(subworld, adrecords);
    double d1 = o1->get_local();
    double d2 = o2->get_local();
    double d3 = o3->get_local();
    std::cout << "pointer  " << o1->id() << " " << o2->id() << " " << o3->id() << " other: " << o5->id() << std::endl;
    std::cout << "numerics (plain)" << d1 << " " << d2 << " " << d3 << std::endl;
    std::cout << "numerics (get)  " << o1->get() << " " << o2->get() << " " << o3->get() << std::endl;
    double error = d1 - d2;
    cloud.set_force_load_from_cache(false);
    return t1.end(error < 1.e-10);
}

int test_custom_serialization(World& universe) {
    test_output t1("testing custom serialization");
    Cloud cloud(universe);
    t1.set_cout_to_terminal();
    cloud.set_debug(true);
    custom_serialize_tester cst;
    cst.i = 1;
    cst.d = 2.0;
    static_assert(Cloud::has_cloud_serialize<custom_serialize_tester>::value,
                  "custom_serialize_tester must have a cloud_serialize method");
    {
        auto records = cloud.store(universe, cst);
        auto cst2 = cloud.load<custom_serialize_tester>(universe, records);
        t1.checkpoint(cst == cst2, "custom serialization");
    }

    // test being part of a tuple
    typedef std::tuple<int, double, custom_serialize_tester> tupleT;
    tupleT tuple1 = std::make_tuple(1, 2.0, cst);
    cloud.clear();
    universe.gop.fence();
    {
        auto records = cloud.store(universe, tuple1);
        universe.gop.fence();
        auto tuple2 = cloud.load<tupleT>(universe, records);

        t1.checkpoint(tuple1 == tuple2, "custom serialization with tuple");
        universe.gop.fence();
    }

    return t1.end();
}

int test_pointer_to_funcimpl(World& universe, World& subworld) {
    test_output test_ptr("testing cloud/shared_ptr<Function> numerics in universe");
    Cloud cloud(universe);
    // test pointer to FunctionImpl
    typedef std::shared_ptr<Function<double, 3>::implT> impl_ptrT;
    Function<double, 3> ff = real_factory_3d(universe).functor(gaussian(1.5));
    impl_ptrT p1 = ff.get_impl();
    auto precords = cloud.store(universe, p1);

    {
        test_output test_ptr("testing cloud/shared_ptr<Function> in world " + std::to_string(subworld.id()));
        MacroTaskQ::set_pmap(subworld);

        auto p3 = cloud.load<impl_ptrT>(subworld, precords);
        auto p4 = cloud.load<impl_ptrT>(subworld, precords);
        auto p5 = cloud.load<impl_ptrT>(subworld, precords);
        test_ptr.logger << "p1/p2/p3/p4" << " " << p1.get() << " " << p3.get() << " " << p4.get() << " " << p5.get()
            << std::endl;
        test_ptr.end(p1 == p3 && p1 == p4 && p1 == p5
            && p1->get_world().id() == p3->get_world().id()
            && p1->get_world().id() == p4->get_world().id()
            && p1->get_world().id() == p5->get_world().id());
        Function<double, 3> fff;
        fff.set_impl(p3);
        Function<double, 3> ffsub = real_factory_3d(subworld).functor(gaussian(1.5));
        fff -= ffsub * (1.0 / universe.size());
        MacroTaskQ::set_pmap(universe);
        cloud.clear_cache(subworld);
    }
    subworld.gop.fence();
    universe.gop.fence();
    double ffnorm = ff.norm2();
    universe.gop.fence();
    test_ptr.checkpoint((ffnorm < 1.e-10), "numerics of pointer to FunctionImpl");
    return test_ptr.end();
}

// test storing a tuple
int test_tuple(World& universe, World& subworld, const real_function_3d& f1, const real_function_3d& f2) {
    test_output test_tuple("testing tuple");
    Cloud cloud(universe);
    cloud.set_debug(false);

    typedef std::shared_ptr<Function<double, 3>::implT> impl_ptrT;
    typedef std::tuple<double, int, Function<double, 3>, impl_ptrT> tupleT;
    tupleT t1{1.0, 2, f1, f2.get_impl()};
    std::vector<double> norm1{1.0, 2.0, f1.norm2()};
    auto turecords = cloud.store(universe, t1);
    {
        MacroTaskQ::set_pmap(subworld);

        cloud.set_force_load_from_cache(false);
        auto t2 = cloud.load<tupleT>(subworld, turecords);
        cloud.set_force_load_from_cache(true);
        auto t3 = cloud.load<tupleT>(subworld, turecords);
        std::vector<double> norm2{1.0, 2.0, std::get<2>(t2).norm2()};
        test_tuple.logger << "error double, int, Function " << norm1[0] - norm2[0] << "  "
            << norm1[1] - norm2[1] << " " << norm1[2] - norm2[2];
        std::vector<double> norm3{1.0, 2.0, std::get<2>(t3).norm2()};
        test_tuple.logger << "error double, int, Function " << norm1[0] - norm3[0] << " "
            << norm1[1] - norm3[1] << " " << norm1[2] - norm3[2];
        double error = std::max({
            norm1[0] - norm2[0], norm1[1] - norm2[1], norm1[2] - norm2[2], norm1[0] - norm3[0],
            norm1[1] - norm3[1], norm1[2] - norm3[2]
        });
        double error1 = std::min(
            {
                norm1[0] - norm2[0], norm1[1] - norm2[1], norm1[2] - norm2[2], norm1[0] - norm3[0],
                norm1[1] - norm3[1], norm1[2] - norm3[2]
            });

        test_tuple.checkpoint(error < 1.e-10 && error1 > -1.e-10, "tuple error");
        test_tuple.checkpoint(error < 1.e-10 && error1 > -1.e-10, "tuple error1");
        cloud.set_force_load_from_cache(false);
        cloud.clear_cache(subworld);
    }
    return test_tuple.end();
}

int test_twice(World& universe, World& subworld, const std::vector<double>& vd) {
    test_output test_twice("testing twice");
    Cloud cloud(universe);
    {
        cloud.clear_timings();
        cloud.store(universe, vd);
        auto recordlist = cloud.store(universe, vd);
        auto vd1 = cloud.load<std::vector<double>>(universe, recordlist);
        vd1 = cloud.load<std::vector<double>>(universe, recordlist);
        auto stats=cloud.gather_timings(universe);
        auto cache_reads=stats["cache_reads"].template get<std::size_t>();
        auto cache_stores=stats["cache_stores"].template get<std::size_t>();

        // storing a vector of size 2 will have 3 records: size and data
        test_twice.checkpoint(cache_reads==vd.size()+1,"cache reads (global sum)");
        test_twice.checkpoint(cache_stores==vd.size()+1,"cache stores (global sum)");

        cloud.print_timings(universe);
        cloud.clear_cache(subworld);

    }
    return test_twice.end();
}

int main(int argc, char** argv) {
    madness::World& universe = madness::initialize(argc, argv);
    startup(universe, argc, argv);
    FunctionDefaults<3>::set_thresh(1.e-8);

    int success = 0;
    success += chunk_example(universe);
    success += simple_example(universe);
    success += test_copy_function_from_other_world(universe);
    success += test_copy_function_from_other_world_through_cloud(universe);
    success += test_batch_store_and_fetch(universe);
    success += test_batch_fetch_chunked(universe);
    success += test_batch_fetch_of_missing_record(universe);
    success += test_replication_policy(universe);

    if (1) {
        Cloud cloud(universe);
        //        cloud.set_debug(true);

        auto subworld_ptr = MacroTaskQ::create_worlds(universe, universe.size());
        World& subworld = *subworld_ptr;

        // test storing custom WorldObject
        success += test_custom_worldobject(universe, subworld, cloud);
        success += test_custom_serialization(universe);

        if (universe.rank() == 0) print("entering test_cloud");
        print("my world: universe_rank, subworld_id", universe.rank(), subworld.id());

        auto dotest = [&](auto& arg) {
            test_output test_p("testing cloud/shared_ptr<Function> in world "
                + std::to_string(subworld.id()) + " " + typeid(std::get<0>(arg)).name());
            MacroTaskQ::set_pmap(subworld);

            typedef std::remove_reference_t<decltype(std::get<0>(arg))> argT;
            auto records = std::get<1>(arg);
            double universe_norm = std::get<2>(arg);

            // the first time we load from the cloud's distributed container
            auto copy_of_arg = cloud.load<argT>(subworld, records);
            double n = norm(copy_of_arg);
            double error = n - universe_norm;
            test_p.logger << "error(container)" << error << std::endl;
            if (error > 1.e-10) success++;

            // the second time we load from the cloud's world-local cache
            cloud.set_force_load_from_cache(true);
            auto cached_copy_of_arg = cloud.load<argT>(subworld, records);
            double n_cached = norm(cached_copy_of_arg);
            double error_cached = n_cached - universe_norm;
            test_p.logger << "error(cache)    " << error_cached << std::endl;
            success += test_p.end(error_cached < 1.e-10 && error < 1.e-10);
            cloud.set_force_load_from_cache(false);
            subworld.gop.fence();
        };
        auto tester = [&](auto&&... args) { (dotest(args), ...); };

        // test some standard objects
        real_function_3d f1 = real_factory_3d(universe).functor(gaussian(1.0));
        real_function_3d f2 = real_factory_3d(universe).functor(gaussian(2.0));
        real_function_3d f3 = real_factory_3d(universe).functor(gaussian(3.0));
        int i = 3;
        long l = 4l;
        Tensor<double> t(3, 3);
        t.fillrandom();
        std::vector<real_function_3d> vf{f2, f3};
        std::vector<double> vd{2.0, 3.0};


        auto ipair = std::make_tuple(i, cloud.store(universe, i), norm(i));
        auto lpair = std::make_tuple(l, cloud.store(universe, l), norm(l));
        auto fpair = std::make_tuple(f1, cloud.store(universe, f1), norm(f1));
        auto vpair = std::make_tuple(vf, cloud.store(universe, vf), norm(vf));
        auto tpair = std::make_tuple(t, cloud.store(universe, t), norm(t));
        auto vdpair = std::make_tuple(vd, cloud.store(universe, vd), norm(vd));

        tester(ipair, lpair, fpair, vpair, tpair, vdpair);
        universe.gop.fence();

        MacroTaskQ::set_pmap(universe);
        universe.gop.fence();
        universe.gop.fence();

        success+=test_pointer_to_funcimpl(universe,subworld);
        success+=test_tuple(universe, subworld, f1, f2);
        success+=test_twice(universe,subworld,vd);

        cloud.clear_cache(subworld);
        subworld.gop.fence();

    }
    universe.gop.fence();
    madness::finalize();

    return success;
}

template <>
volatile std::list<detail::PendingMsg> WorldObject<WorldContainerImpl<
    long, std::vector<unsigned char>, madness::Hash<long>>>::pending = std::list<detail::PendingMsg>();
template <>
Spinlock WorldObject<WorldContainerImpl<long, std::vector<unsigned char>, madness::Hash<long>>>::pending_mutex(
    0);
