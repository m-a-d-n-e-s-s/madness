// Checks that FunctionImpl::verify_parents_and_children() accepts a healthy tree and
// detects each kind of parent/child inconsistency, on any number of ranks.

#include <madness.h>
#include <test_utilities.h>

using namespace madness;

namespace {

/// a uniform tree down to level 5: 37449 nodes, enough to fill the batches of checks
/// that verify_parents_and_children() sends between a pair of ranks
real_function_3d make_function(World& world) {
    return real_factory_3d(world).functor(
        [](const coord_3d& r) { return exp(-inner(r, r)); }).initial_level(5).norefine();
}

/// true if every rank finds the tree of \p f consistent
bool tree_is_consistent(World& world, const real_function_3d& f) {
    world.gop.fence();
    int nbad = f.get_impl()->verify_parents_and_children() ? 0 : 1;
    world.gop.sum(nbad);
    return nbad == 0;
}

} // namespace

int main(int argc, char** argv) {
    World& world = initialize(argc, argv);
    startup(world, argc, argv, true);
    FunctionDefaults<3>::set_k(6);
    FunctionDefaults<3>::set_thresh(1.e-4);
    FunctionDefaults<3>::set_cubic_cell(-10.0, 10.0);

    int result = 0;
    {
        typedef Key<3> keyT;
        typedef FunctionNode<double, 3> nodeT;
        const keyT interior(1, Vector<Translation, 3>(Translation(0)));
        const keyT child(2, Vector<Translation, 3>(Translation(0)));
        const keyT orphan(12, Vector<Translation, 3>(Translation(0)));

        test_output t("verify_parents_and_children");
        t.set_cout_to_terminal();
        t.set_do_print(world.rank() == 0);

        {
            real_function_3d f = make_function(world);
            // a rank sends about 2 checks per node it holds, spread over the ranks
            const std::size_t per_pair = 2 * f.tree_size() / (world.size() * world.size());
            t.checkpoint(per_pair >= 2 * FunctionImpl<double, 3>::verify_batch_size,
                         "the tree fills a batch of checks between every pair of ranks");
            t.checkpoint(tree_is_consistent(world, f), "healthy tree is accepted");
        }
        if (world.rank() == 0) print("the three trees below are broken on purpose; the reports are expected");
        {
            real_function_3d f = make_function(world);
            auto& coeffs = f.get_impl()->get_coeffs();
            MADNESS_CHECK(!coeffs.is_local(child) || coeffs.probe(child));
            world.gop.fence(); // the owner looks before rank 0 erases
            if (world.rank() == 0) coeffs.erase(child);
            t.checkpoint(!tree_is_consistent(world, f), "missing child is detected");
        }
        {
            real_function_3d f = make_function(world);
            auto& coeffs = f.get_impl()->get_coeffs();
            if (coeffs.is_local(interior)) coeffs.find(interior).get()->second.set_has_children(false);
            t.checkpoint(!tree_is_consistent(world, f), "parent without children flag is detected");
        }
        {
            real_function_3d f = make_function(world);
            auto& coeffs = f.get_impl()->get_coeffs();
            MADNESS_CHECK(!coeffs.is_local(orphan.parent()) || !coeffs.probe(orphan.parent()));
            world.gop.fence();
            if (world.rank() == 0) coeffs.replace(orphan, nodeT());
            t.checkpoint(!tree_is_consistent(world, f), "node without parent is detected");
        }
        result = t.end();
    }
    world.gop.fence();
    finalize();
    return result;
}
