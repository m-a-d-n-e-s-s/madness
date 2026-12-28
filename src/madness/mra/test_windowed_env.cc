// Checks that the ranks agree on the windowed-convolution settings taken from the environment
// (MADNESS_WINDOWED_NS, MADNESS_WINDOWED_MPI_BATCH_TILE) when their environments differ: startup()
// gives every rank the values of rank 0. Ranks that disagree abort inside apply().

#include <madness.h>
#include <test_utilities.h>

#include <cstdlib>

using namespace madness;

namespace {

/// rank 0 asks for \p rank0, every other rank for the opposite; the tiles differ as well
void set_environment(World& world, const bool rank0) {
    const bool on = (world.rank() == 0) ? rank0 : !rank0;
    setenv("MADNESS_WINDOWED_NS", on ? "1" : "0", 1);
    setenv("MADNESS_WINDOWED_MPI_BATCH_TILE", world.rank() == 0 ? "4" : "16", 1);
}

/// the number of ranks on which \p op would take the windowed path
int ranks_windowed(World& world, const real_convolution_3d& op) {
    int n = op.windowed_ns_enabled() ? 1 : 0;
    world.gop.sum(n);
    return n;
}

} // namespace

int main(int argc, char** argv) {
    World& world = initialize(argc, argv);
    set_environment(world, true);
    startup(world, argc, argv, true);
    const double thresh = 1.e-6;
    FunctionDefaults<3>::set_k(8);
    FunctionDefaults<3>::set_thresh(thresh);
    FunctionDefaults<3>::set_cubic_cell(-10.0, 10.0);

    int result = 0;
    {
        test_output t("windowed settings from the environment");
        t.set_cout_to_terminal();
        t.set_do_print(world.rank() == 0);

        // six functions: more than rank 0's tile of 4, fewer than the other ranks' 16
        std::vector<real_function_3d> f;
        for (int i = 0; i < 6; ++i) {
            const double a = 1.0 + i;
            f.push_back(real_factory_3d(world).functor(
                [a](const coord_3d& r) { return exp(-a * inner(r, r)); }));
        }

        real_convolution_3d legacy = CoulombOperator(world, 1.e-4, thresh);
        legacy.enable_windowed_ns(false);
        const std::vector<real_function_3d> reference = apply(world, legacy, f);
        const double scale = norm2(world, reference);

        {
            real_convolution_3d op = CoulombOperator(world, 1.e-4, thresh);
            t.checkpoint(ranks_windowed(world, op) == world.size(),
                         "rank 0 asks for the windowed path: every rank takes it");
            const double err = norm2(world, sub(world, apply(world, op, f), reference));
            if (world.rank() == 0) print("  windowed against legacy, relative:", err / scale);
            t.checkpoint(err < 1.e2 * thresh * scale, "the vector apply agrees with the legacy one");
            const double err1 = (apply(op, f[0]) - reference[0]).norm2();
            t.checkpoint(err1 < 1.e2 * thresh * scale, "the scalar apply agrees with the legacy one");
        }

        set_environment(world, false);
        windowed_ns_bridge::sync_env_settings(world);
        {
            real_convolution_3d op = CoulombOperator(world, 1.e-4, thresh);
            t.checkpoint(ranks_windowed(world, op) == 0,
                         "rank 0 does not ask for the windowed path: no rank takes it");
            const double err = norm2(world, sub(world, apply(world, op, f), reference));
            t.checkpoint(err < 1.e-12 * scale, "the apply is the legacy one");
        }
        result = t.end();
    }
    world.gop.fence();
    finalize();
    return result;
}
