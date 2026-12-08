/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/
/*!
  \file mp2.cc
  \brief Solves molecular MP2 equations
  \defgroup Solves molecular MP2 equations
  \ingroup examples
*/


#include "madness/chem/mp2.h"
#include "madness/misc/info.h"

using namespace madness;

#ifdef ENABLE_GENTENSOR

int main(int argc, char** argv) {
    World& world=initialize(argc, argv,false);
    if (world.rank() == 0) {
        print_header1("MP2 -- second order correlation energies");
        printf("starting at time %.1f\n", wall_time());
    }

    startup(world,argc,argv,true);
    std::cout.precision(6);
    if (world.rank()==0) print(info::print_revision_information());


    commandlineparser parser(argc,argv);
    if (parser.key_exists("help")) {
        MP2::help();

    } else if (parser.key_exists("print_parameters")) {
        MP2::print_parameters();

    } else {

        TensorType tt = TT_2D;
        if (parser.key_exists("TT")) {
            if (parser.value("TT") == "TT_2D") tt = TT_2D;
            if (parser.value("TT") == "TT_TENSORTRAIN") tt = TT_TENSORTRAIN;
        }

        FunctionDefaults<6>::set_tensor_type(tt);
        FunctionDefaults<6>::set_apply_randomize(true);

        try {
            MP2 mp2(world, parser);

            if (world.rank() == 0) printf("\nstarting at time %.1fs\n", wall_time());

			const double hf_energy=mp2.get_hf().value();
			const double mp2_energy=mp2.value();
//            const double mp2_energy=0.0;
			if(world.rank() == 0) {
				printf("final hf/mp2/total energy %12.8f %12.8f %12.8f\n",
						hf_energy,mp2_energy,hf_energy+mp2_energy);
			}
        } catch (std::exception& e) {

            if (world.rank() == 0) {
                print("\ncaught an exception: \n", e.what());
            }
        }
    }

    if(world.rank() == 0) printf("\nfinished at time %.1fs\n\n", wall_time());
    world.gop.fence();
    finalize();

    return 0;
}

#else


int main(int argc, char** argv) {
    initialize(argc, argv);
    World world(SafeMPI::COMM_WORLD);
    startup(world,argc,argv);
    if(world.rank() == 0) {

    	print("\nYou can't run mp2 because you have configured MADNESS ");
    	print("without the --enable-gentensor flag");
    	print("You need to reconfigure and recompile\n");

    }
    world.gop.fence();
    finalize();

    return 0;

}
#endif
