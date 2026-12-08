/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <madness/madness_config.h>

#ifdef MADNESS_HAS_GOOGLE_TEST

#include <madness/world/MADworld.h>
#include <gtest/gtest.h>

madness::World* pworld;

namespace {
    class WorldTest : public ::testing::Test {
    public:
        WorldTest() {
            // You can do set-up work for each test here.
            madness::print("Inside WorldTest");
        }

        virtual ~WorldTest() {
            // You can do clean-up work that doesn't throw exceptions here.
            madness::print("Inside ~WorldTest");
        }

        // If the constructor and destructor are not enough for setting up
        // and cleaning up each test, you can define the following methods:
        virtual void SetUp() {
            // Code here will be called immediately after the constructor (right
            // before each test).
            madness::print("Inside WorldSetUp");
        }

        virtual void TearDown() {
            // Code here will be called immediately after each test (right
            // before the destructor).
            madness::print("Inside WorldTestDown");
        }

        // Objects declared here can be used by all tests in the test case for World.
        static madness::World* pWorld;
    };

    TEST_F(WorldTest, Something) {
        EXPECT_EQ(1,1);
    }

    TEST_F(WorldTest, Else) {
        EXPECT_EQ(1,2);
    }
}

int main(int argc, char **argv) {
    madness::initialize(argc,argv);
    madness::World world(SafeMPI::COMM_WORLD);
    pworld = &world;

    if (world.rank()) madness::redirectio(world);
    world.args(argc,argv);
    world.gop.fence();

    ::testing::InitGoogleTest(&argc, argv);
    int status = RUN_ALL_TESTS();

    world.gop.fence();

    madness::finalize();
    return status;
}


#else

#include <iostream>
int main() {
    std::cout << "!!! Error: You need to build with Google test to enable the test code\n";
    return 1;
}

#endif
