/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/

#include <madness/world/vector.h>
#include <madness/madness_config.h>

#ifdef MADNESS_HAS_GOOGLE_TEST

#include <gtest/gtest.h>

namespace {
    TEST(VectorTest, SizeWorks) {
        madness::Vector<double,3> v{};
        EXPECT_EQ(3u, v.size());
    }

    TEST(VectorTest, InitializerWorks) {
        madness::Vector<double,33> v(1.0);
        for (std::size_t i=0; i<v.size(); ++i) {
            EXPECT_EQ(1.0, v[i]);
        }
    }

    TEST(VectorTest, Hash) {
        madness::Vector<double,33> v(1.0);
        EXPECT_NE(0u, v.hash());
    }
}

int main(int argc, char **argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}

#else

#include <iostream>
int main() {
    std::cout << "!!! Error: You need to build with Google test to enable Array test code\n";
    return 1;
}

#endif
