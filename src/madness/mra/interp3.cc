/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/
#include <iostream>
#include <cmath>
#include <vector>
#include <madness/world/worldinit.h>
#include <madness/mra/interpolation_1d.h>

using namespace std;

/// A simple program for testing the CubicInterpolationTable class.

double func(double x) {
    return sin(x);
}

int main(int argc, char* argv[]) {
  auto& world = madness::initialize(argc, argv);
  cout.precision(12);

  // Uniform mesh for sin(x)
  madness::CubicInterpolationTable<double> fit(world, -10.0, 30.0, 1000001, func);
  cout << "maxerr " << fit.err(func) << endl;

  std::vector<double> xs{0.1, 0.25, 0.3, 0.42, 0.5, 0.7, 0.8};
  std::vector<double> ys(xs.size());

  for (size_t i = 0; i < ys.size(); i++) {
    auto& x = xs[i];
    ys[i] = 1 + 2 * x + 3 * x*x + 4.5 * x*x*x;
  }
  madness::CubicInterpolationTable<double> points(xs, ys);

  for (size_t i = 0; i < ys.size(); i++) {
    if(abs(points(xs[i]) - ys[i]) > 1E-12) {
      throw std::runtime_error("Point based cubic table fails");
    }
  }

  madness::finalize();
  return 0;
}
