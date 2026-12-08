/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/


#include <madness/mra/mra.h>
#include <madness/constants.h>


using namespace std;
using namespace madness;

static const std::size_t NDIM=3;
static const double L=2.0; // Simulate in [0,L]^NDIM

typedef Vector<double,NDIM> coordT;
typedef Function<double,NDIM> functionT;
typedef FunctionFactory<double,NDIM> factoryT;

double func(const coordT& r) {
    // Test is product of cos(2*Pi*(d+1)/L + 0.2)
    double result = 1.0;
    for (std::size_t d=0; d<NDIM; ++d) {
        double fac = 2.0*constants::pi/L;
        result *= cos(fac*r[d] + 0.2);
    }
    return result;
}

std::size_t axis; // Axis we are diffing

double dfunc(const coordT& r) {
    // Test is product of cos(2*Pi*(d+1)/L + 0.2)
    double result = 1.0;
    for (std::size_t d=0; d<NDIM; ++d) {
        double fac = 2.0*constants::pi/L;
        if (d == axis) {
            result *= -fac*sin(fac*r[d] + 0.2);
        }
        else {
            result *= cos(fac*r[d] + 0.2);
        }
    }
    return result;
}

struct FunctorInterfaceWrapper : public FunctionFunctorInterface<double,NDIM> {
    double (*f)(const coordT&);

    FunctorInterfaceWrapper(double (*f)(const coordT&)) : f(f) {}

    double operator()(const coordT& x) const {return f(x);}
};

int main(int argc, char** argv) {
    initialize(argc, argv);
    World world(SafeMPI::COMM_WORLD);
    startup(world,argc,argv);
    FunctionDefaults<NDIM>::set_cubic_cell(0.0,L);
    FunctionDefaults<NDIM>::set_k(8);
    FunctionDefaults<NDIM>::set_thresh(1e-6);

    Tensor<int> bc_periodic(NDIM,2);
    bc_periodic.fill(1);

    BoundaryConditions<NDIM> bc(BC_PERIODIC);

    functionT f = factoryT(world).f(func);

    int success=0;

    for (axis=0; axis<NDIM; ++axis) {
        Derivative<double,NDIM> dx(world, axis, bc);
        functionT df = dx(f) ;
        double err = df.err(FunctorInterfaceWrapper(dfunc));
        if (world.rank() == 0) print(axis,"error",err);

        if (err>4e-5) success++;
    }

    finalize();
    return success;
}
