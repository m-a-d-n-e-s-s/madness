/*
  This file is part of MADNESS.

  Copyright (C) 2007,2010 Oak Ridge National Laboratory

  This program is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program; if not, write to the Free Software
  Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

  For more information please contact:

  Robert J. Harrison
  Oak Ridge National Laboratory
  One Bethel Valley Road
  P.O. Box 2008, MS-6367

  email: harrisonrj@ornl.gov
  tel:   865-241-3937
  fax:   865-572-0680


  $Id$
*/

/// \file testbsh.cc
/// \brief test the bsh operator

#include <madness/mra/mra.h>
#include <madness/mra/operator.h>
#include <madness/constants.h>

using namespace madness;

bool smalltest = false;

template <typename T, std::size_t NDIM>
class Gaussian : public FunctionFunctorInterface<T,NDIM> {
public:
    typedef Vector<double,NDIM> coordT;
    const coordT center;
    const double exponent;
    const T coefficient;

    Gaussian(const coordT& center, double exponent, T coefficient)
            : center(center), exponent(exponent), coefficient(coefficient) {};

    T operator()(const coordT& x) const {
        double sum = 0.0;
        for (std::size_t i=0; i<NDIM; ++i) {
            double xx = center[i]-x[i];
            sum += xx*xx;
        };
        return coefficient*exp(-exponent*sum);
    };
};


double aa;

double q(double r) {
    double val;
    if (r < 0.1e-4)
        val = (0.2e1 * exp(0.1e1 / aa / 0.4e1) * exp(-0.1e1 / aa / 0.4e1) * sqrt(aa) / sqrt(constants::pi) + exp(0.1e1 / aa / 0.4e1) * erf(0.1e1 / sqrt(aa) / 0.2e1) - exp(0.1e1 / aa / 0.4e1) + (0.2e1 / 0.3e1 * exp(0.1e1 / aa / 0.4e1) * exp(-0.1e1 / aa / 0.4e1) * (0.1e1 / 0.2e1 - aa) * sqrt(aa) / sqrt(constants::pi) + exp(0.1e1 / aa / 0.4e1) * erf(0.1e1 / sqrt(aa) / 0.2e1) / 0.6e1 - exp(0.1e1 / aa / 0.4e1) / 0.6e1) * r * r);
    else
        val = ((-exp((0.1e1 + 0.4e1 * aa * r) / aa / 0.4e1) + exp(-(-0.1e1 + 0.4e1 * aa * r) / aa / 0.4e1) + exp((0.1e1 + 0.4e1 * aa * r) / aa / 0.4e1) * erf((0.2e1 * aa * r + 0.1e1) / sqrt(aa) / 0.2e1) + exp(-(-0.1e1 + 0.4e1 * aa * r) / aa / 0.4e1) * erf((-0.1e1 + 0.2e1 * aa * r) / sqrt(aa) / 0.2e1)) / r / 0.2e1);

    return val / (4.0*constants::pi);
}


/// the mu of the operator; q() is the result for mu = 1
double qmu = 1.0;

/// the exponent of the Gaussian that the operator is applied to
double qexpnt = 100.0;

/// the integral of the Gaussian that the operator is applied to
double qcharge = 1.0;

/// the result of the convolution: with x' = mu x the operator has mu = 1 and the Gaussian
/// the exponent a/mu^2, so that (G_mu * g_a)(r) = mu q_{a/mu^2}(mu r); for mu = 0 it is
/// the Coulomb potential of the Gaussian over 4 pi
struct Qfunc : public FunctionFunctorInterface<double,3> {
    double operator()(const Vector<double,3>& x) const {
        double r = sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2]);
        if (qmu == 0.0) {
            const double s = sqrt(qexpnt);
            const double v = (r < 1e-8) ? 2.0*s/sqrt(constants::pi) : erf(s*r)/r;
            return qcharge * v / (4.0*constants::pi);
        }
        return qcharge * qmu * q(qmu * r);
    }
};

/// \param L the cell is [-L,L]^3
/// \param expnt the exponent of the Gaussian that the operator is applied to
/// \param thresh the precision of the functions
/// \param opthresh the precision of the operator
/// \param mu the mu of the operator; 0 is the Coulomb operator over 4 pi
/// \param charge the integral of the Gaussian
/// \param windowed if true the operator takes the windowed path whatever the environment says
template <typename T>
int test_bsh(World& world, const double L, const double expnt, const double thresh, const double opthresh,
             int kmin, int kmax, const bool windowed, const double mu = 1.0,
             const double charge = 1.0) {
    qmu = mu;
    qcharge = charge;
    std::vector<long> npt(3,201l);
    typedef Vector<double,3> coordT;
    typedef std::shared_ptr< FunctionFunctorInterface<T,3> > functorT;

    int success=0;
    if (world.rank() == 0)
        print("Test BSH operation, type =",
              archive::get_type_name<T>(),", ndim =",3,", L =",L,", exponent =",expnt,
              ", thresh =",thresh,", operator precision =",opthresh,", mu =",mu,", charge =",charge,
              ", windowed =",windowed);

    FunctionDefaults<3>::set_cubic_cell(-L,L);
    FunctionDefaults<3>::set_thresh(thresh);
    FunctionDefaults<3>::set_refine(true);
    FunctionDefaults<3>::set_autorefine(true);
    FunctionDefaults<3>::set_truncate_mode(1);
    FunctionDefaults<3>::set_truncate_on_project(true);

    for (int k=kmin; k<=kmax; k++) {
        print("\n Testing with k", k);
        FunctionDefaults<3>::set_k(k);

        FunctionDefaults<3>::set_initial_level(6);
        if (k >= 6) FunctionDefaults<3>::set_initial_level(5);

        const coordT origin(0.0);
        qexpnt = expnt;
        if (mu > 0.0) aa = expnt / (mu * mu);
        const double coeff = charge*pow(expnt/constants::pi,1.5);
        
        // the input function to be convolved
        Function<T,3> f = FunctionFactory<T,3>(world).functor(functorT(new Gaussian<T,3>(origin, expnt, coeff)));
        f.truncate();
        
        double norm = f.trace();
        double ferr = f.err(Gaussian<T,3>(origin, expnt, coeff));
        if (world.rank() == 0) print("norm and error of the initial function", norm, ferr);
        
        SeparatedConvolution<T,3> op = BSHOperator<3>(world, mu, 1e-4, opthresh);
        if (windowed) {
            op.enable_windowed_ns(true);
            if (!op.windowed_ns_enabled()) {
                if (world.rank() == 0) print("the operator did not take the windowed path");
                success++;
            }
        }
        std::cout.precision(8);

        // apply the convolution operator on the input function f
        Function<T,3> ff = copy(f);
        if (world.rank() == 0) print("applying - 1");
        double start = cpu_time();
        Function<T,3> opf = op(ff);
        if (world.rank() == 0) print("done in time",cpu_time()-start);
        ff.clear();
        opf.verify_tree();
        double opferr = opf.err(Qfunc());
        if (world.rank() == 0) print("err in opf", opferr);
        if (world.rank() == 0) print("err in f", ferr);
        
        // here we are testing bsh, not the initial projection
        //if ((opferr>ferr) and (opferr>FunctionDefaults<3>::get_thresh())) success++;
        if (op.windowed_ns_enabled()) {
            // Windowed NS produces a compressed/truncated-scale output tree rather than
            // legacy's untruncated over-refined tree, so bound its error by the truncation-level
            // error of projecting Qfunc() directly at the current FunctionDefaults<3>.
            Function<T,3> qref = FunctionFactory<T,3>(world).functor(functorT(new Qfunc()));
            qref.truncate();
            const double qerr = qref.err(Qfunc());
            if (world.rank() == 0) print("err in projected Qfunc", qerr);
            if (opferr > std::max(2.0 * ferr, 2.0 * qerr)) success++;
        } else {
            if (opferr > 2 * ferr) success++;
        }

        // //opf.truncate();
        // Function<T,3> opinvopf = opf*(mu*mu);
        // for (int axis=0; axis<3; ++axis) {
        //     opinvopf.gaxpy(1.0,diff(diff(opf,axis),axis).compress(),-1.0);
        // }
        // print("norm of (-del^2+mu^2)*G*f", opinvopf.norm2());
        // Function<T,3> error = (f-opinvopf);
        // print("error",error.norm2());

        // opf.clear();
        // opinvopf.clear();
        
        // Function<T,3> g = (mu*mu)*f;
        // for (int axis=0; axis<3; ++axis) {
        //     //g = g - diff(diff(f,axis),axis);
        // }
        // g = op(g);
        // double derror=(g-f).norm2();
        // print("norm of G*(-del^2+mu^2)*f",g.norm2());
        // print("error",derror);
        // if (derror> FunctionDefaults<3>::get_thresh()) success++;
        
    }
        
    world.gop.fence();
    return success;
}


int main(int argc, char**argv) {
    initialize(argc,argv);
    World world(SafeMPI::COMM_WORLD);

    int success=0;
    try {
        startup(world,argc,argv);

        if (getenv("MAD_SMALL_TESTS")) smalltest=true;
        for (int iarg=1; iarg<argc; iarg++) if (strcmp(argv[iarg],"--small")==0) smalltest=true;
        std::cout << "small test : " << smalltest << std::endl;

        int kmin=8, kmax=8;
        if (!smalltest) {kmin=4; kmax=12;}
        success=test_bsh<double>(world, 100.0, 100.0, 1e-6, 1e-8, kmin, kmax, false);

        // The windowed path at the orders whose stencil reaches further than at k >= 8 but less far
        // than the legacy operator's. The error of an operator block dropped beyond the reach is
        // relative to the result and does not fall with thresh, so it shows for a long-range kernel
        // (mu = 0), a source that is wide for its cell and a result of norm >> 1 (charge 4 pi):
        // with a reach of 2 the errors here are 2e-4 (k = 6) and 5e-7 (k = 7), 17x and 4x the limit.
        // Runs in small mode as well: nothing else applies the windowed operator at these orders.
        const double fourpi = 4.0*constants::pi;
        success+=test_bsh<double>(world, 20.0, 30.0, 1e-6, 1e-6, 6, 6, true, 0.0, fourpi);
        success+=test_bsh<double>(world, 20.0, 30.0, 1e-8, 1e-8, 7, 7, true, 0.0, fourpi);

    }
    catch (const SafeMPI::Exception& e) {
        print(e);
        error("caught an MPI exception");
    }
    catch (const madness::MadnessException& e) {
        print(e);
        error("caught a MADNESS exception");
    }
    catch (const madness::TensorException& e) {
        print(e);
        error("caught a Tensor exception");
    }
    catch (char* s) {
        print(s);
        error("caught a c-string exception");
    }
//    catch (const char* s) {
//        print(s);
//        error("caught a c-string exception");
//    }
    catch (const std::string& s) {
        print(s);
        error("caught a string (class) exception");
    }
    catch (const std::exception& e) {
        print(e.what());
        error("caught an STL exception");
    }
    catch (...) {
        error("caught unhandled exception");
    }

    world.gop.fence();
    finalize();

    return success;
}

