/*
  This file is part of MADNESS.

  SPDX-FileCopyrightText: 2007, 2010 Oak Ridge National Laboratory
  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
*/


#define TENSOR_CC



#ifdef STATIC
#  undef STATIC
#endif

#if HAVE_UNQUALIFIED_STATIC_DECL
#  define STATIC static
#else
// Cray X1 compiler won't instantiate static function templates (mxm*)
#  define STATIC
#endif

#include <madness/madness_config.h>
#include <madness/misc/ran.h>
#include <madness/tensor/tensor.h>
#include <madness/tensor/mxm.h>
#include <madness/tensor/aligned.h>

#include <stdlib.h>
#include <algorithm>
#include <complex>
#include <cmath>
#include <cstring>
#include <iostream>


/// \file tensor.cc
/// \brief Completes the implementation of Tensor and instantiates all specializations for fast compiles.
/// \ingroup tensor
/// @{

namespace madness {

    template <class T> class Tensor;

    template <class T> class SliceTensor;

    template <class T> class GenTensor;

    template <class T> class SliceGenTensor;

    std::ostream& operator<<(std::ostream& stream, const Slice& s) {
        stream << "Slice(" << s.start << "," << s.end << "," << s.step << ")";
        return stream;
    }

    template<> float_complex Tensor<float_complex>::min(long* ind) const {
        TENSOR_EXCEPTION("cannot perform min on complex types",0,this);
        return 0;
    }
    template<> double_complex Tensor<double_complex>::min(long* ind) const {
        TENSOR_EXCEPTION("cannot perform min on complex types",0,this);
        return 0;
    }
    template<> float_complex Tensor<float_complex>::max(long* ind) const {
        TENSOR_EXCEPTION("cannot perform max on complex types",0,this);
        return 0;
    }
    template<> double_complex Tensor<double_complex>::max(long* ind) const {
        TENSOR_EXCEPTION("cannot perform max on complex types",0,this);
        return 0;
    }

    //#include "tensor_spec.h"
}
/// @}
