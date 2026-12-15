// This file is part of Cantera. See License.txt in the top-level directory or
// at https://cantera.org/license.txt for license and copyright information.

//! @file eigen_ad.h
//! Lets Eigen's math functions take CoDiPack expressions in AD builds. Include it after
//! Eigen itself.

#ifndef CT_EIGEN_AD_H
#define CT_EIGEN_AD_H

#include "cantera/base/ct_typedefs.h"

#if AD_ENABLED && !CODI_EnableEigen
namespace Eigen::internal
{

//! Eigen's numext math functions (for example numext::sqrt, used by the Householder
//! decompositions since Eigen 3.4.1) take the scalar type from their argument, which can
//! be a CoDiPack expression template, for example sqrt(a + b). Evaluate those with the
//! AD type, as CoDiPack's codi/traits/eigenTraits.hpp does; that header is not used
//! directly because it includes Eigen without the "eigen3/" prefix.
template<typename T>
struct global_math_functions_filtering_base<T, codi::ExpressionTraits::EnableIfExpression<T>>
{
    using type = codi::ActiveType<typename T::ADLogic>;
};

}
#endif

#endif
