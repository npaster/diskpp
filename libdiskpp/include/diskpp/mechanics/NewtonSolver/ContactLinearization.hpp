/*
 *       /\        Matteo Cicuttin (C) 2016, 2017, 2018
 *      /__\       matteo.cicuttin@enpc.fr
 *     /_\/_\      École Nationale des Ponts et Chaussées - CERMICS
 *    /\    /\
 *   /__\  /__\    DISK++, a template library for DIscontinuous SKeletal
 *  /_\/_\/_\/_\   methods.
 *
 * This file is copyright of the following authors:
 * Nicolas Pignet  (C) 2026
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/.
 *
 * If you use this code or parts of it for scientific publications, you
 * are required to cite it as following:
 *
 * Hybrid High-Order methods for finite elastoplastic deformations
 * within a logarithmic strain framework.
 * M. Abbas, A. Ern, N. Pignet.
 * International Journal of Numerical Methods in Engineering (2019)
 * 120(3), 303-327
 * DOI: 10.1002/nme.6137
 */

#pragma once

#include "diskpp/bases/bases.hpp"
#include "diskpp/boundary_conditions/boundary_conditions.hpp"
#include "diskpp/common/eigen.hpp"
#include "diskpp/common/timecounter.hpp"
#include "diskpp/mechanics/NewtonSolver/NonLinearParameters.hpp"
#include "diskpp/mechanics/behaviors/maths_tensor.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace disk {
namespace mechanics {
namespace priv {

template < typename Basis, typename T, std::size_t DIM >
point< T, DIM >
new_pt( const Basis &basis,
        const disk::dynamic_vector< T > &coefficients,
        const point< T, DIM > &point ) {
    return point + disk::eval( coefficients, basis.eval_functions( point ) );
}

template < typename T >
static_vector< T, 2 >
compute_normal( const point< T, 2 > &a, const point< T, 2 > &b ) {
    const static_vector< T, 2 > tangent = ( b - a ).to_vector();
    const T norm = tangent.norm();
    if ( norm <= T( 100 ) * std::numeric_limits< T >::epsilon() )
        throw std::runtime_error( "Cannot compute the normal of a degenerate edge" );
    static_vector< T, 2 > normal;
    normal << -tangent( 1 ), tangent( 0 );
    return normal / norm;
}

template < typename T >
static_vector< T, 3 >
compute_normal( const point< T, 3 > &a, const point< T, 3 > &b, const point< T, 3 > &c ) {
    const static_vector< T, 3 > area = ( b - a ).to_vector().cross( ( c - a ).to_vector() );
    const T norm = area.norm();
    if ( norm <= T( 100 ) * std::numeric_limits< T >::epsilon() )
        throw std::runtime_error( "Cannot compute the normal of a degenerate face" );
    return area / norm;
}

} // namespace priv

template < typename T, int DIM >
struct NormalKinematics {
    ContactKinematics cont_kine;
    static_vector< T, DIM > reference_normal;
    static_vector< T, DIM > current_normal;
    static_vector< T, DIM > kinematic_normal;
    // CURRENT only: d current_normal / d (face coefficients)
    Eigen::Matrix< T, DIM, Eigen::Dynamic > dn_du;

    template < typename Mesh, typename Elem, typename Basis >
    NormalKinematics( const ContactKinematics kine,
                      const Mesh &msh,
                      const Elem &elem,
                      const Basis &basis,
                      const disk::dynamic_vector< T > &coefficients,
                      const static_vector< T, DIM > &reference )
        : cont_kine( kine ),
          reference_normal( reference ),
          current_normal( reference ),
          kinematic_normal( reference ) {
        const auto element_points = points( msh, elem );
        if constexpr ( DIM == 2 ) {
            if ( element_points.size() < 2 )
                throw std::runtime_error( "A 2D contact edge must contain at least two points" );
            const auto x0 = priv::new_pt( basis, coefficients, element_points[0] );
            const auto x1 = priv::new_pt( basis, coefficients, element_points[1] );
            const auto initial = priv::compute_normal( element_points[0], element_points[1] );
            const T orientation = std::copysign( T( 1 ), reference.dot( initial ) );
            current_normal = orientation * priv::compute_normal( x0, x1 );
            if ( kine == ContactKinematics::CURRENT_NORMAL ) {
                // n = R t / |t|, t = x1 - x0
                const auto t = ( x1 - x0 ).to_vector();
                static_matrix< T, 2, 2 > R;
                R << T( 0 ), T( -1 ), T( 1 ), T( 0 );
                const static_matrix< T, 2, 2 > P = static_matrix< T, 2, 2 >::Identity() -
                                                   current_normal * current_normal.transpose();
                dn_du = ( orientation / t.norm() ) * P * R *
                        ( basis.eval_functions( element_points[1] ) -
                          basis.eval_functions( element_points[0] ) )
                            .transpose();
            }
        } else if constexpr ( DIM == 3 ) {
            if ( element_points.size() < 3 )
                throw std::runtime_error( "A 3D contact face must contain at least three points" );
            const auto x0 = priv::new_pt( basis, coefficients, element_points[0] );
            const auto x1 = priv::new_pt( basis, coefficients, element_points[1] );
            const auto x2 = priv::new_pt( basis, coefficients, element_points[2] );
            const auto initial =
                priv::compute_normal( element_points[0], element_points[1], element_points[2] );
            const T orientation = std::copysign( T( 1 ), reference.dot( initial ) );
            current_normal = orientation * priv::compute_normal( x0, x1, x2 );
            if ( kine == ContactKinematics::CURRENT_NORMAL ) {
                // n = a / |a|, a = e1 x e2, da = de1 x e2 + e1 x de2
                const auto e1 = ( x1 - x0 ).to_vector();
                const auto e2 = ( x2 - x0 ).to_vector();
                const auto phi0 = basis.eval_functions( element_points[0] );
                const Eigen::Matrix< T, 3, Eigen::Dynamic > de1 =
                    ( basis.eval_functions( element_points[1] ) - phi0 ).transpose();
                const Eigen::Matrix< T, 3, Eigen::Dynamic > de2 =
                    ( basis.eval_functions( element_points[2] ) - phi0 ).transpose();
                Eigen::Matrix< T, 3, Eigen::Dynamic > da( 3, de1.cols() );
                for ( Eigen::Index j = 0; j < de1.cols(); j++ ) {
                    const static_vector< T, 3 > d1 = de1.col( j );
                    const static_vector< T, 3 > d2 = de2.col( j );
                    da.col( j ) = d1.cross( e2 ) + e1.cross( d2 );
                }
                const static_matrix< T, 3, 3 > P = static_matrix< T, 3, 3 >::Identity() -
                                                   current_normal * current_normal.transpose();
                dn_du = ( orientation / e1.cross( e2 ).norm() ) * P * da;
            }
        } else {
            static_assert( DIM == 2 || DIM == 3,
                           "NormalKinematics supports only dimensions 2 and 3" );
        }
        kinematic_normal = kine == ContactKinematics::REFERENCE ? reference_normal : current_normal;
    }
};

/* CTAD guide for the six-argument call used by NewtonSolverContact.hpp. */
template < typename Mesh, typename Elem, typename Basis, typename T, int DIM >
NormalKinematics( ContactKinematics,
                  const Mesh &,
                  const Elem &,
                  const Basis &,
                  const disk::dynamic_vector< T > &,
                  const static_vector< T, DIM > & ) -> NormalKinematics< T, DIM >;

namespace priv {

template < typename T >
struct GapLinearization {
    T gap = T( 0 );
    dynamic_vector< T > derivative;
    bool valid = false;
};

template < typename Basis, typename T, std::size_t DIM, typename FunctionGap >
T
compute_gap_fb( const Basis &basis,
                const disk::dynamic_vector< T > &coefficients,
                const FunctionGap &gap_function,
                const point< T, DIM > &point,
                const static_vector< T, static_cast< int >( DIM ) > &kinematic_normal,
                const T time ) {
    return gap_function( new_pt( basis, coefficients, point ), kinematic_normal, time );
}

/* Compatibility with old eight-argument call sites. */
template < typename Mesh,
           typename Elem,
           typename Basis,
           typename T,
           std::size_t DIM,
           typename FunctionGap >
T
compute_gap_fb( const Mesh &,
                const Elem &,
                const Basis &basis,
                const disk::dynamic_vector< T > &coefficients,
                const FunctionGap &gap_function,
                const point< T, DIM > &point,
                const static_vector< T, static_cast< int >( DIM ) > &kinematic_normal,
                const T time ) {
    return compute_gap_fb( basis, coefficients, gap_function, point, kinematic_normal, time );
}

template < typename T >
bool
is_valid_gap( const T gap ) {
    return std::isfinite( gap );
}

template < typename Basis, typename T, std::size_t DIM, typename FunctionGap >
GapLinearization< T >
linearize_gap_fb( const Basis &basis,
                  const disk::dynamic_vector< T > &coefficients,
                  const FunctionGap &gap_function,
                  const point< T, DIM > &point,
                  const ContactKinematics cont_kine,
                  const static_vector< T, static_cast< int >( DIM ) > &kinematic_normal,
                  const T time ) {
    GapLinearization< T > result;
    const Eigen::Index size = coefficients.size();
    result.derivative = dynamic_vector< T >::Zero( size );
    result.gap = compute_gap_fb( basis, coefficients, gap_function, point, kinematic_normal, time );
    result.valid = is_valid_gap( result.gap );
    if ( !result.valid )
        return result;

    if ( cont_kine == ContactKinematics::REFERENCE ) {
        // dg(X+u, n) = grad_x g(X+u, n) . du, n fixed
        const auto x = new_pt( basis, coefficients, point );
        const T relative_step = std::cbrt( std::numeric_limits< T >::epsilon() );
        static_vector< T, static_cast< int >( DIM ) > grad;
        for ( std::size_t d = 0; d < DIM; d++ ) {
            const T h = relative_step * std::max( T( 1 ), std::abs( x[d] ) );
            auto xp = x;
            auto xm = x;
            xp[d] += h;
            xm[d] -= h;
            const T gp = gap_function( xp, kinematic_normal, time );
            const T gm = gap_function( xm, kinematic_normal, time );
            const bool vp = is_valid_gap( gp );
            const bool vm = is_valid_gap( gm );
            if ( vp && vm )
                grad( d ) = ( gp - gm ) / ( T( 2 ) * h );
            else if ( vp )
                grad( d ) = ( gp - result.gap ) / h;
            else if ( vm )
                grad( d ) = ( result.gap - gm ) / h;
            else
                grad( d ) = T( 0 );
        }
        const auto t_phi = basis.eval_functions( point );
        result.derivative = disk::priv::inner_product( t_phi, grad );
    } else {
        const T relative_step = std::cbrt( std::numeric_limits< T >::epsilon() );
        for ( Eigen::Index i = 0; i < size; ++i ) {
            const T h = relative_step * std::max( T( 1 ), std::abs( coefficients( i ) ) );
            auto plus = coefficients;
            auto minus = coefficients;
            plus( i ) += h;
            minus( i ) -= h;
            const T gp = compute_gap_fb( basis, plus, gap_function, point, kinematic_normal, time );
            const T gm =
                compute_gap_fb( basis, minus, gap_function, point, kinematic_normal, time );
            const bool vp = is_valid_gap( gp );
            const bool vm = is_valid_gap( gm );
            if ( vp && vm )
                result.derivative( i ) = ( gp - gm ) / ( T( 2 ) * h );
            else if ( vp )
                result.derivative( i ) = ( gp - result.gap ) / h;
            else if ( vm )
                result.derivative( i ) = ( result.gap - gm ) / h;
        }
    }
    return result;
}

// CURRENT: d g(x, n(uF)) / d uF at fixed x; empty for REFERENCE
template < typename Basis, typename T, int DIM, typename Point, typename FunctionGap >
dynamic_vector< T >
linearize_gap_normal_fb( const NormalKinematics< T, DIM > &nc,
                         const Basis &basis,
                         const disk::dynamic_vector< T > &coefficients,
                         const FunctionGap &gap_function,
                         const Point &point,
                         const T time ) {
    if ( nc.cont_kine != ContactKinematics::CURRENT_NORMAL )
        return dynamic_vector< T >();

    const auto x = new_pt( basis, coefficients, point );
    const T g0 = gap_function( x, nc.kinematic_normal, time );
    const T h = std::cbrt( std::numeric_limits< T >::epsilon() );
    static_vector< T, DIM > dg_dn = static_vector< T, DIM >::Zero();
    for ( int d = 0; d < DIM; d++ ) {
        auto np = nc.kinematic_normal;
        auto nm = nc.kinematic_normal;
        np( d ) += h;
        nm( d ) -= h;
        const T gp = gap_function( x, np, time );
        const T gm = gap_function( x, nm, time );
        const bool vp = is_valid_gap( gp );
        const bool vm = is_valid_gap( gm );
        if ( vp && vm )
            dg_dn( d ) = ( gp - gm ) / ( T( 2 ) * h );
        else if ( vp )
            dg_dn( d ) = ( gp - g0 ) / h;
        else if ( vm )
            dg_dn( d ) = ( g0 - gm ) / h;
    }
    return nc.dn_du.transpose() * dg_dn;
}

} // namespace priv
} // namespace mechanics
} // namespace disk