/*
 *       /\        Matteo Cicuttin (C) 2016, 2017, 2018
 *      /__\       matteo.cicuttin@enpc.fr
 *     /_\/_\      École Nationale des Ponts et Chaussées - CERMICS
 *    /\    /\
 *   /__\  /__\    DISK++, a template library for DIscontinuous SKeletal
 *  /_\/_\/_\/_\   methods.
 *
 * This file is copyright of the following authors:
 * Nicolas Pignet  (C) 2019                     nicolas.pignet@enpc.fr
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
#include "diskpp/mechanics/NewtonSolver/GenericIteration.hpp"

#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

namespace disk {
namespace mechanics {
template < typename MeshType >
class ExplicitIteration : public GenericIteration< MeshType > {
    using base = GenericIteration< MeshType >;
    using mesh_type = typename base::mesh_type;
    using scalar_type = typename base::scalar_type;
    using matrix_type = typename base::matrix_type;
    using vector_type = typename base::vector_type;
    using param_type = typename base::param_type;
    using bnd_type = typename base::bnd_type;
    using behavior_type = typename base::behavior_type;
    using elem_type = typename base::elem_type;
    using assembler_type = typename base::assembler_type;
    using func_type = typename base::func_type;

    std::vector< vector_type > m_vhalf;
    bnd_type bnd_next;

    // Expand the face solution and recover the cell solution by decondensation.
    std::vector< vector_type >
    reconstruct( const mesh_type &msh,
                 const bnd_type &bc,
                 const MeshDegreeInfo< mesh_type > &degree_infos ) {
        const auto [uf, idx] = this->m_assembler.expand_solution( msh, bc, this->m_system_displ );
        std::vector< vector_type > result( msh.cells_size() );
        for ( auto &cl : msh ) {
            const auto cid = msh.lookup( cl );
            const auto di = degree_infos.cellDegreeInfo( msh, cl );
            const auto nc = vector_cell_dofs( msh, di );
            const auto nf = vector_faces_dofs( msh, di.facesDegreeInfo() );
            vector_type face( nf );
            const auto fids = faces_id( msh, cl );
            Eigen::Index off = 0;
            for ( const auto face_id : fids ) {
                const std::size_t fid = static_cast< std::size_t >( face_id );
                const Eigen::Index start = idx( static_cast< Eigen::Index >( fid ) );
                const Eigen::Index count = idx( static_cast< Eigen::Index >( fid + 1 ) ) - start;
                face.segment( off, count ) = uf.segment( start, count );
                off += count;
            }
            if ( off != nf )
                throw std::runtime_error( "Face reconstruction size mismatch" );
            result[cid].resize( nc + nf );
            result[cid].head( nc ) = this->m_bL[cid] - this->m_AL[cid] * face;
            result[cid].tail( nf ) = face;
        }
        return result;
    }

  public:
    ExplicitIteration( const mesh_type &msh,
                       const bnd_type &bnd,
                       const param_type &rp,
                       const MeshDegreeInfo< mesh_type > &degrees,
                       const std::shared_ptr< solvers::sparse_solver< scalar_type > > solver,
                       const TimeStep< scalar_type > &step )
        : base( msh, bnd, rp, degrees, solver, step ), bnd_next( bnd ) {
        if ( rp.getUnsteadyScheme() != DynamicType::LEAP_FROG )
            throw std::invalid_argument( "ExplicitIteration requires LEAP_FROG" );
    }

    InitInfo
    initialize( const mesh_type &msh,
                const bnd_type &bnd,
                const param_type &rp,
                const MeshDegreeInfo< mesh_type > &degrees,
                NonLinearData< scalar_type > &data,
                behavior_type &behavior,
                const StabCoeffManager< scalar_type > &stab,
                MultiTimeField< scalar_type > &fields ) override {

        InitInfo info;

        timecounter tc;

        if ( !this->m_lin_solv->is_factorized() ) {
            this->m_assembler.initialize();

            tc.tic();
            data.m_lhs_loc = std::make_shared< std::map< int, matrix_type > >();

            for ( auto &cl : msh ) {
                const auto cid = msh.lookup( cl );
                const auto di = degrees.cellDegreeInfo( msh, cl );
                const auto nc = vector_cell_dofs( msh, di );
                const auto nf = vector_faces_dofs( msh, di.facesDegreeInfo() );
                if ( rp.getMassStabilizationType() == MassStabilizationType::NO )
                    throw std::invalid_argument( "Explicit scheme requires stabilized mass" );
                const matrix_type mass = this->m_dyna.mass_matrix_stabilized( msh, cl, degrees );
                ( *data.m_lhs_loc )[cid] = mass;
                const vector_type zero = vector_type::Zero( nc + nf );
                const auto sc = make_vector_static_condensation_withMatrix(
                    msh, cl, degrees, mass, zero, true );
                const auto &lc = std::get< 0 >( sc );
                this->m_assembler.assemble( msh, cl, bnd, lc.first, lc.second );
            }
            tc.toc();
            info.m_time_dyna += tc.elapsed();

            tc.tic();
            this->m_assembler.finalize();
            tc.toc();
            info.m_time_solve += tc.elapsed();

            if ( this->m_lin_solv->factorize( this->m_assembler.LHS ) !=
                 solvers::direct_solver_status::ok )
                throw std::runtime_error( "Mass factorization failed" );
        }

        tc.tic();
        const scalar_type dt = this->m_time_step.increment_time();
        // The previous state is t^{n-1}; this step constructs u^n.
        bnd_next.setTime( this->m_time_step.end_time() + dt );

        const auto up = fields.getPreviousField( FieldName::DEPL );
        const auto vp = fields.getPreviousField( FieldName::VITE );
        const auto ap = fields.getPreviousField( FieldName::ACCE );

        auto u = up;
        std::vector< vector_type > uc( msh.cells_size() );
        m_vhalf.resize( msh.cells_size() );

        for ( auto &cl : msh ) {
            const auto cid = msh.lookup( cl );
            const auto di = degrees.cellDegreeInfo( msh, cl );
            const auto nc = vector_cell_dofs( msh, di );

            switch ( rp.getUnsteadyScheme() ) {
            case DynamicType::LEAP_FROG: {
                m_vhalf[cid] = vp[cid] + scalar_type( 0.5 ) * dt * ap[cid];
                u[cid] = up[cid] + dt * m_vhalf[cid];
                apply_dirichlet( msh, cl, di, bnd, u[cid] );
                uc[cid] = u[cid].head( nc );
            } break;

            default:
                throw std::invalid_argument( "Time scheme not implemented." );
                break;
            }
        }

        fields.setCurrentField( FieldName::DEPL, u );
        fields.setCurrentField( FieldName::DEPL_CELLS, uc );
        tc.toc();
        info.m_time_dyna += tc.elapsed();

        return info;
    }

    AssemblyInfo
    assemble( const mesh_type &msh,
              const bnd_type &bnd,
              const param_type &rp,
              const MeshDegreeInfo< mesh_type > &degrees,
              const std::unique_ptr< func_type > &lf,
              NonLinearData< scalar_type > &data,
              behavior_type &behavior,
              StabCoeffManager< scalar_type > &stab,
              MultiTimeField< scalar_type > &fields ) override {

        AssemblyInfo ai;
        elem_type elem;
        this->m_assembler.initialize();
        this->m_F_int = 0;
        const bool small = ( behavior.getDeformation() == SMALL_DEF );

        const scalar_type dt = this->m_time_step.increment_time();
        const scalar_type dt2 = dt * dt;
        const auto time = this->m_time_step.end_time(); // t^n
        const auto load = this->_getLoad( lf, time );

        const auto u = fields.getCurrentField( FieldName::DEPL );
        const auto up = fields.getPreviousField( FieldName::DEPL );

        timecounter tc, ttot;
        ttot.tic();

        for ( auto &cl : msh ) {
            const auto cid = msh.lookup( cl );
            const auto &un = u.at( cid );

            tc.tic();
            const auto grad = _gradrec( msh, cl, rp, degrees, small, data.m_gradient_precomputed );
            tc.toc();
            ai.m_time_gradrec += tc.elapsed();

            // -----------------------------------------
            // Rigidity + contact contribution
            // -----------------------------------------

            tc.tic();
            elem.compute( msh,
                          cl,
                          bnd,
                          rp,
                          degrees,
                          load,
                          grad,
                          un,
                          m_vhalf.at( cid ),
                          this->m_time_step,
                          behavior,
                          stab,
                          small,
                          false );

            vector_type rhs = elem.RTF;
            tc.toc();
            ai.m_time_elem += tc.elapsed();

            // -----------------------------------------
            // Stabilization contribution
            // -----------------------------------------

            tc.tic();
            if ( rp.m_stab ) {
                rhs -= stab.getValue( msh, cl ) *
                       _stab( msh, cl, rp, degrees, data.m_stab_precomputed ) * un;
            }
            tc.toc();
            ai.m_time_stab += tc.elapsed();

            // -----------------------------------------
            // Inertial contribution
            // -----------------------------------------

            tc.tic();
            const auto &mass = data.m_lhs_loc->at( cid );

            switch ( rp.getUnsteadyScheme() ) {
            case DynamicType::LEAP_FROG: {
                // Displacements at t^n and t^{n-1}
                const vector_type &u_n = un;
                const vector_type &u_nm1 = up.at( cid );

                // Leapfrog displacement predictor
                const vector_type u_pred = scalar_type( 2 ) * u_n - u_nm1;

                // Complete RHS:
                // M^e u^{n+1} = M^e(2u^n-u^{n-1}) + dt^2 R^n
                rhs *= dt2;
                rhs += mass * u_pred;
            } break;

            default:
                throw std::invalid_argument( "Time scheme not implemented." );
                break;
            }

            // -----------------------------------------
            // Static condensation
            // -----------------------------------------

            tc.tic();
            const auto sc = make_vector_static_condensation_withMatrix(
                msh, cl, degrees, mass, rhs, true, true );
            const auto &lc = std::get< 0 >( sc );
            this->m_AL[cid] = std::get< 1 >( sc );
            this->m_bL[cid] = std::get< 2 >( sc );

            ai.m_time_statcond += tc.elapsed();

            tc.tic();
            this->m_assembler.assemble_rhs( msh, cl, bnd_next, lc.first, lc.second );
            tc.toc();
            ai.m_time_assembler += tc.elapsed();
        }

        ai.m_time_law = elem.time_law;
        ai.m_time_contact = elem.time_contact;
        ai.m_time_load = elem.time_load;
        ai.m_time_rigi = elem.time_rigi;
        ai.m_time_fint = elem.time_fint;

        // Neumann loads are added after local assembly. Scale only their increment.
        tc.tic();
        this->m_assembler.impose_neumann_boundary_conditions( msh, bnd, 1, dt2 );
        this->m_assembler.finalize();
        tc.toc();
        ai.m_time_assembler += tc.elapsed();

        ttot.toc();
        ai.m_time_assembly = ttot.elapsed();
        ai.m_linear_system_size = this->m_assembler.LHS.rows();
        return ai;
    }

    SolveInfo
    solve() override {
        timecounter tc;
        tc.tic();
        const auto status = this->m_lin_solv->solve( this->m_assembler.RHS, this->m_system_displ );
        tc.toc();
        if ( status != solvers::direct_solver_status::ok )
            throw std::runtime_error( "Mass solve failed" );
        return SolveInfo(
            this->m_assembler.LHS.rows(), this->m_assembler.LHS.nonZeros(), tc.elapsed() );
    }

    scalar_type
    postprocess( const mesh_type &msh,
                 const bnd_type &bnd,
                 const param_type &rp,
                 const MeshDegreeInfo< mesh_type > &degrees,
                 const std::unique_ptr< func_type > &lf,
                 NonLinearData< scalar_type > &data,
                 behavior_type &behavior,
                 StabCoeffManager< scalar_type > &stab,
                 MultiTimeField< scalar_type > &fields ) override {
        timecounter tc;
        tc.tic();

        const auto unext = reconstruct( msh, bnd_next, degrees );
        const auto un = fields.getCurrentField( FieldName::DEPL );
        const auto up = fields.getPreviousField( FieldName::DEPL );

        const scalar_type dt = this->m_time_step.increment_time();
        const scalar_type dt2 = dt * dt;
        const scalar_type un_dt2 = 1.0 / dt2;
        const scalar_type un_dts2 = 1.0 / ( scalar_type( 2 ) * dt );

        std::vector< vector_type > v( msh.cells_size() ), a( msh.cells_size() );
        std::vector< vector_type > vc( msh.cells_size() ), ac( msh.cells_size() );

        for ( auto &cl : msh ) {
            const auto cid = msh.lookup( cl );
            const auto nc = vector_cell_dofs( msh, degrees.cellDegreeInfo( msh, cl ) );

            switch ( rp.getUnsteadyScheme() ) {
            case DynamicType::LEAP_FROG: {
                a[cid] = ( unext[cid] - scalar_type( 2 ) * un[cid] + up[cid] ) * un_dt2;
                v[cid] = ( unext[cid] - up[cid] ) * un_dts2;
                ac[cid] = a[cid].head( nc );
                vc[cid] = v[cid].head( nc );
            } break;

            default:
                throw std::invalid_argument( "Time scheme not implemented." );
                break;
            }
        }

        fields.setCurrentField( FieldName::VITE, v );
        fields.setCurrentField( FieldName::VITE_CELLS, vc );
        fields.setCurrentField( FieldName::ACCE, a );
        fields.setCurrentField( FieldName::ACCE_CELLS, ac );

        tc.toc();
        return tc.elapsed();
    }

    bool
    convergence( const param_type &,
                 const size_t iter,
                 const MultiTimeField< scalar_type > & ) override {
        return iter > 0;
    }
};
} // namespace mechanics
} // namespace disk