!Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at https://git.ustc.edu.cn/ustc_lacar/development/iamas/-/blob/iAMAS/LICENSE
!

module atm_time_integration

   use iamas_derived_types
   use iamas_pool_routines
   use iamas_kind_types
   use iamas_constants
   use iamas_dmpar
   use iamas_vector_reconstruction
   ! Added only clause to keep xlf90 from getting confused from the overloaded abs intrinsic in iamas_timekeeping
   use iamas_timekeeping, only: iAMAS_Time_type, iAMAS_TimeInterval_type, &
                               iamas_set_time, iamas_set_timeInterval, iamas_get_time, operator(+), add_t_ti
   use iamas_timer

#ifdef DO_PHYSICS
   use iamas_atmphys_driver_microphysics
   use iamas_atmphys_todynamics
   use iamas_atmphys_utilities
#endif

   use iamas_atm_boundaries, only : nSpecZone, nRelaxZone, nBdyZone, iamas_atm_get_bdy_state, iamas_atm_get_bdy_tend, iamas_atm_apply_chem_lbcs  ! regional_iAMAS addition
   
#ifdef DO_CHEMISTRY
   use iamas_atmchem_todynamics
#endif

   use iamas_atm_iau  
   use iamas_les_sgs, only : iamas_les_compute_coefficients, iamas_les_add_sgs_tendencies, &
                             iamas_les_enforce_tke_floor, iamas_les_apply_lbc_tke_minimum, &
                             iamas_les_prepare_lbc_tke_driving

   integer :: timerid, secs, u_secs

   ! Used to store physics tendencies for dynamics variables
   real (kind=RKIND), allocatable, dimension(:,:) :: tend_ru_physics, tend_rtheta_physics, tend_rho_physics
   
   ! Used in compute_dyn_tend
   real (kind=RKIND), allocatable, dimension(:,:) :: qtot 
   real (kind=RKIND), allocatable, dimension(:,:) :: delsq_theta, delsq_w, delsq_divergence
   real (kind=RKIND), allocatable, dimension(:,:) :: delsq_u
!   real (kind=RKIND), allocatable, dimension(:,:) :: delsq_circulation    ! no longer used -> removed 
   real (kind=RKIND), allocatable, dimension(:,:) :: delsq_vorticity
   real (kind=RKIND), allocatable, dimension(:,:) :: dpdz

   ! Used in atm_advance_scalars
   real (kind=RKIND), dimension(:,:,:), allocatable :: horiz_flux_array_scalar
#ifdef DO_CHEMISTRY
   real (kind=RKIND), dimension(:,:,:), allocatable :: horiz_flux_array_chem
   real (kind=RKIND), dimension(:,:), allocatable :: chem_old_arr, chem_new_arr
   real (kind=RKIND), dimension(:,:,:), allocatable :: chem_tend_array
#endif

   ! Used in atm_advance_scalars_mono
   real (kind=RKIND), dimension(:,:), allocatable :: scalar_old_arr, scalar_new_arr
   real (kind=RKIND), dimension(:,:), allocatable :: s_max_arr, s_min_arr
   real (kind=RKIND), dimension(:,:,:), allocatable :: scale_array
   real (kind=RKIND), dimension(:,:), allocatable :: flux_array
   real (kind=RKIND), dimension(:,:), allocatable :: flux_upwind_tmp_arr
   real (kind=RKIND), dimension(:,:), allocatable :: flux_tmp_arr
   real (kind=RKIND), dimension(:,:), allocatable :: wdtn_arr
   real (kind=RKIND), dimension(:,:), allocatable :: rho_zz_int
   real (kind=RKIND), dimension(:,:,:), allocatable :: scalar_tend_array


   real (kind=RKIND), dimension(:,:,:), allocatable :: scalars_driving ! regional_iAMAS addition 
   real (kind=RKIND), dimension(:,:), allocatable :: ru_driving_tend ! regional_iAMAS addition 
   real (kind=RKIND), dimension(:,:), allocatable :: rt_driving_tend ! regional_iAMAS addition 
   real (kind=RKIND), dimension(:,:), allocatable :: rho_driving_tend ! regional_iAMAS addition 
   real (kind=RKIND), dimension(:,:), allocatable :: ru_driving_values ! regional_iAMAS addition 
   real (kind=RKIND), dimension(:,:), allocatable :: rt_driving_values ! regional_iAMAS addition 
   real (kind=RKIND), dimension(:,:), allocatable :: rho_driving_values ! regional_iAMAS addition 
   integer, dimension(:), pointer :: bdyMaskEdge ! regional_iAMAS addition
   logical, pointer :: config_apply_lbcs
   
   ! Used in compute_solve_diagnostics
   real (kind=RKIND), allocatable, dimension(:,:) :: ke_vertex
   real (kind=RKIND), allocatable, dimension(:,:) :: ke_edge

   type (iAMAS_Clock_type), pointer, private :: clock
   type (block_type), pointer, private :: blocklist
   integer, private :: iamas_les_debug_rank = -1
   logical, private :: iamas_les_debug_enabled = .false.


   ! Used for Rayleigh damping on u
   ! NB: We do not necessarily want this to vary with calendar, as it is used to set
   ! a timescale in seconds given a timescale in days, and it could be rather confusing
   ! if damping in the model changed with the simulation calendar
   real (kind=RKIND), parameter, private :: seconds_per_day = 86400.0_RKIND
! xinqu added inteface for kokkos
   interface
      subroutine iamas_scalar_set_context(package_id) bind(C,name="iamas_scalar_set_context")
         use, intrinsic :: iso_c_binding
         integer(c_int), value :: package_id
      end subroutine
   end interface
   interface dynamics_kokkos
      subroutine  advance_scalars_kokkos(maxEdges,num_scalars_dummy,nCells,nVertLevels_dummy,dt, &
            cellStart,cellEnd,vertexStart,vertexEnd,edgeStart,edgeEnd, &
            cellSolveStart, cellSolveEnd,vertexSolveStart,vertexSolveEnd,edgeSolveStart,edgeSolveEnd, &
            coef_3rd_order,scalar_old,scalar_new,rho_zz_old,rho_zz_new,kdiff, &
            uhAvg,wwAvg,deriv_two,dvEdge, &
            cellsOnEdge, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, invAreaCell, &
            scalar_tend_save, fnm, fnp, rdnw, meshScalingDel2, meshScalingDel4, &
            bdyMaskCell, bdyMaskEdge, &
            nAdvCellsForEdge, advCellsForEdge, adv_coefs, adv_coefs_3rd, rho_edge, qv_init, zgrid, &
            nCellsSolve, nEdges, horiz_flux_arr, rk_step, config_time_integration_order, &
            advance_density, config_apply_lbcs, wdtn_scalar,scalar_tend_column,scalar_tend, rho_zz_int) bind(C,name="advance_scalars_kokkos")
         use, intrinsic :: iso_c_binding
         use :: flcl_ndarray_mod
         integer, intent(in) :: num_scalars_dummy,maxEdges
         integer, intent(in) :: nCells, nEdges
         integer, intent(in) :: nVertLevels_dummy, nCellsSolve
         real, intent(in) :: dt
         integer, intent(in) :: cellStart,cellEnd,vertexStart,vertexEnd,edgeStart,edgeEnd
         integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
         integer, intent(in) :: rk_step, config_time_integration_order
         logical, intent(in) :: advance_density
         logical, intent(in) :: config_apply_lbcs
         type(nd_array_t) :: scalar_old
         type(nd_array_t) :: scalar_new
         type(nd_array_t) :: scalar_tend_save
         type(nd_array_t) :: deriv_two
         type(nd_array_t) :: rho_zz_old,rho_zz_new
         type(nd_array_t) :: uhAvg, rho_edge, kdiff
         type(nd_array_t) :: wwAvg, zgrid
         type(nd_array_t) :: dvEdge
         type(nd_array_t) :: qv_init
         type(nd_array_t) :: cellsOnEdge
         type(nd_array_t) :: advCellsForEdge
         type(nd_array_t) :: edgesOnCell
         type(nd_array_t) :: nAdvCellsForEdge
         type(nd_array_t) :: nEdgesOnCell
         type(nd_array_t) :: adv_coefs, adv_coefs_3rd
         type(nd_array_t) :: edgesOnCell_sign
         type(nd_array_t) :: fnm, fnp, rdnw
         type(nd_array_t):: meshScalingDel2, meshScalingDel4
         type(nd_array_t):: wdtn_scalar,scalar_tend_column
         real, intent(in) :: coef_3rd_order
         type(nd_array_t) :: horiz_flux_arr
         type(nd_array_t) :: scalar_tend
         type(nd_array_t) :: rho_zz_int
         type(nd_array_t) :: invAreaCell
         type(nd_array_t) :: bdyMaskEdge
         type(nd_array_t) :: bdyMaskCell
      end subroutine
      subroutine advance_scalars_mono_precomm_kokkos(maxEdges,nCells, nEdges, nVertLevels_dummy, dt,                             &
         cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd,                                                         &
         cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd,                           &
         coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old,                                  &
         rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell,                                    &
         edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge,                                          &
         advCellsForEdge, adv_coefs, adv_coefs_3rd,scale_arr,scalar_old, scalar_new, 						                           &
         s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp,                                                            &
         scale_array_scalars, scalar_new_arr_scalars, scalar_old_arr_scalars, flux_array_scalars,wdtn_array_scalars,             &
         bdyMaskCell, bdyMaskEdge,                                                                                               &
         advance_density, config_apply_lbcs,rho_zz_int) bind(C,name="advance_scalars_mono_precomm_kokkos")
            use, intrinsic :: iso_c_binding
            use :: flcl_ndarray_mod
            integer(c_int), intent(in)                   :: nCells           ! for allocating stack variables
            integer(c_int), intent(in)                   :: nEdges           ! for allocating stack variables
            integer(c_int), intent(in)                   :: nVertLevels_dummy
            integer(c_int), intent(in)                   :: num_scalars_dummy
            real(c_double), intent(in)                   :: dt
            integer(c_int), intent(in)                   :: cellStart, cellEnd,vertexStart, vertexEnd, edgeStart, edgeEnd, maxEdges
            integer(c_int), intent(in)                   :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
            logical(c_bool), intent(in)                  :: advance_density
            logical(c_bool), intent(in)                  :: config_apply_lbcs
            type(nd_array_t)                     	      :: rho_zz_int
            real(c_double), intent(in)                   :: coef_3rd_order
            integer(c_int), intent(in)                   :: nCellsSolve
            type(nd_array_t)                     	      :: uhAvg, wwAvg, scalar_tend, rho_zz_old, rho_zz_new
            type(nd_array_t)                     		   :: scalars_old, scalars_new
            type(nd_array_t)                     		   :: invAreaCell, dvEdge
            type(nd_array_t)                     		   :: cellsOnEdge, cellsOnCell, edgesOnCell
            type(nd_array_t)                     		   :: edgesOnCell_sign
            type(nd_array_t)                     		   :: nEdgesOnCell
            type(nd_array_t)                     		   :: fnm, fnp, rdnw
            type(nd_array_t)                     		   :: nAdvCellsForEdge
            type(nd_array_t)                     		   :: advCellsForEdge
            type(nd_array_t)                     		   :: adv_coefs, adv_coefs_3rd
            type(nd_array_t)                     		   :: scalar_old, scalar_new
            type(nd_array_t)                     		   :: s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp
            type(nd_array_t)                     		   :: scale_array_scalars, scalar_new_arr_scalars, scalar_old_arr_scalars, flux_array_scalars,wdtn_array_scalars
            type(nd_array_t)                     		   :: scale_arr
            type(nd_array_t)                     		   :: bdyMaskCell, bdyMaskEdge
      end subroutine
      subroutine advance_scalars_mono_afcomm_kokkos(maxEdges,nCells, nEdges, nVertLevels_dummy, dt,                              &
         cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd,                                                         &
         cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd,                           &
         coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old,                                  &
         rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell,                                    & 
         edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge,                                          & 
         advCellsForEdge, adv_coefs,adv_coefs_3rd,scale_arr,scalar_old, scalar_new, 						                           &
         s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp,                                                            &
         scale_array_scalars, scalar_new_arr_scalars, scalar_old_arr_scalars, flux_array_scalars,wdtn_array_scalars,             &
         bdyMaskCell, bdyMaskEdge,                                                                                               &
         advance_density,config_apply_lbcs,config_adv_mono_comm,rho_zz_int) bind(C,name="advance_scalars_mono_afcomm_kokkos")
            use, intrinsic :: iso_c_binding
            use :: flcl_ndarray_mod
            integer(c_int), intent(in)                   :: nCells           ! for allocating stack variables
            integer(c_int), intent(in)                   :: nEdges           ! for allocating stack variables
            integer(c_int), intent(in)                   :: nVertLevels_dummy
            integer(c_int), intent(in)                   :: num_scalars_dummy
            real(c_double), intent(in)                   :: dt
            integer(c_int), intent(in)                   :: cellStart, cellEnd,vertexStart, vertexEnd, edgeStart, edgeEnd, maxEdges
            integer(c_int), intent(in)                   :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
            logical(c_bool), intent(in)                  :: advance_density
            logical(c_bool), intent(in)                  :: config_apply_lbcs
            logical(c_bool), intent(in)                  :: config_adv_mono_comm
            type(nd_array_t)                     		   :: rho_zz_int
            real(c_double), intent(in)                   :: coef_3rd_order 
            integer(c_int), intent(in)                   :: nCellsSolve 
            type(nd_array_t)                     		   :: uhAvg, wwAvg, scalar_tend, rho_zz_old, rho_zz_new
            type(nd_array_t)                     		   :: scalars_old, scalars_new
            type(nd_array_t)                     		   :: invAreaCell, dvEdge
            type(nd_array_t)                     		   :: cellsOnEdge, cellsOnCell, edgesOnCell
            type(nd_array_t)                     		   :: edgesOnCell_sign
            type(nd_array_t)                     		   :: nEdgesOnCell
            type(nd_array_t)                     		   :: fnm, fnp, rdnw
            type(nd_array_t)                     		   :: nAdvCellsForEdge
            type(nd_array_t)                     		   :: advCellsForEdge
            type(nd_array_t)                     		   :: scale_arr
            type(nd_array_t)                     		   :: scalar_old, scalar_new
            type(nd_array_t)                     		   :: s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp
            type(nd_array_t)                     		   :: scale_array_scalars, scalar_new_arr_scalars, scalar_old_arr_scalars, flux_array_scalars,wdtn_array_scalars
            type(nd_array_t)                     		   :: adv_coefs, adv_coefs_3rd
            type(nd_array_t)                     		   :: bdyMaskCell, bdyMaskEdge
      end subroutine
        subroutine atm_recover_large_step_variables_kokkos(nVertLevels, num_scalars, maxEdges,nCells, nEdges, nCellsSolve, nEdgesSolve, dt, ns, rk_step, &
            wwAvg, rw_save, w, rw, rw_p, rtheta_p, rtheta_pp, rtheta_p_save, rt_diabatic_tend, rho_p, &
            rho_p_save, rho_pp, rho_zz, rho_base, ruAvg, ru_save, ru_p, u, ru, exner, exner_base, &
            rtheta_base, pressure_p, zz, theta_m, pressure_b, scalars, fzm, fzp, &
            phi_p, phi_base, &
            zb, zb3, zb_cell, zb3_cell, edgesOnCell_sign, cellsOnEdge, edgesOnCell, nEdgesOnCell, &
            cf1, cf2, cf3, &
            bdyMaskCell, &  !  addition for regional_iAMAS
            cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
            cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd) bind(C,name="atm_recover_large_step_variables_kokkos")
            use, intrinsic :: iso_c_binding
            use :: flcl_ndarray_mod
            integer(c_int), intent(in) :: nVertLevels, num_scalars, maxEdges, nCells, nEdges, nCellsSolve, nEdgesSolve
            integer(c_int), intent(in) :: ns, rk_step
            real(c_double), intent(in) :: dt
            type(nd_array_t) :: bdyMaskCell
            
            type(nd_array_t) :: wwAvg
            type(nd_array_t) :: rw_save
            type(nd_array_t) :: w
            type(nd_array_t) :: rw
            type(nd_array_t) :: rw_p
            type(nd_array_t) :: rtheta_p
            type(nd_array_t) :: rtheta_pp
            type(nd_array_t) :: rtheta_p_save
            type(nd_array_t) :: rt_diabatic_tend
            type(nd_array_t) :: rho_p
            type(nd_array_t) :: rho_p_save
            type(nd_array_t) :: rho_pp
            type(nd_array_t) :: rho_zz
            type(nd_array_t) :: rho_base
            type(nd_array_t) :: ruAvg
            type(nd_array_t) :: ru_save
            type(nd_array_t) :: ru_p
            type(nd_array_t) :: u
            type(nd_array_t) :: ru
            type(nd_array_t) :: exner
            type(nd_array_t) :: exner_base
            type(nd_array_t) :: rtheta_base
            type(nd_array_t) :: pressure_p
            type(nd_array_t) :: zz
            type(nd_array_t) :: theta_m
            type(nd_array_t) :: pressure_b
            type(nd_array_t) :: phi_p
            type(nd_array_t) :: phi_base
            type(nd_array_t) :: scalars
            type(nd_array_t) :: fzm
            type(nd_array_t) :: fzp
            type(nd_array_t) :: zb
            type(nd_array_t) :: zb3
            type(nd_array_t) :: zb_cell
            type(nd_array_t) :: zb3_cell
            type(nd_array_t) :: edgesOnCell_sign
            type(nd_array_t) :: cellsOnEdge
            type(nd_array_t) :: edgesOnCell
            type(nd_array_t) :: nEdgesOnCell

            real(c_double) :: cf1, cf2, cf3

            integer(c_int), intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
            integer(c_int), intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
         end subroutine
         subroutine atm_compute_solve_diagnostics_kokkos(nVertLevels, maxEdges2, maxEdges, nCells, nEdges, nVertices, &
            vertexDegree, dt, config_apvm_upwinding, &
            fVertex, fEdge, invAreaTriangle, invAreaCell, dvEdge, dcEdge, invDvEdge, invDcEdge, &
            weightsOnEdge, kiteAreasOnVertex, h_edge, h, u, v, vorticity, ke, pv_edge, pv_vertex, pv_cell, &
            gradPVn, gradPVt, divergence, cellsOnEdge, cellsOnVertex, verticesOnEdge, edgesOnCell, edgesOnEdge, &
            edgesOnVertex, kiteForCell, verticesOnCell, edgesOnVertex_sign, edgesOnCell_sign, nEdgesOnCell, nEdgesOnEdge, &
            cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, ke_edge, ke_vertex, &
            rk_step) bind(C,name="atm_compute_solve_diagnostics_kokkos")
            use, intrinsic :: iso_c_binding
            use :: flcl_ndarray_mod
            integer(c_int), intent(in) :: nVertLevels, maxEdges2, maxEdges, nCells, nEdges, nVertices, vertexDegree
            real(c_double), intent(in) :: dt, config_apvm_upwinding
            type(nd_array_t) :: fVertex
            type(nd_array_t) :: fEdge
            type(nd_array_t) :: invAreaTriangle
            type(nd_array_t) :: invAreaCell
            type(nd_array_t) :: dvEdge
            type(nd_array_t) :: dcEdge
            type(nd_array_t) :: invDvEdge
            type(nd_array_t) :: invDcEdge
            type(nd_array_t) :: weightsOnEdge
            type(nd_array_t) :: kiteAreasOnVertex
            type(nd_array_t) :: h_edge
            type(nd_array_t) :: h
            type(nd_array_t) :: u
            type(nd_array_t) :: v
            type(nd_array_t) :: vorticity
            type(nd_array_t) :: ke
            type(nd_array_t) :: pv_edge
            type(nd_array_t) :: pv_vertex
            type(nd_array_t) :: pv_cell
            type(nd_array_t) :: gradPVn
            type(nd_array_t) :: gradPVt
            type(nd_array_t) :: divergence
            type(nd_array_t) :: cellsOnEdge
            type(nd_array_t) :: cellsOnVertex
            type(nd_array_t) :: verticesOnEdge
            type(nd_array_t) :: edgesOnCell
            type(nd_array_t) :: edgesOnEdge
            type(nd_array_t) :: edgesOnVertex
            type(nd_array_t) :: kiteForCell
            type(nd_array_t) :: verticesOnCell
            type(nd_array_t) :: edgesOnVertex_sign
            type(nd_array_t) :: edgesOnCell_sign
            type(nd_array_t) :: nEdgesOnCell
            type(nd_array_t) :: nEdgesOnEdge

            type(nd_array_t) :: ke_edge
            type(nd_array_t) :: ke_vertex

            integer(c_int), intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd

            integer(c_int), intent(in), optional :: rk_step
         end subroutine
         subroutine atm_compute_dyn_tend_kokkos(nCells, nEdges, nVertices, nVertLevels, &
            nCellsSolve, nEdgesSolve, vertexDegree, maxEdges, maxEdges2, num_scalars, moist_start, moist_end, &
            fEdge, dvEdge, dcEdge, invDcEdge, invDvEdge, invAreaCell, invAreaTriangle, meshScalingDel2, meshScalingDel4, &
            weightsOnEdge, zgrid, rho_edge, rho_zz, ru, u, v, tend_u, &
            divergence, vorticity, ke, pv_edge, theta_m, rw, tend_rho, &
            rt_diabatic_tend, tend_theta, tend_w, w, cqw, rb, rr, pp, pressure_b, phi_p, phi_base, zz, zxu, cqu, & 
            h_divergence, kdiff, edgesOnCell_sign, edgesOnVertex_sign, rw_save, ru_save, &
            theta_m_save, exner, rr_save, scalars, tend_u_euler, tend_w_euler, tend_theta_euler, deriv_two, &
            cellsOnEdge, verticesOnEdge, edgesOnCell, edgesOnEdge, cellsOnCell, edgesOnVertex, nEdgesOnCell, nEdgesOnEdge, &
            latCell, latEdge, angleEdge, u_init, v_init, advCellsForEdge, nAdvCellsForEdge, adv_coefs, adv_coefs_3rd, &
            rdzu, rdzw, fzm, fzp, qv_init, t_init, cf1, cf2, cf3, r_earth, ur_cell, vr_cell, defc_a, defc_b, &
            tend_w_pgf, tend_w_buoy, coef_3rd_order, c_s, config_mix_full, config_horiz_mixing, config_del4u_div_factor, &
            config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_theta_eddy_visc2, config_v_theta_eddy_visc2, &
            config_h_theta_eddy_visc4, config_h_mom_eddy_visc4, config_visc4_2dsmag, config_len_disp, rk_step, dt, &
            config_iamas_cam_coef, config_include_kinetic_visc,  &
            config_rayleigh_damp_u, config_rayleigh_damp_u_timescale_days, config_number_rayleigh_damp_u_levels, &
            tend_rtheta_adv, rthdynten, qtot, tend_rtheta_physics, tend_rho_physics, tend_ru_physics,&
            delsq_theta, delsq_w, delsq_divergence,delsq_u,delsq_vorticity,dpdz, &
            cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
            cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd) bind(C,name="atm_compute_dyn_tend_kokkos")
            use, intrinsic :: iso_c_binding
            use :: flcl_ndarray_mod
            integer(c_int), intent(in) :: nCells, nEdges, nVertices, nVertLevels, nCellsSolve, nEdgesSolve, vertexDegree, &
                  maxEdges, maxEdges2, num_scalars, moist_start, moist_end

            type(nd_array_t) :: fEdge
            type(nd_array_t) :: dvEdge
            type(nd_array_t) :: dcEdge
            type(nd_array_t) :: invDcEdge
            type(nd_array_t) :: invDvEdge
            type(nd_array_t) :: invAreaCell
            type(nd_array_t) :: invAreaTriangle
            type(nd_array_t) :: meshScalingDel2
            type(nd_array_t) :: meshScalingDel4
            type(nd_array_t) :: weightsOnEdge
            type(nd_array_t) :: zgrid
            type(nd_array_t) :: rho_edge
            type(nd_array_t) :: rho_zz
            type(nd_array_t) :: ru
            type(nd_array_t) :: u
            type(nd_array_t) :: v
            type(nd_array_t) :: tend_u
            type(nd_array_t) :: divergence
            type(nd_array_t) :: vorticity
            type(nd_array_t) :: ke
            type(nd_array_t) :: pv_edge
            type(nd_array_t) :: theta_m
            type(nd_array_t) :: rw
            type(nd_array_t) :: tend_rho
            type(nd_array_t) :: rt_diabatic_tend
            type(nd_array_t) :: tend_theta
            type(nd_array_t) :: tend_w
            type(nd_array_t) :: w
            type(nd_array_t) :: cqw
            type(nd_array_t) :: rb
            type(nd_array_t) :: rr
            type(nd_array_t) :: pp
            type(nd_array_t) :: pressure_b
            type(nd_array_t) :: phi_p
            type(nd_array_t) :: phi_base
            type(nd_array_t) :: zz
            type(nd_array_t) :: zxu
            type(nd_array_t) :: cqu
            type(nd_array_t) :: h_divergence
            type(nd_array_t) :: kdiff
            type(nd_array_t) :: edgesOnCell_sign
            type(nd_array_t) :: edgesOnVertex_sign
            type(nd_array_t) :: rw_save
            type(nd_array_t) :: ru_save
            type(nd_array_t) :: theta_m_save
            type(nd_array_t) :: exner
            type(nd_array_t) :: rr_save
            type(nd_array_t) :: scalars
            type(nd_array_t) :: tend_u_euler
            type(nd_array_t) :: tend_w_euler
            type(nd_array_t) :: tend_theta_euler
            type(nd_array_t) :: deriv_two
            type(nd_array_t) :: cellsOnEdge
            type(nd_array_t) :: verticesOnEdge
            type(nd_array_t) :: edgesOnCell
            type(nd_array_t) :: edgesOnEdge
            type(nd_array_t) :: cellsOnCell
            type(nd_array_t) :: edgesOnVertex
            type(nd_array_t) :: nEdgesOnCell
            type(nd_array_t) :: nEdgesOnEdge
            type(nd_array_t) :: latCell
            type(nd_array_t) :: latEdge
            type(nd_array_t) :: angleEdge
            type(nd_array_t) :: u_init, v_init

            type(nd_array_t) :: advCellsForEdge
            type(nd_array_t) :: nAdvCellsForEdge
            type(nd_array_t) :: adv_coefs
            type(nd_array_t) :: adv_coefs_3rd

            type(nd_array_t) :: rdzu
            type(nd_array_t) :: rdzw
            type(nd_array_t) :: fzm
            type(nd_array_t) :: fzp
            type(nd_array_t) :: qv_init
            type(nd_array_t) :: t_init 

            real(c_double) :: cf1, cf2, cf3

            real(c_double) :: r_earth
            type(nd_array_t) :: ur_cell
            type(nd_array_t) :: vr_cell

            type(nd_array_t) :: defc_a
            type(nd_array_t) :: defc_b

            type(nd_array_t) :: tend_w_pgf
            type(nd_array_t) :: tend_w_buoy

            real(c_double) :: coef_3rd_order, c_s
            logical(c_bool) :: config_mix_full
            character(c_char), dimension(*) :: config_horiz_mixing
            real(c_double) :: config_del4u_div_factor
            real(c_double) :: config_h_theta_eddy_visc4
            real(c_double) :: config_h_mom_eddy_visc4
            real(c_double) :: config_visc4_2dsmag
            real(c_double) :: config_len_disp
            real(c_double) :: config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_theta_eddy_visc2, config_v_theta_eddy_visc2

            integer(c_int), intent(in) :: rk_step
            real(c_double), intent(in) :: dt

            real(c_double) :: config_iamas_cam_coef

            logical(c_bool), intent(in) :: config_rayleigh_damp_u, config_include_kinetic_visc
            real(c_double), intent(in) :: config_rayleigh_damp_u_timescale_days
            integer(c_int), intent(in) :: config_number_rayleigh_damp_u_levels

            type(nd_array_t) :: tend_rtheta_adv
            type(nd_array_t) :: rthdynten
            type(nd_array_t) :: qtot
            type(nd_array_t) :: tend_rtheta_physics
            type(nd_array_t) :: tend_rho_physics
            type(nd_array_t) :: tend_ru_physics
            type(nd_array_t) :: delsq_theta
            type(nd_array_t) :: delsq_w
            type(nd_array_t) :: delsq_divergence
            type(nd_array_t) :: delsq_u
            type(nd_array_t) :: delsq_vorticity
            type(nd_array_t) :: dpdz

            integer(c_int), intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
            integer(c_int), intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
         end subroutine
         subroutine atm_advance_acoustic_step_kokkos(maxEdges,nVertLevels,nCells, nEdges, nCellsSolve, cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
            cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
            rho_zz, theta_m, ru_p, rw_p, rtheta_pp, rtheta_pp_old, zz, exner, cqu, ruAvg, wwAvg, &
            rho_pp, cofwt, coftz, zxu, a_tri, alpha_tri, gamma_tri, dss, tend_ru, tend_rho, tend_rt, &
            tend_rw, zgrid, cofwr, cofwz, w, ru, ru_save, rw, rw_save, fzm, fzp, rdzw, dcEdge, invDcEdge, &
            invAreaCell, cofrz, dvEdge, nEdgesOnCell, cellsOnEdge, edgesOnCell, edgesOnCell_sign, &
            dts, small_step, epssm, cf1, cf2, cf3, &
            specZoneMaskEdge, specZoneMaskCell &
            ) bind(C,name="atm_advance_acoustic_step_kokkos")
            use, intrinsic :: iso_c_binding
            use :: flcl_ndarray_mod
            integer(c_int), intent(in) :: maxEdges,nVertLevels,nCells, nEdges, nCellsSolve
            integer(c_int), intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
            integer(c_int), intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd

            type(nd_array_t) :: rho_zz
            type(nd_array_t) :: theta_m
            type(nd_array_t) :: ru_p
            type(nd_array_t) :: rw_p
            type(nd_array_t) :: rtheta_pp

            type(nd_array_t) :: rtheta_pp_old
            type(nd_array_t) :: zz
            type(nd_array_t) :: exner
            type(nd_array_t) :: cqu
            type(nd_array_t) :: ruAvg
            type(nd_array_t) :: wwAvg
            type(nd_array_t) :: rho_pp
            type(nd_array_t) :: cofwt
            type(nd_array_t) :: coftz
            type(nd_array_t) :: zxu

            type(nd_array_t) :: a_tri
            type(nd_array_t) :: alpha_tri
            type(nd_array_t) :: gamma_tri
            type(nd_array_t) :: dss
            type(nd_array_t) :: epssm ! jwfeng
            type(nd_array_t) :: tend_ru
            type(nd_array_t) :: tend_rho
            type(nd_array_t) :: tend_rt
            type(nd_array_t) :: tend_rw
            type(nd_array_t) :: zgrid
            type(nd_array_t) :: cofwr
            type(nd_array_t) :: cofwz

            type(nd_array_t) :: w
            type(nd_array_t) :: ru
            type(nd_array_t) :: ru_save
            type(nd_array_t) :: rw
            type(nd_array_t) :: rw_save

            type(nd_array_t) :: fzm
            type(nd_array_t) :: fzp
            type(nd_array_t) :: rdzw
            type(nd_array_t) :: dcEdge
            type(nd_array_t) :: invDcEdge
            type(nd_array_t) :: invAreaCell
            type(nd_array_t) :: cofrz
            type(nd_array_t) :: dvEdge

            type(nd_array_t) :: nEdgesOnCell
            type(nd_array_t) :: cellsOnEdge
            type(nd_array_t) :: edgesOnCell
            type(nd_array_t) :: edgesOnCell_sign

            type(nd_array_t) :: specZoneMaskCell
            type(nd_array_t) :: specZoneMaskEdge
            

            integer, intent(in) :: small_step
            real(c_double), intent(in) :: dts, cf1, cf2, cf3
         end subroutine
    end interface

   contains

   subroutine iamas_precomm_stage(stage, start_flag) bind(C, name="iamas_precomm_stage")
      use, intrinsic :: iso_c_binding, only: c_int
      integer(c_int), value :: stage, start_flag
      character(len=32) :: label
      block
         logical, save :: reported = .false.
         character(len=32) :: mode_text
         integer :: status
         if (.not. reported)then
            mode_text = '0'
            call get_environment_variable('IAMAS_PRECOMM_MODE', mode_text, status=status)
            if(status == 1)mode_text = '0'
            call iamas_log_write('PRECOMM experiment: mode='//trim(mode_text)//' vertical_padding=none')
            reported = .true.
         endif
      end block
      select case(stage)
      case(0)
         label = 'pc_init'
      case(1)
         label = 'pc_ghost'
      case(2)
         label = 'pc_vert_flux'
      case(3)
         label = 'pc_horiz_flux'
      case(4)
         label = 'pc_vert_upwind'
      case(5)
         label = 'pc_horiz_lbc'
      case(6)
         label = 'pc_horiz_div'
      case(7)
         label = 'pc_limiter'
      case(8)
         label = 'pc_div_limiter'
      case default
         error stop 'Invalid precomm stage'
      end select
      if(start_flag /= 0)then
         call iamas_timer_start(trim(label))
      else
         call iamas_timer_stop(trim(label))
      endif
   end subroutine iamas_precomm_stage

   subroutine iamas_afcomm_stage(stage, start_flag) bind(C, name="iamas_afcomm_stage")
      use, intrinsic :: iso_c_binding, only: c_int
      integer(c_int), value :: stage, start_flag
      character(len=32), parameter :: labels(4) = [character(len=32) :: &
         'af_horizontal_limit', 'af_vertical_limit', 'af_cell_update', 'af_writeback']
      if (start_flag /= 0) then
         call iamas_timer_start(trim(labels(stage)))
      else
         call iamas_timer_stop(trim(labels(stage)))
      endif
   end subroutine iamas_afcomm_stage


! xinqu added
   subroutine atm_advance_acoustic_step_kokkos_f(maxEdges,nVertLevels,nCells, nEdges, nCellsSolve, cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
      cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
      rho_zz, theta_m, ru_p, rw_p, rtheta_pp, rtheta_pp_old, zz, exner, cqu, ruAvg, wwAvg, &
      rho_pp, cofwt, coftz, zxu, a_tri, alpha_tri, gamma_tri, dss, tend_ru, tend_rho, tend_rt, &
      tend_rw, zgrid, cofwr, cofwz, w, ru, ru_save, rw, rw_save, fzm, fzp, rdzw, dcEdge, invDcEdge, &
      invAreaCell, cofrz, dvEdge, nEdgesOnCell, cellsOnEdge, edgesOnCell, edgesOnCell_sign, &
      dts, small_step, epssm, cf1, cf2, cf3, &
      specZoneMaskEdge, specZoneMaskCell &
      )
      use, intrinsic :: iso_c_binding
      use :: flcl_ndarray_mod
      integer(c_int), intent(in) :: maxEdges,nVertLevels,nCells, nEdges, nCellsSolve
      integer(c_int), intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer(c_int), intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd

      real(c_double), dimension(nVertLevels,nCells+1) :: rho_zz
      real(c_double), dimension(nVertLevels,nCells+1) :: theta_m
      real(c_double), dimension(nVertLevels,nEdges+1) :: ru_p
      real(c_double), dimension(nVertLevels+1,nCells+1) :: rw_p
      real(c_double), dimension(nVertLevels,nCells+1) :: rtheta_pp

      real(c_double), dimension(nVertLevels,nCells+1) :: rtheta_pp_old
      real(c_double), dimension(nVertLevels,nCells+1) :: zz
      real(c_double), dimension(nVertLevels,nCells+1) :: exner
      real(c_double), dimension(nVertLevels,nEdges+1) :: cqu
      real(c_double), dimension(nVertLevels,nEdges+1) :: ruAvg
      real(c_double), dimension(nVertLevels+1,nCells+1) :: wwAvg
      real(c_double), dimension(nVertLevels,nCells+1) :: rho_pp
      real(c_double), dimension(nVertLevels,nCells+1) :: cofwt
      real(c_double), dimension(nVertLevels+1,nCells+1) :: coftz
      real(c_double), dimension(nVertLevels,nEdges+1) :: zxu

      real(c_double), dimension(nVertLevels,nCells+1) :: a_tri
      real(c_double), dimension(nVertLevels,nCells+1) :: alpha_tri
      real(c_double), dimension(nVertLevels,nCells+1) :: gamma_tri
      real(c_double), dimension(nVertLevels,nCells+1) :: dss
      real(c_double), dimension(nVertLevels,nCells+1) :: epssm ! jwfeng
      real(c_double), dimension(nVertLevels,nEdges+1) :: tend_ru
      real(c_double), dimension(nVertLevels,nCells+1) :: tend_rho
      real(c_double), dimension(nVertLevels,nCells+1) :: tend_rt
      real(c_double), dimension(nVertLevels+1,nCells+1) :: tend_rw
      real(c_double), dimension(nVertLevels+1,nCells+1) :: zgrid
      real(c_double), dimension(nVertLevels,nCells+1) :: cofwr
      real(c_double), dimension(nVertLevels,nCells+1) :: cofwz

      real(c_double), dimension(nVertLevels+1,nCells+1) :: w
      real(c_double), dimension(nVertLevels,nEdges+1) :: ru
      real(c_double), dimension(nVertLevels,nEdges+1) :: ru_save
      real(c_double), dimension(nVertLevels+1,nCells+1) :: rw
      real(c_double), dimension(nVertLevels+1,nCells+1) :: rw_save

      real(c_double), dimension(nVertLevels) :: fzm
      real(c_double), dimension(nVertLevels) :: fzp
      real(c_double), dimension(nVertLevels) :: rdzw
      real(c_double), dimension(nEdges+1) :: dcEdge
      real(c_double), dimension(nEdges+1) :: invDcEdge
      real(c_double), dimension(nCells+1) :: invAreaCell
      real(c_double), dimension(nVertLevels) :: cofrz
      real(c_double), dimension(nEdges+1) :: dvEdge

      integer, dimension(nCells+1) :: nEdgesOnCell
      integer, dimension(2,nEdges+1) :: cellsOnEdge
      integer, dimension(maxEdges,nCells+1) :: edgesOnCell
      real(c_double), dimension(maxEdges,nCells+1) :: edgesOnCell_sign

      real(c_double), dimension(nCells+1) :: specZoneMaskCell
      real(c_double), dimension(nEdges+1) :: specZoneMaskEdge
      

      integer, intent(in) :: small_step
      real(c_double), intent(in) :: dts, cf1, cf2, cf3
      call atm_advance_acoustic_step_kokkos(maxEdges,nVertLevels,nCells, nEdges, nCellsSolve, cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
         cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
         to_nd_array(rho_zz), to_nd_array(theta_m), to_nd_array(ru_p), to_nd_array(rw_p), to_nd_array(rtheta_pp), to_nd_array(rtheta_pp_old), &
         to_nd_array(zz), to_nd_array(exner), to_nd_array(cqu), to_nd_array(ruAvg), to_nd_array(wwAvg), &
         to_nd_array(rho_pp), to_nd_array(cofwt), to_nd_array(coftz), to_nd_array(zxu), to_nd_array(a_tri), to_nd_array(alpha_tri), to_nd_array(gamma_tri),&
         to_nd_array(dss), to_nd_array(tend_ru), to_nd_array(tend_rho), to_nd_array(tend_rt), &
         to_nd_array(tend_rw), to_nd_array(zgrid), to_nd_array(cofwr), to_nd_array(cofwz), to_nd_array(w), to_nd_array(ru), to_nd_array(ru_save), &
         to_nd_array(rw), to_nd_array(rw_save), to_nd_array(fzm), to_nd_array(fzp), to_nd_array(rdzw), to_nd_array(dcEdge), to_nd_array(invDcEdge), &
         to_nd_array(invAreaCell), to_nd_array(cofrz), to_nd_array(dvEdge), to_nd_array(nEdgesOnCell), to_nd_array(cellsOnEdge), to_nd_array(edgesOnCell), to_nd_array(edgesOnCell_sign), &
         dts, small_step, to_nd_array(epssm), cf1, cf2, cf3, &
         to_nd_array(specZoneMaskEdge), to_nd_array(specZoneMaskCell) )
   end subroutine

   subroutine  advance_scalars_kokkos_f(maxEdges,num_scalars_dummy,nCells,nVertLevels_dummy,dt, &
               cellStart,cellEnd,vertexStart,vertexEnd,edgeStart,edgeEnd, &
               cellSolveStart, cellSolveEnd,vertexSolveStart,vertexSolveEnd,edgeSolveStart,edgeSolveEnd, &
               coef_3rd_order,scalar_old,scalar_new,rho_zz_old,rho_zz_new,kdiff, &
               uhAvg,wwAvg,deriv_two,dvEdge, &
               cellsOnEdge, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, invAreaCell, &
               scalar_tend_save, fnm, fnp, rdnw, meshScalingDel2, meshScalingDel4, &
               bdyMaskCell, bdyMaskEdge, &
               nAdvCellsForEdge, advCellsForEdge, adv_coefs, adv_coefs_3rd, rho_edge, qv_init, zgrid, &
               nCellsSolve, nEdges, horiz_flux_arr, rk_step, config_time_integration_order, &
               advance_density, config_apply_lbcs, wdtn_scalar,scalar_tend_column,scalar_tend, rho_zz_int)
         use, intrinsic :: iso_c_binding
         use :: flcl_ndarray_mod
         integer(c_int), intent(in) :: num_scalars_dummy,maxEdges
         integer(c_int), intent(in) :: nCells, nEdges
         integer(c_int), intent(in) :: nVertLevels_dummy, nCellsSolve
         real(c_double), intent(in) :: dt
         integer(c_int), intent(in) :: cellStart,cellEnd,vertexStart,vertexEnd,edgeStart,edgeEnd
         integer(c_int), intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
         integer(c_int), intent(in) :: rk_step, config_time_integration_order
         logical, intent(in) :: advance_density
         logical, intent(in) :: config_apply_lbcs
         real(c_double), dimension(num_scalars_dummy,nVertLevels_dummy,nCells+1), intent(in) :: scalar_old
         real(c_double), dimension(num_scalars_dummy,nVertLevels_dummy,nCells+1), intent(in) :: scalar_new
         real(c_double), dimension(num_scalars_dummy,nVertLevels_dummy,nCells+1), intent(inout) :: scalar_tend_save
         real(c_double), dimension(15,2,nEdges+1), intent(in) :: deriv_two
         real(c_double), dimension(nVertLevels_dummy, nCells+1), intent(in) :: rho_zz_old,rho_zz_new
         real(c_double), dimension(nVertLevels_dummy, nEdges+1), intent(in) :: uhAvg, rho_edge, kdiff
         real(c_double), dimension(nVertLevels_dummy+1, nCells+1), intent(in) :: wwAvg, zgrid
         real(c_double), dimension(nEdges+1), intent(in) :: dvEdge
         real(c_double), dimension(nVertLevels_dummy), intent(in) :: qv_init
         integer(c_int), dimension(2,nEdges+1),intent(in) :: cellsOnEdge
         integer(c_int), dimension(15,nEdges+1),intent(in) :: advCellsForEdge
         integer(c_int), dimension(maxEdges,nCells+1),intent(in) :: edgesOnCell
         integer(c_int), dimension(nEdges+1), intent(in) :: nAdvCellsForEdge
         integer(c_int), dimension(nCells+1), intent(in) :: nEdgesOnCell
         real(c_double), dimension(15,nEdges+1), intent(in) :: adv_coefs, adv_coefs_3rd
         real(c_double), dimension(maxEdges,nCells+1), intent(in) :: edgesOnCell_sign
         real(c_double), dimension(nVertLevels_dummy), intent(in) :: fnm, fnp, rdnw
         real(c_double), dimension(nEdges+1), intent(in) :: meshScalingDel2, meshScalingDel4
         real(c_double), intent(in) :: coef_3rd_order
         real(c_double), dimension(num_scalars_dummy, nVertLevels_dummy, nEdges+1), intent(inout) :: horiz_flux_arr
         real(c_double), dimension(num_scalars_dummy, nVertLevels_dummy, nCells+1), intent(inout), optional :: scalar_tend
         real(c_double), dimension(num_scalars_dummy, nVertLevels_dummy+1, nCells+1), intent(inout) :: wdtn_scalar
         real(c_double), dimension(num_scalars_dummy, nVertLevels_dummy, nCells+1), intent(inout) :: scalar_tend_column
         real(c_double), dimension(nVertLevels_dummy,nCells+1), intent(inout), optional :: rho_zz_int
         real(c_double), dimension(nCells+1), intent(in) :: invAreaCell
         integer(c_int), dimension(nEdges+1), intent(in) :: bdyMaskEdge
         integer(c_int), dimension(nCells+1), intent(in) :: bdyMaskCell
         call advance_scalars_kokkos(maxEdges,num_scalars_dummy,nCells,nVertLevels_dummy,dt, &
               cellStart,cellEnd,vertexStart,vertexEnd,edgeStart,edgeEnd, &
               cellSolveStart, cellSolveEnd,vertexSolveStart,vertexSolveEnd,edgeSolveStart,edgeSolveEnd, &
               coef_3rd_order,to_nd_array(scalar_old),to_nd_array(scalar_new),to_nd_array(rho_zz_old),to_nd_array(rho_zz_new),to_nd_array(kdiff), &
               to_nd_array(uhAvg),to_nd_array(wwAvg),to_nd_array(deriv_two),to_nd_array(dvEdge), &
               to_nd_array(cellsOnEdge), to_nd_array(edgesOnCell), to_nd_array(nEdgesOnCell), to_nd_array(edgesOnCell_sign), to_nd_array(invAreaCell), &
               to_nd_array(scalar_tend_save), to_nd_array(fnm), to_nd_array(fnp), to_nd_array(rdnw), to_nd_array(meshScalingDel2), to_nd_array(meshScalingDel4), &
               to_nd_array(bdyMaskCell), to_nd_array(bdyMaskEdge), &
               to_nd_array(nAdvCellsForEdge), to_nd_array(advCellsForEdge), to_nd_array(adv_coefs), to_nd_array(adv_coefs_3rd), to_nd_array(rho_edge), to_nd_array(qv_init), to_nd_array(zgrid), &
               nCellsSolve, nEdges, to_nd_array(horiz_flux_arr), rk_step, config_time_integration_order, &
               advance_density, config_apply_lbcs, to_nd_array(wdtn_scalar),to_nd_array(scalar_tend_column),to_nd_array(scalar_tend), to_nd_array(rho_zz_int))
   end subroutine
   subroutine advance_scalars_mono_precomm_kokkos_f(maxEdges,nCells, nEdges, nVertLevels_dummy, dt,                           &
		cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd,                                                         &
		cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd,                           &
		coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old,                                  &
		rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell,                                    &
		edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge,                                          &
		advCellsForEdge, adv_coefs, adv_coefs_3rd,scale_arr, scalar_old, scalar_new, 			                                    &
      s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp,                                                            &
      scale_array_scalars, scalar_new_arr_scalars, scalar_old_arr_scalars, flux_array_scalars,wdtn_array_scalars,             &
		bdyMaskCell, bdyMaskEdge,                                                                                               &
		advance_density, config_apply_lbcs,rho_zz_int)
		use, intrinsic :: iso_c_binding
		use :: flcl_ndarray_mod
		logical(c_bool) :: adv_den_c, lbc_c
		integer(c_int), intent(in)                  														               :: nCells           ! for allocating stack variables
		integer(c_int), intent(in)                  														               :: nEdges           ! for allocating stack variables
		integer(c_int), intent(in)                  														               :: nVertLevels_dummy
		integer(c_int), intent(in)                  														               :: num_scalars_dummy
		real(c_double), intent(in)                  														               :: dt
		integer(c_int), intent(in)                  														               :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, maxEdges
		integer(c_int), intent(in)                  														               :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
		logical, intent(in)                         														               :: advance_density
		logical, intent(in)                         														               :: config_apply_lbcs
		real(c_double), dimension(nVertLevels_dummy,nCells+1),intent(inout), optional 						   :: rho_zz_int
		real(c_double), intent(in)                     														            :: coef_3rd_order
		integer(c_int), intent(in)                  														               :: nCellsSolve
		real(c_double), dimension(nVertLevels_dummy,nEdges+1), intent(in) 									      :: uhAvg
		real(c_double), dimension(nVertLevels_dummy,nCells+1), intent(in) 									      :: rho_zz_old, rho_zz_new
		real(c_double), dimension(nVertLevels_dummy+1,nCells+1), intent(in) 								         :: wwAvg
		real(c_double), dimension(nEdges+1), intent(in) 													            :: dvEdge
		real(c_double), dimension(nCells+1), intent(in) 													            :: invAreaCell
		integer(c_int), dimension(2,nEdges+1),intent(in) 													            :: cellsOnEdge
		integer(c_int), dimension(maxEdges,nCells+1),intent(in) 											            :: cellsOnCell
		integer(c_int), dimension(15,nEdges+1),intent(in) 													            :: advCellsForEdge
		integer(c_int), dimension(maxEdges,nCells+1),intent(in) 											            :: edgesOnCell
		integer(c_int), dimension(nEdges+1), intent(in) 													            :: nAdvCellsForEdge
		integer(c_int), dimension(nCells+1), intent(in) 													            :: nEdgesOnCell
		real(c_double), dimension(maxEdges,nCells+1), intent(in) 											         :: edgesOnCell_sign
		real(c_double), dimension(nVertLevels_dummy), intent(in) 											         :: fnm, fnp, rdnw
		real(c_double), dimension(num_scalars_dummy,nVertLevels_dummy,nCells+1), intent(inout) 			   :: scalar_tend
		real(c_double), dimension(15,nEdges+1), intent(in) 													         :: adv_coefs, adv_coefs_3rd
		real(c_double), dimension(num_scalars_dummy,nVertLevels_dummy,nCells+1), intent(inout) 				:: scalars_old, scalars_new
		real(c_double), dimension(nVertLevels_dummy,2,nCells+1), intent(inout), target 	                  :: scale_arr
      real(c_double), dimension(nVertLevels_dummy,nCells+1), intent(inout)                               :: scalar_old, scalar_new
      real(c_double), dimension(nVertLevels_dummy,nCells+1), intent(inout)                               :: s_max, s_min
      real(c_double), dimension(nVertLevels_dummy,nEdges+1), intent(inout)                               :: flux_arr, flux_upwind_tmp, flux_tmp
      real(c_double), dimension(nVertLevels_dummy,2,num_scalars_dummy,nCells+1), intent(inout) 	         :: scale_array_scalars
      real(c_double), dimension(nVertLevels_dummy,nCells+1,num_scalars_dummy), intent(inout) 				:: scalar_new_arr_scalars,scalar_old_arr_scalars
      real(c_double), dimension(nVertLevels_dummy,nEdges+1,num_scalars_dummy), intent(inout) 				:: flux_array_scalars
      real(c_double), dimension(nVertLevels_dummy+1,nCells+1,num_scalars_dummy), intent(inout) 				:: wdtn_array_scalars
      real(c_double), dimension(nVertLevels_dummy+1,nCells+1), intent(inout)                             :: wdtn_arr
		integer(c_int), dimension(nCells+1), intent(in) 													            :: bdyMaskCell
		integer(c_int), dimension(nEdges+1), intent(in) 													            :: bdyMaskEdge
		adv_den_c = merge(.true._c_bool, .false._c_bool, advance_density)
		lbc_c = merge(.true._c_bool, .false._c_bool, config_apply_lbcs)
		call advance_scalars_mono_precomm_kokkos(maxEdges, nCells, nEdges, nVertLevels_dummy, dt, 																													                  &
		cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, 																																			                           &
		cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, 																												                  &
		coef_3rd_order, nCellsSolve, num_scalars_dummy, to_nd_array(uhAvg), to_nd_array(wwAvg), to_nd_array(scalar_tend), to_nd_array(rho_zz_old), 																	      &
		to_nd_array(rho_zz_new), to_nd_array(scalars_old), to_nd_array(scalars_new), to_nd_array(invAreaCell), to_nd_array(dvEdge), to_nd_array(cellsOnEdge), to_nd_array(cellsOnCell), 							&
		to_nd_array(edgesOnCell), to_nd_array(edgesOnCell_sign), to_nd_array(nEdgesOnCell), to_nd_array(fnm), to_nd_array(fnp), to_nd_array(rdnw), to_nd_array(nAdvCellsForEdge), 									&
		to_nd_array(advCellsForEdge), to_nd_array(adv_coefs),to_nd_array(adv_coefs_3rd), to_nd_array(scale_arr), to_nd_array(scalar_old), to_nd_array(scalar_new), 			                                 &
      to_nd_array(s_max), to_nd_array(s_min), to_nd_array(wdtn_arr), to_nd_array(flux_arr), to_nd_array(flux_upwind_tmp), to_nd_array(flux_tmp),                                                         &	
      to_nd_array(scale_array_scalars),to_nd_array(scalar_new_arr_scalars),to_nd_array(scalar_old_arr_scalars),to_nd_array(flux_array_scalars),to_nd_array(wdtn_array_scalars),                         &																								               						
		to_nd_array(bdyMaskCell), to_nd_array(bdyMaskEdge), 																																						                              &
		adv_den_c, lbc_c, to_nd_array(rho_zz_int))

	end subroutine
	subroutine advance_scalars_mono_afcomm_kokkos_f(maxEdges, nCells, nEdges, nVertLevels_dummy, dt,                           &
		cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd,                                                         &
		cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd,                           &
		coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old,                                  &
		rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell,                                    &
		edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge,                                          &
		advCellsForEdge, adv_coefs, adv_coefs_3rd, scale_arr,scalar_old, scalar_new, 			                                    &
      s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp,                                                            &
      scale_array_scalars, scalar_new_arr_scalars, scalar_old_arr_scalars, flux_array_scalars,wdtn_array_scalars,             &
		bdyMaskCell, bdyMaskEdge,                                                                                               &
		advance_density, config_apply_lbcs, config_adv_mono_comm,rho_zz_int)
		use, intrinsic :: iso_c_binding
		use :: flcl_ndarray_mod
		logical(c_bool) :: adv_den_c, lbc_c,comm_c
		integer(c_int), intent(in)                  														               :: nCells           ! for allocating stack variables
		integer(c_int), intent(in)                  														               :: nEdges           ! for allocating stack variables
		integer(c_int), intent(in)                  														               :: nVertLevels_dummy
		integer(c_int), intent(in)                  														               :: num_scalars_dummy
		real(c_double), intent(in)                     														            :: dt
		integer(c_int), intent(in)                  														               :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, maxEdges
		integer(c_int), intent(in)                  														               :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
		logical, intent(in)                  																               :: advance_density
		logical, intent(in)                  																               :: config_apply_lbcs
		logical, intent(in)                  																               :: config_adv_mono_comm
		real(c_double), dimension(nVertLevels_dummy,nCells+1), intent(inout), optional 						   :: rho_zz_int
		real(c_double), intent(in)                     														            :: coef_3rd_order 
		integer(c_int), intent(in)                  														               :: nCellsSolve 
		real(c_double), dimension(nVertLevels_dummy,nEdges+1), intent(in) 									      :: uhAvg
		real(c_double), dimension(nVertLevels_dummy,nCells+1), intent(in) 									      :: rho_zz_old, rho_zz_new
		real(c_double), dimension(nVertLevels_dummy+1,nCells+1), intent(in) 								         :: wwAvg
		real(c_double), dimension(nEdges+1), intent(in) 													            :: dvEdge
		real(c_double), dimension(nCells+1), intent(in) 													            :: invAreaCell
		integer(c_int), dimension(2,nEdges+1),intent(in) 													            :: cellsOnEdge
		integer(c_int), dimension(maxEdges,nCells+1),intent(in) 											            :: cellsOnCell
		integer(c_int), dimension(15,nEdges+1),intent(in) 													            :: advCellsForEdge
		integer(c_int), dimension(maxEdges,nCells+1),intent(in) 											            :: edgesOnCell
		integer(c_int), dimension(nEdges+1), intent(in) 													            :: nAdvCellsForEdge
		integer(c_int), dimension(nCells+1), intent(in) 													            :: nEdgesOnCell
		real(c_double), dimension(maxEdges,nCells+1), intent(in) 											         :: edgesOnCell_sign
		real(c_double), dimension(nVertLevels_dummy), intent(in) 											         :: fnm, fnp, rdnw
		real(c_double), dimension(num_scalars_dummy,nVertLevels_dummy,nCells+1), intent(inout) 				:: scalar_tend
		real(c_double), dimension(15,nEdges+1), intent(in) 													         :: adv_coefs, adv_coefs_3rd
		real(c_double), dimension(num_scalars_dummy,nVertLevels_dummy,nCells+1), intent(inout) 				:: scalars_old, scalars_new
		real(c_double), dimension(nVertLevels_dummy,2,nCells+1), intent(inout), target 	                  :: scale_arr
      real(c_double), dimension(nVertLevels_dummy,nCells+1), intent(inout)                               :: scalar_old, scalar_new
      real(c_double), dimension(nVertLevels_dummy,nCells+1), intent(inout)                               :: s_max, s_min
      real(c_double), dimension(nVertLevels_dummy,nEdges+1), intent(inout)                               :: flux_arr, flux_upwind_tmp, flux_tmp
      real(c_double), dimension(nVertLevels_dummy,2,num_scalars_dummy,nCells+1), intent(inout) 	         :: scale_array_scalars
      real(c_double), dimension(nVertLevels_dummy,nCells+1,num_scalars_dummy), intent(inout) 				:: scalar_new_arr_scalars,scalar_old_arr_scalars
      real(c_double), dimension(nVertLevels_dummy,nEdges+1,num_scalars_dummy), intent(inout) 				:: flux_array_scalars
      real(c_double), dimension(nVertLevels_dummy+1,nCells+1,num_scalars_dummy), intent(inout) 				:: wdtn_array_scalars
      real(c_double), dimension(nVertLevels_dummy+1,nCells+1), intent(inout)                             :: wdtn_arr
		integer(c_int), dimension(nCells+1), intent(in)                                                    :: bdyMaskCell
		integer(c_int), dimension(nEdges+1), intent(in)                                                    :: bdyMaskEdge
		adv_den_c = merge(.true._c_bool, .false._c_bool, advance_density)
		lbc_c = merge(.true._c_bool, .false._c_bool, config_apply_lbcs)
		comm_c = merge(.true._c_bool, .false._c_bool,config_adv_mono_comm)
		call advance_scalars_mono_afcomm_kokkos(maxEdges, nCells, nEdges, nVertLevels_dummy, dt, 																						                        &
		cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, 																												                              &
		cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, 																					                     &
		coef_3rd_order, nCellsSolve, num_scalars_dummy, to_nd_array(uhAvg), to_nd_array(wwAvg), to_nd_array(scalar_tend), to_nd_array(rho_zz_old), 										         &
		to_nd_array(rho_zz_new), to_nd_array(scalars_old), to_nd_array(scalars_new), to_nd_array(invAreaCell), to_nd_array(dvEdge), to_nd_array(cellsOnEdge), to_nd_array(cellsOnCell),  &
		to_nd_array(edgesOnCell), to_nd_array(edgesOnCell_sign), to_nd_array(nEdgesOnCell), to_nd_array(fnm), to_nd_array(fnp), to_nd_array(rdnw), to_nd_array(nAdvCellsForEdge), 		   &
		to_nd_array(advCellsForEdge), to_nd_array(adv_coefs),to_nd_array(adv_coefs_3rd),to_nd_array(scale_arr),to_nd_array(scalar_old), to_nd_array(scalar_new), 			               &
      to_nd_array(s_max), to_nd_array(s_min), to_nd_array(wdtn_arr), to_nd_array(flux_arr), to_nd_array(flux_upwind_tmp), to_nd_array(flux_tmp),                                       &
      to_nd_array(scale_array_scalars),to_nd_array(scalar_new_arr_scalars),to_nd_array(scalar_old_arr_scalars),to_nd_array(flux_array_scalars),to_nd_array(wdtn_array_scalars),       &                       
		to_nd_array(bdyMaskCell), to_nd_array(bdyMaskEdge), 																															                                 &
		adv_den_c,lbc_c,comm_c, to_nd_array(rho_zz_int))
	 end subroutine
   subroutine atm_recover_large_step_variables_kokkos_f(nVertLevels, num_scalars, maxEdges,nCells, nEdges, nCellsSolve, nEdgesSolve, dt, ns, rk_step, &
      wwAvg, rw_save, w, rw, rw_p, rtheta_p, rtheta_pp, rtheta_p_save, rt_diabatic_tend, rho_p, &
      rho_p_save, rho_pp, rho_zz, rho_base, ruAvg, ru_save, ru_p, u, ru, exner, exner_base, &
      rtheta_base, pressure_p, zz, theta_m, pressure_b, scalars, fzm, fzp, &
      phi_p, phi_base, &
      zb, zb3, zb_cell, zb3_cell, edgesOnCell_sign, cellsOnEdge, edgesOnCell, nEdgesOnCell, &
      cf1, cf2, cf3, &
      bdyMaskCell, &  !  addition for regional_iAMAS
      cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
      cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)
      use, intrinsic :: iso_c_binding
      use :: flcl_ndarray_mod
      integer(c_int), intent(in) :: nVertLevels, num_scalars, maxEdges, nCells, nEdges, nCellsSolve, nEdgesSolve
      integer(c_int), intent(in) :: ns, rk_step
      real(c_double), intent(in) :: dt
      integer, dimension(nCells+1), intent(in) :: bdyMaskCell
      
      real(c_double), dimension(nVertLevels+1,nCells+1) :: wwAvg
      real(c_double), dimension(nVertLevels+1,nCells+1) :: rw_save
      real(c_double), dimension(nVertLevels+1,nCells+1) :: w
      real(c_double), dimension(nVertLevels+1,nCells+1) :: rw
      real(c_double), dimension(nVertLevels+1,nCells+1) :: rw_p
      real(c_double), dimension(nVertLevels,nCells+1) :: rtheta_p
      real(c_double), dimension(nVertLevels,nCells+1) :: rtheta_pp
      real(c_double), dimension(nVertLevels,nCells+1) :: rtheta_p_save
      real(c_double), dimension(nVertLevels,nCells+1) :: rt_diabatic_tend
      real(c_double), dimension(nVertLevels,nCells+1) :: rho_p
      real(c_double), dimension(nVertLevels,nCells+1) :: rho_p_save
      real(c_double), dimension(nVertLevels,nCells+1) :: rho_pp
      real(c_double), dimension(nVertLevels,nCells+1) :: rho_zz
      real(c_double), dimension(nVertLevels,nCells+1) :: rho_base
      real(c_double), dimension(nVertLevels,nEdges+1) :: ruAvg
      real(c_double), dimension(nVertLevels,nEdges+1) :: ru_save
      real(c_double), dimension(nVertLevels,nEdges+1) :: ru_p
      real(c_double), dimension(nVertLevels,nEdges+1) :: u
      real(c_double), dimension(nVertLevels,nEdges+1) :: ru
      real(c_double), dimension(nVertLevels,nCells+1) :: exner
      real(c_double), dimension(nVertLevels,nCells+1) :: exner_base
      real(c_double), dimension(nVertLevels,nCells+1) :: rtheta_base
      real(c_double), dimension(nVertLevels,nCells+1) :: pressure_p
      real(c_double), dimension(nVertLevels,nCells+1) :: zz
      real(c_double), dimension(nVertLevels,nCells+1) :: theta_m
      real(c_double), dimension(nVertLevels,nCells+1) :: pressure_b
      real(c_double), dimension(nVertLevels,nCells+1) :: phi_p
      real(c_double), dimension(nVertLevels,nCells+1) :: phi_base
      real(c_double), dimension(num_scalars,nVertLevels,nCells+1) :: scalars
      real(c_double), dimension(nVertLevels) :: fzm
      real(c_double), dimension(nVertLevels) :: fzp
      real(c_double), dimension(nVertLevels+1,2,nEdges+1) :: zb
      real(c_double), dimension(nVertLevels+1,2,nEdges+1) :: zb3
      real(c_double), dimension(nVertLevels+1,maxEdges,nCells+1) :: zb_cell
      real(c_double), dimension(nVertLevels+1,maxEdges,nCells+1) :: zb3_cell
      real(c_double), dimension(maxEdges,nCells+1) :: edgesOnCell_sign
      integer(c_int), dimension(2,nEdges+1) :: cellsOnEdge
      integer(c_int), dimension(maxEdges,nCells+1) :: edgesOnCell
      integer(c_int), dimension(nCells+1) :: nEdgesOnCell

      real(c_double) :: cf1, cf2, cf3

      integer(c_int), intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer(c_int), intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      call atm_recover_large_step_variables_kokkos(nVertLevels, num_scalars,maxEdges, nCells, nEdges, nCellsSolve, nEdgesSolve, dt, ns, rk_step, &
         to_nd_array(wwAvg), to_nd_array(rw_save), to_nd_array(w), to_nd_array(rw), to_nd_array(rw_p), to_nd_array(rtheta_p), to_nd_array(rtheta_pp), to_nd_array(rtheta_p_save), to_nd_array(rt_diabatic_tend), to_nd_array(rho_p), &
         to_nd_array(rho_p_save), to_nd_array(rho_pp), to_nd_array(rho_zz), to_nd_array(rho_base), to_nd_array(ruAvg), to_nd_array(ru_save), to_nd_array(ru_p), to_nd_array(u), to_nd_array(ru), to_nd_array(exner), to_nd_array(exner_base), &
         to_nd_array(rtheta_base), to_nd_array(pressure_p), to_nd_array(zz), to_nd_array(theta_m), to_nd_array(pressure_b), to_nd_array(scalars), to_nd_array(fzm), to_nd_array(fzp), &
         to_nd_array(phi_p), to_nd_array(phi_base), &
         to_nd_array(zb), to_nd_array(zb3), to_nd_array(zb_cell), to_nd_array(zb3_cell), to_nd_array(edgesOnCell_sign), to_nd_array(cellsOnEdge), to_nd_array(edgesOnCell), to_nd_array(nEdgesOnCell), &
         cf1, cf2, cf3, &
         to_nd_array(bdyMaskCell), &  !  addition for regional_iAMAS
         cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
         cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)
   end subroutine
   subroutine atm_compute_solve_diagnostics_kokkos_f(nVertLevels, maxEdges2, maxEdges, nCells, nEdges, nVertices, &
      vertexDegree, dt, config_apvm_upwinding, &
      fVertex, fEdge, invAreaTriangle, invAreaCell, dvEdge, dcEdge, invDvEdge, invDcEdge, &
      weightsOnEdge, kiteAreasOnVertex, h_edge, h, u, v, vorticity, ke, pv_edge, pv_vertex, pv_cell, &
      gradPVn, gradPVt, divergence, cellsOnEdge, cellsOnVertex, verticesOnEdge, edgesOnCell, edgesOnEdge, &
      edgesOnVertex, kiteForCell, verticesOnCell, edgesOnVertex_sign, edgesOnCell_sign, nEdgesOnCell, nEdgesOnEdge, &
      cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, ke_edge, ke_vertex, &
      rk_step)
      use, intrinsic :: iso_c_binding
      use :: flcl_ndarray_mod
      integer(c_int), intent(in) :: nVertLevels, maxEdges2, maxEdges, nCells, nEdges, nVertices, vertexDegree
      real(c_double), intent(in) :: dt, config_apvm_upwinding
      real(c_double), dimension(nVertices+1) :: fVertex
      real(c_double), dimension(nEdges+1) :: fEdge
      real(c_double), dimension(nVertices+1) :: invAreaTriangle
      real(c_double), dimension(nCells+1) :: invAreaCell
      real(c_double), dimension(nEdges+1) :: dvEdge
      real(c_double), dimension(nEdges+1) :: dcEdge
      real(c_double), dimension(nEdges+1) :: invDvEdge
      real(c_double), dimension(nEdges+1) :: invDcEdge
      real(c_double), dimension(maxEdges2,nEdges+1) :: weightsOnEdge
      real(c_double), dimension(3,nVertices+1) :: kiteAreasOnVertex
      real(c_double), dimension(nVertLevels,nEdges+1) :: h_edge
      real(c_double), dimension(nVertLevels,nCells+1) :: h
      real(c_double), dimension(nVertLevels,nEdges+1) :: u
      real(c_double), dimension(nVertLevels,nEdges+1) :: v
      real(c_double), dimension(nVertLevels,nVertices+1) :: vorticity
      real(c_double), dimension(nVertLevels,nCells+1) :: ke
      real(c_double), dimension(nVertLevels,nEdges+1) :: pv_edge
      real(c_double), dimension(nVertLevels,nVertices+1) :: pv_vertex
      real(c_double), dimension(nVertLevels,nCells+1) :: pv_cell
      real(c_double), dimension(nVertLevels,nEdges+1) :: gradPVn
      real(c_double), dimension(nVertLevels,nEdges+1) :: gradPVt
      real(c_double), dimension(nVertLevels,nCells+1) :: divergence
      integer(c_int), dimension(2,nEdges+1) :: cellsOnEdge
      integer(c_int), dimension(3,nVertices+1) :: cellsOnVertex
      integer(c_int), dimension(2,nEdges+1) :: verticesOnEdge
      integer(c_int), dimension(maxEdges,nCells+1) :: edgesOnCell
      integer(c_int), dimension(maxEdges2,nEdges+1) :: edgesOnEdge
      integer(c_int), dimension(3,nVertices+1) :: edgesOnVertex
      integer(c_int), dimension(maxEdges,nCells+1) :: kiteForCell
      integer(c_int), dimension(maxEdges,nCells+1) :: verticesOnCell
      real(c_double), dimension(3,nVertices+1) :: edgesOnVertex_sign
      real(c_double), dimension(maxEdges,nCells+1) :: edgesOnCell_sign
      integer(c_int), dimension(nCells+1) :: nEdgesOnCell
      integer(c_int), dimension(nEdges+1) :: nEdgesOnEdge

      integer(c_int), intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd

      integer(c_int), intent(in), optional :: rk_step
      real(c_double), dimension(nVertLevels,nEdges+1) :: ke_edge
      real(c_double), dimension(nVertLevels,nVertices+1) :: ke_vertex
      call atm_compute_solve_diagnostics_kokkos(nVertLevels, maxEdges2, maxEdges, nCells, nEdges, nVertices, &
         vertexDegree, dt, config_apvm_upwinding, &
         to_nd_array(fVertex), to_nd_array(fEdge), to_nd_array(invAreaTriangle), to_nd_array(invAreaCell), to_nd_array(dvEdge), to_nd_array(dcEdge), to_nd_array(invDvEdge), to_nd_array(invDcEdge), &
         to_nd_array(weightsOnEdge), to_nd_array(kiteAreasOnVertex), to_nd_array(h_edge), to_nd_array(h), to_nd_array(u), to_nd_array(v), to_nd_array(vorticity), to_nd_array(ke), to_nd_array(pv_edge), to_nd_array(pv_vertex), to_nd_array(pv_cell), &
         to_nd_array(gradPVn), to_nd_array(gradPVt), to_nd_array(divergence), to_nd_array(cellsOnEdge), to_nd_array(cellsOnVertex), to_nd_array(verticesOnEdge), to_nd_array(edgesOnCell), to_nd_array(edgesOnEdge), &
         to_nd_array(edgesOnVertex), to_nd_array(kiteForCell), to_nd_array(verticesOnCell), to_nd_array(edgesOnVertex_sign), to_nd_array(edgesOnCell_sign), to_nd_array(nEdgesOnCell), to_nd_array(nEdgesOnEdge), &
         cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, to_nd_array(ke_edge), to_nd_array(ke_vertex), &
         rk_step)
   end subroutine
   subroutine atm_compute_dyn_tend_kokkos_f(nCells, nEdges, nVertices, nVertLevels, &
      nCellsSolve, nEdgesSolve, vertexDegree, maxEdges, maxEdges2, num_scalars, moist_start, moist_end, &
      fEdge, dvEdge, dcEdge, invDcEdge, invDvEdge, invAreaCell, invAreaTriangle, meshScalingDel2, meshScalingDel4, &
      weightsOnEdge, zgrid, rho_edge, rho_zz, ru, u, v, tend_u, &
      divergence, vorticity, ke, pv_edge, theta_m, rw, tend_rho, &
      rt_diabatic_tend, tend_theta, tend_w, w, cqw, rb, rr, pp, pressure_b, phi_p, phi_base, zz, zxu, cqu, & 
      h_divergence, kdiff, edgesOnCell_sign, edgesOnVertex_sign, rw_save, ru_save, &
      theta_m_save, exner, rr_save, scalars, tend_u_euler, tend_w_euler, tend_theta_euler, deriv_two, &
      cellsOnEdge, verticesOnEdge, edgesOnCell, edgesOnEdge, cellsOnCell, edgesOnVertex, nEdgesOnCell, nEdgesOnEdge, &
      latCell, latEdge, angleEdge, u_init, v_init, advCellsForEdge, nAdvCellsForEdge, adv_coefs, adv_coefs_3rd, &
      rdzu, rdzw, fzm, fzp, qv_init, t_init, cf1, cf2, cf3, r_earth, ur_cell, vr_cell, defc_a, defc_b, &
      tend_w_pgf, tend_w_buoy, coef_3rd_order, c_s, config_mix_full, config_horiz_mixing, config_del4u_div_factor, &
      config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_theta_eddy_visc2, config_v_theta_eddy_visc2, &
      config_h_theta_eddy_visc4, config_h_mom_eddy_visc4, config_visc4_2dsmag, config_len_disp, rk_step, dt, &
      config_iamas_cam_coef, config_include_kinetic_visc,  &
      config_rayleigh_damp_u, config_rayleigh_damp_u_timescale_days, config_number_rayleigh_damp_u_levels, &
      tend_rtheta_adv, rthdynten, qtot, tend_rtheta_physics, tend_rho_physics, tend_ru_physics,&
      delsq_theta, delsq_w, delsq_divergence,delsq_u,delsq_vorticity,dpdz, &
      cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
      cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)
      use, intrinsic :: iso_c_binding
      use :: flcl_ndarray_mod
      integer(c_int), intent(in) :: nCells, nEdges, nVertices, nVertLevels, nCellsSolve, nEdgesSolve, vertexDegree, &
            maxEdges, maxEdges2, num_scalars, moist_start, moist_end

      real(c_double), dimension(nEdges+1) :: fEdge
      real(c_double), dimension(nEdges+1) :: dvEdge
      real(c_double), dimension(nEdges+1) :: dcEdge
      real(c_double), dimension(nEdges+1) :: invDcEdge
      real(c_double), dimension(nEdges+1) :: invDvEdge
      real(c_double), dimension(nCells+1) :: invAreaCell
      real(c_double), dimension(nVertices+1) :: invAreaTriangle
      real(c_double), dimension(nEdges+1) :: meshScalingDel2
      real(c_double), dimension(nEdges+1) :: meshScalingDel4
      real(c_double), dimension(maxEdges2,nEdges+1) :: weightsOnEdge
      real(c_double), dimension(nVertLevels+1,nCells+1) :: zgrid
      real(c_double), dimension(nVertLevels,nEdges+1) :: rho_edge
      real(c_double), dimension(nVertLevels,nCells+1) :: rho_zz
      real(c_double), dimension(nVertLevels,nEdges+1) :: ru
      real(c_double), dimension(nVertLevels,nEdges+1) :: u
      real(c_double), dimension(nVertLevels,nEdges+1) :: v
      real(c_double), dimension(nVertLevels,nEdges+1) :: tend_u
      real(c_double), dimension(nVertLevels,nCells+1) :: divergence
      real(c_double), dimension(nVertLevels,nVertices+1) :: vorticity
      real(c_double), dimension(nVertLevels,nCells+1) :: ke
      real(c_double), dimension(nVertLevels,nEdges+1) :: pv_edge
      real(c_double), dimension(nVertLevels,nCells+1) :: theta_m
      real(c_double), dimension(nVertLevels+1,nCells+1) :: rw
      real(c_double), dimension(nVertLevels,nCells+1) :: tend_rho
      real(c_double), dimension(nVertLevels,nCells+1) :: rt_diabatic_tend
      real(c_double), dimension(nVertLevels,nCells+1) :: tend_theta
      real(c_double), dimension(nVertLevels+1,nCells+1) :: tend_w
      real(c_double), dimension(nVertLevels+1,nCells+1) :: w
      real(c_double), dimension(nVertLevels,nCells+1) :: cqw
      real(c_double), dimension(nVertLevels,nCells+1) :: rb
      real(c_double), dimension(nVertLevels,nCells+1) :: rr
      real(c_double), dimension(nVertLevels,nCells+1) :: pp
      real(c_double), dimension(nVertLevels,nCells+1) :: pressure_b
      real(c_double), dimension(nVertLevels,nCells+1) :: phi_p
      real(c_double), dimension(nVertLevels,nCells+1) :: phi_base
      real(c_double), dimension(nVertLevels,nCells+1) :: zz
      real(c_double), dimension(nVertLevels,nEdges+1) :: zxu
      real(c_double), dimension(nVertLevels,nEdges+1) :: cqu
      real(c_double), dimension(nVertLevels,nCells+1) :: h_divergence
      real(c_double), dimension(nVertLevels,nCells+1) :: kdiff
      real(c_double), dimension(maxEdges,nCells+1) :: edgesOnCell_sign
      real(c_double), dimension(vertexDegree,nVertices+1) :: edgesOnVertex_sign
      real(c_double), dimension(nVertLevels+1,nCells+1) :: rw_save
      real(c_double), dimension(nVertLevels,nEdges+1) :: ru_save

      real(c_double), dimension(nVertLevels,nCells+1) :: theta_m_save
      real(c_double), dimension(nVertLevels,nCells+1) :: exner
      real(c_double), dimension(nVertLevels,nCells+1) :: rr_save
      real(c_double), dimension(num_scalars,nVertLevels,nCells+1) :: scalars
      real(c_double), dimension(nVertLevels,nEdges+1) :: tend_u_euler
      real(c_double), dimension(nVertLevels+1,nCells+1) :: tend_w_euler
      real(c_double), dimension(nVertLevels,nCells+1) :: tend_theta_euler
      real(c_double), dimension(15,2,nEdges+1) :: deriv_two
      integer(c_int), dimension(2,nEdges+1) :: cellsOnEdge
      integer(c_int), dimension(2,nEdges+1) :: verticesOnEdge
      integer(c_int), dimension(maxEdges,nCells+1) :: edgesOnCell
      integer(c_int), dimension(maxEdges2,nEdges+1) :: edgesOnEdge
      integer(c_int), dimension(maxEdges,nCells+1) :: cellsOnCell
      integer(c_int), dimension(vertexDegree,nVertices+1) :: edgesOnVertex
      integer(c_int), dimension(nCells+1) :: nEdgesOnCell
      integer(c_int), dimension(nEdges+1) :: nEdgesOnEdge
      real(c_double), dimension(nCells+1) :: latCell
      real(c_double), dimension(nEdges+1) :: latEdge
      real(c_double), dimension(nEdges+1) :: angleEdge
      real(c_double), dimension(nVertLevels) :: u_init, v_init

      integer(c_int), dimension(15,nEdges+1) :: advCellsForEdge
      integer(c_int), dimension(nEdges+1) :: nAdvCellsForEdge
      real(c_double), dimension(15,nEdges+1) :: adv_coefs
      real(c_double), dimension(15,nEdges+1) :: adv_coefs_3rd

      real(c_double), dimension(nVertLevels) :: rdzu
      real(c_double), dimension(nVertLevels) :: rdzw
      real(c_double), dimension(nVertLevels) :: fzm
      real(c_double), dimension(nVertLevels) :: fzp
      real(c_double), dimension(nVertLevels) :: qv_init
      real(c_double), dimension(nVertLevels,nCells+1) :: t_init 

      real(c_double) :: cf1, cf2, cf3

      real(c_double) :: r_earth
      real(c_double), dimension(nVertLevels,nCells+1) :: ur_cell
      real(c_double), dimension(nVertLevels,nCells+1) :: vr_cell

      real(c_double), dimension(maxEdges,nCells+1) :: defc_a
      real(c_double), dimension(maxEdges,nCells+1) :: defc_b

      real(c_double), dimension(nVertLevels+1,nCells+1) :: tend_w_pgf
      real(c_double), dimension(nVertLevels+1,nCells+1) :: tend_w_buoy

      real(c_double) :: coef_3rd_order, c_s
      logical(c_bool) :: config_mix_full_c, config_rayleigh_damp_u_c, config_include_kinetic_visc_c
      logical :: config_mix_full
      character(c_char), dimension(*) :: config_horiz_mixing
      real(c_double) :: config_del4u_div_factor
      real(c_double) :: config_h_theta_eddy_visc4
      real(c_double) :: config_h_mom_eddy_visc4
      real(c_double) :: config_visc4_2dsmag
      real(c_double) :: config_len_disp
      real(c_double) :: config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_theta_eddy_visc2, config_v_theta_eddy_visc2

      integer(c_int), intent(in) :: rk_step
      real(c_double), intent(in) :: dt

      real(c_double) :: config_iamas_cam_coef

      logical, intent(in) :: config_rayleigh_damp_u, config_include_kinetic_visc
      real(c_double), intent(in) :: config_rayleigh_damp_u_timescale_days
      integer(c_int), intent(in) :: config_number_rayleigh_damp_u_levels

      real(c_double), dimension(nVertLevels,nCells+1) :: tend_rtheta_adv
      real(c_double), dimension(nVertLevels,nCells+1) :: rthdynten
      real(c_double), dimension(nVertLevels,nCells+1) :: qtot
      real(c_double), dimension(nVertLevels,nCells+1) :: tend_rtheta_physics
      real(c_double), dimension(nVertLevels,nCells+1) :: tend_rho_physics
      real(c_double), dimension(nVertLevels,nEdges+1) :: tend_ru_physics
      real(c_double), dimension(nVertLevels,nCells+1) :: delsq_theta
      real(c_double), dimension(nVertLevels,nCells+1) :: delsq_w
      real(c_double), dimension(nVertLevels,nCells+1) :: delsq_divergence
      real(c_double), dimension(nVertLevels,nEdges+1) :: delsq_u
      real(c_double), dimension(nVertLevels,nVertices+1) :: delsq_vorticity
      real(c_double), dimension(nVertLevels,nCells+1) :: dpdz

      integer(c_int), intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer(c_int), intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      config_mix_full_c = merge(.true._c_bool, .false._c_bool, config_mix_full)
      config_rayleigh_damp_u_c = merge(.true._c_bool, .false._c_bool, config_rayleigh_damp_u)
      config_include_kinetic_visc_c = merge(.true._c_bool, .false._c_bool, config_include_kinetic_visc)
      call atm_compute_dyn_tend_kokkos(nCells, nEdges, nVertices, nVertLevels, nCellsSolve, nEdgesSolve, vertexDegree, maxEdges, maxEdges2, num_scalars, moist_start, moist_end, &
         to_nd_array(fEdge), to_nd_array(dvEdge), to_nd_array(dcEdge), to_nd_array(invDcEdge), to_nd_array(invDvEdge), to_nd_array(invAreaCell), to_nd_array(invAreaTriangle), to_nd_array(meshScalingDel2), to_nd_array(meshScalingDel4), &
         to_nd_array(weightsOnEdge), to_nd_array(zgrid), to_nd_array(rho_edge), to_nd_array(rho_zz), to_nd_array(ru), to_nd_array(u), to_nd_array(v), to_nd_array(tend_u), &
         to_nd_array(divergence), to_nd_array(vorticity), to_nd_array(ke), to_nd_array(pv_edge), to_nd_array(theta_m), to_nd_array(rw), to_nd_array(tend_rho), &
         to_nd_array(rt_diabatic_tend), to_nd_array(tend_theta), to_nd_array(tend_w), to_nd_array(w), to_nd_array(cqw), to_nd_array(rb), to_nd_array(rr), to_nd_array(pp), to_nd_array(pressure_b), to_nd_array(phi_p), to_nd_array(phi_base), to_nd_array(zz), to_nd_array(zxu), to_nd_array(cqu), &
         to_nd_array(h_divergence), to_nd_array(kdiff), to_nd_array(edgesOnCell_sign), to_nd_array(edgesOnVertex_sign), to_nd_array(rw_save), to_nd_array(ru_save), to_nd_array(theta_m_save), to_nd_array(exner), to_nd_array(rr_save), to_nd_array(scalars), to_nd_array(tend_u_euler), to_nd_array(tend_w_euler), to_nd_array(tend_theta_euler), to_nd_array(deriv_two), &
         to_nd_array(cellsOnEdge), to_nd_array(verticesOnEdge), to_nd_array(edgesOnCell), to_nd_array(edgesOnEdge), to_nd_array(cellsOnCell), to_nd_array(edgesOnVertex), to_nd_array(nEdgesOnCell), to_nd_array(nEdgesOnEdge), &
         to_nd_array(latCell), to_nd_array(latEdge), to_nd_array(angleEdge), to_nd_array(u_init), to_nd_array(v_init), to_nd_array(advCellsForEdge), to_nd_array(nAdvCellsForEdge), to_nd_array(adv_coefs), to_nd_array(adv_coefs_3rd), &
         to_nd_array(rdzu), to_nd_array(rdzw), to_nd_array(fzm), to_nd_array(fzp), to_nd_array(qv_init), to_nd_array(t_init), &
         cf1, cf2, cf3, r_earth, to_nd_array(ur_cell), to_nd_array(vr_cell), to_nd_array(defc_a), to_nd_array(defc_b), &
         to_nd_array(tend_w_pgf), to_nd_array(tend_w_buoy), coef_3rd_order, c_s, config_mix_full_c, config_horiz_mixing, config_del4u_div_factor, &
         config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_theta_eddy_visc2, config_v_theta_eddy_visc2, &
         config_h_theta_eddy_visc4, config_h_mom_eddy_visc4, config_visc4_2dsmag, config_len_disp, rk_step, dt, config_iamas_cam_coef, &
         config_include_kinetic_visc_c, config_rayleigh_damp_u_c, config_rayleigh_damp_u_timescale_days, config_number_rayleigh_damp_u_levels, &
         to_nd_array(tend_rtheta_adv), to_nd_array(rthdynten), to_nd_array(qtot), to_nd_array(tend_rtheta_physics), to_nd_array(tend_rho_physics), to_nd_array(tend_ru_physics), &
         to_nd_array(delsq_theta), to_nd_array(delsq_w), to_nd_array(delsq_divergence), to_nd_array(delsq_u), to_nd_array(delsq_vorticity), to_nd_array(dpdz), &
         cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)
   end subroutine
   

   subroutine iamas_les_debug_check_2d(label, arr, nLev, nLoc, locStart, locEnd)
      use ieee_arithmetic, only : ieee_is_finite
      implicit none
      character(len=*), intent(in) :: label
      real(kind=RKIND), dimension(:,:), intent(in) :: arr
      integer, intent(in) :: nLev, nLoc, locStart, locEnd
      integer :: k, i, i1, i2, unit
      character(len=64) :: filename

      if (.not. iamas_les_debug_enabled) return

      i1 = max(1, locStart)
      i2 = min(nLoc, locEnd)
      do i = i1, i2
         do k = 1, nLev
            if (.not. ieee_is_finite(arr(k,i))) then
               write(filename,'(A,I4.4,A)') 'les_nan_rank_', max(0, iamas_les_debug_rank), '.log'
               open(newunit=unit, file=trim(filename), status='unknown', position='append', action='write')
               write(unit,'(A,1X,I0,1X,A,1X,A,1X,I0,1X,A,1X,I0,1X,A,ES24.16)') &
                    'IAMAS_LES_DEBUG_HARD', iamas_les_debug_rank, trim(label), 'k', k, 'i', i, 'value', arr(k,i)
               flush(unit)
               close(unit)
               call iamas_log_write('IAMAS_LES_DEBUG nonfinite '//trim(label)//' k=$i i=$i value=$r', &
                                   intArgs=(/k, i/), realArgs=(/arr(k,i)/), messageType=iAMAS_LOG_CRIT)
            end if
         end do
      end do
   end subroutine iamas_les_debug_check_2d

   subroutine atm_timestep(domain, dt, nowTime, itimestep)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   ! Advance model state forward in time by the specified time step
   !
   ! Input: domain - current model state in time level 1 (e.g., time_levs(1)state%h(:,:)) 
   !                 plus grid meta-data
   ! Output: domain - upon exit, time level 2 (e.g., time_levs(2)%state%h(:,:)) contains 
   !                  model state advanced forward in time by dt seconds
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      implicit none

      type (domain_type), intent(inout) :: domain
      real (kind=RKIND), intent(in) :: dt
      type (iAMAS_Time_type), intent(in) :: nowTime
      integer, intent(in) :: itimestep


      type (block_type), pointer :: block
      type (iAMAS_Time_type) :: currTime
      type (iAMAS_TimeInterval_type) :: dtInterval
      character (len=StrKIND), pointer :: xtime
      character (len=StrKIND) :: xtime_new
      type (iamas_pool_type), pointer :: state
      character (len=StrKIND), pointer :: config_time_integration


      clock => domain % clock
      blocklist => domain % blocklist

      call iamas_pool_get_config(domain % blocklist % configs, 'config_time_integration', config_time_integration)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_apply_lbcs', config_apply_lbcs)

      if (trim(config_time_integration) == 'SRK3') then
         call atm_srk3(domain, dt, itimestep)
      else
         call iamas_log_write('Unknown time integration option '//trim(config_time_integration), messageType=iAMAS_LOG_ERR)
         call iamas_log_write('Currently, only ''SRK3'' is supported.', messageType=iAMAS_LOG_CRIT)
      end if

      call iamas_set_timeInterval(dtInterval, dt=dt)
      currTime = nowTime + dtInterval
      call iamas_get_time(currTime, dateTimeString=xtime_new)

      block => domain % blocklist
      do while (associated(block))
         call iamas_pool_get_subpool(block % structs, 'state', state)
         call iamas_pool_get_array(state, 'xtime', xtime, 2)
         xtime = xtime_new
         block => block % next
      end do

   end subroutine atm_timestep


   subroutine atm_srk3(domain, dt, itimestep)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   ! Advance model state forward in time by the specified time step using 
   !   time-split RK3 scheme
   !
   ! Nonhydrostatic atmospheric solver
   !
   ! Input: domain - current model state in time level 1 (e.g., time_levs(1)state%h(:,:)) 
   !                 plus grid meta-data and some diagnostics of state.
   ! Output: domain - upon exit, time level 2 (e.g., time_levs(2)%state%h(:,:)) contains 
   !                  model state advanced forward in time by dt seconds,
   !                  and some diagnostics in diag 
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      implicit none

      type (domain_type), intent(inout) :: domain
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: itimestep

      integer :: thread
      integer :: iCell, k, iEdge
      type (block_type), pointer :: block

      integer, pointer :: nThreads
      integer, dimension(:), pointer :: cellThreadStart, cellThreadEnd
      integer, dimension(:), pointer :: cellSolveThreadStart, cellSolveThreadEnd
      integer, dimension(:), pointer :: edgeThreadStart, edgeThreadEnd
      integer, dimension(:), pointer :: edgeSolveThreadStart, edgeSolveThreadEnd
      integer, dimension(:), pointer :: vertexThreadStart, vertexThreadEnd
      integer, dimension(:), pointer :: vertexSolveThreadStart, vertexSolveThreadEnd

      integer :: rk_step, number_of_sub_steps
      integer :: iScalar

      real (kind=RKIND), dimension(3) :: rk_timestep, rk_sub_timestep
      integer, dimension(3) :: number_sub_steps
      integer :: small_step

      !  additions for splitting scalar transport from dynamics, WCS 18 November 2014
      logical, pointer :: config_split_dynamics_transport   !true
      integer, pointer :: config_dynamics_split
#ifdef DO_CHEMISTRY
      integer, pointer :: config_trans_chem_rk_option
#endif
      integer, pointer :: config_trans_scalar_rk_option
      integer :: dynamics_substep, dynamics_split
      real (kind=RKIND) :: dt_dynamics

      integer, pointer :: config_number_of_sub_steps
      integer, pointer :: config_time_integration_order
      logical, pointer :: config_scalar_advection
      logical, pointer :: config_positive_definite
      logical, pointer :: config_monotonic
      logical, pointer :: config_adv_mono_comm
      real (kind=RKIND), pointer :: config_dt
      character (len=StrKIND), pointer :: config_microp_scheme
      character (len=StrKIND), pointer :: config_convection_scheme
      character (len=StrKIND), parameter :: rkInputHaloGroup = 'RKInputHaloGroup'

      integer, pointer :: num_scalars, index_qv, nCells, nCellsSolve, nEdges, nEdgesSolve, nVertices, nVerticesSolve, nVertLevels
      integer, pointer :: index_qc, index_qr, index_qi, index_qs, index_qg, index_nr, index_ni

      !SW_iAMAS addition
      integer :: num_tracers

      character(len=StrKIND), pointer :: config_IAU_option

      type (iamas_pool_type), pointer :: state
      type (iamas_pool_type), pointer :: diag
      type (iamas_pool_type), pointer :: diag_physics
      type (iamas_pool_type), pointer :: mesh
      type (iamas_pool_type), pointer :: tend
      type (iamas_pool_type), pointer :: tend_physics
      type (iamas_pool_type), pointer :: lbc  ! regional_iAMAS addition

      ! Candidate: synchronize edge-consumed surface inputs outside OMP.
      character(len=StrKIND), pointer :: surface_sync_scheme, surface_sync_mode
      type(field2DReal), pointer :: surface_sync_wind
      type(field1DReal), pointer :: surface_sync_ust
      type (field2DReal), pointer :: theta_m_field
      type (field3DReal), pointer :: scalars_field
      type (field2DReal), pointer :: pressure_p_field
      type (field2DReal), pointer :: phi_p_field
      type (field2DReal), pointer :: rtheta_p_field
      type (field2DReal), pointer :: rtheta_pp_field
      type (field2DReal), pointer :: tend_u_field
      type (field2DReal), pointer :: u_field
      type (field2DReal), pointer :: w_field
      type (field2DReal), pointer :: rw_p_field
      type (field2DReal), pointer :: ru_p_field
      type (field2DReal), pointer :: rho_pp_field
      type (field2DReal), pointer :: pv_edge_field
      type (field2DReal), pointer :: rho_edge_field
      type (field2DReal), pointer :: exner_field

      real (kind=RKIND), dimension(:,:), pointer :: w
      real (kind=RKIND), dimension(:,:), pointer :: tend_w_debug, tend_u_debug
      real (kind=RKIND), dimension(:,:), pointer :: u, uReconstructZonal, uReconstructMeridional, uReconstructX, uReconstructY, uReconstructZ
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars, scalars_1, scalars_2

      real (kind=RKIND), dimension(:,:), pointer :: rqvdynten

      real (kind=RKIND)  :: time_dyn_step
      logical, parameter :: debug = .false.
      logical, pointer   :: debug_on
      real (kind=RKIND) :: weight_old, weight_new, weight_flux
      character (len=StrKIND), pointer :: config_chem_opt

#ifdef DO_CHEMISTRY
      !iAMAS-chem varibles
      integer, pointer :: num_chem
      type (iamas_pool_type), pointer :: tend_chemistry
      type (field3DReal), pointer :: chem_field
      real (kind=RKIND), dimension(:,:,:), pointer :: chem, chem_1, chem_2
#endif

      iamas_les_debug_rank = domain % dminfo % my_proc_id

      call iamas_pool_get_config(domain % blocklist % configs, 'config_chem_opt', config_chem_opt)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_print_debug_info', debug_on)
      iamas_les_debug_enabled = .false.
      if (associated(debug_on)) iamas_les_debug_enabled = debug_on
      !
      ! Retrieve configuration options
      !
      call iamas_pool_get_config(domain % blocklist % configs, 'config_number_of_sub_steps', config_number_of_sub_steps)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_time_integration_order', config_time_integration_order)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_scalar_advection', config_scalar_advection)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_positive_definite', config_positive_definite)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_monotonic', config_monotonic)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_adv_mono_comm', config_adv_mono_comm)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_dt', config_dt)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_microp_scheme', config_microp_scheme)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_convection_scheme', config_convection_scheme)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_IAU_option', config_IAU_option)

      !  config variables for dynamics-transport splitting, WCS 18 November 2014
      call iamas_pool_get_config(domain % blocklist % configs, 'config_split_dynamics_transport', config_split_dynamics_transport)
      call iamas_pool_get_config(domain % blocklist % configs, 'config_dynamics_split_steps', config_dynamics_split)
#ifdef DO_CHEMISTRY
      call iamas_pool_get_config(domain % blocklist % configs, 'config_trans_chem_rk_option', config_trans_chem_rk_option)
#endif
      call iamas_pool_get_config(domain % blocklist % configs, 'config_trans_scalar_rk_option', config_trans_scalar_rk_option)

      !
      ! Retrieve field structures
      !
      call iamas_pool_get_subpool(domain % blocklist % structs, 'state', state)
      call iamas_pool_get_subpool(domain % blocklist % structs, 'diag', diag)

      !
      ! Retrieve fields
      !
      call iamas_pool_get_field(state, 'theta_m', theta_m_field, 1)
      call iamas_pool_get_field(state, 'scalars', scalars_field, 1)
#ifdef DO_CHEMISTRY
      if (trim(config_chem_opt) .ne. "no_chemistry") then
          call iamas_pool_get_field(state, 'chem', chem_field, 1)
      end if
#endif
      call iamas_pool_get_field(diag, 'pressure_p', pressure_p_field)
      call iamas_pool_get_field(diag, 'phi_p', phi_p_field)
      call iamas_pool_get_field(diag, 'rtheta_p', rtheta_p_field)

      !
      ! allocate storage for physics tendency save
      !
      call iamas_pool_get_dimension(state, 'nCells', nCells)
      call iamas_pool_get_dimension(state, 'nEdges', nEdges)
      call iamas_pool_get_dimension(state, 'nVertLevels', nVertLevels)

      allocate(qtot(nVertLevels,nCells+1))
      qtot(:,nCells+1) = 0.0_RKIND
      allocate(tend_rtheta_physics(nVertLevels,nCells+1))
      tend_rtheta_physics(:,nCells+1) = 0.0_RKIND
      allocate(tend_rho_physics(nVertLevels,nCells+1))
      tend_rho_physics(:,nCells+1) = 0.0_RKIND
      allocate(tend_ru_physics(nVertLevels,nEdges+1))
      tend_ru_physics(:,nEdges+1) = 0.0_RKIND

      !
      ! Initialize RK weights
      !

      dynamics_split = config_dynamics_split
      if (config_split_dynamics_transport) then
        dt_dynamics = dt/real(dynamics_split)
        call iamas_log_write('--- time to run time integration: split dynamics-transport integration = $i', intArgs=(/dynamics_split/))
      else
        dynamics_split = 1
        dt_dynamics = dt
        call iamas_log_write('--- time to run time integration: coupled RK3 dynamics-transport integration ')
      end if
      if (.not. config_scalar_advection ) call iamas_log_write(' scalar advection turned off ')

      number_of_sub_steps = config_number_of_sub_steps

      if(config_time_integration_order == 3) then

        rk_timestep(1) = dt_dynamics/3.
        rk_timestep(2) = dt_dynamics/2.
        rk_timestep(3) = dt_dynamics

        rk_sub_timestep(1) = dt_dynamics/3.
        rk_sub_timestep(2) = dt_dynamics/real(number_of_sub_steps)
        rk_sub_timestep(3) = dt_dynamics/real(number_of_sub_steps)

        number_sub_steps(1) = 1
        number_sub_steps(2) = max(1,number_of_sub_steps/2)
        number_sub_steps(3) = number_of_sub_steps

      else if (config_time_integration_order == 2) then

        rk_timestep(1) = dt_dynamics/2.
        rk_timestep(2) = dt_dynamics/2.
        rk_timestep(3) = dt_dynamics

        rk_sub_timestep(1) = dt_dynamics/real(number_of_sub_steps)
        rk_sub_timestep(2) = dt_dynamics/real(number_of_sub_steps)
        rk_sub_timestep(3) = dt_dynamics/real(number_of_sub_steps)

        number_sub_steps(1) = max(1,number_of_sub_steps/2)
        number_sub_steps(2) = max(1,number_of_sub_steps/2)
        number_sub_steps(3) = number_of_sub_steps

      end if
        
      call iamas_timer_start('halo_rk_input')
      ! These six consecutive input exchanges all use time level 1 and have no
      ! computation between them, so aggregate them into one neighbor exchange.
      call iamas_timer_start('halo_rk_input_group_setup')
      call iamas_dmpar_exch_group_create(domain, rkInputHaloGroup)
      call iamas_dmpar_exch_group_add_field(domain, rkInputHaloGroup, 'theta_m', timeLevel=1)
      call iamas_dmpar_exch_group_add_field(domain, rkInputHaloGroup, 'scalars', timeLevel=1)

#ifdef DO_CHEMISTRY
      if (trim(config_chem_opt) .ne. "no_chemistry") then
        call iamas_dmpar_exch_group_add_field(domain, rkInputHaloGroup, 'chem', timeLevel=1)
      end if
#endif

      call iamas_dmpar_exch_group_add_field(domain, rkInputHaloGroup, 'pressure_p', timeLevel=1)
      call iamas_dmpar_exch_group_add_field(domain, rkInputHaloGroup, 'phi_p', timeLevel=1)
      call iamas_dmpar_exch_group_add_field(domain, rkInputHaloGroup, 'rtheta_p', timeLevel=1)
      call iamas_timer_stop('halo_rk_input_group_setup')

      call iamas_timer_start('halo_rk_input_group_exchange')
      call iamas_dmpar_exch_group_full_halo_exch(domain, rkInputHaloGroup)
      call iamas_timer_stop('halo_rk_input_group_exchange')
      call iamas_dmpar_exch_group_destroy(domain, rkInputHaloGroup)
      call iamas_timer_stop('halo_rk_input')

      call iamas_timer_start('atm_rk_integration_setup')

      block => domain % blocklist
      do while (associated(block))
         call iamas_pool_get_subpool(block % structs, 'state', state)
         call iamas_pool_get_subpool(block % structs, 'diag', diag)
         ! mesh is needed for atm_compute_moist_coefficients
         call iamas_pool_get_subpool(block % structs, 'mesh', mesh)

         call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

         call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
         call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

         call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
         call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

         call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
         call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

!$OMP PARALLEL DO
         do thread=1,nThreads
            call atm_rk_integration_setup(config_chem_opt, state, diag, &
                                          cellThreadStart(thread), cellThreadEnd(thread), &
                                          vertexThreadStart(thread), vertexThreadEnd(thread), &
                                          edgeThreadStart(thread), edgeThreadEnd(thread), &
                                          cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                          vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                          edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))
         end do
!$OMP END PARALLEL DO

         block => block % next
      end do
      call iamas_timer_stop('atm_rk_integration_setup')

      call iamas_timer_start('atm_compute_moist_coefficients')
      block => domain % blocklist
      do while (associated(block))
         call iamas_pool_get_subpool(block % structs, 'state', state)
         call iamas_pool_get_subpool(block % structs, 'diag', diag)
         ! mesh is needed for atm_compute_moist_coefficients
         call iamas_pool_get_subpool(block % structs, 'mesh', mesh)

         call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

         call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
         call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

         call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
         call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

         call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
         call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

!$OMP PARALLEL DO
         do thread=1,nThreads
            call atm_compute_moist_coefficients( block % dimensions, state, diag, mesh, &     !MGD could do away with dimensions arg
                                                 cellThreadStart(thread), cellThreadEnd(thread), &
                                                 vertexThreadStart(thread), vertexThreadEnd(thread), &
                                                 edgeThreadStart(thread), edgeThreadEnd(thread), &
                                                 cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                                 vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                                 edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))
         end do
!$OMP END PARALLEL DO

         block => block % next
      end do
      call iamas_timer_stop('atm_compute_moist_coefficients')

#ifdef DO_PHYSICS
      call iamas_timer_start('physics_get_tend')
      block => domain % blocklist
      do while (associated(block))
         call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
         call iamas_pool_get_subpool(block % structs, 'state', state)
         call iamas_pool_get_subpool(block % structs, 'diag', diag)
         call iamas_pool_get_subpool(block % structs, 'tend', tend)
         call iamas_pool_get_subpool(block % structs, 'tend_physics', tend_physics)
         rk_step = 1
         dynamics_substep = 1
         call physics_get_tend( block, &
                                 mesh, &
                                state, &     
                                 diag, &
                                 tend, &
                         tend_physics, &
                      block % configs, &
                              rk_step, &
                     dynamics_substep, &
                      tend_ru_physics, &
                  tend_rtheta_physics, &
                     tend_rho_physics )
         block => block % next
      end do
      call iamas_timer_stop('physics_get_tend')
#else
      !
      ! If no physics are being used, simply zero-out the physics tendency fields
      !
      tend_ru_physics(:,:) = 0.0_RKIND
      tend_rtheta_physics(:,:) = 0.0_RKIND
      tend_rho_physics(:,:) = 0.0_RKIND
#endif

!jwfeng from AEMOL USTC 02/2020
#ifdef DO_CHEMISTRY
      if (trim(config_chem_opt) .ne. "no_chemistry") then
        call iamas_timer_start('chemistry_addtend')
        block => domain % blocklist
        do while (associated(block))
           call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
           call iamas_pool_get_subpool(block % structs, 'state', state)
           call iamas_pool_get_subpool(block % structs, 'diag', diag)
           call iamas_pool_get_subpool(block % structs, 'tend', tend)
           call iamas_pool_get_subpool(block % structs, 'tend_chemistry', tend_chemistry)
           rk_step = 1
           dynamics_substep = 1
           call chemistry_get_tend(  mesh, & 
                                    state, &     
                                     tend, &
                           tend_chemistry  &
                                           )
           block => block % next
        end do
        call iamas_timer_stop('chemistry_addtend')
      end if
#endif
      !
      ! IAU - Incremental Analysis Update
      !
      if (trim(config_IAU_option) /= 'off') then
         block => domain % blocklist
         do while (associated(block))
            call atm_add_tend_anal_incr(block % configs, block % structs, itimestep, dt, &
                                        tend_ru_physics, tend_rtheta_physics, tend_rho_physics)
            block => block % next
         end do
      end if


      DYNAMICS_SUBSTEPS : do dynamics_substep = 1, dynamics_split

         if (iamas_les_debug_enabled) then
            block => domain % blocklist
            do while (associated(block))
               call iamas_pool_get_subpool(block % structs, 'state', state)
               call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
               call iamas_pool_get_dimension(mesh, 'nCells', nCells)
               call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
               call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
               call iamas_pool_get_dimension(state, 'nCellsSolve', nCellsSolve)
               call iamas_pool_get_dimension(state, 'nEdgesSolve', nEdgesSolve)
               call iamas_pool_get_array(state, 'w', w, 2)
               call iamas_pool_get_array(state, 'u', u, 2)
               call iamas_les_debug_check_2d('srk3_entry_state_w', w, nVertLevels, nCells, 1, nCellsSolve)
               call iamas_les_debug_check_2d('srk3_entry_state_u', u, nVertLevels, nEdges, 1, nEdgesSolve)
               block => block % next
            end do
         end if

         !  Compute the coefficients for the vertically implicit solve in the acoustic step.
         !  These coefficients will work for the first acoustic step in all cases.
         call iamas_timer_start('atm_compute_vert_imp_coefs')
         block => domain % blocklist
         do while (associated(block))
            call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
            call iamas_pool_get_subpool(block % structs, 'state', state)
            call iamas_pool_get_subpool(block % structs, 'diag', diag)
            call iamas_pool_get_subpool(block % structs, 'tend', tend)

            call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)

            call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

            call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
            call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

            call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
            call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

            rk_step = 1
!$OMP PARALLEL DO
            do thread=1,nThreads
               call atm_compute_vert_imp_coefs( state, mesh, diag, block % configs, nVertLevels, rk_sub_timestep(rk_step), &
                                          cellThreadStart(thread), cellThreadEnd(thread), &
                                          edgeThreadStart(thread), edgeThreadEnd(thread), &
                                          cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                          edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))
            end do
!$OMP END PARALLEL DO
            block => block % next
         end do
         call iamas_timer_stop('atm_compute_vert_imp_coefs')

         call iamas_pool_get_field(diag, 'exner', exner_field)
         call iamas_dmpar_exch_halo_field(exner_field)


         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
         ! BEGIN Runge-Kutta loop 
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

         RK3_DYNAMICS : do rk_step = 1, 3  ! Runge-Kutta loop

            ! recompute vertically implicit coefficients if necessary
            if( (config_time_integration_order == 3) .and. (rk_step == 2)) then

              !  Compute the coefficients for the vertically implicit solve in the acoustic step.
              !  These coefficients will work for the 2nd and 3rd acoustic steps (dt is the same for both).
              block => domain % blocklist
              do while (associated(block))
                 call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
                 call iamas_pool_get_subpool(block % structs, 'state', state)
                 call iamas_pool_get_subpool(block % structs, 'diag', diag)
                 call iamas_pool_get_subpool(block % structs, 'tend', tend)
   
                 call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)

                 call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

                 call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
                 call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
                 call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
                 call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

                 call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
                 call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
                 call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
                 call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

!$OMP PARALLEL DO
                 do thread=1,nThreads
                    call atm_compute_vert_imp_coefs( state, mesh, diag, block % configs, nVertLevels, rk_sub_timestep(rk_step), &
                                                     cellThreadStart(thread), cellThreadEnd(thread), &
                                                     edgeThreadStart(thread), edgeThreadEnd(thread), &
                                                     cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                                     edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))
                 end do
!$OMP END PARALLEL DO
                 block => block % next
              end do
            end if  

            call iamas_timer_start('atm_compute_dyn_tend')
            block => domain % blocklist
            do while (associated(block))
               call iamas_pool_get_subpool(block % structs, 'state', state)
               call iamas_pool_get_subpool(block % structs, 'diag', diag)
               call iamas_pool_get_subpool(block % structs, 'diag_physics', diag_physics)
               call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
               call iamas_pool_get_subpool(block % structs, 'tend', tend)
#ifdef DO_CHEMISTRY
               if (trim(config_chem_opt) .ne. "no_chemistry") then
                  call iamas_pool_get_subpool(block % structs, 'tend_chemistry', tend_chemistry)
               end if
#endif
               call iamas_pool_get_dimension(mesh, 'nCells', nCells)
               call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
               call iamas_pool_get_dimension(mesh, 'nVertices', nVertices)
               call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)

               call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

               call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

               allocate(delsq_theta(nVertLevels,nCells+1))
               delsq_theta(:,nCells+1) = 0.0_RKIND
               allocate(delsq_w(nVertLevels,nCells+1))
               delsq_w(:,nCells+1) = 0.0_RKIND
!!               allocate(qtot(nVertLevels,nCells+1))  ! initializing this earlier in solution sequence
               allocate(delsq_divergence(nVertLevels,nCells+1))
               delsq_divergence(:,nCells+1) = 0.0_RKIND
               allocate(delsq_u(nVertLevels,nEdges+1))
               delsq_u(:,nEdges+1) = 0.0_RKIND
!!               allocate(delsq_circulation(nVertLevels,nVertices+1))  ! no longer used -> removed 
               allocate(delsq_vorticity(nVertLevels,nVertices+1))
               delsq_vorticity(:,nVertices+1) = 0.0_RKIND
               allocate(dpdz(nVertLevels,nCells+1))
               dpdz(:,nCells+1) = 0.0_RKIND

               ! Candidate: only active LES reads neighboring surface cells.
               if (rk_step == 1) then
                  nullify(surface_sync_scheme,surface_sync_mode)
                  call iamas_pool_get_config(block%configs,'config_les_scheme',surface_sync_scheme)
                  if (associated(surface_sync_scheme)) then
                     if (trim(surface_sync_scheme) == 'les_deardorff') then
                        call iamas_pool_get_config(block%configs,'config_les_surface_mode',surface_sync_mode)
                        if (.not.associated(surface_sync_mode)) error stop 'LES surface mode absent'
                        if (trim(surface_sync_mode) == 'physics_flux'.or.trim(surface_sync_mode) == 'prescribed') then
                           nullify(surface_sync_wind)
                           call iamas_pool_get_field(diag,'uReconstructZonal',surface_sync_wind)
                           if (.not.associated(surface_sync_wind)) error stop 'LES zonal surface wind absent'
                           call iamas_dmpar_exch_halo_field(surface_sync_wind)
                           nullify(surface_sync_wind)
                           call iamas_pool_get_field(diag,'uReconstructMeridional',surface_sync_wind)
                           if (.not.associated(surface_sync_wind)) error stop 'LES meridional surface wind absent'
                           call iamas_dmpar_exch_halo_field(surface_sync_wind)
                        end if
                        if (trim(surface_sync_mode) == 'physics_flux') then
                           nullify(surface_sync_ust)
                           call iamas_pool_get_field(diag_physics,'ust',surface_sync_ust)
                           if (.not.associated(surface_sync_ust)) error stop 'LES surface UST absent'
                           call iamas_dmpar_exch_halo_field(surface_sync_ust)
                        end if
                     end if
                  end if
               end if

!$OMP PARALLEL DO
               do thread=1,nThreads
                  call iamas_les_compute_coefficients(state, diag, mesh, block % configs, nVertLevels, dt, &
                                                       cellThreadStart(thread), cellThreadEnd(thread), rk_step)
               end do
!$OMP END PARALLEL DO

               ! C3 cross stresses on shared edges require owner-consistent Kv.
               ! Existing state halos already support the native edge/cell stencil.
               if (rk_step == 1) then
                  nullify(surface_sync_scheme)
                  call iamas_pool_get_config(block%configs,'config_les_scheme',surface_sync_scheme)
                  if (associated(surface_sync_scheme)) then
                     if (trim(surface_sync_scheme) == 'les_deardorff') then
                        nullify(surface_sync_wind)
                        call iamas_pool_get_field(diag,'les_km_v',surface_sync_wind)
                        if (.not.associated(surface_sync_wind)) error stop 'C3 Kv halo field absent'
                        call iamas_dmpar_exch_halo_field(surface_sync_wind)
                     end if
                  end if
               end if

               if (iamas_les_debug_enabled) then
                  call iamas_pool_get_array(state, 'w', w, 2)
                  call iamas_les_debug_check_2d('after_les_coeff_state_w', w, nVertLevels, nCells, 1, nCellsSolve)
               end if

!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_compute_dyn_tend( tend, tend_physics, state, diag, diag_physics, mesh, &
                                             block % configs, nVertLevels, rk_step, dt, &
                                             dynamics_substep, &
                                             cellThreadStart(thread), cellThreadEnd(thread), &
                                             vertexThreadStart(thread), vertexThreadEnd(thread), &
                                             edgeThreadStart(thread), edgeThreadEnd(thread), &
                                             cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                             vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                             edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))
               end do
!$OMP END PARALLEL DO

               if (iamas_les_debug_enabled) then
                  call iamas_pool_get_array(tend, 'w', tend_w_debug)
                  call iamas_pool_get_array(tend, 'u', tend_u_debug)
                  call iamas_les_debug_check_2d('after_dyn_tend_tend_w', tend_w_debug, nVertLevels, nCells, 1, nCellsSolve)
                  call iamas_les_debug_check_2d('after_dyn_tend_tend_u', tend_u_debug, nVertLevels, nEdges, 1, nEdgesSolve)
               end if

               deallocate(delsq_theta)
               deallocate(delsq_w)
!!               deallocate(qtot)  ! deallocation after dynamics step complete, see below
               deallocate(delsq_divergence)
               deallocate(delsq_u)
!!               deallocate(delsq_circulation)    ! no longer used -> removed 
               deallocate(delsq_vorticity)
               deallocate(dpdz)
   
               block => block % next
            end do
            call iamas_timer_stop('atm_compute_dyn_tend')


            !***********************************
            !  need tendencies at all edges of owned cells -
            !  we are solving for all edges of owned cells to minimize communications
            !  during the acoustic substeps
            !***********************************

! tend_u
            call iamas_pool_get_subpool(domain % blocklist % structs, 'tend', tend)
            call iamas_pool_get_field(tend, 'u', tend_u_field)
            call iamas_timer_start('halo_tend_u')
            call iamas_dmpar_exch_halo_field(tend_u_field, (/ 1 /))
            call iamas_timer_stop('halo_tend_u')
   
            call iamas_timer_start('small_step_prep')

            block => domain % blocklist
            do while (associated(block))
               call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
               call iamas_pool_get_subpool(block % structs, 'state', state)
               call iamas_pool_get_subpool(block % structs, 'diag', diag)
               call iamas_pool_get_subpool(block % structs, 'tend', tend)
   
               call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)

               call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

               call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)
               
!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_set_smlstep_pert_variables( tend, diag, mesh, block % configs, &
                                             cellThreadStart(thread), cellThreadEnd(thread), &
                                             edgeThreadStart(thread), edgeThreadEnd(thread), &
                                             cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                             edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))
               end do
!$OMP END PARALLEL DO
               block => block % next
            end do
            call iamas_timer_stop('small_step_prep')

          
!------------------------------------------------------------------------------------------------------------------------

            if (config_apply_lbcs) then  ! adjust boundary tendencies for regional_iAMAS dry dynamics in the specified zone

               block => domain % blocklist
               do while (associated(block))

                  call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
                  call iamas_pool_get_subpool(block % structs, 'tend', tend)
   
                  call iamas_pool_get_dimension(mesh, 'nCells', nCells)
                  call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
                  call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
                  call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

                  allocate(ru_driving_tend(nVertLevels,nEdges+1))
                  allocate(rt_driving_tend(nVertLevels,nCells+1))
                  allocate(rho_driving_tend(nVertLevels,nCells+1))
                  ru_driving_tend(1:nVertLevels,1:nEdges+1) =  iamas_atm_get_bdy_tend( clock, domain % blocklist, nVertLevels, nEdges, 'ru', 0.0_RKIND )
                  rt_driving_tend(1:nVertLevels,1:nCells+1) =  iamas_atm_get_bdy_tend( clock, domain % blocklist, nVertLevels, nCells, 'rtheta_m', 0.0_RKIND )
                  rho_driving_tend(1:nVertLevels,1:nCells+1) =  iamas_atm_get_bdy_tend( clock, domain % blocklist, nVertLevels, nCells, 'rho_zz', 0.0_RKIND )
!$OMP PARALLEL DO
                  do thread=1,nThreads
                     call atm_bdy_adjust_dynamics_speczone_tend( tend, mesh, block % configs, nVertLevels,                 &
                                                                 ru_driving_tend, rt_driving_tend, rho_driving_tend,       &
                                                                 cellThreadStart(thread), cellThreadEnd(thread),           &
                                                                 edgeThreadStart(thread), edgeThreadEnd(thread),           &
                                                                 cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                                                 edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread) )
                  end do
!$OMP END PARALLEL DO

                  if (iamas_les_debug_enabled) then
                     call iamas_pool_get_array(tend, 'w', tend_w_debug)
                     call iamas_pool_get_array(tend, 'u', tend_u_debug)
                     call iamas_les_debug_check_2d('after_bdy_spec_tend_w', tend_w_debug, nVertLevels, nCells, 1, nCellsSolve)
                     call iamas_les_debug_check_2d('after_bdy_spec_tend_u', tend_u_debug, nVertLevels, nEdges, 1, nEdgesSolve)
                  end if

                  deallocate(ru_driving_tend)
                  deallocate(rt_driving_tend)
                  deallocate(rho_driving_tend)
                  block => block % next
               end do

! -------- next, add in the tendencies for the horizontal filters and Rayleigh damping.  We will keep the spec zone and relax zone adjustments separate for now...
               
               block => domain % blocklist
               do while (associated(block))
                  call iamas_pool_get_subpool(block % structs, 'state', state)
                  call iamas_pool_get_subpool(block % structs, 'diag', diag)
                  call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
                  call iamas_pool_get_subpool(block % structs, 'tend', tend)
   
                  call iamas_pool_get_dimension(mesh, 'nCells', nCells)
                  call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
                  call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
                  call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

                  allocate(ru_driving_values(nVertLevels,nEdges+1))
                  allocate(rt_driving_values(nVertLevels,nCells+1))
                  allocate(rho_driving_values(nVertLevels,nCells+1))

                  time_dyn_step = dt_dynamics*real(dynamics_substep-1) + rk_timestep(rk_step)
                  ru_driving_values(1:nVertLevels,1:nEdges+1) =  iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nEdges, 'ru', time_dyn_step )
                  rt_driving_values(1:nVertLevels,1:nCells+1) =  iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'rtheta_m', time_dyn_step )
                  rho_driving_values(1:nVertLevels,1:nCells+1) =  iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'rho_zz', time_dyn_step )

!$OMP PARALLEL DO
                  do thread=1,nThreads
                     call atm_bdy_adjust_dynamics_relaxzone_tend( tend, state, diag, mesh, nVertLevels, dt,                   &
                                                                  ru_driving_values, rt_driving_values, rho_driving_values,   &
                                                                  cellThreadStart(thread), cellThreadEnd(thread),             &
                                                                  edgeThreadStart(thread), edgeThreadEnd(thread),             &
                                                                  cellSolveThreadStart(thread), cellSolveThreadEnd(thread),   &
                                                                  edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread) )
                  end do
!$OMP END PARALLEL DO

                  if (iamas_les_debug_enabled) then
                     call iamas_pool_get_array(tend, 'w', tend_w_debug)
                     call iamas_pool_get_array(tend, 'u', tend_u_debug)
                     call iamas_les_debug_check_2d('after_bdy_relax_tend_w', tend_w_debug, nVertLevels, nCells, 1, nCellsSolve)
                     call iamas_les_debug_check_2d('after_bdy_relax_tend_u', tend_u_debug, nVertLevels, nEdges, 1, nEdgesSolve)
                  end if

                  deallocate(ru_driving_values)
                  deallocate(rt_driving_values)
                  deallocate(rho_driving_values)
                  block => block % next
               end do


            end if  ! regional_iAMAS addition

!------------------------------------------------------------------------------------------------------------------------

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! begin acoustic steps loop
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            do small_step = 1, number_sub_steps(rk_step)

               call iamas_pool_get_subpool(domain % blocklist % structs, 'diag', diag)
               call iamas_pool_get_field(diag, 'rho_pp', rho_pp_field)
               call iamas_timer_start('halo_acoustic_rho')
               call iamas_dmpar_exch_halo_field(rho_pp_field, (/ 1 /))
               call iamas_timer_stop('halo_acoustic_rho')

               call iamas_timer_start('atm_advance_acoustic_step')
               block => domain % blocklist
               do while (associated(block))
                  call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
                  call iamas_pool_get_subpool(block % structs, 'state', state)
                  call iamas_pool_get_subpool(block % structs, 'diag', diag)
                  call iamas_pool_get_subpool(block % structs, 'tend', tend)

                  call iamas_pool_get_dimension(mesh, 'nCells', nCells)
                  call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)

                  call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

                  call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

!$OMP PARALLEL DO
                  do thread=1,nThreads
                     call atm_advance_acoustic_step( state, diag, tend,  mesh, block % configs, nCells, nVertLevels, &
                                             rk_sub_timestep(rk_step), small_step, &
                                             cellThreadStart(thread), cellThreadEnd(thread), &
                                             vertexThreadStart(thread), vertexThreadEnd(thread), &
                                             edgeThreadStart(thread), edgeThreadEnd(thread), &
                                             cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                             vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                             edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))
                  end do
!$OMP END PARALLEL DO

                  if (iamas_les_debug_enabled) then
                     call iamas_pool_get_array(state, 'w', w, 2)
                     call iamas_pool_get_array(state, 'u', u, 2)
                     call iamas_les_debug_check_2d('after_acoustic_state_w', w, nVertLevels, nCells, 1, nCellsSolve)
                     call iamas_les_debug_check_2d('after_acoustic_state_u', u, nVertLevels, nEdges, 1, nEdgesSolve)
                  end if

                  block => block % next
               end do
               call iamas_timer_stop('atm_advance_acoustic_step')

  
! rtheta_pp
! This is the only communications needed during the acoustic steps because we solve for u on all edges of owned cells

               call iamas_pool_get_subpool(domain % blocklist % structs, 'diag', diag)
               call iamas_pool_get_field(diag, 'rtheta_pp', rtheta_pp_field)
               call iamas_timer_start('halo_acoustic_rtheta')
               call iamas_dmpar_exch_halo_field(rtheta_pp_field, (/ 1 /))
               call iamas_timer_stop('halo_acoustic_rtheta')

!  complete update of horizontal momentum by including 3d divergence damping at the end of the acoustic step

               call iamas_timer_start('atm_divergence_damping_3d')
               block => domain % blocklist
               do while (associated(block))
                  call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
                  call iamas_pool_get_subpool(block % structs, 'state', state)
                  call iamas_pool_get_subpool(block % structs, 'diag', diag)

                  call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)

!$OMP PARALLEL DO
                  do thread=1,nThreads
                     call atm_divergence_damping_3d( state, diag, mesh, block % configs, rk_sub_timestep(rk_step), &
                                                     edgeThreadStart(thread), edgeThreadEnd(thread) )
                  end do
!$OMP END PARALLEL DO

                  block => block % next
               end do
               call iamas_timer_stop('atm_divergence_damping_3d')

            end do  ! end of acoustic steps loop

            !CR: SMALLER STENCIL?: call iamas_dmpar_exch_halo_field(block % diag % rw_p, (/ 1 /))
            call iamas_timer_start('halo_recover_input')
            call iamas_pool_get_subpool(domain % blocklist % structs, 'diag', diag)
            call iamas_pool_get_field(diag, 'rw_p', rw_p_field)
            call iamas_dmpar_exch_halo_field(rw_p_field)

            !CR: SMALLER STENCIL?: call iamas_dmpar_exch_halo_field(block % diag % ru_p, (/ 2 /))
            call iamas_pool_get_field(diag, 'ru_p', ru_p_field)
            call iamas_dmpar_exch_halo_field(ru_p_field)

            call iamas_pool_get_field(diag, 'rho_pp', rho_pp_field)
            call iamas_dmpar_exch_halo_field(rho_pp_field)

            ! the second layer of halo cells must be exchanged before calling atm_recover_large_step_variables
            call iamas_pool_get_field(diag, 'rtheta_pp', rtheta_pp_field)
            call iamas_dmpar_exch_halo_field(rtheta_pp_field, (/ 2 /))
            call iamas_timer_stop('halo_recover_input')

            call iamas_timer_start('atm_recover_large_step_variables')
            block => domain % blocklist
            do while (associated(block))

               call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
               call iamas_pool_get_subpool(block % structs, 'state', state)
               call iamas_pool_get_subpool(block % structs, 'diag', diag)
               call iamas_pool_get_subpool(block % structs, 'tend', tend)

               call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

               call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_recover_large_step_variables( state, diag, tend, mesh, block % configs, rk_timestep(rk_step), &
                                             number_sub_steps(rk_step), rk_step, &
                                             cellThreadStart(thread), cellThreadEnd(thread), &
                                             vertexThreadStart(thread), vertexThreadEnd(thread), &
                                             edgeThreadStart(thread), edgeThreadEnd(thread), &
                                             cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                             vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                             edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))

                  call iamas_les_enforce_tke_floor(state, block % configs, nVertLevels, &
                                                   cellThreadStart(thread), cellThreadEnd(thread))
               end do
!$OMP END PARALLEL DO

               if (iamas_les_debug_enabled) then
                  call iamas_pool_get_array(state, 'w', w, 2)
                  call iamas_pool_get_array(state, 'u', u, 2)
                  call iamas_les_debug_check_2d('after_recover_state_w', w, nVertLevels, nCells, 1, nCellsSolve)
                  call iamas_les_debug_check_2d('after_recover_state_u', u, nVertLevels, nEdges, 1, nEdgesSolve)
               end if

               block => block % next
            end do
            call iamas_timer_stop('atm_recover_large_step_variables')

!-------------------------------------------------------------------

            if (config_apply_lbcs) then

               ! First, (re)set the value of u and ru in the specified zone at the outermost edge (we will reset all for now).
               ! atm_recover_large_step_variables will not have set outermost edge velocities correctly.
               
               block => domain % blocklist
               do while (associated(block))

                  call iamas_pool_get_subpool(block % structs, 'state', state)
                  call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
                  call iamas_pool_get_subpool(block % structs, 'diag', diag)
                  call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
                  call iamas_pool_get_dimension(state, 'nEdgesSolve', nEdgesSolve)
                  call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
                  call iamas_pool_get_array(state, 'u', u, 2)
                  call iamas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)

                  allocate(ru_driving_values(nVertLevels,nEdges+1))

                  time_dyn_step = dt_dynamics*real(dynamics_substep-1) + rk_timestep(rk_step)

                  ru_driving_values(1:nVertLevels,1:nEdges+1) =  iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nEdges, 'u', time_dyn_step )
                  ! do this inline at present - it is simple enough
                  do iEdge = 1, nEdgesSolve
                     if(bdyMaskEdge(iEdge) > nRelaxZone) then
                        do k = 1, nVertLevels
                           u(k,iEdge) = ru_driving_values(k,iEdge)
                        end do
                     end if
                  end do

                  ru_driving_values(1:nVertLevels,1:nEdges+1) =  iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nEdges, 'ru', time_dyn_step )
                  call iamas_pool_get_array(diag, 'ru', u)
                  ! do this inline at present - it is simple enough
                  do iEdge = 1, nEdges
                     if(bdyMaskEdge(iEdge) > nRelaxZone) then
                        do k = 1, nVertLevels
                           u(k,iEdge) = ru_driving_values(k,iEdge)
                        end do
                     end if
                  end do
                  
                  if (iamas_les_debug_enabled) then
                     call iamas_pool_get_array(state, 'w', w, 2)
                     call iamas_pool_get_array(state, 'u', u, 2)
                     call iamas_les_debug_check_2d('after_bdy_reset_state_w', w, nVertLevels, nCells, 1, nCellsSolve)
                     call iamas_les_debug_check_2d('after_bdy_reset_state_u', u, nVertLevels, nEdges, 1, nEdgesSolve)
                  end if

                  block => block % next
               end do
               deallocate(ru_driving_values)

            end if  ! regional_iAMAS addition

!-------------------------------------------------------------------
            
            ! u
            !CR: SMALLER STENCIL?: call iamas_dmpar_exch_halo_field(block % state % time_levs(2) % state % u, (/ 3 /))
            call iamas_pool_get_subpool(domain % blocklist % structs, 'state', state)
            call iamas_pool_get_field(state, 'u', u_field, 2)
            call iamas_dmpar_exch_halo_field(u_field)

            ! scalar advection: RK3 scheme of Skamarock and Gassmann (2011). 
            ! PD or monotonicity constraints applied only on the final Runge-Kutta substep.

            if (config_scalar_advection .and. (.not. config_split_dynamics_transport) ) then

               block => domain % blocklist
               do while (associated(block))
                  call iamas_pool_get_subpool(block % structs, 'tend', tend)
                  call iamas_pool_get_subpool(block % structs, 'state', state)
                  call iamas_pool_get_subpool(block % structs, 'diag', diag)
                  call iamas_pool_get_subpool(block % structs, 'mesh', mesh)

                  call iamas_pool_get_dimension(mesh, 'nCells', nCells)
                  call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
                  call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
                  call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)
#ifdef DO_CHEMISTRY
                  if (trim(config_chem_opt) .ne. "no_chemistry") then
                      call iamas_pool_get_dimension(state, 'num_chem', num_chem)
                      num_tracers = num_chem + num_scalars
                  else
                      num_tracers = num_scalars
                  endif
#endif

                  call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

                  call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

                  allocate(scalar_old_arr(nVertLevels,nCells+1))
                  scalar_old_arr(:,nCells+1) = 0.0_RKIND
                  allocate(scalar_new_arr(nVertLevels,nCells+1))
                  scalar_new_arr(:,nCells+1) = 0.0_RKIND
#ifdef DO_CHEMISTRY
                  if (trim(config_chem_opt) .ne. "no_chemistry") then
                     allocate(chem_old_arr(nVertLevels,nCells+1))
                     chem_old_arr(:,nCells+1) = 0.0_RKIND
                     allocate(chem_new_arr(nVertLevels,nCells+1))
                     chem_new_arr(:,nCells+1) = 0.0_RKIND
                  endif
#endif
                  allocate(s_max_arr(nVertLevels,nCells+1))
                  s_max_arr(:,nCells+1) = 0.0_RKIND
                  allocate(s_min_arr(nVertLevels,nCells+1))
                  s_min_arr(:,nCells+1) = 0.0_RKIND
                  allocate(scale_array(nVertLevels,2,nCells+1))
                  scale_array(:,:,nCells+1) = 0.0_RKIND
                  allocate(flux_array(nVertLevels,nEdges+1))
                  flux_array(:,nEdges+1) = 0.0_RKIND
                  allocate(wdtn_arr(nVertLevels+1,nCells+1))
                  wdtn_arr(:,nCells+1) = 0.0_RKIND

                  if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_positive_definite)) then
                     allocate(horiz_flux_array_scalar(num_scalars,nVertLevels,nEdges+1))
                     horiz_flux_array_scalar(:,:,nEdges+1) = 0.0_RKIND
#ifdef DO_CHEMISTRY
                     if (trim(config_chem_opt) .ne. "no_chemistry") then
                        allocate(horiz_flux_array_chem(num_chem,nVertLevels,nEdges+1))
                        horiz_flux_array_chem(:,:,nEdges+1) = 0.0_RKIND
                     endif
#endif
                  else
                     allocate(flux_upwind_tmp_arr(nVertLevels,nEdges+1))
                     flux_upwind_tmp_arr(:,nEdges+1) = 0.0_RKIND
                     allocate(flux_tmp_arr(nVertLevels,nEdges+1))
                     flux_tmp_arr(:,nEdges+1) = 0.0_RKIND
                  end if

                  !
                  ! Note: The advance_scalars_mono routine can be used without limiting, and thus, encoiamasses 
                  !       the functionality of the advance_scalars routine; however, it is noticeably slower, 
                  !       so we use the advance_scalars routine for the first two RK substeps.
                  !
!$OMP PARALLEL DO
                  do thread=1,nThreads
                     if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_positive_definite)) then
                         call iamas_timer_start('atm_advance_for_scalars')
                         call atm_advance_scalars( tend, state, diag, mesh, block % configs, 'scalars', &
                                     num_scalars, nCells, nVertLevels, rk_timestep(rk_step), &
                                     cellThreadStart(thread), cellThreadEnd(thread), &
                                     vertexThreadStart(thread), vertexThreadEnd(thread), &
                                     edgeThreadStart(thread), edgeThreadEnd(thread), &
                                     cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                     vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                     edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                     horiz_flux_array_scalar, rk_step, config_time_integration_order, &
                                     advance_density=.false. )
                         call iamas_timer_stop('atm_advance_for_scalars')
#ifdef DO_CHEMISTRY
                        if (trim(config_chem_opt) .ne. "no_chemistry") then
                             call iamas_timer_start('atm_advance_for_chem')
                             call atm_advance_scalars( tend, state, diag, mesh, block % configs, 'chem', &
                                         num_chem, nCells, nVertLevels, rk_timestep(rk_step), &
                                         cellThreadStart(thread), cellThreadEnd(thread), &
                                         vertexThreadStart(thread), vertexThreadEnd(thread), &
                                         edgeThreadStart(thread), edgeThreadEnd(thread), &
                                         cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                         vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                         edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                         horiz_flux_array_chem, rk_step, config_time_integration_order, &
                                         advance_density=.false. )
                             call iamas_timer_stop('atm_advance_for_chem')
                        end if
#endif
                     else
                         block % domain = domain 
                         call iamas_timer_start('atm_advance_mono_for_scalars')
                         call atm_advance_scalars_mono( block, tend, state, diag, mesh, block % configs, 'scalars', &
                                 num_scalars, nCells, nEdges, nVertLevels, rk_timestep(rk_step), &
                                 cellThreadStart(thread), cellThreadEnd(thread), &
                                 vertexThreadStart(thread), vertexThreadEnd(thread), &
                                 edgeThreadStart(thread), edgeThreadEnd(thread), &
                                 cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                 vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                 edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                 scalar_old_arr,scalar_new_arr,s_max_arr,s_min_arr,wdtn_arr,scale_array,flux_array,flux_upwind_tmp_arr,flux_tmp_arr, &
                                 config_adv_mono_comm, &
                                 advance_density=.false.)
                         call iamas_timer_stop('atm_advance_mono_for_scalars')
#ifdef DO_CHEMISTRY
                        if (trim(config_chem_opt) .ne. "no_chemistry") then
                             call iamas_timer_start('atm_advance_mono_for_chem')
                             call atm_advance_scalars_mono( block, tend, state, diag, mesh, block % configs, 'chem', &
                                     num_chem, nCells, nEdges, nVertLevels, rk_timestep(rk_step), &
                                     cellThreadStart(thread), cellThreadEnd(thread), &
                                     vertexThreadStart(thread), vertexThreadEnd(thread), &
                                     edgeThreadStart(thread), edgeThreadEnd(thread), &
                                     cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                     vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                     edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                     chem_old_arr,chem_new_arr,s_max_arr,s_min_arr,wdtn_arr,scale_array,flux_array,flux_upwind_tmp_arr,flux_tmp_arr, &
                                     config_adv_mono_comm, &
                                     advance_density=.false.)
                             call iamas_timer_stop('atm_advance_mono_for_chem')
                        end if
#endif
                     end if
                     call iamas_les_enforce_tke_floor(state, block % configs, nVertLevels, &
                                                      cellThreadStart(thread), cellThreadEnd(thread))
                  end do
!$OMP END PARALLEL DO

                  deallocate(scalar_old_arr)
                  deallocate(scalar_new_arr)
#ifdef DO_CHEMISTRY
                  if (trim(config_chem_opt) .ne. "no_chemistry") then
                     deallocate(chem_old_arr)
                     deallocate(chem_new_arr)
                  endif
#endif
                  deallocate(s_max_arr)
                  deallocate(s_min_arr)
                  deallocate(scale_array)
                  deallocate(flux_array)
                  deallocate(wdtn_arr)

                  if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_positive_definite)) then
                     deallocate(horiz_flux_array_scalar)
#ifdef DO_CHEMISTRY
                     if (trim(config_chem_opt) .ne. "no_chemistry") then
                        deallocate(horiz_flux_array_chem)
                     endif
#endif
                  else
                     deallocate(flux_upwind_tmp_arr)
                     deallocate(flux_tmp_arr)
                  end if

                  block => block % next
               end do

               if (config_apply_lbcs) then  ! adjust boundary tendencies for regional_iAMAS scalar transport

                  call iamas_pool_get_field(state, 'scalars', scalars_field, 2)  ! need to fill halo for horizontal filter
                  call iamas_dmpar_exch_halo_field(scalars_field)

                  block => domain % blocklist
                  do while (associated(block))

                     call iamas_pool_get_subpool(block % structs, 'state', state)
                     call iamas_pool_get_subpool(block % structs, 'diag', diag)
                     call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
   
                     call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
                     call iamas_pool_get_dimension(mesh, 'nCells', nCells)
                     call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)
                     allocate(scalars_driving(num_scalars,nVertLevels,nCells+1))
                     scalars_driving = 0.0_RKIND


                     !  get the scalar values driving the regional boundary conditions
                     !
                     call iamas_pool_get_dimension(state, 'index_qv', index_qv)
                     call iamas_pool_get_dimension(state, 'index_qc', index_qc)
                     call iamas_pool_get_dimension(state, 'index_qr', index_qr)
                     call iamas_pool_get_dimension(state, 'index_qi', index_qi)
                     call iamas_pool_get_dimension(state, 'index_qs', index_qs)
                     call iamas_pool_get_dimension(state, 'index_qg', index_qg)  
                     call iamas_pool_get_dimension(state, 'index_nr', index_nr)
                     call iamas_pool_get_dimension(state, 'index_ni', index_ni)

                     call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

                     call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
                     call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
                     call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
                     call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

                     if (index_qv > 0) then
                        scalars_driving(index_qv,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qv', rk_timestep(rk_step) )
                     end if
                     if (index_qc > 0) then
                        scalars_driving(index_qc,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qc', rk_timestep(rk_step) )
                     end if
                     if (index_qr > 0) then
                        scalars_driving(index_qr,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qr', rk_timestep(rk_step) )
                     end if
                     if (index_qi > 0) then
                        scalars_driving(index_qi,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qi', rk_timestep(rk_step) )
                     end if
                     if (index_qs > 0) then
                        scalars_driving(index_qs,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qs', rk_timestep(rk_step) )
                     end if
                     if (index_qg > 0) then
                        scalars_driving(index_qg,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qg', rk_timestep(rk_step) )
                     end if
                     if (index_nr > 0) then
                        scalars_driving(index_nr,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'nr', rk_timestep(rk_step) )
                     end if
                     if (index_ni > 0) then
                        scalars_driving(index_ni,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'ni', rk_timestep(rk_step) )
                     end if
                     call iamas_les_prepare_lbc_tke_driving(state, block % configs, scalars_driving, &
                                                            nVertLevels, nCells)
                  
                     !$OMP PARALLEL DO
                     do thread=1,nThreads
                        call atm_bdy_adjust_scalars( state, diag, mesh, block % configs, scalars_driving, nVertLevels, dt, rk_timestep(rk_step), &
                                                     cellThreadStart(thread), cellThreadEnd(thread), &
                                                     cellSolveThreadStart(thread), cellSolveThreadEnd(thread) )
                        call iamas_les_apply_lbc_tke_minimum(state, mesh, block % configs, nVertLevels, &
                                                              cellThreadStart(thread), cellThreadEnd(thread))
                        call iamas_les_enforce_tke_floor(state, block % configs, nVertLevels, &
                                                        cellThreadStart(thread), cellThreadEnd(thread))
                     end do
                     !$OMP END PARALLEL DO

                     deallocate(scalars_driving)

                     block => block % next
                  end do

                  if (config_apply_lbcs) then
                       block => domain % blocklist
                       do while (associated(block))
                         call iamas_atm_apply_chem_lbcs(block, domain % clock)
                          block => block % next
                      end do
                    end if

               end if  ! regional_iAMAS addition

            end if

            call iamas_timer_start('atm_compute_solve_diagnostics')
            block => domain % blocklist
            do while (associated(block))
               call iamas_pool_get_subpool(block % structs, 'state', state)
               call iamas_pool_get_subpool(block % structs, 'diag', diag)
               call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
   
               call iamas_pool_get_dimension(state, 'nEdges', nEdges)
               call iamas_pool_get_dimension(state, 'nVertices', nVertices)
               call iamas_pool_get_dimension(state, 'nVertLevels', nVertLevels)

               call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

               call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)

               allocate(ke_vertex(nVertLevels,nVertices+1))
               ke_vertex(:,nVertices+1) = 0.0_RKIND
               allocate(ke_edge(nVertLevels,nEdges+1))
               ke_edge(:,nEdges+1) = 0.0_RKIND
   
!$OMP PARALLEL DO
               do thread=1,nThreads
                  call atm_compute_solve_diagnostics(dt, state, 2, diag, mesh, block % configs, &
                                                     cellThreadStart(thread), cellThreadEnd(thread), &
                                                     vertexThreadStart(thread), vertexThreadEnd(thread), &
                                                     edgeThreadStart(thread), edgeThreadEnd(thread), rk_step)
               end do
!$OMP END PARALLEL DO

               deallocate(ke_vertex)
               deallocate(ke_edge)

               block => block % next
            end do
            call iamas_timer_stop('atm_compute_solve_diagnostics')
            call iamas_timer_start('halo_after_diagnostics')


            ! w
            call iamas_pool_get_subpool(domain % blocklist % structs, 'state', state)
            call iamas_pool_get_field(state, 'w', w_field, 2)
            call iamas_dmpar_exch_halo_field(w_field)

            ! pv_edge
            call iamas_pool_get_subpool(domain % blocklist % structs, 'diag', diag)
            call iamas_pool_get_field(diag, 'pv_edge', pv_edge_field)
            call iamas_dmpar_exch_halo_field(pv_edge_field)

            ! rho_edge
            call iamas_pool_get_field(diag, 'rho_edge', rho_edge_field)
            call iamas_dmpar_exch_halo_field(rho_edge_field)

            ! scalars
            if (config_scalar_advection .and. (.not. config_split_dynamics_transport) ) then
               call iamas_pool_get_field(state, 'scalars', scalars_field, 2)
               call iamas_dmpar_exch_halo_field(scalars_field)
            end if

            ! set the zero-gradient condition on w for regional_iAMAS
            call iamas_timer_stop('halo_after_diagnostics')
            
            if ( config_apply_lbcs ) then  ! regional_iAMAS addition
              block => domain % blocklist
              do while (associated(block))

                call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
                call iamas_pool_get_subpool(block % structs, 'state', state)
                call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

                call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
                call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)
!$OMP PARALLEL DO
                do thread=1,nThreads
                   call atm_zero_gradient_w_bdy( state, mesh, &
                                                 cellSolveThreadStart(thread), cellSolveThreadEnd(thread) )
                end do
!$OMP END PARALLEL DO

                block => block % next
              end do

              ! w halo values needs resetting after regional boundary update
              call iamas_pool_get_subpool(domain % blocklist % structs, 'state', state)
              call iamas_pool_get_field(state, 'w', w_field, 2)
              call iamas_dmpar_exch_halo_field(w_field)

            end if ! end of regional_iAMAS addition 

         end do RK3_DYNAMICS

         if (dynamics_substep < dynamics_split) then
            call iamas_pool_get_subpool(domain % blocklist % structs, 'state', state)
            call iamas_pool_get_field(state, 'theta_m', theta_m_field, 2)

            call iamas_dmpar_exch_halo_field(theta_m_field)
            call iamas_dmpar_exch_halo_field(pressure_p_field)
            call iamas_dmpar_exch_halo_field(phi_p_field)
            call iamas_dmpar_exch_halo_field(rtheta_p_field)

            !
            ! Note: A halo exchange for 'exner' here as well as after the call
            ! to driver_microphysics() can substitute for the exchange at
            ! the beginning of each dynamics subcycle. Placing halo exchanges
            ! here and after microphysics may in future allow for aggregation of
            ! the 'exner' exchange with other exchanges.
            !
         end if

         !  dynamics-transport split, WCS 18 November 2014
         !  (1) time level 1 needs to be set to time level 2
         !  (2) need to accumulate ruAvg and wwAvg over the dynamics substeps, prepare for use in transport
         !  Notes:  physics tendencies for scalars should be OK coming out of dynamics

         call iamas_timer_start('atm_rk_dynamics_substep_finish')
         block => domain % blocklist
         do while (associated(block))
            call iamas_pool_get_subpool(block % structs, 'state', state)
            call iamas_pool_get_subpool(block % structs, 'diag', diag)

            call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

            call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
            call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

            call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
            call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

            call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
            call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

!$OMP PARALLEL DO
            do thread=1,nThreads
               call atm_rk_dynamics_substep_finish(state, diag, dynamics_substep, dynamics_split, &
                                                cellThreadStart(thread), cellThreadEnd(thread), &
                                                vertexThreadStart(thread), vertexThreadEnd(thread), &
                                                edgeThreadStart(thread), edgeThreadEnd(thread), &
                                                cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                                vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                                edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread))
            end do
!$OMP END PARALLEL DO

            block => block % next
         end do
         call iamas_timer_stop('atm_rk_dynamics_substep_finish')

      end do DYNAMICS_SUBSTEPS


      deallocate(qtot)  !  we are finished with these now
      deallocate(tend_rtheta_physics)
      deallocate(tend_rho_physics)
      deallocate(tend_ru_physics)

      !
      !  split transport, at present RK3
      !
      if (config_scalar_advection .and. config_split_dynamics_transport) then

         rk_timestep(1) = dt/3.
         rk_timestep(2) = dt/2.
         rk_timestep(3) = dt
         !  switch for 2nd order time integration for scalar transport
         if(config_time_integration_order == 2) rk_timestep(1) = dt/2.

         RK3_SPLIT_TRANSPORT : do rk_step = 1, 3  ! Runge-Kutta loop
 
            block => domain % blocklist
            do while (associated(block))
               call iamas_pool_get_subpool(block % structs, 'tend', tend)
               call iamas_pool_get_subpool(block % structs, 'state', state)
               call iamas_pool_get_subpool(block % structs, 'diag', diag)
               call iamas_pool_get_subpool(block % structs, 'mesh', mesh)

               call iamas_pool_get_dimension(mesh, 'nCells', nCells)
               call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
               call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
               call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)

#ifdef DO_CHEMISTRY
               if (trim(config_chem_opt) .ne. "no_chemistry") then
                  call iamas_pool_get_dimension(state, 'num_chem', num_chem)
                  num_tracers = num_chem + num_scalars
               else
                  num_tracers = num_scalars
               end if
#endif

               call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

               call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadStart', edgeThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeThreadEnd', edgeThreadEnd)
               call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadStart', edgeSolveThreadStart)
               call iamas_pool_get_dimension(block % dimensions, 'edgeSolveThreadEnd', edgeSolveThreadEnd)

               if (config_trans_scalar_rk_option < 0 .or. &
                   config_trans_scalar_rk_option > 1) then
                   call iamas_log_write('Error: config_trans_scalar_rk_option should be 0 or 1', messageType=iAMAS_LOG_CRIT)
               endif
               if (config_trans_scalar_rk_option == 0) then
                   allocate(scalar_old_arr(nVertLevels,nCells+1))
                   scalar_old_arr(:,nCells+1) = 0.0_RKIND
                   allocate(scalar_new_arr(nVertLevels,nCells+1))
                   scalar_new_arr(:,nCells+1) = 0.0_RKIND
               end if
#ifdef DO_CHEMISTRY
               if (config_trans_chem_rk_option < 0 .or. &
                   config_trans_chem_rk_option > 1) then
                   call iamas_log_write('Error: config_trans_chem_rk_option should be 0 or 1', messageType=iAMAS_LOG_CRIT)
               endif
               if (trim(config_chem_opt) .ne. "no_chemistry" .and. &
                   config_trans_chem_rk_option == 0) then
                   allocate(chem_old_arr(nVertLevels,nCells+1))
                   chem_old_arr(:,nCells+1) = 0.0_RKIND
                   allocate(chem_new_arr(nVertLevels,nCells+1))
                   chem_new_arr(:,nCells+1) = 0.0_RKIND
               end if
#endif

#ifdef DO_CHEMISTRY
               if (config_trans_scalar_rk_option == 0 .or. &
                   config_trans_chem_rk_option == 0) then
#else
               if (config_trans_scalar_rk_option == 0) then
#endif
                   allocate(s_max_arr(nVertLevels,nCells+1))
                   s_max_arr(:,nCells+1) = 0.0_RKIND
                   allocate(s_min_arr(nVertLevels,nCells+1))
                   s_min_arr(:,nCells+1) = 0.0_RKIND
                   allocate(scale_array(nVertLevels,2,nCells+1))
                   scale_array(:,:,nCells+1) = 0.0_RKIND
                   allocate(flux_array(nVertLevels,nEdges+1))
                   flux_array(:,nEdges+1) = 0.0_RKIND
                   allocate(wdtn_arr(nVertLevels+1,nCells+1))
                   wdtn_arr(:,nCells+1) = 0.0_RKIND
                   allocate(rho_zz_int(nVertLevels,nCells+1))
                   rho_zz_int(:,nCells+1) = 0.0_RKIND
               endif

               if (config_trans_scalar_rk_option == 0) then
                   allocate(scalar_tend_array(num_scalars,nVertLevels,nCells+1))
                   scalar_tend_array(:,:,nCells+1) = 0.0_RKIND
               endif
#ifdef DO_CHEMISTRY
               if (trim(config_chem_opt) .ne. "no_chemistry" .and. &
                  config_trans_chem_rk_option == 0) then
                  allocate(chem_tend_array(num_chem,nVertLevels,nCells+1))
                  chem_tend_array(:,:,nCells+1) = 0.0_RKIND
               endif
#endif

               if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_positive_definite)) then
                  allocate(horiz_flux_array_scalar(num_scalars,nVertLevels,nEdges+1))
                  horiz_flux_array_scalar(:,:,nEdges+1) = 0.0_RKIND
#ifdef DO_CHEMISTRY
                  if (trim(config_chem_opt) .ne. "no_chemistry") then
                     if (config_trans_chem_rk_option == 0 .or. &
                         config_trans_chem_rk_option == 1) then
                         allocate(horiz_flux_array_chem(num_chem,nVertLevels,nEdges+1))
                         horiz_flux_array_chem(:,:,nEdges+1) = 0.0_RKIND
                     endif
                  endif
#endif
               else
                  allocate(flux_upwind_tmp_arr(nVertLevels,nEdges+1))
                  flux_upwind_tmp_arr(:,nEdges+1) = 0.0_RKIND
                  allocate(flux_tmp_arr(nVertLevels,nEdges+1))
                  flux_tmp_arr(:,nEdges+1) = 0.0_RKIND
               end if

               !
               ! Note: The advance_scalars_mono routine can be used without limiting, and thus, encoiamasses 
               !       the functionality of the advance_scalars routine; however, it is noticeably slower, 
               !       so we use the advance_scalars routine for the first two RK substeps.
               !

               !  The latest version of atm_advance_scalars does not need the arrays scalar_tend_array or rho_zz_int
               !  We can remove scalar_tend_array????  WCS 20160921
!$OMP PARALLEL DO
               do thread=1,nThreads
                  if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_positive_definite)) then
                        if (config_trans_scalar_rk_option == 0) then
                            call iamas_timer_start('atm_advance_for_scalars')
                            call atm_advance_scalars( tend, state, diag, mesh, block % configs, 'scalars', &
                                    num_scalars, nCells, nVertLevels, rk_timestep(rk_step), &
                                    cellThreadStart(thread), cellThreadEnd(thread), &
                                    vertexThreadStart(thread), vertexThreadEnd(thread), &
                                    edgeThreadStart(thread), edgeThreadEnd(thread), &
                                    cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                    vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                    edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                    horiz_flux_array_scalar, rk_step, config_time_integration_order, &
                                    advance_density=.true., scalar_tend=scalar_tend_array, rho_zz_int=rho_zz_int )
                            call iamas_timer_stop('atm_advance_for_scalars')
                        else if (config_trans_scalar_rk_option == 1) then
                            weight_old = merge(1.0_RKIND, 0.5_RKIND, rk_step == 1)
                            weight_new = merge(0.0_RKIND, 0.5_RKIND, rk_step == 1)
                            weight_flux = merge(1.0_RKIND, 0.5_RKIND, rk_step == 1)
                            call iamas_timer_start('atm_advance_tvd-ffsl_scalar')
                            call atm_advance_scalars_tvd_ffsl( tend, state, diag, mesh, block % configs, 'scalars', &
                                        num_scalars, nCells, nVertLevels, dt, &
                                        weight_old, weight_new, weight_flux, &
                                        cellThreadStart(thread), cellThreadEnd(thread), &
                                        vertexThreadStart(thread), vertexThreadEnd(thread), &
                                        edgeThreadStart(thread), edgeThreadEnd(thread), &
                                        cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                        vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                        edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                        horiz_flux_array_scalar)
                            call iamas_timer_stop('atm_advance_tvd-ffsl_scalar')
                        endif
#ifdef DO_CHEMISTRY
                        if (trim(config_chem_opt) .ne. "no_chemistry") then
                            if (config_trans_chem_rk_option == 0) then
                                call iamas_timer_start('atm_advance_for_chem')
                                call atm_advance_scalars( tend, state, diag, mesh, block % configs, 'chem', &
                                        num_chem, nCells, nVertLevels, rk_timestep(rk_step), &
                                        cellThreadStart(thread), cellThreadEnd(thread), &
                                        vertexThreadStart(thread), vertexThreadEnd(thread), &
                                        edgeThreadStart(thread), edgeThreadEnd(thread), &
                                        cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                        vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                        edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                        horiz_flux_array_chem, rk_step, config_time_integration_order, &
                                        advance_density=.true., scalar_tend=chem_tend_array, rho_zz_int=rho_zz_int )
                                call iamas_timer_stop('atm_advance_for_chem')
                            else if (config_trans_chem_rk_option == 1) then
                                weight_old = merge(1.0_RKIND, 0.5_RKIND, rk_step == 1)
                                weight_new = merge(0.0_RKIND, 0.5_RKIND, rk_step == 1)
                                weight_flux = merge(1.0_RKIND, 0.5_RKIND, rk_step == 1)
                                call iamas_timer_start('atm_advance_tvd-ffsl_chem')
                                call atm_advance_scalars_tvd_ffsl( tend, state, diag, mesh, block % configs, 'chem', &
                                        num_chem, nCells, nVertLevels, dt, &
                                        weight_old, weight_new, weight_flux, &
                                        cellThreadStart(thread), cellThreadEnd(thread), &
                                        vertexThreadStart(thread), vertexThreadEnd(thread), &
                                        edgeThreadStart(thread), edgeThreadEnd(thread), &
                                        cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                        vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                        edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                        horiz_flux_array_chem)
                                call iamas_timer_stop('atm_advance_tvd-ffsl_chem')
                            end if
                        end if
#endif
                  else
                        block % domain = domain 
                        if (config_trans_scalar_rk_option == 0) then
                            call iamas_timer_start('atm_advance_mono_for_scalars')
                            call atm_advance_scalars_mono( block, tend, state, diag, mesh, block % configs, 'scalars', &
                                    num_scalars, nCells, nEdges, nVertLevels, rk_timestep(rk_step), &
                                    cellThreadStart(thread), cellThreadEnd(thread), &
                                    vertexThreadStart(thread), vertexThreadEnd(thread), &
                                    edgeThreadStart(thread), edgeThreadEnd(thread), &
                                    cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                    vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                    edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                    scalar_old_arr,scalar_new_arr,s_max_arr,s_min_arr,wdtn_arr,scale_array,flux_array,flux_upwind_tmp_arr,flux_tmp_arr, &
                                    config_adv_mono_comm, &
                                    advance_density=.true., rho_zz_int=rho_zz_int)
                            call iamas_timer_stop('atm_advance_mono_for_scalars')
                        end if
#ifdef DO_CHEMISTRY
                        if (trim(config_chem_opt) .ne. "no_chemistry" .and. &
                            config_trans_chem_rk_option == 0) then
                            call iamas_timer_start('atm_advance_mono_for_chem')
                            call atm_advance_scalars_mono( block, tend, state, diag, mesh, block % configs, 'chem', &
                                    num_chem, nCells, nEdges, nVertLevels, rk_timestep(rk_step), &
                                    cellThreadStart(thread), cellThreadEnd(thread), &
                                    vertexThreadStart(thread), vertexThreadEnd(thread), &
                                    edgeThreadStart(thread), edgeThreadEnd(thread), &
                                    cellSolveThreadStart(thread), cellSolveThreadEnd(thread), &
                                    vertexSolveThreadStart(thread), vertexSolveThreadEnd(thread), &
                                    edgeSolveThreadStart(thread), edgeSolveThreadEnd(thread), &
                                    chem_old_arr,chem_new_arr,s_max_arr,s_min_arr,wdtn_arr,scale_array,flux_array,flux_upwind_tmp_arr,flux_tmp_arr, &
                                    config_adv_mono_comm, &
                                    advance_density=.true., rho_zz_int=rho_zz_int)
                            call iamas_timer_stop('atm_advance_mono_for_chem')
                        end if
#endif

                  end if
                  call iamas_les_enforce_tke_floor(state, block % configs, nVertLevels, &
                                                   cellThreadStart(thread), cellThreadEnd(thread))
               end do
!$OMP END PARALLEL DO

               if (config_trans_scalar_rk_option == 0) then
                   deallocate(scalar_old_arr)
                   deallocate(scalar_new_arr)
                   deallocate(scalar_tend_array)
               endif
#ifdef DO_CHEMISTRY
               if (config_trans_scalar_rk_option == 0 .or. &
                   config_trans_chem_rk_option == 0) then
#else
               if (config_trans_scalar_rk_option == 0) then
#endif
                   deallocate(s_max_arr)
                   deallocate(s_min_arr)
                   deallocate(scale_array)
                   deallocate(flux_array)
                   deallocate(wdtn_arr)
                   deallocate(rho_zz_int)
               endif

#ifdef DO_CHEMISTRY
               if (trim(config_chem_opt) .ne. "no_chemistry" .and. &
                   config_trans_chem_rk_option == 0) then
                   deallocate(chem_old_arr)
                   deallocate(chem_new_arr)
                   deallocate(chem_tend_array)
               endif
#endif

               if (rk_step < 3 .or. (.not. config_monotonic .and. .not. config_positive_definite)) then
                  deallocate(horiz_flux_array_scalar)
#ifdef DO_CHEMISTRY
                  if (trim(config_chem_opt) .ne. "no_chemistry") then
                     if (config_trans_chem_rk_option == 0 .or. &
                         config_trans_chem_rk_option == 1) then
                         deallocate(horiz_flux_array_chem)
                     endif
                  endif
#endif
               else
                  deallocate(flux_upwind_tmp_arr)
                  deallocate(flux_tmp_arr)
               end if
               block => block % next
            end do

!------------------------------------------------------------------------------------------------------------------------

            if (config_apply_lbcs) then  ! adjust boundary tendencies for regional_iAMAS scalar transport

               call iamas_pool_get_field(state, 'scalars', scalars_field, 2)  ! need to fill halo for horizontal filter
               call iamas_dmpar_exch_halo_field(scalars_field)

               block => domain % blocklist
               do while (associated(block))

                  call iamas_pool_get_subpool(block % structs, 'state', state)
                  call iamas_pool_get_subpool(block % structs, 'diag', diag)
                  call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
   
                  call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
                  call iamas_pool_get_dimension(mesh, 'nCells', nCells)
                  call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)
                  allocate(scalars_driving(num_scalars,nVertLevels,nCells+1))
                  scalars_driving = 0.0_RKIND


                  !  get the scalar values driving the regional boundary conditions
                  !
                  call iamas_pool_get_dimension(state, 'index_qv', index_qv)
                  call iamas_pool_get_dimension(state, 'index_qc', index_qc)
                  call iamas_pool_get_dimension(state, 'index_qr', index_qr)
                  call iamas_pool_get_dimension(state, 'index_qi', index_qi)
                  call iamas_pool_get_dimension(state, 'index_qs', index_qs)
                  call iamas_pool_get_dimension(state, 'index_qg', index_qg)  
                  call iamas_pool_get_dimension(state, 'index_nr', index_nr)
                  call iamas_pool_get_dimension(state, 'index_ni', index_ni)

                  call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
                  call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

                  if (index_qv > 0) then
                     scalars_driving(index_qv,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qv', rk_timestep(rk_step) )
                  end if
                  if (index_qc > 0) then
                     scalars_driving(index_qc,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qc', rk_timestep(rk_step) )
                  end if
                  if (index_qr > 0) then
                     scalars_driving(index_qr,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qr', rk_timestep(rk_step) )
                  end if
                  if (index_qi > 0) then
                     scalars_driving(index_qi,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qi', rk_timestep(rk_step) )
                  end if
                  if (index_qs > 0) then
                     scalars_driving(index_qs,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qs', rk_timestep(rk_step) )
                  end if
                  if (index_qg > 0) then
                     scalars_driving(index_qg,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qg', rk_timestep(rk_step) )
                  end if
                  if (index_nr > 0) then
                     scalars_driving(index_nr,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'nr', rk_timestep(rk_step) )
                  end if
                  if (index_ni > 0) then
                     scalars_driving(index_ni,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'ni', rk_timestep(rk_step) )
                  end if
                  call iamas_les_prepare_lbc_tke_driving(state, block % configs, scalars_driving, &
                                                         nVertLevels, nCells)
                  
!$OMP PARALLEL DO
                  do thread=1,nThreads
                     call atm_bdy_adjust_scalars( state, diag, mesh, block % configs, scalars_driving, nVertLevels, dt, rk_timestep(rk_step), &
                                                  cellThreadStart(thread), cellThreadEnd(thread), &
                                                  cellSolveThreadStart(thread), cellSolveThreadEnd(thread) )
                     call iamas_les_apply_lbc_tke_minimum(state, mesh, block % configs, nVertLevels, &
                                                           cellThreadStart(thread), cellThreadEnd(thread))
                     call iamas_les_enforce_tke_floor(state, block % configs, nVertLevels, &
                                                     cellThreadStart(thread), cellThreadEnd(thread))
                  end do
!$OMP END PARALLEL DO

                  deallocate(scalars_driving)

                  block => block % next
               end do

            if (config_apply_lbcs) then
                 block => domain % blocklist
                 do while (associated(block))
                    call iamas_atm_apply_chem_lbcs(block, domain % clock)
                   block => block % next
                 end do
              end if

            end if  ! regional_iAMAS addition

!------------------------------------------------------------------------------------------------------------------------

            if (rk_step < 3) then
               call iamas_pool_get_field(state, 'scalars', scalars_field, 2)
               call iamas_dmpar_exch_halo_field(scalars_field)
#ifdef DO_CHEMISTRY
               if (trim(config_chem_opt) .ne. "no_chemistry" .and. &
                   (config_trans_chem_rk_option == 0 .or. (config_trans_chem_rk_option == 1 .and. rk_step == 1))) then
                   call iamas_pool_get_field(state, 'chem', chem_field, 2)
                   call iamas_dmpar_exch_halo_field(chem_field)
               end if
#endif
            end if

         end do RK3_SPLIT_TRANSPORT
      end if

      !
      ! reconstruct full velocity vectors at cell centers:
      !
      block => domain % blocklist
      do while (associated(block))
         call iamas_pool_get_subpool(block % structs, 'state', state)
         call iamas_pool_get_subpool(block % structs, 'diag', diag)
         call iamas_pool_get_subpool(block % structs, 'mesh', mesh)

         call iamas_pool_get_array(state, 'u', u, 2)
         call iamas_pool_get_array(diag, 'uReconstructX', uReconstructX)
         call iamas_pool_get_array(diag, 'uReconstructY', uReconstructY)
         call iamas_pool_get_array(diag, 'uReconstructZ', uReconstructZ)
         call iamas_pool_get_array(diag, 'uReconstructZonal', uReconstructZonal)
         call iamas_pool_get_array(diag, 'uReconstructMeridional', uReconstructMeridional)

         call iamas_reconstruct(mesh, u,                &
                               uReconstructX,          &
                               uReconstructY,          &
                               uReconstructZ,          &
                               uReconstructZonal,      &
                               uReconstructMeridional  &
                              )

         block => block % next
      end do

      !
      ! call to parameterizations of cloud microphysics. calculation of the tendency of water vapor to horizontal and
      ! vertical advection needed for the Tiedtke parameterization of convection.
      !

      !jwfeng:simply set to zero negative mixing ratios of different chem species (for now):
#ifdef DO_CHEMISTRY
      if (trim(config_chem_opt) .ne. "no_chemistry") then
         call iamas_pool_get_array(state, 'chem', chem_2, 2)
         where ( chem_2(:,:,:) < 0.0)  &
                 chem_2(:,:,:) = 0.0
      endif
#endif
#ifdef DO_PHYSICS
      block => domain % blocklist
      do while(associated(block))

         call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
         call iamas_pool_get_subpool(block % structs, 'state', state)
         call iamas_pool_get_subpool(block % structs, 'diag', diag)
         call iamas_pool_get_subpool(block % structs, 'diag_physics', diag_physics)
         call iamas_pool_get_subpool(block % structs, 'tend_physics', tend_physics)
         call iamas_pool_get_subpool(block % structs, 'tend', tend)
         call iamas_pool_get_array(state, 'scalars', scalars_1, 1)
         call iamas_pool_get_array(state, 'scalars', scalars_2, 2)
         call iamas_pool_get_dimension(state, 'index_qv', index_qv)

         call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

         call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
         call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

         if(config_convection_scheme == 'cu_grell_freitas'          .or. &
            config_convection_scheme == 'cu_tiedtke'                .or. &
            config_convection_scheme == 'cu_ntiedtke') then

            call iamas_pool_get_array(tend_physics, 'rqvdynten', rqvdynten)

            !NOTE: The calculation of the tendency due to horizontal and vertical advection for the water vapor mixing ratio
            !requires that the subroutine atm_advance_scalars_mono was called on the third Runge Kutta step, so that a halo
            !update for the scalars at time_levs(1) is applied. A halo update for the scalars at time_levs(2) is done above. 
            if (config_monotonic) then
               rqvdynten(:,:) = ( scalars_2(index_qv,:,:) - scalars_1(index_qv,:,:) ) / config_dt
            else
               rqvdynten(:,:) = 0._RKIND
            end if
         end if

         !simply set to zero negative mixing ratios of different water species (for now):
         where ( scalars_2(:,:,:) < 0.0)  &
            scalars_2(:,:,:) = 0.0
         
         !call microphysics schemes:
         if (trim(config_microp_scheme) /= 'off')  then
            call iamas_timer_start('microphysics')
            if(debug_on) call iamas_log_write("calling driver microphysic")
!$OMP PARALLEL DO
            do thread=1,nThreads
               !czhao add clock
               call driver_microphysics (domain%clock, block % configs, mesh, state, 2, diag, diag_physics, tend,tend_physics, itimestep, &
                                          cellSolveThreadStart(thread), cellSolveThreadEnd(thread))
            end do
!$OMP END PARALLEL DO
            if(debug_on) call iamas_log_write("calling driver microphysic success")
            call iamas_timer_stop('microphysics')
         end if
         block => block % next
      end do

      !
      ! Note: A halo exchange for 'exner' here as well as at the end of
      ! the first (n-1) dynamics subcycles can substitute for the exchange at
      ! the beginning of each dynamics subcycle. Placing halo exchanges here
      ! and at the end of dynamics subcycles may in future allow for aggregation
      ! of the 'exner' exchange with other exchanges.
      !
#endif

      if (config_apply_lbcs) then  ! reset boundary values of rtheta in the specified zone - microphysics has messed with them

         block => domain % blocklist
         do while (associated(block))
            call iamas_pool_get_subpool(block % structs, 'state', state)
            call iamas_pool_get_subpool(block % structs, 'diag', diag)
            call iamas_pool_get_subpool(block % structs, 'mesh', mesh)

            call iamas_pool_get_dimension(mesh, 'nCells', nCells)
            call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
            call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

            call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
            call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

            allocate(rt_driving_values(nVertLevels,nCells+1))
            allocate(rho_driving_values(nVertLevels,nCells+1))
            time_dyn_step = dt  ! end of full timestep values

            rt_driving_values(1:nVertLevels,1:nCells+1) =  iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'rtheta_m', time_dyn_step )
            rho_driving_values(1:nVertLevels,1:nCells+1) =  iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'rho_zz', time_dyn_step )

!$OMP PARALLEL DO
            do thread=1,nThreads
               call atm_bdy_reset_speczone_values( state, diag, mesh, nVertLevels, &
                                                   rt_driving_values, rho_driving_values,                        &
                                                   cellThreadStart(thread), cellThreadEnd(thread),               &
                                                   cellSolveThreadStart(thread), cellSolveThreadEnd(thread) )
            end do
!$OMP END PARALLEL DO

            deallocate(rt_driving_values)
            deallocate(rho_driving_values)
            block => block % next

         end do

      end if  ! regional_iAMAS addition

      if (config_apply_lbcs) then  ! adjust boundary values for regional_iAMAS scalar transport

         call iamas_pool_get_field(state, 'scalars', scalars_field, 2)  ! need to fill halo for horizontal filter
         call iamas_dmpar_exch_halo_field(scalars_field)

         block => domain % blocklist
         do while (associated(block))

            call iamas_pool_get_subpool(block % structs, 'state', state)
            call iamas_pool_get_subpool(block % structs, 'mesh', mesh)
   
            call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
            call iamas_pool_get_dimension(mesh, 'nCells', nCells)
            call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)
            allocate(scalars_driving(num_scalars,nVertLevels,nCells+1))
            scalars_driving = 0.0_RKIND


            !  get the scalar values driving the regional boundary conditions
            !
            call iamas_pool_get_dimension(state, 'index_qv', index_qv)
            call iamas_pool_get_dimension(state, 'index_qc', index_qc)
            call iamas_pool_get_dimension(state, 'index_qr', index_qr)
            call iamas_pool_get_dimension(state, 'index_qi', index_qi)
            call iamas_pool_get_dimension(state, 'index_qs', index_qs)
            call iamas_pool_get_dimension(state, 'index_qg', index_qg)  
            call iamas_pool_get_dimension(state, 'index_nr', index_nr)
            call iamas_pool_get_dimension(state, 'index_ni', index_ni)

            call iamas_pool_get_dimension(block % dimensions, 'nThreads', nThreads)

            call iamas_pool_get_dimension(block % dimensions, 'cellThreadStart', cellThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'cellThreadEnd', cellThreadEnd)
            call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadStart', cellSolveThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'cellSolveThreadEnd', cellSolveThreadEnd)

            call iamas_pool_get_dimension(block % dimensions, 'vertexThreadStart', vertexThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'vertexThreadEnd', vertexThreadEnd)
            call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadStart', vertexSolveThreadStart)
            call iamas_pool_get_dimension(block % dimensions, 'vertexSolveThreadEnd', vertexSolveThreadEnd)

            if (index_qv > 0) then
               scalars_driving(index_qv,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qv', dt )
            end if
            if (index_qc > 0) then
               scalars_driving(index_qc,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qc', dt )
            end if
            if (index_qr > 0) then
               scalars_driving(index_qr,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qr', dt )
            end if
            if (index_qi > 0) then
               scalars_driving(index_qi,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qi', dt )
            end if
            if (index_qs > 0) then
               scalars_driving(index_qs,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qs', dt )
            end if
            if (index_qg > 0) then
               scalars_driving(index_qg,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'qg', dt )
            end if
            if (index_nr > 0) then
               scalars_driving(index_nr,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'nr', dt )
            end if
            if (index_ni > 0) then
               scalars_driving(index_ni,1:nVertLevels,1:nCells+1) = iamas_atm_get_bdy_state( clock, domain % blocklist, nVertLevels, nCells, 'ni', dt )
            end if
            call iamas_les_prepare_lbc_tke_driving(state, block % configs, scalars_driving, &
                                                   nVertLevels, nCells)
      
!$OMP PARALLEL DO
            do thread=1,nThreads
               call atm_bdy_set_scalars( state, mesh, scalars_driving, nVertLevels, &
                                         cellThreadStart(thread), cellThreadEnd(thread), &
                                         cellSolveThreadStart(thread), cellSolveThreadEnd(thread) )
               call iamas_les_apply_lbc_tke_minimum(state, mesh, block % configs, nVertLevels, &
                                                    cellThreadStart(thread), cellThreadEnd(thread))
               call iamas_les_enforce_tke_floor(state, block % configs, nVertLevels, &
                                                cellThreadStart(thread), cellThreadEnd(thread))
            end do
!$OMP END PARALLEL DO

            deallocate(scalars_driving)

            block => block % next
         end do

      end if  ! regional_iAMAS addition

      call summarize_timestep(domain)

   end subroutine atm_srk3


   subroutine atm_rk_integration_setup(config_chem_opt, state, diag, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

      implicit none

      character (len=StrKIND), intent(in) :: config_chem_opt
      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(inout) :: diag
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd

      real (kind=RKIND), dimension(:,:), pointer :: ru
      real (kind=RKIND), dimension(:,:), pointer :: ru_save
      real (kind=RKIND), dimension(:,:), pointer :: rw
      real (kind=RKIND), dimension(:,:), pointer :: rw_save
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_p
      real (kind=RKIND), dimension(:,:), pointer :: rho_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_old_split

      real (kind=RKIND), dimension(:,:), pointer :: u_1, u_2
      real (kind=RKIND), dimension(:,:), pointer :: w_1, w_2
      real (kind=RKIND), dimension(:,:), pointer :: theta_m_1, theta_m_2
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_1, rho_zz_2
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_1, scalars_2
#ifdef DO_CHEMISTRY
      real (kind=RKIND), dimension(:,:,:), pointer :: chem_1, chem_2
#endif
      call iamas_pool_get_array(diag, 'ru', ru)
      call iamas_pool_get_array(diag, 'ru_save', ru_save)
      call iamas_pool_get_array(diag, 'rw', rw)
      call iamas_pool_get_array(diag, 'rw_save', rw_save)
      call iamas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call iamas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      call iamas_pool_get_array(diag, 'rho_p', rho_p)
      call iamas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      call iamas_pool_get_array(diag, 'rho_zz_old_split', rho_zz_old_split)

      call iamas_pool_get_array(state, 'u', u_1, 1)
      call iamas_pool_get_array(state, 'u', u_2, 2)
      call iamas_pool_get_array(state, 'w', w_1, 1)
      call iamas_pool_get_array(state, 'w', w_2, 2)
      call iamas_pool_get_array(state, 'theta_m', theta_m_1, 1)
      call iamas_pool_get_array(state, 'theta_m', theta_m_2, 2)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz_1, 1)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz_2, 2)
      call iamas_pool_get_array(state, 'scalars', scalars_1, 1)
      call iamas_pool_get_array(state, 'scalars', scalars_2, 2)
#ifdef DO_CHEMISTRY
      if (trim(config_chem_opt) .ne. "no_chemistry") then
         call iamas_pool_get_array(state, 'chem', chem_1, 1)
         call iamas_pool_get_array(state, 'chem', chem_2, 2)
      endif
#endif


      ru_save(:,edgeStart:edgeEnd) = ru(:,edgeStart:edgeEnd)
      rw_save(:,cellStart:cellEnd) = rw(:,cellStart:cellEnd)
      rtheta_p_save(:,cellStart:cellEnd) = rtheta_p(:,cellStart:cellEnd)
      rho_p_save(:,cellStart:cellEnd) = rho_p(:,cellStart:cellEnd)

      u_2(:,edgeStart:edgeEnd) = u_1(:,edgeStart:edgeEnd)
      w_2(:,cellStart:cellEnd) = w_1(:,cellStart:cellEnd)
      theta_m_2(:,cellStart:cellEnd) = theta_m_1(:,cellStart:cellEnd)
      rho_zz_2(:,cellStart:cellEnd) = rho_zz_1(:,cellStart:cellEnd)
      rho_zz_old_split(:,cellStart:cellEnd) =  rho_zz_1(:,cellStart:cellEnd)
      scalars_2(:,:,cellStart:cellEnd) = scalars_1(:,:,cellStart:cellEnd)
#ifdef DO_CHEMISTRY
      if (trim(config_chem_opt) .ne. "no_chemistry") then
         chem_2(:,:,cellStart:cellEnd) = chem_1(:,:,cellStart:cellEnd)
      endif
#endif

   end subroutine atm_rk_integration_setup


   subroutine atm_compute_moist_coefficients( dims, state, diag, mesh, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

      ! the moist coefficients cqu and cqw serve to transform the inverse dry density (1/rho_d) 
      ! into the inverse full (moist) density (1/rho_m).

      implicit none

      type (iamas_pool_type), intent(in) :: dims
      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(inout) :: diag
      type (iamas_pool_type), intent(inout) :: mesh
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd

      integer :: iEdge, iCell, k, cell1, cell2, iq
      integer, pointer :: nCells, nEdges, nVertLevels, nCellsSolve
      real (kind=RKIND) :: qtotal
      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, pointer :: moist_start, moist_end
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars
      real (kind=RKIND), dimension(:,:), pointer :: cqw
      real (kind=RKIND), dimension(:,:), pointer :: cqu

      call iamas_pool_get_dimension(dims, 'nCells', nCells)
      call iamas_pool_get_dimension(dims, 'nEdges', nEdges)
      call iamas_pool_get_dimension(dims, 'nVertLevels', nVertLevels)
      call iamas_pool_get_dimension(dims, 'nCellsSolve', nCellsSolve)
      call iamas_pool_get_dimension(state, 'moist_start', moist_start)
      call iamas_pool_get_dimension(state, 'moist_end', moist_end)

      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(state, 'scalars', scalars, 2)
      call iamas_pool_get_array(diag, 'cqw', cqw)
      call iamas_pool_get_array(diag, 'cqu', cqu)

!      do iCell = cellSolveStart,cellSolveEnd
      do iCell = cellStart,cellEnd
         qtot(1:nVertLevels,iCell) = 0.0
         do k = 1,nVertLevels
            do iq = moist_start, moist_end
               qtot(k,iCell) = qtot(k,iCell) + scalars(iq, k, iCell)
            end do
         end do
      end do    

!      do iCell = cellSolveStart,cellSolveEnd
      do iCell = cellStart,cellEnd
         do k = 2, nVertLevels
            qtotal = 0.5*(qtot(k,iCell)+qtot(k-1,iCell))
            cqw(k,iCell) = 1.0 / (1.0 + qtotal)
         end do
      end do

!  would need to compute qtot for all cells and an openmp barrier to use qtot below.

      do iEdge = edgeStart,edgeEnd
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then
            do k = 1, nVertLevels
               qtotal = 0.0
               do iq = moist_start, moist_end
                  qtotal = qtotal + 0.5 * ( scalars(iq, k, cell1) + scalars(iq, k, cell2) )
               end do
               cqu(k,iEdge) = 1.0 / (1.0 + qtotal)
            end do
         end if
      end do

   end subroutine atm_compute_moist_coefficients


   subroutine atm_compute_vert_imp_coefs(state, mesh, diag, configs, nVertLevels, dts, &
                                   cellStart, cellEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Compute coefficients for vertically implicit gravity-wave/acoustic computations
   !
   ! Input: state - current model state
   !        mesh - grid metadata
   !
   ! Output: diag - cofrz, cofwr, cofwz, coftz, cofwt, a, alpha and gamma
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      implicit none

      type (iamas_pool_type), intent(in)    :: state
      type (iamas_pool_type), intent(in)    :: mesh
      type (iamas_pool_type), intent(inout) :: diag
      type (iamas_pool_type), intent(in)    :: configs
      integer, intent(in)                  :: nVertLevels          ! for allocating stack variables
      real (kind=RKIND), intent(in)        :: dts
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd


      real (kind=RKIND), dimension(:,:), pointer :: zz, cqw, p, t, rb, rtb, pb, rt, epssm
      real (kind=RKIND), dimension(:,:), pointer :: cofwr, cofwz, coftz, cofwt, a_tri, alpha_tri, gamma_tri
      real (kind=RKIND), dimension(:), pointer :: cofrz, rdzw, fzm, fzp, rdzu
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars

      ! real (kind=RKIND), pointer :: epssm

      integer, pointer :: nCells, moist_start, moist_end


      ! call iamas_pool_get_config(configs, 'config_epssm', epssm)

      call iamas_pool_get_array(mesh, 'rdzu', rdzu)
      call iamas_pool_get_array(mesh, 'rdzw', rdzw)
      call iamas_pool_get_array(mesh, 'fzm', fzm)
      call iamas_pool_get_array(mesh, 'fzp', fzp)
      call iamas_pool_get_array(mesh, 'zz', zz)
      call iamas_pool_get_array(mesh, 'epssm_adj', epssm) ! jwfeng: Adjusted epssm

      call iamas_pool_get_array(diag, 'cqw', cqw)
      call iamas_pool_get_array(diag, 'exner', p)
      call iamas_pool_get_array(diag, 'exner_base', pb)
      call iamas_pool_get_array(diag, 'rtheta_p', rt)
      call iamas_pool_get_array(diag, 'rtheta_base', rtb)
      call iamas_pool_get_array(diag, 'rho_base', rb)

      call iamas_pool_get_array(diag, 'alpha_tri', alpha_tri)
      call iamas_pool_get_array(diag, 'gamma_tri', gamma_tri)
      call iamas_pool_get_array(diag, 'a_tri', a_tri)
      call iamas_pool_get_array(diag, 'cofwr', cofwr)
      call iamas_pool_get_array(diag, 'cofwz', cofwz)
      call iamas_pool_get_array(diag, 'coftz', coftz)
      call iamas_pool_get_array(diag, 'cofwt', cofwt)
      call iamas_pool_get_array(diag, 'cofrz', cofrz)

      call iamas_pool_get_array(state, 'theta_m', t, 2)
      call iamas_pool_get_array(state, 'scalars', scalars, 2)

      call iamas_pool_get_dimension(state, 'nCells', nCells)
      call iamas_pool_get_dimension(state, 'moist_start', moist_start)
      call iamas_pool_get_dimension(state, 'moist_end', moist_end)


      call atm_compute_vert_imp_coefs_work(nCells, moist_start, moist_end, dts, epssm, &
                                   zz, cqw, p, t, rb, rtb, pb, rt, cofwr, cofwz, coftz, cofwt, &
                                   a_tri, alpha_tri, gamma_tri, cofrz, rdzw, fzm, fzp, rdzu, scalars, &
                                   cellStart, cellEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd)


   end subroutine atm_compute_vert_imp_coefs


   subroutine atm_compute_vert_imp_coefs_work(nCells, moist_start, moist_end, dts, epssm, &
                                   zz, cqw, p, t, rb, rtb, pb, rt, cofwr, cofwz, coftz, cofwt, &
                                   a_tri, alpha_tri, gamma_tri, cofrz, rdzw, fzm, fzp, rdzu, scalars, &
                                   cellStart, cellEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd)

      use iamas_atm_dimensions
 
      implicit none


      !
      ! Dummy arguments
      !
      integer, intent(in) :: nCells, moist_start, moist_end
      real (kind=RKIND), intent(in) :: dts
      ! real (kind=RKIND), intent(in) :: epssm

      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: epssm ! jwfeng
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: zz
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cqw
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: p
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: t
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rb
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtb
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: pb
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rt
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwr
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwz
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: coftz
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: cofwt
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: a_tri
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: alpha_tri
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: gamma_tri
      real (kind=RKIND), dimension(nVertLevels) :: cofrz
      real (kind=RKIND), dimension(nVertLevels) :: rdzw
      real (kind=RKIND), dimension(nVertLevels) :: fzm
      real (kind=RKIND), dimension(nVertLevels) :: fzp
      real (kind=RKIND), dimension(nVertLevels) :: rdzu
      real (kind=RKIND), dimension(num_scalars,nVertLevels,nCells+1) :: scalars

      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd


      !
      ! Local variables
      !
      integer :: iCell, k, iq
      real (kind=RKIND) :: c2, qtotal, rcv
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: dtseps ! jwfeng
      real (kind=RKIND), dimension( nVertLevels ) :: b_tri, c_tri


      !  set coefficients
      dtseps(1:nVertLevels,1:nCells+1) = .5*dts*(1.+epssm(1:nVertLevels,1:nCells+1))
      ! dtseps = .5*dts*(1.+epssm)
      rcv = rgas/(cp-rgas)
      c2 = cp*rcv

! MGD bad to have all threads setting this variable?
      do k=1,nVertLevels
         ! cofrz(k) = dtseps*rdzw(k)
         cofrz(k) = sum(dtseps(k,cellSolveStart:cellSolveEnd)) / real(cellSolveEnd-cellSolveStart+1)*rdzw(k)
      end do

      do iCell = cellSolveStart,cellSolveEnd  !  we only need to do cells we are solving for, not halo cells

!DIR$ IVDEP
         do k=2,nVertLevels
            cofwr(k,iCell) =.5*dtseps(k,iCell)*gravity*(fzm(k)*zz(k,iCell)+fzp(k)*zz(k-1,iCell))
         end do
         coftz(1,iCell) = 0.0
!DIR$ IVDEP
         do k=2,nVertLevels
            cofwz(k,iCell) = dtseps(k,iCell)*c2*(fzm(k)*zz(k,iCell)+fzp(k)*zz(k-1,iCell))  &
                 *rdzu(k)*cqw(k,iCell)*(fzm(k)*p (k,iCell)+fzp(k)*p (k-1,iCell))
            coftz(k,iCell) = dtseps(k,iCell)*   (fzm(k)*t (k,iCell)+fzp(k)*t (k-1,iCell))
         end do
         coftz(nVertLevels+1,iCell) = 0.0
!DIR$ IVDEP
         do k=1,nVertLevels

!            qtotal = 0.
!            do iq = moist_start, moist_end
!               qtotal = qtotal + scalars(iq, k, iCell)
!            end do
            qtotal = qtot(k,iCell)

            cofwt(k,iCell) = .5*dtseps(k,iCell)*rcv*zz(k,iCell)*gravity*rb(k,iCell)/(1.+qtotal)  &
                                *p(k,iCell)/((rtb(k,iCell)+rt(k,iCell))*pb(k,iCell))
!            cofwt(k,iCell) = 0.
         end do

         a_tri(1,iCell) = 0.  ! note, this value is never used
         b_tri(1) = 1.    ! note, this value is never used
         c_tri(1) = 0.    ! note, this value is never used
         gamma_tri(1,iCell) = 0.
         alpha_tri(1,iCell) = 0.  ! note, this value is never used

!DIR$ IVDEP
         do k=2,nVertLevels
            a_tri(k,iCell) = -cofwz(k  ,iCell)* coftz(k-1,iCell)*rdzw(k-1)*zz(k-1,iCell)   &
                         +cofwr(k  ,iCell)* cofrz(k-1  )                       &
                         -cofwt(k-1,iCell)* coftz(k-1,iCell)*rdzw(k-1)
            b_tri(k) = 1.                                                  &
                         +cofwz(k  ,iCell)*(coftz(k  ,iCell)*rdzw(k  )*zz(k  ,iCell)   &
                                      +coftz(k  ,iCell)*rdzw(k-1)*zz(k-1,iCell))   &
                         -coftz(k  ,iCell)*(cofwt(k  ,iCell)*rdzw(k  )             &
                                       -cofwt(k-1,iCell)*rdzw(k-1))            &
                         +cofwr(k,  iCell)*(cofrz(k    )-cofrz(k-1))
            c_tri(k) =   -cofwz(k  ,iCell)* coftz(k+1,iCell)*rdzw(k  )*zz(k  ,iCell)   &
                         -cofwr(k  ,iCell)* cofrz(k    )                       &
                         +cofwt(k  ,iCell)* coftz(k+1,iCell)*rdzw(k  )
         end do
!MGD VECTOR DEPENDENCE
         do k=2,nVertLevels
            alpha_tri(k,iCell) = 1./(b_tri(k)-a_tri(k,iCell)*gamma_tri(k-1,iCell))
            gamma_tri(k,iCell) = c_tri(k)*alpha_tri(k,iCell)
         end do

      end do ! loop over cells

   end subroutine atm_compute_vert_imp_coefs_work


   subroutine atm_set_smlstep_pert_variables( tend, diag, mesh, configs, &
                                   cellStart, cellEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd)

      ! following Klemp et al MWR 2007, we use preturbation variables
      ! in the acoustic-step integration.  This routine computes those 
      ! perturbation variables.  state variables are reconstituted after 
      ! the acousstic steps in subroutine atm_recover_large_step_variables


      implicit none

      type (iamas_pool_type), intent(inout) :: tend
      type (iamas_pool_type), intent(inout) :: diag
      type (iamas_pool_type), intent(inout) :: mesh
      type (iamas_pool_type), intent(in) :: configs
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd

      integer, pointer :: nCells, nEdges, nCellsSolve
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
      real (kind=RKIND), dimension(:), pointer :: fzm, fzp
      real (kind=RKIND), dimension(:,:), pointer :: ruAvg, wwAvg
      real (kind=RKIND), dimension(:,:,:), pointer :: zb, zb3, zb_cell, zb3_cell
      real (kind=RKIND), dimension(:,:), pointer :: zz
      real (kind=RKIND), dimension(:,:), pointer :: w_tend, u_tend
      real (kind=RKIND), dimension(:,:), pointer :: rho_pp, rho_p_save, rho_p
      real (kind=RKIND), dimension(:,:), pointer :: ru_p, ru, ru_save
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_pp, rtheta_p_save, rtheta_p, rtheta_pp_old
      real (kind=RKIND), dimension(:,:), pointer :: rw_p, rw_save, rw
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      integer, dimension(:), pointer :: bdyMaskCell  ! regional_iAMAS

      call iamas_pool_get_dimension(mesh, 'nCells', nCells)
      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)

! regional_iAMAS: get specified zone cell mask
      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)

      call iamas_pool_get_array(mesh, 'zz', zz)
      call iamas_pool_get_array(mesh, 'zb', zb)
      call iamas_pool_get_array(mesh, 'zb3', zb3)
      call iamas_pool_get_array(mesh, 'zb_cell', zb_cell)
      call iamas_pool_get_array(mesh, 'zb3_cell', zb3_cell)
      call iamas_pool_get_array(mesh, 'fzm', fzm)
      call iamas_pool_get_array(mesh, 'fzp', fzp)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)

      call iamas_pool_get_array(tend, 'w', w_tend)
      call iamas_pool_get_array(tend, 'u', u_tend)

      call iamas_pool_get_array(diag, 'ruAvg', ruAvg)
      call iamas_pool_get_array(diag, 'wwAvg', wwAvg)

      call iamas_pool_get_array(diag, 'rho_pp', rho_pp)
      call iamas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      call iamas_pool_get_array(diag, 'rho_p', rho_p)

      call iamas_pool_get_array(diag, 'ru_p', ru_p)
      call iamas_pool_get_array(diag, 'ru_save', ru_save)
      call iamas_pool_get_array(diag, 'ru', ru)

      call iamas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      call iamas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      call iamas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call iamas_pool_get_array(diag, 'rtheta_pp_old', rtheta_pp_old)

      call iamas_pool_get_array(diag, 'rw_p', rw_p)
      call iamas_pool_get_array(diag, 'rw_save', rw_save)
      call iamas_pool_get_array(diag, 'rw', rw)

      call atm_set_smlstep_pert_variables_work(nCells, nEdges, nCellsSolve, &
                                   nEdgesOnCell, cellsOnEdge, edgesOnCell, fzm, fzp, ruAvg, wwAvg, zb, zb3, zb_cell, zb3_cell, &
                                   zz, w_tend, u_tend, rho_pp, rho_p_save, rho_p, ru_p, ru, ru_save, &
                                   rtheta_pp, rtheta_p_save, rtheta_p, rtheta_pp_old, rw_p, rw_save, rw, &
                                   bdyMaskCell, &  ! added for regional_iAMAS
                                   edgesOnCell_sign, &
                                   cellStart, cellEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd)


   end subroutine atm_set_smlstep_pert_variables


   subroutine atm_set_smlstep_pert_variables_work(nCells, nEdges, nCellsSolve, &
                                   nEdgesOnCell, cellsOnEdge, edgesOnCell, fzm, fzp, ruAvg, wwAvg, zb, zb3, zb_cell, zb3_cell, &
                                   zz, w_tend, u_tend, rho_pp, rho_p_save, rho_p, ru_p, ru, ru_save, &
                                   rtheta_pp, rtheta_p_save, rtheta_p, rtheta_pp_old, rw_p, rw_save, rw, &
                                   bdyMaskCell, &  ! added for regional_iAMAS
                                   edgesOnCell_sign, &
                                   cellStart, cellEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd)

      use iamas_atm_dimensions

      implicit none


      !
      ! Dummy arguments
      !
      integer, intent(in) :: nCells, nEdges, nCellsSolve

      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd

      integer, dimension(nCells+1) :: nEdgesOnCell
      integer, dimension(2,nEdges+1) :: cellsOnEdge
      integer, dimension(maxEdges,nCells+1) :: edgesOnCell
      real (kind=RKIND), dimension(nVertLevels) :: fzm
      real (kind=RKIND), dimension(nVertLevels) :: fzp
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ruAvg
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: wwAvg
      real (kind=RKIND), dimension(nVertLevels+1,2,nEdges+1) :: zb
      real (kind=RKIND), dimension(nVertLevels+1,2,nEdges+1) :: zb3
      real (kind=RKIND), dimension(nVertLevels+1,maxEdges,nCells+1) :: zb_cell
      real (kind=RKIND), dimension(nVertLevels+1,maxEdges,nCells+1) :: zb3_cell
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: zz
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: w_tend
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: u_tend
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_pp
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_p_save
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rho_p
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru_p
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru
      real (kind=RKIND), dimension(nVertLevels,nEdges+1) :: ru_save
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_pp
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_p_save
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_p
      real (kind=RKIND), dimension(nVertLevels,nCells+1) :: rtheta_pp_old
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw_p
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw_save
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1) :: rw
      real (kind=RKIND), dimension(maxEdges,nCells+1) :: edgesOnCell_sign

      integer, dimension(nCells+1), intent(in) :: bdyMaskCell  !  added for regional_iAMAS

      !
      ! Local variables
      !
      integer :: iCell, iEdge, i, k
      real (kind=RKIND) :: flux

      ! we solve for omega instead of w (see Klemp et al MWR 2007),
      ! so here we change the w_p tendency to an omega_p tendency

      ! here we need to compute the omega tendency in a manner consistent with our diagnosis of omega.
      ! this requires us to use the same flux divergence as is used in the theta eqn - see Klemp et al MWR 2003.

!!      do iCell=cellStart,cellEnd
      do iCell=cellSolveStart,cellSolveEnd

         if (bdyMaskCell(iCell) <= nRelaxZone) then  !  no conversion in specified zone, regional_iAMAS
         do i=1,nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
!DIR$ IVDEP
            do k = 2, nVertLevels
               flux = edgesOnCell_sign(i,iCell) * (fzm(k) * u_tend(k,iEdge) + fzp(k) * u_tend(k-1,iEdge))
               w_tend(k,iCell) = w_tend(k,iCell)   &
                        - (zb_cell(k,i,iCell) + sign(1.0_RKIND, u_tend(k,iEdge)) * zb3_cell(k,i,iCell)) * flux
            end do
         end do
!DIR$ IVDEP
         do k = 2, nVertLevels
            w_tend(k,iCell) = ( fzm(k) * zz(k,iCell) + fzp(k) * zz(k-1,iCell)   ) * w_tend(k,iCell)
         end do
         end if ! no conversion in specified zone
      end do

   end subroutine atm_set_smlstep_pert_variables_work


   subroutine atm_advance_acoustic_step( state, diag, tend, mesh, configs, nCells, nVertLevels, dts, small_step, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

      !  This subroutine performs the entire acoustic step update, following Klemp et al MWR 2007,
      !  using forward-backward vertically implicit integration.  
      !  The gravity-waves are included in the acoustic-step integration.
      !  The input state variables that are updated are ru_p, rw_p (note that this is (rho*omega)_p here),
      !  rtheta_p, and rho_pp.  The time averaged mass flux is accumulated in ruAvg and wwAvg
      use iamas_atm_dimensions, only:maxEdges
      implicit none

      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(inout) :: diag
      type (iamas_pool_type), intent(inout) :: tend
      type (iamas_pool_type), intent(inout) :: mesh
      type (iamas_pool_type), intent(in)    :: configs
      integer, intent(in) :: small_step              ! acoustic step number
      integer, intent(in) :: nCells                  ! for allocating stack variables
      integer, intent(in) :: nVertLevels             ! for allocating stack variables
      real (kind=RKIND), intent(in) :: dts
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd


      real (kind=RKIND), dimension(nVertLevels) :: du
      real (kind=RKIND), dimension(nVertLevels+1) :: dpzx

      real (kind=RKIND), dimension(:,:), pointer :: rho_zz, theta_m, ru_p, rw_p, rtheta_pp,  &
                                                    rtheta_pp_old, zz, exner, cqu, ruAvg, &
                                                    wwAvg, rho_pp, cofwt, coftz, zxu,        &
                                                    a_tri, alpha_tri, gamma_tri, dss,        &
                                                    tend_ru, tend_rho, tend_rt, tend_rw,     &
                                                    zgrid, cofwr, cofwz, w, epssm

! redefine ru_p to be perturbation from time t, change 3a  ! temporary
      real (kind=RKIND), dimension(:,:), pointer :: ru
      real (kind=RKIND), dimension(:,:), pointer :: ru_save
! redefine rw_p to be perturbation from time t, change 3a  ! temporary
      real (kind=RKIND), dimension(:,:), pointer :: rw
      real (kind=RKIND), dimension(:,:), pointer :: rw_save

      real (kind=RKIND), dimension(:), pointer :: fzm, fzp, rdzw, dcEdge, invDcEdge, invAreaCell, cofrz, dvEdge

      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskCell, specZoneMaskEdge
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      ! real (kind=RKIND), pointer :: epssm

      real (kind=RKIND), pointer :: cf1, cf2, cf3

      integer, pointer :: nEdges, nCellsSolve

      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'specZoneMaskEdge', specZoneMaskEdge)
      call iamas_pool_get_array(mesh, 'specZoneMaskCell', specZoneMaskCell)

      call iamas_pool_get_array(state, 'rho_zz', rho_zz, 2)
!      call iamas_pool_get_array(state, 'theta_m', theta_m, 2)
      call iamas_pool_get_array(state, 'theta_m', theta_m, 1)
!  change needed for rw_p, change 6 (see rayleigh damping)
      call iamas_pool_get_array(state, 'w', w, 2)
!      call iamas_pool_get_array(state, 'w', w, 1)

      call iamas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      call iamas_pool_get_array(diag, 'rtheta_pp_old', rtheta_pp_old)
      call iamas_pool_get_array(diag, 'ru_p', ru_p)
      call iamas_pool_get_array(diag, 'rw_p', rw_p)
      call iamas_pool_get_array(diag, 'exner', exner)
      call iamas_pool_get_array(diag, 'cqu', cqu)
      call iamas_pool_get_array(diag, 'ruAvg', ruAvg)
      call iamas_pool_get_array(diag, 'wwAvg', wwAvg)
      call iamas_pool_get_array(diag, 'rho_pp', rho_pp)
      call iamas_pool_get_array(diag, 'cofwt', cofwt)
      call iamas_pool_get_array(diag, 'coftz', coftz)
      call iamas_pool_get_array(diag, 'cofrz', cofrz)
      call iamas_pool_get_array(diag, 'cofwr', cofwr)
      call iamas_pool_get_array(diag, 'cofwz', cofwz)
      call iamas_pool_get_array(diag, 'a_tri', a_tri)
      call iamas_pool_get_array(diag, 'alpha_tri', alpha_tri)
      call iamas_pool_get_array(diag, 'gamma_tri', gamma_tri)

      call iamas_pool_get_array(mesh, 'dss', dss)
      call iamas_pool_get_array(mesh, 'epssm_adj', epssm) ! jwfeng

      call iamas_pool_get_array(tend, 'u', tend_ru)
      call iamas_pool_get_array(tend, 'rho_zz', tend_rho)
      call iamas_pool_get_array(tend, 'theta_m', tend_rt)
      call iamas_pool_get_array(tend, 'w', tend_rw)

      call iamas_pool_get_array(mesh, 'zz', zz)
      call iamas_pool_get_array(mesh, 'zxu', zxu)
      call iamas_pool_get_array(mesh, 'zgrid', zgrid)
      call iamas_pool_get_array(mesh, 'fzm', fzm)
      call iamas_pool_get_array(mesh, 'fzp', fzp)
      call iamas_pool_get_array(mesh, 'rdzw', rdzw)
      call iamas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call iamas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call iamas_pool_get_array(mesh, 'invAreaCell', invAreaCell)

      call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)

      call iamas_pool_get_array(mesh, 'cf1', cf1)
      call iamas_pool_get_array(mesh, 'cf2', cf2)
      call iamas_pool_get_array(mesh, 'cf3', cf3)

! redefine ru_p to be perturbation from time t, change 3b ! temporary
      call iamas_pool_get_array(diag, 'ru', ru)
      call iamas_pool_get_array(diag, 'ru_save', ru_save)
! redefine rw_p to be perturbation from time t, change 3b ! temporary
      call iamas_pool_get_array(diag, 'rw', rw)
      call iamas_pool_get_array(diag, 'rw_save', rw_save)

      ! epssm is the offcentering coefficient for the vertically implicit integration.
      ! call iamas_pool_get_config(configs, 'config_epssm', epssm) 
      ! xinqu added
      call atm_advance_acoustic_step_kokkos_f(maxEdges,nVertLevels,nCells, nEdges, nCellsSolve, cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                   rho_zz, theta_m, ru_p, rw_p, rtheta_pp, rtheta_pp_old, zz, exner, cqu, ruAvg, wwAvg, &
                                   rho_pp, cofwt, coftz, zxu, a_tri, alpha_tri, gamma_tri, dss, tend_ru, tend_rho, tend_rt, &
                                   tend_rw, zgrid, cofwr, cofwz, w, ru, ru_save, rw, rw_save, fzm, fzp, rdzw, dcEdge, invDcEdge, &
                                   invAreaCell, cofrz, dvEdge, nEdgesOnCell, cellsOnEdge, edgesOnCell, edgesOnCell_sign, &
                                   dts, small_step, epssm, cf1, cf2, cf3, &
                                   specZoneMaskEdge, specZoneMaskCell &
                                   )
      ! call atm_advance_acoustic_step_work(nCells, nEdges, nCellsSolve, cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
      !                              cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
      !                              rho_zz, theta_m, ru_p, rw_p, rtheta_pp, rtheta_pp_old, zz, exner, cqu, ruAvg, wwAvg, &
      !                              rho_pp, cofwt, coftz, zxu, a_tri, alpha_tri, gamma_tri, dss, tend_ru, tend_rho, tend_rt, &
      !                              tend_rw, zgrid, cofwr, cofwz, w, ru, ru_save, rw, rw_save, fzm, fzp, rdzw, dcEdge, invDcEdge, &
      !                              invAreaCell, cofrz, dvEdge, nEdgesOnCell, cellsOnEdge, edgesOnCell, edgesOnCell_sign, &
      !                              dts, small_step, epssm, cf1, cf2, cf3, &
      !                              specZoneMaskEdge, specZoneMaskCell &
      !                              )

   end subroutine atm_advance_acoustic_step

   subroutine atm_divergence_damping_3d( state, diag, mesh, configs, dts, edgeStart, edgeEnd )

      !  This subroutine updates the horizontal momentum with the 3d divergence damping component.

      implicit none

      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(inout) :: diag
      type (iamas_pool_type), intent(inout) :: mesh
      type (iamas_pool_type), intent(in) :: configs
      real (kind=RKIND), intent(in) :: dts
      integer, intent(in) :: edgeStart, edgeEnd

      real (kind=RKIND), dimension(:,:), pointer :: theta_m, ru_p, rtheta_pp, rtheta_pp_old
!      real (kind=RKIND), dimension(:), pointer :: dcEdge
      real (kind=RKIND), pointer :: smdiv, config_len_disp
      real (kind=RKIND), dimension(:), pointer :: specZoneMaskEdge

      integer, dimension(:,:), pointer :: cellsOnEdge
      integer, pointer :: nCellsSolve
      integer, pointer :: nVertLevels

      real (kind=RKIND) :: divCell1, divCell2, rdts, coef_divdamp
      integer :: cell1, cell2, iEdge, k

      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'specZoneMaskEdge', specZoneMaskEdge)
!      call iamas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call iamas_pool_get_array(state, 'theta_m', theta_m, 1)
      call iamas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      call iamas_pool_get_array(diag, 'rtheta_pp_old', rtheta_pp_old)
      call iamas_pool_get_array(diag, 'ru_p', ru_p)

      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)

      call iamas_pool_get_config(configs, 'config_smdiv', smdiv) 
      call iamas_pool_get_config(configs, 'config_len_disp', config_len_disp)

      rdts = 1.0_RKIND / dts
      coef_divdamp = 2.0_RKIND * smdiv * config_len_disp * rdts

      do iEdge=edgeStart,edgeEnd ! MGD do we really just need edges touching owned cells?

         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)

         ! update edges for block-owned cells
         if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve ) then

!DIR$ IVDEP
            do k=1,nVertLevels

!!  unscaled 3d divergence damping
!!               divCell1 = -(rtheta_pp(k,cell1)-rtheta_pp_old(k,cell1))*rdts
!!               divCell2 = -(rtheta_pp(k,cell2)-rtheta_pp_old(k,cell2))*rdts
!!               ru_p(k,iEdge) = ru_p(k,iEdge) + 2.*smdiv*dcEdge(iEdge)*(divCell2-divCell1) &
!!                                                      /(theta_m(k,cell1)+theta_m(k,cell2))

!!  scaled 3d divergence damping
               divCell1 = -(rtheta_pp(k,cell1)-rtheta_pp_old(k,cell1))
               divCell2 = -(rtheta_pp(k,cell2)-rtheta_pp_old(k,cell2))
               ru_p(k,iEdge) = ru_p(k,iEdge) + coef_divdamp*(divCell2-divCell1)*(1.0_RKIND - specZoneMaskEdge(iEdge)) &
                                                      /(theta_m(k,cell1)+theta_m(k,cell2))

            end do
         end if ! edges for block-owned cells
      end do ! end loop over edges

   end subroutine atm_divergence_damping_3d


   subroutine atm_recover_large_step_variables( state, diag, tend, mesh, configs, dt, ns, rk_step, &
                                       cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                       cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

      ! reconstitute state variables from acoustic-step perturbation variables 
      ! after the acoustic steps.  The perturbation variables were originally set in
      ! subroutine atm_set_smlstep_pert_variables prior to their acoustic-steps update.
      ! we are also computing a few other state-derived variables here.
      use iamas_atm_dimensions, only: maxEdges,num_scalars
      implicit none

      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(inout) :: diag
      type (iamas_pool_type), intent(inout) :: tend
      type (iamas_pool_type), intent(inout) :: mesh
      type (iamas_pool_type), intent(in) :: configs
      integer, intent(in) :: ns, rk_step
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd


      real (kind=RKIND), dimension(:,:), pointer :: wwAvg, rw_save, w, rw, rw_p, rtheta_p, rtheta_pp,   &
                                                    rtheta_p_save, rt_diabatic_tend, rho_p, rho_p_save, &
                                                    rho_pp, rho_zz, rho_base, ruAvg, ru_save, ru_p, u, ru, &
                                                    exner, exner_base, rtheta_base, pressure_p,         &
                                                    zz, theta_m, pressure_b, phi_p, phi_base
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars
      real (kind=RKIND), dimension(:), pointer :: fzm, fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb, zb3, zb_cell, zb3_cell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
      integer, dimension(:), pointer :: nEdgesOnCell

      integer :: i, iCell, iEdge, k, cell1, cell2
      integer, pointer :: nVertLevels, nCells, nCellsSolve, nEdges, nEdgesSolve
      real (kind=RKIND) :: invNs, rcv, p0, flux
      real (kind=RKIND), pointer :: cf1, cf2, cf3

      integer, dimension(:), pointer :: bdyMaskCell  ! iAMAS_regional addition

      call iamas_pool_get_array(diag, 'wwAvg', wwAvg)
      call iamas_pool_get_array(diag, 'rw_save', rw_save)
      call iamas_pool_get_array(diag, 'rw', rw)
      call iamas_pool_get_array(diag, 'rw_p', rw_p)
      call iamas_pool_get_array(state, 'w', w, 2)

      call iamas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call iamas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      call iamas_pool_get_array(diag, 'rtheta_pp', rtheta_pp)
      call iamas_pool_get_array(diag, 'rtheta_base', rtheta_base)
      call iamas_pool_get_array(tend, 'rt_diabatic_tend', rt_diabatic_tend)
      call iamas_pool_get_array(state, 'theta_m', theta_m, 2)
      call iamas_pool_get_array(state, 'scalars', scalars, 2)

      call iamas_pool_get_array(state, 'rho_zz', rho_zz, 2)
      call iamas_pool_get_array(diag, 'rho_p', rho_p)
      call iamas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      call iamas_pool_get_array(diag, 'rho_pp', rho_pp)
      call iamas_pool_get_array(diag, 'rho_base', rho_base)

      call iamas_pool_get_array(diag, 'ruAvg', ruAvg)
      call iamas_pool_get_array(diag, 'ru_save', ru_save)
      call iamas_pool_get_array(diag, 'ru_p', ru_p)
      call iamas_pool_get_array(diag, 'ru', ru)
      call iamas_pool_get_array(state, 'u', u, 2)

      call iamas_pool_get_array(diag, 'exner', exner)
      call iamas_pool_get_array(diag, 'exner_base', exner_base)

      call iamas_pool_get_array(diag, 'pressure_p', pressure_p)
      call iamas_pool_get_array(diag, 'pressure_base', pressure_b)

      call iamas_pool_get_array(diag, 'phi_p', phi_p)
      call iamas_pool_get_array(diag, 'phi_base', phi_base)

      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)  ! addition for regional_iAMAS

      call iamas_pool_get_array(mesh, 'zz', zz)
      call iamas_pool_get_array(mesh, 'zb', zb)
      call iamas_pool_get_array(mesh, 'zb3', zb3)
      call iamas_pool_get_array(mesh, 'zb_cell', zb_cell)
      call iamas_pool_get_array(mesh, 'zb3_cell', zb3_cell)
      call iamas_pool_get_array(mesh, 'fzm', fzm)
      call iamas_pool_get_array(mesh, 'fzp', fzp)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)

      call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
      call iamas_pool_get_dimension(mesh, 'nCells', nCells)
      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call iamas_pool_get_dimension(mesh, 'nEdgesSolve', nEdgesSolve)

      call iamas_pool_get_array(mesh, 'cf1', cf1)
      call iamas_pool_get_array(mesh, 'cf2', cf2)
      call iamas_pool_get_array(mesh, 'cf3', cf3)


      ! xinqu added
      call atm_recover_large_step_variables_kokkos_f(nVertLevels,num_scalars, maxEdges, nCells, nEdges, nCellsSolve, nEdgesSolve, dt, ns, rk_step, &
                             wwAvg, rw_save, w, rw, rw_p, rtheta_p, rtheta_pp, rtheta_p_save, rt_diabatic_tend, rho_p, &
                             rho_p_save, rho_pp, rho_zz, rho_base, ruAvg, ru_save, ru_p, u, ru, exner, exner_base, &
                             rtheta_base, pressure_p, zz, theta_m, pressure_b, scalars, fzm, fzp, &
                             phi_p, phi_base, &
                             zb, zb3, zb_cell, zb3_cell, edgesOnCell_sign, cellsOnEdge, edgesOnCell, nEdgesOnCell, &
                             cf1, cf2, cf3, &
                             bdyMaskCell, &  !  addition for regional_iAMAS
                             cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                             cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

   end subroutine atm_recover_large_step_variables

   subroutine atm_advance_scalars( tend, state, diag, mesh, configs, package_name, num_scalars, nCells, nVertLevels, dt, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                   horiz_flux_arr, rk_step, config_time_integration_order, advance_density, scalar_tend, rho_zz_int)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   !
   ! Integrate scalar equations - explicit transport plus other tendencies
   !
   !  Wrapper for atm_advance_scalars_work() to de-reference pointers
   !
   !  update:
   !  7 Nov 2023: add argument 'package_name', used to choose which package
   !  (scalars or chem) is transported
   !  xinqu
   !  16 Jun 2026: add kokkos code for parallelize advance_sacalars
   !  module, for gpu later....
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      use iamas_atm_dimensions, only:maxEdges
      implicit none

      type (iamas_pool_type), intent(in) :: tend
      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(in) :: diag
      type (iamas_pool_type), intent(in) :: mesh
      type (iamas_pool_type), intent(in) :: configs
      character(len=*), intent(in) :: package_name
      integer, intent(in) :: num_scalars      ! for allocating stack variables
      integer, intent(in) :: nCells           ! for allocating stack variables
      integer, intent(in) :: nVertLevels      ! for allocating stack variables
      integer, intent(in) :: rk_step    !  rk substep we are integrating
      integer, intent(in) :: config_time_integration_order  ! time integration order
      real (kind=RKIND) :: dt
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      logical, intent(in), optional :: advance_density
      real (kind=RKIND), dimension(:,:,:), intent(inout), optional :: scalar_tend
      real (kind=RKIND), dimension(:,:), intent(inout), optional :: rho_zz_int

      integer :: i, j, iCell, iAdvCell, iEdge, k, iScalar, cell1, cell2
      real (kind=RKIND), dimension(:), pointer :: invAreaCell
      real (kind=RKIND) :: rho_zz_new_inv

      real (kind=RKIND) :: scalar_weight

      real (kind=RKIND), dimension(:,:,:), pointer :: scalar_old, scalar_new, scalar_tend_save
      real (kind=RKIND), dimension(:,:,:), pointer :: deriv_two
      real (kind=RKIND), dimension(:,:), pointer :: uhAvg, rho_zz_old, rho_zz_new, wwAvg, rho_edge, zgrid, kdiff
      real (kind=RKIND), dimension(:), pointer :: dvEdge, qv_init
      integer, dimension(:,:), pointer :: cellsOnEdge
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: horiz_flux_arr

      integer, dimension(:,:), pointer :: advCellsForEdge, edgesOnCell
      integer, dimension(:), pointer :: nAdvCellsForEdge, nEdgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs, adv_coefs_3rd, edgesOnCell_sign
      real (kind=RKIND), dimension(:,:,:),allocatable :: wdtn_scalar
      real (kind=RKIND), dimension(:,:,:),allocatable :: scalar_tend_column

      integer, pointer :: nCellsSolve, nEdges

      real (kind=RKIND), dimension(:), pointer :: fnm, fnp, rdnw, meshScalingDel2, meshScalingDel4
      real (kind=RKIND), pointer :: coef_3rd_order
      character(len=StrKIND):: debugString

      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge    ! regional_iAMAS addition

      logical :: local_advance_density

      if (present(advance_density)) then
         local_advance_density = advance_density
      else
         local_advance_density = .true.
      end if

      call iamas_pool_get_config(configs, 'config_coef_3rd_order', coef_3rd_order)

      !call iamas_pool_get_array(state, 'scalars', scalar_old, 1)
      !call iamas_pool_get_array(state, 'scalars', scalar_new, 2)
      call iamas_pool_get_array(state, trim(package_name), scalar_old, 1)
      call iamas_pool_get_array(state, trim(package_name), scalar_new, 2)

      call iamas_pool_get_array(state, 'rho_zz', rho_zz_old, 1)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz_new, 2)

      call iamas_pool_get_array(diag, 'kdiff', kdiff)
      call iamas_pool_get_array(diag, 'ruAvg', uhAvg)
      call iamas_pool_get_array(diag, 'wwAvg', wwAvg)

      call iamas_pool_get_array(mesh, 'deriv_two', deriv_two)
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      !call iamas_pool_get_array(tend, 'scalars_tend', scalar_tend_save)
      call iamas_pool_get_array(tend, trim(package_name)//'_tend', scalar_tend_save)

      
      call iamas_pool_get_array(mesh, 'fzm', fnm)
      call iamas_pool_get_array(mesh, 'fzp', fnp)
      call iamas_pool_get_array(mesh, 'rdzw', rdnw)
      call iamas_pool_get_array(mesh, 'meshScalingDel2', meshScalingDel2)
      call iamas_pool_get_array(mesh, 'meshScalingDel4', meshScalingDel4)

      call iamas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdge)
      call iamas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      call iamas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      call iamas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)

      call iamas_pool_get_array(diag, 'rho_edge', rho_edge)
      call iamas_pool_get_array(mesh, 'qv_init', qv_init)
      call iamas_pool_get_array(mesh, 'zgrid', zgrid)

      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)

      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call iamas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)

      call iamas_scalar_set_context(merge(1,0,trim(package_name)=='chem'))
      call iamas_timer_start('advance_scalars_yakl')
      call iamas_timer_start('ordinary_work_alloc')
      allocate(wdtn_scalar(num_scalars,nVertLevels+1,nCells+1))
      allocate(scalar_tend_column(num_scalars,nVertLevels,nCells+1))
      call iamas_timer_stop('ordinary_work_alloc')
      if (local_advance_density) then
      ! xinqu added
      call advance_scalars_kokkos_f(maxEdges,num_scalars, nCells, nVertLevels, dt, &
             cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
             cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
             coef_3rd_order, scalar_old, scalar_new, rho_zz_old, rho_zz_new, kdiff, &
             uhAvg, wwAvg, deriv_two, dvEdge, &
             cellsOnEdge, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, invAreaCell, &
             scalar_tend_save, fnm, fnp, rdnw, meshScalingDel2, meshScalingDel4, &
             bdyMaskCell, bdyMaskEdge, &
             nAdvCellsForEdge, advCellsForEdge, adv_coefs, adv_coefs_3rd, rho_edge, qv_init, zgrid, &
             nCellsSolve, nEdges, horiz_flux_arr, rk_step, config_time_integration_order, &
             local_advance_density, config_apply_lbcs,wdtn_scalar,scalar_tend_column,scalar_tend, rho_zz_int)
      else
      ! xinqu added
      call advance_scalars_kokkos_f(maxEdges,num_scalars, nCells, nVertLevels, dt, &
             cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
             cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
             coef_3rd_order, scalar_old, scalar_new, rho_zz_old, rho_zz_new, kdiff, &
             uhAvg, wwAvg, deriv_two, dvEdge, &
             cellsOnEdge, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, invAreaCell, &
             scalar_tend_save, fnm, fnp, rdnw, meshScalingDel2, meshScalingDel4, &
             bdyMaskCell, bdyMaskEdge, &
             nAdvCellsForEdge, advCellsForEdge, adv_coefs, adv_coefs_3rd, rho_edge, qv_init, zgrid, &
             nCellsSolve, nEdges, horiz_flux_arr, rk_step, config_time_integration_order, &
             local_advance_density,config_apply_lbcs,wdtn_scalar,scalar_tend_column)
      end if
      call iamas_timer_start('ordinary_work_free')
      deallocate(wdtn_scalar)
      deallocate(scalar_tend_column)
      call iamas_timer_stop('ordinary_work_free')
      call iamas_timer_stop('advance_scalars_yakl')

   end subroutine atm_advance_scalars


   subroutine atm_advance_scalars_work( num_scalars_dummy, nCells, nVertLevels_dummy, dt, &
             cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
             cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
             coef_3rd_order, scalar_old, scalar_new, rho_zz_old, rho_zz_new, kdiff, &
             uhAvg, wwAvg, deriv_two, dvEdge, &
             cellsOnEdge, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, invAreaCell, &
             scalar_tend_save, fnm, fnp, rdnw, meshScalingDel2, meshScalingDel4, &
             bdyMaskCell, bdyMaskEdge, &
             nAdvCellsForEdge, advCellsForEdge, adv_coefs, adv_coefs_3rd, rho_edge, qv_init, zgrid, &
             nCellsSolve, nEdges, horiz_flux_arr, rk_step, config_time_integration_order, &
             advance_density, scalar_tend, rho_zz_int)


   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   !
   ! Integrate scalar equations - transport plus other tendencies
   !
   !  this transport routine is similar to the original atm_advance_scalars, except it also advances
   !  (re-integrates) the density.  This re-integration allows the scalar transport routine to use a different 
   !  timestep than the dry dynamics, and also makes possible a spatial splitting of the scalar transport integration
   !  (and density integration).  The current integration is, however, not spatially split.
   !
   !  WCS 18 November 2014
   !-----------------------
   ! Input: s - current model state, 
   !            including tendencies from sources other than resolved transport.
   !        grid - grid metadata
   !
   ! input scalars in state are uncoupled (i.e. not mulitplied by density)
   ! 
   ! Output: updated uncoupled scalars (scalars in state).
   ! Note: scalar tendencies are also modified by this routine.
   !
   ! This routine DOES NOT apply any positive definite or monotonic renormalizations.
   !
   ! The transport scheme is from Skamarock and Gassmann MWR 2011.
   !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      use iamas_atm_dimensions

      implicit none

      integer, intent(in) :: num_scalars_dummy ! for allocating stack variables
      integer, intent(in) :: nCells           ! for allocating stack variables
      integer, intent(in) :: nVertLevels_dummy ! for allocating stack variables
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      integer, intent(in) :: rk_step, config_time_integration_order
      logical, intent(in) :: advance_density
      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalar_old
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: scalar_new
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout) :: scalar_tend_save
      real (kind=RKIND), dimension(:,:,:), intent(in) :: deriv_two
      real (kind=RKIND), dimension(:,:), intent(in) :: rho_zz_old
      real (kind=RKIND), dimension(:,:), intent(in) :: uhAvg, wwAvg, rho_edge, zgrid, rho_zz_new, kdiff
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge, qv_init
      integer, dimension(:,:), intent(in) :: cellsOnEdge
      integer, dimension(:,:), intent(in) :: advCellsForEdge, edgesOnCell
      integer, dimension(:), intent(in) :: nAdvCellsForEdge, nEdgesOnCell
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs, adv_coefs_3rd, edgesOnCell_sign
      real (kind=RKIND), dimension(:), intent(in) :: fnm, fnp, rdnw, meshScalingDel2, meshScalingDel4
      real (kind=RKIND), intent(in) :: coef_3rd_order
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nEdges+1), intent(inout) :: horiz_flux_arr
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout), optional :: scalar_tend
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout), optional :: rho_zz_int
      real (kind=RKIND), dimension(:), intent(in) :: invAreaCell
      integer, intent(in) :: nCellsSolve, nEdges
      integer, dimension(:), intent(in) :: bdyMaskCell, bdyMaskEdge !  regional_iAMAS addition


      integer :: i, j, iCell, iAdvCell, iEdge, k, iScalar, cell1, cell2
      real (kind=RKIND) :: rho_zz_new_inv

      real (kind=RKIND) :: scalar_weight

      real (kind=RKIND), dimension( num_scalars_dummy, nVertLevels + 1 ) :: wdtn_scalar

      real (kind=RKIND), dimension(nVertLevels,10) :: scalar_weight2
      integer, dimension(10) :: ica

      real (kind=RKIND) :: flux3, flux4
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3

      logical :: local_advance_density

      real (kind=RKIND) :: weight_time_old, weight_time_new
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels) :: scalar_tend_column  ! local storage to accumulate tendency
      real (kind=RKIND) :: u_direction, u_positive, u_negative


      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
          ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0

      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0

      local_advance_density = advance_density

      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new values, update starts from scalar_old
      !
      !  horizontal flux divergence, accumulate in scalar_tend


      !  horiz_flux_arr stores the value of the scalar at the edge.
      !  a better name perhaps would be scalarEdge

      !  weights for the time interpolation of the input density
      !
      if (.not. advance_density ) then
         weight_time_new = 1.
      else
         if((rk_step == 1) .and. config_time_integration_order == 3) weight_time_new = 1./3
         if((rk_step == 1) .and. config_time_integration_order == 2) weight_time_new = 1./2
         if(rk_step == 2) weight_time_new = 1./2
         if(rk_step == 3) weight_time_new = 1.
      end if
      weight_time_old = 1. - weight_time_new


      do iEdge=edgeStart,edgeEnd

         if( (.not.config_apply_lbcs) .or. (bdyMaskEdge(iEdge) .lt.  nRelaxZone-1) )  then  ! full flux calculation


         select case(nAdvCellsForEdge(iEdge))

         case(10)

            do j=1,10
!DIR$ IVDEP
               do k=1,nVertLevels
                  scalar_weight2(k,j) = adv_coefs(j,iEdge) + sign(1.0_RKIND,uhAvg(k,iEdge))*adv_coefs_3rd(j,iEdge)
               end do
            end do
            do j=1,10
               ica(j) = advCellsForEdge(j,iEdge)
            end do
!DIR$ IVDEP
            do k = 1,nVertLevels
!DIR$ IVDEP
               do iScalar = 1,num_scalars_dummy
                  horiz_flux_arr(iScalar,k,iEdge) = &
                       scalar_weight2(k,1)  * scalar_new(iScalar,k,ica(1)) + &
                       scalar_weight2(k,2)  * scalar_new(iScalar,k,ica(2)) + &
                       scalar_weight2(k,3)  * scalar_new(iScalar,k,ica(3)) + &
                       scalar_weight2(k,4)  * scalar_new(iScalar,k,ica(4)) + &
                       scalar_weight2(k,5)  * scalar_new(iScalar,k,ica(5)) + &
                       scalar_weight2(k,6)  * scalar_new(iScalar,k,ica(6)) + &
                       scalar_weight2(k,7)  * scalar_new(iScalar,k,ica(7)) + &
                       scalar_weight2(k,8)  * scalar_new(iScalar,k,ica(8)) + &
                       scalar_weight2(k,9)  * scalar_new(iScalar,k,ica(9)) + &
                       scalar_weight2(k,10) * scalar_new(iScalar,k,ica(10))
               end do
            end do

         case default

            horiz_flux_arr(:,:,iEdge) = 0.0
            do j=1,nAdvCellsForEdge(iEdge)
               iAdvCell = advCellsForEdge(j,iEdge)
!DIR$ IVDEP
               do k=1,nVertLevels
                  scalar_weight = adv_coefs(j,iEdge) + sign(1.0_RKIND,uhAvg(k,iEdge))*adv_coefs_3rd(j,iEdge)
!DIR$ IVDEP
                  do iScalar=1,num_scalars_dummy
                     horiz_flux_arr(iScalar,k,iEdge) = horiz_flux_arr(iScalar,k,iEdge) + scalar_weight * scalar_new(iScalar,k,iAdvCell)
                  end do
               end do
            end do

         end select

         else if(config_apply_lbcs .and. (bdyMaskEdge(iEdge) .ge. nRelaxZone-1) .and. (bdyMaskEdge(iEdge) .le. nRelaxZone) ) then
          !  upwind flux evaluation for outermost 2 edges in specified zone
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
            do k=1,nVertLevels
               u_direction = sign(0.5_RKIND,uhAvg(k,iEdge))
               u_positive = dvEdge(iEdge)*abs(u_direction + 0.5_RKIND)
               u_negative = dvEdge(iEdge)*abs(u_direction - 0.5_RKIND)
!DIR$ IVDEP
               do iScalar=1,num_scalars
                  horiz_flux_arr(iScalar,k,iEdge) = u_positive*scalar_new(iScalar,k,cell1) + u_negative*scalar_new(iScalar,k,cell2)
               end do
            end do

          end if ! end of regional iAMAS test

      end do

!$OMP BARRIER

!  scalar update, for each column sum fluxes over horizontal edges, add physics tendency, and add vertical flux divergence in update.

      
      do iCell=cellSolveStart,cellSolveEnd

         if(bdyMaskCell(iCell) <= nRelaxZone) then  ! specified zone for regional_iAMAS is not updated in this routine

#ifndef DO_PHYSICS
            scalar_tend_save(:,:,iCell) = 0.0  !  testing purposes - we have no sources or sinks
#endif
            scalar_tend_column(1:num_scalars_dummy,1:nVertlevels) = 0.

            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

               ! here we add the horizontal flux divergence into the scalar tendency.
               ! note that the scalar tendency is modified.
!DIR$ IVDEP

               do k=1,nVertLevels
!DIR$ IVDEP
                  do iScalar=1,num_scalars_dummy
                        scalar_tend_column(iScalar,k) = scalar_tend_column(iScalar,k) &
                               - edgesOnCell_sign(i,iCell) * uhAvg(k,iEdge)*horiz_flux_arr(iScalar,k,iEdge)
                  end do
               end do
               
            end do

!DIR$ IVDEP
            do k=1,nVertLevels
!DIR$ IVDEP
               do iScalar=1,num_scalars_dummy
                     scalar_tend_column(iScalar,k) = scalar_tend_column(iScalar,k) * invAreaCell(iCell) + scalar_tend_save(iScalar,k,iCell)
               end do
            end do
 

      !
      !  vertical flux divergence and update of the scalars
      !
         wdtn_scalar(:,1) = 0.0
         wdtn_scalar(:,nVertLevels+1) = 0.0

         k = 2
         do iScalar=1,num_scalars_dummy
            wdtn_scalar(iScalar,k) = wwAvg(k,iCell)*(fnm(k)*scalar_new(iScalar,k,iCell)+fnp(k)*scalar_new(iScalar,k-1,iCell))
         end do
          
!DIR$ IVDEP
         do k=3,nVertLevels-1
!DIR$ IVDEP
            do iScalar=1,num_scalars_dummy
               wdtn_scalar(iScalar,k) = flux3( scalar_new(iScalar,k-2,iCell),scalar_new(iScalar,k-1,iCell),  &
                                        scalar_new(iScalar,k  ,iCell),scalar_new(iScalar,k+1,iCell),  &
                                        wwAvg(k,iCell), coef_3rd_order )
            end do
         end do
         k = nVertLevels
         do iScalar=1,num_scalars_dummy
            wdtn_scalar(iScalar,k) = wwAvg(k,iCell)*(fnm(k)*scalar_new(iScalar,k,iCell)+fnp(k)*scalar_new(iScalar,k-1,iCell))
         end do

!DIR$ IVDEP
         do k=1,nVertLevels
            rho_zz_new_inv = 1.0_RKIND / (weight_time_old*rho_zz_old(k,iCell) + weight_time_new*rho_zz_new(k,iCell))
!DIR$ IVDEP
            do iScalar=1,num_scalars_dummy
               scalar_new(iScalar,k,iCell) = (   scalar_old(iScalar,k,iCell)*rho_zz_old(k,iCell) &
                     + dt*( scalar_tend_column(iScalar,k) -rdnw(k)*(wdtn_scalar(iScalar,k+1)-wdtn_scalar(iScalar,k)) ) ) * rho_zz_new_inv
            end do
         end do

        end if ! specified zone regional_iAMAS test

      end do

   end subroutine atm_advance_scalars_work

subroutine atm_advance_scalars_mono(block, tend, state, diag, mesh, configs, package_name, &
                                   num_scalars_dummy, nCells, nEdges, nVertLevels_dummy, dt, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                   scalar_old, scalar_new, s_max, s_min, wdtn_arr, scale_arr, flux_arr, &
                                   flux_upwind_tmp, flux_tmp, config_adv_mono_comm, &
                                   advance_density, rho_zz_int)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   !
   ! Integrate scalar equations - transport plus other tendencies
   !
   !  wrapper routine for atm_advance_scalars_mono_work
   !
   !  update:
   !  2 Nov 2023: add logical argument 'config_adv_mono_comm', used to turn
   !  on/off the communication of scale_arr, by gdzLi
   !
   !  7 Nov 2023: add argument 'package_name', used to choose which package
   !  (scalars or chem) is transported
   !
   !  28 May 2026: add Kokkos code, used to parallel advance_scalars_mono 
   !  module with threads by xinqu (for gpu later ....)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      use iamas_atm_dimensions

      implicit none

      type (block_type), intent(inout), target :: block
      type (iamas_pool_type), intent(in)    :: tend
      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(in)    :: diag
      type (iamas_pool_type), intent(in)    :: mesh
      type (iamas_pool_type), intent(in)    :: configs
      character(len=*), intent(in)         :: package_name
      integer, intent(in)                  :: num_scalars_dummy    
      integer, intent(in)                  :: nCells           ! for allocating stack variables
      integer, intent(in)                  :: nEdges           ! for allocating stack variables
      integer, intent(in)                  :: nVertLevels_dummy      ! for allocating stack variables
      real (kind=RKIND), intent(in)        :: dt
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: scalar_old, scalar_new
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: s_max, s_min
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(inout) :: wdtn_arr
      real (kind=RKIND), dimension(nVertLevels,2,nCells+1), intent(inout) :: scale_arr
      
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: flux_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: flux_upwind_tmp, flux_tmp
      logical, intent(in), optional :: advance_density
      logical, intent(in) :: config_adv_mono_comm
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout), optional :: rho_zz_int

      real (kind=RKIND), dimension(:,:,:), pointer :: scalar_tend
      real (kind=RKIND), dimension(:,:), pointer :: uhAvg, rho_zz_old, rho_zz_new, wwAvg
      real (kind=RKIND), dimension(:), pointer :: dvEdge, invAreaCell
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnCell, edgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:), pointer :: nAdvCellsForEdge
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs, adv_coefs_3rd
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_old, scalars_new
      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge  ! regional_iAMAS addition

      integer, pointer :: nCellsSolve

      real (kind=RKIND), dimension(:), pointer :: fnm, fnp, rdnw
      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), pointer :: coef_3rd_order
      logical, pointer :: mono_work_coupled
      real (kind=RKIND), dimension(:,:,:,:), allocatable :: scale_array_scalars
      real (kind=RKIND), dimension(:,:,:), allocatable ::  scalar_new_arr_scalars
      real (kind=RKIND), dimension(:,:,:), allocatable ::  scalar_old_arr_scalars
      real (kind=RKIND), dimension(:,:,:), allocatable :: flux_array_scalars
      real (kind=RKIND), dimension(:,:,:), allocatable :: wdtn_array_scalars
      real (kind=RKIND), dimension(:,:,:), allocatable ::  tracer_new_arr_tracers!SW_iAMAS addition
      real (kind=RKIND), dimension(:,:,:,:), allocatable :: scale_array_tracers !SW_iAMAS addition
      real (kind=RKIND), dimension(:,:,:), allocatable :: flux_array_tracers!SW_iAMAS addition
      real (kind=RKIND), dimension(:,:,:), allocatable :: wdtn_array_tracers!SW_iAMAS addition


      call iamas_pool_get_config(configs, 'config_coef_3rd_order', coef_3rd_order)
      call iamas_pool_get_config(configs, 'config_mono_work_coupled', mono_work_coupled)

      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)

      call iamas_pool_get_array(diag, 'ruAvg', uhAvg)
      call iamas_pool_get_array(diag, 'wwAvg', wwAvg)

      !call iamas_pool_get_array(tend, 'scalars_tend', scalar_tend)
      call iamas_pool_get_array(tend, trim(package_name)//'_tend', scalar_tend)

      call iamas_pool_get_array(state, 'rho_zz', rho_zz_old, 1)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz_new, 2)
      !call iamas_pool_get_array(state, 'scalars', scalars_old, 1)
      !call iamas_pool_get_array(state, 'scalars', scalars_new, 2)
      call iamas_pool_get_array(state, trim(package_name), scalars_old, 1)
      call iamas_pool_get_array(state, trim(package_name), scalars_new, 2)

      call iamas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'fzm', fnm)
      call iamas_pool_get_array(mesh, 'fzp', fnp)
      call iamas_pool_get_array(mesh, 'rdzw', rdnw)
      call iamas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdge)
      call iamas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      call iamas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      call iamas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)

      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)  ! iAMAS_regional addition
      call iamas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)  ! iAMAS_regional addition

      if(mono_work_coupled .and. (.not. config_adv_mono_comm)) then
          !SW_iAMAS addition
          allocate(scale_array_tracers(nVertLevels,2,num_scalars_dummy,nCells+1))
          scale_array_tracers(:,:,:,nCells+1) = 0.0_RKIND
          allocate(tracer_new_arr_tracers(nVertLevels,nCells+1,num_scalars_dummy))
          tracer_new_arr_tracers(:,nCells+1,:) = 0.0_RKIND
          allocate(flux_array_tracers(nVertLevels,nEdges+1,num_scalars_dummy))
          flux_array_tracers(:,nEdges+1,:) = 0.0_RKIND
          allocate(wdtn_array_tracers(nVertLevels+1,nCells+1,num_scalars_dummy))
          wdtn_array_tracers(:,nCells+1,:) = 0.0_RKIND
          !SW_iAMAS addition
          call atm_advance_scalars_mono_work_new(block, state, package_name, num_scalars_dummy, dt, coef_3rd_order, &
                                       nCells, nEdges, nVertLevels, nCellsSolve, &
                                       cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                       cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                       nEdgesOnCell, nAdvCellsForEdge, bdyMaskCell, bdyMaskEdge, &
                                       cellsOnEdge, cellsOnCell, edgesOnCell, advCellsForEdge, &
                                       dvEdge, invAreaCell, edgesOnCell_sign, adv_coefs, adv_coefs_3rd, &
                                       fnm, fnp, rdnw, &
                                       scalar_tend, uhAvg, wwAvg, rho_zz_old, rho_zz_new, &
                                       scalars_old, scalars_new, advance_density, rho_zz_int, &
                                       scalar_old, scalar_new, &
                                       s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp, scale_arr, &
                                       scale_array_tracers, tracer_new_arr_tracers, wdtn_array_tracers, flux_array_tracers)
          deallocate(scale_array_tracers)
          deallocate(tracer_new_arr_tracers)
          deallocate(flux_array_tracers)
          deallocate(wdtn_array_tracers)
      else
      ! changed by xinqu (xinqu@mail.ustc.edu.cn), Please report any problems to me !
         allocate(scale_array_scalars(nVertLevels,2,num_scalars_dummy,nCells+1))
         scale_array_scalars(:,:,:,nCells+1) = 0.0
         allocate(scalar_new_arr_scalars(nVertLevels,nCells+1,num_scalars_dummy))
         scalar_new_arr_scalars(:,nCells+1,:) = 0.0_RKIND
         allocate(scalar_old_arr_scalars(nVertLevels,nCells+1,num_scalars_dummy))
         scalar_old_arr_scalars(:,nCells+1,:) = 0.0_RKIND
         allocate(flux_array_scalars(nVertLevels,nEdges+1,num_scalars_dummy))
         flux_array_scalars(:,nEdges+1,:) = 0.0_RKIND
         allocate(wdtn_array_scalars(nVertLevels+1,nCells+1,num_scalars_dummy))
         wdtn_array_scalars(:,nCells+1,:) = 0.0_RKIND
         call iamas_timer_start('mono_work_prep')
         call atm_advance_scalars_mono_work_prep(state,package_name,num_scalars_dummy,nCells,nEdges,nVertLevels_dummy,advance_density,										               &
                                          scalar_tend,scalars_old,scalars_new,dt,rho_zz_old,rho_zz_int,rho_zz_new,cellStart,cellEnd,cellSolveStart,cellSolveEnd,nEdgesOnCell,	   &
                                          edgesOnCell,edgesOnCell_sign,uhAvg,dvEdge,invAreaCell,wwAvg,rdnw)
         call iamas_timer_stop('mono_work_prep')
         ! print *,"start precomm",trim(package_name)
         call iamas_timer_start('mono_precomm')
         call advance_scalars_mono_precomm_kokkos_f(maxEdges,nCells, nEdges, nVertLevels_dummy, dt, 			                        &
            cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, 								                                 &
            cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, 	                        &
            coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old, 			                        &
            rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell, 			                           &
            edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge, 					                           &
            advCellsForEdge, adv_coefs, adv_coefs_3rd,scale_arr,scalar_old, scalar_new, 				                                 &
            s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp,                                                            &
            scale_array_scalars, scalar_new_arr_scalars, scalar_old_arr_scalars, flux_array_scalars,wdtn_array_scalars,             & 
            bdyMaskCell, bdyMaskEdge, 																		                                          &
            advance_density, config_apply_lbcs,rho_zz_int)
         call iamas_timer_stop('mono_precomm')
         ! print *,"end precomm",trim(package_name)
         ! print *,"start comm",trim(package_name)
         if(config_adv_mono_comm) then
            call iamas_timer_start('mono_halo')
            call atm_advance_scalars_mono_work_comm(block,num_scalars_dummy,nCells,nVertLevels_dummy,scale_array_scalars)
            call iamas_timer_stop('mono_halo')
         endif
         ! print *,"end comm",trim(package_name)
         ! print *,"start afcomm",trim(package_name)
         call iamas_timer_start('mono_afcomm')
         call advance_scalars_mono_afcomm_kokkos_f(maxEdges, nCells, nEdges, nVertLevels_dummy, dt, 			                        &
            cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, 								                                 &
            cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, 	                        &
            coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old, 			                        &
            rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell, 			                           &
            edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge, 					                           &
            advCellsForEdge, adv_coefs, adv_coefs_3rd, scale_arr, scalar_old, scalar_new, 			                                 &
            s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp,                                                            &
            scale_array_scalars, scalar_new_arr_scalars, scalar_old_arr_scalars, flux_array_scalars,wdtn_array_scalars,             &        
            bdyMaskCell, bdyMaskEdge, 																		                                          &
            advance_density, config_apply_lbcs, config_adv_mono_comm,rho_zz_int)
         call iamas_timer_stop('mono_afcomm')
         ! print *,"end afcomm",trim(package_name)
         ! call atm_advance_scalars_mono_work(block, state, package_name, nCells, nEdges, nVertLevels, dt, 	&
         ! 	cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, 								         &
         ! 	cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, 	&
         ! 	coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old, 			&
         ! 	rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell, 			   &
         ! 	edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge, 					   &
         ! 	advCellsForEdge, adv_coefs, adv_coefs_3rd, scalar_old, scalar_new, s_max, s_min, 				   &
         ! 	wdtn_arr, scale_arr, flux_arr, flux_upwind_tmp, flux_tmp, 										         &
         ! 	bdyMaskCell, bdyMaskEdge, 																		                  &
         ! 	config_adv_mono_comm, 																			                  &
         ! 	advance_density, rho_zz_int)
         deallocate(scale_array_scalars)
         deallocate(scalar_new_arr_scalars)
         deallocate(scalar_old_arr_scalars)
         deallocate(flux_array_scalars)
         deallocate(wdtn_array_scalars)
      end if
   end subroutine atm_advance_scalars_mono

! xinqu added
   subroutine atm_advance_scalars_mono_work_comm(block,num_scalars_dummy,nCells,nVertLevels_dummy,scale_arr_scalars)
      type (block_type), intent(inout), target :: block
      integer, intent(in)                  :: nCells           ! for allocating stack variables
      integer, intent(in)                  :: nVertLevels_dummy ! for allocating stack variables
      integer, intent(in)                  :: num_scalars_dummy
      real (kind=RKIND), dimension(nVertLevels_dummy,2,num_scalars_dummy,nCells+1),intent(inout), target :: scale_arr_scalars
      type (field4DReal), pointer :: tempField
      type (field4DReal), target :: tempFieldTarget
      tempField => tempFieldTarget

      tempField % block => block
      tempField % dimSizes(1) = nVertLevels_dummy
      tempField % dimSizes(2) = 2
      tempField % dimSizes(3) = num_scalars_dummy
      tempField % dimSizes(4) = nCells
      tempField % sendList => block % parinfo % cellsToSend
      tempField % recvList => block % parinfo % cellsToRecv
      tempField % copyList => block % parinfo % cellsToCopy
      tempField % prev => null()
      tempField % next => null()
      tempField % isActive = .true.

      tempField % array => scale_arr_scalars
      call iamas_dmpar_exch_halo_field(tempField, (/ 1 /))
   end subroutine atm_advance_scalars_mono_work_comm





! xinqu added
   subroutine atm_advance_scalars_mono_work_prep(state,package_name,num_scalars_dummy,nCells,nEdges,nVertLevels_dummy,advance_density,&
                                       scalar_tend,scalars_old,scalars_new,dt,rho_zz_old,rho_zz_int,rho_zz_new,cellStart,cellEnd,cellSolveStart,cellSolveEnd,nEdgesOnCell,&
                                       edgesOnCell,edgesOnCell_sign,uhAvg,dvEdge,invAreaCell,wwAvg,rdnw)
      use iamas_atm_dimensions
      type (iamas_pool_type), intent(inout) :: state
      character(len=*), intent(in)         :: package_name
      integer, intent(in)                  :: nCells           ! for allocating stack variables
      integer, intent(in)                  :: nEdges           ! for allocating stack variables
      integer, intent(in)                  :: nVertLevels_dummy ! for allocating stack variables
      integer, intent(in)                  :: num_scalars_dummy
      real (kind=RKIND), intent(in)        :: dt
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      logical, intent(in), optional :: advance_density
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout), optional :: rho_zz_int

      integer :: i, iCell
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout) :: scalar_tend
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(in) :: uhAvg
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: rho_zz_old,rho_zz_new
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(in) :: wwAvg
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge, invAreaCell
      integer, dimension(:,:), intent(in) :: edgesOnCell
      real (kind=RKIND), dimension(:,:), intent(in) :: edgesOnCell_sign

      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout) :: scalars_old,scalars_new
      type (field3DReal), pointer :: scalars_old_field

      real (kind=RKIND), dimension(nVertLevels), intent(in) :: rdnw
      integer, dimension(:), intent(in) :: nEdgesOnCell
      logical :: local_advance_density
      if (present(advance_density)) then
         local_advance_density = advance_density
      else
         local_advance_density = .true.
      end if

 call iamas_timer_start('prep_get_field')
      call iamas_pool_get_field(state, trim(package_name), scalars_old_field, 1)
 call iamas_timer_stop('prep_get_field')

      !  for positive-definite or monotonic option, we first update scalars using the tendency from sources other than
      !  the resolved transport (these should constitute a positive definite update).  
      !  Note, however, that we enforce positive-definiteness in this update.
      !  The transport will maintain this positive definite solution and optionally, shape preservation (monotonicity).

 call iamas_timer_start('prep_source_update')
      do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
      do k = 1,nVertLevels_dummy
!DIR$ IVDEP
      do iScalar = 1,num_scalars_dummy

#ifndef DO_PHYSICS
!TBH:  Michael, would you please check this change?  Our test uses -DDO_PHYSICS
!TBH:  so this code is not executed.  The change avoids redundant work.  
         scalar_tend(iScalar,k,iCell) = 0.0  !  testing purposes - we have no sources or sinks
#endif
         scalars_old(iScalar,k,iCell) = scalars_old(iScalar,k,iCell)+dt*scalar_tend(iScalar,k,iCell) / rho_zz_old(k,iCell)
         scalar_tend(iScalar,k,iCell) = 0.0
      end do
      end do
      end do
 call iamas_timer_stop('prep_source_update')


 call iamas_timer_start('prep_source_halo')
!$OMP BARRIER
!$OMP MASTER
      call iamas_dmpar_exch_halo_field(scalars_old_field)
!$OMP END MASTER
!$OMP BARRIER
 call iamas_timer_stop('prep_source_halo')


      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new values, update starts from scalar_old
      !

 call iamas_timer_start('prep_density_update')
      if (local_advance_density) then
         if (.not.present(rho_zz_int)) then
            call iamas_log_write('Error: rho_zz_int not supplied to atm_advance_scalars_mono_work( ) when advance_density=.true.', messageType=iAMAS_LOG_CRIT)
         end if

         !  begin with update of density
         do iCell=cellStart,cellEnd
            rho_zz_int(:,iCell) = 0.0
         end do
!$OMP BARRIER
         do iCell=cellSolveStart,cellSolveEnd
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
   
!DIR$ IVDEP
               do k=1,nVertLevels
                  rho_zz_int(k,iCell) = rho_zz_int(k,iCell) - edgesOnCell_sign(i,iCell) * uhAvg(k,iEdge) * dvEdge(iEdge) * invAreaCell(iCell)
               end do
               
            end do
         end do
         do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
            do k=1,nVertLevels
               rho_zz_int(k,iCell) = rho_zz_old(k,iCell) + dt*( rho_zz_int(k,iCell) - rdnw(k)*(wwAvg(k+1,iCell)-wwAvg(k,iCell)) )
            end do
         end do
!$OMP BARRIER
      end if
 call iamas_timer_stop('prep_density_update')


   end subroutine atm_advance_scalars_mono_work_prep

   subroutine atm_advance_scalars_mono_work_new(block, state, package_name, num_scalars_dummy, dt, &
                                   coef_3rd_order, nCells, nEdges, nVertLevels_dummy, nCellsSolve, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                   nEdgesOnCell, nAdvCellsForEdge, bdyMaskCell, bdyMaskEdge, &
                                   cellsOnEdge, cellsOnCell, edgesOnCell, advCellsForEdge, &
                                   dvEdge, invAreaCell, edgesOnCell_sign, adv_coefs, adv_coefs_3rd, &
                                   fnm, fnp, rdnw,&
                                   scalar_tend, uhavg, wwavg, rho_zz_old, rho_zz_new, &
                                   scalars_old, scalars_new, advance_density, rho_zz_int, &
                                   tracer_old, tracer_new, &
                                   s_max, s_min, wdtn_arr, flux_arr, flux_upwind_tmp, flux_tmp, scale_arr, &
                                   scale_arr_tracers, tracer_new_tracers, wdtn_arr_tracers, flux_arr_tracers)

      use iamas_atm_dimensions

      implicit none

      type (block_type), intent(inout), target :: block
      type (iamas_pool_type), intent(inout)     :: state
      character(len=*), intent(in)         :: package_name
      !constants
      integer, intent(in)        :: num_scalars_dummy
      !config
      real (kind=RKIND), intent(in) :: dt
      real (kind=RKIND), intent(in) :: coef_3rd_order
      !mesh
      integer, intent(in)        :: nCells           ! for allocating stack variables
      integer, intent(in)        :: nEdges           ! for allocating stack variables
      integer, intent(in)        :: nVertLevels_dummy ! for allocating stack variables
      integer, intent(in)        :: nCellsSolve
      integer, intent(in)        :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in)        :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd

      integer, dimension(:),   intent(in) :: nEdgesOnCell, nAdvCellsForEdge
      integer, dimension(:),   intent(in) :: bdyMaskCell, bdyMaskEdge ! regional_iAMAS addition
      integer, dimension(:,:), intent(in) :: cellsOnEdge, cellsOnCell, edgesOnCell, advCellsForEdge
      real (kind=RKIND), dimension(:),   intent(in) :: dvEdge, invAreaCell
      real (kind=RKIND), dimension(:,:), intent(in) :: edgesOnCell_sign
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs, adv_coefs_3rd
      real (kind=RKIND), dimension(nVertLevels), intent(in) :: fnm, fnp, rdnw

      !tend
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout) :: scalar_tend
      !diagnostic
      real (kind=RKIND), dimension(nVertLevels,nEdges+1),   intent(in) :: uhAvg
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(in) :: wwAvg
      !state
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: rho_zz_old, rho_zz_new
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout) :: scalars_old, scalars_new
      !optional
      logical, intent(in), optional :: advance_density
      real (kind=RKIND), dimension(nVertLevels,nCells+1),  intent(inout), optional :: rho_zz_int
      ! Used in atm_advance_scalars_mono
      real (kind=RKIND), dimension(nVertLevels,nCells+1),  intent(inout) :: tracer_old, tracer_new
      real (kind=RKIND), dimension(nVertLevels,nCells+1),  intent(inout) :: s_max, s_min
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1),intent(inout) :: wdtn_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1),  intent(inout) :: flux_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1),  intent(inout) :: flux_upwind_tmp, flux_tmp
      real (kind=RKIND), dimension(nVertLevels,2,nCells+1),intent(inout), target :: scale_arr

      real (kind=RKIND), dimension(nVertLevels,2,num_scalars_dummy,nCells+1), intent(inout), target :: scale_arr_tracers
      real (kind=RKIND), dimension(nVertLevels,nCells+1,num_scalars_dummy),   intent(inout)   :: tracer_new_tracers
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1,num_scalars_dummy), intent(inout)   :: wdtn_arr_tracers
      real (kind=RKIND), dimension(nVertLevels,nEdges+1,num_scalars_dummy),   intent(inout)   :: flux_arr_tracers

      !Local Variables
      integer :: ii,jj
      integer :: i, k, iCell, iEdge, iScalar, iTracer, cell1, cell2
      integer :: icellmax, kmax        !DEBUG_TRANSPORT
      real (kind=RKIND) :: scmin,scmax !DEBUG_TRANSPORT
      logical :: local_advance_density

      integer, dimension(10) :: ica
      real (kind=RKIND), dimension(10,2) :: swa

      real (kind=RKIND) :: tracer_weight, scale_factor
      real (kind=RKIND) :: tracer_comm_start_time, tracer_comm_stop_time, tracer_comm_time
      real (kind=RKIND) :: flux, flux_upwind
      real (kind=RKIND), dimension(nVertLevels) :: flux_upwind_arr

      !parameter
      integer, parameter :: SCALE_IN = 1, SCALE_OUT = 2
      real (kind=RKIND), parameter :: eps=1.e-20
      !pointer
      type (field3DReal), pointer :: scalars_old_field

      type (field4DReal), pointer :: tempField
      type (field4DReal), target  :: tempFieldTarget

      !construct simple function
      real (kind=RKIND) :: flux3, flux4
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3
      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
          ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0

      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0

      tracer_comm_time = 0.0_RKIND

      if (present(advance_density)) then
         local_advance_density = advance_density
      else
         local_advance_density = .true.
      end if

      !call iamas_pool_get_field(state, 'scalars', scalars_old_field, 1)
      call iamas_pool_get_field(state, trim(package_name), scalars_old_field, 1)

      !  for positive-definite or monotonic option, we first update scalars using the tendency from sources other than
      !  the resolved transport (these should constitute a positive definite update).
      !  Note, however, that we enforce positive-definiteness in this update.
      !  The transport will maintain this positive definite solution and optionally, shape preservation (monotonicity).

      do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
      do k = 1,nVertLevels
!DIR$ IVDEP
      do iScalar = 1,num_scalars_dummy
         scalars_old(iScalar,k,iCell) = scalars_old(iScalar,k,iCell)+dt*scalar_tend(iScalar,k,iCell) / rho_zz_old(k,iCell)
         scalar_tend(iScalar,k,iCell) = 0.0
      end do
      end do
      end do


!$OMP BARRIER
!$OMP MASTER
      call iamas_dmpar_exch_halo_field(scalars_old_field)
!$OMP END MASTER
!$OMP BARRIER

      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new values, update starts from scalar_old
      !

      if (local_advance_density) then
         if (.not.present(rho_zz_int)) then
            call iamas_log_write('Error: rho_zz_int not supplied to atm_advance_scalars_and_mono_work( ) when advance_density=.true.', messageType=iAMAS_LOG_CRIT)
         end if

         !  begin with update of density
         do iCell=cellStart,cellEnd
            rho_zz_int(:,iCell) = 0.0
         end do
!$OMP BARRIER
         do iCell=cellSolveStart,cellSolveEnd
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

!DIR$ IVDEP
               do k=1,nVertLevels
                  rho_zz_int(k,iCell) = rho_zz_int(k,iCell) - edgesOnCell_sign(i,iCell) * uhAvg(k,iEdge) * dvEdge(iEdge) * invAreaCell(iCell)
               end do

            end do
         end do
         do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
            do k=1,nVertLevels
               rho_zz_int(k,iCell) = rho_zz_old(k,iCell) + dt*( rho_zz_int(k,iCell) - rdnw(k)*(wwAvg(k+1,iCell)-wwAvg(k,iCell)) )
            end do
         end do
!$OMP BARRIER
      end if


      do iTracer = 1, num_scalars_dummy
         do iCell=cellStart,cellEnd
!DIR$ IVDEP
             do k=1,nVertLevels
                 tracer_old(k,iCell) = scalars_old(iTracer,k,iCell)
                 tracer_new(k,iCell) = scalars_new(iTracer,k,iCell)
             end do
         end do

#ifdef DEBUG_TRANSPORT
         scmin = tracer_old(1,1)
         scmax = tracer_old(1,1)
         do iCell = 1, nCells
         do k=1, nVertLevels
            scmin = min(scmin,tracer_old(k,iCell))
            scmax = max(scmax,tracer_old(k,iCell))
         end do
         end do
         write(0,*) ' scmin, scmin old in ',scmin,scmax

         scmin = tracer_new(1,1)
         scmax = tracer_new(1,1)
         do iCell = 1, nCells
         do k=1, nVertLevels
            scmin = min(scmin,tracer_new(k,iCell))
            scmax = max(scmax,tracer_new(k,iCell))
         end do
         end do
         write(0,*) ' scmin, scmin new in ',scmin,scmax
#endif
         !
         !  vertical flux divergence, and min and max bounds for flux limiter
         !
         do iCell=cellSolveStart,cellSolveEnd

            ! zero flux at top and bottom
            wdtn_arr(1,iCell)             = 0.0
            wdtn_arr(nVertLevels+1,iCell) = 0.0

            k = 1
            s_max(k,iCell) = max(tracer_old(1,iCell),tracer_old(2,iCell))
            s_min(k,iCell) = min(tracer_old(1,iCell),tracer_old(2,iCell))

            k = 2
            wdtn_arr(k,iCell) = wwAvg(k,iCell)*(fnm(k)*tracer_new(k,iCell)+fnp(k)*tracer_new(k-1,iCell))
            s_max(k,iCell) = max(tracer_old(k-1,iCell),tracer_old(k,iCell),tracer_old(k+1,iCell))
            s_min(k,iCell) = min(tracer_old(k-1,iCell),tracer_old(k,iCell),tracer_old(k+1,iCell))

!DIR$ IVDEP
            do k=3,nVertLevels-1
               wdtn_arr(k,iCell) = flux3( tracer_new(k-2,iCell),tracer_new(k-1,iCell),  &
                                      tracer_new(k  ,iCell),tracer_new(k+1,iCell),  &
                                      wwAvg(k,iCell), coef_3rd_order )
               s_max(k,iCell) = max(tracer_old(k-1,iCell),tracer_old(k,iCell),tracer_old(k+1,iCell))
               s_min(k,iCell) = min(tracer_old(k-1,iCell),tracer_old(k,iCell),tracer_old(k+1,iCell))
            end do

            k = nVertLevels
            wdtn_arr(k,iCell) = wwAvg(k,iCell)*(fnm(k)*tracer_new(k,iCell)+fnp(k)*tracer_new(k-1,iCell))
            s_max(k,iCell) = max(tracer_old(k,iCell),tracer_old(k-1,iCell))
            s_min(k,iCell) = min(tracer_old(k,iCell),tracer_old(k-1,iCell))

            !
            ! pull s_min and s_max from the (horizontal) surrounding cells
            !

            ! special treatment of calculations involving hexagonal cells
            ! original code retained in select "default" case
            select case(nEdgesOnCell(iCell))
            case(6)
!DIR$ IVDEP
               do k=1, nVertLevels
                  s_max(k,iCell) = max(s_max(k,iCell), &
                       tracer_old(k, cellsOnCell(1,iCell)), &
                       tracer_old(k, cellsOnCell(2,iCell)), &
                       tracer_old(k, cellsOnCell(3,iCell)), &
                       tracer_old(k, cellsOnCell(4,iCell)), &
                       tracer_old(k, cellsOnCell(5,iCell)), &
                       tracer_old(k, cellsOnCell(6,iCell)))
                  s_min(k,iCell) = min(s_min(k,iCell), &
                       tracer_old(k, cellsOnCell(1,iCell)), &
                       tracer_old(k, cellsOnCell(2,iCell)), &
                       tracer_old(k, cellsOnCell(3,iCell)), &
                       tracer_old(k, cellsOnCell(4,iCell)), &
                       tracer_old(k, cellsOnCell(5,iCell)), &
                       tracer_old(k, cellsOnCell(6,iCell)))
               enddo

            case default
               do i=1, nEdgesOnCell(iCell)
!DIR$ IVDEP
                  do k=1, nVertLevels
                     s_max(k,iCell) = max(s_max(k,iCell),tracer_old(k, cellsOnCell(i,iCell)))
                     s_min(k,iCell) = min(s_min(k,iCell),tracer_old(k, cellsOnCell(i,iCell)))
                  end do
               end do
            end select

         end do

!$OMP BARRIER

         !
         !  horizontal flux divergence
         !

         do iEdge=edgeStart,edgeEnd

            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then  ! only for owned cells

               ! special treatment of calculations involving edges between hexagonal cells
               ! original code retained in select "default" case
               ! be sure to see additional declarations near top of subroutine
               select case(nAdvCellsForEdge(iEdge))
               case(10)
                  do jj=1,10
                     ica(jj)    = advCellsForEdge(jj,iEdge)
                     swa(jj,1)  = adv_coefs(jj,iEdge) + adv_coefs_3rd(jj,iEdge)
                     swa(jj,2)  = adv_coefs(jj,iEdge) - adv_coefs_3rd(jj,iEdge)
                  enddo
                  do k=1,nVertLevels
                     ii = merge(1, 2, uhAvg(k,iEdge) > 0)
                     flux_arr(k,iEdge) = uhAvg(k,iEdge)*( &
                          swa(1,ii)*tracer_new(k,ica(1)) + swa(2,ii)*tracer_new(k,ica(2)) + &
                          swa(3,ii)*tracer_new(k,ica(3)) + swa(4,ii)*tracer_new(k,ica(4)) + &
                          swa(5,ii)*tracer_new(k,ica(5)) + swa(6,ii)*tracer_new(k,ica(6)) + &
                          swa(7,ii)*tracer_new(k,ica(7)) + swa(8,ii)*tracer_new(k,ica(8)) + &
                          swa(9,ii)*tracer_new(k,ica(9)) + swa(10,ii)*tracer_new(k,ica(10)))
                  enddo

               case default
                  do k=1,nVertLevels
                     flux_arr(k,iEdge) = 0.0_RKIND
                  enddo
                  do i=1,nAdvCellsForEdge(iEdge)
                     iCell = advCellsForEdge(i,iEdge)
!DIR$ IVDEP
                     do k=1,nVertLevels
                        tracer_weight = uhAvg(k,iEdge)*(adv_coefs(i,iEdge) + sign(1.0_RKIND,uhAvg(k,iEdge))*adv_coefs_3rd(i,iEdge))
                        flux_arr(k,iEdge) = flux_arr(k,iEdge) + tracer_weight* tracer_new(k,iCell)
                     end do
                  end do
               end select

            else
               flux_arr(:,iEdge) = 0.0_RKIND
            end if

         end do

!$OMP BARRIER

         !
         !  vertical flux divergence for upwind update, we will put upwind update into tracer_new, and put factor of dt in fluxes
         !

         do iCell=cellSolveStart,cellSolveEnd

            k = 1
            tracer_new(k,iCell) = tracer_old(k,iCell) * rho_zz_old(k,iCell)

!DIR$ IVDEP
            do k = 2, nVertLevels
               tracer_new(k,iCell) = tracer_old(k,iCell)*rho_zz_old(k,iCell)
               flux_upwind_arr(k) = dt*(max(0.0_RKIND,wwAvg(k,iCell))*tracer_old(k-1,iCell) + min(0.0_RKIND,wwAvg(k,iCell))*tracer_old(k,iCell))
            end do
            do k = 1, nVertLevels-1
               tracer_new(k,iCell) = tracer_new(k,iCell) - flux_upwind_arr(k+1)*rdnw(k)
            end do
!DIR$ IVDEP
            do k = 2, nVertLevels
               tracer_new(k  ,iCell) = tracer_new(k  ,iCell) + flux_upwind_arr(k)*rdnw(k)
               wdtn_arr(k,iCell) = dt*wdtn_arr(k,iCell) - flux_upwind_arr(k)
            end do

            !
            ! scale_arr(SCALE_IN,:,:) and scale_arr(SCALE_OUT:,:) are used here to store the incoming and outgoing perturbation flux 
            ! contributions to the update:  first the vertical flux component, then the horizontal
            !

!DIR$ IVDEP
            do k=1,nVertLevels
               scale_arr(k,SCALE_IN, iCell) = - rdnw(k)*(min(0.0_RKIND,wdtn_arr(k+1,iCell))-max(0.0_RKIND,wdtn_arr(k,iCell)))
               scale_arr(k,SCALE_OUT,iCell) = - rdnw(k)*(max(0.0_RKIND,wdtn_arr(k+1,iCell))-min(0.0_RKIND,wdtn_arr(k,iCell)))
            end do

         end do

         !
         !  horizontal flux divergence for upwind update
         !

         !  upwind flux computation
         do iEdge=edgeStart,edgeEnd
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
            do k=1, nVertLevels
               flux_upwind_tmp(k,iEdge) = dvEdge(iEdge) * dt *   &
                      (max(0.0_RKIND,uhAvg(k,iEdge))*tracer_old(k,cell1) + min(0.0_RKIND,uhAvg(k,iEdge))*tracer_old(k,cell2))
               flux_tmp(k,iEdge) = dt * flux_arr(k,iEdge) - flux_upwind_tmp(k,iEdge)
            end do

            if( config_apply_lbcs .and. (bdyMaskEdge(iEdge) == nRelaxZone) .or. (bdyMaskEdge(iEdge) == nRelaxZone-1) ) then
               flux_tmp(:,iEdge) = 0.
               flux_arr(:,iEdge) = flux_upwind_tmp(:,iEdge)
            end if

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then  ! only for owned cells
!DIR$ IVDEP
               do k=1, nVertLevels
                  flux_upwind = dvEdge(iEdge) * dt *   &
                         (max(0.0_RKIND,uhAvg(k,iEdge))*tracer_old(k,cell1) + min(0.0_RKIND,uhAvg(k,iEdge))*tracer_old(k,cell2))
                  flux_arr(k,iEdge) = dt*flux_arr(k,iEdge) - flux_upwind
               end do
            end if
         end do

!$OMP BARRIER
         do iCell=cellSolveStart,cellSolveEnd
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

!DIR$ IVDEP
               do k=1, nVertLevels
                  tracer_new(k,iCell) = tracer_new(k,iCell) - edgesOnCell_sign(i,iCell) * flux_upwind_tmp(k,iEdge) * invAreaCell(iCell)
 
                  scale_arr(k,SCALE_OUT,iCell) = scale_arr(k,SCALE_OUT,iCell) &
                                                 - max(0.0_RKIND,edgesOnCell_sign(i,iCell)*flux_tmp(k,iEdge)) * invAreaCell(iCell)
                  scale_arr(k,SCALE_IN, iCell) = scale_arr(k,SCALE_IN, iCell) &
                                                 - min(0.0_RKIND,edgesOnCell_sign(i,iCell)*flux_tmp(k,iEdge)) * invAreaCell(iCell)
               end do

            end do
         end do

         !
         !  next, the limiter
         !

         ! simplification of limiter calculations
         ! worked through algebra and found equivalent form
         ! added benefit that it should address ifort single prec overflow issue
         if (local_advance_density) then
            do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
               do k = 1, nVertLevels

                  scale_factor = (s_max(k,iCell)*rho_zz_int(k,iCell) - tracer_new(k,iCell)) / &
                       (scale_arr(k,SCALE_IN,iCell)  + eps)
                  scale_arr(k,SCALE_IN,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )

                  scale_factor = (s_min(k,iCell)*rho_zz_int(k,iCell) - tracer_new(k,iCell)) / &
                       (scale_arr(k,SCALE_OUT,iCell) - eps)
                  scale_arr(k,SCALE_OUT,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )
               end do
            end do
         else
            do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
               do k = 1, nVertLevels

                  scale_factor = (s_max(k,iCell)*rho_zz_new(k,iCell) - tracer_new(k,iCell)) / &
                       (scale_arr(k,SCALE_IN,iCell)  + eps)
                  scale_arr(k,SCALE_IN,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )

                  scale_factor = (s_min(k,iCell)*rho_zz_new(k,iCell) - tracer_new(k,iCell)) / &
                       (scale_arr(k,SCALE_OUT,iCell) - eps)
                  scale_arr(k,SCALE_OUT,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )
               end do
            end do
         end if

         ! Expanding necessary variables' dimension for 'skip' communication !J.Gu
         do iCell=cellStart,cellEnd
             do k = 1, nVertLevels
                 scale_arr_tracers(k,SCALE_OUT,iTracer,iCell) = scale_arr(k,SCALE_OUT,iCell)
                 scale_arr_tracers(k,SCALE_IN ,iTracer,iCell) = scale_arr(k,SCALE_IN ,iCell)
                 tracer_new_tracers(k,iCell,iTracer)          = tracer_new(k,iCell)
             end do
         end do

         do iCell=cellSolveStart,cellSolveEnd
             do k = 1, nVertLevels
                 wdtn_arr_tracers(k,iCell,iTracer) = wdtn_arr(k,iCell)
             end do
         end do

         do iEdge=edgeStart,edgeEnd
             do k = 1, nVertLevels
                 flux_arr_tracers(k,iEdge,iTracer) = flux_arr(k,iEdge)
             end do
         end do
      end do !  loop over tracers

         !
         !  communicate scale factors here.
         !  communicate only first halo row in these next two exchanges
         !
!$OMP BARRIER
!$OMP MASTER

         call iamas_dmpar_get_time(tracer_comm_start_time)
         tempField => tempFieldTarget

         tempField % block => block
         tempField % dimSizes(1) = nVertLevels
         tempField % dimSizes(2) = 2
         tempField % dimSizes(3) = num_scalars_dummy
         tempField % dimSizes(4) = nCells
         tempField % sendList => block % parinfo % cellsToSend
         tempField % recvList => block % parinfo % cellsToRecv
         tempField % copyList => block % parinfo % cellsToCopy
         tempField % prev => null()
         tempField % next => null()
         tempField % isActive = .true.

         tempField % array => scale_arr_tracers
         call iamas_dmpar_exch_halo_field(tempField, (/ 1 /))
         call iamas_dmpar_get_time(tracer_comm_stop_time)
         tracer_comm_time = tracer_comm_time + real(tracer_comm_stop_time - tracer_comm_start_time, RKIND)
!$OMP ENDMASTER
!$OMP BARRIER
      do iTracer = 1, num_scalars_dummy
         do iCell=cellStart,cellEnd
             do k = 1, nVertLevels
                  scale_arr(k,SCALE_OUT,iCell) = scale_arr_tracers(k,SCALE_OUT,iTracer,iCell)
                  scale_arr(k,SCALE_IN ,iCell) = scale_arr_tracers(k,SCALE_IN ,iTracer,iCell)
                  tracer_new(k,iCell)  = tracer_new_tracers(k,iCell,iTracer)
             end do
         end do

         do iCell=cellSolveStart,cellSolveEnd
             do k = 1, nVertLevels
                  wdtn_arr(k,iCell) = wdtn_arr_tracers(k,iCell,iTracer)
             end do
         end do

         do iEdge=edgeStart,edgeEnd
             do k = 1, nVertLevels
                  flux_arr(k,iEdge)= flux_arr_tracers(k,iEdge,iTracer)
             end do
         end do
        !
        !  rescale the horizontal fluxes
        !

        ! moved assignment to scalar_new from separate loop (see commented code below)
        ! into the following loops. Avoids having to save elements of flux array

        do iEdge=edgeStart,edgeEnd
           cell1 = cellsOnEdge(1,iEdge)
           cell2 = cellsOnEdge(2,iEdge)
           if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then
!DIR$ IVDEP
                do k = 1, nVertLevels
                   flux = flux_arr(k,iEdge)
                   flux = max(0.0_RKIND,flux) * min(scale_arr(k,SCALE_OUT,cell1), scale_arr(k,SCALE_IN, cell2)) &
                        + min(0.0_RKIND,flux) * min(scale_arr(k,SCALE_IN, cell1), scale_arr(k,SCALE_OUT,cell2))
                   flux_arr(k,iEdge) = flux
                end do
           end if
        end do
        !
        ! rescale the vertical flux
        !
!$OMP BARRIER
         do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
            do k = 2, nVertLevels
               flux = wdtn_arr(k,iCell)
               flux = max(0.0_RKIND,flux) * min(scale_arr(k-1,SCALE_OUT,iCell), scale_arr(k  ,SCALE_IN,iCell)) &
                    + min(0.0_RKIND,flux) * min(scale_arr(k  ,SCALE_OUT,iCell), scale_arr(k-1,SCALE_IN,iCell))
               wdtn_arr(k,iCell) = flux
            end do
         end do


         !
         !  do the chem update now that we have the fluxes
         !
         do iCell=cellSolveStart,cellSolveEnd
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
!DIR$ IVDEP
               do k=1,nVertLevels
                  tracer_new(k,iCell) = tracer_new(k,iCell) - edgesOnCell_sign(i,iCell)*flux_arr(k,iEdge) * invAreaCell(iCell)
               end do
            end do

            if (local_advance_density) then
!DIR$ IVDEP
                  do k=1,nVertLevels
                     tracer_new(k,iCell) = (   tracer_new(k,iCell) + (-rdnw(k)*(wdtn_arr(k+1,iCell)-wdtn_arr(k,iCell)) ) )/rho_zz_int(k,iCell)
                  end do
            else
!DIR$ IVDEP
                  do k=1,nVertLevels
                     tracer_new(k,iCell) = (   tracer_new(k,iCell) + (-rdnw(k)*(wdtn_arr(k+1,iCell)-wdtn_arr(k,iCell)) ) )/rho_zz_new(k,iCell)
                  end do
            end if
         end do

#ifdef DEBUG_TRANSPORT
         scmin = tracer_new(1,1)
         scmax = tracer_new(1,1)
         do iCell = 1, nCellsSolve
         do k=1, nVertLevels
            scmax = max(scmax,tracer_new(k,iCell))
            scmin = min(scmin,tracer_new(k,iCell))
            if (s_max(k,iCell) < tracer_new(k,iCell)) then
               write(32,*) ' over - k,iCell,s_min,s_max,tracer_new ',k,iCell,s_min(k,iCell),s_max(k,iCell),tracer_new(k,iCell)
            end if
            if (s_min(k,iCell) > tracer_new(k,iCell)) then
               write(32,*) ' under - k,iCell,s_min,s_max,tracer_new ',k,iCell,s_min(k,iCell),s_max(k,iCell),tracer_new(k,iCell)
            end if
         end do
         end do
         write(0,*) ' scmin, scmax new out ',scmin,scmax
         write(0,*) ' icell_min, k_min ',icellmax, kmax
#endif

         ! the update should be positive definite. but roundoff can sometimes leave small negative values
         ! hence the enforcement of PD in the copy back to the model state.
!$OMP BARRIER

         do iCell=cellStart,cellEnd
             if(bdyMaskCell(iCell) <= nSpecZone) then ! regional_iAMAS does spec zone update after transport.
                do k=1, nVertLevels
                    scalars_new(iTracer,k,iCell) = max(0.0_RKIND,tracer_new(k,iCell))
                end do
             end if
         end do
      end do !  loop over tracers
      call iamas_log_write("--- Timing for tracer communication: $r",realArgs=(/tracer_comm_time/))
   end subroutine atm_advance_scalars_mono_work_new

   subroutine atm_advance_scalars_tvd_ffsl( tend, state, diag, mesh, configs, package_name, num_scalars, nCells, nVertLevels, dt, &
                                       weight_old, weight_new, weight_flux, &
                                       cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                       cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                       horiz_flux_arr)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   !
   ! Integrate scalar equations - explicit transport plus other tendencies
   !
   !  Wrapper for atm_advance_scalars_tvd_ffsl_work() to de-reference pointers
   !
   !  update:
   !  24 Mar 2026: added by gdz_li (ligudongze@mail.ustc.edu.cn)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      implicit none

      type (iamas_pool_type), intent(in) :: tend
      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(in) :: diag
      type (iamas_pool_type), intent(in) :: mesh
      type (iamas_pool_type), intent(in) :: configs
      character(len=*), intent(in) :: package_name
      integer, intent(in) :: num_scalars      ! for allocating stack variables
      integer, intent(in) :: nCells           ! for allocating stack variables
      integer, intent(in) :: nVertLevels      ! for allocating stack variables
      real (kind=RKIND) :: dt
      real (kind=RKIND), intent(in) :: weight_old, weight_new, weight_flux
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: horiz_flux_arr

      integer :: i, j, iCell, iAdvCell, iEdge, k, iScalar, cell1, cell2
      real (kind=RKIND), dimension(:), pointer :: invAreaCell
      real (kind=RKIND) :: rho_zz_new_inv

      real (kind=RKIND) :: scalar_weight

      real (kind=RKIND), dimension(:,:,:), pointer :: scalar_old, scalar_new, scalar_tend_save
      real (kind=RKIND), dimension(:,:,:), pointer :: grad_wgt
      real (kind=RKIND), dimension(:,:), pointer :: uhAvg, rho_zz_old, rho_zz_new, wwAvg
      real (kind=RKIND), dimension(:), pointer :: dvEdge, dcEdge
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnCell

      integer, dimension(:,:), pointer :: edgesOnCell
      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      real (kind=RKIND), dimension( num_scalars, nVertLevels + 1 ) :: wdtn_scalar
      integer, pointer :: nCellsSolve, nEdges

      real (kind=RKIND), dimension(:), pointer :: fnm, fnp, rdnw, dnw, rdnu

      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge    ! regional_iAMAS addition

      call iamas_pool_get_array(state, trim(package_name), scalar_old, 1)
      call iamas_pool_get_array(state, trim(package_name), scalar_new, 2)

      call iamas_pool_get_array(state, 'rho_zz', rho_zz_old, 1)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz_new, 2)
      

      call iamas_pool_get_array(diag, 'ruAvg', uhAvg)
      call iamas_pool_get_array(diag, 'wwAvg', wwAvg)

      call iamas_pool_get_array(mesh, 'grad_wgt', grad_wgt)
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call iamas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call iamas_pool_get_array(tend, trim(package_name)//'_tend', scalar_tend_save)

      call iamas_pool_get_array(mesh, 'fzm', fnm)
      call iamas_pool_get_array(mesh, 'fzp', fnp)
      call iamas_pool_get_array(mesh, 'rdzw', rdnw)
      call iamas_pool_get_array(mesh, 'rdzu', rdnu)

      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)

      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call iamas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)

      call atm_advance_scalars_tvd_ffsl_work(num_scalars, nCells, nVertLevels, dt, &
             weight_old, weight_new, weight_flux, &
             cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
             cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
             scalar_old, scalar_new, rho_zz_old, rho_zz_new, &
             uhAvg, wwAvg, grad_wgt, dvEdge, dcEdge, &
             cellsOnEdge, cellsOnCell, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, invAreaCell, &
             scalar_tend_save, fnm, fnp, rdnw, rdnu, &
             bdyMaskCell, bdyMaskEdge, &
             nCellsSolve, nEdges, horiz_flux_arr)
   end subroutine atm_advance_scalars_tvd_ffsl

   subroutine atm_advance_scalars_tvd_ffsl_work( num_scalars_dummy, nCells, nVertLevels_dummy, dt, &
             weight_old, weight_new, weight_flux, &
             cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
             cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
             scalar_old, scalar_new, rho_zz_old, rho_zz_new, &
             uhAvg, wwAvg, grad_wgt, dvEdge, dcEdge, &
             cellsOnEdge, cellsOnCell, edgesOnCell, nEdgesOnCell, edgesOnCell_sign, invAreaCell, &
             scalar_tend_save, fnm, fnp, rdnw, rdnu, &
             bdyMaskCell, bdyMaskEdge, &
             nCellsSolve, nEdges, horiz_flux_arr)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   !
   ! Integrate scalar equations - transport plus other tendencies
   !
   !  this transport routine is similar to the atm_advance_scalars, except it
   !  adopt TVD method.  This tvd method allows monotonicity but is more efficient than the atm_advance_scalars_mono.
   !
   !  gdz_li 24 Mar 2025 (ligudongze@mail.ustc.edu.cn)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      use iamas_atm_dimensions

      implicit none

      integer, intent(in) :: num_scalars_dummy ! for allocating stack variables
      integer, intent(in) :: nCells           ! for allocating stack variables
      integer, intent(in) :: nVertLevels_dummy ! for allocating stack variables
      real (kind=RKIND), intent(in) :: dt
      real (kind=RKIND), intent(in) :: weight_old, weight_new, weight_flux
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalar_old
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: scalar_new
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout) :: scalar_tend_save
      real (kind=RKIND), dimension(:,:,:), intent(in) :: grad_wgt
      real (kind=RKIND), dimension(:,:), intent(in) :: rho_zz_old
      real (kind=RKIND), dimension(:,:), intent(in) :: uhAvg, wwAvg, rho_zz_new
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge, dcEdge
      integer, dimension(:,:), intent(in) :: cellsOnEdge, cellsOnCell, edgesOnCell
      integer, dimension(:), intent(in) :: nEdgesOnCell
      real (kind=RKIND), dimension(:,:), intent(in) :: edgesOnCell_sign
      real (kind=RKIND), dimension(:), intent(in) :: fnm, fnp, rdnw, rdnu
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nEdges+1), intent(inout) :: horiz_flux_arr
      real (kind=RKIND), dimension(:), intent(in) :: invAreaCell
      integer, intent(in) :: nCellsSolve, nEdges
      integer, dimension(:), intent(in) :: bdyMaskCell, bdyMaskEdge !  regional_iAMAS addition

      integer :: i, j, iCell, iEdge, k, iScalar, cell1, cell2
      integer :: u_index, c_index, d_index, cCell, dCell
      real (kind=RKIND) :: rho_zz_new_inv, scale_tmp
      real (kind=RKIND) :: scalar_diff, r_cd

      real (kind=RKIND), dimension( num_scalars_dummy, nVertLevels + 1 ) :: wdtn_scalar

      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels) :: scalar_tend_column  ! local storage to accumulate tendency
      real (kind=RKIND) :: u_direction, u_positive, u_negative
      real (kind=RKIND) :: grad_upwind, psi_cd
      real (kind=RKIND), parameter :: eps=1.e-25
      !{For vertical flux
      real (kind=RKIND) :: remaining_mass, frac_end, mass_sum_tmp
      integer :: k_tmp, k_s, k_e, k_f
      real (kind=RKIND), dimension(nVertLevels) :: air_mass_cell, qc, dq0, q60, qL, qR
      real (kind=RKIND), dimension(nVertLevels) :: coef0, coef1, coef2
      logical, dimension(nVertLevels) :: cond1, cond2, cond3
      real (kind=RKIND), dimension(nVertLevels+1) :: scalar_interface, air_mass_flux, dir
      real (kind=RKIND), dimension(nVertLevels+1) :: poly1, poly2, poly3
      integer, dimension(nVertLevels+1) :: k_start, k_end, k_frac

      !construct simple function
      real (kind=RKIND) :: flux4
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1 
      !}

      flux4(q_im2, q_im1, q_i, q_ip1) =                     &
          ( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0
      

      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new values, update starts from scalar_old
      !
      !  horizontal flux divergence, accumulate in scalar_tend_column
      do iEdge=edgeStart,edgeEnd
         if( (.not.config_apply_lbcs) .or. (bdyMaskEdge(iEdge) .lt.  nRelaxZone-1) )  then  ! full flux calculation
             horiz_flux_arr(:,:,iEdge) = 0.0
             if(cellsOnEdge(1,iEdge) <= cellEnd .and. cellsOnEdge(2,iEdge) <= cellEnd) then
!DIR$ IVDEP
             do k=1,nVertLevels
                 c_index = nint(1.5_RKIND - sign(0.5_RKIND, uhAvg(k,iEdge)))
                 d_index = nint(1.5_RKIND + sign(0.5_RKIND, uhAvg(k,iEdge)))
                 cCell = cellsOnEdge(c_index,iEdge)
                 dCell = cellsOnEdge(d_index,iEdge)
!DIR$ IVDEP
                 do iScalar=1,num_scalars_dummy
                     scalar_diff = scalar_new(iScalar,k,dCell) - &
                                   scalar_new(iScalar,k,cCell)
                     if(abs(scalar_diff) > eps) then
                         grad_upwind = grad_wgt(1,c_index,iEdge) * scalar_new(iScalar,k,cCell)
                         do j=2,nEdgesOnCell(cCell)+1
                                 grad_upwind = grad_upwind + grad_wgt(j,c_index,iEdge) * scalar_new(iScalar,k,cellsOnCell(j-1,cCell))
                         end do

                         r_cd = 2.0_RKIND * dcEdge(iEdge) * grad_upwind / scalar_diff - 1.0_RKIND
                         ! koren
                         psi_cd = max(0.0_RKIND, min(2.0_RKIND*r_cd, (2.0_RKIND+r_cd)/3.0_RKIND, 2.0_RKIND))
                         horiz_flux_arr(iScalar,k,iEdge) = dvEdge(iEdge) * scalar_new(iScalar,k,cCell) + &
                                                           0.5_RKIND * psi_cd * dvEdge(iEdge) * (scalar_new(iScalar,k,dCell) - scalar_new(iScalar,k,cCell))
                     else
                         horiz_flux_arr(iScalar,k,iEdge) = dvEdge(iEdge) * scalar_new(iScalar,k,cCell)
                     end if
                 end do
             end do
             end if

         else if(config_apply_lbcs .and. (bdyMaskEdge(iEdge) .ge. nRelaxZone-1) .and. (bdyMaskEdge(iEdge) .le. nRelaxZone) ) then
          !  upwind flux evaluation for outermost 2 edges in specified zone
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
            do k=1,nVertLevels
               u_direction = sign(0.5_RKIND,uhAvg(k,iEdge))
               u_positive = dvEdge(iEdge)*abs(u_direction + 0.5_RKIND)
               u_negative = dvEdge(iEdge)*abs(u_direction - 0.5_RKIND)
!DIR$ IVDEP
               do iScalar=1,num_scalars_dummy
                  horiz_flux_arr(iScalar,k,iEdge) = u_positive*scalar_new(iScalar,k,cell1) + u_negative*scalar_new(iScalar,k,cell2)
               end do
            end do

         end if ! end of regional iAMAS test
      end do

!$OMP BARRIER

!  scalar update, for each column sum fluxes over horizontal edges, add physics tendency, and add vertical flux divergence in update.
      do iCell=cellSolveStart,cellSolveEnd
         if(bdyMaskCell(iCell) > nRelaxZone) cycle ! specified zone for regional_iAMAS is not updated in this routine
#ifndef DO_PHYSICS
         scalar_tend_save(:,:,iCell) = 0.0  !  testing purposes - we have no sources or sinks
#endif
         scalar_tend_column(1:num_scalars_dummy,1:nVertlevels) = 0.

         do i=1,nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
            ! here we add the horizontal flux divergence into the scalar tendency.
            ! note that the scalar tendency is modified.
!DIR$ IVDEP
            do k=1,nVertLevels
!DIR$ IVDEP
               do iScalar=1,num_scalars_dummy
                  scalar_tend_column(iScalar,k) = scalar_tend_column(iScalar,k) &
                               - edgesOnCell_sign(i,iCell) * uhAvg(k,iEdge)*horiz_flux_arr(iScalar,k,iEdge)
               end do
            end do
               
         end do

!DIR$ IVDEP
         do k=1,nVertLevels
!DIR$ IVDEP
            do iScalar=1,num_scalars_dummy
               scalar_tend_column(iScalar,k) = scalar_tend_column(iScalar,k) * invAreaCell(iCell) + scalar_tend_save(iScalar,k,iCell)
            end do
         end do
      !
      !  vertical flux divergence and update of the scalars
      !
         ! FFSL:
         ! Step1. Get cumulative mass
         ! rho_zz: rho / (dzeta / dz), rho_zz * dzeta = rho * dz
!DIR$ IVDEP
         do k = 1, nVertLevels
            air_mass_cell(k) = rho_zz_new(k, iCell) / rdnw(k)
         end do
         ! Step2. Precompute track
         do k = 2, nVertLevels
            air_mass_flux(k) = wwAvg(k, iCell) * dt
            if (abs(air_mass_flux(k)) < 1.0e-20_RKIND) then
               dir(k) = 0.0_RKIND
               k_start(k) = k
               k_end(k) = k-1
               k_frac(k) = k
               poly1(k) = 0.0_RKIND
               poly2(k) = 0.0_RKIND
               poly3(k) = 0.0_RKIND
               cycle
            end if
            if (air_mass_flux(k) > 0.0_RKIND) then
               ! upward flux
               dir(k) = 1.0_RKIND
               remaining_mass = air_mass_flux(k)
               k_end(k) = k - 1
               k_tmp = k - 1
               do while (remaining_mass > 0.0_RKIND .and. k_tmp >= 1)
                  if (remaining_mass >= air_mass_cell(k_tmp)) then
                     remaining_mass = remaining_mass - air_mass_cell(k_tmp)
                     k_tmp = k_tmp - 1
                  else
                     frac_end = remaining_mass / air_mass_cell(k_tmp)
                     k_start(k) = k_tmp
                     remaining_mass = 0.0_RKIND
                  end if
               end do
               if (k_tmp < 1) then
                  k_start(k) = 1
                  frac_end = 1.0_RKIND
               end if
               k_frac(k) = k_start(k)
               k_start(k) = k_start(k) + 1
               ! integral range: [1-frac_end, 1]
               poly1(k) = frac_end
               poly2(k) = 0.5_RKIND * (1.0_RKIND - (1.0_RKIND-frac_end)**2)
               poly3(k) = (1.0_RKIND - (1.0_RKIND-frac_end)**3) / 3.0_RKIND
            else
               ! downward flux
               dir(k) = -1.0_RKIND
               remaining_mass = abs(air_mass_flux(k))
               k_start(k) = k
               k_tmp = k
               do while (remaining_mass > 0.0_RKIND .and. k_tmp <= nVertLevels)
                  if (remaining_mass >= air_mass_cell(k_tmp)) then
                     remaining_mass = remaining_mass - air_mass_cell(k_tmp)
                     k_tmp = k_tmp + 1
                  else
                     frac_end = remaining_mass / air_mass_cell(k_tmp)
                     k_end(k) = k_tmp
                     remaining_mass = 0.0_RKIND
                  end if
               end do
               if (k_tmp > nVertLevels) then
                  k_end(k) = nVertLevels
                  frac_end = 1.0_RKIND
               end if
               k_frac(k) = k_end(k)
               k_end(k) = k_end(k) - 1
               ! integral range: [0, frac_end]
               poly1(k) = frac_end
               poly2(k) = 0.5_RKIND * frac_end**2
               poly3(k) = frac_end**3 / 3.0_RKIND
            end if
         end do

         ! Vertical flux by FFSL
         wdtn_scalar(:, 1) = 0.0_RKIND
         wdtn_scalar(:, nVertLevels+1) = 0.0_RKIND
!DIR$ IVDEP
         do iScalar = 1, num_scalars_dummy
             ! Step3. PPM reconstruction
             scalar_interface(1) = scalar_new(iScalar, 1, iCell)
             scalar_interface(nVertLevels+1) = scalar_new(iScalar, nVertLevels, iCell)
             k = 2
             scalar_interface(k) = fnm(k) * scalar_new(iScalar, k, iCell) + &
                                   fnp(k) * scalar_new(iScalar, k-1, iCell)
             k = nVertLevels
             scalar_interface(k) = fnm(k) * scalar_new(iScalar, k, iCell) + &
                                   fnp(k) * scalar_new(iScalar, k-1, iCell)
!DIR$ IVDEP
             do k = 3, nVertLevels-1
                scalar_interface(k) = flux4(scalar_new(iScalar,k-2,iCell), scalar_new(iScalar,k-1,iCell), &
                                            scalar_new(iScalar,k,iCell), scalar_new(iScalar,k+1,iCell))
             end do
             ! f(x) = c0 + c1*x + c2*x^2
             ! c0 = q_L, c1 = dq + q_6, c2 = -q_6
             qc = scalar_new(iScalar, 1:nVertLevels, iCell)
             dq0 = scalar_interface(2:nVertLevels+1) - scalar_interface(1:nVertLevels)
             q60 = 6.0_RKIND * qc - &
                   3.0_RKIND * (scalar_interface(1:nVertLevels) + scalar_interface(2:nVertLevels+1))
             cond1 = ((scalar_interface(2:nVertLevels+1) - qc) * &
                      (qc - scalar_interface(1:nVertLevels)) <= 0.0_RKIND)
             cond2 = (.not. cond1) .and. (dq0 * q60 > dq0 * dq0)
             cond3 = (.not. cond1) .and. (dq0 * q60 < -dq0 * dq0)
             qL = merge(3.0_RKIND*qc - 2.0_RKIND*scalar_interface(2:nVertLevels+1), scalar_interface(1:nVertLevels), cond2)
             qL = merge(qc, qL, cond1)
             qR = merge(3.0_RKIND*qc - 2.0_RKIND*scalar_interface(1:nVertLevels), scalar_interface(2:nVertLevels+1), cond3)
             qR = merge(qc, qR, cond1)

             dq0 = qR - qL
             q60 = 6.0_RKIND * qc - 3.0_RKIND * (qL + qR)
             coef0 = qL
             coef1 = dq0 + q60
             coef2 = -q60
             ! Step4. Get vertical flux
!DIR$ IVDEP
             do k = 2, nVertLevels
                 k_s = k_start(k)
                 k_e = k_end(k)
                 k_f = k_frac(k)
                 mass_sum_tmp = 0.0_RKIND
                 do k_tmp = k_s, k_e
                     mass_sum_tmp = mass_sum_tmp + scalar_new(iScalar, k_tmp, iCell) * air_mass_cell(k_tmp)
                 end do
                 wdtn_scalar(iScalar, k) = dir(k) * ( mass_sum_tmp + &
                     air_mass_cell(k_f) * (coef0(k_f)*poly1(k) + coef1(k_f)*poly2(k) + coef2(k_f)*poly3(k)))
             end do
         end do

!DIR$ IVDEP
         do k=1,nVertLevels
            rho_zz_new_inv = 1.0_RKIND / rho_zz_new(k,iCell)
!DIR$ IVDEP
            do iScalar=1,num_scalars_dummy
               scalar_new(iScalar,k,iCell) = (   weight_old * scalar_old(iScalar,k,iCell)*rho_zz_old(k,iCell) &
                        + weight_new * scalar_new(iScalar,k,iCell)*rho_zz_old(k,iCell) &
                        + weight_flux * ( dt*scalar_tend_column(iScalar,k) -rdnw(k)*(wdtn_scalar(iScalar,k+1)-wdtn_scalar(iScalar,k)) ) ) * rho_zz_new_inv
               scalar_new(iScalar,k,iCell) = max(1.e-16_RKIND,scalar_new(iScalar,k,iCell))
            end do
         end do
      end do
   end subroutine atm_advance_scalars_tvd_ffsl_work

   subroutine atm_advance_scalars_pd(block, tend, state, diag, mesh, configs, package_name, &
                                   num_scalars_dummy, nCells, nEdges, nVertLevels_dummy, dt, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                   scalar_old, scalar_new, s_min, wdtn_arr, scale_arr, flux_arr, &
                                   flux_upwind_tmp, flux_tmp, advance_density, rho_zz_int, config_pd_mono, config_pd_comm)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   !
   ! Integrate scalar equations - transport plus other tendencies
   !
   !  wrapper routine for atm_advance_scalars_pd_work
   !
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      use iamas_atm_dimensions

      implicit none

      type (block_type), intent(inout), target :: block
      type (iamas_pool_type), intent(in)    :: tend
      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(in)    :: diag
      type (iamas_pool_type), intent(in)    :: mesh
      type (iamas_pool_type), intent(in)    :: configs
      character(len=*), intent(in)         :: package_name
      integer, intent(in)                  :: num_scalars_dummy    
      integer, intent(in)                  :: nCells           ! for allocating stack variables
      integer, intent(in)                  :: nEdges           ! for allocating stack variables
      integer, intent(in)                  :: nVertLevels_dummy      ! for allocating stack variables
      real (kind=RKIND), intent(in)        :: dt
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: scalar_old, scalar_new
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: s_min
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(inout) :: wdtn_arr
      real (kind=RKIND), dimension(nVertLevels, nCells+1), intent(inout) :: scale_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: flux_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: flux_upwind_tmp, flux_tmp
      logical, intent(in), optional :: advance_density
      logical, intent(in) :: config_pd_mono, config_pd_comm
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout), optional :: rho_zz_int

      real (kind=RKIND), dimension(:,:,:), pointer :: scalar_tend
      real (kind=RKIND), dimension(:,:), pointer :: uhAvg, rho_zz_old, rho_zz_new, wwAvg
      real (kind=RKIND), dimension(:), pointer :: dvEdge, invAreaCell
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnCell, edgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:), pointer :: nAdvCellsForEdge
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs, adv_coefs_3rd
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_old, scalars_new
      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge  ! regional_iAMAS addition

      integer, pointer :: nCellsSolve

      real (kind=RKIND), dimension(:), pointer :: fnm, fnp, rdnw
      integer, dimension(:), pointer :: nEdgesOnCell
      real (kind=RKIND), pointer :: coef_3rd_order

      call iamas_pool_get_config(configs, 'config_coef_3rd_order', coef_3rd_order)

      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)

      call iamas_pool_get_array(diag, 'ruAvg', uhAvg)
      call iamas_pool_get_array(diag, 'wwAvg', wwAvg)

      !call iamas_pool_get_array(tend, 'scalars_tend', scalar_tend)
      call iamas_pool_get_array(tend, trim(package_name)//'_tend', scalar_tend)

      call iamas_pool_get_array(state, 'rho_zz', rho_zz_old, 1)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz_new, 2)
      !call iamas_pool_get_array(state, 'scalars', scalars_old, 1)
      !call iamas_pool_get_array(state, 'scalars', scalars_new, 2)
      call iamas_pool_get_array(state, trim(package_name), scalars_old, 1)
      call iamas_pool_get_array(state, trim(package_name), scalars_new, 2)

      call iamas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'fzm', fnm)
      call iamas_pool_get_array(mesh, 'fzp', fnp)
      call iamas_pool_get_array(mesh, 'rdzw', rdnw)
      call iamas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdge)
      call iamas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      call iamas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      call iamas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)

      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)  ! iAMAS_regional addition
      call iamas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)  ! iAMAS_regional addition

      call atm_advance_scalars_pd_work(block, state, package_name, nCells, nEdges, nVertLevels, dt, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                   coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old, &
                                   rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell, &
                                   edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge, &
                                   advCellsForEdge, adv_coefs, adv_coefs_3rd, scalar_old, scalar_new, s_min, &
                                   wdtn_arr, scale_arr, flux_arr, flux_upwind_tmp, flux_tmp, &
                                   bdyMaskCell, bdyMaskEdge, &
                                   advance_density, rho_zz_int, config_pd_mono, config_pd_comm)

   end subroutine atm_advance_scalars_pd

   subroutine atm_advance_scalars_pd_work(block, state, package_name, nCells, nEdges, nVertLevels_dummy, dt, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd, &
                                   coef_3rd_order, nCellsSolve, num_scalars_dummy, uhAvg, wwAvg, scalar_tend, rho_zz_old, &
                                   rho_zz_new, scalars_old, scalars_new, invAreaCell, dvEdge, cellsOnEdge, cellsOnCell, &
                                   edgesOnCell, edgesOnCell_sign, nEdgesOnCell, fnm, fnp, rdnw, nAdvCellsForEdge, &
                                   advCellsForEdge, adv_coefs, adv_coefs_3rd, scalar_old, scalar_new, s_min, &
                                   wdtn_arr, scale_arr, flux_arr, flux_upwind_tmp, flux_tmp, &
                                   bdyMaskCell, bdyMaskEdge, &
                                   advance_density, rho_zz_int, config_pd_mono, config_pd_comm)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   !
   ! Integrate scalar equations - transport plus other tendencies
   !
   !  this transport routine is similar to the original atm_advance_scalars_pd_work, except it also advances
   !  (re-integrates) the density.  This re-integration allows the scalar transport routine to use a different 
   !  timestep than the dry dynamics, and also makes possible a spatial splitting of the scalar transport integration
   !  (and density integration).  The current integration is, however, not spatially split.
   !
   !  WCS 18 November 2014
   !-----------------------
   !
   ! Input: s - current model state, 
   !            including tendencies from sources other than resolved transport.
   !        grid - grid metadata
   !
   ! input scalars in state are uncoupled (i.e. not mulitplied by density)
   ! 
   ! Output: updated uncoupled scalars (scalars in s_new).
   ! Note: scalar tendencies are also modified by this routine.
   !
   ! This routine DOES apply positive definite or monotonic renormalizations.
   !
   ! The transport scheme is from Skamarock and Gassmann MWR 2011.
   !
   ! The positive-definite or monotonic renormalization is from Zalesak JCP 1979
   !   as used in the RK3 scheme as described in Wang et al MWR 2009
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      use iamas_atm_dimensions

      implicit none

      type (block_type), intent(inout), target :: block
      type (iamas_pool_type), intent(inout) :: state
      character(len=*), intent(in)         :: package_name
      integer, intent(in)                  :: nCells           ! for allocating stack variables
      integer, intent(in)                  :: nEdges           ! for allocating stack variables
      integer, intent(in)                  :: nVertLevels_dummy ! for allocating stack variables
      integer, intent(in)                  :: num_scalars_dummy
      real (kind=RKIND), intent(in)        :: dt
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd
      logical, intent(in), optional :: advance_density
      logical, intent(in) :: config_pd_mono, config_pd_comm
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout), optional :: rho_zz_int

      integer :: ii,jj
      integer, dimension(10) :: ica
      real (kind=RKIND), dimension(10,2) :: swa

      integer :: i, iCell, iEdge, k, iScalar, cell1, cell2
      real (kind=RKIND) :: flux, scalar_weight

      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout) :: scalar_tend
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(in) :: uhAvg
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(in) :: rho_zz_old, rho_zz_new
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(in) :: wwAvg
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge, invAreaCell
      integer, dimension(:,:), intent(in) :: cellsOnEdge, cellsOnCell, edgesOnCell
      integer, dimension(:) :: bdyMaskCell, bdyMaskEdge
      real (kind=RKIND), dimension(:,:), intent(in) :: edgesOnCell_sign

      integer, dimension(:,:), intent(in) :: advCellsForEdge
      integer, dimension(:), intent(in) :: nAdvCellsForEdge
      real (kind=RKIND), dimension(:,:), intent(in) :: adv_coefs, adv_coefs_3rd
      real (kind=RKIND), dimension(num_scalars_dummy,nVertLevels,nCells+1), intent(inout) :: scalars_old, scalars_new
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: scalar_old, scalar_new
      real (kind=RKIND), dimension(nVertLevels,nCells+1), intent(inout) :: s_min
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(inout) :: wdtn_arr
      real (kind=RKIND), dimension(nVertLevels, nCells+1), intent(inout), target :: scale_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: flux_arr
      real (kind=RKIND), dimension(nVertLevels,nEdges+1), intent(inout) :: flux_upwind_tmp, flux_tmp
      type (field3DReal), pointer :: scalars_old_field

      type (field2DReal), pointer :: tempField
      type (field2DReal), target :: tempFieldTarget


      integer, intent(in) :: nCellsSolve
      integer :: icellmax, kmax

      real (kind=RKIND), dimension(nVertLevels), intent(in) :: fnm, fnp, rdnw
      integer, dimension(:), intent(in) :: nEdgesOnCell
      real (kind=RKIND), intent(in) :: coef_3rd_order


      real (kind=RKIND), dimension(nVertLevels) :: flux_upwind_arr
      real (kind=RKIND) :: flux3, flux4, flux_upwind
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3
      real (kind=RKIND) :: scale_factor

      logical :: local_advance_density

      real (kind=RKIND), parameter :: eps=1.e-20

      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
          ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0

      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0

      if (present(advance_density)) then
         local_advance_density = advance_density
      else
         local_advance_density = .true.
      end if

      !call iamas_pool_get_field(state, 'scalars', scalars_old_field, 1)
      call iamas_pool_get_field(state, trim(package_name), scalars_old_field, 1)

      !  for positive-definite or monotonic option, we first update scalars using the tendency from sources other than
      !  the resolved transport (these should constitute a positive definite update).  
      !  Note, however, that we enforce positive-definiteness in this update.
      !  The transport will maintain this positive definite solution and optionally, shape preservation (monotonicity).

      do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
      do k = 1,nVertLevels
!DIR$ IVDEP
      do iScalar = 1,num_scalars_dummy

#ifndef DO_PHYSICS
!TBH:  Michael, would you please check this change?  Our test uses -DDO_PHYSICS
!TBH:  so this code is not executed.  The change avoids redundant work.  
         scalar_tend(iScalar,k,iCell) = 0.0  !  testing purposes - we have no sources or sinks
#endif
         scalars_old(iScalar,k,iCell) = scalars_old(iScalar,k,iCell)+dt*scalar_tend(iScalar,k,iCell) / rho_zz_old(k,iCell)
         scalar_tend(iScalar,k,iCell) = 0.0
      end do
      end do
      end do

!$OMP BARRIER
!$OMP MASTER
      call iamas_dmpar_exch_halo_field(scalars_old_field)
!$OMP END MASTER
!$OMP BARRIER


      !
      ! Runge Kutta integration, so we compute fluxes from scalar_new values, update starts from scalar_old
      !

      if (local_advance_density) then
         if (.not.present(rho_zz_int)) then
            call iamas_log_write('Error: rho_zz_int not supplied to atm_advance_scalars_pd_work( ) when advance_density=.true.', messageType=iAMAS_LOG_CRIT)
         end if

         !  begin with update of density
         do iCell=cellStart,cellEnd
            rho_zz_int(:,iCell) = 0.0
         end do
!$OMP BARRIER
         do iCell=cellSolveStart,cellSolveEnd
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
   
!DIR$ IVDEP
               do k=1,nVertLevels
                  rho_zz_int(k,iCell) = rho_zz_int(k,iCell) - edgesOnCell_sign(i,iCell) * uhAvg(k,iEdge) * dvEdge(iEdge) * invAreaCell(iCell)
               end do
               
            end do
         end do
         do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
            do k=1,nVertLevels
               rho_zz_int(k,iCell) = rho_zz_old(k,iCell) + dt*( rho_zz_int(k,iCell) - rdnw(k)*(wwAvg(k+1,iCell)-wwAvg(k,iCell)) )
            end do
         end do
!$OMP BARRIER
      end if

      ! next, do one scalar at a time

      do iScalar = 1, num_scalars_dummy

         do iCell=cellStart,cellEnd
!DIR$ IVDEP
            do k=1,nVertLevels
               scalar_old(k,iCell) = scalars_old(iScalar,k,iCell)
               scalar_new(k,iCell) = scalars_new(iScalar,k,iCell)
            end do
         end do

! ***** TEMPORARY TEST ******* WCS 20161012
            do k=1,nVertLevels
               scalar_old(k,nCells+1) = 0.
               scalar_new(k,nCells+1) = 0.
            end do


!$OMP BARRIER



         !
         !  vertical flux divergence, and min and max bounds for flux limiter
         !
         if (config_pd_mono) then
             do iCell=cellSolveStart,cellSolveEnd

                ! zero flux at top and bottom
                wdtn_arr(1,iCell) = 0.0
                wdtn_arr(nVertLevels+1,iCell) = 0.0

                k = 1
                s_min(k,iCell) = min(scalar_old(1,iCell),scalar_old(2,iCell))

                k = 2
                wdtn_arr(k,iCell) = wwAvg(k,iCell)*(fnm(k)*scalar_new(k,iCell)+fnp(k)*scalar_new(k-1,iCell))
                s_min(k,iCell) = min(scalar_old(k-1,iCell),scalar_old(k,iCell),scalar_old(k+1,iCell))
                 
!DIR$ IVDEP
                do k=3,nVertLevels-1
                   wdtn_arr(k,iCell) = flux3( scalar_new(k-2,iCell),scalar_new(k-1,iCell),  &
                                          scalar_new(k  ,iCell),scalar_new(k+1,iCell),  &
                                          wwAvg(k,iCell), coef_3rd_order )
                   s_min(k,iCell) = min(scalar_old(k-1,iCell),scalar_old(k,iCell),scalar_old(k+1,iCell))
                end do
 
                k = nVertLevels
                wdtn_arr(k,iCell) = wwAvg(k,iCell)*(fnm(k)*scalar_new(k,iCell)+fnp(k)*scalar_new(k-1,iCell))
                s_min(k,iCell) = min(scalar_old(k,iCell),scalar_old(k-1,iCell))

                !
                ! pull s_min from the (horizontal) surrounding cells
                !

                ! speclal treatment of calculations involving hexagonal cells
                ! original code retained in select "default" case
                select case(nEdgesOnCell(iCell))
                case(6)
!DIR$ IVDEP
                   do k=1, nVertLevels
                      s_min(k,iCell) = min(s_min(k,iCell), &
                           scalar_old(k, cellsOnCell(1,iCell)), &
                           scalar_old(k, cellsOnCell(2,iCell)), &
                           scalar_old(k, cellsOnCell(3,iCell)), &
                           scalar_old(k, cellsOnCell(4,iCell)), &
                           scalar_old(k, cellsOnCell(5,iCell)), &
                           scalar_old(k, cellsOnCell(6,iCell)))
                   enddo

                case default
                   do i=1, nEdgesOnCell(iCell)
!DIR$ IVDEP
                      do k=1, nVertLevels
                         s_min(k,iCell) = min(s_min(k,iCell),scalar_old(k, cellsOnCell(i,iCell)))
                      end do
                   end do
                end select

             end do
         else
             do iCell=cellSolveStart,cellSolveEnd

                ! zero flux at top and bottom
                wdtn_arr(1,iCell) = 0.0
                wdtn_arr(nVertLevels+1,iCell) = 0.0


                k = 2
                wdtn_arr(k,iCell) = wwAvg(k,iCell)*(fnm(k)*scalar_new(k,iCell)+fnp(k)*scalar_new(k-1,iCell))
                 
!DIR$ IVDEP
                do k=3,nVertLevels-1
                   wdtn_arr(k,iCell) = flux3( scalar_new(k-2,iCell),scalar_new(k-1,iCell),  &
                                          scalar_new(k  ,iCell),scalar_new(k+1,iCell),  &
                                          wwAvg(k,iCell), coef_3rd_order )
                end do
 
                k = nVertLevels
                wdtn_arr(k,iCell) = wwAvg(k,iCell)*(fnm(k)*scalar_new(k,iCell)+fnp(k)*scalar_new(k-1,iCell))
             end do
         end if

!$OMP BARRIER

         !
         !  horizontal flux divergence
         !

         do iEdge=edgeStart,edgeEnd

            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)

            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then  ! only for owned cells
  
               ! special treatment of calculations involving edges between hexagonal cells
               ! original code retained in select "default" case
               ! be sure to see additional declarations near top of subroutine
               select case(nAdvCellsForEdge(iEdge))
               case(10)
                  do jj=1,10
                     ica(jj)    = advCellsForEdge(jj,iEdge)
                     swa(jj,1)  = adv_coefs(jj,iEdge) + adv_coefs_3rd(jj,iEdge)
                     swa(jj,2)  = adv_coefs(jj,iEdge) - adv_coefs_3rd(jj,iEdge)
                  enddo
                  do k=1,nVertLevels
                     ii = merge(1, 2, uhAvg(k,iEdge) > 0)
                     flux_arr(k,iEdge) = uhAvg(k,iEdge)*( &
                          swa(1,ii)*scalar_new(k,ica(1)) + swa(2,ii)*scalar_new(k,ica(2)) + &
                          swa(3,ii)*scalar_new(k,ica(3)) + swa(4,ii)*scalar_new(k,ica(4)) + &
                          swa(5,ii)*scalar_new(k,ica(5)) + swa(6,ii)*scalar_new(k,ica(6)) + &
                          swa(7,ii)*scalar_new(k,ica(7)) + swa(8,ii)*scalar_new(k,ica(8)) + &
                          swa(9,ii)*scalar_new(k,ica(9)) + swa(10,ii)*scalar_new(k,ica(10)))
                  enddo

               case default
                  do k=1,nVertLevels
                     flux_arr(k,iEdge) = 0.0_RKIND
                  enddo
                  do i=1,nAdvCellsForEdge(iEdge)
                     iCell = advCellsForEdge(i,iEdge)
!DIR$ IVDEP
                     do k=1,nVertLevels
                        scalar_weight = uhAvg(k,iEdge)*(adv_coefs(i,iEdge) + sign(1.0_RKIND,uhAvg(k,iEdge))*adv_coefs_3rd(i,iEdge))
                        flux_arr(k,iEdge) = flux_arr(k,iEdge) + scalar_weight* scalar_new(k,iCell)
                     end do
                  end do
               end select

            else
               flux_arr(:,iEdge) = 0.0_RKIND
            end if

         end do

!$OMP BARRIER

         !
         !  vertical flux divergence for upwind update, we will put upwind update into scalar_new, and put factor of dt in fluxes
         !

         do iCell=cellSolveStart,cellSolveEnd

            k = 1
            scalar_new(k,iCell) = scalar_old(k,iCell) * rho_zz_old(k,iCell)

!DIR$ IVDEP
            do k = 2, nVertLevels
               scalar_new(k,iCell) = scalar_old(k,iCell)*rho_zz_old(k,iCell)
               flux_upwind_arr(k) = dt*(max(0.0_RKIND,wwAvg(k,iCell))*scalar_old(k-1,iCell) + min(0.0_RKIND,wwAvg(k,iCell))*scalar_old(k,iCell))
            end do
            do k = 1, nVertLevels-1
               scalar_new(k,iCell) = scalar_new(k,iCell) - flux_upwind_arr(k+1)*rdnw(k)
            end do
!DIR$ IVDEP
            do k = 2, nVertLevels
               scalar_new(k  ,iCell) = scalar_new(k  ,iCell) + flux_upwind_arr(k)*rdnw(k)
               wdtn_arr(k,iCell) = dt*wdtn_arr(k,iCell) - flux_upwind_arr(k)
            end do


            !
            ! scale_arr(SCALE_IN,:,:) and scale_arr(SCALE_OUT:,:) are used here to store the incoming and outgoing perturbation flux 
            ! contributions to the update:  first the vertical flux component, then the horizontal
            !

!DIR$ IVDEP
            do k=1,nVertLevels
               scale_arr(k,iCell) = - rdnw(k)*(max(0.0_RKIND,wdtn_arr(k+1,iCell))-min(0.0_RKIND,wdtn_arr(k,iCell)))
            end do

         end do

         !
         !  horizontal flux divergence for upwind update
         !

         !  upwind flux computation
         do iEdge=edgeStart,edgeEnd
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
            do k=1, nVertLevels
               flux_upwind_tmp(k,iEdge) = dvEdge(iEdge) * dt *   &
                      (max(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell1) + min(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell2))
               flux_tmp(k,iEdge) = dt * flux_arr(k,iEdge) - flux_upwind_tmp(k,iEdge)
            end do

            if( config_apply_lbcs .and. (bdyMaskEdge(iEdge) == nRelaxZone) .or. (bdyMaskEdge(iEdge) == nRelaxZone-1) ) then
               flux_tmp(:,iEdge) = 0.
               flux_arr(:,iEdge) = flux_upwind_tmp(:,iEdge)
            end if

            if( config_apply_lbcs .and. (bdyMaskEdge(iEdge) == nRelaxZone) .or. (bdyMaskEdge(iEdge) == nRelaxZone-1) ) then
               flux_tmp(:,iEdge) = 0.
               flux_arr(:,iEdge) = flux_upwind_tmp(:,iEdge)
            end if

         end do
!$OMP BARRIER
         do iCell=cellSolveStart,cellSolveEnd
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)

!DIR$ IVDEP
               do k=1, nVertLevels
                  scalar_new(k,iCell) = scalar_new(k,iCell) - edgesOnCell_sign(i,iCell) * flux_upwind_tmp(k,iEdge) * invAreaCell(iCell)
 
                  scale_arr(k,iCell) = scale_arr(k,iCell) &
                                     - max(0.0_RKIND,edgesOnCell_sign(i,iCell)*flux_tmp(k,iEdge)) * invAreaCell(iCell)
               end do

            end do
         end do

         !
         !  next, the limiter
         !

         ! simplification of limiter calculations
         ! worked through algebra and found equivalent form
         ! added benefit that it should address ifort single prec overflow issue
         if (config_pd_mono) then
             if (local_advance_density) then
                do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
                   do k = 1, nVertLevels
                      scale_factor = (s_min(k,iCell)*rho_zz_int(k,iCell) - scalar_new(k,iCell)) / &
                           (scale_arr(k,iCell) - eps)
                      scale_arr(k,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )
                   end do
                end do
             else
                do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
                   do k = 1, nVertLevels
                      scale_factor = (s_min(k,iCell)*rho_zz_new(k,iCell) - scalar_new(k,iCell)) / &
                           (scale_arr(k,iCell) - eps)
                      scale_arr(k,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )
                   end do
                end do
             end if
         else
             do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
               do k = 1, nVertLevels
                   !scale_factor = (-scalar_new(k,iCell)) / &
                   !               (scale_arr(k,iCell) - eps)
                   scale_factor = (scalar_new(k,iCell)) / &
                                  (eps - scale_arr(k,iCell))
                   scale_arr(k,iCell) = min( 1.0_RKIND, max( 0.0_RKIND, scale_factor) )
               end do
             end do
         end if


           
             !communicate scale factors here.
             !communicate only first halo row in these next two exchanges
           
!$OMP BARRIER
!$OMP MASTER
         if(config_pd_comm) then
             tempField => tempFieldTarget

             tempField % block => block
             tempField % dimSizes(1) = nVertLevels
             !tempField % dimSizes(2) = 2
             !tempField % dimSizes(3) = nCells
             tempField % dimSizes(2) = nCells
             tempField % sendList => block % parinfo % cellsToSend
             tempField % recvList => block % parinfo % cellsToRecv
             tempField % copyList => block % parinfo % cellsToCopy
             tempField % prev => null()
             tempField % next => null()
             tempField % isActive = .true.

             tempField % array => scale_arr
             call iamas_dmpar_exch_halo_field(tempField, (/ 1 /))
         end if
!$OMP END MASTER
!$OMP BARRIER

         do iEdge=edgeStart,edgeEnd
            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then  ! only for owned cells
!DIR$ IVDEP
               do k=1, nVertLevels
                  flux_upwind = dvEdge(iEdge) * dt *   &
                         (max(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell1) + min(0.0_RKIND,uhAvg(k,iEdge))*scalar_old(k,cell2))
                  flux_arr(k,iEdge) = dt*flux_arr(k,iEdge) - flux_upwind
                  !flux_arr(k,iEdge) = dt*flux_arr(k,iEdge) - flux_upwind_tmp(k,iEdge)
               end do

               if( config_apply_lbcs .and. (bdyMaskEdge(iEdge) == nRelaxZone) .or. (bdyMaskEdge(iEdge) == nRelaxZone-1) ) then
                  flux_arr(:,iEdge) = 0.
               end if

            end if
         end do

         !
         !  rescale the fluxes
         !

         ! moved assignment to scalar_new from separate loop (see commented code below)
         ! into the following loops. Avoids having to save elements of flux array
         if(config_pd_comm) then
             do iEdge=edgeStart,edgeEnd
                cell1 = cellsOnEdge(1,iEdge)
                cell2 = cellsOnEdge(2,iEdge)
                if (cell1 <= nCellsSolve .or. cell2 <= nCellsSolve) then
!DIR$ IVDEP
                   do k = 1, nVertLevels
                      flux = flux_arr(k,iEdge)
                      flux = max(0.0_RKIND,flux) * scale_arr(k,cell1) &
                           + min(0.0_RKIND,flux) * scale_arr(k,cell2)
                      flux_arr(k,iEdge) = flux
                   end do
                end if
             end do
         else
             do iEdge=edgeStart,edgeEnd
                cell1 = cellsOnEdge(1,iEdge)
                cell2 = cellsOnEdge(2,iEdge)
                if (cell1 <= nCellsSolve .and. cell2 <= nCellsSolve) then
!DIR$ IVDEP
                   do k = 1, nVertLevels
                      flux = flux_arr(k,iEdge)
                      flux = max(0.0_RKIND,flux) * scale_arr(k,cell1) &
                           + min(0.0_RKIND,flux) * scale_arr(k,cell2)
                      flux_arr(k,iEdge) = flux
                   end do
                end if
             end do
         end if
 
        !
        ! rescale the vertical flux
        !
!$OMP BARRIER
 
         do iCell=cellSolveStart,cellSolveEnd
!DIR$ IVDEP
            do k = 2, nVertLevels
               flux = wdtn_arr(k,iCell)
               flux = max(0.0_RKIND,flux) * scale_arr(k-1,iCell) &
                    + min(0.0_RKIND,flux) * scale_arr(k  ,iCell)
               wdtn_arr(k,iCell) = flux
            end do
         end do


         !
         !  do the scalar update now that we have the fluxes
         !
         do iCell=cellSolveStart,cellSolveEnd
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
!DIR$ IVDEP
               do k=1,nVertLevels
                  scalar_new(k,iCell) = scalar_new(k,iCell) - edgesOnCell_sign(i,iCell)*flux_arr(k,iEdge) * invAreaCell(iCell)
               end do
            end do

      if (local_advance_density) then
!DIR$ IVDEP
            do k=1,nVertLevels
               scalar_new(k,iCell) = (   scalar_new(k,iCell) + (-rdnw(k)*(wdtn_arr(k+1,iCell)-wdtn_arr(k,iCell)) ) )/rho_zz_int(k,iCell)
            end do
      else
!DIR$ IVDEP
            do k=1,nVertLevels
               scalar_new(k,iCell) = (   scalar_new(k,iCell) + (-rdnw(k)*(wdtn_arr(k+1,iCell)-wdtn_arr(k,iCell)) ) )/rho_zz_new(k,iCell)
            end do
      end if
         end do


         ! the update should be positive definite. but roundoff can sometimes leave small negative values
         ! hence the enforcement of PD in the copy back to the model state.
!$OMP BARRIER

         do iCell=cellStart,cellEnd
            if(bdyMaskCell(iCell) <= nSpecZone) then ! regional_iAMAS does spec zone update after transport.
               do k=1, nVertLevels
                  scalars_new(iScalar,k,iCell) = max(0.0_RKIND,scalar_new(k,iCell))
               end do
            end if
         end do

      end do !  loop over scalars

   end subroutine atm_advance_scalars_pd_work

   subroutine atm_compute_dyn_tend(tend, tend_physics, state, diag, diag_physics, mesh, configs, nVertLevels, rk_step, dt, &
                                   dynamics_substep, &
                                   cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                   cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   ! Compute height and normal wind tendencies, as well as diagnostic variables
   !
   ! Input: state - current model state
   !        mesh - grid metadata
   !        diag - some grid diagnostics
   !
   ! Output: tend - tendencies: tend_u, tend_w, tend_theta and tend_rho
   !                these are all coupled-variable tendencies.
   !         various other quantities in diag: Smagorinsky eddy viscosity
   !                
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

      implicit none

      !
      ! Dummy arguments
      !
      type (iamas_pool_type), intent(inout) :: tend
      type (iamas_pool_type), intent(inout) :: tend_physics
      type (iamas_pool_type), intent(in) :: state
      type (iamas_pool_type), intent(in) :: diag
      type (iamas_pool_type), intent(in) :: diag_physics
      type (iamas_pool_type), intent(in) :: mesh
      type (iamas_pool_type), intent(in) :: configs
      integer, intent(in) :: nVertLevels              ! for allocating stack variables
      integer, intent(in) :: rk_step
      real (kind=RKIND), intent(in) :: dt
      integer, intent(in) :: dynamics_substep
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd

      !
      ! Local variables
      !
      integer, pointer :: nCells, nEdges, nVertices, nCellsSolve, nEdgesSolve, vertexDegree, maxEdges, maxEdges2
      integer, pointer :: moist_start, moist_end, num_scalars

      real (kind=RKIND), dimension(:), pointer ::  fEdge, dvEdge, dcEdge, invDcEdge, invDvEdge, invAreaCell, invAreaTriangle, &
                                                   meshScalingDel2, meshScalingDel4
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge, zgrid, rho_edge, rho_zz, ru, u, v, tend_u, &
                                                    divergence, vorticity, ke, pv_edge, theta_m, rw, tend_rho, &
                                                    rt_diabatic_tend, tend_theta, tend_w, w, cqw, rb, rr, pp, pressure_b, zz, zxu, cqu, & 
                                                    h_divergence, kdiff, edgesOnCell_sign, edgesOnVertex_sign, rw_save, ru_save
      real (kind=RKIND), dimension(:,:), pointer :: phi_base, phi_p

      real (kind=RKIND), dimension(:,:), pointer :: theta_m_save
      logical, parameter :: rk_diffusion = .false.
!     logical, parameter :: additional_diffusion = .false.

      real (kind=RKIND), dimension(:,:), pointer :: exner

      real (kind=RKIND), dimension(:,:), pointer :: rr_save


      real (kind=RKIND), dimension(:,:), pointer :: tend_rtheta_adv  ! needed for Tiedtke convection scheme
      real (kind=RKIND), dimension(:,:), pointer :: rthdynten  ! needed for Grell-Freitas convection scheme

      real (kind=RKIND), dimension(:,:,:), pointer :: scalars

      real (kind=RKIND), dimension(:,:), pointer :: tend_u_euler, tend_w_euler, tend_theta_euler

      real (kind=RKIND), dimension(:,:,:), pointer :: deriv_two
      integer, dimension(:,:), pointer :: cellsOnEdge, verticesOnEdge, edgesOnCell, edgesOnEdge, cellsOnCell, edgesOnVertex
      integer, dimension(:), pointer :: nEdgesOnCell, nEdgesOnEdge
      real (kind=RKIND), dimension(:), pointer :: latCell, latEdge, angleEdge, u_init, v_init

      integer, dimension(:,:), pointer :: advCellsForEdge
      integer, dimension(:), pointer :: nAdvCellsForEdge
      real (kind=RKIND), dimension(:,:), pointer :: adv_coefs, adv_coefs_3rd

      real (kind=RKIND), dimension(:), pointer :: rdzu, rdzw, fzm, fzp, qv_init
      real (kind=RKIND), dimension(:,:), pointer :: t_init 

      real (kind=RKIND), pointer :: cf1, cf2, cf3

      real (kind=RKIND), pointer :: r_earth
      real (kind=RKIND), dimension(:,:), pointer :: ur_cell, vr_cell

      real (kind=RKIND), dimension(:,:), pointer :: defc_a, defc_b

      real(kind=RKIND), dimension(:,:), pointer :: tend_w_pgf, tend_w_buoy

      real (kind=RKIND), pointer :: coef_3rd_order, c_s
      logical, pointer :: config_mix_full
      character (len=StrKIND), pointer :: config_horiz_mixing
      real (kind=RKIND), pointer :: config_del4u_div_factor
      real (kind=RKIND), pointer :: config_h_theta_eddy_visc4
      real (kind=RKIND), pointer :: config_h_mom_eddy_visc4
      real (kind=RKIND), pointer :: config_visc4_2dsmag
      real (kind=RKIND), pointer :: config_len_disp
      real (kind=RKIND), pointer :: config_h_mom_eddy_visc2, config_v_mom_eddy_visc2
      real (kind=RKIND), pointer :: config_h_theta_eddy_visc2, config_v_theta_eddy_visc2

      real (kind=RKIND), pointer :: config_iamas_cam_coef
      logical, pointer :: config_rayleigh_damp_u, config_include_kinetic_visc
      real (kind=RKIND), pointer :: config_rayleigh_damp_u_timescale_days
      integer, pointer :: config_number_rayleigh_damp_u_levels

      logical :: inactive_rthdynten
      real (kind=RKIND), pointer :: config_zd
!      real (kind=RKIND) :: flux3, flux4
      real (kind=RKIND) :: q_im2, q_im1, q_i, q_ip1, ua, coef3
      character(len=StrKIND+1) :: c_str
!     real (kind=RKIND) :: z_diff


!      flux4(q_im2, q_im1, q_i, q_ip1, ua) =                     &
!                ua*( 7.*(q_i + q_im1) - (q_ip1 + q_im2) )/12.0
!
!      flux3(q_im2, q_im1, q_i, q_ip1, ua, coef3) =              &
!                flux4(q_im2, q_im1, q_i, q_ip1, ua) +           &
!                coef3*abs(ua)*((q_ip1 - q_im2)-3.*(q_i-q_im1))/12.0

      call iamas_pool_get_config(mesh, 'sphere_radius', r_earth)
      call iamas_pool_get_config(configs, 'config_coef_3rd_order', coef_3rd_order)
      call iamas_pool_get_config(configs, 'config_mix_full', config_mix_full)
      call iamas_pool_get_config(configs, 'config_horiz_mixing', config_horiz_mixing)
      call iamas_pool_get_config(configs, 'config_del4u_div_factor', config_del4u_div_factor)
      call iamas_pool_get_config(configs, 'config_h_theta_eddy_visc4', config_h_theta_eddy_visc4)
      call iamas_pool_get_config(configs, 'config_h_mom_eddy_visc4', config_h_mom_eddy_visc4)
      call iamas_pool_get_config(configs, 'config_h_theta_eddy_visc2', config_h_theta_eddy_visc2)
      call iamas_pool_get_config(configs, 'config_h_mom_eddy_visc2', config_h_mom_eddy_visc2)
      call iamas_pool_get_config(configs, 'config_v_theta_eddy_visc2', config_v_theta_eddy_visc2)
      call iamas_pool_get_config(configs, 'config_v_mom_eddy_visc2', config_v_mom_eddy_visc2)
      call iamas_pool_get_config(configs, 'config_visc4_2dsmag', config_visc4_2dsmag)
      call iamas_pool_get_config(configs, 'config_len_disp', config_len_disp)
      call iamas_pool_get_config(configs, 'config_smagorinsky_coef', c_s)
      call iamas_pool_get_config(configs, 'config_iamas_cam_coef', config_iamas_cam_coef)
      call iamas_pool_get_config(configs, 'config_rayleigh_damp_u', config_rayleigh_damp_u)
      call iamas_pool_get_config(configs, 'config_include_kinetic_visc', config_include_kinetic_visc)
      call iamas_pool_get_config(configs, 'config_rayleigh_damp_u_timescale_days', config_rayleigh_damp_u_timescale_days)
      call iamas_pool_get_config(configs, 'config_number_rayleigh_damp_u_levels', config_number_rayleigh_damp_u_levels)

!remove the two lines to resolve the conflict,  czhao ++++
!     call iamas_pool_get_config(configs, 'config_smdiv', smdiv) 
!     call iamas_pool_get_config(configs, 'config_zd', config_zd)
!czhao ------
      call iamas_pool_get_array(state, 'rho_zz', rho_zz, 2)
      call iamas_pool_get_array(state, 'u', u, 2)
      call iamas_pool_get_array(state, 'w', w, 2)
      call iamas_pool_get_array(state, 'theta_m', theta_m, 2)
      call iamas_pool_get_array(state, 'theta_m', theta_m_save, 1)
      call iamas_pool_get_array(state, 'scalars', scalars, 2)

      call iamas_pool_get_array(diag, 'uReconstructZonal', ur_cell)
      call iamas_pool_get_array(diag, 'uReconstructMeridional', vr_cell)
      call iamas_pool_get_array(diag, 'rho_edge', rho_edge)
      call iamas_pool_get_array(diag, 'rho_base', rb)
      call iamas_pool_get_array(diag, 'rho_p', rr)
      call iamas_pool_get_array(diag, 'rho_p_save', rr_save)
      call iamas_pool_get_array(diag, 'v', v)
      call iamas_pool_get_array(diag, 'kdiff', kdiff)
      call iamas_pool_get_array(diag, 'ru', ru)
      call iamas_pool_get_array(diag, 'ru_save', ru_save)
      call iamas_pool_get_array(diag, 'rw', rw)
      call iamas_pool_get_array(diag, 'rw_save', rw_save)
      call iamas_pool_get_array(diag, 'divergence', divergence)
      call iamas_pool_get_array(diag, 'vorticity', vorticity)
      call iamas_pool_get_array(diag, 'ke', ke)
      call iamas_pool_get_array(diag, 'pv_edge', pv_edge)
      call iamas_pool_get_array(diag, 'pressure_p', pp)
      call iamas_pool_get_array(diag, 'pressure_base', pressure_b)
      call iamas_pool_get_array(diag, 'phi_p', phi_p)
      call iamas_pool_get_array(diag, 'phi_base', phi_base)
      call iamas_pool_get_array(diag, 'h_divergence', h_divergence)
      call iamas_pool_get_array(diag, 'exner', exner)

      call iamas_pool_get_array(diag, 'tend_rtheta_adv', tend_rtheta_adv)
      call iamas_pool_get_array(tend_physics, 'rthdynten', rthdynten)

      call iamas_pool_get_array(mesh, 'weightsOnEdge', weightsOnEdge)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'cellsOnCell', cellsOnCell)
      call iamas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      call iamas_pool_get_array(mesh, 'nEdgesOnEdge', nEdgesOnEdge)
      call iamas_pool_get_array(mesh, 'edgesOnEdge', edgesOnEdge)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      call iamas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex_sign)
      call iamas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call iamas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      call iamas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      call iamas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call iamas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      call iamas_pool_get_array(mesh, 'fEdge', fEdge)
      call iamas_pool_get_array(mesh, 'deriv_two', deriv_two)
      call iamas_pool_get_array(mesh, 'zz', zz)
      call iamas_pool_get_array(mesh, 'zxu', zxu)
      call iamas_pool_get_array(mesh, 'latCell', latCell)
      call iamas_pool_get_array(mesh, 'latEdge', latEdge)
      call iamas_pool_get_array(mesh, 'angleEdge', angleEdge)
      call iamas_pool_get_array(mesh, 'defc_a', defc_a)
      call iamas_pool_get_array(mesh, 'defc_b', defc_b)
      call iamas_pool_get_array(mesh, 'meshScalingDel2', meshScalingDel2)
      call iamas_pool_get_array(mesh, 'meshScalingDel4', meshScalingDel4)
      call iamas_pool_get_array(mesh, 'u_init', u_init)
      call iamas_pool_get_array(mesh, 'v_init', v_init)
      call iamas_pool_get_array(mesh, 't_init', t_init)
      call iamas_pool_get_array(mesh, 'qv_init', qv_init)

      call iamas_pool_get_array(mesh, 'rdzu', rdzu)
      call iamas_pool_get_array(mesh, 'rdzw', rdzw)
      call iamas_pool_get_array(mesh, 'fzm', fzm)
      call iamas_pool_get_array(mesh, 'fzp', fzp)
      call iamas_pool_get_array(mesh, 'zgrid', zgrid)

      call iamas_pool_get_array(tend, 'u', tend_u)
      call iamas_pool_get_array(tend, 'theta_m', tend_theta)
      call iamas_pool_get_array(tend, 'w', tend_w)
      call iamas_pool_get_array(tend, 'rho_zz', tend_rho)
      call iamas_pool_get_array(tend, 'rt_diabatic_tend', rt_diabatic_tend)
      call iamas_pool_get_array(tend, 'u_euler', tend_u_euler)
      call iamas_pool_get_array(tend, 'theta_euler', tend_theta_euler)
      call iamas_pool_get_array(tend, 'w_euler', tend_w_euler)
      call iamas_pool_get_array(tend, 'w_pgf', tend_w_pgf)
      call iamas_pool_get_array(tend, 'w_buoy', tend_w_buoy)

      call iamas_pool_get_array(diag, 'cqw', cqw)
      call iamas_pool_get_array(diag, 'cqu', cqu)

      call iamas_pool_get_dimension(mesh, 'nCells', nCells)
      call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call iamas_pool_get_dimension(mesh, 'nVertices', nVertices)
      call iamas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call iamas_pool_get_dimension(mesh, 'nEdgesSolve', nEdgesSolve)
      call iamas_pool_get_dimension(mesh, 'vertexDegree', vertexDegree)
      call iamas_pool_get_dimension(mesh, 'maxEdges', maxEdges)
      call iamas_pool_get_dimension(mesh, 'maxEdges2', maxEdges2)

      call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)
      call iamas_pool_get_dimension(state, 'moist_start', moist_start)
      call iamas_pool_get_dimension(state, 'moist_end', moist_end)

      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'nAdvCellsForEdge', nAdvCellsForEdge)
      call iamas_pool_get_array(mesh, 'advCellsForEdge', advCellsForEdge)
      call iamas_pool_get_array(mesh, 'adv_coefs', adv_coefs)
      call iamas_pool_get_array(mesh, 'adv_coefs_3rd', adv_coefs_3rd)

      call iamas_pool_get_array(mesh, 'cf1', cf1)
      call iamas_pool_get_array(mesh, 'cf2', cf2)
      call iamas_pool_get_array(mesh, 'cf3', cf3)

      !
      ! rthdynten is currently associated with packages, and if those packages
      ! are not active at run-time, we need to produce an rthdynten array for
      ! use in the atm_compute_dyn_tend_work routine
      !
      inactive_rthdynten = .false.
      if (.not. associated(rthdynten)) then
         allocate(rthdynten(nVertLevels,nCells+1))
         rthdynten(:,nCells+1) = 0.0_RKIND
         inactive_rthdynten = .true.
      end if
      c_str = trim(config_horiz_mixing) // c_null_char

      call atm_compute_dyn_tend_kokkos_f(nCells, nEdges, nVertices, nVertLevels, &
         nCellsSolve, nEdgesSolve, vertexDegree, maxEdges, maxEdges2, num_scalars, moist_start, moist_end, &
         fEdge, dvEdge, dcEdge, invDcEdge, invDvEdge, invAreaCell, invAreaTriangle, meshScalingDel2, meshScalingDel4, &
         weightsOnEdge, zgrid, rho_edge, rho_zz, ru, u, v, tend_u, &
         divergence, vorticity, ke, pv_edge, theta_m, rw, tend_rho, &
         rt_diabatic_tend, tend_theta, tend_w, w, cqw, rb, rr, pp, pressure_b, phi_p, phi_base, zz, zxu, cqu, & 
         h_divergence, kdiff, edgesOnCell_sign, edgesOnVertex_sign, rw_save, ru_save, &
         theta_m_save, exner, rr_save, scalars, tend_u_euler, tend_w_euler, tend_theta_euler, deriv_two, &
         cellsOnEdge, verticesOnEdge, edgesOnCell, edgesOnEdge, cellsOnCell, edgesOnVertex, nEdgesOnCell, nEdgesOnEdge, &
         latCell, latEdge, angleEdge, u_init, v_init, advCellsForEdge, nAdvCellsForEdge, adv_coefs, adv_coefs_3rd, &
         rdzu, rdzw, fzm, fzp, qv_init, t_init, cf1, cf2, cf3, r_earth, ur_cell, vr_cell, defc_a, defc_b, &
         tend_w_pgf, tend_w_buoy, coef_3rd_order, c_s, config_mix_full, c_str, config_del4u_div_factor, &
         config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_theta_eddy_visc2, config_v_theta_eddy_visc2, &
         config_h_theta_eddy_visc4, config_h_mom_eddy_visc4, config_visc4_2dsmag, config_len_disp, rk_step, dt, &
         config_iamas_cam_coef, config_include_kinetic_visc,  &
         config_rayleigh_damp_u, config_rayleigh_damp_u_timescale_days, config_number_rayleigh_damp_u_levels, &
         tend_rtheta_adv, rthdynten, qtot, tend_rtheta_physics, tend_rho_physics, tend_ru_physics,&
         delsq_theta, delsq_w, delsq_divergence,delsq_u,delsq_vorticity,dpdz, &
         cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
         cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

      call iamas_les_add_sgs_tendencies(tend, state, diag, diag_physics, mesh, configs, &
                                         nVertLevels, dt, rk_step, dynamics_substep, &
                                         cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd)

      ! call atm_compute_dyn_tend_work(nCells, nEdges, nVertices, nVertLevels, &
      !    nCellsSolve, nEdgesSolve, vertexDegree, maxEdges, maxEdges2, num_scalars, moist_start, moist_end, &
      !    fEdge, dvEdge, dcEdge, invDcEdge, invDvEdge, invAreaCell, invAreaTriangle, meshScalingDel2, meshScalingDel4, &
      !    weightsOnEdge, zgrid, rho_edge, rho_zz, ru, u, v, tend_u, &
      !    divergence, vorticity, ke, pv_edge, theta_m, rw, tend_rho, &
      !    rt_diabatic_tend, tend_theta, tend_w, w, cqw, rb, rr, pp, pressure_b, phi_p, phi_base, zz, zxu, cqu, & 
      !    h_divergence, kdiff, edgesOnCell_sign, edgesOnVertex_sign, rw_save, ru_save, &
      !    theta_m_save, exner, rr_save, scalars, tend_u_euler, tend_w_euler, tend_theta_euler, deriv_two, &
      !    cellsOnEdge, verticesOnEdge, edgesOnCell, edgesOnEdge, cellsOnCell, edgesOnVertex, nEdgesOnCell, nEdgesOnEdge, &
      !    latCell, latEdge, angleEdge, u_init, v_init, advCellsForEdge, nAdvCellsForEdge, adv_coefs, adv_coefs_3rd, &
      !    rdzu, rdzw, fzm, fzp, qv_init, t_init, cf1, cf2, cf3, r_earth, ur_cell, vr_cell, defc_a, defc_b, &
      !    tend_w_pgf, tend_w_buoy, coef_3rd_order, c_s, config_mix_full, c_str, config_del4u_div_factor, &
      !    config_h_mom_eddy_visc2, config_v_mom_eddy_visc2, config_h_theta_eddy_visc2, config_v_theta_eddy_visc2, &
      !    config_h_theta_eddy_visc4, config_h_mom_eddy_visc4, config_visc4_2dsmag, config_len_disp, rk_step, dt, &
      !    config_iamas_cam_coef, config_include_kinetic_visc,  &
      !    config_rayleigh_damp_u, config_rayleigh_damp_u_timescale_days, config_number_rayleigh_damp_u_levels, &
      !    tend_rtheta_adv, rthdynten, &
      !    cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
      !    cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

      if (inactive_rthdynten) then
         deallocate(rthdynten)
      end if

   end subroutine atm_compute_dyn_tend



   subroutine atm_compute_solve_diagnostics(dt, state, time_lev, diag, mesh, configs, &
                                            cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                            rk_step )
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
   ! Compute diagnostic fields used in the tendency computations
   !
   ! Input: state (s), grid - grid metadata
   !
   ! Output: diag - computed diagnostics
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
      use iamas_atm_dimensions, only: maxEdges, maxEdges2
      implicit none

      real (kind=RKIND), intent(in) :: dt
      type (iamas_pool_type), intent(inout) :: state
      integer, intent(in) :: time_lev                   ! which time level of state to use
      integer, intent(in), optional :: rk_step          ! which rk_step
      type (iamas_pool_type), intent(inout) :: diag
      type (iamas_pool_type), intent(in) :: mesh
      type (iamas_pool_type), intent(in) :: configs
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd


      integer, pointer :: nCells, nEdges, nVertices, nVertLevels, vertexDegree
      real (kind=RKIND), dimension(:), pointer :: fVertex, fEdge, invAreaTriangle, invAreaCell
      real (kind=RKIND), dimension(:), pointer :: dvEdge, dcEdge, invDvEdge, invDcEdge
      real (kind=RKIND), dimension(:,:), pointer :: weightsOnEdge, kiteAreasOnVertex, h_edge, h, u, v, &
                                                    vorticity, ke, pv_edge, pv_vertex, pv_cell, gradPVn, gradPVt, &
                                                    divergence
      integer, dimension(:,:), pointer :: cellsOnEdge, cellsOnVertex, verticesOnEdge, edgesOnCell, edgesOnEdge, edgesOnVertex, &
                                          kiteForCell, verticesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnVertex_sign, edgesOnCell_sign
      integer, dimension(:), pointer :: nEdgesOnCell, nEdgesOnEdge

      real (kind=RKIND), pointer :: config_apvm_upwinding


      call iamas_pool_get_config(configs, 'config_apvm_upwinding', config_apvm_upwinding)

      call iamas_pool_get_array(state, 'rho_zz', h, time_lev)
      call iamas_pool_get_array(state, 'u', u, time_lev)

      call iamas_pool_get_array(diag, 'v', v)
      call iamas_pool_get_array(diag, 'rho_edge', h_edge)
      call iamas_pool_get_array(diag, 'vorticity', vorticity)
      call iamas_pool_get_array(diag, 'divergence', divergence)
      call iamas_pool_get_array(diag, 'ke', ke)
      call iamas_pool_get_array(diag, 'pv_edge', pv_edge)
      call iamas_pool_get_array(diag, 'pv_vertex', pv_vertex)
      call iamas_pool_get_array(diag, 'pv_cell', pv_cell)
      call iamas_pool_get_array(diag, 'gradPVn', gradPVn)
      call iamas_pool_get_array(diag, 'gradPVt', gradPVt)

      call iamas_pool_get_array(mesh, 'weightsOnEdge', weightsOnEdge)
      call iamas_pool_get_array(mesh, 'kiteAreasOnVertex', kiteAreasOnVertex)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'cellsOnVertex', cellsOnVertex)
      call iamas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      call iamas_pool_get_array(mesh, 'verticesOnCell', verticesOnCell)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'nEdgesOnEdge', nEdgesOnEdge)
      call iamas_pool_get_array(mesh, 'edgesOnEdge', edgesOnEdge)
      call iamas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      call iamas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex_sign)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'kiteForCell', kiteForCell)
      call iamas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call iamas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      call iamas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      call iamas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call iamas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      call iamas_pool_get_array(mesh, 'fVertex', fVertex)
      call iamas_pool_get_array(mesh, 'fEdge', fEdge)

      call iamas_pool_get_dimension(mesh, 'nCells', nCells)
      call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call iamas_pool_get_dimension(mesh, 'nVertices', nVertices)
      call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
      call iamas_pool_get_dimension(mesh, 'vertexDegree', vertexDegree)

      call atm_compute_solve_diagnostics_kokkos_f(nVertLevels, maxEdges2, maxEdges, nCells, nEdges, nVertices, &
              vertexDegree, dt, config_apvm_upwinding, &
              fVertex, fEdge, invAreaTriangle, invAreaCell, dvEdge, dcEdge, invDvEdge, invDcEdge, &
              weightsOnEdge, kiteAreasOnVertex, h_edge, h, u, v, vorticity, ke, pv_edge, pv_vertex, pv_cell, &
              gradPVn, gradPVt, divergence, cellsOnEdge, cellsOnVertex, verticesOnEdge, edgesOnCell, edgesOnEdge, &
              edgesOnVertex, kiteForCell, verticesOnCell, edgesOnVertex_sign, edgesOnCell_sign, nEdgesOnCell, nEdgesOnEdge, &
              cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, ke_edge, ke_vertex, &
              rk_step)
      ! call atm_compute_solve_diagnostics_work(nCells, nEdges, nVertices, &
      !          vertexDegree, dt, config_apvm_upwinding, &
      !          fVertex, fEdge, invAreaTriangle, invAreaCell, dvEdge, dcEdge, invDvEdge, invDcEdge, &
      !          weightsOnEdge, kiteAreasOnVertex, h_edge, h, u, v, vorticity, ke, pv_edge, pv_vertex, pv_cell, &
      !          gradPVn, gradPVt, divergence, cellsOnEdge, cellsOnVertex, verticesOnEdge, edgesOnCell, edgesOnEdge, &
      !          edgesOnVertex, kiteForCell, verticesOnCell, edgesOnVertex_sign, edgesOnCell_sign, nEdgesOnCell, nEdgesOnEdge, &
      !          cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
      !          rk_step)

   end subroutine atm_compute_solve_diagnostics

   subroutine atm_init_coupled_diagnostics(state, time_lev, diag, mesh, configs, &
                                       cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                       cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

      implicit none
   
      type (iamas_pool_type), intent(inout) :: state
      integer, intent(in) :: time_lev                    ! which time level to use from state
      type (iamas_pool_type), intent(inout) :: diag
      type (iamas_pool_type), intent(inout) :: mesh
      type (iamas_pool_type), intent(in) :: configs
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd

      integer :: i, k, iCell, iEdge, cell1, cell2
      integer, pointer :: nCells, nEdges, nVertLevels
      integer, pointer :: index_qv
      real (kind=RKIND) :: p0, rcv, flux
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge, edgesOnCell
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign
      real (kind=RKIND), dimension(:,:), pointer :: theta_m
      real (kind=RKIND), dimension(:,:), pointer :: theta
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz
      real (kind=RKIND), dimension(:,:), pointer :: rho
      real (kind=RKIND), dimension(:,:), pointer :: rho_p
      real (kind=RKIND), dimension(:,:), pointer :: rho_base
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_base
      real (kind=RKIND), dimension(:,:), pointer :: theta_base
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: zz
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars
      real (kind=RKIND), dimension(:,:), pointer :: ru
      real (kind=RKIND), dimension(:,:), pointer :: rw
      real (kind=RKIND), dimension(:,:), pointer :: u
      real (kind=RKIND), dimension(:,:), pointer :: w
      real (kind=RKIND), dimension(:,:), pointer :: pressure_p
      real (kind=RKIND), dimension(:,:), pointer :: pressure_base
      real (kind=RKIND), dimension(:,:), pointer :: phi_p
      real (kind=RKIND), dimension(:,:), pointer :: phi_base
      real (kind=RKIND), dimension(:,:), pointer :: exner
      real (kind=RKIND), dimension(:,:), pointer :: exner_base
      real (kind=RKIND), dimension(:), pointer :: fzm, fzp
      real (kind=RKIND), dimension(:,:,:), pointer :: zb, zb3, zb_cell, zb3_cell


      call iamas_pool_get_dimension(mesh, 'nCells', nCells)
      call iamas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call iamas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
      call iamas_pool_get_dimension(state, 'index_qv', index_qv)

      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)

      call iamas_pool_get_array(state, 'theta_m', theta_m, time_lev)
      call iamas_pool_get_array(diag, 'theta', theta)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz, time_lev)
      call iamas_pool_get_array(diag, 'rho', rho)
      call iamas_pool_get_array(diag, 'rho_p', rho_p)
      call iamas_pool_get_array(diag, 'rho_base', rho_base)
      call iamas_pool_get_array(diag, 'rtheta_base', rtheta_base)
      call iamas_pool_get_array(diag, 'theta_base', theta_base)
      call iamas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call iamas_pool_get_array(mesh, 'zz', zz)
      call iamas_pool_get_array(state, 'scalars', scalars, time_lev)
      call iamas_pool_get_array(diag, 'ru', ru)
      call iamas_pool_get_array(diag, 'rw', rw)
      call iamas_pool_get_array(state, 'u', u, time_lev)
      call iamas_pool_get_array(state, 'w', w, time_lev)
      call iamas_pool_get_array(diag, 'pressure_p', pressure_p)
      call iamas_pool_get_array(diag, 'pressure_base', pressure_base)
      call iamas_pool_get_array(diag, 'phi_p', phi_p)
      call iamas_pool_get_array(diag, 'phi_base', phi_base)
      call iamas_pool_get_array(diag, 'exner', exner)
      call iamas_pool_get_array(diag, 'exner_base', exner_base)
      call iamas_pool_get_array(mesh, 'fzm', fzm)
      call iamas_pool_get_array(mesh, 'fzp', fzp)
      call iamas_pool_get_array(mesh, 'zb', zb)
      call iamas_pool_get_array(mesh, 'zb3', zb3)
      call iamas_pool_get_array(mesh, 'zb_cell', zb_cell)
      call iamas_pool_get_array(mesh, 'zb3_cell', zb3_cell)


      rcv = rgas / (cp-rgas)
      p0 = 1.e5  ! this should come from somewhere else...

      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            theta_m(k,iCell) = theta(k,iCell) * (1._RKIND + rvord * scalars(index_qv,k,iCell))
            rho_zz(k,iCell) = rho(k,iCell) / zz(k,iCell)
         end do
      end do

!$OMP BARRIER

      do iEdge=edgeStart,edgeEnd
         cell1 = cellsOnEdge(1,iEdge)
         cell2 = cellsOnEdge(2,iEdge)
         do k=1,nVertLevels
            ru(k,iEdge) = 0.5 * u(k,iEdge) * (rho_zz(k,cell1) + rho_zz(k,cell2))
         end do
      end do

!$OMP BARRIER

      ! Compute rw (i.e. rho_zz * omega) from rho_zz, w, and ru.
      ! We are reversing the procedure we use in subroutine atm_recover_large_step_variables.
      ! first, the piece that depends on w.
      do iCell=cellStart,cellEnd
         rw(1,iCell) = 0.0
         rw(nVertLevels+1,iCell) = 0.0
         do k=2,nVertLevels
            rw(k,iCell) = w(k,iCell)     &
                          * (fzp(k) * rho_zz(k-1,iCell) + fzm(k) * rho_zz(k,iCell)) &
                          * (fzp(k) * zz(k-1,iCell) + fzm(k) * zz(k,iCell))
         end do
      end do
  
      ! next, the piece that depends on ru
      do iCell=cellStart,cellEnd
         do i=1,nEdgesOnCell(iCell)
            iEdge = edgesOnCell(i,iCell)
            do k = 2,nVertLevels
            flux = (fzm(k)*ru(k,iEdge) + fzp(k)*ru(k-1,iEdge))
            rw(k,iCell) = rw(k,iCell)   &
                          - edgesOnCell_sign(i,iCell) * (zb_cell(k,i,iCell) + sign(1.0_RKIND,flux) * zb3_cell(k,i,iCell))*flux   &
                          * (fzp(k) * zz(k-1,iCell) + fzm(k) * zz(k,iCell))
            end do
         end do
      end do

      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            rho_p(k,iCell) = rho_zz(k,iCell) - rho_base(k,iCell)
         end do
      end do

      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            rtheta_base(k,iCell) = theta_base(k,iCell) * rho_base(k,iCell)
         end do
      end do

      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            rtheta_p(k,iCell) = theta_m(k,iCell) * rho_p(k,iCell)  &
                                             + rho_base(k,iCell)   * (theta_m(k,iCell) - theta_base(k,iCell))
         end do
      end do

      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            exner(k,iCell) = (zz(k,iCell) * (rgas/p0) * (rtheta_p(k,iCell) + rtheta_base(k,iCell)))**rcv
            exner_base(k,iCell) = (zz(k,iCell) * (rgas/p0) * (rtheta_base(k,iCell)))**rcv  ! WCS addition 20180403
         end do
      end do

      do iCell=cellStart,cellEnd
         do k=1,nVertLevels
            ! jwfeng: phi is obtained from rtheta instead of ln(p/p0)
            phi_base(k,iCell) = cp/cv * log( rgas/p0 * zz(k,iCell) * rtheta_base(k,iCell) )
            phi_p(k,iCell) = cp/cv * log( rgas/p0 * zz(k,iCell) * (rtheta_p(k,iCell)+rtheta_base(k,iCell)) ) - phi_base(k,iCell)
            pressure_p(k,iCell) = zz(k,iCell) * rgas &
                                               * (  exner(k,iCell) * rtheta_p(k,iCell) &
                                                  + rtheta_base(k,iCell) * (exner(k,iCell) - exner_base(k,iCell)) &
                                                 )
            pressure_base(k,iCell) = zz(k,iCell) * rgas * exner_base(k,iCell) * rtheta_base(k,iCell)      ! WCS addition 20180403
            ! pressure_base(k,iCell) = p0 * exp( phi_base(k,iCell) )
            ! pressure_p(k,iCell) = p0 * exp( phi_p(k,iCell)+phi_base(k,iCell) ) - pressure_base(k,iCell)
         end do
      end do

   end subroutine atm_init_coupled_diagnostics


   subroutine atm_rk_dynamics_substep_finish( state, diag, dynamics_substep, dynamics_split, &
                                       cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd, &
                                       cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd)

      implicit none

      !  this routine resets the dry dynamics variables at the end of an rk3 substep for the case
      !  where the dry dynamics is split from the scalar transport (i.e. where the dry dynamics is
      !  using a different, usually smaller, timestep.
      !
      !  WCS 18 November 2014

      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(inout) :: diag
      integer, intent(in) :: dynamics_substep, dynamics_split
      integer, intent(in) :: cellStart, cellEnd, vertexStart, vertexEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, vertexSolveStart, vertexSolveEnd, edgeSolveStart, edgeSolveEnd

      real (kind=RKIND) :: inv_dynamics_split
      
      real (kind=RKIND), dimension(:,:), pointer :: ru
      real (kind=RKIND), dimension(:,:), pointer :: ru_save
      real (kind=RKIND), dimension(:,:), pointer :: rw
      real (kind=RKIND), dimension(:,:), pointer :: rw_save
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p
      real (kind=RKIND), dimension(:,:), pointer :: rtheta_p_save
      real (kind=RKIND), dimension(:,:), pointer :: rho_p
      real (kind=RKIND), dimension(:,:), pointer :: rho_p_save

      real (kind=RKIND), dimension(:,:), pointer :: u_1, u_2
      real (kind=RKIND), dimension(:,:), pointer :: w_1, w_2
      real (kind=RKIND), dimension(:,:), pointer :: theta_m_1, theta_m_2
      real (kind=RKIND), dimension(:,:), pointer :: rho_zz_1, rho_zz_2, rho_zz_old_split
      real (kind=RKIND), dimension(:,:), pointer :: ruAvg, wwAvg, ruAvg_split, wwAvg_split

      call iamas_pool_get_array(diag, 'ru', ru)
      call iamas_pool_get_array(diag, 'ru_save', ru_save)
      call iamas_pool_get_array(diag, 'rw', rw)
      call iamas_pool_get_array(diag, 'rw_save', rw_save)
      call iamas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call iamas_pool_get_array(diag, 'rtheta_p_save', rtheta_p_save)
      call iamas_pool_get_array(diag, 'rho_p', rho_p)
      call iamas_pool_get_array(diag, 'rho_p_save', rho_p_save)
      call iamas_pool_get_array(diag, 'rho_zz_old_split', rho_zz_old_split)
      call iamas_pool_get_array(diag, 'ruAvg', ruAvg)
      call iamas_pool_get_array(diag, 'ruAvg_split', ruAvg_split)
      call iamas_pool_get_array(diag, 'wwAvg', wwAvg)
      call iamas_pool_get_array(diag, 'wwAvg_split', wwAvg_split)

      call iamas_pool_get_array(state, 'u', u_1, 1)
      call iamas_pool_get_array(state, 'u', u_2, 2)
      call iamas_pool_get_array(state, 'w', w_1, 1)
      call iamas_pool_get_array(state, 'w', w_2, 2)
      call iamas_pool_get_array(state, 'theta_m', theta_m_1, 1)
      call iamas_pool_get_array(state, 'theta_m', theta_m_2, 2)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz_1, 1)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz_2, 2)

      inv_dynamics_split = 1.0_RKIND / real(dynamics_split)
      
      if (dynamics_substep < dynamics_split) then

         ru_save(:,edgeStart:edgeEnd) = ru(:,edgeStart:edgeEnd)
         rw_save(:,cellStart:cellEnd) = rw(:,cellStart:cellEnd)
         rtheta_p_save(:,cellStart:cellEnd) = rtheta_p(:,cellStart:cellEnd)
         rho_p_save(:,cellStart:cellEnd) = rho_p(:,cellStart:cellEnd)

         u_1(:,edgeStart:edgeEnd) = u_2(:,edgeStart:edgeEnd)
         w_1(:,cellStart:cellEnd) = w_2(:,cellStart:cellEnd)
         theta_m_1(:,cellStart:cellEnd) = theta_m_2(:,cellStart:cellEnd)
         rho_zz_1(:,cellStart:cellEnd) = rho_zz_2(:,cellStart:cellEnd)

      end if

      if (dynamics_substep == 1) then
         ruAvg_split(:,edgeStart:edgeEnd) = ruAvg(:,edgeStart:edgeEnd)
         wwAvg_split(:,cellStart:cellEnd) = wwAvg(:,cellStart:cellEnd)
      else
         ruAvg_split(:,edgeStart:edgeEnd) = ruAvg(:,edgeStart:edgeEnd)+ruAvg_split(:,edgeStart:edgeEnd)
         wwAvg_split(:,cellStart:cellEnd) = wwAvg(:,cellStart:cellEnd)+wwAvg_split(:,cellStart:cellEnd)
      end if

      if (dynamics_substep == dynamics_split) then
         ruAvg(:,edgeStart:edgeEnd) = ruAvg_split(:,edgeStart:edgeEnd) * inv_dynamics_split
         wwAvg(:,cellStart:cellEnd) = wwAvg_split(:,cellStart:cellEnd) * inv_dynamics_split
         rho_zz_1(:,cellStart:cellEnd) = rho_zz_old_split(:,cellStart:cellEnd)
      end if

   end subroutine atm_rk_dynamics_substep_finish


!-------------------------------------------------------------------------
!
! these next 2 routines set an approximate zero gradient boundary condition for w for regional_iAMAS
!   
   subroutine atm_zero_gradient_w_bdy( state, mesh, cellSolveStart, cellSolveEnd )

      ! reconstitute state variables from acoustic-step perturbation variables 
      ! after the acoustic steps.  The perturbation variables were originally set in
      ! subroutine atm_set_smlstep_pert_variables prior to their acoustic-steps update.
      ! we are also computing a few other state-derived variables here.

      implicit none

      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(inout) :: mesh
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      real (kind=RKIND), dimension(:,:), pointer :: w

      integer, dimension(:), pointer :: bdyMaskCell, nearestRelaxationCell
      integer, pointer :: nCells

      call iamas_pool_get_array(state, 'w', w, 2)
      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call iamas_pool_get_array(mesh, 'nearestRelaxationCell', nearestRelaxationCell)
      call iamas_pool_get_dimension(mesh, 'nCells', nCells)
      
      call atm_zero_gradient_w_bdy_work( w, bdyMaskCell, nearestRelaxationCell, nCells, cellSolveStart, cellSolveEnd )

   end subroutine atm_zero_gradient_w_bdy

!-------------------------------------------------------------------------

   subroutine atm_zero_gradient_w_bdy_work( w, bdyMaskCell, nearestRelaxationCell, nCells, cellSolveStart, cellSolveEnd )

      use iamas_atm_dimensions

      implicit none

      !
      ! Dummy arguments
      !
      integer, intent(in) :: cellSolveStart, cellSolveEnd, nCells
      integer, dimension(nCells+1), intent(in) :: bdyMaskCell, nearestRelaxationCell
      real (kind=RKIND), dimension(nVertLevels+1,nCells+1), intent(inout) :: w

      ! local variables

      integer :: iCell, k

      do iCell=cellSolveStart,cellSolveEnd
         if (bdyMaskCell(iCell) > nRelaxZone) then
!DIR$ IVDEP
            do k = 2, nVertLevels
              !w(k,iCell) = w(k,nearestRelaxationCell(iCell))
              w(k,iCell) = 0.0   !To fix numerical instabilities caused by the zero-gradient condition on inflow  
            end do
         end if  
      end do

   end subroutine atm_zero_gradient_w_bdy_work

!-------------------------------------------------------------------------

   subroutine atm_bdy_adjust_dynamics_speczone_tend( tend, mesh, config, nVertLevels,               &
                                                     ru_driving_tend, rt_driving_tend, rho_driving_tend,         &
                                                     cellStart, cellEnd, edgeStart, edgeEnd,                     &
                                                     cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd )

      implicit none

      !  this routine resets the dry dynamics variables at the end of an rk3 substep for the case
      !  where the dry dynamics is split from the scalar transport (i.e. where the dry dynamics is
      !  using a different, usually smaller, timestep.
      !
      !  WCS Fall 2016

      type (iamas_pool_type), intent(inout) :: tend
      type (iamas_pool_type), intent(in) :: mesh
      type (iamas_pool_type), intent(in) :: config
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd

      real (kind=RKIND), dimension(:,:), intent(in) :: ru_driving_tend, rt_driving_tend, rho_driving_tend
      real (kind=RKIND), dimension(:,:), pointer :: tend_ru, tend_rt, tend_rho, tend_rw, rt_diabatic_tend
      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge

      integer :: iCell, iEdge, k

      call iamas_pool_get_array(tend, 'u', tend_ru)
      call iamas_pool_get_array(tend, 'rho_zz', tend_rho)
      call iamas_pool_get_array(tend, 'theta_m', tend_rt)
      call iamas_pool_get_array(tend, 'w', tend_rw)
      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call iamas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)
      call iamas_pool_get_array(tend, 'rt_diabatic_tend', rt_diabatic_tend)
      
      do iCell = cellSolveStart, cellSolveEnd
         if(bdyMaskCell(iCell) > nRelaxZone) then
            do k=1, nVertLevels
               tend_rho(k,iCell) = rho_driving_tend(k,iCell)
               tend_rt(k,iCell) = rt_driving_tend(k,iCell)
               tend_rw(k,iCell) = 0.
               rt_diabatic_tend(k,iCell) = 0.
            end do
         end if
      end do

      do iEdge = edgeSolveStart, edgeSolveEnd
         if(bdyMaskEdge(iEdge) > nRelaxZone) then
            do k=1, nVertLevels
               tend_ru(k,iEdge) = ru_driving_tend(k,iEdge)
            end do
         end if
      end do
      
    end subroutine atm_bdy_adjust_dynamics_speczone_tend

!-------------------------------------------------------------------------

   subroutine atm_bdy_adjust_dynamics_relaxzone_tend( tend, state, diag, mesh, nVertLevels, dt,                                             &
                                                      ru_driving_values, rt_driving_values, rho_driving_values,                                     &
                                                      cellStart, cellEnd, edgeStart, edgeEnd,                               &
                                                      cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd )

      implicit none

      !  this routine resets the dry dynamics variables at the end of an rk3 substep for the case
      !  where the dry dynamics is split from the scalar transport (i.e. where the dry dynamics is
      !  using a different, usually smaller, timestep.
      !
      !  WCS Fall 2016

      type (iamas_pool_type), intent(in) :: state
      type (iamas_pool_type), intent(inout) :: tend
      type (iamas_pool_type), intent(in) :: diag
      type (iamas_pool_type), intent(in) :: mesh
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd, edgeStart, edgeEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd, edgeSolveStart, edgeSolveEnd

      real (kind=RKIND), intent(in) :: dt

      real (kind=RKIND), dimension(:,:), intent(in) :: ru_driving_values, rt_driving_values, rho_driving_values

      real (kind=RKIND), dimension(:,:), pointer :: tend_ru, tend_rt, tend_rho, tend_rw, ru, theta_m, rho_zz
      real (kind=RKIND), dimension(:), pointer :: dcEdge, dvEdge, invDcEdge, invDvEdge, invAreaCell, invAreaTriangle
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign, edgesOnVertex_sign
      integer, dimension(:), pointer :: bdyMaskCell, bdyMaskEdge, nEdgesOnCell
      integer, dimension(:,:), pointer :: cellsOnEdge, verticesOnEdge, edgesOnCell, edgesOnVertex
      integer, pointer :: vertexDegree
      

      real (kind=RKIND) :: edge_sign, laplacian_filter_coef, rayleigh_damping_coef, r_dc, r_dv, invArea
      real (kind=RKIND), dimension(nVertLevels) :: divergence1, divergence2, vorticity1, vorticity2      
      integer :: iCell, iEdge, i, k, cell1, cell2, iEdge_vort, iEdge_div
      integer :: vertex1, vertex2, iVertex

      real (kind=RKIND), dimension(:), pointer :: meshScalingRegionalCell, meshScalingRegionalEdge

      call iamas_pool_get_array(tend, 'u', tend_ru)
      call iamas_pool_get_array(tend, 'rho_zz', tend_rho)
      call iamas_pool_get_array(tend, 'theta_m', tend_rt)
      call iamas_pool_get_array(tend, 'w', tend_rw)
      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call iamas_pool_get_array(mesh, 'bdyMaskEdge', bdyMaskEdge)

      call iamas_pool_get_array(mesh, 'meshScalingRegionalCell', meshScalingRegionalCell)
      call iamas_pool_get_array(mesh, 'meshScalingRegionalEdge', meshScalingRegionalEdge)

      call iamas_pool_get_array(diag, 'ru', ru)
      call iamas_pool_get_array(state, 'theta_m', theta_m, 2)
      call iamas_pool_get_array(state, 'rho_zz', rho_zz, 2)

      call iamas_pool_get_dimension(mesh, 'vertexDegree', vertexDegree)
      call iamas_pool_get_array(mesh, 'dcEdge', dcEdge)
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge)
      call iamas_pool_get_array(mesh, 'invDcEdge', invDcEdge)
      call iamas_pool_get_array(mesh, 'invDvEdge', invDvEdge)
      call iamas_pool_get_array(mesh, 'invAreaCell', invAreaCell)
      call iamas_pool_get_array(mesh, 'invAreaTriangle', invAreaTriangle)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)
      call iamas_pool_get_array(mesh, 'edgesOnVertex_sign', edgesOnVertex_sign)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'edgesOnVertex', edgesOnVertex)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell',nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'verticesOnEdge', verticesOnEdge)
      
      !  First, Rayleigh damping terms for ru, rtheta_m and rho_zz

      do iCell = cellSolveStart, cellSolveEnd
         if( (bdyMaskCell(iCell) > 1) .and. (bdyMaskCell(iCell) <= nRelaxZone) ) then
            rayleigh_damping_coef = (real(bdyMaskCell(iCell)) - 1.)/real(nRelaxZone)/(50.*dt*meshScalingRegionalCell(iCell))
            do k=1, nVertLevels
               tend_rho(k,iCell) = tend_rho(k,iCell) - rayleigh_damping_coef * (rho_zz(k,iCell) - rho_driving_values(k,iCell))
               tend_rt(k,iCell)  = tend_rt(k,iCell)  - rayleigh_damping_coef * (rho_zz(k,iCell)*theta_m(k,iCell) - rt_driving_values(k,iCell))
            end do
         end if
      end do

      do iEdge = edgeStart, edgeEnd
         if( (bdyMaskEdge(iEdge) > 1) .and. (bdyMaskEdge(iEdge) <= nRelaxZone) ) then
            rayleigh_damping_coef = (real(bdyMaskEdge(iEdge)) - 1.)/real(nRelaxZone)/(50.*dt*meshScalingRegionalEdge(iEdge))
            do k=1, nVertLevels
               tend_ru(k,iEdge) = tend_ru(k,iEdge) - rayleigh_damping_coef * (ru(k,iEdge) - ru_driving_values(k,iEdge))
            end do
         end if
      end do
      
      !  Second, the horizontal filter for rtheta_m and rho_zz

      do iCell = cellSolveStart, cellSolveEnd ! threaded over cells

         if ( (bdyMaskCell(iCell) > 1) .and. (bdyMaskCell(iCell) <= nRelaxZone) ) then ! relaxation zone

            laplacian_filter_coef = (real(bdyMaskCell(iCell)) - 1.)/real(nRelaxZone)/(10.*dt*meshScalingRegionalCell(iCell))
            !
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               !  edge_sign = r_areaCell*edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * invDcEdge(iEdge) * laplacian_filter_coef
               ! this is a dimensionless laplacian, so we leave out the r_areaCell
               edge_sign = edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * invDcEdge(iEdge) * laplacian_filter_coef
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
               do k=1,nVertLevels
                  tend_rt(k,iCell)  = tend_rt(k,iCell)  + edge_sign*(   (rho_zz(k,cell2)*theta_m(k,cell2)-rt_driving_values(k,cell2)) &
                                                                    - (rho_zz(k,cell1)*theta_m(k,cell1)-rt_driving_values(k,cell1)) )
                  tend_rho(k,iCell) = tend_rho(k,iCell) + edge_sign*(   (rho_zz(k,cell2)-rho_driving_values(k,cell2)) &
                                                                    - (rho_zz(k,cell1)-rho_driving_values(k,cell1)) )
               end do
            end do

         end if

      end do

      !  Third (and last), the horizontal filter for ru

      do iEdge = edgeStart, edgeEnd

         if ( (bdyMaskEdge(iEdge) > 1) .and. (bdyMaskEdge(iEdge) <= nRelaxZone) ) then ! relaxation zone

            laplacian_filter_coef = dcEdge(iEdge)**2 * (real(bdyMaskEdge(iEdge)) - 1.)/   &
                                                real(nRelaxZone)/(10.*dt*meshScalingRegionalEdge(iEdge))

            cell1 = cellsOnEdge(1,iEdge)
            cell2 = cellsOnEdge(2,iEdge)
            vertex1 = verticesOnEdge(1,iEdge)
            vertex2 = verticesOnEdge(2,iEdge)
            r_dc = invDcEdge(iEdge)
            r_dv = min(invDvEdge(iEdge), 4*invDcEdge(iEdge))

            iCell = cell1
            invArea = invAreaCell(iCell)
            divergence1(1:nVertLevels) = 0.
            do i=1,nEdgesOnCell(iCell)
               iEdge_div = edgesOnCell(i,iCell)
               edge_sign = invArea * dvEdge(iEdge_div) * edgesOnCell_sign(i,iCell)
               do k=1,nVertLevels
                  divergence1(k) = divergence1(k) + edge_sign * (ru(k,iEdge_div) - ru_driving_values(k,iEdge_div))
               end do
            end do

            iCell = cell2
            invArea = invAreaCell(iCell)
            divergence2(1:nVertLevels) = 0.
            do i=1,nEdgesOnCell(iCell)
               iEdge_div = edgesOnCell(i,iCell)
               edge_sign = invArea * dvEdge(iEdge_div) * edgesOnCell_sign(i,iCell)
               do k=1,nVertLevels
                  divergence2(k) = divergence2(k) + edge_sign * (ru(k,iEdge_div) - ru_driving_values(k,iEdge_div))
               end do
            end do
            
            iVertex = vertex1
            vorticity1(1:nVertLevels) = 0.
            do i=1,vertexDegree
               iEdge_vort = edgesOnVertex(i,iVertex)
               edge_sign = invAreaTriangle(iVertex) * dcEdge(iEdge_vort) * edgesOnVertex_sign(i,iVertex)
               do k=1,nVertLevels
                  vorticity1(k) = vorticity1(k) + edge_sign * (ru(k,iEdge_vort) - ru_driving_values(k,iEdge_vort))
               end do
            end do

            iVertex = vertex2
            vorticity2(1:nVertLevels) = 0.
            do i=1,vertexDegree
               iEdge_vort = edgesOnVertex(i,iVertex)
               edge_sign = invAreaTriangle(iVertex) * dcEdge(iEdge_vort) * edgesOnVertex_sign(i,iVertex)
               do k=1,nVertLevels
                  vorticity2(k) = vorticity2(k) + edge_sign * (ru(k,iEdge_vort) - ru_driving_values(k,iEdge_vort))
               end do
            end do

            ! Compute diffusion, computed as \nabla divergence - k \times \nabla vorticity
            !
             do k=1,nVertLevels
                tend_ru(k,iEdge) = tend_ru(k,iEdge) + laplacian_filter_coef * (  ( divergence2(k) - divergence1(k) ) * r_dc  &
                                                                                -( vorticity2(k)  - vorticity1(k)  ) * r_dv )
             end do

          end if  !  end test for relaxation-zone edge

       end do  !  end of loop over edges
       
   end subroutine atm_bdy_adjust_dynamics_relaxzone_tend
      

   subroutine atm_bdy_reset_speczone_values( state, diag, mesh, nVertLevels, &
                                             rt_driving_values, rho_driving_values, &
                                             cellStart, cellEnd, &
                                             cellSolveStart, cellSolveEnd )

      implicit none

      !  this routine resets theta_m and rtheta_m after the microphysics, i.e. at the very end of the timestep
      !
      !  WCS 24 February 2017

      type (iamas_pool_type), intent(in) :: state
      type (iamas_pool_type), intent(in) :: diag
      type (iamas_pool_type), intent(in) :: mesh
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      real (kind=RKIND), dimension(:,:), intent(in) :: rt_driving_values, rho_driving_values

      real (kind=RKIND), dimension(:,:), pointer :: theta_m, rtheta_p, rtheta_base
      integer, dimension(:), pointer :: bdyMaskCell
      
      integer :: iCell, k

      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call iamas_pool_get_array(state, 'theta_m', theta_m, 2)
      call iamas_pool_get_array(diag, 'rtheta_p', rtheta_p)
      call iamas_pool_get_array(diag, 'rtheta_base', rtheta_base)
      
      do iCell = cellSolveStart, cellSolveEnd
         if( bdyMaskCell(iCell) > nRelaxZone) then
            do k=1, nVertLevels
              theta_m(k,iCell) = rt_driving_values(k,iCell)/rho_driving_values(k,iCell)
              rtheta_p(k,iCell) = rt_driving_values(k,iCell) - rtheta_base(k,iCell)
            end do
         end if
      end do

   end subroutine atm_bdy_reset_speczone_values

!-------------------------------------------------------------------------
   subroutine atm_bdy_adjust_scalars( state, diag, mesh, config, scalars_driving, nVertLevels, dt, dt_rk, &
                                       cellStart, cellEnd, &
                                       cellSolveStart, cellSolveEnd )

      implicit none

      !  this routine resets the dry dynamics variables at the end of an rk3 substep for the case
      !  where the dry dynamics is split from the scalar transport (i.e. where the dry dynamics is
      !  using a different, usually smaller, timestep.
      !
      !  WCS 24 February 2017

      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(in) :: diag
      type (iamas_pool_type), intent(in) :: mesh
      type (iamas_pool_type), intent(in) :: config
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      real (kind=RKIND), intent(in) :: dt, dt_rk
      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalars_driving
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_new
      real (kind=RKIND), dimension(:,:), pointer :: edgesOnCell_sign

      real (kind=RKIND), dimension(:), pointer :: invDcEdge, dvEdge, meshScalingRegionalCell
      integer, dimension(:), pointer :: nEdgesOnCell
      integer, dimension(:,:), pointer :: edgesOnCell, cellsOnEdge
      integer, pointer :: nCells, maxEdges, num_scalars
      integer, dimension(:), pointer :: bdyMaskCell

      call iamas_pool_get_array(state, 'scalars', scalars_new, 2)

      call iamas_pool_get_array(mesh, 'invDcEdge', invDcEdge )
      call iamas_pool_get_array(mesh, 'dvEdge', dvEdge )
      call iamas_pool_get_array(mesh, 'edgesOnCell', edgesOnCell)
      call iamas_pool_get_array(mesh, 'nEdgesOnCell', nEdgesOnCell)
      call iamas_pool_get_array(mesh, 'cellsOnEdge', cellsOnEdge)
      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)
      call iamas_pool_get_array(mesh, 'meshScalingRegionalCell', meshScalingRegionalCell)
      call iamas_pool_get_array(mesh, 'edgesOnCell_sign', edgesOnCell_sign)

      call iamas_pool_get_dimension(mesh, 'nCells', nCells)
      call iamas_pool_get_dimension(mesh, 'maxEdges', maxEdges)

      call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)

      call atm_bdy_adjust_scalars_work( scalars_new, scalars_driving, dt, dt_rk, &
                                        nVertLevels, nCells, num_scalars, &
                                        nEdgesOnCell, edgesOnCell, EdgesOnCell_sign, cellsOnEdge, dvEdge, invDcEdge, bdyMaskCell, &
                                        meshScalingRegionalCell,  &
                                        cellStart, cellEnd, &
                                        cellSolveStart, cellSolveEnd )

   end subroutine atm_bdy_adjust_scalars

!-------------------------------------------------------------------------

   subroutine atm_bdy_adjust_scalars_work( scalars_new, scalars_driving, dt, dt_rk, &
                                           nVertLevels, nCells, num_scalars, &
                                           nEdgesOnCell, edgesOnCell, EdgesOnCell_sign, cellsOnEdge, dvEdge, invDcEdge, bdyMaskCell, &
                                           meshScalingRegionalCell,  &
                                           cellStart, cellEnd, &
                                           cellSolveStart, cellSolveEnd )

      implicit none

      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalars_driving
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: scalars_new
      real (kind=RKIND), dimension(:,:), intent(in) :: edgesOnCell_sign
      integer, intent(in) :: nVertLevels, nCells, num_scalars
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      integer, dimension(:), intent(in) :: nEdgesOnCell, bdyMaskCell
      integer, dimension(:,:), intent(in) :: edgesOnCell, cellsOnEdge
      real (kind=RKIND), dimension(:), intent(in) :: dvEdge, invDcEdge, meshScalingRegionalCell
      real (kind=RKIND), intent(in) :: dt, dt_rk

      ! local variables

      real (kind=RKIND), dimension(1:num_scalars,1:nVertLevels, cellSolveStart:cellSolveEnd) :: scalars_tmp
      real (kind=RKIND) :: edge_sign, laplacian_filter_coef, rayleigh_damping_coef, filter_flux
      integer :: iCell, iEdge, iScalar, i, k, cell1, cell2

      !---

      do iCell = cellSolveStart, cellSolveEnd ! threaded over cells

         if ( (bdyMaskCell(iCell) > 1) .and. (bdyMaskCell(iCell) <= nRelaxZone) ) then ! relaxation zone

            laplacian_filter_coef = dt_rk*(real(bdyMaskCell(iCell)) - 1.)/real(nRelaxZone)/(10.*dt*meshScalingRegionalCell(iCell))
            rayleigh_damping_coef = laplacian_filter_coef/5.0
            scalars_tmp(1:num_scalars,1:nVertLevels,iCell) = scalars_new(1:num_scalars,1:nVertLevels,iCell)

            !  first, we compute the 2nd-order laplacian filter
            !
            do i=1,nEdgesOnCell(iCell)
               iEdge = edgesOnCell(i,iCell)
               !  edge_sign = r_areaCell*edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * invDcEdge(iEdge) * laplacian_filter_coef
               ! this is a dimensionless laplacian, so we leave out the r_areaCell
               edge_sign = edgesOnCell_sign(i,iCell) * dvEdge(iEdge) * invDcEdge(iEdge) * laplacian_filter_coef
               cell1 = cellsOnEdge(1,iEdge)
               cell2 = cellsOnEdge(2,iEdge)
!DIR$ IVDEP
               do k=1,nVertLevels
                  do iScalar = 1, num_scalars
                     filter_flux = edge_sign*(   (scalars_new(iScalar,k,cell2)-scalars_driving(iScalar,k,cell2)) &
                                               - (scalars_new(iScalar,k,cell1)-scalars_driving(iScalar,k,cell1)) )
                     scalars_tmp(iScalar,k,iCell) = scalars_tmp(iScalar,k,iCell) + filter_flux
                  end do
               end do
            end do

            !  second, we compute the Rayleigh damping component
            !
!DIR$ IVDEP
            do k=1,nVertLevels
               do iScalar = 1, num_scalars
                  scalars_tmp(iScalar,k,iCell) =scalars_tmp(iScalar,k,iCell) - rayleigh_damping_coef * (scalars_new(iScalar,k,iCell)-scalars_driving(iScalar,k,iCell))
               end do
            end do

         else  if ( bdyMaskCell(iCell) > nRelaxZone) then ! specified zone
            
            !  update the specified-zone values
            !
!DIR$ IVDEP
            do k=1,nVertLevels
               do iScalar = 1, num_scalars
                  scalars_tmp(iScalar,k,iCell) = scalars_driving(iScalar,k,iCell)
               end do
            end do

         end if

      end do  ! updates now in temp storage
            
!$OMP BARRIER

      do iCell = cellSolveStart, cellSolveEnd ! threaded over cells
         if (bdyMaskCell(iCell) > 1) then ! update values
!DIR$ IVDEP
            do k=1,nVertLevels
               do iScalar = 1, num_scalars
                  scalars_new(iScalar,k,iCell) = scalars_tmp(iScalar,k,iCell)
               end do
            end do
         end if
      end do

   end subroutine atm_bdy_adjust_scalars_work

!-------------------------------------------------------------------------

   subroutine atm_bdy_set_scalars( state, mesh, scalars_driving, nVertLevels, &
                                   cellStart, cellEnd, &
                                   cellSolveStart, cellSolveEnd )

      implicit none

      !  this routine resets the dry dynamics variables at the end of an rk3 substep for the case
      !  where the dry dynamics is split from the scalar transport (i.e. where the dry dynamics is
      !  using a different, usually smaller, timestep.
      !
      !  WCS 24 February 2017

      type (iamas_pool_type), intent(inout) :: state
      type (iamas_pool_type), intent(in) :: mesh
      integer, intent(in) :: nVertLevels
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd

      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalars_driving

      real (kind=RKIND), dimension(:,:,:), pointer :: scalars_new
      integer, pointer :: nCells, num_scalars
      integer, dimension(:), pointer :: bdyMaskCell

      call iamas_pool_get_array(mesh, 'bdyMaskCell', bdyMaskCell)

      call iamas_pool_get_dimension(mesh, 'nCells', nCells)

      call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)

      call iamas_pool_get_array(state, 'scalars', scalars_new, 2)

      call atm_bdy_set_scalars_work( scalars_driving, scalars_new, &
                                        nVertLevels, nCells, num_scalars, &
                                        bdyMaskCell, &
                                        cellStart, cellEnd, &
                                        cellSolveStart, cellSolveEnd )

   end subroutine atm_bdy_set_scalars

!-------------------------------------------------------------------------

   subroutine atm_bdy_set_scalars_work( scalars_driving, scalars_new, &
                                           nVertLevels, nCells, num_scalars, &
                                           bdyMaskCell, &
                                           cellStart, cellEnd, &
                                           cellSolveStart, cellSolveEnd )

      implicit none

      real (kind=RKIND), dimension(:,:,:), intent(in) :: scalars_driving
      real (kind=RKIND), dimension(:,:,:), intent(inout) :: scalars_new
      integer, intent(in) :: nVertLevels, nCells, num_scalars
      integer, intent(in) :: cellStart, cellEnd
      integer, intent(in) :: cellSolveStart, cellSolveEnd
      integer, dimension(:), intent(in) :: bdyMaskCell

      ! local variables

      real (kind=RKIND) :: laplacian_filter_coef, rayleigh_damping_coef, filter_flux
      integer :: iCell, iScalar, i, k, cell1, cell2

      !---

      do iCell = cellSolveStart, cellSolveEnd ! threaded over cells

         if ( bdyMaskCell(iCell) > nRelaxZone) then ! specified zone
            
            !  update the specified-zone values
            !
!DIR$ IVDEP
            do k=1,nVertLevels
               do iScalar = 1, num_scalars
                  scalars_new(iScalar,k,iCell) = scalars_driving(iScalar,k,iCell)
               end do
            end do

         end if

      end do  ! updates now in temp storage
            
   end subroutine atm_bdy_set_scalars_work

!-------------------------------------------------------------------------

   subroutine summarize_timestep(domain)

       use ieee_arithmetic, only : ieee_is_nan

       implicit none

       type (domain_type), intent(inout) :: domain

       real (kind=RKIND), parameter :: pi_const = 2.0_RKIND*asin(1.0_RKIND)

       logical, pointer :: config_print_global_minmax_vel
       logical, pointer :: config_print_detailed_minmax_vel
       logical, pointer :: config_print_global_minmax_sca
       logical, pointer :: config_print_global_minmax_chem
       character (len=StrKIND), pointer :: config_chem_opt

       type (block_type), pointer :: block

       integer :: iCell, k, iEdge, iScalar, iChem
       integer, pointer :: num_scalars, num_chem, nCellsSolve, nEdgesSolve, nVertLevels

       type (iamas_pool_type), pointer :: state
       type (iamas_pool_type), pointer :: diag
       type (iamas_pool_type), pointer :: mesh

       real (kind=RKIND) :: scalar_min, scalar_max, scalar_sum
       real (kind=RKIND) :: global_scalar_min, global_scalar_max, global_scalar_sum
       real (kind=RKIND) :: chem_min, chem_max, chem_sum
       real (kind=RKIND) :: global_chem_min, global_chem_max, global_chem_sum

       real (kind=RKIND), dimension(:), pointer :: latCell
       real (kind=RKIND), dimension(:), pointer :: lonCell
       real (kind=RKIND), dimension(:), pointer :: latEdge
       real (kind=RKIND), dimension(:), pointer :: lonEdge
       integer, dimension(:), pointer :: indexToCellID
       integer :: indexMax, indexMax_global
       integer :: kMax, kMax_global
       real (kind=RKIND) :: latMax, latMax_global
       real (kind=RKIND) :: lonMax, lonMax_global
       real (kind=RKIND), dimension(5) :: localVals, globalVals

       real (kind=RKIND) :: spd
       real (kind=RKIND), dimension(:,:), pointer :: w
       real (kind=RKIND), dimension(:,:), pointer :: u, v, uReconstructZonal, uReconstructMeridional, uReconstructX, uReconstructY, uReconstructZ
       real (kind=RKIND), dimension(:,:,:), pointer :: scalars
#ifdef DO_CHEMISTRY
       real (kind=RKIND), dimension(:,:,:), pointer :: chem
#endif

       call iamas_pool_get_config(domain % blocklist % configs, 'config_print_global_minmax_vel', config_print_global_minmax_vel)
       call iamas_pool_get_config(domain % blocklist % configs, 'config_print_detailed_minmax_vel', config_print_detailed_minmax_vel)
       call iamas_pool_get_config(domain % blocklist % configs, 'config_print_global_minmax_sca', config_print_global_minmax_sca)
       call iamas_pool_get_config(domain % blocklist % configs, 'config_print_global_minmax_chem', config_print_global_minmax_chem)
       call iamas_pool_get_config(domain % blocklist % configs, 'config_chem_opt', config_chem_opt)

      if (config_print_detailed_minmax_vel) then
         call iamas_log_write('')

         block => domain % blocklist
         do while (associated(block))
            call iamas_pool_get_subpool(block % structs, 'state', state)
            call iamas_pool_get_subpool(block % structs, 'diag', diag)
            call iamas_pool_get_subpool(block % structs, 'mesh', mesh)

            call iamas_pool_get_array(state, 'w', w, 2)
            call iamas_pool_get_array(state, 'u', u, 2)
            call iamas_pool_get_array(diag, 'v', v)
            call iamas_pool_get_array(mesh, 'indexToCellID', indexToCellID)
            call iamas_pool_get_array(mesh, 'latCell', latCell)
            call iamas_pool_get_array(mesh, 'lonCell', lonCell)
            call iamas_pool_get_array(mesh, 'latEdge', latEdge)
            call iamas_pool_get_array(mesh, 'lonEdge', lonEdge)
            call iamas_pool_get_dimension(state, 'nCellsSolve', nCellsSolve)
            call iamas_pool_get_dimension(state, 'nEdgesSolve', nEdgesSolve)
            call iamas_pool_get_dimension(state, 'nVertLevels', nVertLevels)

            scalar_min = 1.0e20
            indexMax = -1
            kMax = -1
            latMax = 0.0
            lonMax = 0.0
            do iCell = 1, nCellsSolve
            do k = 1, nVertLevels
               if (w(k,iCell) < scalar_min) then
                  scalar_min = w(k,iCell)
                  indexMax = iCell
                  kMax = k
                  latMax = latCell(iCell)
                  lonMax = lonCell(iCell)
               end if
            end do
            end do
            localVals(1) = scalar_min
            localVals(2) = real(indexMax,kind=RKIND)
            localVals(3) = real(kMax,kind=RKIND)
            localVals(4) = latMax
            localVals(5) = lonMax
            call iamas_dmpar_minattributes_real(domain % dminfo, scalar_min, localVals, globalVals)
            global_scalar_min = globalVals(1)
            indexMax_global = int(globalVals(2))
            kMax_global = int(globalVals(3))
            latMax_global = globalVals(4)
            lonMax_global = globalVals(5)
            latMax_global = latMax_global * 180.0_RKIND / pi_const
            lonMax_global = lonMax_global * 180.0_RKIND / pi_const
            if (lonMax_global > 180.0) then
               lonMax_global = lonMax_global - 360.0
            end if
            ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
            call iamas_log_write(' global min w: $r k=$i, $r lat, $r lon', intArgs=(/kMax_global/), &
                                realArgs=(/global_scalar_min, latMax_global, lonMax_global/))

            scalar_max = -1.0e20
            indexMax = -1
            kMax = -1
            latMax = 0.0
            lonMax = 0.0
            do iCell = 1, nCellsSolve
            do k = 1, nVertLevels
               if (w(k,iCell) > scalar_max) then
                  scalar_max = w(k,iCell)
                  indexMax = iCell
                  kMax = k
                  latMax = latCell(iCell)
                  lonMax = lonCell(iCell)
               end if
            end do
            end do
            localVals(1) = scalar_max
            localVals(2) = real(indexMax,kind=RKIND)
            localVals(3) = real(kMax,kind=RKIND)
            localVals(4) = latMax
            localVals(5) = lonMax
            call iamas_dmpar_maxattributes_real(domain % dminfo, scalar_max, localVals, globalVals)
            global_scalar_max = globalVals(1)
            indexMax_global = int(globalVals(2))
            kMax_global = int(globalVals(3))
            latMax_global = globalVals(4)
            lonMax_global = globalVals(5)
            latMax_global = latMax_global * 180.0_RKIND / pi_const
            lonMax_global = lonMax_global * 180.0_RKIND / pi_const
            if (lonMax_global > 180.0) then
               lonMax_global = lonMax_global - 360.0
            end if
            ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
            call iamas_log_write(' global max w: $r k=$i, $r lat, $r lon', intArgs=(/kMax_global/), &
                                realArgs=(/global_scalar_max, latMax_global, lonMax_global/))

            scalar_min = 1.0e20
            indexMax = -1
            kMax = -1
            latMax = 0.0
            lonMax = 0.0
            do iEdge = 1, nEdgesSolve
            do k = 1, nVertLevels
               if (u(k,iEdge) < scalar_min) then
                  scalar_min = u(k,iEdge)
                  indexMax = iEdge
                  kMax = k
                  latMax = latEdge(iEdge)
                  lonMax = lonEdge(iEdge)
               end if
            end do
            end do
            localVals(1) = scalar_min
            localVals(2) = real(indexMax,kind=RKIND)
            localVals(3) = real(kMax,kind=RKIND)
            localVals(4) = latMax
            localVals(5) = lonMax
            call iamas_dmpar_minattributes_real(domain % dminfo, scalar_min, localVals, globalVals)
            global_scalar_min = globalVals(1)
            indexMax_global = int(globalVals(2))
            kMax_global = int(globalVals(3))
            latMax_global = globalVals(4)
            lonMax_global = globalVals(5)
            latMax_global = latMax_global * 180.0_RKIND / pi_const
            lonMax_global = lonMax_global * 180.0_RKIND / pi_const
            if (lonMax_global > 180.0) then
               lonMax_global = lonMax_global - 360.0
            end if
            ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
            call iamas_log_write(' global min u: $r k=$i, $r lat, $r lon', intArgs=(/kMax_global/), &
                                realArgs=(/global_scalar_min, latMax_global, lonMax_global/))

            scalar_max = -1.0e20
            indexMax = -1
            kMax = -1
            latMax = 0.0
            lonMax = 0.0
            do iEdge = 1, nEdgesSolve
            do k = 1, nVertLevels
               if (u(k,iEdge) > scalar_max) then
                  scalar_max = u(k,iEdge)
                  indexMax = iEdge
                  kMax = k
                  latMax = latEdge(iEdge)
                  lonMax = lonEdge(iEdge)
               end if
            end do
            end do
            localVals(1) = scalar_max
            localVals(2) = real(indexMax,kind=RKIND)
            localVals(3) = real(kMax,kind=RKIND)
            localVals(4) = latMax
            localVals(5) = lonMax
            call iamas_dmpar_maxattributes_real(domain % dminfo, scalar_max, localVals, globalVals)
            global_scalar_max = globalVals(1)
            indexMax_global = int(globalVals(2))
            kMax_global = int(globalVals(3))
            latMax_global = globalVals(4)
            lonMax_global = globalVals(5)
            latMax_global = latMax_global * 180.0_RKIND / pi_const
            lonMax_global = lonMax_global * 180.0_RKIND / pi_const
            if (lonMax_global > 180.0) then
               lonMax_global = lonMax_global - 360.0
            end if
            ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
            call iamas_log_write(' global max u: $r k=$i, $r lat, $r lon', intArgs=(/kMax_global/), &
                                realArgs=(/global_scalar_max, latMax_global, lonMax_global/))

            scalar_max = -1.0e20
            indexMax = -1
            kMax = -1
            latMax = 0.0
            lonMax = 0.0
            do iEdge = 1, nEdgesSolve
            do k = 1, nVertLevels
               spd = sqrt(u(k,iEdge)*u(k,iEdge) + v(k,iEdge)*v(k,iEdge))
               if (spd > scalar_max) then
                  scalar_max = spd
                  indexMax = iEdge
                  kMax = k
                  latMax = latEdge(iEdge)
                  lonMax = lonEdge(iEdge)
               end if
            end do
            end do
            localVals(1) = scalar_max
            localVals(2) = real(indexMax,kind=RKIND)
            localVals(3) = real(kMax,kind=RKIND)
            localVals(4) = latMax
            localVals(5) = lonMax
            call iamas_dmpar_maxattributes_real(domain % dminfo, scalar_max, localVals, globalVals)
            global_scalar_max = globalVals(1)
            indexMax_global = int(globalVals(2))
            kMax_global = int(globalVals(3))
            latMax_global = globalVals(4)
            lonMax_global = globalVals(5)
            latMax_global = latMax_global * 180.0_RKIND / pi_const
            lonMax_global = lonMax_global * 180.0_RKIND / pi_const
            if (lonMax_global > 180.0) then
               lonMax_global = lonMax_global - 360.0
            end if
            ! format statement should be '(a,f9.4,a,i4,a,f7.3,a,f8.3,a)'
            call iamas_log_write(' global max wsp: $r k=$i, $r lat, $r lon', intArgs=(/kMax_global/), &
                                realArgs=(/global_scalar_max, latMax_global, lonMax_global/))

            !
            ! Check for NaNs
            !
            do iCell = 1, nCellsSolve
            do k = 1, nVertLevels
               if (ieee_is_nan(w(k,iCell))) then
                  call iamas_log_write('NaN detected in ''w'' field.', messageType=iAMAS_LOG_CRIT)
               end if
            end do
            end do

            do iEdge = 1, nEdgesSolve
            do k = 1, nVertLevels
               if (ieee_is_nan(u(k,iEdge))) then
                  call iamas_log_write('NaN detected in ''u'' field.', messageType=iAMAS_LOG_CRIT)
               end if
            end do
            end do

            block => block % next
         end do

      else if (config_print_global_minmax_vel) then
         call iamas_log_write('')

         block => domain % blocklist
         do while (associated(block))
            call iamas_pool_get_subpool(block % structs, 'state', state)

            call iamas_pool_get_array(state, 'w', w, 2)
            call iamas_pool_get_array(state, 'u', u, 2)
            call iamas_pool_get_dimension(state, 'nCellsSolve', nCellsSolve)
            call iamas_pool_get_dimension(state, 'nEdgesSolve', nEdgesSolve)
            call iamas_pool_get_dimension(state, 'nVertLevels', nVertLevels)

            scalar_min = 0.0
            scalar_max = 0.0
            do iCell = 1, nCellsSolve
            do k = 1, nVertLevels
               scalar_min = min(scalar_min, w(k,iCell))
               scalar_max = max(scalar_max, w(k,iCell))
            end do
            end do
            call iamas_dmpar_min_real(domain % dminfo, scalar_min, global_scalar_min)
            call iamas_dmpar_max_real(domain % dminfo, scalar_max, global_scalar_max)
            call iamas_log_write('global min, max w $r $r', realArgs=(/global_scalar_min, global_scalar_max/))

            scalar_min = 0.0
            scalar_max = 0.0
            do iEdge = 1, nEdgesSolve
            do k = 1, nVertLevels
               scalar_min = min(scalar_min, u(k,iEdge))
               scalar_max = max(scalar_max, u(k,iEdge))
            end do
            end do
            call iamas_dmpar_min_real(domain % dminfo, scalar_min, global_scalar_min)
            call iamas_dmpar_max_real(domain % dminfo, scalar_max, global_scalar_max)
            call iamas_log_write('global min, max u $r $r', realArgs=(/global_scalar_min, global_scalar_max/))

            block => block % next
         end do
      end if

      if (config_print_global_minmax_sca) then
         if (.not. (config_print_global_minmax_vel .or. config_print_detailed_minmax_vel)) then
            call iamas_log_write('')
         end if

         block => domain % blocklist
         do while (associated(block))
            call iamas_pool_get_subpool(block % structs, 'state', state)

            call iamas_pool_get_array(state, 'scalars', scalars, 2)
            call iamas_pool_get_dimension(state, 'nCellsSolve', nCellsSolve)
            call iamas_pool_get_dimension(state, 'nVertLevels', nVertLevels)
            call iamas_pool_get_dimension(state, 'num_scalars', num_scalars)

            do iScalar = 1, num_scalars
               scalar_min = 0.0
               scalar_max = 0.0
               do iCell = 1, nCellsSolve
               do k = 1, nVertLevels
                  scalar_min = min(scalar_min, scalars(iScalar,k,iCell))
                  scalar_max = max(scalar_max, scalars(iScalar,k,iCell))
               end do
               end do
               scalar_sum = sum(scalars(iScalar,:,:))
               call iamas_dmpar_min_real(domain % dminfo, scalar_min, global_scalar_min)
               call iamas_dmpar_max_real(domain % dminfo, scalar_max, global_scalar_max)
               call iamas_dmpar_sum_real(domain % dminfo, scalar_sum, global_scalar_sum)
               call iamas_log_write(' global min, max, sum scalar $i $r $r $r', intArgs=(/iScalar/), realArgs=(/global_scalar_min, global_scalar_max, global_scalar_sum/))
            end do

            block => block % next
         end do
      end if
      !check chem tracers by JunGu
#ifdef DO_CHEMISTRY
      if (config_print_global_minmax_chem .and. (trim(config_chem_opt) .ne. "no_chemistry")) then
         if (config_print_global_minmax_sca) then
            call iamas_log_write('')
         end if

         block => domain % blocklist
         do while (associated(block))
            call iamas_pool_get_subpool(block % structs, 'state', state)

            call iamas_pool_get_array(state, 'chem', chem, 2)
            call iamas_pool_get_dimension(state, 'nCellsSolve', nCellsSolve)
            call iamas_pool_get_dimension(state, 'nVertLevels', nVertLevels)
            call iamas_pool_get_dimension(state, 'num_chem', num_chem)

            do iChem = 1, num_chem
               chem_min = 0.0
               chem_max = 0.0
               do iCell = 1, nCellsSolve
               do k = 1, nVertLevels
                  chem_min = min(chem_min, chem(iChem,k,iCell))
                  chem_max = max(chem_max, chem(iChem,k,iCell))
               end do
               end do
               chem_sum = sum(chem(iChem,:,:))
               call iamas_dmpar_min_real(domain % dminfo, chem_min, global_chem_min)
               call iamas_dmpar_max_real(domain % dminfo, chem_max, global_chem_max)
               call iamas_dmpar_sum_real(domain % dminfo, chem_sum, global_chem_sum)
               call iamas_log_write(' global min, max, sum chem $i $r $r $r', intArgs=(/iChem/), realArgs=(/global_chem_min, global_chem_max, global_chem_sum/))
            end do

            block => block % next
         end do
      end if
#endif

   end subroutine summarize_timestep

end module atm_time_integration
