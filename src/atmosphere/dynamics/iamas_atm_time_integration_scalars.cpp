/*
    This computer software was prepared by University of Science and Technology of
    China (USTC)
    NEITHER THE GOVERNMENT NOR THE CONTRACTOR MAKES ANY WARRANTY,
    EXPRESS OR IMPLIED, OR ASSUMES ANY LIABILITY FOR THE USE OF THIS SOFTWARE.

    Xinqu develop advance_scalars subroutine in kokkos

    * Author: Xin Qu
    Last update: Nov 2025

    Contact:
    Chun Zhao, PhD
    Professor
    University of Science and Technology of China
    Hefei, Anhui, 230026
    Email: ChunZhao@ustc.edu.cn

    Please report any bugs or problems to Chun Zhao

    Additional information:
    aemol.ustc.edu.cn: resources
**/
#include <Kokkos_Core.hpp>
#include <flcl-cxx.hpp>
#include <iostream>
typedef double real;

KOKKOS_INLINE_FUNCTION real flux4(const real q_im2,const real q_im1, const real q_i, const real q_ip1, const real ua){
	return ua * (7. * (q_i + q_im1) - (q_ip1 + q_im2) ) / 12.0;
}

KOKKOS_INLINE_FUNCTION real flux3(const real q_im2,const real q_im1, const real q_i, const real q_ip1, const real ua, const real coef3){
	return flux4(q_im2, q_im1, q_i, q_ip1, ua) + coef3 * Kokkos::abs(ua) * ((q_ip1 - q_im2) - 3. * (q_i - q_im1)) / 12.0;
}



#include <mpi.h>
#include <map>
#include <cstdio>
#include <cstdlib>
#if defined(IAMAS_REQUIRE_KOKKOS_OPENMP) && \
    (!defined(KOKKOS_ENABLE_OPENMP) || !defined(KOKKOS_ENABLE_DEFAULT_DEVICE_TYPE_OPENMP))
#error "iAMAS_KOKKOS_OPENMP requires Kokkos OpenMP as its default execution space"
#endif
namespace {
struct Profile {long long calls=0;int species=0,levels=0;double phases[3]={},core=0;};
std::map<int,Profile> scalar_profiles;
int scalar_package=0,scalar_rank=-1;
Profile &profile(){return scalar_profiles[scalar_package];}
void profile_add(int stage,double seconds){profile().phases[stage]+=seconds;}
void write_profiles(){
 if(scalar_rank<0)return;char name[256];std::snprintf(name,sizeof(name),"scalar-profile/rank-%06d.json",scalar_rank);
 FILE *f=std::fopen(name,"w");if(!f){std::perror(name);return;}
 std::fprintf(f,"{\"rank\":%d,\"implementation\":\"mpe-fused-local\",\"packages\":[",scalar_rank);
 bool first=true;
 for(auto const &p:scalar_profiles){auto const &x=p.second;
  std::fprintf(f,"%s{\"package\":\"%s\",\"species\":%d,\"levels\":%d,\"calls\":%lld,\"core_s\":%.17g,\"zero_s\":%.17g,\"edges_s\":%.17g,\"cells_s\":%.17g,\"checked_values\":0,\"different_bits\":0,\"different_values\":0,\"nonfinite\":0,\"max_abs\":0}",first?"":",",p.first?"chem":"scalars",x.species,x.levels,x.calls,x.core,x.phases[0],x.phases[1],x.phases[2]);first=false;
 }
 std::fprintf(f,"]}\n");std::fclose(f);
}
}
extern "C" void iamas_scalar_set_context(int package_id){scalar_package=package_id;}
extern "C" void advance_scalars_kokkos(int &maxEdges,int &num_scalars_dummy, int &nCells, int &nVertLevels_dummy, real &dt,
						  int &cellStart, int &cellEnd, int &vertexStart, int &vertexEnd, int &edgeStart, int &edgeEnd,
						  int &cellSolveStart, int &cellSolveEnd, int &vertexSolveStart, int &vertexSolveEnd, int &edgeSolveStart, int &edgeSolveEnd,
						  real &coef_3rd_order, flcl_ndarray_t* scalar_old_p, flcl_ndarray_t* scalar_new_p, flcl_ndarray_t* rho_zz_old_p, flcl_ndarray_t* rho_zz_new_p, flcl_ndarray_t* kdiff_p,
						  flcl_ndarray_t* uhAvg_p, flcl_ndarray_t* wwAvg_p, flcl_ndarray_t* deriv_two_p, flcl_ndarray_t* dvEdge_p, 
						  flcl_ndarray_t* cellsOnEdge_p, flcl_ndarray_t* edgesOnCell_p, flcl_ndarray_t* nEdgesOnCell_p, flcl_ndarray_t* edgesOnCell_sign_p, flcl_ndarray_t* invAreaCell_p,
						  flcl_ndarray_t* scalar_tend_save_p, flcl_ndarray_t* fnm_p, flcl_ndarray_t* fnp_p, flcl_ndarray_t* rdnw_p, flcl_ndarray_t* meshScalingDel2_p, flcl_ndarray_t* meshScalingDel4_p,
						  flcl_ndarray_t* bdyMaskCell_p, flcl_ndarray_t* bdyMaskEdge_p,
						  flcl_ndarray_t* nAdvCellsForEdge_p, flcl_ndarray_t* advCellsForEdge_p, flcl_ndarray_t* adv_coefs_p, flcl_ndarray_t* adv_coefs_3rd_p, flcl_ndarray_t* rho_edge_p, flcl_ndarray_t* qv_init_p,flcl_ndarray_t* zgrid_p,
						  int &nCellsSolve, int &nEdges, flcl_ndarray_t* horiz_flux_arr_p, int &rk_step, int &config_time_integration_order,
						  bool &advance_density, bool &config_apply_lbcs,flcl_ndarray_t* wdtn_scalar_p, flcl_ndarray_t* scalar_tend_column_p, flcl_ndarray_t* scalar_tend_p, flcl_ndarray_t* rho_zz_int_p) {
    if(scalar_rank<0){MPI_Comm_rank(MPI_COMM_WORLD,&scalar_rank);std::atexit(write_profiles);}
    const double core_start=MPI_Wtime();


    auto dvEdge = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t *>(*dvEdge_p);
    auto qv_init = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t *>(*qv_init_p);
    auto fnm = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t *>(*fnm_p);
    auto fnp = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t *>(*fnp_p);
    auto rdnw = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t *>(*rdnw_p);
    auto meshScalingDel2 = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t *>(*meshScalingDel2_p);
    auto meshScalingDel4 = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t *>(*meshScalingDel4_p);
    auto invAreaCell = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t *>(*invAreaCell_p);
    auto rho_zz_old = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*rho_zz_old_p);
    auto rho_zz_new = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*rho_zz_new_p);
    auto uhAvg = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*uhAvg_p);
    auto wwAvg = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*wwAvg_p);
    auto kdiff = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*kdiff_p);
    auto rho_edge = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*rho_edge_p);
    auto zgrid = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*zgrid_p);
    auto adv_coefs = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*adv_coefs_p);
    auto adv_coefs_3rd = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*adv_coefs_3rd_p);
    auto edgesOnCell_sign = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*edgesOnCell_sign_p);
    auto rho_zz_int = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t **>(*rho_zz_int_p);
    auto scalar_old = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t ***>(*scalar_old_p);
    auto scalar_new = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t ***>(*scalar_new_p);
    auto scalar_tend_save = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t ***>(*scalar_tend_save_p);
    auto deriv_two = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t ***>(*deriv_two_p);
    auto horiz_flux_arr = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t ***>(*horiz_flux_arr_p);
    auto scalar_tend = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t ***>(*scalar_tend_p);
    auto cellsOnEdge = flcl::view_from_ndarray<flcl::flcl_view_i32_c_t **>(*cellsOnEdge_p);
    auto edgesOnCell = flcl::view_from_ndarray<flcl::flcl_view_i32_c_t **>(*edgesOnCell_p);
    auto advCellsForEdge = flcl::view_from_ndarray<flcl::flcl_view_i32_c_t **>(*advCellsForEdge_p);
    auto nAdvCellsForEdge = flcl::view_from_ndarray<flcl::flcl_view_i32_c_t *>(*nAdvCellsForEdge_p);
    auto nEdgesOnCell = flcl::view_from_ndarray<flcl::flcl_view_i32_c_t *>(*nEdgesOnCell_p);
    auto bdyMaskCell = flcl::view_from_ndarray<flcl::flcl_view_i32_c_t *>(*bdyMaskCell_p);
    auto bdyMaskEdge = flcl::view_from_ndarray<flcl::flcl_view_i32_c_t *>(*bdyMaskEdge_p);
	auto wdtn_scalar = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t ***>(*wdtn_scalar_p);
	auto scalar_tend_column = flcl::view_from_ndarray<flcl::flcl_view_r64_c_t ***>(*scalar_tend_column_p);
    bool local_advance_density;
    real weight_time_old, weight_time_new;
    local_advance_density = advance_density;
    const int nRelaxZone = 5;
	/*
      ! Runge Kutta integration, so we compute fluxes from scalar_new values, update starts from scalar_old
      !
      !  horizontal flux divergence, accumulate in scalar_tend


      !  horiz_flux_arr stores the value of the scalar at the edge.
      !  a better name perhaps would be scalarEdge

      !  weights for the time interpolation of the input density
      !
	**/
    if(!advance_density) {
        weight_time_new = 1.;
    }else{
        if((rk_step == 1) && config_time_integration_order == 3) weight_time_new = 1./3;
        if((rk_step == 1) && config_time_integration_order == 2) weight_time_new = 1./2;
        if(rk_step == 2) weight_time_new = 1./2;
        if(rk_step == 3) weight_time_new = 1.;
    }
    weight_time_old = 1. - weight_time_new;
    double stage_start=MPI_Wtime();
        const int EB=64;
        Kokkos::parallel_for("Edges_local_mpe",Kokkos::RangePolicy<>(edgeStart-1,edgeEnd),KOKKOS_LAMBDA(int e){
            if((!config_apply_lbcs)||(bdyMaskEdge(e)<nRelaxZone-1)){
                for(int kb=0;kb<nVertLevels_dummy;kb+=4){const int nk=(nVertLevels_dummy-kb<4)?nVertLevels_dummy-kb:4;
                    for(int sb=0;sb<num_scalars_dummy;sb+=EB){const int ns=(num_scalars_dummy-sb<EB)?num_scalars_dummy-sb:EB;
                        real acc[4][64] = {};
                        for(int j=0;j<nAdvCellsForEdge(e);++j){const int c=advCellsForEdge(j,e)-1;
                            for(int kk=0;kk<nk;++kk){const int k=kb+kk;
                                const real w=adv_coefs(j,e)+copysign(1.0,uhAvg(k,e))*adv_coefs_3rd(j,e);
                                for(int ss=0;ss<ns;++ss)acc[kk][ss]+=w*scalar_new(sb+ss,k,c);
                            }
                        }
                        for(int kk=0;kk<nk;++kk)for(int ss=0;ss<ns;++ss)horiz_flux_arr(sb+ss,kb+kk,e)=acc[kk][ss];
                    }
                }
            }else if(config_apply_lbcs && bdyMaskEdge(e)>=nRelaxZone-1 && bdyMaskEdge(e)<=nRelaxZone){
                const int c1=cellsOnEdge(0,e)-1,c2=cellsOnEdge(1,e)-1;
                for(int k=0;k<nVertLevels_dummy;++k){real u=copysign(.5,uhAvg(k,e));real up=dvEdge(e)*abs(u+.5),un=dvEdge(e)*abs(u-.5);
                    for(int s=0;s<num_scalars_dummy;++s)horiz_flux_arr(s,k,e)=up*scalar_new(s,k,c1)+un*scalar_new(s,k,c2);}
            }else{
                for(int k=0;k<nVertLevels_dummy;++k)for(int s=0;s<num_scalars_dummy;++s)horiz_flux_arr(s,k,e)=0.0;
            }
        });
    Kokkos::fence();profile_add(1,MPI_Wtime()-stage_start);stage_start=MPI_Wtime();
    const int B = 16;
    using cell_policy_type = Kokkos::TeamPolicy<>;
    using cell_member_type = cell_policy_type::member_type;
    using scratch_view_type = Kokkos::View<real*, typename cell_member_type::scratch_memory_space,
                                           Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    cell_policy_type cell_policy(cellSolveEnd - cellSolveStart + 1, 1);
    cell_policy.set_scratch_size(0, Kokkos::PerTeam((nVertLevels_dummy + 1) * B * sizeof(real)));
    Kokkos::parallel_for("Cells_fused_mpe", cell_policy, KOKKOS_LAMBDA(const cell_member_type& team) {
        const int c = cellSolveStart - 1 + team.league_rank();
        scratch_view_type local_w(team.team_scratch(0), (nVertLevels_dummy + 1) * B);
        if (bdyMaskCell(c) > nRelaxZone) return;

        for (int sb=0;sb<num_scalars_dummy;sb+=B) {
            const int count = (num_scalars_dummy-sb < B) ? num_scalars_dummy-sb : B;

                for (int ss=0;ss<count;++ss) {
                    local_w[ss]=0.0; local_w[nVertLevels_dummy*B+ss]=0.0;
                }
                int k=1;
                for (int ss=0;ss<count;++ss) {
                    const int s=sb+ss;
                    local_w[k*B+ss]=wwAvg(k,c)*(fnm(k)*scalar_new(s,k,c)+fnp(k)*scalar_new(s,k-1,c));
                }
                for (k=2;k<nVertLevels_dummy-1;++k)
                    for (int ss=0;ss<count;++ss) {
                        const int s=sb+ss;
                        local_w[k*B+ss]=flux3(scalar_new(s,k-2,c),scalar_new(s,k-1,c),scalar_new(s,k,c),scalar_new(s,k+1,c),wwAvg(k,c),coef_3rd_order);
                    }
                k=nVertLevels_dummy-1;
                for (int ss=0;ss<count;++ss) {
                    const int s=sb+ss;
                    local_w[k*B+ss]=wwAvg(k,c)*(fnm(k)*scalar_new(s,k,c)+fnp(k)*scalar_new(s,k-1,c));
                }
            
            for (int k=0;k<nVertLevels_dummy;++k) {
                real acc[B] = {};
                for (int i=0;i<nEdgesOnCell(c);++i) {
                    const int e=edgesOnCell(i,c)-1;
                    const real horizontal_weight=edgesOnCell_sign(i,c)*uhAvg(k,e);
                    for (int ss=0;ss<count;++ss)
                        acc[ss]=acc[ss]-horizontal_weight*horiz_flux_arr(sb+ss,k,e);
                }
                const real rho_zz_new_inv=1.0/(weight_time_old*rho_zz_old(k,c)+weight_time_new*rho_zz_new(k,c));
                for (int ss=0;ss<count;++ss) {
                    const int s=sb+ss;
                    const real tendency=acc[ss]*invAreaCell(c)+scalar_tend_save(s,k,c);
                    const real w0=local_w[k*B+ss];
                    const real w1=local_w[(k+1)*B+ss];
                    scalar_new(s,k,c)=(scalar_old(s,k,c)*rho_zz_old(k,c)+dt*(tendency-rdnw(k)*(w1-w0)))*rho_zz_new_inv;
                }
            }
        }
    });
	Kokkos::fence();
    profile_add(2, MPI_Wtime()-stage_start);

    Profile &p=profile();p.calls++;p.species=num_scalars_dummy;p.levels=nVertLevels_dummy;p.core+=MPI_Wtime()-core_start;
}
