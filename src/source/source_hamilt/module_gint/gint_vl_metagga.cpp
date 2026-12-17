#include "tensor.h"
#include "response.h"
#include "gint_vl_metagga.h"
#include "gint_common.h"
#include "gint_helper.h"
#include "phi_operator.h"

#include "compact_grid.h"
namespace ModuleGint
{

void Gint_vl_metagga::cal_gint()
{
    ModuleBase::TITLE("Gint", "cal_gint_vl");
    ModuleBase::timer::start("Gint", "cal_gint_vl");
    init_hr_gint_();
    cal_hr_gint_();
    compose_hr_gint(hr_gint_);
    hr_gint_to_hR(hr_gint_, *hR_);
    ModuleBase::timer::end("Gint", "cal_gint_vl");
}

//========================
// Private functions
//========================

void Gint_vl_metagga::init_hr_gint_() { hr_gint_ = gint_info_->get_hr<double>(); }

void Gint_vl_metagga::cal_hr_gint_()
{

    if(tx::s().active && tx::s().l!=0. && std::getenv("FIXED_AO_CACHE") && !std::getenv("NO_FAST_V")){
        const auto& grids=gint_info_->get_biggrids();
        auto& cache=tiled::tiles(grids.size());
        std::vector<tiled::Accum> part(omp_get_max_threads());
#pragma omp parallel for schedule(dynamic,4)
        for(int i=0;i<(int)grids.size();i++){
          if(grids[i]->get_atoms().empty())continue;
          auto& b=cache[i];b.prepare(grids[i]);
          tiled::potential(b,hr_gint_,vr_eff_,dr3_,part[omp_get_thread_num()]);
        }
        for(auto& row:part)for(auto& kv:row)kv.first->add_array_ts(kv.second.data());
        return;
    }
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<double> phi;
        std::vector<double> phi_vldr3;
        std::vector<double> dphi_x;
        std::vector<double> dphi_y;
        std::vector<double> dphi_z;
        std::vector<double> dphi_x_vldr3;
        std::vector<double> dphi_y_vldr3;
        std::vector<double> dphi_z_vldr3;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < gint_info_->get_bgrids_num(); i++)
        {
            const std::shared_ptr<BigGrid>& biggrid = gint_info_->get_biggrids()[i];
            if (biggrid->get_atoms().size() == 0)
            {
                continue;
            }
            phi_op.set_bgrid(biggrid);
            const int phi_len = phi_op.get_rows() * phi_op.get_cols();
            phi.resize(phi_len);
            phi_vldr3.resize(phi_len);
            dphi_x.resize(phi_len);
            dphi_y.resize(phi_len);
            dphi_z.resize(phi_len);
            dphi_x_vldr3.resize(phi_len);
            dphi_y_vldr3.resize(phi_len);
            dphi_z_vldr3.resize(phi_len);
            phi_op.set_phi_dphi(phi.data(), dphi_x.data(), dphi_y.data(), dphi_z.data());
            phi_op.phi_mul_vldr3(vr_eff_, dr3_, phi.data(), phi_vldr3.data());
            phi_op.phi_mul_vldr3(tx::s().active?tx::s().A[0].data():vofk_, dr3_, dphi_x.data(), dphi_x_vldr3.data());
            phi_op.phi_mul_vldr3(tx::s().active?tx::s().A[1].data():vofk_, dr3_, dphi_y.data(), dphi_y_vldr3.data());
            phi_op.phi_mul_vldr3(tx::s().active?tx::s().A[2].data():vofk_, dr3_, dphi_z.data(), dphi_z_vldr3.data());
            if(tx::s().active && tx::s().l!=0.){
                std::vector<double> tmp(phi_len);
                phi_op.phi_mul_vldr3(tx::s().A[3].data(),dr3_,dphi_x.data(),tmp.data());
                for(int k=0;k<phi_len;k++) dphi_y_vldr3[k]+=tmp[k];
                phi_op.phi_mul_vldr3(tx::s().A[3].data(),dr3_,dphi_y.data(),tmp.data());
                for(int k=0;k<phi_len;k++) dphi_x_vldr3[k]+=tmp[k];
                phi_op.phi_mul_vldr3(tx::s().A[4].data(),dr3_,dphi_x.data(),tmp.data());
                for(int k=0;k<phi_len;k++) dphi_z_vldr3[k]+=tmp[k];
                phi_op.phi_mul_vldr3(tx::s().A[4].data(),dr3_,dphi_z.data(),tmp.data());
                for(int k=0;k<phi_len;k++) dphi_x_vldr3[k]+=tmp[k];
                phi_op.phi_mul_vldr3(tx::s().A[5].data(),dr3_,dphi_y.data(),tmp.data());
                for(int k=0;k<phi_len;k++) dphi_z_vldr3[k]+=tmp[k];
                phi_op.phi_mul_vldr3(tx::s().A[5].data(),dr3_,dphi_z.data(),tmp.data());
                for(int k=0;k<phi_len;k++) dphi_y_vldr3[k]+=tmp[k];
            }
            phi_op.phi_mul_phi(phi.data(), phi_vldr3.data(), hr_gint_, PhiOperator::TriPart::Upper);
            phi_op.phi_mul_phi(dphi_x.data(), dphi_x_vldr3.data(), hr_gint_, PhiOperator::TriPart::Upper);
            phi_op.phi_mul_phi(dphi_y.data(), dphi_y_vldr3.data(), hr_gint_, PhiOperator::TriPart::Upper);
            phi_op.phi_mul_phi(dphi_z.data(), dphi_z_vldr3.data(), hr_gint_, PhiOperator::TriPart::Upper);
        }
    }
}

} // namespace ModuleGint