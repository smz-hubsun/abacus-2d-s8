namespace ModuleGint {thread_local double* paired_density=nullptr;}
#include "bond.h"
#include "tensor.h"
#include "response.h"
#include "gint_tau.h"
#include "gint_common.h"
#include "phi_operator.h"
#include "source_base/global_function.h"

#include "compact_grid.h"
namespace ModuleGint
{

void Gint_tau::cal_gint()
{
    ModuleBase::TITLE("Gint", "cal_gint_tau");
    ModuleBase::timer::start("Gint", "cal_gint_tau");
    init_dm_gint_();
    dm_2d_to_gint(*gint_info_, dm_vec_, dm_gint_vec_);
    if(tx::s().active) tx::s().start(gint_info_->get_local_mgrid_num());
    bond::get().contract(*dm_vec_[0],false);
    cal_tau_();
    if(tx::s().active) tx::s().finish(kin_[0]);
    ModuleBase::timer::end("Gint", "cal_gint_tau");
}

void Gint_tau::init_dm_gint_()
{
    dm_gint_vec_.resize(nspin_);
    for (int is = 0; is < nspin_; is++)
    {
        dm_gint_vec_[is] = gint_info_->get_hr<double>();
    }
}

void Gint_tau::cal_tau_()
{

    if(tx::s().active && nspin_==1 && std::getenv("FIXED_AO_CACHE") && !std::getenv("NO_FAST_TAU")){
        const auto& grids=gint_info_->get_biggrids();
        double* target=paired_density;
        auto& cache=tiled::tiles(grids.size());
#pragma omp parallel for schedule(dynamic,4)
        for(int i=0;i<(int)grids.size();i++){
          if(grids[i]->get_atoms().empty())continue;
          auto& b=cache[i];b.prepare(grids[i]);
          tiled::tau(b,dm_gint_vec_[0],kin_[0],target);
        }
        return;
    }
#pragma omp parallel
    {
        PhiOperator phi_op;
        std::vector<double> dphi_x;
        std::vector<double> dphi_y;
        std::vector<double> dphi_z;
        std::vector<double> dphi_x_dm;
        std::vector<double> dphi_y_dm;
        std::vector<double> dphi_z_dm;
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
            dphi_x.resize(phi_len);
            dphi_y.resize(phi_len);
            dphi_z.resize(phi_len);
            dphi_x_dm.resize(phi_len);
            dphi_y_dm.resize(phi_len);
            dphi_z_dm.resize(phi_len);
            phi_op.set_phi_dphi(nullptr, dphi_x.data(), dphi_y.data(), dphi_z.data());
            for (int is = 0; is < nspin_; is++)
            {
                phi_op.phi_mul_dm(dphi_x.data(), dm_gint_vec_[is], true, dphi_x_dm.data());
                phi_op.phi_mul_dm(dphi_y.data(), dm_gint_vec_[is], true, dphi_y_dm.data());
                phi_op.phi_mul_dm(dphi_z.data(), dm_gint_vec_[is], true, dphi_z_dm.data());
                phi_op.phi_dot_phi(dphi_x.data(), dphi_x_dm.data(), kin_[is]);
                phi_op.phi_dot_phi(dphi_y.data(), dphi_y_dm.data(), kin_[is]);
                phi_op.phi_dot_phi(dphi_z.data(), dphi_z_dm.data(), kin_[is]);
                if(tx::s().active){
                    phi_op.phi_dot_phi(dphi_x.data(),dphi_x_dm.data(),tx::s().raw[0].data());
                    phi_op.phi_dot_phi(dphi_y.data(),dphi_y_dm.data(),tx::s().raw[1].data());
                    phi_op.phi_dot_phi(dphi_z.data(),dphi_z_dm.data(),tx::s().raw[2].data());
                    phi_op.phi_dot_phi(dphi_x.data(),dphi_y_dm.data(),tx::s().raw[3].data());
                    phi_op.phi_dot_phi(dphi_y.data(),dphi_x_dm.data(),tx::s().raw[3].data());
                    phi_op.phi_dot_phi(dphi_x.data(),dphi_z_dm.data(),tx::s().raw[4].data());
                    phi_op.phi_dot_phi(dphi_z.data(),dphi_x_dm.data(),tx::s().raw[4].data());
                    phi_op.phi_dot_phi(dphi_y.data(),dphi_z_dm.data(),tx::s().raw[5].data());
                    phi_op.phi_dot_phi(dphi_z.data(),dphi_y_dm.data(),tx::s().raw[5].data());
                }
            }
        }
    }
}

} // namespace ModuleGint