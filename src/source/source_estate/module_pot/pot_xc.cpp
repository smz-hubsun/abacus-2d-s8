#include "gllb_state.h"
#include "pot_xc.h"

#include "source_base/timer.h"
#include "source_base/constants.h"
#include "source_hamilt/module_xc/xc_functional.h"

#ifdef __LIBXC
#include "source_hamilt/module_xc/libxc_abacus.h"
#endif

namespace elecstate
{

void PotXC::cal_v_eff(const Charge*const chg, const UnitCell*const ucell, ModuleBase::matrix& v_eff)
{
    ModuleBase::TITLE("PotXC", "cal_veff");
    ModuleBase::timer::start("PotXC", "cal_veff");
    const int nrxx_current = chg->nrxx;
    const int nspin = chg->nspin;
    
    //----------------------------------------------------------
    //  calculate the exchange-correlation potential
    //----------------------------------------------------------

    if(gsc::active()&&!gsc::get_response().empty()){
        if(nspin!=1||gsc::get_response().size()!=nrxx_current)throw std::runtime_error("GLLB grid mismatch");
        namespace lx=XC_Functional_Libxc;
        const auto rho=lx::convert_rho(1,nrxx_current,chg);
        const auto sigma=lx::convert_sigma(lx::cal_gdr(1,nrxx_current,rho,ucell->tpiba,chg));
        auto corr=lx::v_xc_libxc({XC_GGA_C_PBE_SOL},nrxx_current,ucell->omega,ucell->tpiba,chg,1,false,false,0,nullptr,0.,0.,false);
        xc_func_type fun;
        if(xc_func_init(&fun,XC_GGA_X_PBE_SOL,XC_UNPOLARIZED)!=0)throw std::runtime_error("need PBEsol exchange");
        std::vector<double> eps(nrxx_current);
        xc_gga_exc(&fun,nrxx_current,rho.data(),sigma.data(),eps.data());
        xc_func_end(&fun);
        double vx=0.;
        for(int i=0;i<nrxx_current;i++){
            const double v=ModuleBase::e2*(2.*eps[i]+gsc::get_response()[i])+std::get<2>(corr)(0,i);
            if(!std::isfinite(v))throw std::runtime_error("nonfinite GLLB potential");
            v_eff(0,i)+=v;vx+=chg->rho[0][i]*v;
        }
        *this->etxc_=0.; // model potential only, total energies invalid
        *this->vtxc_=vx*ucell->omega/nrxx_current;
        ModuleBase::timer::end("PotXC","cal_veff");
        return;
    }
    if (XC_Functional::get_ked_flag())
    {
#ifdef __LIBXC
        const double hybrid_alpha = XC_Functional::get_hybrid_alpha();
#ifdef __EXX
        const double hse_omega = XC_Functional::get_hse_omega();
#else
        const double hse_omega = 0.0;
#endif
        const std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> etxc_vtxc_v
            = XC_Functional_Libxc::v_xc_meta(XC_Functional::get_func_id(), nrxx_current, ucell->omega, ucell->tpiba, chg,
                                             nspin, hybrid_alpha, hse_omega);
        *(this->etxc_) = std::get<0>(etxc_vtxc_v);
        *(this->vtxc_) = std::get<1>(etxc_vtxc_v);
        const ModuleBase::matrix& v_xc = std::get<2>(etxc_vtxc_v);
        ModuleBase::matrix::add_openmp(v_eff, v_xc);
        *(this->vofk) = std::get<3>(etxc_vtxc_v);
#else
        ModuleBase::WARNING_QUIT("v_of_rho", "to use mGGA, compile with LIBXC");
#endif
    }
    else
    {
        const double hybrid_alpha = XC_Functional::get_hybrid_alpha();
#ifdef __EXX
        const double hse_omega = XC_Functional::get_hse_omega();
#else
        const double hse_omega = 0.0;
#endif
        const std::tuple<double, double, ModuleBase::matrix> etxc_vtxc_v
            = XC_Functional::v_xc(nrxx_current, chg, ucell,
                                  nspin,
                                  domag_,
                                  domag_z_,
                                  gga_grad_,
                                  hybrid_alpha,
                                  hse_omega,
                                  xc_gpu_);
        *(this->etxc_) = std::get<0>(etxc_vtxc_v);
        *(this->vtxc_) = std::get<1>(etxc_vtxc_v);
        const ModuleBase::matrix& v_xc = std::get<2>(etxc_vtxc_v);
        ModuleBase::matrix::add_openmp(v_eff, v_xc);
    }
    ModuleBase::timer::end("PotXC", "cal_veff");
}

} // namespace elecstate
