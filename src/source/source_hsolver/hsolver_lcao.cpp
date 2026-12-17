#include "orx.h"
#include <fstream>
#include <chrono>
#include <cstdio>
#include "source_hamilt/module_gint/gint_interface.h"
#include "gllb_state.h"
#include "hsolver_lcao.h"

#include "diag_sk_cut.h"

#include "source_base/matrix_block.h"

#ifdef __MPI
#include "source_base/module_external/scalapack_connector.h"
#endif

#ifdef __PEXSI
#include "diago_pexsi.h"
#include "source_estate/elecstate_lcao.h"
#endif

#include "source_base/module_device/device.h"
#include "source_estate/elecstate_tools.h"
#include "source_base/memory_recorder.h"
#include "source_base/timer.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hsolver/parallel_k2d.h"

#if defined(__CUDA) && defined(__MPI)
#include "dm_cusolver.h"
#endif

#include <iostream>

namespace hsolver
{

template <typename TK>
void HSolverLCAO<TK>::solve(HSMatrix<TK>& hs,
                          psi::Psi<TK>& psi,
                          elecstate::ElecState* pes,
                          module_dm::DensityMatrix<TK, double>& dm,
                          Charge& chr,
                          const int nspin,
                          const double omega,
                          const bool skip_charge,
                          DmToRho dm2rho)
{
    std::vector<double> num,dif,cb;
    double gap_gsc=0.;
    ModuleBase::TITLE("HSolverLCAO", "solve");
    ModuleBase::timer::start("HSolverLCAO", "solve");

    if (this->method != "pexsi")
    {
        bool dm_ready = false;
#if defined(__CUDA) && defined(__MPI)
        if (this->use_gpu && this->overlap_cutoff == 0.0)
        {
            const CusolverDmConfig config = {this->method, this->kpar_lcao, nspin, skip_charge,
                                            this->world_rank, this->nbands};
            dm_ready = solve_with_gpu_dm(hs, psi, pes, dm, this->ParaV, config);
        }
#endif
        if (!dm_ready)
        {
#ifdef __MPI
#ifdef __CUDA
            if (this->method == "cusolver" && this->world_nproc > 1)
            {
                this->parakSolve_cusolver(hs, psi, pes);
            } else
#endif
            if (this->kpar_lcao > 1
                && (this->method == "genelpa" || this->method == "elpa" || this->method == "scalapack_gvx" || this->method == "lapack"))
            {
                this->parakSolve(hs, psi, pes, this->kpar_lcao, nspin);
            } else
#endif
            if (this->kpar_lcao == 1)
            {
                /// Loop over k points for solve Hamiltonian to eigenpairs(eigenvalues and eigenvectors).
                for (int ik = 0; ik < psi.get_nk(); ++ik)
                {
                    /// H(k) and S(k) are all the eigensolvers need from the Hamiltonian
                    ModuleBase::MatrixBlock<TK> hk;
                    ModuleBase::MatrixBlock<TK> sk;
                    hs.hs_at_k(ik, hk, sk);

                    /// find psi pointer for each k point
                    psi.fix_k(ik);

                    /// solve eigenvector and eigenvalue for H(k)
                    double* eigenvalues = &pes->ekb(ik, 0);
                    this->hamiltSolvePsiK(hk, sk, psi, eigenvalues, ik, nullptr);
                }
            }
            else
            {
                ModuleBase::WARNING_QUIT("HSolverLCAO::solve",
                                         "This method and KPAR setting is not supported for lcao basis in ABACUS!");
            }

            elecstate::calculate_weights(pes->ekb,
                                         pes->wg,
                                         pes->klist,
                                         pes->eferm,
                                         pes->f_en,
                                         pes->nelec_spin,
                                         this->nbands,
                                         pes->skip_weights);

            elecstate::calEBand(pes->ekb, pes->wg, pes->f_en);

            if(gsc::active() || orx::active()){
                int nv=std::lround(this->nelec/2.);
                const int nk=psi.get_nk();
                if(this->world_nproc!=1||nspin!=1||skip_charge||nv<1||nv>=this->nbands||std::abs(2.*nv-this->nelec)>1e-7)
                    throw std::runtime_error("GLLB test needs serial spin-paired SCF and empty bands");
                double ev=-1.e6,ec=1.e6;
                int kc=-1;
                for(int k=0;k<nk;k++){
                    ev=std::max(ev,pes->ekb(k,nv-1));
                    if(pes->ekb(k,nv)<ec){ec=pes->ekb(k,nv);kc=k;}
                    if(std::abs(pes->wg(k,nv))>1.e-8)throw std::runtime_error("GLLB test needs integer occupations");
                }
                gap_gsc=ec-ev;
                if(gap_gsc<=0.)throw std::runtime_error("GLLB test requires a positive gap");
                auto weighted=[&](int mode,std::vector<double>& field){
                    ModuleBase::matrix w(pes->wg);
                    for(int k=0;k<nk;k++)for(int b=0;b<this->nbands;b++){
                        const double e=pes->ekb(k,b);
                        const double a=std::sqrt(std::max(0.,(ev-e)*0.5));
                        const double q=std::sqrt(std::max(0.,(ec-e)*0.5));
                        w(k,b)=mode==2?double(k==kc&&b==nv):(b<nv?pes->wg(k,b)*(mode==0?a:q-a):0.);
                    }
                    module_dm::dm_from_psi(this->ParaV,w,psi,dm);
                    dm.cal_dmr(-1);
                    field.assign(chr.nrxx,0.);
                    double* ptr=field.data();
                    ModuleGint::cal_gint_rho(dm.get_dmr_vec(),1,&ptr);
                };
                weighted(0,num);
                if(gsc::active() && std::getenv("FAST_GSC")){

                module_dm::dm_from_psi(this->ParaV,pes->wg,psi,dm);
                dm.cal_dmr(-1);
                dm2rho(dm.get_dmr_vec(), nspin, &chr, this->nelec, omega, true);
                const double* raw=chr.rho[0];
                auto& response=gsc::get_response();
                auto& residual=gsc::get_residual();
                const bool first=response.empty();
                if(first)response.assign(chr.nrxx,0.);
                double res=0.,den=0.;
                for(int i=0;i<chr.nrxx;i++){
                  const double n=std::max(0.,raw[i]);
                  const double next=gsc::K*num[i]*(1./(n+1.e-10));
                  if(!std::isfinite(next))throw std::runtime_error("bad response");
                  res+=n*std::abs(next-response[i]);den+=n;
                  response[i]=first?next:0.55*next+0.45*response[i];
                }
                if(den<=0.)throw std::runtime_error("empty density");
                residual=first?1.:res/den;
                std::cout<<"GSC KS_eV "<<gap_gsc*gsc::RyEV<<" residual_Ha "<<residual<<std::endl;
                if(std::getenv("GSC_WRITE_DV") && residual<1.e-7){
                    weighted(1,dif);
                        auto start=std::chrono::steady_clock::now();
                        std::vector<double> delta(chr.nrxx);
                        for(int i=0;i<chr.nrxx;i++) delta[i]=2.*gsc::K*dif[i]/(std::max(0.,raw[i])+1.e-10);
                        hamilt::HContainer<double> dv(*dm.get_dmr_vec()[0]);
                        dv.set_zero();
                        ModuleGint::cal_gint_vl(delta.data(),&dv);
                        std::ofstream out("dv.bin.tmp",std::ios::binary);
                        for(int p=0;p<dv.size_atom_pairs();++p){
                            auto& ap=dv.get_atom_pair(p);
                            for(int ir=0;ir<ap.get_R_size();++ir){
                                auto R=ap.get_R_index(ir);
                                int h[7]={ap.get_atom_i(),ap.get_atom_j(),R.x,R.y,R.z,ap.get_row_size(),ap.get_col_size()};
                                out.write((char*)h,sizeof(h));
                                out.write((char*)ap.get_pointer(ir),sizeof(double)*ap.get_size());
                            }
                        }
                        out.close();
                        if(!out||std::rename("dv.bin.tmp","dv.bin"))throw std::runtime_error("dv write");
                        std::cout<<"DV_TIME "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
                    
                    module_dm::dm_from_psi(this->ParaV,pes->wg,psi,dm);
                    dm.cal_dmr(-1);
                }
                chr.renormalize_rho(this->nelec,omega);
                }else
                if(gsc::active()){
                weighted(1,dif);weighted(2,cb);
                if(gsc::get_residual()<2.e-6){
                    std::vector<double> raw(chr.nrxx,0.),test;
                    module_dm::dm_from_psi(this->ParaV,pes->wg,psi,dm);
                    dm.cal_dmr(-1);
                    double* r=raw.data();
                    ModuleGint::cal_gint_rho(dm.get_dmr_vec(),1,&r);
                    if(std::getenv("GSC_WRITE_DV") && gsc::get_residual()<5.e-7){
                        auto start=std::chrono::steady_clock::now();
                        std::vector<double> delta(chr.nrxx);
                        for(int i=0;i<chr.nrxx;i++) delta[i]=2.*gsc::K*dif[i]/(std::max(0.,raw[i])+1.e-10);
                        hamilt::HContainer<double> dv(*dm.get_dmr_vec()[0]);
                        dv.set_zero();
                        ModuleGint::cal_gint_vl(delta.data(),&dv);
                        std::ofstream out("dv.bin.tmp",std::ios::binary);
                        for(int p=0;p<dv.size_atom_pairs();++p){
                            auto& ap=dv.get_atom_pair(p);
                            for(int ir=0;ir<ap.get_R_size();++ir){
                                auto R=ap.get_R_index(ir);
                                int h[7]={ap.get_atom_i(),ap.get_atom_j(),R.x,R.y,R.z,ap.get_row_size(),ap.get_col_size()};
                                out.write((char*)h,sizeof(h));
                                out.write((char*)ap.get_pointer(ir),sizeof(double)*ap.get_size());
                            }
                        }
                        out.close();
                        if(!out||std::rename("dv.bin.tmp","dv.bin"))throw std::runtime_error("dv write");
                        std::cout<<"DV_TIME "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
                    }
                    double best=1.e12;
                    int idx=-1;
                    for(kc=0;kc<nk;kc++){
                        weighted(2,test);
                        double den=0.,val=0.;
                        for(int i=0;i<chr.nrxx;++i){
                            den+=test[i];
                            val+=test[i]*gsc::K*dif[i]/(std::max(0.,raw[i])+1.e-10);
                        }
                        if(std::abs(den*omega/chr.nrxx-1.)>0.005||!std::isfinite(val))throw std::runtime_error("bad GLLB band projection");
                        double edge=(pes->ekb(kc,nv)-ev+2.*val/den)*gsc::RyEV;
                        if(edge<best){best=edge;idx=kc;}
                        std::cout<<"GSC_EDGE "<<kc<<" "<<edge<<std::endl;
                    }
                    std::cout<<"GSC_MIN "<<idx<<" "<<best<<std::endl;
                }
            }
            }
            if (!(gsc::active() && std::getenv("FAST_GSC"))){
            module_dm::dm_from_psi(this->ParaV, pes->wg, psi, dm);
            if(gsc::active()){
                dm.cal_dmr(-1);
                std::vector<double> raw(chr.nrxx,0.);
                double* ptr=raw.data();
                ModuleGint::cal_gint_rho(dm.get_dmr_vec(),1,&ptr);
                gsc::update(num,dif,cb,ptr,omega,gap_gsc);
            }

        }
        }
        if (!(gsc::active() && std::getenv("FAST_GSC") && !skip_charge)){
        dm.cal_dmr(-1);
        if (!skip_charge)
        {
            dm2rho(dm.get_dmr_vec(), nspin, &chr, this->nelec, omega, false);
            if(orx::active() && !num.empty()) orx::update(chr.rho[0],chr.kin_r[0],num,gap_gsc,omega);
        }
    }
    }
    else if (this->method == "pexsi")
    {
#ifdef __PEXSI // other purification methods should follow this routine
        DiagoPexsi<TK> pe(ParaV, nspin, this->nlocal, this->nelec, this->world_nproc);
        for (int ik = 0; ik < psi.get_nk(); ++ik)
        {
            psi.fix_k(ik);
            ModuleBase::MatrixBlock<TK> hk, sk;
            hs.hs_at_k(ik, hk, sk);
            // solve eigenvector and eigenvalue for H(k)
            pe.diag(hk, sk, psi, nullptr);
        }
        auto _pes = dynamic_cast<elecstate::ElecStateLCAO<TK>*>(pes);
        pes->f_en.eband = pe.totalFreeEnergy;
        // maybe eferm could be dealt with in the future
        _pes->dm2rho(pe.DM, pe.EDM, &dm, omega);
#endif
    }

    ModuleBase::timer::end("HSolverLCAO", "solve");
    return;
}

template <typename T>
void HSolverLCAO<T>::hamiltSolvePsiK(ModuleBase::MatrixBlock<T>& hk,
                                    ModuleBase::MatrixBlock<T>& sk,
                                    psi::Psi<T>& psi,
                                    double* eigenvalue,
                                    const int kpoint,
                                    const Parallel_Blkcyclic* pool)
{
    ModuleBase::TITLE("HSolverLCAO", "hamiltSolvePsiK");
    ModuleBase::timer::start("HSolverLCAO", "hamiltSolvePsiK");

    const LcaoDiagOptions options{this->method, this->nlocal, this->nbands, this->use_gpu, pool, true};
    if (this->overlap_cutoff > 0.0)
    {
        bool report = this->world_rank == 0;
        if (pool != nullptr)
        {
            report = pool->irproc() == 0 && pool->icproc() == 0;
        }
#ifdef __CUDA
        if (this->method == "cusolver")
        {
            report = true; // the GPU assigned to this k point owns the serial solve
        }
#endif
        std::ostream* log = report ? &std::cout : nullptr;
        diag_sk_cut(hk, sk, psi, eigenvalue, options, kpoint, this->overlap_cutoff, log);
    }
    else
    {
        diag_lcao(hk, sk, psi, eigenvalue, options);
    }

    ModuleBase::timer::end("HSolverLCAO", "hamiltSolvePsiK");
}

template <typename T>
void HSolverLCAO<T>::parakSolve(HSMatrix<T>& hs,
                                        psi::Psi<T>& psi,
                                        elecstate::ElecState* pes,
                                        const int kpar,
                                        const int nspin)
{
#ifdef __MPI
    ModuleBase::timer::start("HSolverLCAO", "parakSolve");
    Parallel_K2D<T> k2d;
    k2d.set_kpar(kpar);
    int nbands = this->ParaV->get_nbands();
    int nks = psi.get_nk();
    int nrow = this->ParaV->para_2d().nrglb();
    int nb2d = this->ParaV->para_2d().nb();
    k2d.set_para_env(psi.get_nk(), nrow, nb2d, this->world_nproc, this->world_rank, nspin);
    /// set psi_pool
    const int zero = 0;
    int coord_col = k2d.get_p2D_pool()->icproc();
    const int pool_grid_cols = k2d.get_p2D_pool()->ncproc();
    int ncol_bands_pool = numroc_(&(nbands), &(nb2d), &coord_col, &zero, &pool_grid_cols);
    /// Loop over k points for solve Hamiltonian to charge density
    for (int ik = 0; ik < k2d.get_pKpoints()->get_max_nks_pool(); ++ik)
    {
        // if nks is not equal to the number of k points in the pool
        std::vector<int> ik_kpar;
        int ik_avail = 0;
        for (int i = 0; i < k2d.get_kpar(); i++)
        {
            if (ik + k2d.get_pKpoints()->startk_pool[i] < nks && ik < k2d.get_pKpoints()->nks_pool[i])
            {
                ik_avail++;
            }
        }
        if (ik_avail == 0)
        {
            ModuleBase::WARNING_QUIT("HSolverLCAO::solve", "ik_avail is 0!");
        }
        else
        {
            ik_kpar.resize(ik_avail);
            for (int i = 0; i < ik_avail; i++)
            {
                ik_kpar[i] = ik + k2d.get_pKpoints()->startk_pool[i];
            }
        }
        k2d.distribute_hsk(hs, ik_kpar, nrow);
        /// global index of k point
        int ik_global = ik + k2d.get_pKpoints()->startk_pool[k2d.get_my_pool()];
        const int pool_local_rows = k2d.get_p2D_pool()->nrloc();
        psi::Psi<T> psi_pool = psi::Psi<T>(1, ncol_bands_pool, pool_local_rows, pool_local_rows, true);
        ModuleBase::Memory::record("HSolverLCAO::psi_pool", nrow * ncol_bands_pool * sizeof(T));
        if (ik_global < psi.get_nk() && ik < k2d.get_pKpoints()->nks_pool[k2d.get_my_pool()])
        {
            /// local psi in pool
            psi_pool.fix_k(0);
            ModuleBase::MatrixBlock<T> hk_pool = ModuleBase::MatrixBlock<T>{k2d.hk_pool.data(),
                                                                            (size_t)k2d.get_p2D_pool()->nrloc(),
                                                                            (size_t)k2d.get_p2D_pool()->ncloc(),
                                                                            k2d.get_p2D_pool()->desc()};
            ModuleBase::MatrixBlock<T> sk_pool = ModuleBase::MatrixBlock<T>{k2d.sk_pool.data(),
                                                                            (size_t)k2d.get_p2D_pool()->nrloc(),
                                                                            (size_t)k2d.get_p2D_pool()->ncloc(),
                                                                            k2d.get_p2D_pool()->desc()};
            double* eigenvalues = &pes->ekb(ik_global, 0);
            const auto* pool = k2d.get_p2D_pool();
            this->hamiltSolvePsiK(hk_pool, sk_pool, psi_pool, eigenvalues, ik_global, pool);
        }
        MPI_Barrier(MPI_COMM_WORLD);
        ModuleBase::timer::start("HSolverLCAO", "collect_psi");
        for (int ipool = 0; ipool < ik_kpar.size(); ++ipool)
        {
            int source = k2d.get_pKpoints()->get_startpro_pool(ipool);
            MPI_Bcast(&(pes->ekb(ik_kpar[ipool], 0)), nbands, MPI_DOUBLE, source, MPI_COMM_WORLD);
            constexpr int DESCRIPTOR_ENTRY_COUNT = 9;
            int desc_pool[DESCRIPTOR_ENTRY_COUNT];
            const int* const pool_descriptor = k2d.get_p2D_pool()->desc();
            std::copy(pool_descriptor, pool_descriptor + DESCRIPTOR_ENTRY_COUNT, desc_pool);
            if (k2d.get_my_pool() != ipool)
            {
                desc_pool[1] = -1;
            }
            psi.fix_k(ik_kpar[ipool]);
            Cpxgemr2d(nrow,
                      nbands,
                      psi_pool.get_pointer(),
                      1,
                      1,
                      desc_pool,
                      psi.get_pointer(),
                      1,
                      1,
                      const_cast<int*>(k2d.get_p2D_global()->desc()),
                      k2d.get_p2D_global()->ictxt());
        }
        MPI_Barrier(MPI_COMM_WORLD);
        ModuleBase::timer::end("HSolverLCAO", "collect_psi");
    }
    k2d.unset_para_env();
    ModuleBase::timer::end("HSolverLCAO", "parakSolve");
#endif
}

#if defined (__MPI) && defined (__CUDA)
template <typename T>
void HSolverLCAO<T>::parakSolve_cusolver(HSMatrix<T>& hs,
                                            psi::Psi<T>& psi,
                                            elecstate::ElecState* pes)
{
    ModuleBase::timer::start("HSolverLCAO", "parakSolve");
    // GPU device is already bound by DeviceContext::init() in read_input.cpp
    auto& dev_ctx = base_device::DeviceContext::instance();
    const int local_rank = dev_ctx.get_local_rank();
    const int device_count = dev_ctx.get_device_count();

    const int world_rank = this->world_rank;
    const int world_size = this->world_nproc;

    // Determine if this process is active (assigned a dedicated GPU)
    // We enforce 1 process per GPU by checking local_rank < device_count.
    bool is_active = (local_rank < device_count);
    int is_active_int = is_active ? 1 : 0;

    std::vector<int> all_local_ranks(world_size);
    std::vector<int> all_is_active(world_size);

    MPI_Allgather(&local_rank, 1, MPI_INT, 
                  all_local_ranks.data(), 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Allgather(&is_active_int, 1, MPI_INT, 
                  all_is_active.data(), 1, MPI_INT, MPI_COMM_WORLD);

    int total_active_ranks = 0;
    int max_local_rank = 0;
    for (int i = 0; i < world_size; ++i) {
        if (all_is_active[i]) {
            total_active_ranks++;
            if(all_local_ranks[i] > max_local_rank) max_local_rank = all_local_ranks[i];
        }
    }

    // active_ranks will store the global ranks of all active processes across all nodes
    // The order of global ranks stored here determines the order in which they will be assigned to k-points.
    // The k-points will be distributed among these ranks in a round-robin fashion.
    // The purpose of setting the order is to ensure load balancing among nodes as much as possible
    std::vector<int> active_ranks;
    for(int r = 0; r <= max_local_rank; r++)
    {
        for(int j = 0; j < world_size; j++)
        {
            if(all_is_active[j] && all_local_ranks[j] == r)
            {
                active_ranks.push_back(j);
            }
        }
    }
    
    const int nks = psi.get_nk();  // total number of k points
    const int nbands = this->ParaV->get_nbands();
    // Set the parallel storage scheme for the matrix and psi
    Parallel_Blkcyclic mat_para_global;    // store the info about how the origin matrix is distributed in parallel
    Parallel_Blkcyclic mat_para_local;     // store the info about how the matrix is distributed after collected from all processes
    Parallel_Blkcyclic psi_para_global;    // store the info about how the psi is distributed in parallel
    Parallel_Blkcyclic psi_para_local;     // store the info about how the psi is distributed before distributing to all processes

    MPI_Comm self_comm;  // the communicator that only contains the current process itself
    MPI_Comm_split(MPI_COMM_WORLD, world_rank, 0, &self_comm);
    int nrow = this->ParaV->para_2d().nrglb(); // number of rows in the global matrix
    int ncol = nrow;
    int nb2d = this->ParaV->para_2d().nb();      // block size for the 2D matrix distribution
    mat_para_global.init(nrow, ncol, nb2d, MPI_COMM_WORLD, false);
    psi_para_global.init(nrow, nbands, nb2d, MPI_COMM_WORLD, false);
    mat_para_local.init(nrow, ncol, nb2d, self_comm, false);
    psi_para_local.init(nrow, nbands, nb2d, self_comm, false);

    std::vector<T> hk_mat; // temporary storage for H(k) matrix collected from all processes
    std::vector<T> sk_mat; // temporary storage for S(k) matrix collected from all processes
    constexpr int DESCRIPTOR_ENTRY_COUNT = 9;
    constexpr int DESCRIPTOR_BLACS_CONTEXT_INDEX = 1;
    // In each iteration, we process total_active_ranks k-points.
    for(int ik_start = 0; ik_start < nks; ik_start += total_active_ranks)
    {
        int kpt_assigned = -1; // the k-point assigned to the current MPI process in this iteration
        // Compute and gather the hk and sk matrices distributed across different processes in parallel,
        // preparing for subsequent transfer to the GPU for computation.
        for(int ik = ik_start; ik < ik_start + total_active_ranks && ik < nks; ik++)
        {
            // `is_active` indicates whether this MPI process is assigned to compute the current k-point
            bool is_active = world_rank == active_ranks[ik % total_active_ranks];
            if (is_active)
            {
                kpt_assigned = ik;
                hk_mat.resize(nrow * ncol);
                sk_mat.resize(nrow * ncol);
            }
            ModuleBase::MatrixBlock<T> hk_2D, sk_2D;
            hs.hs_at_k(ik, hk_2D, sk_2D);
            int desc_tmp[DESCRIPTOR_ENTRY_COUNT];
            T* hk_local_ptr = hk_mat.data();
            T* sk_local_ptr = sk_mat.data();
            const int* const local_descriptor = mat_para_local.desc();
            std::copy(local_descriptor, local_descriptor + DESCRIPTOR_ENTRY_COUNT, desc_tmp);
            if( !is_active)
            {
                desc_tmp[DESCRIPTOR_BLACS_CONTEXT_INDEX] = -1;
            }

            Cpxgemr2d(nrow, ncol, hk_2D.p, 1, 1,
                      const_cast<int*>(mat_para_global.desc()),
                      hk_local_ptr, 1, 1, desc_tmp,
                      mat_para_global.ictxt());
            Cpxgemr2d(nrow, ncol, sk_2D.p, 1, 1,
                      const_cast<int*>(mat_para_global.desc()),
                      sk_local_ptr, 1, 1, desc_tmp,
                      mat_para_global.ictxt());
        }

        // diagonalize the Hamiltonian matrix using cusolver
        psi::Psi<T> psi_local{};
        if(kpt_assigned != -1)
        {
            psi_local.resize(1, nbands, nrow);
            ModuleBase::MatrixBlock<T> hk_local = ModuleBase::MatrixBlock<T>{
                    hk_mat.data(), (size_t)nrow, (size_t)ncol,
                    mat_para_local.desc()};
            ModuleBase::MatrixBlock<T> sk_local = ModuleBase::MatrixBlock<T>{
                    sk_mat.data(), (size_t)nrow, (size_t)ncol,
                    mat_para_local.desc()};
            double* eigenvalues = &pes->ekb(kpt_assigned, 0);
            this->hamiltSolvePsiK(hk_local, sk_local, psi_local, eigenvalues, kpt_assigned, nullptr);
        }

        // transfer the eigenvectors and eigenvalues to all processes
        for(int ik = ik_start; ik < ik_start + total_active_ranks && ik < nks; ik++)
        {
            int root = active_ranks[ik % total_active_ranks];
            MPI_Bcast(&(pes->ekb(ik, 0)), nbands, MPI_DOUBLE, root, MPI_COMM_WORLD);
            int desc_pool[DESCRIPTOR_ENTRY_COUNT];
            const int* const psi_local_descriptor = psi_para_local.desc();
            std::copy(psi_local_descriptor,
                      psi_local_descriptor + DESCRIPTOR_ENTRY_COUNT,
                      desc_pool);
            T* psi_local_ptr = nullptr;
            if (world_rank != root)
            {
                desc_pool[1] = -1;
            }else
            {
                psi_local_ptr = psi_local.get_pointer();
            }
            psi.fix_k(ik);
            Cpxgemr2d(nrow,
                      nbands,
                      psi_local_ptr,
                      1,
                      1,
                      desc_pool,
                      psi.get_pointer(),
                      1,
                      1,
                      const_cast<int*>(psi_para_global.desc()),
                      psi_para_global.ictxt());
        }
    }

    MPI_Comm_free(&self_comm);
    ModuleBase::timer::end("HSolverLCAO", "parakSolve");
}
#endif


template class HSolverLCAO<double>;
template class HSolverLCAO<std::complex<double>>;

} // namespace hsolver
