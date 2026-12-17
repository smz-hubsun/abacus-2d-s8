from pathlib import Path
import argparse,re,os,shutil,subprocess,time,json
import numpy as np
root=Path(__file__).resolve().parents[1]
def check(ok,msg):
    if not ok:raise SystemExit(msg)
def lines(f):
    return [v for l in Path(f).read_text(encoding='utf-8-sig').splitlines() if (v:=re.split(r'#|//|!',l)[0].strip())]
cli=argparse.ArgumentParser(description='Fixed nonmagnetic insulating slab. Run from the INPUT/STRU/KPT directory.')
cli.add_argument('method',nargs='?',choices=['spatial','weak','B','all'])
cli.add_argument('--out')
cli.add_argument('--fft',type=int,default=24)
cli.add_argument('--radius',type=float,default=26.)
cli.add_argument('--no-cache',action='store_true')
a=cli.parse_args()
check(all(int(os.getenv(k,'1'))==1 for k in ['OMPI_COMM_WORLD_SIZE','PMI_SIZE','SLURM_NTASKS']),'Single MPI process only')
check(all(Path(f).is_file() for f in ['INPUT','STRU','KPT']),'Need INPUT STRU KPT in working directory')
inp=lines('INPUT')
check(inp.pop(0).upper()=='INPUT_PARAMETERS','INPUT header')
opt={}
for row in inp:
    k,val=row.split(None,1);k=k.lower()
    check(k not in opt,'Duplicate '+k)
    opt[k]=val
selectors={'LMBJ_SPATIAL':'spatial','LMBJ_WEAK':'weak','SCHEME_B':'B'}
requested=selectors.get(opt.get('dft_functional','').upper())
if a.method is None:
    check(requested,'Set dft_functional LMBJ_SPATIAL, LMBJ_WEAK or SCHEME_B, or use abacus-2d spatial|weak|B|all')
    a.method=requested
if requested:opt['dft_functional']='LMBJ'
B=a.method in ('all','B')
w=Path(a.out or ('OUT.2D-'+a.method)).resolve()
check(not w.exists(),'Output already exists: '+str(w))
for k,v in dict(calculation='scf',basis_type='lcao',ks_solver='lapack',symmetry='-1',nspin='1',gamma_only='0',tb09_augmentation='fit').items():
    check(opt.get(k,v).lower()==v,k+' must be '+v)
    opt[k]=v
for key in ['noncolin','lspinorb','nupdown','nelec','nelec_delta','tot_magnetization','chg_extrap']:
    check(opt.get(key,'0').lower() in ('0','0.0','false','f'),'Unsupported '+key)
check(opt.get('dft_functional','LMBJ').upper() in ('PBE','LMBJ'),'Use PBE or LMBJ as template')
check(not {'stru_file','kpoint_file','read_file_dir','init_chg','init_wfc','restart_load','kspacing','ntype_override'}&opt.keys(),'Use default filenames and fresh initialization')
opt.setdefault('scf_thr','1e-7')
thr=float(opt['scf_thr'])
check(0<thr<=1e-7,'Require scf_thr <= 1e-7')
opt.setdefault('scf_nmax','100')
for key in ['pseudo_dir','orbital_dir']:
    d=Path(opt.get(key,'.')).resolve()
    check(d.is_dir() and not re.search(r'\s',str(d)),'Bad path or whitespace in '+str(d))
    opt[key]=str(d)
st=lines('STRU')
i=st.index('ATOMIC_SPECIES')+1
j=st.index('NUMERICAL_ORBITAL')
labels=[]
for row in st[i:j]:
    z=row.split()
    check(len(z)>=3,'Expected ATOMIC_SPECIES followed by NUMERICAL_ORBITAL')
    labels.append(z[0])
    for suffix in ('','.tb09'):
        pp=Path(opt['pseudo_dir'])/(z[2]+suffix)
        check(pp.is_file(),'Missing paired file '+str(pp))
for row in st[j+1:j+1+len(labels)]:
    check((Path(opt['orbital_dir'])/row).is_file(),'Missing orbital '+row)
kp=lines('KPT')
check(kp[1]=='0' and kp[2].lower()=='gamma','Use automatic Gamma grid')
nx,ny,nz,sx,sy,sz=map(float,kp[3].split())
check(nx.is_integer() and ny.is_integer() and 0<nx<100 and 0<ny<100 and nz==1 and sx==sy==sz==0,'Need Nx Ny 1 0 0 0')
nx,ny=int(nx),int(ny)
check(2<=a.fft<=128 and 0<a.radius<1e4,'Invalid FFT or radius')
mesh=np.array([(i/nx,j/ny,0) for i in range(nx) for j in range(ny)])
q=mesh
ticks=[]
if Path('KPT_BAND').is_file():
    l=lines('KPT_BAND')
    check(l[2].lower()=='line' and len(l)==3+int(l[1]) and len(l)>=5,'KPT_BAND must be Line')
    pts=np.array([list(map(float,v.split()[:4])) for v in l[3:]])
    check(np.isfinite(pts).all() and np.all(pts[:,2]==0) and np.all(pts[:,3]>=1) and np.all(pts[:,3]%1==0) and pts[-1,3]==1 and pts[:,3].sum()<=20000,'Invalid in-plane Line path')
    ticks=[[int(pts[:i,3].sum()),l[i+3].split()[4] if len(l[i+3].split())>=5 else str(i+1)] for i in range(len(pts))]
    q=np.vstack([np.linspace(x[:3],y[:3],int(x[3]),endpoint=False) for x,y in zip(pts,pts[1:])]+[pts[-1,:3]])
w.mkdir(parents=True)
np.savetxt(w/'path',q)
env=os.environ.copy()
for k in ['ABACUS_X_RESPONSE','TENSOR_CFG','ORX_MODE','ORX_C','ABACUS_GLLBSC_TEST','GSC_WRITE_DV','BOND_CFG','FIXED_AO_CACHE','PAIR_RHO_TAU','FAST_GSC','NO_FAST_RHO','NO_FAST_VL','NO_FAST_TAU','NO_FAST_V']:env.pop(k,None)
if not a.no_cache:env.update(FIXED_AO_CACHE='1',PAIR_RHO_TAU='1',FAST_GSC='1')
times={}
def run(name,args,e):
    r=w/name
    print('Starting',name,r)
    t=time.monotonic()
    with (r/'stdout.log').open('w') as log:
        rc=subprocess.run(list(map(str,args)),cwd=r,env=e,stdout=log,stderr=subprocess.STDOUT).returncode
    times[name]=time.monotonic()-t
    check(rc==0,'Failed '+str(r/'stdout.log'))
    print(name,round(times[name],3),'s')
def data(name):return w/name/'OUT.test'
tasks=['PBE']+(['weak'] if B or a.method=='weak' else [])+(['spatial'] if a.method in ('spatial','all') else [])+(['GSC'] if B else [])
for name in tasks:
    r=w/name;r.mkdir()
    for f in ['STRU','KPT']:shutil.copy(f,r/f)
    e=env.copy()
    o=dict(opt,suffix='test',out_dmr='1 14',out_hsr='1 14',out_band='1 12',dft_functional='PBE')
    if name!='PBE':o.update(init_chg='dm',read_file_dir='../PBE/OUT.test')
    if name in ['weak','spatial']:
        e.update(ABACUS_X_RESPONSE='lmbj-txweak',TENSOR_CFG='0.25 0 0 1')
        if name=='spatial':e.update(ORX_MODE='tau')
        o.update(dft_functional='LMBJ')
    else:o.pop('tb09_augmentation')
    if name=='GSC':e.update(ABACUS_GLLBSC_TEST='1',GSC_WRITE_DV='1')
    (r/'INPUT').write_text('INPUT_PARAMETERS\n'+''.join(f'{k} {v}\n' for k,v in o.items()))
    run(name,[root/'bin/abacus'],e)
    log=(data(name)/'running_scf.log').read_text()
    check(('TB09 SCF converged.' if name in ['weak','spatial'] else 'SCF IS CONVERGED') in log,'Not converged '+name)
    stdout=(r/'stdout.log').read_text()
    for token in (['DTENSOR'] if name in ['weak','spatial'] else [])+(['residual_Ha'] if name in ['GSC','spatial'] else []):
        check(token in stdout and float(stdout.rsplit(token,1)[1].split()[0])<=thr*1.00001,'Bad response '+name)
    if name=='PBE':
        basis={};nat=0;n=0
        for sec in log.split('READING ATOM TYPE')[1:]:
            z=re.search(r'Atom label\s*=\s*(\S+)',sec)[1]
            counts={int(l):int(t) for l,t in re.findall(r'L=(\d+), number of zeta\s*=\s*(\d+)',sec)}
            basis[z]=[counts.get(l,0) for l in range(max(counts)+1)]
            count=int(re.search(r'Number of atoms for this type\s*=\s*(\d+)',sec)[1])
            nat+=count;n+=count*sum((2*l+1)*t for l,t in counts.items())
        widths=[sum((2*l+1)*t for l,t in enumerate(basis[z])) for z in labels]
        ne=float(re.search(r'Autoset the number of electrons\s*=\s*(\S+)',log)[1])
        occ=round(ne/2)
        check(list(basis)==labels and abs(2*occ-ne)<1e-7 and 0<occ<n and n==int(re.search(r'NLOCAL=\s*(\d+)',log)[1]),'Bad basis or odd electron count')
        print('atoms',nat,'AO',n,widths,'occupied',occ)
        if B:check(n<4096 and nat<=510 and len(q)<=20000,'B size limit')
    native=np.loadtxt(data(name)/'band.txt',ndmin=2)[:,2:]
    check(len(native)==nx*ny and native.shape[1]>occ,'Need full grid and empty bands')
    if name!='PBE':
        wg=np.array([float(row.split()[2]) for row in (data(name)/'eig_occ.txt').read_text().splitlines() if re.match(r'^\s*\d+\s',row)]).reshape(native.shape)
        check(np.max(abs(wg[:,:occ]-2/(nx*ny)))<1e-7 and np.max(abs(wg[:,occ:]))<1e-8 and native[:,occ].min()>native[:,occ-1].max(),'Need integer occupations and positive gap')
if B:
    (w/'B').mkdir()
    print('B FFT buffer alone: %.2f GiB'%(16*n*n*a.fft*a.fft/2**30))
    run('B',[root/'bin/scheme_b',*[data(t)/f for t in ('GSC','weak') for f in ('hrs1_nao.csr','sr_nao.csr')],w/'GSC/dv.bin',','.join(map(str,widths)),occ,2,f'{nx}x{ny}',a.fft,w/'path',a.radius],env)
meta=dict(ticks=ticks,n=n,occ=occ,basis=basis,labels=labels,times=times,grid=[nx,ny],path=Path('KPT_BAND').is_file())
(w/'meta.json').write_text(json.dumps(meta,indent=2))
subprocess.run(['python3','-B',root/'tools/bands.py',w],check=True)
