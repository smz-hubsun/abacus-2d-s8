"""Only validate and plot spectra. B assembly and rediagonalization run in C."""
import sys,json
from pathlib import Path
from abacus_io import read_csr,RY,require,hermitian
import numpy as np
from scipy.linalg import eigvalsh
w=Path(sys.argv[1])
meta=json.loads((w/'meta.json').read_text())
o=meta['occ'];n=meta['n'];q=np.loadtxt(w/'path',ndmin=2)
report={}
def eig(h,s,k):
    def mat(block):
        a=np.zeros((n,n),complex)
        for r,b in block.items():a[b.row,b.col]+=np.exp(2j*np.pi*np.dot(r,k))*b.data
        return hermitian(a)
    return eigvalsh(mat(h)*RY,mat(s))
def stats(e):
    v=e[:,o-1];c=e[:,o]
    return dict(gap_eV=float(c.min()-v.max()),VBM_eV=float(v.max()),VBM_row=int(v.argmax()+1),CBM_row=int(c.argmin()+1))
for name in meta['times']:
    d=w/name
    if name=='B':
        e=np.loadtxt(d/'direct.dat',ndmin=2)[:len(q)]
        require(np.allclose(e[:,:3],q),'B path')
        e=e[:,3:]
        r=np.loadtxt(d/'reload_target.dat',ndmin=2)[:len(q),3:]
        extra=dict(reload_edge_max_eV=float(abs(e[:,o-1:o+1]-r[:,o-1:o+1]).max()))
        if extra['reload_edge_max_eV']>.005:print('WARNING: B real-space error >5 meV. Check FFT grid and cutoff.')
    else:
        p=d/'OUT.test'
        def load(f):
            c,b=read_csr(p/f,meta['basis'])
            return c,{r:x.tocoo() for r,x in b.items()}
        c,h=load('hrs1_nao.csr');c2,s=load('sr_nao.csr')
        require(c.same(c2) and c.n==n,'cell mismatch')
        native=np.loadtxt(p/'band.txt',ndmin=2)[:,2:]
        ks=np.loadtxt(p/'KPT.info',skiprows=3,ndmin=2)[:,1:4]
        grid=np.array([*meta['grid'],1])
        ks=np.rint(ks*grid)/grid
        en=np.array([eig(h,s,k) for k in ks])
        error=float(abs(native-en[:,:native.shape[1]]).max())
        require(error<1e-4,'native H/S vs band mismatch '+str(error))
        extra=dict(native_gap_eV=stats(native)['gap_eV'],native_max_error_eV=error)
        e=np.array([eig(h,s,k) for k in q])
    require(e.shape==(len(q),n) and np.isfinite(e).all(),'invalid energies')
    report[name]={**stats(e),**extra}
    print(name,report[name])
    np.savetxt(d/'bands.csv',np.c_[q,e],delimiter=',',header='kx,ky,kz,'+','.join(f'E{i+1}_eV' for i in range(n)),comments='')
    if meta['path']:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        x=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0)@np.linalg.inv(c.lattice).T,axis=1))]
        fig,ax=plt.subplots(figsize=(7,5))
        for arr,color in [(e[:,max(0,o-6):o],'#286197'),(e[:,o:o+6],'#bb4329')]:
            ax.plot(x,arr-report[name]['VBM_eV'],color=color,lw=1.25)
        ax.set(title=f"{name}    Gap on path {report[name]['gap_eV']:.4f} eV",ylabel='E − VBM (eV)',xlabel='Path in KPT_BAND',xlim=(0,x[-1]),ylim=(-5,report[name]['gap_eV']+4))
        ax.axhline(0,c='grey',ls=':',lw=.8)
        ticks=meta.get('ticks',[])
        ax.set_xticks([x[i] for i,z in ticks],['Γ' if z.lower()=='gamma' else z for i,z in ticks])
        ax.grid(axis='x',color='#dddddd')
        fig.tight_layout();fig.savefig(d/'bands.png',dpi=160);plt.close(fig)
(w/'results.json').write_text(json.dumps(report,indent=2))
print('PASS',w)
