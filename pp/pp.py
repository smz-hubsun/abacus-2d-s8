import argparse,json,re,shutil,sys,os,subprocess,hashlib
from pathlib import Path
HOME=Path(__file__).resolve().parent
def init(args,w):
    w.mkdir(parents=True)
    shutil.copy(HOME/'generate.sh',w)
    elements=[]
    for el in args.elements:
        if not re.fullmatch('[A-Z][a-z]?',el) or el in elements: raise ValueError(el)
        cfg=json.loads((args.recipes/(el+'.json')).read_text())
        if cfg['element']!=el: raise ValueError('element mismatch')
        elements.append(el)
        (w/(el+'.json')).write_text(json.dumps(cfg,indent=2)+'\n')
        for stage,key in [('atoms','primary'),('native_core','auxiliary')]:
            pot=cfg[key]
            if not re.fullmatch(r'[A-Za-z0-9|.:,=()\[\]+_-]+',pot): raise ValueError(pot)
            d=w/stage/el
            d.mkdir(parents=True)
            (d/(el+'.cell')).write_text(f"""%BLOCK LATTICE_CART
ang
6 0 0
0 6 0
0 0 6
%ENDBLOCK LATTICE_CART
%BLOCK POSITIONS_FRAC
{el} 0.5 0.5 0.5
%ENDBLOCK POSITIONS_FRAC
KPOINT_MP_GRID 1 1 1
%BLOCK SPECIES_POT
{el} {pot}
%ENDBLOCK SPECIES_POT
""")
            (d/(el+'.param')).write_text('task : SinglePoint\nxc_functional : PBE\ncut_off_energy : 600 eV\nwrite_otfg : true\nmax_scf_cycles : 6\n\niprint : 3\n')
    (w/'elements.txt').write_text(''.join(e+'\n' for e in elements))
def validate(w,e,c):
    if c['element']!=e: raise ValueError(e)
    vals=c['valence']
    counts=c['core_counts']
    core={str(i+l+1)+'spdf'[l]:2*(2*l+1) for l,n in enumerate(counts) for i in range(n)}
    val={label.lower():occ for l,idx,label,occ in vals}
    if len(val)!=len(vals) or not core or set(core)&set(val): raise ValueError('shell overlap or duplicate')
    for l,idx,label,occ in vals:
        if not 0<=l<=3 or idx<0 or label[-1].lower()!='spdf'[l] or not 0<occ<=2*(2*l+1): raise ValueError(label)
    for stage,spec,ref in [('atoms','primary',val),('native_core','auxiliary',core)]:
        d=w/stage/e
        log=(d/(e+'.castep')).read_text()
        for s in [log]+([(d/(e+'_OTF.usp')).read_text().split('END COMMENT')[0]] if stage=='atoms' else []):
            if not re.search(r'Element:\s*'+e+r'\s+Ionic charge:\s*[\d.]+\s+Level of theory:\s*PBE\s',s) or 'Atomic Solver: Koelling-Harmon' not in s:
                raise ValueError(f'{d}: require scalar Koelling-Harmon PBE')
            table=s.split('Reference Electronic Structure')[1].split('Pseudopotential Definition')[0]
            actual={k:float(v) for k,v in re.findall(r'\|\s+(\d[spdf])\s+([\d.]+)',table) if float(v)>0}
            if actual!=ref: raise ValueError((d,actual,ref))
            full=re.sub(r'\s*\|\s*\n\s*\|\s*','',s)
            if '"'+c[spec]+'"' not in full: raise ValueError(f'{d}: OTFG string mismatch')
        if 'Total time' not in log or list(d.glob('*.err')):
            err='\n'.join(f.read_text() for f in d.glob('*.err'))
            known=('ion_atom_pseudo_scf_test' in err and ('ion_atom_resolve_pseudo_cfg:' in err or 'ion_atom_ps_diag: DSYGV: not converged' in err))
            if e not in ('O','N','Mo','S') or stage!='native_core' or not known or os.getenv('ALLOW_CORE_EXPORT')!='1':
                raise ValueError(f'{d}: missing clean completion. Inspect *.err and run.log')
            print('WARNING: auxiliary pseudo test failed, only exported AE core used:',d)
            return err.splitlines()[0]
    return 'clean'

def process(w,convert):
    if not __debug__: raise RuntimeError('Disable Python -O / PYTHONOPTIMIZE')
    sys.path.insert(0,str(HOME/'tools'))
    from transfer import build
    from prepare_sphere_projectors import prepare,fingerprint
    import numpy as np
    import xml.etree.ElementTree as ET
    dest=w/'dual'
    if convert:
        if dest.exists(): raise FileExistsError(dest)
        dest=w/'dual.pending'
        dest.mkdir()
    hashes=[]
    for e in (w/'elements.txt').read_text().split():
        if not re.fullmatch('[A-Z][a-z]?',e): raise ValueError(e)
        if convert:
            c=json.loads((w/(e+'.json')).read_text())
            status=validate(w,e,c)
            data=build(w,c)
            data['auxiliary_status']=status
            (w/'radial'/e/'validation.json').write_text(json.dumps(data,indent=2)+'\n')
            prepare(w/'pseudo'/(e+'.upf'),dest)
        p=dest/(e+'.upf')
        f=dest/(e+'.upf.tb09')
        lines=f.read_text().splitlines()
        tag,fp,label,n,m,r=lines[0].split()
        if (tag,fp,label)!=('ABACUS_TB09_NC_SCALAR_V3',fingerprint(p.read_bytes()),e): raise ValueError(f)
        if ET.parse(p).find('PP_HEADER').get('element')!=e or len(lines)!=3+int(m)+int(r): raise ValueError(p)
        for a in [lines[3:3+int(m)],lines[3+int(m):]]:
            if not np.isfinite(np.loadtxt(a)).all(): raise ValueError(f)
        for q in (p,f): hashes.append(hashlib.sha256(q.read_bytes()).hexdigest()+'  '+q.name+'\n')
        print(e,'V3 OK',fp)
    if convert:
        (dest/'SHA256SUMS').write_text(''.join(hashes))
        dest.rename(w/'dual')
    elif (dest/'SHA256SUMS').read_text()!=''.join(hashes): raise ValueError('SHA256 mismatch')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['init','convert','run','check','list'])
    p.add_argument('elements',nargs='*')
    p.add_argument('--recipes',type=Path,default=HOME/'recipes')
    p.add_argument('--work',type=Path)
    args=p.parse_args()
    if args.action=='list':
        print(' '.join(sorted(f.stem for f in args.recipes.glob('*.json'))))
        sys.exit()
    if not args.work or bool(args.elements)!=(args.action in ['init','run']): p.error('Specify --work and elements only for init/run, --work alone for convert/check')
    w=args.work.resolve()
    if args.action in ['init','run']: init(args,w)
    if args.action=='run': subprocess.run(['bash',str(w/'generate.sh')],check=True)
    if args.action!='init': process(w,args.action!='check')
