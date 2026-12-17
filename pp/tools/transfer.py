"""Transfer native CASTEP NC OTFG operators and their paired atomic fields to ABACUS."""
from pathlib import Path
import io
import json
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np
from numpy.polynomial import Chebyshev
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.special import erf, spherical_jn

from prepare_dataset import prepare_atom
HA = 27.211386245988
ANG = 1.889726124626
def series(text, l, s):
    match = re.search(r"@target G%d\.S%d\s+@type xy\s+(.*?)^\s*&" % (l,s), text, re.M|re.S)
    arr = np.fromstring(match[1], sep=" ").reshape(-1,2)
    arr[0,0] = max(0,arr[0,0])
    return arr.T


def field(tag, name, a, **attrs):
    flat = np.asarray(a).ravel()
    node = ET.SubElement(tag,name,{"type":"real","size":str(flat.size),"columns":"4",**attrs})
    buf = io.StringIO()
    for i in range(0,flat.size,4):
        buf.write(" ".join("%.15e"%x for x in flat[i:i+4])+"\n")
    node.text="\n"+buf.getvalue()


def build(ROOT, recipe):
    el=recipe["element"]
    VALENCE={el:recipe["valence"]}
    ZVAL={el:sum(a[3] for a in VALENCE[el])}
    src = ROOT / "atoms" / el
    dst = ROOT / "radial" / el
    dst.mkdir(parents=True,exist_ok=True)
    out = ROOT/"pseudo"
    out.mkdir(exist_ok=True)
    text=(src/(el+"_OTF.usp")).read_text().splitlines()
    head=text.index("END COMMENT")
    header="\n".join(text[:head])
    shells=re.findall(r"\|\s+\d+\s+(\d+)\s+([-\d.]+)\s+([.\d]+)\s+\w+\s+1\s+\|",header)
    nproj=len(shells)
    assert nproj and "No charge augmentation" in header
    loc=int(re.search(r"\|\s+loc\s+(\d+)",header)[1])
    zz=int(text[head+2])
    assert zz==ZVAL[el] and text[head+3].split()[1]=="2"
    i=head+4
    j=next(x for x in range(i,len(text)) if text[x].strip().isdigit())
    rows=j-i
    local=np.fromstring(" ".join(text[i:j]),sep=" ")
    q=np.linspace(0,float(text[head+3].split()[0])/ANG,len(local))
    i=j
    groups={}
    dmat=np.zeros((nproj,nproj))
    betas=[]
    pws=[]
    ae_p=(src/(el+"_OTF.pwave")).read_text()
    b_p=(src/(el+"_OTF.beta")).read_text()
    residuals=[]
    for idx,(ch,en,rc) in enumerate(shells):
        l=int(ch)
        assert int(text[i])==l
        group=groups.setdefault(l,[])
        gr=len(group)
        group.append(idx)
        row=list(map(float,text[i+1].split()))
        assert len(row)==len(group)
        dmat[idx,group]=dmat[group,idx]=row
        f=np.fromstring(" ".join(text[i+2:i+2+rows]),sep=" ")
        i+=2+rows
        # CASTEP prepends the local-potential curve when it shares this angular momentum.
        slot=gr+int(l==loc)
        r,b=series(b_p,l,3+3*slot)
        qs=np.arange(1,len(q),4)
        bq=simpson(r*b*spherical_jn(l,q[qs,None]*r[None,:]),x=r,axis=1)
        native=f[qs]*ANG**1.5
        resid=np.linalg.norm(bq-native)/np.linalg.norm(native)
        assert resid<3e-5,(el,l,resid)
        residuals.append(float(resid))
        betas.append((r,b))
        x,ae=series(ae_p,l,2+3*slot)
        _,ps=series(ae_p,l,3+3*slot)
        pws.append((x,ae,ps))
    assert text[i].strip()=="1000"
    for line in text[i+1:i+1+nproj]:
        assert not any(map(float,line.split()))
    i+=1+nproj
    nrshort,nr=map(int,text[i].split())
    h=(nr+2)//3
    rn=np.fromstring(" ".join(text[i+1:i+1+h]),sep=" ")
    rn[0]=0.
    nk=nproj*(nproj+1)//2
    join=float(text[i+1+2*h+nk*((nrshort+2)//3)+1])
    cn=np.fromstring(" ".join(text[-h:]),sep=" ")
    assert len(cn)==len(rn)==nr
    # The ten-decimal native file stores 4*pi*r^2*rho. Fit the native smooth
    # core polynomial in r^2 before dividing near zero, where this rounds away.
    inside=(rn>.035*join)&(rn<=join)
    xx=(rn[inside]/join)**2
    poly=Chebyshev.fit(xx,cn[inside]/(4*np.pi*rn[inside]**2),9,domain=[0,1],w=xx)
    curve_err=np.max(abs(4*np.pi*rn[inside]**2*poly(xx)-cn[inside]))
    assert curve_err<3e-9,curve_err
    corepath=ROOT/"native_core"/el/(el+"_OTF.pwave")
    corewaves=corepath.read_text()
    # These are AE orbitals of the *same neutral atom*, requested as auxiliary
    # atomic outputs solely to expose all frozen shells in the CASTEP .pwave.
    log1=(src/(el+".castep")).read_text()
    log2=(corepath.parent/(el+".castep")).read_text()
    def energies(t):
        return {a:float(v) for a,v in re.findall(r"AE eigenvalue nl (\d+)\s*=\s*([-\d.]+)",t)}
    e1,e2=energies(log1),energies(log2)
    counts=recipe["core_counts"]
    sh=[(l,i,l+i+1,2*(2*l+1)) for l,num in enumerate(counts) for i in range(num)]
    dx=.008
    r=join*np.exp(np.arange(-1220,401)*dx)
    mid=r[r<min(w[0][-1] for w in pws)]
    # Include the precise tabulated join to remove interpolation error in tau at Rc.
    mid=np.unique(np.r_[mid,join*(1+np.r_[-.004,-.002,-.001,0.,.001,.002,.004])])
    rr=np.r_[mid,r[r>mid[-1]]]
    n_ae=np.zeros_like(rr)
    tau=np.zeros_like(rr)
    norm_errors=[]
    density_join=0.
    grad_join=0.
    for l,ord_,n,occ in sh:
        nl=str(n)+str(l)
        assert abs(e1[nl]-e2[nl])<2e-7
        a,u=series(corewaves,l,2+3*ord_)
        norm=simpson(u*u,x=a)
        norm_errors.append(abs(norm-1.))
        assert abs(norm-1)<1e-4
        # Eight decimal significant digit radial outputs; interpolate on their native mesh.
        w=CubicSpline(a,u)
        vj=w(join)/join
        density_join+=occ*vj**2/(4*np.pi)
        grad_join+=occ*2*vj*(w(join,1)-vj)/join/(4*np.pi)
        idx=rr<=a[-1];rp=rr[idx]
        v=w(rp)/rp; deriv=(w(rp,1)-v)/rp
        n_ae[idx]+=occ*v*v/(4*np.pi)
        tau[idx]+=occ*(deriv**2+l*(l+1)*(v/rp)**2)/(8*np.pi)
    # Apply the exact AE boundary value and first derivative. On Ag the
    # fixed-point .usp output has very few significant digits at this radius.
    y=cn[inside]/(4*np.pi*rn[inside]**2)
    b1=grad_join*join/2.
    base=density_join+b1*(xx-1.)
    vand=np.polynomial.chebyshev.chebvander(2*xx-1,7)
    coef=np.linalg.lstsq((xx*(xx-1.)**2)[:,None]*vand,xx*(y-base),rcond=None)[0]
    correction=Chebyshev(coef,domain=[0,1])
    def poly(v):return density_join+b1*(v-1.)+(v-1.)**2*correction(v)
    curve_err=np.max(abs(4*np.pi*rn[inside]**2*poly(xx)-cn[inside]))
    assert curve_err<3e-9,(el,curve_err)
    n_ps=n_ae.copy()
    n_ps[rr<=join]=poly((rr[rr<=join]/join)**2)
    sampled=CubicSpline(np.r_[0,rr],np.r_[n_ps[0],n_ps])
    # Validate against the .usp itself, including AE/sm continuity at the core join.
    ww=(rn>.01)&(rn<7)
    drho=np.max(abs(4*np.pi*rn[ww]**2*sampled(rn[ww])-cn[ww]))
    assert drho<5e-7,(el,drho)

    xml=ET.Element("UPF",{"version":"2.0.1"})
    inf=ET.SubElement(xml,"PP_INFO")
    inf.text="CASTEP OTFG scalar relativistic PBE norm-conserving potential. Native .usp and .beta radial form factors, explicit local Coulomb tail. Paired native AE and PS waves."
    step=len(r); vals=VALENCE[el]
    ET.SubElement(xml,"PP_HEADER",dict(generated="CASTEP OTFG",element=el,pseudo_type="NC",
        relativistic="scalar",is_ultrasoft="F",is_paw="F",is_coulomb="F",has_so="F",
        has_wfc="F",has_gipaw="F",core_correction="T",functional="PBE",z_valence=str(zz),
        total_psenergy="0.0",wfc_cutoff="0.0",rho_cutoff="0.0",l_max=str(max(groups)),
        l_local=str(loc),mesh_size=str(step),number_of_wfc=str(len(vals)),number_of_proj=str(nproj)))
    mesh=ET.SubElement(xml,"PP_MESH")
    field(mesh,"PP_R",r);field(mesh,"PP_RAB",r*dx)
    field(xml,"PP_NLCC",sampled(r))
    # The native regular reciprocal local potential has units of eV Angstrom^3.
    # Separate a Gaussian-screened Coulomb term to integrate only a rapidly decaying residual.
    fr=local*ANG**3/(4*np.pi*HA); alpha=1.2
    gsc=np.empty_like(q); gsc[0]=1/(4*alpha**2);gsc[1:]=-np.expm1(-(q[1:]/(2*alpha))**2)/q[1:]**2
    rem=(fr-zz*gsc)*q*q
    # Native G->infinity coefficient offers a unit and ionic-charge check.
    assert abs(fr[-1]*q[-1]**2-zz)<.01*zz
    edge=np.clip((q/q[-1]-.85)/.15,0.,1.)
    rem*=.5*(1+np.cos(np.pi*edge))
    vl=-(zz/r)*erf(alpha*r)
    near=r<16
    vl[near]+=(2/np.pi)*simpson(spherical_jn(0,r[near,None]*q)*rem,x=q,axis=1)
    field(xml,"PP_LOCAL",2*vl)
    non=ET.SubElement(xml,"PP_NONLOCAL")
    partcols=[mid]
    joins=[]
    for i,((ch,en,rc),(bx,b),(x,ae,ps)) in enumerate(zip(shells,betas,pws)):
        l=int(ch)
        # The radius in the printed table is rounded to 0.001 Bohr. The
        # generating code's actual projector radius is the nearest radial node.
        actual=float(bx[np.argmin(abs(bx-float(rc)))])
        assert abs(actual-float(rc))<.00055
        joins.append(actual)
        bp=np.zeros_like(r); good=r<=bx[-1];bp[good]=CubicSpline(bx,b)(r[good])
        # The nonlocal KB operator can extend to the radius of the local
        # potential even when a partial wave joins at a smaller radius (Ga d).
        last=np.flatnonzero(abs(b)>1e-13*max(abs(b)))[-1]
        support=float(bx[min(len(bx)-1,last+2)])
        icut=min(len(r),int(r.searchsorted(support))+3)
        support=float(r[icut-1]); bp[icut:]=0.
        field(non,"PP_BETA.%d"%(i+1),2*bp,index=str(i+1),angular_momentum=ch,
              cutoff_radius_index=str(icut),cutoff_radius=str(support),
              ultrasoft_cutoff_radius="0.0",label="CASTEP")
        partcols += [CubicSpline(x,ae)(mid),CubicSpline(x,ps)(mid)]
    field(non,"PP_DIJ",dmat/(2*HA))
    psgrp=ET.SubElement(xml,"PP_PSWFC");rho0=np.zeros_like(r)
    for k,(l,idx,label,occ) in enumerate(vals,1):
        x,ae,ps=pws[groups[l][idx]]
        u=np.zeros_like(r);keep=r<=x[-1];fit=CubicSpline(x,ps);u[keep]=fit(r[keep])
        # This extrapolation supplies the initial atomic charge only. Each SCF
        # rebuilds the valence density from the crystal orbitals.
        v,dv=ps[-1],float(fit(x[-1],1)); decay=max(.18,-dv/v)
        u[~keep]=v*np.exp(-decay*(r[~keep]-x[-1]))
        u/=np.sqrt(simpson(u*u,x=r));rho0+=occ*u*u
        field(psgrp,"PP_CHI.%d"%k,u,index=str(k),label=label,l=str(l),occupation=str(occ),n=label[0],
              pseudo_energy="0.0",cutoff_radius="0.0",ultrasoft_cutoff_radius="0.0")
    field(xml,"PP_RHOATOM",rho0)
    ET.indent(xml,space="  ")
    raw=ET.tostring(xml,encoding="utf-8")+b"\n"
    raw=re.sub(rb"<PP_HEADER ([^>]*)/>",lambda m:b"<PP_HEADER\n"+re.sub(rb' (?=[a-z_]+=")',b"\n",m[1].rstrip())+b"/>",raw)
    (out/(el+".upf")).write_bytes(raw)
    with (dst/"partial_waves.dat").open("w") as f:
        f.write("%d %d\n"%(len(mid),nproj))
        for shh,rj in zip(shells,joins): f.write("%s %.15e\n"%(shh[0],rj))
        np.savetxt(f,np.column_stack(partcols),fmt="%.15e")
    with (dst/"core_radial.dat").open("w") as f:
        f.write("# crossover_bohr %.15e\n"%join)
        np.savetxt(f,np.c_[rr,n_ae,n_ps,tau],fmt="%.15e")
    diag={"native_source":str(src),"frozen_shells":[f"{n}{'spdf'[l]}" for l,_,n,_ in sh],"core_charge":sum(t[3] for t in sh),
          "neutral_AE_eigenvalues_matched":True,"zval":zz,"l_channels":[int(s[0]) for s in shells],"smooth_core_join_bohr":join,
          "max_projector_Fourier_relative_error":max(residuals),"max_core_orbital_norm_error":max(norm_errors),
          "max_radial_core_density_difference_e_per_bohr":drho,"max_core_polynomial_error_e_per_bohr":curve_err}
    (dst/"validation.json").write_text(json.dumps(diag,indent=2)+"\n")
    prepare_atom(raw,dst,out,24)
    return diag

