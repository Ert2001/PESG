"""Supplemental PESG validation: independent inverse, 1M common sample, WGS84.
Run from repository root: python revision_2026_12_28/PESG_Validacao_Revisada.py
Frozen original records are not changed. See README.md for methods.
"""
from pathlib import Path
import sys,json,argparse,platform
import numpy as np
import pandas as pd
import scipy
from scipy.stats import qmc
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
# Original code is imported, never executed as main; override the fallback matrix.
sys.path.insert(0,str(ROOT))
import PESG_Validacao_1M as old
from historical import proj,berghaus,gringorten,PROJ_VERSION
K=old.K

def load_models():
    frozen=pd.read_csv(ROOT/'PESG4_Comparacao.csv')
    out=[]
    for _,r in frozen.iterrows():
        if not str(r.projecao).startswith(('V3 ·','V4 ·')): continue
        n=int(r.n)
        name=f'PESG {r.projecao[:2]}-{n}' + (' continuity-max' if 'continuidade' in r.projecao else '')
        out.append(dict(name=name,p=float(r.p),beta=float(r.beta),S=np.array(json.loads(r.curvas))))
    return out

def inverse(xy,m):
    S,p,beta=m['S'],m['p'],m['beta']
    xy=np.asarray(xy,float)
    rad=np.sum(xy*xy,axis=1)/2
    aa=np.rad2deg(np.arctan2(xy[:,0],xy[:,1]))
    aa=(aa-S[0,0])%360+S[0,0]
    i=np.clip(np.searchsorted(S[:,0],aa,side='right')-1,0,len(S)-1)
    W=old.widths(S); D0=W[i,0]; a0=np.deg2rad(S[i,0]); k=2*np.pi/np.deg2rad(D0)
    target=np.deg2rad(aa); ang=target.copy()
    g,gp=old.bump(rad)
    for _ in range(12):
        th=k*(ang-a0)
        ang-=(ang+beta*gp*np.sin(th)/k-target)/(1+beta*gp*np.cos(th))
    original=rad+beta*g*np.cos(k*(ang-a0))
    cum=np.c_[np.zeros(len(S)),np.cumsum((W[:,:-1]+W[:,1:])*0.5*np.diff(K),axis=1)]
    targetI=(original-1)*D0*(1-p)
    valid=np.isfinite(xy).all(axis=1)&(original>=-1e-12)&(targetI<=cum[i,-1]+1e-12)
    north=original>=1
    idx=np.clip(np.sum(targetI[:,None]>=cum[i],axis=1)-1,0,len(K)-2)
    d=np.diff(K)[idx]; w0=W[i,idx]; dw=W[i,idx+1]-w0
    goal=(targetI-cum[i,idx])/d
    # Monotone integral on each interval, strictly positive widths.
    left=np.zeros_like(rad); right=np.ones_like(rad)
    for _ in range(54):
        t=(left+right)*0.5
        f=w0*t+dw*(t**3-0.5*t**4)-goal
        left=np.where(f<0,t,left);right=np.where(f>=0,t,right)
    t=(left+right)*0.5; q=K[idx]+d*t
    omz=np.maximum(0,1-q)**(1/(1-p))
    z=np.where(north,1-omz,original-1)
    z=np.clip(z,-1,1)
    # Latitude is computed from the complementary polar distance, avoiding
    # cancellation in 1-z near the northern apex.
    lat=np.where(north,90-np.rad2deg(2*np.arcsin(np.sqrt(omz/2))),
                 -90+np.rad2deg(2*np.arcsin(np.sqrt(np.clip(original/2,0,1)))))
    w=omz**p
    rel=np.rad2deg(ang-a0)/D0
    u=np.where(north,0.5+(rel-0.5)/np.maximum(w,1e-300),rel)
    valid&=(u>=-1e-8)&(u<=1+1e-8)
    smooth=t*t*(3-2*t)
    seam=S[i,idx]*(1-smooth)+S[i,idx+1]*smooth
    width=w0+dw*smooth
    lon=np.where(north,seam+width*u,np.rad2deg(ang))
    lon=(lon+180)%360-180
    # At the exact poles all longitudes represent the same point.
    south_pole=rad<1e-28
    north_pole=north&(np.abs(targetI-cum[i,-1])<1e-12)&(np.abs(rel-0.5)<1e-10)
    pole=south_pole|north_pole
    valid=np.where(pole,np.isfinite(xy).all(axis=1),valid)
    lon=np.where(south_pole,0,np.where(north_pole,(S[i,-1]+W[i,-1]/2+180)%360-180,lon))
    lat=np.where(south_pole,-90,np.where(north_pole,90,lat))
    return np.where(valid,lon,np.nan),np.where(valid,lat,np.nan)

def auth_lat(la):
    return np.rad2deg(np.arcsin(np.clip(old.q_auth(np.deg2rad(la))/old.WGS84_QP,-1.,1.)))

def geod_lat(auth):
    target=old.WGS84_QP*np.sin(np.deg2rad(auth))
    l=np.full_like(target,-np.pi/2);r=np.full_like(target,np.pi/2)
    for _ in range(54):
        p=(l+r)/2
        f=old.q_auth(p)-target
        l=np.where(f<0,p,l);r=np.where(f>=0,p,r)
    return np.rad2deg((l+r)/2)

def fwd(m):
    return lambda l,t: old.forward_pesg(l,t,m['S'],m['p'],m['beta'])

def roundtrip(models,n):
    rng=np.random.default_rng(20261228)
    lo=rng.uniform(-180,180,n); la=np.rad2deg(np.arcsin(rng.uniform(-1,1,n)))
    rows=[]
    for m in models:
        for datum in ['sphere','WGS84']:
            lat=la if datum=='sphere' else geod_lat(la)
            xy=fwd(m)(lo,la if datum=='sphere' else auth_lat(lat))
            lo2,la2=inverse(xy,m)
            if datum=='WGS84': la2=geod_lat(la2)
            dl=(lo2-lo+180)%360-180
            laterr=np.abs(la2-lat);lonerr=np.abs(dl*np.cos(np.deg2rad(lat)))
            valid=np.isfinite(lo2)&np.isfinite(la2)
            combo=np.hypot(laterr,lonerr)
            rows.append(dict(projection=m['name'],datum=datum,n=n,valid=int(valid.sum()),
                max_lat_deg=np.nanmax(laterr),max_lon_coslat_deg=np.nanmax(lonerr),
                rms_local_deg=np.sqrt(np.nanmean(combo**2)),p95_local_deg=np.nanquantile(combo,.95),
                max_local_deg=np.nanmax(combo),over_1e_7_deg=int(np.sum((combo>1e-7)|~valid))))
    return pd.DataFrame(rows)

def seam_pesg(m,lo,la,margin):
    L=old.paths_at(np.sin(np.deg2rad(la)),m['S'],m['p'])
    d=np.min(np.abs((lo[:,None]-L+180)%360-180),axis=1)
    return d>margin # warp can have derivative jump also in southern band

def stencil(fn,lo,la,h,metric=None):
    a=(fn(lo+h,la)-fn(lo-h,la))/(2*np.deg2rad(h))
    b=(fn(lo,la+h)-fn(lo,la-h))/(2*np.deg2rad(h))
    if metric is None: a/=np.cos(np.deg2rad(la))[:,None]
    else: a/=metric[0][:,None]; b/=metric[1][:,None]
    return a,b

def evaluate(fn,lo,la,h,mask,metric=None,chunk=65536):
    # Two stencil sizes identify unresolved discontinuity crossings, not high
    # distortion itself. Apply one preregistered threshold to every projection.
    det=np.empty(len(lo)); shape=np.empty(len(lo)); stable=np.empty(len(lo),bool)
    for start in range(0,len(lo),chunk):
        sl=slice(start,start+chunk); l,t=lo[sl],la[sl]
        met=None if metric is None else (metric[0][sl],metric[1][sl])
        a,b=stencil(fn,l,t,h,met); a2,b2=stencil(fn,l,t,h/2,met)
        scale=np.sqrt(np.sum(a2*a2+b2*b2,axis=1))
        rel=np.sqrt(np.sum((a-a2)**2+(b-b2)**2,axis=1))/np.maximum(scale,1e-30)
        j=a[:,0]*b[:,1]-a[:,1]*b[:,0]
        tr=(a*a+b*b).sum(1)
        with np.errstate(divide='ignore',invalid='ignore'):
            q=np.arccosh(np.maximum(tr/(2*np.abs(j)),1))
        det[sl]=j; shape[sl]=q
        stable[sl]=np.isfinite(q)&np.isfinite(j)&(np.abs(j)>0)&(rel<1e-3)
    return det,shape,mask&stable

def metrics(name,datum,scope,det,q,keep,n,normalizer=None):
    j=det[keep];q=q[keep]; a=np.abs(j); scale=np.mean(a) if normalizer is None else normalizer
    ang=np.rad2deg(2*np.arcsin(np.tanh(q/2)))
    return dict(projection=name,datum=datum,scope=scope,n_generated=n,n_valid=len(j),
        j_mean_abs_global=scale,j_min=j.min(),j_max=j.max(),j_negative=int(np.sum(j<0)),
        area_rms_raw=np.sqrt(np.mean(np.log(a)**2)),
        area_rms_norm=np.sqrt(np.mean(np.log(a/scale)**2)),
        shape_rms=np.sqrt(np.mean(q*q)),angular_median_deg=np.median(ang),angular_p95_deg=np.quantile(ang,.95))

def benchmark(models,power):
    pts=qmc.Sobol(2,scramble=True,seed=831).random_base2(power)
    lo=360*pts[:,0]-180;lat=np.rad2deg(np.arcsin(2*pts[:,1]-1))
    h=1e-5; margin=25*h; n=len(lo)
    base=(np.abs(lat)>margin)&(np.abs(lat)<89.95)&(np.abs(lo)<180-margin)
    specs=[(m['name'],fwd(m),seam_pesg(m,lo,lat,margin)) for m in models]
    specs += [
       ('Goode Homolosine (PROJ IGH)',proj('+proj=igh'),np.abs(np.abs(lat)-40.7366667)>0.05),
       ('Collignon octahedral (PESG reference)',old.proj_collignon_octa,(lo%90>margin)&(lo%90<90-margin)),
       ('Equal Earth (PROJ)',proj('+proj=eqearth'),base),
       ('Mollweide (PROJ)',proj('+proj=moll'),base),
       ('Lambert azimuthal South (PROJ)',proj('+proj=laea +lat_0=-90'),base),
       ('Collignon pseudocylindrical (PROJ)',proj('+proj=collg'),base),
       ('Berghaus star 5 lobes (D3, south-centred)',berghaus,base),
       ('Gringorten square (D3 double-square)',gringorten,np.abs(lo)>margin),
       ('Winkel Tripel (PROJ)',proj('+proj=wintri'),base),
       ('Robinson (PROJ)',proj('+proj=robin'),base)]
    sph=[]
    for name,fn,mask in specs:
        print('sphere:',name,flush=True)
        sph.append((name,*evaluate(fn,lo,lat,h,base&mask)))
    common=np.logical_and.reduce([x[3] for x in sph])
    rows=[]
    for name,j,q,keep in sph:
        rows.append(metrics(name,'sphere','own_mask',j,q,keep,n))
        scale=np.mean(np.abs(j[common]))
        rows.append(metrics(name,'sphere','common_mask',j,q,common,n,scale))
        rows.append(metrics(name,'sphere','south_of_60S_common',j,q,common&(lat<=-60),n,scale))
    # Uniform ellipsoid area, not uniform geodetic sine. Same Sobol points.
    glat=geod_lat(lat); phi=np.deg2rad(glat)
    sp=np.sin(phi); cp=np.cos(phi)
    N=old.WGS84_A/np.sqrt(1-old.WGS84_E2*sp**2)
    M=old.WGS84_A*(1-old.WGS84_E2)/(1-old.WGS84_E2*sp**2)**1.5
    wgs=[]
    for m in models:
        print('WGS84:',m['name'],flush=True)
        f=fwd(m)
        fn=lambda l,t:old.WGS84_RQ*f(l,auth_lat(t))
        mask=base&(np.abs(glat)<89.95)&(np.abs(glat)>margin)&seam_pesg(m,lo,lat,margin)
        wgs.append((m['name'],*evaluate(fn,lo,glat,h,mask,(N*cp,M))))
    common=np.logical_and.reduce([x[3] for x in wgs])
    for name,j,q,keep in wgs:
        rows.append(metrics(name,'WGS84','own_mask',j,q,keep,n))
        scale=np.mean(np.abs(j[common]))
        rows.append(metrics(name,'WGS84','common_mask',j,q,common,n,scale))
        rows.append(metrics(name,'WGS84','south_of_60S_common',j,q,common&(glat<=-60),n,scale))
    return pd.DataFrame(rows)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--power',type=int,default=20)
    ap.add_argument('--roundtrip-n',type=int,default=100000);ap.add_argument('--out',type=Path,default=HERE)
    args=ap.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    m=load_models()
    assert all(np.all(old.widths(x['S'])>0) for x in m)
    rt=roundtrip(m,args.roundtrip_n)
    rt.to_csv(args.out/'PESG_Inversa.csv',index=False,float_format='%.12g')
    print(rt.to_string(index=False),flush=True)
    assert (rt.valid==args.roundtrip_n).all() and (rt.over_1e_7_deg==0).all(), 'Round-trip test failed'
    df=benchmark(m,args.power)
    df.to_csv(args.out/'PESG_Comparacao_Revisada.csv',index=False,float_format='%.12g')
    meta=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,PROJ=PROJ_VERSION,
              seed_sobol=831,sobol_power=args.power,seed_roundtrip=20261228,roundtrip_n=args.roundtrip_n,
              eps_deg=1e-5,stability_threshold=1e-3,authalic_radius_m=old.WGS84_RQ)
    (args.out/'run_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__':main()
