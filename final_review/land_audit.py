"""PESG frozen seam audit with Natural Earth v5.1.2. Requires numpy, pandas, scipy, libgeos_c >=3.12.
Run from repository root: python final_review/land_audit.py --land /path/ne_50m_land.geojson
Original frozen comparison is not overwritten. Outputs land_cuts.csv and land_metadata.json.
"""
import argparse, ctypes as C, ctypes.util, hashlib, json, pathlib, sys
import numpy as np
import pandas as pd
from scipy.stats import qmc
ROOT=pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
import PESG_Validacao_1M as old
PIN="e874b27a51d146452be360cafb3cc50c86001074a67d534113e6534682f9826b"
URL="https://raw.githubusercontent.com/nvkelso/natural-earth-vector/f1890d9f152c896d250a77557a5751a93d494776/geojson/ne_50m_land.geojson"
P=C.c_void_p
G=C.CDLL(ctypes.util.find_library("geos_c"))
def bind(name, args, ret):
    f=getattr(G,name); f.argtypes=args;f.restype=ret;return f
ctx=bind("GEOS_init_r",[],P)()
read=bind("GEOSGeoJSONReader_readGeometry_r",[P,P,C.c_char_p],P)
reader=bind("GEOSGeoJSONReader_create_r",[P],P)(ctx)
valid=bind("GEOSMakeValid_r",[P,P],P)
union=bind("GEOSUnaryUnion_r",[P,P],P)
prepare=bind("GEOSPrepare_r",[P,P],P)
contains=bind("GEOSPreparedContainsXY_r",[P,P,C.c_double,C.c_double],C.c_byte)
version=bind("GEOSversion",[],C.c_char_p)().decode()
def mask_land(path):
    data=path.read_bytes()
    assert hashlib.sha256(data).hexdigest()==PIN,"Unexpected Natural Earth bytes"
    geom=read(ctx,reader,data);assert geom
    checked=valid(ctx,geom);assert checked
    land=union(ctx,checked); assert land
    prepared=prepare(ctx,land);assert prepared
    def mask(lon,lat):
        lon=(lon+180)%360-180
        vals=np.fromiter((contains(ctx,prepared,x,y) for x,y in zip(lon.ravel(),lat.ravel())),dtype=np.int8,count=lon.size)
        assert np.all((vals==0)|(vals==1)),"GEOS contains failure"
        return vals.reshape(lon.shape)==1
    return mask
def seams(m,lat):return old.paths_at(np.sin(np.deg2rad(lat)),m['S'],m['p'])
def sphere_xyz(lon,lat):
    l,t=np.deg2rad(lon),np.deg2rad(lat[:,None])
    return np.stack((np.cos(t)*np.cos(l),np.cos(t)*np.sin(l),np.broadcast_to(np.sin(t),l.shape)),axis=-1)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--land',type=pathlib.Path,required=True);ap.add_argument('--out',type=pathlib.Path,default=ROOT/'final_review');args=ap.parse_args();args.out.mkdir(exist_ok=True,parents=True)
    land=mask_land(args.land)
    rows=[]; anti=[]
    frozen=pd.read_csv(ROOT/'PESG4_Comparacao.csv')
    for _,r in frozen.iterrows():
        m=dict(S=np.array(json.loads(r.curvas)),p=float(r.p),beta=float(r.beta));name=r.projecao
        for step in [.05,.025,.01,.005,.0025]:
            edges=np.linspace(0,90,round(90/step)+1);mid=(edges[:-1]+edges[1:])/2
            lo=seams(m,edges);v=sphere_xyz(lo,edges)
            a,b=v[:-1],v[1:]
            length=6371*np.arctan2(np.linalg.norm(np.cross(a,b),axis=-1),np.sum(a*b,axis=-1))
            hit=land(seams(m,mid),np.broadcast_to(mid[:,None],length.shape))
            for i,(x,y) in enumerate(zip((length*hit).sum(0),length.sum(0))):
                rows.append(dict(model=name,step_deg=step,seam=i+1,land_km=x,total_km=y))
            print(name,step,round((length*hit).sum(),3),flush=True)
    pd.DataFrame(rows).to_csv(args.out/'land_cuts.csv',index=False,float_format='%.12g')
    # Independent, versioned Antarctic land sampling; all PESG variants agree here.
    pts=qmc.Sobol(2,scramble=True,seed=832).random_base2(20)
    lon=pts[:,0]*360-180;lat=np.rad2deg(np.arcsin(-1+(1-np.sin(np.pi/3))*pts[:,1]))
    hit=land(lon,lat);z=np.sin(np.deg2rad(lat[hit]))
    shape=np.log(2/(1-z)) # Lambert south singular-value ratio, z negative
    ang=np.rad2deg(2*np.arcsin(np.tanh(shape/2)))
    metadata={'source_url':URL,'sha256':PIN,'release':'v5.1.2','geos':version,'radius_km':6371,'method':'GEOS strict polygon interior at segment midpoint, spherical great-circle length between seam samples; northern hemisphere only; lake subtraction not applied; coastal sampling convergence not a formal error bound','antartic_sobol_generated':len(pts),'antartic_land_valid':int(hit.sum()),'antartic_shape_rms':float(np.sqrt(np.mean(shape**2))),'antartic_angular_median_deg':float(np.median(ang)),'antartic_angular_p95_deg':float(np.quantile(ang,.95))}
    (args.out/'land_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
if __name__=='__main__':main()
