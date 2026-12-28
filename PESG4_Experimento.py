"""PESG V4: curved cut lines with a spherical equal-area mapping.
Reproduce with Python 3, numpy, scipy, pandas, shapely, matplotlib; Natural Earth 1:50m
(data/land.geojson, countries.geojson, lakes.geojson) and PESG3_Comparacao.csv.
"""
import numpy as np, pandas as pd, json, sys
from pathlib import Path
from urllib.request import urlretrieve
from scipy.stats import qmc
from numpy.polynomial.legendre import leggauss
from shapely import make_valid, union_all, prepare, contains_xy
from shapely.geometry import shape,box,Polygon as ShPolygon
from shapely.affinity import translate
from shapely.geometry.polygon import orient
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import PathPatch,Polygon
from matplotlib.path import Path as MPath
from matplotlib import patheffects
PAPER='#f6f2e6';SEA='#a5ccd8';INK='#233e4a';GOLD='#b47c2f'
for k in ['land','countries','lakes']:
 p=Path('data')/(k+'.geojson');p.parent.mkdir(exist_ok=True)
 if not p.exists():urlretrieve('https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_'+('admin_0_countries' if k=='countries' else k)+'.geojson',p)
def load(k):return json.load(open('data/'+k+'.geojson'))['features']
def polys(g):
 if g.is_empty:return
 if g.geom_type=='Polygon':yield g
 elif hasattr(g,'geoms'):
  for x in g.geoms:yield from polys(x)
land=union_all([make_valid(shape(x['geometry'])) for x in load('land')]);prepare(land)
K=np.array([0,.065,.15,.26,.40,.58,.78,1.])
def bases(q):
 q=np.clip(q,0,1);i=np.clip(np.searchsorted(K,q,side='right')-1,0,len(K)-2);d=np.diff(K)[i];t=(q-K[i])/d
 # cubic smoothstep interpolation and exact integral from 0.
 F=t*t*(3-2*t);Fp=6*t*(1-t)/d;J=t**3-.5*t**4
 return i,t,d,F,Fp,J
def get_mats(q):
 q=np.asarray(q);i,t,d,F,Fp,J=bases(q);N=len(q);M=np.zeros((N,len(K)));D=M.copy();I=M.copy();idx=np.arange(N)
 M[idx,i]=1-F;M[idx,i+1]=F;D[idx,i]=-Fp;D[idx,i+1]=Fp
 for j in range(len(K)-1):
  mask=i>j;I[mask,j]+=np.diff(K)[j]/2;I[mask,j+1]+=np.diff(K)[j]/2
 I[idx,i]+=d*(t-J);I[idx,i+1]+=d*J
 return M,D,I
def widths(S):return np.diff(np.concatenate([S,S[...,0:1,:]+360],axis=-2),axis=-2)
def qof(z,p):return 1-np.maximum(0,1-z)**(1-p)
def oldrow(name):
 r=pd.read_csv('PESG3_Comparacao.csv').query('projecao==@name').iloc[0];s=np.array([float(x) for x in r.cortes_graus.split(';')]);s=s[0]+(s-s[0])%360
 return dict(n=len(s),p=float(r.p),beta=float(r.beta),S=np.repeat(s[:,None],len(K),axis=1))
base6=oldrow('PESG V3 compromisso');base12=oldrow('PESG V3 menor forma');base4=oldrow('PESG V3 menor corte')
# Search uses sampled coastal masks and quadrature with exact analytic Jacobian.
latc=np.arange(.1,90,.2);lonc=np.arange(0,360,.25);ll,tt=np.meshgrid((lonc+180)%360-180,latc,indexing='ij');mask=contains_xy(land,ll,tt)
z0,w0=leggauss(64);Z=(z0+1)/2;ZW=w0/2;U, UW=leggauss(16);U=(U+1)/2;UW=UW/2
south=np.sum(ZW*np.log(2/(1+Z))**2);R=6371
def setup(p):
 M,Q,I=get_mats(qof(Z,p));Lm,Lq,_=get_mats(qof(np.sin(np.deg2rad(latc)),p));return M,Q,I,Lm,Lq
def evalbatch(S,p,cache):
 M,Q,I,Lm,Lq=cache;D=widths(S);D0=np.deg2rad(D[...,0]);d=np.deg2rad(D@M.T);dq=np.deg2rad(D@Q.T);lq=np.deg2rad(S@Q.T);inte=np.deg2rad(D@I.T)
 w=(1-Z)**p;co=np.sqrt(1-Z*Z);r=np.sqrt(2+2*inte/(D0[...,None]*(1-p)))
 a=r*D0[...,None]*w/(d*co);b=1/a
 # At constant geographical longitude u_z=-(L_z+u*D_z)/D.
 c=r[...,None]*D0[...,None,None]*co[None,None,:,None]*(-p*(1-Z)[None,None,:,None]**(p-1)*(U-.5)-(1-p)*(lq[...,None]+dq[...,None]*U)/d[...,None])
 logq=np.arccosh(np.maximum((a[...,None]**2+b[...,None]**2+c*c)/2,1))
 form=np.sqrt(.5*south+.5*np.sum((logq**2)*(d[...,None]/(2*np.pi))*ZW[None,None,:,None]*UW,axis=(1,2,3)))
 l=S@Lm.T;lqt=S@Lq.T;latrad=np.deg2rad(latc);z=np.sin(latrad)
 dl=np.deg2rad(lqt)*(1-p)*(1-z)**(-p)*np.cos(latrad)
 seg=R*np.deg2rad(.2)*np.sqrt(1+(np.cos(latrad)*dl)**2)
 m=mask[np.rint(l*4).astype(int)%1440,np.arange(len(latc))]
 return form,(seg*m).sum(axis=(1,2))
def search(base,weight,seed):
 p=base['p'];S=base['S'].copy();n=len(S);C=setup(p);rng=np.random.default_rng(seed);count=0
 def scores(arr):
  nonlocal count
  D=widths(arr);valid=(D.min(axis=(1,2))>=max(7,360/n*.24))&(D.max(axis=(1,2))<=360/n*2.4)
  f,c=evalbatch(arr,p,C);count+=len(arr);return np.where(valid,f+weight*c/10000,np.inf),f,c
 val,ff,cc=scores(S[None]);val=val[0];ff=ff[0];cc=cc[0]
 for span in [16,8,4,2,1]:
  for _ in range(2):
   for j,k in rng.permutation(np.array([(j,k) for j in range(n) for k in range(len(K)-1)])):
    opts=np.repeat(S[None],5,axis=0);opts[:,j,k]+=np.array([-2,-1,0,1,2])*span
    # Last latitude is high Arctic; keep final seam longitude equal to preceding knot.
    if k==len(K)-2:opts[:,j,-1]=opts[:,j,k]
    sc,fs,cs=scores(opts);idx=sc.argmin()
    if sc[idx]<val-1e-10:S=opts[idx];val=sc[idx];ff=fs[idx];cc=cs[idx]
   # Shift entire seam without altering curvature.
   for j in rng.permutation(n):
    opts=np.repeat(S[None],5,axis=0);opts[:,j,:]+=np.array([-2,-1,0,1,2])[:,None]*span
    sc,fs,cs=scores(opts);idx=sc.argmin()
    if sc[idx]<val-1e-10:S=opts[idx];val=sc[idx];ff=fs[idx];cc=cs[idx]
  print('search',n,weight,span,round(ff,4),round(cc),flush=True)
 return dict(n=n,p=p,beta=0.,S=S,weight=weight,search_shape=ff,search_cuts=cc,tests=count)
def bump(S):
 x=(S-1)/.65;v=np.maximum(0,1-x*x);return v**3,-6*x*v*v/.65
def paths_at(z,S,p):
 q=qof(np.clip(z,0,1),p);M,_,_=get_mats(q.ravel());return (S@M.T).T.reshape(np.shape(z)+(len(S),))
def forward(lon,lat,m,face=None,rotation=0):
 S=m['S'];p=m['p'];beta=m['beta'];lon,lat=np.broadcast_arrays(lon,lat);sh=lon.shape;lo=lon.ravel();z=np.sin(np.deg2rad(lat.ravel()));q=qof(np.maximum(0,z),p);idx,t,d,F,Fp,J=bases(q)
 # vectorized per-point seam lookup; smoothstep lies in convex hull of neighboring knot widths.
 L=S[:,idx].T*(1-F[:,None])+S[:,idx+1].T*F[:,None]
 if face is None:
  lo=(lo-L[:,0])%360+L[:,0];i=np.sum(lo[:,None]>=L,axis=1)-1;i=np.clip(i,0,len(S)-1)
 else:i=np.full(len(lo),face,dtype=int)
 W=widths(S)
 l=L[np.arange(len(lo)),i];D=W[i,idx]*(1-F)+W[i,idx+1]*F;D0=W[i,0]
 u=np.clip((lo-l)/D,0,1);w=np.maximum(0,1-z)**p
 # Integrate D(q) analytically: each smoothstep segment uses t^3-t^4/2.
 Cum=np.c_[np.zeros(len(S)),np.cumsum((W[:,:-1]+W[:,1:])/2*np.diff(K),axis=1)]
 inte=Cum[i,idx]+d*(W[i,idx]*t+(W[i,idx+1]-W[i,idx])*J)
 rad=np.where(z<0,1+z,1+inte/(D0*(1-p)))
 angle=np.deg2rad(S[i,0]+D0*np.where(z<0,u,.5+w*(u-.5)))
 if beta:
  old=rad.copy();k=2*np.pi/np.deg2rad(D0);ang=k*(angle-np.deg2rad(S[i,0]));c=np.cos(ang)
  for _ in range(9):
   g,gp=bump(rad);rad-=(rad+beta*g*c-old)/(1+beta*gp*c)
  g,gp=bump(rad);angle+=beta*gp*np.sin(ang)/k
 r=np.sqrt(np.maximum(0,2*rad));angle-=np.deg2rad(rotation)
 return np.stack([r*np.sin(angle),r*np.cos(angle)],axis=-1).reshape(sh+(2,))
def uniform(m,seed,anti=False):
 a=qmc.Sobol(2,scramble=True,seed=seed).random_base2(m);lo=360*a[:,0]-180;z=-1+(1-np.sin(np.pi/3))*a[:,1] if anti else 2*a[:,1]-1;la=np.degrees(np.arcsin(z))
 if anti:
  keep=contains_xy(land,lo,la);lo=lo[keep];la=la[keep]
 return lo,la
def measure(m,pts):
 lo,la=pts;e=1e-5;rad=np.deg2rad(e);fn=lambda l,t:forward(l,t,m)
 A=(fn(lo+e,la)-fn(lo-e,la))/(2*rad*np.cos(np.deg2rad(la))[:,None]);B=(fn(lo,la+e)-fn(lo,la-e))/(2*rad)
 z=np.sin(np.deg2rad(la));L=paths_at(z,m['S'],m['p'])
 dist=np.min(np.abs((lo[:,None]-L+180)%360-180),axis=1);keep=((la<0)|(dist>e*20))&(abs(la)>e*20)
 A=A[keep];B=B[keep];det=A[:,0]*B[:,1]-A[:,1]*B[:,0];tr=(A*A+B*B).sum(1);q=np.arccosh(np.maximum(tr/(2*np.abs(det)),1));angle=np.degrees(2*np.arcsin(np.tanh(q/2)))
 return dict(area_rms=np.sqrt(np.mean(np.log(abs(det))**2)),forma_rms=np.sqrt(np.mean(q*q)),angulo_med=np.median(angle),angulo_p95=np.quantile(angle,.95),area_media=np.mean(abs(det)),jac_min=det.min(),amostras=len(det))
def cut_exact(m,step=.05):
 la=np.arange(step/2,90,step);z=np.sin(np.deg2rad(la));M,Q,_=get_mats(qof(z,m['p']));L=m['S']@M.T;Lq=m['S']@Q.T
 lat=np.deg2rad(la);dldlat=np.deg2rad(Lq)*(1-m['p'])*(1-z)**(-m['p'])*np.cos(lat)
 seg=R*np.deg2rad(step)*np.sqrt(1+(np.cos(lat)*dldlat)**2)
 hit=contains_xy(land,(L+180)%360-180,np.broadcast_to(la,L.shape))
 return float(np.sum(seg*hit)),float(np.sum(seg)),np.sum(seg*hit,axis=1)
if __name__=='__main__':
 if '--render-only' not in sys.argv:
  allm=[]
  for b in [base6,base12,base4]:
   for w in [.10,.30,.65]:allm.append(search(b,w,5400+b['n']*10+int(w*100)))
  # Optional warp and p fixed at baseline; evaluate each curve under three equator warps.
  small=uniform(14,934);rows=[]
  for i,m in enumerate(allm):
   c,total,per=cut_exact(m)
   for beta in [-.04,0,.04]:
    mm=dict(m,beta=beta);g=measure(mm,small)
    rows.append(dict(id=i,n=m['n'],p=m['p'],beta=beta,weight=m['weight'],tests=m['tests'],cortes_km=c,extensao_cortes_km=total,forma_busca=m['search_shape'],**g,curvas=json.dumps(m['S'].tolist()),custo=g['forma_rms']+.10*c/10000+.016*(m['n']-4)))
  pd.DataFrame(rows).to_csv('PESG4_Finalistas.csv',index=False)
 else:rows=pd.read_csv('PESG4_Finalistas.csv').to_dict('records')
 f=pd.DataFrame(rows);print(f.sort_values('custo')[['id','n','beta','weight','cortes_km','forma_rms','custo']].to_string(index=False),flush=True)
 def fromrow(r):return dict(S=np.array(json.loads(r.curvas)),n=int(r.n),p=float(r.p),beta=float(r.beta))
 # Main variants: same n for V3 comparison; one balanced and one continuity-first.
 selections=[('V3 · 6 pontas',base6),('V3 · 12 pontas',base12)]
 for n in [6,12,4]:
  sub=f[f.n==n];r=sub.sort_values('custo').iloc[0];selections.append((f'V4 · {n} pontas',fromrow(r)))
 r=f.sort_values(['cortes_km','forma_rms']).iloc[0]
 if not any(np.array_equal(x['S'],fromrow(r)['S']) and x['beta']==r.beta for _,x in selections):selections.append(('V4 · continuidade máxima',fromrow(r)))
 G=uniform(17,831);A=uniform(16,832,True);report=[]
 for name,m in selections:
  c,total,per=cut_exact(m);g=measure(m,G);a=measure(m,A)
  report.append(dict(projecao=name,n=m['n'],p=m['p'],beta=m['beta'],cortes_km=c,extensao_cortes_km=total,**{'global_'+k:v for k,v in g.items()},**{'antartida_'+k:v for k,v in a.items()},curvas=json.dumps(m['S'].tolist()),cortes_por_curva=json.dumps(per.tolist())))
 df=pd.DataFrame(report);df.to_csv('PESG4_Comparacao.csv',index=False);print(df.drop(columns=['curvas','cortes_por_curva']).to_string(index=False),flush=True)
# All rendering is derived from the same forward transform and clipped Natural Earth features.
palette={'Africa':'#e5d5a6','Asia':'#d5d9b3','Europe':'#c7d7b7','North America':'#d0dbba','South America':'#b9d3b0','Oceania':'#e6d3a7','Antarctica':'#fbfaf2'}
def prep(key):
 res=[]
 for f in load(key):
  for pg in polys(make_valid(shape(f['geometry']))):
   for shift in (-360,0,360,720):
    g=translate(pg,xoff=shift) if shift else pg
    if g.bounds[2]>=-180 and g.bounds[0]<=900:res.append((g,f['properties']))
 return res
def draw_map(ax,m,data,labels=True):
 S=m['S'];n=len(S);rot=(S[0,0]+S[1,0])/2;F=lambda lo,la,i=None:forward(lo,la,m,i,rot)
 la=np.linspace(0,90,601);left=paths_at(np.sin(np.deg2rad(la)),S,m['p']);right=np.c_[left[:,1:],left[:,:1]+360]
 outline=[]
 for i in range(n):
  outline.extend(F(left[:,i],la,i));outline.extend(F(right[::-1,i],la[::-1],i))
 ax.add_patch(Polygon(outline,facecolor=SEA,edgecolor=INK,lw=1,zorder=0))
 clips=[]
 for i in range(n):
  st,en=left[0,i],right[0,i]
  clips.append((i,box(st,-90,en,0)))
  coords=np.r_[np.c_[left[:,i],la],np.c_[right[::-1,i],la[::-1]]]
  clips.append((i,ShPolygon(coords)))
 for key in ['land','countries','lakes']:
  patches=[];colors=[]
  for i,clip in clips:
   a,b,c,d=clip.bounds
   for geom,pr in data[key]:
    x0,y0,x1,y1=geom.bounds
    if x1<a or x0>c or y1<b or y0>d:continue
    for pg in polys(geom.intersection(clip)):
     if pg.area<.0006:continue
     pg=orient(pg,sign=1);vert=[];codes=[]
     for ring in [pg.exterior,*pg.interiors]:
      xy=np.asarray(ring.segmentize(.32).coords);zz=F(xy[:,0],xy[:,1],i)
      vert.extend(zz);codes.extend([MPath.MOVETO]+[MPath.LINETO]*(len(zz)-2)+[MPath.CLOSEPOLY])
     patches.append(PathPatch(MPath(vert,codes)));colors.append(SEA if key=='lakes' else palette.get(pr.get('CONTINENT'),'#d5dabc'))
  ax.add_collection(PatchCollection(patches,facecolors=colors,edgecolors='#7d9285' if key=='countries' else 'none',linewidths=.17 if labels else .085,zorder={'land':1,'countries':2,'lakes':3}[key]))
 for lt in [-80,-60,-30,0,30,60]:
  se=paths_at(np.array([np.sin(np.deg2rad(lt))]),S,m['p'])[0];end=np.r_[se[1:],se[0]+360]
  for i in range(n):
   xy=F(np.linspace(se[i],end[i],160),lt,i);ax.plot(*xy.T,color=GOLD if lt==0 else '#597f8a',lw=1.0 if lt==0 else .44,alpha=.95 if lt==0 else .62,zorder=4)
 # Geographic meridians, split at the actual curved sector.
 lats=np.linspace(-90,90,901);se=paths_at(np.sin(np.deg2rad(lats)),S,m['p']);end=np.c_[se[:,1:],se[:,:1]+360]
 for lon in np.arange(0,360,30):
  lo=(lon-se[:,0])%360+se[:,0]
  for i in range(n):
   keep=(lo>=se[:,i])&(lo<=end[:,i]);xy=F(lo,lats,i);xy[~keep]=np.nan;ax.plot(*xy.T,color='#597f8a',lw=.38,alpha=.6,zorder=4)
 ax.add_patch(Polygon(outline,facecolor='none',edgecolor=INK,lw=.95,zorder=5))
 for i in range(n):
  pt=F((left[-1,i]+right[-1,i])/2,90,i)
  if labels: ax.annotate('90° N',pt,xytext=pt/np.linalg.norm(pt)*9,textcoords='offset points',color=INK,ha='center',va='center',fontsize=7.0,fontweight='bold')
 ax.scatter(0,0,s=16 if labels else 5,c=GOLD,edgecolors=INK,lw=.3,zorder=8)
 if labels:
  for ln,lt,lab in [(-100,38,'AMÉRICA\nDO NORTE'),(-60,-13,'AMÉRICA\nDO SUL'),(23,7,'ÁFRICA'),(16,50,'EUROPA'),(90,43,'ÁSIA'),(135,-25,'AUSTRÁLIA'),(0,-90,'POLO SUL')]:
   pt=F(ln,lt);ax.annotate(lab,pt,xytext=(0,7) if lt==-90 else (0,0),textcoords='offset points',ha='center',va='center',fontsize=8 if n<=6 else 7,color=INK,zorder=8,path_effects=[patheffects.withStroke(linewidth=2,foreground=PAPER)])
 lim=np.max(np.linalg.norm(outline,axis=1))*1.10;ax.set(xlim=(-lim,lim),ylim=(-lim,lim),aspect='equal');ax.axis('off')
def km(x):return f'{x:,.0f}'.replace(',','.')
def form(x):return f'{x:.3f}'.replace('.',',')
if __name__=='__main__':
 data={k:prep(k) for k in ['countries','lakes','land']}
 for j,((name,m),r) in enumerate(zip(selections,report)):
  if j>5:continue
  fig,ax=plt.subplots(figsize=(11,11),facecolor=PAPER);fig.subplots_adjust(left=.035,right=.965,top=.88,bottom=.11)
  draw_map(ax,m,data)
  fig.text(.5,.964,f'PESG {name.upper()}',ha='center',fontsize=25,fontweight='bold',color=INK)
  fig.text(.5,.922,('Cortes curvilíneos' if name.startswith('V4') else 'Cortes meridianos')+' · Polo Sul no centro · Equivalente sobre a esfera',ha='center',fontsize=12,color=INK)
  fig.text(.5,.075,f'Cortes terrestres: {km(r["cortes_km"])} km    |    RMS de forma: {form(r["global_forma_rms"])}',ha='center',fontsize=11,color=INK)
  fig.text(.5,.045,'Natural Earth 1:50 milhões · Projeção experimental calculada por código · Equador em dourado',ha='center',fontsize=9,color=INK)
  fn=f'PESG{name[1]}_{m["n"]}pontas.png' if j<5 else 'PESG4_Continuidade.png';fig.savefig(fn,dpi=240,facecolor=PAPER);plt.close(fig);print('rendered',fn,flush=True)
 # Side-by-side V3 requested by the user.
 fig,axs=plt.subplots(1,2,figsize=(13,7),facecolor=PAPER);fig.subplots_adjust(left=.025,right=.975,top=.83,bottom=.05,wspace=.04)
 for ax,j in zip(axs,[0,1]):
  name,m=selections[j];r=report[j];draw_map(ax,m,data,False);ax.set_title(f'PESG {name} | {km(r["cortes_km"])} km em terra\nForma RMS: {form(r["global_forma_rms"])}',fontsize=11,color=INK,pad=8)
 fig.text(.5,.948,'PESG V3 | 6 × 12 PONTAS',ha='center',fontsize=24,fontweight='bold',color=INK)
 fig.text(.5,.887,'Equivalência de área em ambos os modelos · Polo Sul no centro',ha='center',fontsize=12,color=INK)
 fig.savefig('PESG3_6x12_Comparativo.png',dpi=210,facecolor=PAPER);plt.close(fig)
 # side-by-side directly matched by n.
 fig,axs=plt.subplots(2,2,figsize=(12,12),facecolor=PAPER);fig.subplots_adjust(left=.025,right=.975,top=.88,bottom=.045,hspace=.18,wspace=.04)
 for ax,j in zip(axs.flat,[0,2,1,3]):
  name,m=selections[j];r=report[j];draw_map(ax,m,data,False);ax.set_title(f'PESG {name}  |  {km(r["cortes_km"])} km\nForma RMS: {form(r["global_forma_rms"])}',fontsize=11,color=INK,pad=8)
 fig.text(.5,.961,'PESG | V3 × V4',ha='center',fontsize=25,color=INK,fontweight='bold')
 fig.text(.5,.923,'Mesma quantidade de pontas por linha · Área equivalente em todas as versões',ha='center',fontsize=12,color=INK)
 fig.savefig('PESG4_Comparativo.png',dpi=210,facecolor=PAPER);plt.close(fig)
 # Geographic seam paths in geographic longitude/latitude. Wrap lines without false joining at date line.
 fig,axs=plt.subplots(2,2,figsize=(13,7.9),facecolor=PAPER);fig.subplots_adjust(left=.05,right=.98,top=.865,bottom=.085,hspace=.36,wspace=.12)
 for ax,j in zip(axs.flat,[0,2,1,3]):
  name,m=selections[j];r=report[j];ax.set_facecolor(SEA)
  for pg in polys(land):
   if pg.bounds[3]<0:continue
   x,y=pg.exterior.xy;ax.fill(x,y,color='#e4dbb5',edgecolor='#819085',lw=.25)
  lat=np.linspace(0,90,801);L=paths_at(np.sin(np.deg2rad(lat)),m['S'],m['p'])
  for i in range(m['n']):
   lo=(L[:,i]+180)%360-180
   for k in np.split(np.arange(len(lo)),np.where(abs(np.diff(lo))>180)[0]+1):
    ax.plot(lo[k],lat[k],color='#a84734',lw=1.25)
  ax.set(xlim=(-180,180),ylim=(0,90),xticks=np.arange(-180,181,60),yticks=[0,30,60,90]);ax.grid(alpha=.22);ax.tick_params(labelsize=8)
  ax.set_title(f'PESG {name} · {km(r["cortes_km"])} km em terra',fontsize=11,color=INK)
 fig.text(.5,.962,'TRAJETÓRIAS DOS CORTES',ha='center',fontsize=24,color=INK,fontweight='bold')
 fig.text(.5,.915,'Linhas vermelhas: descontinuidades geográficas no hemisfério norte, em longitude e latitude reais',ha='center',fontsize=11,color=INK)
 fig.savefig('PESG4_Cortes.png',dpi=205,facecolor=PAPER);plt.close(fig)
