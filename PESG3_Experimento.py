'''PESG V3: equal-area spherical star, asymmetric sectors and curved equator.
Dependencies: numpy, scipy, pandas, shapely, matplotlib. Natural Earth 1:50m.
Reproduce: python PESG3_Experimento.py (in directory with data/*.geojson).
'''
import numpy as np, pandas as pd, json, math, sys
from pathlib import Path
from urllib.request import urlretrieve
from scipy.stats import qmc
from numpy.polynomial.legendre import leggauss
from shapely import make_valid, union_all, prepare, contains_xy
from shapely.geometry import shape,box
from shapely.affinity import translate
from shapely.geometry.polygon import orient
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import PathPatch,Polygon
from matplotlib.path import Path as MPath
from matplotlib import patheffects
from matplotlib.ticker import MaxNLocator
PAPER='#f7f3e8'; SEA='#a8cdd8'; INK='#203c49'; GOLD='#b17828'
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
# Northern meridian seam length on land: midpoints of 0.1-degree steps, one half-degree longitude grid.
lon_grid=np.arange(0,360,.5); lat_grid=np.arange(.05,90,.1)
lons,lats=np.meshgrid((lon_grid+180)%360-180,lat_grid,indexing='ij')
seam=contains_xy(land,lons,lats).sum(1)*6371*np.pi/180*.1
# exact area: south Lambert; north angular width w=(1-z)^p and r^2=2+2 integral dz/w.
# In an orthonormal east/north frame, determinant is r*w*dr/dz=1.
# North shape quadrature, integrates over z and normalized angular offset t.
z0,zw=leggauss(96);z=(z0+1)/2;zw=zw/2;t,tw=leggauss(32);tw=tw/2
powers=np.arange(.25,.751,.025);widths=np.arange(15,181,.5);W=np.deg2rad(widths)[:,None,None]
def lnshape(tr):return np.arccosh(np.maximum(tr/2,1.)) # log ratio of singular values when det=1
south_m2=np.sum(zw*np.log(2/(1+z))**2) # for z here absolute southern sine
shape_grid=[]
for p in powers:
 w=(1-z)**p;r=np.sqrt(2+2*(1-(1-z)**(1-p))/(1-p));co=np.sqrt(1-z*z)
 A=r*w/co;B=co/(r*w);C=-r*p*(1-z)**(p-1)*co
 tr=A[None,:,None]**2+B[None,:,None]**2+(C[None,:,None]*W*t[None,None,:]/2)**2
 shape_grid.append(np.sum(lnshape(tr)**2*zw[None,:,None]*tw[None,None,:],axis=(1,2)))
shape_grid=np.array(shape_grid)
def all_metrics(w):
 x=np.clip((w-15)*2,0,len(widths)-1-1e-8);i=x.astype(int);v=x-i
 h=shape_grid[:,i]*(1-v)+shape_grid[:,i+1]*v
 return np.sqrt(.5*south_m2+.5*np.sum(w/360*h,axis=-1)).T
# Randomized reproducible population: variable widths, orientation, and p; plus every regular orientation/p.
if '--render-only' not in sys.argv:
 rng=np.random.default_rng(63031);rows=[];configs=[]
 for n in range(4,13):
  mean=360/n;N=7500
  v=rng.uniform(0,360,(N,1));a=rng.uniform(.08,.48,(N,1));wid=np.exp(rng.normal(0,1,(N,n))*a);wid*=360/wid.sum(1,keepdims=True)
  good=np.all((wid>=max(15,mean*.5))&(wid<=mean*1.7),axis=1);wid=wid[good];v=v[good]
  # round individual internal cuts to half degree; widths sum 360 exactly
  starts=np.round(np.concatenate([v,v+np.cumsum(wid,axis=1)[:,:-1]],axis=1)*2)/2
  reg=np.arange(0,360/n,.5)[:,None]+np.arange(n)[None,:]*mean
  starts=np.concatenate([starts,reg]); wid=np.diff(np.concatenate([starts,starts[:,:1]+360],axis=1),axis=1)
  cut=seam[np.round(starts*2).astype(int)%720].sum(1)
  # evaluate optimal p for each width vector; retain all p for regular and random geometry count separately
  allshape=all_metrics(wid)
  pi=allshape.argmin(1);m=allshape[np.arange(len(pi)),pi]
  # Pareto candidates by n. Additional local coordinate search from 12 distinct starting layouts.
  def obj(m,c,n,weight):return m+weight*c/10000
  for wt in [0,.04,.08,.16,.32,.65,1.2]:
   idx=np.argsort(obj(m,cut,n,wt))[:8]
   for ii in idx:
    ss=starts[ii].copy();best_m=m[ii];best_c=cut[ii];bp=pi[ii];val=obj(best_m,best_c,n,wt)
    for span in [8,4,2,1,.5]:
     for _ in range(2):
      for j in rng.permutation(n):
       opts=np.repeat(ss[None,:],5,axis=0);opts[:,j]+=np.array([-2,-1,0,1,2])*span
       ww=np.diff(np.concatenate([opts,opts[:,:1]+360],axis=1),axis=1)
       valid=np.all((ww>=max(15,mean*.5))&(ww<=mean*1.7),axis=1)
       sh=all_metrics(ww);pp=sh.argmin(1);mm=sh[np.arange(5),pp];cc=seam[np.round(opts*2).astype(int)%720].sum(1)
       ccost=np.where(valid,obj(mm,cc,n,wt),np.inf);q=ccost.argmin()
       if ccost[q]<val-1e-11:ss=opts[q];best_m=mm[q];best_c=cc[q];bp=pp[q];val=ccost[q]
    starts=np.vstack([starts,ss]);wid=np.vstack([wid,np.diff(np.r_[ss,ss[0]+360])]);cut=np.r_[cut,best_c];m=np.r_[m,best_m];pi=np.r_[pi,bp]
  for s,w,c,mm,pp in zip(starts,wid,cut,m,pi):
   rows.append(dict(n=n,forma_rms=mm,cortes_km=c,p=float(powers[pp]),assimetria_cv=float(np.std(w)/np.mean(w)),cortes_graus=';'.join(f'{x%360:.7g}' for x in s),larguras_graus=';'.join(f'{x:.7g}' for x in w)))
  print('search',n,len(starts), 'min cut',cut.min(),'min shape',m.min(),flush=True)
 df=pd.DataFrame(rows);df=df.drop_duplicates(subset=['n','cortes_graus','p']).reset_index(drop=True)
 # Multiobjective frontier in form, cuts, number of points. Each n optimum tradeoffs, remove dominated by smaller n.
 order=df.sort_values(['n','forma_rms','cortes_km']).index;front=[]
 xx=df.forma_rms.to_numpy();yy=df.cortes_km.to_numpy()
 for i in order:
  if not front or not np.any((xx[front]<=xx[i])&(yy[front]<=yy[i])):front.append(i)
 df['pareto']=False;df.loc[front,'pareto']=True
 # default compromise (shape + terrestrial cuts + explicit complexity penalty). Enforce meaningful asymmetry for main candidate? no.
 df['custo']=df.forma_rms+.10*df.cortes_km/10000+.016*(df.n-4)
 df.sort_values('custo').to_csv('PESG3_Configuracoes.csv',index=False,float_format='%.9g')
 print('candidates',len(rows),'unique',len(df),'frontier',len(front),flush=True)
 print(df.nsmallest(10,'custo').to_string(index=False),flush=True)
else:
 df=pd.read_csv('PESG3_Configuracoes.csv')
# full map transform. A canonical area-conserving warp near equator creates optional curved, noncircular equator.
# F(alpha,S)=alpha*S+beta*g(S)*sin(k*(alpha-L))/k; s=F_alpha; A=F_S.
# g is compactly supported, so polar region and tips do not change. For beta <= .12, |beta*g'|<1.
def cfg(row):
 s=np.array([float(x) for x in row.cortes_graus.split(';')]);s=s[0]+(s-s[0])%360
 return s,float(row.p)
def bump(S):
 x=(S-1)/.65;v=np.maximum(0,1-x*x);return v**3,-6*x*v*v/.65

def forward(lon,lat,s,p,beta=0,face=None,rotation=0):
 lon,lat=np.broadcast_arrays(lon,lat);lo=(lon-s[0])%360+s[0];ends=np.r_[s,s[0]+360];
 i=np.minimum(len(s)-1,np.searchsorted(ends,lo,side='right')-1) if face is None else np.full(lo.shape,face,dtype=int)
 if face is not None:lo=lon
 L=np.deg2rad(s[i]);D=np.deg2rad(ends[i+1]-s[i]);u=np.clip((np.deg2rad(lo)-L)/D,0,1);z=np.sin(np.deg2rad(lat));h=np.maximum(0,1-z);w=h**p
 rad2=np.where(z<0,2*(1+z),2+2*(1-h**(1-p))/(1-p));a=L+D*np.where(z<0,u,.5+w*(u-.5));S=rad2/2
 if beta:
  old=S.copy();k=2*np.pi/D;ang=k*(a-L);c=np.cos(ang)
  for _ in range(9):
   g,gp=bump(S);S-=(S+beta*g*c-old)/(1+beta*gp*c)
  g,gp=bump(S);a+=beta*gp*np.sin(ang)/k
 r=np.sqrt(np.maximum(0,2*S));a-=np.deg2rad(rotation)
 return np.stack([r*np.sin(a),r*np.cos(a)],axis=-1)
def uniform(m,seed,anti=False):
 a=qmc.Sobol(2,scramble=True,seed=seed).random_base2(m);lo=360*a[:,0]-180;z=-1+(1-np.sin(np.pi/3))*a[:,1] if anti else 2*a[:,1]-1;la=np.degrees(np.arcsin(z))
 if anti:
  keep=contains_xy(land,lo,la);lo=lo[keep];la=la[keep]
 return lo,la

def measure(s,p,beta,pts):
 lo,la=pts;e=1e-5;rad=np.deg2rad(e);A=(forward(lo+e,la,s,p,beta)-forward(lo-e,la,s,p,beta))/(2*rad*np.cos(np.deg2rad(la))[:,None]);B=(forward(lo,la+e,s,p,beta)-forward(lo,la-e,s,p,beta))/(2*rad)
 # remove any finite difference crossing a discontinuity at northern cuts
 dist=np.min(np.abs((lo[:,None]-s[None,:]+180)%360-180),axis=1);keep=(dist>e*1.1)&(abs(la)>e*1.1)
 A=A[keep];B=B[keep];det=A[:,0]*B[:,1]-A[:,1]*B[:,0];tr=(A*A+B*B).sum(1);q=np.arccosh(np.maximum(tr/(2*np.abs(det)),1));angle=np.degrees(2*np.arcsin(np.tanh(q/2)))
 return dict(area_rms=np.sqrt(np.mean(np.log(abs(det))**2)),forma_rms=np.sqrt(np.mean(q*q)),angulo_med=np.median(angle),angulo_p95=np.quantile(angle,.95),area_media=np.mean(abs(det)),jac_min=det.min(),amostras=len(det))
# Refine curved-equator warp on best compromise candidate of each n, plus global shape and minimum cuts.
if '--render-only' not in sys.argv:
 small=uniform(14,934);finalists=[]
 for n in range(4,13):
  sub=df[df.n==n];top=pd.concat([sub.nsmallest(3,'custo'),sub.nsmallest(1,'forma_rms'),sub.nsmallest(1,'cortes_km')]).drop_duplicates(subset=['cortes_graus','p'])
  for _,r in top.iterrows():
   s,p=cfg(r)
   for beta in [-.12,-.08,-.04,0,.04,.08,.12]:
    met=measure(s,p,beta,small);finalists.append(dict(**r.to_dict(),beta=beta,forma_valid=met['forma_rms'],area_valid=met['area_rms'],jac_min=met['jac_min'],custo_valid=met['forma_rms']+.10*r.cortes_km/10000+.016*(n-4)))
 f=pd.DataFrame(finalists).sort_values('custo_valid');f.to_csv('PESG3_Finalistas.csv',index=False,float_format='%.9g');print('FINALISTS',len(f),f.head(12).to_string(index=False),flush=True)
else:
 f=pd.read_csv('PESG3_Finalistas.csv')
# Near-ties in minimum form: evaluate the lowest-cut layout within a narrow quadrature tolerance.
rr=df[df.forma_rms<=df.forma_rms.min()+.00025].sort_values('cortes_km').iloc[0]
ss,pp=cfg(rr);met=measure(ss,pp,0,uniform(14,934))
extra=dict(**rr.to_dict(),beta=0.,forma_valid=met['forma_rms'],area_valid=met['area_rms'],jac_min=met['jac_min'],custo_valid=met['forma_rms']+.10*rr.cortes_km/10000+.016*(rr.n-4))
f=pd.concat([f,pd.DataFrame([extra])],ignore_index=True).sort_values('custo_valid').drop_duplicates(subset=['cortes_graus','p','beta'])
f.to_csv('PESG3_Finalistas.csv',index=False,float_format='%.9g')
G=uniform(17,831);A=uniform(16,832,True)
chosen=[('PESG V3 compromisso',f.iloc[0]),('PESG V3 menor corte',f.sort_values(['cortes_km','forma_valid']).iloc[0]),('PESG V3 menor forma',f[f.forma_valid<=f.forma_valid.min()+.00025].sort_values('cortes_km').iloc[0]),('PESG V3 quatro pontas',f[f.n==4].iloc[0])]
summary=[]
for name,r in chosen:
 s,p=cfg(r);beta=r.beta;g=measure(s,p,beta,G);a=measure(s,p,beta,A)
 summary.append(dict(projecao=name,n=r.n,p=p,beta=beta,cortes_km=r.cortes_km,larguras_graus=r.larguras_graus,cortes_graus=r.cortes_graus,**{'global_'+k:v for k,v in g.items()},**{'antartida_'+k:v for k,v in a.items()}))
new=pd.DataFrame(summary);print(new.to_string(index=False),flush=True)
old=pd.read_csv('PESG2_Comparacao_Metricas.csv') if Path('PESG2_Comparacao_Metricas.csv').exists() else pd.DataFrame();old.loc[old.projecao.isin(['PESG-4H v1','PESG-4H v2','PESG-4H v2 (global)']),'cortes_km']=seam[np.array([51,141,231,321])*2].sum()
comparison=pd.concat([new,old],ignore_index=True);comparison.to_csv('PESG3_Comparacao.csv',index=False,float_format='%.10g')
# Rendering uses exact sector clipping prior to nonlinear projection.
palette={'Africa':'#e4d5ad','Asia':'#d7d9b5','Europe':'#c4d5b7','North America':'#d1dcbb','South America':'#bed4b3','Oceania':'#e5d4ab','Antarctica':'#f8f8f2'}
def prep(key):
 res=[]
 for f in load(key):
  for g in polys(make_valid(shape(f['geometry']))):
   for shift in (0,360,720):
    x=translate(g,xoff=shift) if shift else g
    if x.bounds[2]>=0 and x.bounds[0]<=720:res.append((x,f['properties']))
 return res
data={k:prep(k) for k in ['countries','lakes','land']}
def make_map(ax,row,labels=True):
 s,p=cfg(row);b=row.beta;ends=np.r_[s,s[0]+360];rot=(s[0]+ends[1])/2
 F=lambda lo,la,i=None:forward(lo,la,s,p,b,i,rot)
 outline=[]
 for i in range(len(s)):
  st,en=ends[i:i+2];la=np.linspace(0,90,180)
  outline.extend(F(np.full_like(la,st),la,i));outline.extend(F(np.full_like(la,en),la[::-1],i))
 ax.add_patch(Polygon(outline,facecolor=SEA,edgecolor=INK,lw=.85,zorder=0))
 for key in ['land','countries','lakes']:
  patches=[];colors=[]
  for i in range(len(s)):
   st,en=ends[i:i+2]
   for lower,upper in [(-90,0),(0,90)]:
    clip=box(st,lower,en,upper)
    for geom,pr in data[key]:
     x0,y0,x1,y1=geom.bounds
     if x1<st or x0>en or y1<lower or y0>upper:continue
     for pg in polys(geom.intersection(clip)):
      if pg.area<.0008:continue
      pg=orient(pg,sign=1);vert=[];codes=[]
      for ring in [pg.exterior,*pg.interiors]:
       xy=np.asarray(ring.segmentize(.4).coords);zz=F(xy[:,0],xy[:,1],i)
       vert.extend(zz);codes.extend([MPath.MOVETO]+[MPath.LINETO]*(len(zz)-2)+[MPath.CLOSEPOLY])
      patches.append(PathPatch(MPath(vert,codes)));colors.append(SEA if key=='lakes' else palette.get(pr.get('CONTINENT'),'#d5dabc'))
  ax.add_collection(PatchCollection(patches,facecolors=colors,edgecolors='#889889' if key=='countries' else 'none',linewidths=.18 if labels else .10,zorder={'land':1,'countries':2,'lakes':3}[key]))
 for i in range(len(s)):
  st,en=ends[i:i+2]
  for lat in [-80,-60,-30,0,30,60]:
   zz=F(np.linspace(st,en,140),lat,i);ax.plot(*zz.T,color=GOLD if lat==0 else '#537d8a',lw=1.05 if lat==0 else .40,alpha=.9 if lat==0 else .65,zorder=4)
  for u in [0,.5,1]:
   zz=F(np.full(151,st+(en-st)*u),np.linspace(-90,90,151),i);ax.plot(*zz.T,color='#537d8a',lw=.38,alpha=.7,zorder=4)
 ax.add_patch(Polygon(outline,facecolor='none',edgecolor=INK,lw=.9,zorder=5))
 for i in range(len(s)):
  st,en=ends[i:i+2];pt=F((st+en)/2,90,i)
  if labels:ax.annotate('90° N',pt,xytext=pt/np.linalg.norm(pt)*10,textcoords='offset points',color=INK,ha='center',va='center',fontsize=7.5,fontweight='bold')
 ax.scatter(0,0,s=15 if labels else 4,c=GOLD,edgecolors=INK,lw=.35,zorder=8)
 if labels:
  for ln,lt,lab in [(-102,42,'AMÉRICA\nDO NORTE'),(-59,-13,'AMÉRICA\nDO SUL'),(21,9,'ÁFRICA'),(16,53,'EUROPA'),(90,43,'ÁSIA'),(135,-25,'AUSTRÁLIA'),(0,-90,'POLO SUL')]:
   pt=F(ln,lt);ax.annotate(lab,pt,xytext=(0,7) if lt==-90 else (0,0),textcoords='offset points',ha='center',va='center',fontsize=8.5,color=INK,zorder=8,path_effects=[patheffects.withStroke(linewidth=2,foreground=PAPER)])
  be=F(-169,65.8);ax.scatter(*be,s=46,facecolors='none',edgecolors='#a94c37',zorder=8);ax.annotate('BERING',be,xytext=(5,5),textcoords='offset points',color='#a94c37',fontsize=7,zorder=8)
 lim=np.sqrt(2+2/(1-p))*1.13;ax.set(xlim=(-lim,lim),ylim=(-lim,lim),aspect='equal');ax.axis('off')
r=chosen[0][1];fig,ax=plt.subplots(figsize=(12,12),facecolor=PAPER);fig.subplots_adjust(left=.03,right=.97,top=.87,bottom=.12)
make_map(ax,r)
fig.text(.5,.958,'PESG V3 | ESTRELA EQUIVALENTE',ha='center',fontsize=25,fontweight='bold',color=INK)
fig.text(.5,.918,f'{int(r.n)} pontas · setores assimétricos · Polo Sul no centro',ha='center',fontsize=13,color=INK)
fig.text(.5,.080,f'Conservação de área sobre a esfera  •  Cortes terrestres estimados: {r.cortes_km:,.0f} km  •  Equador em dourado'.replace(',','.'),ha='center',fontsize=10,color=INK)
fig.text(.5,.052,'Dados Natural Earth 1:50 milhões · Projeção experimental calculada por código · Sem escala linear única',ha='center',fontsize=9,color=INK)
fig.savefig('PESG3_Mapa.png',dpi=230,facecolor=PAPER);plt.close(fig)
fig,axs=plt.subplots(2,2,figsize=(12,12),facecolor=PAPER);fig.subplots_adjust(left=.03,right=.97,top=.88,bottom=.04,hspace=.17,wspace=.07)
for ax,(name,r),met in zip(axs.flat,chosen,summary):
 make_map(ax,r,False);ax.set_title(f'{name.replace("PESG V3 ","").capitalize()} · {int(r.n)} pontas\nForma {met["global_forma_rms"]:.3f}  |  Cortes {r.cortes_km:,.0f} km'.replace(',','.'),fontsize=11,color=INK,pad=10)
fig.text(.5,.962,'PESG V3 | ALTERNATIVAS',ha='center',fontsize=24,color=INK,fontweight='bold');fig.text(.5,.925,'Quatro escolhas de compromisso, todas equivalentes em área',ha='center',fontsize=12,color=INK)
fig.savefig('PESG3_Alternativas.png',dpi=190,facecolor=PAPER);plt.close(fig)
fig,ax=plt.subplots(figsize=(10,6),facecolor=PAPER);ax.set_facecolor(PAPER)
sc=ax.scatter(df.cortes_km,df.forma_rms,c=df.n,cmap='viridis',s=5,alpha=.25)
pf=df[df.pareto];ax.scatter(pf.cortes_km,pf.forma_rms,facecolors='none',edgecolors=INK,s=23,linewidths=.6,label='Não dominadas (forma, cortes, pontas)')
for name,r in chosen:
 ax.scatter(r.cortes_km,r.forma_valid,s=65,marker='D',color='#b35a38',edgecolors='white',zorder=7)
 ax.annotate(name.replace('PESG V3 ',''),(r.cortes_km,r.forma_valid),xytext=(6,5),textcoords='offset points',fontsize=8,color=INK,bbox=dict(facecolor=PAPER,edgecolor='none',alpha=.88,pad=1))
ax.set(xlabel='Cortes sobre terra (km)',ylabel='Erro de forma global (RMS log)',title='PESG V3 · espaço de configurações antes do ajuste do equador')
ax.legend(loc='upper left',fontsize=8);fig.colorbar(sc,ax=ax,label='Número de pontas',ticks=range(4,13));ax.grid(alpha=.18);fig.tight_layout();fig.savefig('PESG3_Pareto.png',dpi=200,facecolor=PAPER);plt.close(fig)
