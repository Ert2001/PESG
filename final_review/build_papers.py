"""Build revised bilingual preprints. Run from repository root; requires reportlab, pandas, numpy, matplotlib.
Map figures are regenerated from the frozen seam coordinates, with Natural Earth versioned land.
"""
from pathlib import Path
import json, math, sys
import numpy as np
import pandas as pd
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, Image
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
R=Path(__file__).resolve().parent.parent; D=R/'final_review'; sys.path.insert(0,str(R))
import PESG_Validacao_1M as old
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
land=json.loads((D/'input/ne_50m_land.geojson').read_text())
rings=[]
for f in land['features']:
 g=f['geometry']; polys=[g['coordinates']] if g['type']=='Polygon' else g['coordinates']
 for poly in polys:rings.append(np.asarray(poly[0]))
df=pd.read_csv(R/'PESG4_Comparacao.csv'); b=pd.read_csv(R/'revision_2026_12_28/PESG_Comparacao_Revisada.csv')
rt=pd.read_csv(R/'revision_2026_12_28/PESG_Inversa.csv') if (R/'revision_2026_12_28/PESG_Inversa.csv').exists() else None
cut=pd.read_csv(D/'results/land_cuts.csv'); cutf=cut[cut.step_deg==.0025]; meta=json.loads((D/'results/land_metadata.json').read_text())
a=cutf[cutf.model=='V3 · 6 pontas'].land_km.sum(); c=cutf[cutf.model=='V4 · 6 pontas'].land_km.sum()
red=(1-c/a)*100
sphere=b.query('datum=="sphere" and scope=="common_mask"');wgs=b.query('datum=="WGS84" and scope=="common_mask"')
v3=sphere[sphere.projection=='PESG V3-6'].iloc[0];v4=sphere[sphere.projection=='PESG V4-6'].iloc[0]
inc=100*(v4.shape_rms/v3.shape_rms-1)
# Bilingual geographic seam comparison. A visual illustration of the audited geometry, not a projected map.
for lang in ['en','pt']:
 fig,axs=plt.subplots(2,1,figsize=(9.3,5.0),layout='constrained')
 for ax,name in zip(axs,['V4 · 6 pontas','V3 · 6 pontas']):
  r=df[df.projecao==name].iloc[0];S=np.array(json.loads(r.curvas));t=np.linspace(0,90,1600)
  ax.add_collection(PolyCollection(rings,facecolors='#e5dfcb',edgecolors='#a59c84',linewidth=.16)); l=old.paths_at(np.sin(np.deg2rad(t)),S,r.p)
  for j in range(l.shape[1]):
   x=(l[:,j]+180)%360-180;x[np.r_[False,np.abs(np.diff(x))>180]]=np.nan
   ax.plot(x,t,color='#126f60' if 'V4' in name else '#a85327',lw=1.6)
  ax.set(xlim=(-180,180),ylim=(0,90),xticks=np.arange(-180,181,60),yticks=[0,30,60,90],title=('PESG V4-6 — '+('principal' if lang=='pt' else 'primary')) if 'V4' in name else 'PESG V3-6 — '+('comparação' if lang=='pt' else 'reference'))
  ax.grid(alpha=.15);ax.set_facecolor('#eaf3f5');ax.tick_params(labelsize=8)
 fig.savefig(D/f'paper/seams_{lang}.png',dpi=145);plt.close(fig)

# Coastline linework in the projected cut domain; omit crossing segments.
from matplotlib.collections import LineCollection
for lang in ['en','pt']:
 fig,axs=plt.subplots(1,2,figsize=(8.2,4.0),layout='constrained')
 for ax,name in zip(axs,['V4 · 6 pontas','V3 · 6 pontas']):
  r=df[df.projecao==name].iloc[0];S=np.array(json.loads(r.curvas));p=float(r.p);beta=float(r.beta)
  def lines(lon,lat):
   f=old.forward_pesg(lon,lat,S,p,beta);L=old.paths_at(np.sin(np.deg2rad(lat)),S,p)
   lw=(lon-L[:,0])%360+L[:,0];i=np.sum(lw[:,None]>=L,axis=1)-1
   keep=(i[:-1]==i[1:]) | ((lat[:-1]<0)&(lat[1:]<0))
   keep &= np.abs(np.diff(lon))<180
   return np.stack((f[:-1],f[1:]),axis=1)[keep]
  coast=[]
  for ring in rings:
   if len(ring)>1:coast.extend(lines(ring[:,0],ring[:,1]))
  ax.add_collection(LineCollection(coast,colors='#294b56',linewidths=.58))
  grid=[]
  for lat in range(-75,90,15):grid.extend(lines(np.linspace(-180,180,1441),np.full(1441,lat)))
  for lon in range(-180,180,30):grid.extend(lines(np.full(721,lon),np.linspace(-90,90-1e-7,721)))
  ax.add_collection(LineCollection(grid,colors='#7f9c9e',linewidths=.38,alpha=.85))
  lat=np.linspace(0,90-1e-7,1500);seams=old.paths_at(np.sin(np.deg2rad(lat)),S,p)
  for j in range(len(S)):
   for lon in [seams[:,j]+1e-8,(seams[:,j+1] if j+1<len(S) else seams[:,0]+360)-1e-8]:
    xy=old.forward_pesg(lon,lat,S,p,beta);ax.plot(xy[:,0],xy[:,1],color='#18615e',lw=.65)
  ax.autoscale();ax.set_aspect('equal');ax.axis('off')
  ax.set_title('PESG '+('V4-6' if 'V4' in name else 'V3-6'),fontsize=12)
 fig.savefig(D/f'paper/projected_{lang}.png',dpi=155);plt.close(fig)
for f,n in [('DejaVuSerif.ttf','Serif'),('DejaVuSerif-Bold.ttf','SerifB'),('DejaVuSans.ttf','Sans'),('DejaVuSans-Bold.ttf','SansB')]:pdfmetrics.registerFont(TTFont(n,'/usr/share/fonts/truetype/dejavu/'+f))
styles=getSampleStyleSheet()
for name,font,size,leading,color in [('body','Serif',10,14,'#172e39'),('small','Sans',8.2,11,'#314d5b'),('head','SansB',15,19,'#155a58'),('sub','SansB',11,15,'#155a58'),('title2','SansB',22,27,'#173e49'),('formula','Sans',9.5,14,'#173e49'),('caption2','Sans',8.3,11,'#38525e')]:
 styles.add(ParagraphStyle(name,fontName=font,fontSize=size,leading=leading,textColor=colors.HexColor(color),spaceAfter=7))
def build(pt):
 lang='pt' if pt else 'en'; story=[]
 def P(t,s='body'):story.append(Paragraph(t,styles[s]))
 def H(t):P(t,'head')
 def S(t):P(t,'sub')
 def eq(t):P(t,'formula')
 def page():story.append(PageBreak())
 def table(rows,widths):
  z=[[Paragraph(str(x),styles['small']) for x in row] for row in rows]
  t=Table(z,colWidths=widths,repeatRows=1,hAlign='LEFT')
  t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e1eeea')),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f3f6f7')]),('VALIGN',(0,0),(-1,-1),'TOP'),('BOTTOMPADDING',(0,0),(-1,-1),4),('TOPPADDING',(0,0),(-1,-1),4),('LINEBELOW',(0,0),(-1,0),.6,colors.HexColor('#93b5af'))]))
  story.append(t);story.append(Spacer(1,8))
 def L(t,u):return t if pt else u
 P('PESG V4-6  /  '+L('PREPRINT REVISTO','REVISED PREPRINT'),'small')
 P(L('Projeção estelar equivalente de polo sul com seis lóbulos assimétricos: cortes curvilíneos e distorção de forma','An asymmetric six-lobed equal-area South Polar star projection: curved interruptions and shape distortion'),'title2')
 P('Ernesto León  •  ORCID 0000-0001-7955-7909','sub')
 P(L('Rio de Janeiro, Brasil • 28 de dezembro de 2026 • Versão técnica 1.0, não revisada por pares','Rio de Janeiro, Brazil • 28 December 2026 • Technical version 1.0, not peer reviewed'),'small')
 H(L('Resumo','Abstract'))
 P(L(f'A família PESG combina um domínio austral contínuo e lóbulos setentrionais assimétricos. A PESG V4-6, com cortes curvilíneos, é a contribuição principal; a V3-6, com meridianos retos, é a referência. Demonstramos J=+1 nos interiores diferenciáveis, explicitamos a inversa e as restrições de continuidade. Em 1.048.576 amostras Sobol esféricas (1.047.128 comuns válidas), os RMS de forma são {v4.shape_rms:.6f} (V4-6) e {v3.shape_rms:.6f} (V3-6). O comprimento de cortes em terra, recalculado com Natural Earth v5.1.2 e passo 0,0025°, é {c:.2f} km contra {a:.2f} km: redução de {red:.2f}% com aumento de {inc:.2f}% no RMS de forma. WGS84 foi testado em 1.048.576 pontos por latitude autálica. A inversa foi verificada em 100 mil pontos por modelo e datum. Os resultados não demonstram superioridade universal nem prioridade histórica.',
 f'The PESG family combines a continuous southern domain and asymmetric northern lobes. PESG V4-6, with curved interruptions, is the primary contribution; straight-seam V3-6 is its reference. We establish J=+1 on differentiable interiors and specify the inverse and continuity conditions. Of 1,048,576 spherical Sobol samples, 1,047,128 were jointly valid; shape RMS is {v4.shape_rms:.6f} (V4-6) and {v3.shape_rms:.6f} (V3-6). Land cuts, recomputed using Natural Earth v5.1.2 at 0.0025° spacing, measure {c:.2f} km versus {a:.2f} km: a {red:.2f}% reduction for a {inc:.2f}% shape RMS increase. WGS84 was tested with 1,048,576 authalic samples. The inverse was tested with 100,000 points per model and datum. The evidence does not establish universal superiority or historical priority.'))
 P(L('Palavras-chave: cartografia; projeção equivalente; interrupções; Antártida; WGS84; otimização numérica.','Keywords: cartography; equal-area projection; interruptions; Antarctica; WGS84; numerical optimization.'),'small')
 H(L('1. Contexto e contribuição','1. Context and contribution'))
 P(L('Projeções interrompidas como Goode e Berghaus, e domínios equivalentes como Gringorten e Collignon, motivam a construção. A PESG explora a liberdade de escolher trajetórias de cortes sem abandonar equivalência local. O objetivo é o compromisso entre integridade territorial e deformação, não a minimização isolada de forma. A busca anterior usa a matriz congelada, otimização discreta de nós e pesos; os novos testes avaliam, mas não repetem a otimização.','Interrupted projections such as Goode and Berghaus, and equal-area domains such as Gringorten and Collignon, motivate this construction. PESG exploits freedom in seam trajectories while retaining local area equivalence. The goal is a trade-off between land continuity and distortion, rather than minimizing shape RMS alone. Earlier discrete knot optimization and weights yielded the frozen matrices; the new tests evaluate but do not repeat that optimization.'))
 P(L('Código, parâmetros, dados, licenças e revisão matemática: github.com/Ert2001/PESG. Os manuscritos originais permanecem no histórico.','Code, parameters, data, licenses and mathematical review: github.com/Ert2001/PESG. Original manuscripts remain in the archive.'),'small')
 page()
 H(L('2. Definição direta','2. Forward definition'))
 P(L('Na esfera unitária, use longitude λ, latitude φ e z = sin φ, com ângulos em radianos. A área é dλ dz. Em ação-ângulo,','On the unit sphere use longitude λ, latitude φ and z = sin φ, with angles in radians. Area is dλ dz. In action-angle variables,'))
 eq('x = √(2S) sin α,   y = √(2S) cos α.   (1)')
 P(L('No sul (z &lt; 0), S=1+z e α=λ antes da deformação opcional. No norte, para p∈(0,1),','In the south (z &lt; 0), S=1+z and α=λ before the optional warp. In the north, for p∈(0,1),'))
 eq('q=1−(1−z)^(1−p);   w=(1−z)^p;   dq/dz=(1−p)/w.   (2)')
 P(L('Sejam Lᵢ(q) os cortes ordenados, Lₙ=L₀+2π e Dᵢ(q)=Lᵢ₊₁(q)−Lᵢ(q)&gt;0. Os nós K=(0,.065,.15,.26,.40,.58,.78,1) são interpolados por H(t)=3t²−2t³, t=(q−Kⱼ)/(Kⱼ₊₁−Kⱼ). O comprimento Dᵢ permanece positivo porque H∈[0,1].','Let Lᵢ(q) be ordered seams, Lₙ=L₀+2π and Dᵢ(q)=Lᵢ₊₁(q)−Lᵢ(q)&gt;0. Knots K=(0,.065,.15,.26,.40,.58,.78,1) are interpolated by H(t)=3t²−2t³, t=(q−Kⱼ)/(Kⱼ₊₁−Kⱼ). Width Dᵢ remains positive since H∈[0,1].'))
 eq('u=(λ−Lᵢ(q))/Dᵢ(q),   Dᵢ₀=Dᵢ(0).')
 eq('S=1+ [∫₀^q Dᵢ(v) dv]/[Dᵢ₀(1−p)];   α=Lᵢ(0)+Dᵢ₀[1/2+w(u−1/2)].   (3)')
 P(L('A integral do smoothstep é t³−t⁴/2. A V3 é o caso de cortes constantes. No equador, S=1 e α=λ. No ápice norte, w=0 e α converge ao centro de cada setor.','The smoothstep integral is t³−t⁴/2. V3 is the constant-seam special case. At the equator S=1 and α=λ. At a northern apex w=0 and α tends to the sector centre.'))
 H(L('3. Deformação canônica','3. Canonical warp'))
 P(L('Com T e A representando a ação e o ângulo finais, use g(T)=[max(0,1−((T−1)/0.65)²)]³ e k=2π/Dᵢ₀.','Let T and A denote final action and angle. Set g(T)=[max(0,1−((T−1)/0.65)²)]³ and k=2π/Dᵢ₀.'))
 eq('G(α,T)=αT+(β/k)g(T)sin[k(α−Lᵢ(0))].')
 eq('S=T+βg(T)cos[k(α−Lᵢ(0))];   A=α+(β/k)g′(T)sin[k(α−Lᵢ(0))].   (4)')
 P(L('As coordenadas finais usam T,A na equação (1). A transformação é identidade para S≤0,35 ou S≥1,65. A região ao sul de asin(−0,65), aproximadamente −40,54°, é exatamente Lambert azimutal equivalente; o restante do sul pode ser deformado.','Final coordinates use T,A in (1). The warp is identity for S≤0.35 or S≥1.65. The cap south of asin(−0.65), approximately −40.54°, is exactly Lambert azimuthal equal-area; the remaining south may be warped.'))
 story.append(Image(str(D/f'paper/projected_{lang}.png'),width=440,height=214))
 P(L('Figura 1. Projeções V4-6 e V3-6, com contornos terrestres e grade geográfica; traços que cruzam costuras norte são omitidos.','Figure 1. V4-6 and V3-6 projections, with coastline and graticule; segments crossing northern seams are omitted.'),'caption2')
 page()
 H(L('4. Demonstrações e domínio','4. Proofs and domain'))
 P(L('Equivalência: det ∂(x,y)/∂(S,α)=−1. Para z&gt;0, Sλ=0, Sz=Dᵢ/(Dᵢ₀w), αλ=Dᵢ₀w/Dᵢ. Então det ∂(S,α)/∂(λ,z)=−1 e J=+1. Para z&lt;0, Sz=αλ=1 e o mesmo resultado vale.','Equal area: det ∂(x,y)/∂(S,α)=−1. For z&gt;0, Sλ=0, Sz=Dᵢ/(Dᵢ₀w), αλ=Dᵢ₀w/Dᵢ. Thus det ∂(S,α)/∂(λ,z)=−1 and J=+1. For z&lt;0, Sz=αλ=1 and the same result follows.'))
 P(L('Na transformação canônica, B=1+βg′(T)cos[k(α−Lᵢ(0))] é simultaneamente S_T e A_α a T fixo. Logo dS∧dα=dT∧dA. O máximo |g′|=96/(25√5·0,65), atingido em |(T−1)/0,65|=1/√5. O limite suficiente estrito é |β|&lt;0,37850108994; para β=−0,04, B≥0,89431998. Assim S(T) e A(α) são monotônicos em seus respectivos argumentos e a transformação é invertível no interior de cada setor.','For the canonical warp, B=1+βg′(T)cos[k(α−Lᵢ(0))] equals both S_T and A_α at fixed T. Hence dS∧dα=dT∧dA. The maximum |g′|=96/(25√5·0.65), attained at |(T−1)/0.65|=1/√5. The strict sufficient bound is |β|&lt;0.37850108994; for β=−0.04, B≥0.89431998. Thus S(T) and A(α) are monotone in their respective arguments and the warp is invertible in each sector interior.'))
 P(L('Injetividade: S é estritamente crescente no norte; para S fixo, α cresce com u. Lóbulos distintos ocupam interiores angulares disjuntos. O sul (S&lt;1) e o norte (S&gt;1) permanecem disjuntos após a transformação bijetiva. Nos meridianos austrais, sin=0 e cos=1; os derivados T_S=1/B, T_α=A_S=0, A_α=B coincidem dos dois lados, permitindo continuidade C¹. No equador há continuidade C⁰, mas α_z no norte é −p(λ−centro) e no sul é zero; em geral não há C¹.','Injectivity: S is strictly increasing in the north; at fixed S, α increases with u. Distinct lobes occupy disjoint angular interiors. South (S&lt;1) and north (S&gt;1) remain disjoint under the bijection. At southern meridians sin=0 and cos=1; derivatives T_S=1/B, T_α=A_S=0, A_α=B agree across sectors, establishing C¹ continuity. At the equator there is C⁰ continuity, but northern α_z=−p(λ−midpoint) and southern α_z=0; C¹ generally fails.'))
 P(L('As costuras norte duplicam limites e o Polo Norte possui seis representações no domínio cortado; o Polo Sul é um ponto. A inversa e J=+1 valem nos interiores regulares; não existe um difeomorfismo global da esfera não cortada. A área total no plano é 4π, pois as fronteiras têm medida de área zero.','Northern seams duplicate limiting coordinates and the North Pole has six representations in the cut domain; the South Pole is one point. The inverse and J=+1 hold on regular interiors; there is no global diffeomorphism of the uncut sphere. Total planar area is 4π, as the boundaries have zero area measure.'))
 H(L('5. Inversa e WGS84','5. Inverse and WGS84'))
 P(L('Recupere T=(x²+y²)/2, A=atan2(x,y) e o setor angular. Inverta (4) em α por Newton (derivada B), depois recupere S. No sul z=S−1, λ=α. No norte I*=Dᵢ₀(1−p)(S−1); por bisseção da integral monotônica recupere q, z=1−(1−q)^(1/(1−p)) e u=1/2+[(α−Lᵢ(0))/Dᵢ₀−1/2]/w; λ=Lᵢ(q)+Dᵢ(q)u. Valide S, u e os casos de polo; a longitude polar é convencional.','Recover T=(x²+y²)/2, A=atan2(x,y) and angular sector. Invert (4) in α by Newton (derivative B), then recover S. In the south z=S−1, λ=α. In the north I*=Dᵢ₀(1−p)(S−1); bisect the monotone integral to recover q, z=1−(1−q)^(1/(1−p)) and u=1/2+[(α−Lᵢ(0))/Dᵢ₀−1/2]/w; λ=Lᵢ(q)+Dᵢ(q)u. Validate S, u and polar cases; polar longitude is conventional.'))
 P(L('Para WGS84, use Q(φ) autálica de Snyder [1], Q′=2(1−e²)cosφ/(1−e²sin²φ)², z=Q(φ)/Q(π/2) e Rq²=a²Q(π/2)/2. Logo Rq² dz/dφ=M N cosφ: a escala linear Rq preserva área elipsoidal. A inversa geodésica usa bisseção.','For WGS84 use Snyder’s authalic Q(φ) [1], Q′=2(1−e²)cosφ/(1−e²sin²φ)², z=Q(φ)/Q(π/2) and Rq²=a²Q(π/2)/2. Thus Rq² dz/dφ=M N cosφ: scaling by Rq preserves ellipsoidal area. Geodetic inverse uses bisection.'))
 page()
 H(L('6. Cortes terrestres e parâmetros congelados','6. Land cuts and frozen parameters'))
 P(L('Natural Earth v5.1.2, commit f1890d9f152c896d250a77557a5751a93d494776, camada ne_50m_land.geojson (domínio público). GEOS 3.13.1: união das geometrias válidas e classificação do ponto médio; segmentos de círculo máximo, R=6371 km. Não subtraímos lagos; os resultados dependem de resolução e não são limites exatos de erro.','Natural Earth v5.1.2, commit f1890d9f152c896d250a77557a5751a93d494776, ne_50m_land.geojson layer (public domain). GEOS 3.13.1: union of valid geometries and midpoint classification; great-circle segments, R=6371 km. Lakes are not subtracted; results are resolution-dependent, not exact error bounds.'))
 rows=[[L('Passo (°)','Step (°)'),'V3-6 (km)','V4-6 (km)',L('Redução','Reduction')]]
 for h in [.05,.025,.01,.005,.0025]:
  s=cut[cut.step_deg==h].groupby('model').land_km.sum(); x=s['V3 · 6 pontas'];y=s['V4 · 6 pontas'];rows.append([h,f'{x:.2f}',f'{y:.2f}',f'{100*(1-y/x):.2f}%'])
 table(rows,[92,115,115,100])
 story.append(Image(str(D/f'paper/seams_{lang}.png'),width=470,height=253))
 P(L('Figura 2. Trajetórias dos cortes em coordenadas geográficas, geradas da matriz congelada.','Figure 2. Seam trajectories in geographic coordinates, generated from the frozen matrices.'),'caption2')
 r=df[df.projecao=='V4 · 6 pontas'].iloc[0]; S0=json.loads(r.curvas);row=[[L('Corte','Seam')]+['K'+str(j) for j in range(8)]+['km']]
 land6=cutf[cutf.model=='V4 · 6 pontas'].sort_values('seam')
 for i,z in enumerate(S0):row.append([i+1]+[f'{x:.1f}' for x in z]+[f'{land6.iloc[i].land_km:.1f}'])
 table(row,[45]+[48]*8+[52])
 P(L('Tabela: nós V4-6 em graus, p=0,725 e β=−0,04; coluna final: corte terrestre a 0,0025°. V3-6: cortes constantes 145,5°, 180°, 223,5°, 301,5°, 342,5°, 426°.','Table: V4-6 knots in degrees, p=0.725 and β=−0.04; final column: land cut at 0.0025°. V3-6 uses constant seams 145.5°, 180°, 223.5°, 301.5°, 342.5°, 426°.'),'small')
 page()
 H(L('7. Comparação padronizada','7. Standardized benchmark'))
 P(L('Amostra Sobol de área uniforme, semente 831, 2^20 pontos. Diferenças centrais a h=10^−5 graus e h/2; descartes por costuras, polos, singularidades e diferença relativa de derivadas ≥0,001. Interseção comum: 1.047.128. Em base tangente ortonormal, a≥b são valores singulares; forma=RMS(log(a/b)), área normalizada=RMS(log(|J|/média |J|)), distorção angular=2 asin(tanh(log(a/b)/2)).','Uniform-area Sobol sample, seed 831, 2^20 points. Central differences h=10^−5 degrees and h/2; exclusions for seams, poles, singularities and relative derivative difference ≥0.001. Common intersection: 1,047,128. In an orthonormal tangent basis, a≥b are singular values; shape=RMS(log(a/b)), normalized area=RMS(log(|J|/mean |J|)), angular distortion=2 asin(tanh(log(a/b)/2)).'))
 names={'Berghaus star 5 lobes (D3, south-centred)':'Berghaus (D3; 5)','Gringorten square (D3 double-square)':'Gringorten (D3)','Goode Homolosine (PROJ IGH)':'Goode (PROJ IGH)','Collignon octahedral (PESG reference)':'Collignon octahedral','Collignon pseudocylindrical (PROJ)':'Collignon (PROJ)','Lambert azimuthal South (PROJ)':'Lambert South (PROJ)'}
 rows=[[L('Projeção','Projection'),L('Forma RMS','Shape RMS'),L('Área norm. RMS','Norm. area RMS'),'P95 (°)']]
 for _,z in sphere.sort_values('shape_rms').iterrows():rows.append([names.get(z.projection,z.projection),f'{z.shape_rms:.6f}',f'{z.area_rms_norm:.3e}',f'{z.angular_p95_deg:.2f}'])
 table(rows,[210,80,105,70])
 P(L('Berghaus e Winkel Tripel têm menor RMS de forma, mas não são equivalentes. Goode é equivalente e tem menor RMS global que V4-6. V4-6 tem menor RMS de forma que Gringorten, Robinson, Equal Earth, Mollweide e Collignon nas variantes avaliadas. As variantes de 12 pontas reduzem RMS global e aumentam cortes; não se afirma superioridade universal.','Berghaus and Winkel Tripel have lower shape RMS but are not equal-area. Equal-area Goode has lower global RMS than V4-6. V4-6 has lower shape RMS than Gringorten, Robinson, Equal Earth, Mollweide and Collignon in the tested implementations. Twelve-lobed variants lower global RMS but add cuts; no universal superiority is claimed.'))
 page()
 H(L('8. Validação elipsoidal e inversa','8. Ellipsoidal and inverse validation'))
 P(L('WGS84: 1.048.576 amostras de área elipsoidal uniforme (1.048.519 comuns válidas); J é calculado em base M,Ncosφ, sem ajuste de escala.','WGS84: 1,048,576 uniform ellipsoidal-area samples (1,048,519 jointly valid); J is evaluated against M,Ncosφ without scale fitting.'))
 rows=[['PESG',L('Forma RMS','Shape RMS'),L('Área bruta RMS','Raw area RMS'),'J min','J max']]
 for _,z in wgs.iterrows():rows.append([z.projection,f'{z.shape_rms:.6f}',f'{z.area_rms_raw:.3e}',f'{z.j_min:.8f}',f'{z.j_max:.8f}'])
 table(rows,[140,81,91,77,77])
 P(L('Em cada combinação modelo/datum foram testados 100.000 pontos pseudoaleatórios (semente 20261228), totalizando 1.200.000. Tolerância angular local 10^−7 graus; todas as combinações passaram. O erro local é a norma de Δφ e Δλ cosφ, não distância geodésica exata.','Each model/datum combination was tested on 100,000 pseudorandom points (seed 20261228), totalling 1,200,000. Local angular tolerance 10^−7 degrees; all combinations passed. Local error is the norm of Δφ and Δλ cosφ, not exact geodesic distance.'))
 rows=[[L('Modelo','Model'),'Datum',L('Máx. erro local (°)','Max local error (°)'),L('Válidos','Valid')]]
 for _,z in rt[rt.projection.isin(['PESG V4-6','PESG V3-6'])].iterrows():rows.append([z.projection,z.datum,f'{z.max_local_deg:.3e}',int(z.valid)])
 table(rows,[135,95,150,85])
 H(L('9. Antártida e limitações','9. Antarctica and limitations'))
 P(L(f'Na máscara terrestre versionada ao sul de 60°, {meta["antartic_land_valid"]:,} dos 1.048.576 pontos Sobol (semente 832) ficaram em terra. A fórmula Lambert local log(2/(1−z)) resulta em RMS {meta["antartic_shape_rms"]:.7f}; distorção angular mediana {meta["antartic_angular_median_deg"]:.4f}°. As duas versões coincidem nessa faixa, não sendo superiores a Lambert ali. Não confundir máscara terrestre com faixa polar inteira.',
 f'In the versioned land mask south of 60°, {meta["antartic_land_valid"]:,} of 1,048,576 Sobol points (seed 832) fell on land. The local Lambert formula log(2/(1−z)) gives RMS {meta["antartic_shape_rms"]:.7f}; median angular distortion {meta["antartic_angular_median_deg"]:.4f}°. Both versions coincide there and do not outperform Lambert locally. Land mask and entire polar band statistics differ.'))
 P(L('Os resíduos numéricos de J não são prova adicional de igualdade exata; a prova analítica depende das hipóteses de interior. As máscaras excluem descontinuidades e singularidades. Falta replicação externa, auditoria mais ampla de anterioridade, testes de interoperabilidade GIS e avaliação de viés de otimização.','Numerical J residuals are not an additional proof of exact equality; the analytical proof depends on interior assumptions. Masks exclude discontinuities and singularities. External replication, broader prior-art audit, GIS interoperability and optimization bias assessments remain open.'))
 page()
 H(L('10. Reprodutibilidade e transparência','10. Reproducibility and transparency'))
 P(L('Repositório público: https://github.com/Ert2001/PESG. Versões originais preservadas: PESG2_Comparacao_Metricas.csv, PESG3_Comparacao.csv, PESG4_Comparacao.csv, PESG_Validacao_1M.csv. Scripts: PESG3_Experimento.py, PESG4_Experimento.py, PESG_Validacao_1M.py; revision_2026_12_28/PESG_Validacao_Revisada.py, historical.py e test_inverse.py; final_review/land_audit.py. As comparações revisadas e inversas constam de PESG_Comparacao_Revisada.csv e PESG_Inversa.csv; cortes por setor e passo em final_review/results/land_cuts.csv. As matrizes congeladas, SHA-256, sementes e versões fixam os insumos.','Public repository: https://github.com/Ert2001/PESG. Original files retained: PESG2_Comparacao_Metricas.csv, PESG3_Comparacao.csv, PESG4_Comparacao.csv, PESG_Validacao_1M.csv. Scripts: PESG3_Experimento.py, PESG4_Experimento.py, PESG_Validacao_1M.py; revision_2026_12_28/PESG_Validacao_Revisada.py, historical.py and test_inverse.py; final_review/land_audit.py. Revised benchmarks and inverse outputs: PESG_Comparacao_Revisada.csv and PESG_Inversa.csv; cuts by seam and step: final_review/results/land_cuts.csv. Frozen matrices, SHA-256, seeds and software versions specify inputs.'))
 P(L('Ferramentas e algoritmos: Python, NumPy, pandas, SciPy (Sobol e métodos numéricos), PROJ C API 9.6.0 (comparadores históricos), GEOS C API 3.13.1 (geometria terrestre), Matplotlib (gráficos) e ReportLab (PDF). Gringorten e Berghaus adaptados de d3-geo-projection com aviso de licença. O cálculo de inversa utiliza Newton e bisseção; a validação de distorção usa diferenças finitas centrais e valores singulares; a auditoria terrestre usa polígonos versionados e segmentos esféricos.','Tools and algorithms: Python, NumPy, pandas, SciPy (Sobol and numerical methods), PROJ C API 9.6.0 (historical comparators), GEOS C API 3.13.1 (land geometry), Matplotlib (figures), and ReportLab (PDF). Gringorten and Berghaus were adapted from d3-geo-projection with its license notice. Inversion uses Newton and bisection; distortion validation uses central finite differences and singular values; land audit uses versioned polygons and spherical segments.'))
 S(L('Declaração de IA generativa','Generative AI disclosure'))
 P(L('ChatGPT (OpenAI, GPT-6.2, dezembro de 2026) foi utilizado como ferramenta auxiliar na programação, auditoria computacional e matemática, interpretação, redação, revisão bilíngue, gráficos e preparação do depósito. Resultados numéricos reportados provêm de execução dos códigos e CSVs arquivados, não de números inventados por IA. A IA não é autora. Ernesto León é o autor declarado e deve responder pela verificação das afirmações, fontes, códigos e resultados; o uso auxiliar e as limitações ficam explícitos para revisão humana e replicação independente.','ChatGPT (OpenAI, GPT-6.2, December 2026) assisted with programming, computational and mathematical auditing, interpretation, drafting, bilingual revision, figures and deposit preparation. Reported numerical results come from execution of archived code and CSVs, not invented AI outputs. AI is not an author. Ernesto León is the declared author and is responsible for verifying claims, sources, code and results; assistance and limitations are disclosed for human review and independent replication.'))
 P(L('Licenças: código original MIT; texto e figuras originais CC BY 4.0; dados e adaptações de terceiros mantêm termos próprios.','Licenses: original code MIT; original text and figures CC BY 4.0; third-party data and adaptations retain their terms.'),'small')
 H(L('Referências essenciais','Selected references'))
 for item in ['[1] Snyder, J. P. (1987). Map Projections—A Working Manual. USGS PP 1395. https://pubs.usgs.gov/pp/1395/report.pdf','[2] Snyder &amp; Voxland (1989). An Album of Map Projections. USGS PP 1453.','[3] Canters, F. (2002). Small-Scale Map Projection Design. Taylor &amp; Francis.','[4] Gringorten, I. I. (1972). A Square Equal-Area Map of the World. J. Appl. Meteorol. 11, 763–767.','[5] Šavrič, Patterson &amp; Jenny (2019). The Equal Earth map projection. Int. J. GIS 33, 454–465.','[6] PROJ: https://proj.org/; d3-geo-projection: https://github.com/d3/d3-geo-projection.','[7] Natural Earth v5.1.2: https://github.com/nvkelso/natural-earth-vector/releases/tag/v5.1.2.','[8] Zenodo generative AI policy: https://support.zenodo.org/help/en-gb/13-policies/227-what-is-your-usage-policy-for-generative-ai-for-depositors.']:P(item,'small')
 filename=D/'paper'/('PESG_V4-6_Preprint_PT.pdf' if pt else 'PESG_V4-6_Preprint_EN.pdf')
 def footer(canvas,doc):
  canvas.setStrokeColor(colors.HexColor('#b2c6c8'));canvas.line(45,39,550,39);canvas.setFont('Sans',8);canvas.setFillColor(colors.HexColor('#45616a'));canvas.drawString(45,26,'PESG V4-6  |  Ernesto León  |  2026-12-28');canvas.drawRightString(550,26,str(doc.page))
 doc=SimpleDocTemplate(str(filename),pagesize=A4,rightMargin=45,leftMargin=45,topMargin=42,bottomMargin=50,title='PESG V4-6 — '+L('Preprint revisado','Revised preprint'),author='Ernesto León')
 doc.build(story,onFirstPage=footer,onLaterPages=footer)
for p in [True,False]:build(p)
