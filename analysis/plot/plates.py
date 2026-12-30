"""Vector plates from the analysis tables. Run from the analysis root.
Python 3.11+, matplotlib is not required. Uses bundled ReportLab Vera fonts.
"""
from pathlib import Path
import io, math, csv, json, random, sys
import pandas as pd
import numpy as np
from PIL import Image
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor as cc
from reportlab.lib.utils import ImageReader
for face,ff in [('r','Vera.ttf'),('b','VeraBd.ttf'),('i','VeraIt.ttf')]:
 fm.registerFont(TTFont(face,str(Path(reportlab.__file__).parent/'fonts'/ff)))
D=Path('data');T=Path('results');F=Path('figures');F.mkdir(exist_ok=True)
ink='#142B3B';mut='#475C69';axis='#67808B';grid='#C8D5DA';sub='#E3EBEC'
red='#B24322';teal='#00746E';navy='#183E62';violet='#775189';blue='#3966AB';gray='#77909C';white='#ffffff';bg='#F4F8F8'
colors=[navy,teal,red];gates=['Either side','S detected','E detected']
W=520
def start(no,h,title):
 global c,H
 H=h
 c=Canvas(str(F/f'Figure_{no}.pdf'),pagesize=(W,H),pageCompression=1,initialFontName='r',initialFontSize=8,invariant=1)
 c.setTitle(title);c.setAuthor('')
def finish():c.showPage();c.save()
def line(x,y,z,v,col=axis,w=.65,dash=None,alpha=1.0):
 c.saveState();c.setStrokeColor(cc(col));c.setLineWidth(w);c.setStrokeAlpha(float(alpha))
 if dash:c.setDash(dash)
 c.line(x,H-y,z,H-v);c.restoreState()
def txt(x,y,s,z=8.0,col=ink,f='r',align='l',turn=0):
 s=str(s)
 wd=fm.stringWidth(s,f,z)
 if align=='m':dx=-wd/2
 elif align=='r':dx=-wd
 else:dx=0
 if turn==0 and (x+dx<-0.1 or x+dx+wd>W+.1 or y>H-1):print('bounds:',s,x+dx,x+dx+wd,y)
 c.saveState();c.translate(x,H-y);c.rotate(turn);c.setFillColor(cc(col));c.setFont(f,z);c.drawString(dx,0,s);c.restoreState()
def fill(x,y,w,h,col,stroke=None,bw=.5,alpha=1):
 c.saveState();c.setFillColor(cc(col));c.setFillAlpha(float(alpha));c.setLineWidth(bw)
 if stroke:c.setStrokeColor(cc(stroke))
 c.rect(x,H-y-h,w,h,fill=1,stroke=bool(stroke));c.restoreState()
def point(x,y,r,col,edge=None,alpha=1,kind=0):
 c.saveState();c.setFillColor(cc(col));c.setFillAlpha(float(alpha))
 if edge:c.setLineWidth(.5);c.setStrokeColor(cc(edge))
 if kind==0:c.circle(x,H-y,r,stroke=bool(edge),fill=1)
 if kind==1:c.rect(x-r*.90,H-y-r*.90,1.8*r,1.8*r,stroke=bool(edge),fill=1)
 if kind==2:
  path=c.beginPath();path.moveTo(x,H-y+1.24*r);path.lineTo(x+1.13*r,H-y-r);path.lineTo(x-1.13*r,H-y-r);path.close()
  c.drawPath(path,fill=1,stroke=bool(edge))
 c.restoreState()
def head(x,y,k,s):
 txt(x,y,k,12,ink,'b');txt(x+17,y-.6,s,9.15,ink,'b')
def key(x,y,s,col,m=0,sz=7.25):
 point(x+3,y-2.4,2.65,col,kind=m);txt(x+10,y,s,sz,mut)
def fmt(v,k=3,plus=False):return (f'{v:+.{k}f}' if plus else f'{v:.{k}f}').replace('-','−')
def scale(a,b,x1,x2):return lambda v:x1+(v-a)/(b-a)*(x2-x1)
def get(k):return pd.read_csv(T/(k+'.csv'))
def row(d,**kw):
 for k,v in kw.items():d=d[d[k]==v]
 assert len(d)==1,kw
 return d.iloc[0]
def fig1():
 start(1,434,'How one-sided eligibility distorts allocation')
 head(4,15,'A','Two signals with equal side probabilities')
 head(277,15,'B','Expected share by total count')
 x0=[101,143,185,227]
 for j,(a,b) in enumerate([('S','S'),('E','S'),('S','E'),('E','E')]):
  x=x0[j]
  txt(x,34,f'{a} + {b}',7.5,mut,'b','m')
  fill(x-18,40,36,19,'#F8EAE4');fill(x-18,59,36,19,'#DFF1EF')
  line(x-18,59,x+18,59,white,1.1)
  for g,dx in [(a,-6),(b,6)]:point(x+dx,49.5 if g=='E' else 68.5,3.5,red if g=='E' else teal,white)
  txt(x,92,['0','1/2','1/2','1'][j],8,ink,'b','m')
 txt(7,52,'Epithelial (E)',7.6,red,'b');txt(7,71,'Stromal (S)',7.6,teal,'b');txt(7,92,'E share',7.6,mut)
 line(6,100,248,100,grid)
 for j,gate in enumerate(gates):
  y=112+j*18;txt(7,y+2.7,gate,7.8,colors[j],'b')
  for k,x in enumerate(x0):
   ok=not ((j==1 and k==3) or (j==2 and k==0))
   if ok:point(x,y,3,colors[j],kind=j)
   else:
    line(x-2.7,y-2.7,x+2.7,y+2.7,mut,1);line(x-2.7,y+2.7,x+2.7,y-2.7,mut,1)
 fill(6,160,242,17,bg);txt(11,171,'Expected E share',7.4,mut,'b')
 for j,x in enumerate([130,173,219]):
  point(x-10,168,2.45,colors[j],kind=j);txt(x-3,171,['1/2','1/3','2/3'][j],8,colors[j],'b')
 x=scale(1,10,314,505);y=scale(0,1,148,33)
 for t in [0,.25,.5,.75,1]:
  line(x(1),y(t),x(10),y(t),sub)
  txt(307,y(t)+2.5,f'{t:g}',7,mut,'r','r')
 for t in [1,2,3,4,5,6,7,8,9,10]:
  txt(x(t),159,t,7,mut,'r','m')
 txt(281,91,'Mean E share',7.7,mut,'r','m',90)
 txt(408,174,'Total signals per window',7.8,mut,'r','m')
 d=get('exact').iloc[:10]
 for j,k in enumerate(['all','SP','EP']):
  vs=d[k].values
  for i in range(1,len(vs)):line(x(i),y(vs[i-1]),x(i+1),y(vs[i]),colors[j],1.1,[3,2] if j==0 else None)
  for i,v in enumerate(vs):point(x(i+1),y(v),2.3 if i<4 else 1.6,colors[j],kind=j)
 txt(383,64,'E detected',7.5,red,'b');txt(383,126,'S detected',7.5,teal,'b')
 txt(503,85,'Either side',7.1,navy,'b','r')
 line(5,188,515,188,grid,.65)
 head(4,208,'C','A gradient in abundance alone can shift estimated allocation')
 d=get('synthetic')
 key(6,224,'Either side',navy);key(92,224,'S detected',teal,1);key(178,224,'E detected',red,2)
 key(260,224,'S detected, conditional fit',violet,0);txt(514,224,'True ratio = 1',7.5,mut,'r','r')
 xs=scale(.65,1.42,136,358)
 for r in [.7,.8,.9,1,1.1,1.2,1.3,1.4]:
  line(xs(r),247,xs(r),408,axis if r==1 else sub,1 if r==1 else .45,[2,2] if r==1 else None)
  txt(xs(r),417,f'{r:g}',7,mut,'r','m')
 txt(6,241,'Total count model',7.7,mut,'b');txt(245,241,'Median allocation odds ratio',7.7,mut,'b','m')
 txt(447,241,'Null rejection (%)',7.7,mut,'b','m')
 for j,t in enumerate(['All','S+','E+','S+ adj.']):txt([389,422,454,495][j],253,t,7,[navy,teal,red,violet][j],'b','m')
 for i,(nm,desc,subt) in enumerate([('no_gradient','Flat gradient','Mean 2, RR 1.0'),('sparse','Sparse','Mean 0.8, RR 1.5'),('standard','Reference','Mean 2, RR 1.5'),('dense','Higher counts','Mean 6, RR 1.5'),('reverse_gradient','Reverse gradient','Mean 2, RR 0.67'),('extra_binomial','Overdispersed','Mean 2, RR 1.5'),('unbalanced','Unequal area','Mean 2, RR 1.5')]):
  v0=265+21*i
  if i:line(6,v0-10.5,515,v0-10.5,sub,.58)
  txt(6,v0-1,desc,7.45,ink,'b');txt(6,v0+7.0,subt,6.8,mut)
  v=[]
  for j,k in enumerate(['All','Splus','Eplus','Sconditional']):
   t=row(d,id=nm,method=k);v.append(t.median_OR)
   txt([389,422,454,495][j],v0+2.5,f'{100*t.reject0:.1f}',7.65,[navy,teal,red,violet][j],'b' if i==2 else 'r','m')
  line(xs(min(v)),v0,xs(max(v)),v0,grid,1.2)
  for j,u in enumerate(v):
   point(xs(u),v0+[-5.8,-1.9,1.9,5.8][j],2.38,[navy,teal,red,violet][j],white,kind=[0,1,2,0][j])
 line(368,249,368,405,grid)
 txt(246,430,'Odds ratio per unit of the score',7.2,mut,'r','m')
 finish()

def point_map(x,y,l,k):
 reg=pd.read_csv(D/'P12_position.csv')
 sp=pd.read_csv(D/'visium.csv.gz')
 sp=sp[sp.gsm=='GSM10144998']
 t=reg.merge(sp,on=['barcode','row','col'])
 assert len(t)==1807
 f=json.load(open(D/'P12_factors.json'))
 u=f['tissue_hires_scalef'];dia=f['spot_diameter_fullres']*u
 ax=reg.x*u;ay=reg.y*u
 span=max(ax.max()-ax.min(),ay.max()-ay.min())+24
 rr=reg.merge(reg.assign(col=reg.col-2),on=['row','col'])
 pitch=np.median(np.hypot(rr.x_x-rr.x_y,rr.y_x-rr.y_y))*u
 a0=(ax.max()+ax.min()-span)/2;b0=(ay.max()+ay.min()-span)/2
 # Registered coordinates only. The distribution copy omits source histology.
 fill(x,y,l,l,'#FAFBFC')
 if k=='map':
  for r in reg.itertuples():
   point(x+(r.x*u-a0)*l/span,y+(r.y*u-b0)*l/span,.39*l/span*pitch,'#DAE2E8')
  for r in t.itertuples():
   point(x+(r.x*u-a0)*l/span,y+(r.y*u-b0)*l/span,.46*l/span*pitch,navy)
 colorscale=['#2A5793','#5085B2','#81ABCDE','#C4D1DB','#EEC29C','#E3864B','#BC4B1D']
 if k!='map':
  for r in t.itertuples():
   e,s=r.CD8i,r.CD8o
   if k=='score':
    color=colorscale[min(6,max(0,int((r.C10+2)/4*7)))]
   elif e+s==0:continue
   elif e*s>0:color=navy
   elif e>0:color=red
   else:color=teal
   point(x+(r.x*u-a0)*l/span,y+(r.y*u-b0)*l/span,.47*l/span*pitch,color)
 if k=='map':
  # The bar uses measured array spacings without assuming a spot diameter.
  pbar=10*pitch*l/span
  fill(x+2,y+l-15,67,14,white,alpha=.92)
  line(x+6,y+l-5,x+6+pbar,y+l-5,ink,1.7)
  txt(x+9+pbar,y+l-3,'10 pitches',6.6,ink)
def dotseries(v,x,y,n,fillc,jit=8,small=False):
 rng=np.random.default_rng(714+n)
 # Use a stable horizontal spread to show all patient values.
 for u,dx in zip(v,rng.uniform(-jit,jit,len(v))):point(x+dx,y(u),1.4 if small else 1.68,fillc,alpha=.56)
 md=np.median(v)
 line(x-jit-1,y(md),x+jit+1,y(md),white,3.4)
 line(x-jit-1,y(md),x+jit+1,y(md),ink,1.6)
def pairplot(t,xs,yt,bt,rng,tick,labels,col,values,jit=8,ylabel='',zero=True,medfmt=3,showaxis=True):
 lo,hi=rng;xx=scale(lo,hi,bt,yt)
 for u in tick:
  line(xs[0]-22,xx(u),xs[-1]+22,xx(u),axis if u==0 else sub,.55,[2,2] if u==0 else None)
  if showaxis:txt(xs[0]-27,xx(u)+2.3,fmt(u,1) if u else '0',6.95,mut,'r','r')
 if ylabel:txt(xs[0]-50,(bt+yt)/2,ylabel,7.55,mut,'r','m',90)
 for k,keyname in enumerate(values):
  v=t[keyname].dropna().values
  assert min(v)>=lo and max(v)<=hi
  dotseries(v,xs[k],xx,k,col[k],jit)
  txt(xs[k],bt+11,labels[k],7.35,col[k],'b','m')
  txt(xs[k],bt+22,fmt(np.median(v),medfmt),7.6,ink,'b','m')
def fig2():
 start(2,492,'Marker detection and selection sensitivity in breast Visium data')
 head(4,15,'A','Window locations and immune-marker detection in one breast section')
 txt(514,15,'GSE351843  /  P12',7.8,mut,'r','r')
 for x,nm,k in [(6,'Window centers in tissue','map'),(182,'Stromal five-gene score','score'),(358,'CD8 RNA by compartment','cd8')]:
  txt(x+77.5,31,nm,8,ink,'b','m')
  point_map(x,36,155,k)
  line(x,191,x+155,191,grid,.6)
 txt(84,205,'1,807 centers in dark blue',7.5,mut,'r','m')
 for i,z in enumerate(['#2A5793','#5085B2','#81ABCDE','#C4D1DB','#EEC29C','#E3864B','#BC4B1D']):fill(204+i*15.6,197,15.75,5.8,z)
 txt(201,202.5,'−2',7,mut,'r','r');txt(317,202.5,'+2',7,mut)
 txt(259,214,'Score (SD)',7,mut,'r','m')
 key(359,202,'E only 303',red,0,6.9);key(423,202,'S only 443',teal,0,6.9)
 key(359,214,'Both 559',navy,0,6.9);txt(433,214,'Neither 502',6.9,mut)
 line(6,224,514,224,grid)
 head(4,242,'B','Partial rank estimates under three eligibility rules')
 d=get('visium_patients').query("analysis=='expanded' & panel=='C10'")
 for j,(typ,xx) in enumerate([('CD8',[72,141,210]),('NK',[346,415,484])]):
  t=d[d.celltype==typ];txt(xx[1],257,f'{typ} markers   /   n = {len(t)}',8,ink,'b','m')
  pairplot(t,xx,264,348,(-.5,.83),[-.4,0,.4,.8],['S detected','Either','E detected'],[teal,navy,red],['rS','rA','rE'],15,'Partial rank r' if j==0 else '')
 line(6,381,514,381,grid)
 head(4,399,'C','Splitting counts before pooling windows')
 txt(514,398,'Median within-patient contrast',7.2,mut,'r','r')
 for typ,xx in [('CD8',128),('NK',356)]:
  d=get('split_patients')
  d=d[(d.reps>=160)&(d.celltype==typ)]
  txt(xx,413,typ+' markers   /   n = '+str(len(d)),7.8,ink,'b','m')
  fx=scale(-.37,.57,xx-86,xx+95)
  for k in [-.3,0,.3,.5]:
   line(fx(k),417,fx(k),467,axis if k==0 else sub,.6,[2,2] if k==0 else None)
   txt(fx(k),476,('0' if not k else fmt(k,1)),7,mut,'r','m')
  for r,field in enumerate(['same','opposite']):
   colr=navy if r==0 else violet
   y=429+r*25
   vals=d[field].to_numpy()
   rng=np.random.default_rng(51)
   for val,u in zip(vals,rng.uniform(-6,6,len(vals))):point(fx(val),y+u,1.75,colr,alpha=.56)
   med=np.median(vals)
   line(fx(med),y-8,fx(med),y+8,white,3);line(fx(med),y-8,fx(med),y+8,ink,1.5)
   txt(xx+102,y+2.6,fmt(med),7.55,colr,'b')
   if typ=='CD8':txt(38,y+2.5,['Same','Other'][r],7,colr,'b','r')
 txt(261,488,'S detected minus E detected (partial rank r)',7.5,mut,'r','m')
 finish()

def tissue(x,y,w):
 cells=pd.read_csv(D/'keren_example_cells.csv')
 z=pd.read_csv(D/'keren_example_grid.csv.gz')
 f=scale(0,800,0,w)
 pixels=(z.keep.to_numpy().astype(int)*(1+z.near.to_numpy().astype(int))).reshape(160,160)
 ok=z.eligible.to_numpy().reshape(160,160)
 pal=np.array([[255,255,255],[215,237,234],[242,215,198],[248,249,249],[245,244,242]],dtype='uint8')
 vals=np.where(ok,pixels,np.where(pixels==0,0,pixels+2))
 arr=pal[vals]
 im=Image.fromarray(arr).resize((800,800),Image.Resampling.NEAREST)
 c.drawImage(ImageReader(im),x,H-y-w,w,w)
 for b in z.loc[z.eligible,'bin'].unique():
  i,j=(b%1000,b//1000)
  px=x+i*w/8;py=y+j*w/8
  c.saveState();c.setLineWidth(.45);c.setStrokeColor(cc('#9CAFAD'));c.rect(px,H-py-w/8,w/8,w/8,fill=0,stroke=1);c.restoreState()
 for r in cells.sort_values('cell_type').itertuples():
  a,b=x+f(r.x),y+f(r.y)
  if r.cell_type=='CD4-T': point(a,b,1.12,violet,kind=1)
  else: point(a,b,1.25,navy,white)
 fill(x+w-59,y+w-14,59,14,white,alpha=.90)
 line(x+w-55,y+w-6,x+w-55+w/8,y+w-6,ink,1.55)
 txt(x+w-28,y+w-4,'100 µm',6.45,ink)
def fig3():
 start(3,530,'Side-specific selection in cell-resolved breast cancer imaging')
 head(4,15,'A','CD8 T cells near tumor cells')
 head(233,15,'B','A common test in two breast cancer series')
 x0=6;y0=29;w=199
 tissue(x0,y0,w)
 key(x0,243,'CD8 T cell',navy);key(111,243,'CD4 T cell',violet,1)
 fill(6,251,7,7,'#F2D7C6');txt(17,257,'Near (≤20 µm)',7.2,mut)
 fill(111,251,7,7,'#D7EDEA');txt(122,257,'Far (>20 µm)',7.2,mut)
 d1=get('mibi_patients').query("setting=='main'")
 d1=d1.dropna(subset=['rA','rS','rE'])
 t1=get('mibi_rank').query("setting=='main'").iloc[0]
 t2=None;data=[(d1,t1,'MIBI',navy)]
 if (T/'imc_rank.csv').exists():
  d2=get('imc_patients').query("setting=='main' & exposure=='CD4'").dropna(subset=['rA','rS','rE'])
  t2=get('imc_rank').query("setting=='main' & exposure=='CD4'").iloc[0]
  data.append((d2,t2,'IMC',violet))
 for j,(v,est,lab,cl) in enumerate(data):
  top=32+j*116
  txt(235,top+5,lab+'   /   n = '+str(len(v)),8.4,ink,'b')
  txt(508,top+5,f'{int(est.up)}/{int(est.n)} higher under far detection',7.1,mut,'r','r')
  lim=1.6
  if lim<max(abs(v.rS-v.rE)):lim=1.6
  fx=scale(-lim,lim,243,501)
  for q in np.arange(-math.floor(lim*2)/2,math.floor(lim*2)/2+.01,.5):
   line(fx(q),top+14,fx(q),top+68,axis if q==0 else sub,.65,[2,2] if q==0 else None)
   txt(fx(q),top+78,'0' if not q else fmt(q,1),7.15,mut,'r','m')
  ran=np.random.default_rng(j+225)
  for val in sorted((v.rS-v.rE).to_numpy()):
   point(fx(val),top+33+ran.uniform(-13,13),2.55 if len(v)<35 else 1.8,cl,white,alpha=.85)
  m=row(get('median_intervals'),dataset=lab,analysis='rank',stat='gap',label='main' if lab=='MIBI' else 'main_CD4')
  line(fx(m.low),top+59,fx(m.high),top+59,cl,1.35)
  for val in [m.low,m.high]:line(fx(val),top+56,fx(val),top+62,cl,1)
  point(fx(m.med),top+59,3.35,cl,white,kind=1)
  txt(372,top+95,f'Median  {fmt(m.med)}    ({fmt(m.low)} to {fmt(m.high)})',7.55,cl,'b','m')
 txt(372,258,'Far detected minus near detected (partial rank r)',7.25,mut,'r','m')
 line(6,270,514,270,grid)
 head(4,288,'C','Sensitivity to the distance threshold, window size and grid origin')
 ints=get('median_intervals')
 for j,(v,est,lab,cl) in enumerate(data):
  x0=128+j*198
  txt(x0+84,304,lab+'   /   log odds-ratio contrast',7.95,cl,'b','m')
  subrows=[(lbl,row(ints,dataset=lab,analysis='logit',stat='gap',label=k if lab=='MIBI' else k+'_CD4')) for lbl,k in [('20 µm, 100 µm grid','main'),('15 µm threshold','d15'),('25 µm threshold','d25'),('80 µm grid','size80'),('50 µm grid shift','shift')]]
  lo=min(e.low for _,e in subrows);hi=max(e.high for _,e in subrows)
  assert lo>-.8 and hi<1.5,(lo,hi)
  xmin=-.10;xmax=.50
  assert xmin<=lo<=hi<=xmax
  fx=scale(xmin,xmax,x0+3,x0+128)
  for val in np.arange(xmin,xmax+.01,.1):
   line(fx(val),311,fx(val),397,axis if abs(val)<.001 else sub,.65,[2,2] if abs(val)<.001 else None)
   if xmax-xmin>.7 and round(val*10)%2==1:continue
   txt(fx(val),407,fmt(val,1) if abs(val)>.01 else '0',6.85,mut,'r','m')
  for i,(lbl,r) in enumerate(subrows):
   y=319+i*17.4
   if j==0:txt(8,y+2.45,lbl,7.6,ink,'b' if i==0 else 'r')
   line(fx(r.low),y,fx(r.high),y,cl,1.05)
   for value in [r.low,r.high]:line(fx(value),y-2,fx(value),y+2,cl,.8)
   point(fx(r.med),y,3.55 if i==0 else 2.7,cl,white,kind=1 if i==0 else 0)
   txt(x0+178,y+2.35,'n = '+str(int(r.n)),7.15,mut,'r','r')
 txt(267,423,'Difference between area-adjusted allocation slopes (far detected minus near detected)',7.3,mut,'r','m')
 line(6,432,514,432,grid)
 head(4,449,'D','Pooled estimates after removing minimum positive-window requirements')
 ranks=get('pooled_sensitivity').query("scope=='shared'")
 for j,(where,sx) in enumerate([('MIBI',106),('IMC',317)]):
  subtab=ranks[ranks.platform==where];n=int(subtab.patients.iloc[0])
  txt(sx+85,463,where+f'   /   n = {n} patients',7.8,ink,'b','m')
  fx=scale(.7,1.17,sx,sx+91)
  for val in [.7,.8,.9,1,1.1]:
   line(fx(val),467,fx(val),514,axis if val==1 else sub,.65,[2,2] if val==1 else None)
   txt(fx(val),524,fmt(val,1),6.75,mut,'r','m')
  for i,(g,lab) in enumerate([('A','Either side'),('SP','Far detected'),('EP','Near detected')]):
   zz=row(subtab,gate=g);y=474+16*i
   if j==0:txt(8,y+2.5,lab,7.6,colors[i],'b')
   line(fx(zz.OR_lower),y,fx(zz.OR_upper),y,colors[i],1.05)
   for val in [zz.OR_lower,zz.OR_upper]:line(fx(val),y-2,fx(val),y+2,colors[i],.7)
   point(fx(zz.OR),y,2.85,colors[i],white,kind=i)
   txt(sx+96,y+2.4,f'{zz.OR:.3f} ({zz.OR_lower:.3f}–{zz.OR_upper:.3f})',6.9,ink)
  txt(sx+140,524,'Odds ratio (95% interval)',6.7,mut,'r','m')
 finish()
if __name__=='__main__':
 picks=sys.argv[1:] or ['1','2','3']
 for idx in picks:
  if idx not in ('1','2','3'): raise SystemExit('Usage: python3 plot/plates.py [1] [2] [3]')
  {'1':fig1,'2':fig2,'3':fig3}[idx]()
