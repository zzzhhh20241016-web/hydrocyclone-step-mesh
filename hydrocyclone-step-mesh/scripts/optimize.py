"""Run: python optimize.py fluid.step case.json NEW_OUTPUT"""
from pathlib import Path
import json,sys,shutil,math
import numpy as np
from wall import W,ZB,ZU
from build import build
from mesh_io import exterior,export
from det import metrics
from cad import read,require,fit
from q5_params import geo
ROOT=Path(__file__).resolve().parent
def dump(p,o):p.write_text(json.dumps(o,indent=2,ensure_ascii=False,default=float),encoding='utf8')
def wall_height(g,c):
 f=c.get('flow',{});scale=g['D']/150
 if 'yplus' not in f:return .2*scale,'Q9 scaled initial value only'
 nu=f['mu_Pa_s']/f['rho_kg_m3']
 if 'tau_Pa' in f:u=math.sqrt(f['tau_Pa']/f['rho_kg_m3']);src='wall shear input'
 elif 'u_tau_m_s' in f:u=f['u_tau_m_s'];src='friction velocity input'
 else:
  V=f['velocity_m_s'] if 'velocity_m_s' in f else f['flow_m3_h']/3600/(g['width']*g['height']*1e-6)
  re=V*2*g['width']*g['height']/(g['width']+g['height'])*.001/nu
  require(4000<=re<=100000 and f.get('smooth_water_proxy') is True,'Provide u_tau_m_s or tau_Pa for underflow wall')
  u=V*math.sqrt(.3164*re**(-.25)/8);src='smooth pipe inlet proxy only, NOT local CFD'
 require(nu>0 and u>0 and f['yplus']>0,'Check fluid inputs')
 return 2000*nu*f['yplus']/u,src
def plans(g,c):
 target=c['target'];budget=c.get('cap',math.floor(target*(1+c['tol'])))
 k=(target/219392)**(1/3); seen=set()
 minimum=c.get('min_layers',[12,69,8,12,16,11] if target>=215000 else [4,10,4,4,6,3])
 require(len(minimum)==6 and all(isinstance(t,int) and t>0 for t in minimum),'min_layers requires six positive integers')
 for dn,dm,de in [(0,0,0),(1,-1,0),(0,-1,1),(0,-2,0),(1,-2,1),(0,-1,0),(0,-3,2),(2,-3,1),(2,-4,2),(0,-4,0),(1,0,0),(-1,1,0),(-2,0,-1),(0,1,1),(0,2,0)]:
  n,m,e,l,i=[max(base,round(t*k)+offset) for base,t,offset in zip([minimum[0],minimum[3],minimum[5],minimum[2],minimum[4]],[12,16,11,8,16],[dn,dm,de,0,0])]
  fixed=1764*(n+l)+1548*(m+i)+756*e+284*i
  for a in [round((min(target,budget)-fixed)/1764),math.floor((min(target,budget)-fixed)/1764)]:
   total=fixed+1764*a;key=(n,a,l,m,i,e)
   if a>=minimum[1] and key not in seen and total<=budget and abs(total-target)<target*c['tol']:
    seen.add(key);yield key,total
def make(g,c,d,h):
 n,a,l,m,i,e=d
 lip=g['H']-g['insertion'];start=g['H']-g['height']
 lengths=[g['spigot'],g['cone'],lip,start-lip,g['height'],g['extension']]
 ref=[ZB-ZU,-ZB,30,75,45,40]
 q=c['growth'];first=g['spigot']/n
 lo,hi=first,first*q**a
 require(a*lo<=lengths[1]<=sum(first*q**j for j in range(1,a+1))+.000001,'growth infeasible')
 for _ in range(60):
  mid=(lo+hi)/2;v=np.minimum(mid,first*q**np.arange(1,a+1))
  if v.sum()>lengths[1]:hi=mid
  else:lo=mid
 low=np.array([6.30,5.95,5.40,4.65,3.55,2.25,1.25,.65])
 vectors=[np.ones(n),v,np.interp(np.linspace(0,7,l),np.arange(8),low),np.ones(m),np.ones(i),np.ones(e)]
 for name,w,L in zip(['spigot','cone','lower','middle','inlet','extension'],vectors,ref):W[name]=w*L/sum(w)
 p,hexes,reg=build()
 z=p[:,2].copy();r=np.linalg.norm(p[:,:2],axis=1);k=g['D']/150
 p[:,2]=np.interp(z,[ZU,ZB,0,30,105,150,190],[-sum(lengths[:2]),-g['cone'],0,lip,start,g['H'],g['H']+g['extension']])
 O=g['Do']/2;B=g['Do_outer']/2;U=g['Du']/2
 of=c.get('overflow_first_mm',.45*O/22.5)
 require(0<h<U/2 and 0<of<O/3,'first layer outside section')
 for t in np.unique(z):
  ix=np.where(z==t)[0];f=np.clip((t-ZB)/(-ZB),0,1)
  R=11.5+63.5*f;A=U+(75*k-U)*f
  # Preserve inlet nodes outside the barrel and the specified outer wall layer.
  old=[0,4.35+(22.5-4.35)*f,6+40*f,R-(.2+.45*f**.62),R,200]
  new=[0,4.35*U/11.5*(1-f)+O*f,6*U/11.5*(1-f)+B*f,A-(h+(.65*k-h)*f**.62),A,200*k]
  if f==1:
   old.insert(1,22.05);new.insert(1,O-of)
  require(min(np.diff(new))>0,'ring inversion')
  rad=np.interp(r[ix],old,new)
  p[ix,:2]*=(rad/np.maximum(r[ix],1e-16))[:,None]
 return p,hexes,reg,float(v[0]/first),float(v.max())
def grade(p,v,r):
 x=p[v];m,s=metrics(x);lo=np.full(len(x),np.inf);hi=np.zeros(len(x))
 for a,b in [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]:
  length=np.linalg.norm(x[:,a]-x[:,b],axis=1)
  lo=np.minimum(lo,length);hi=np.maximum(hi,length)
 ar=hi/np.maximum(lo,1e-18)
 def stats(b):return dict(hex=int(b.sum()),det=float(m[b].min()),sj=float(s[b].min()),ar=float(ar[b].max()),nonpositive=int((np.minimum(m[b],s[b])<=0).sum()))
 return dict(**stats(r>0),regions={name:stats(r==j) for j,name in enumerate('spigot cone lip overflow annulus feed'.split(),1)})
def run(step,config,out):
 out.mkdir(parents=True,exist_ok=False)
 c=dict(target=220000,tol=.03,growth=1.03,min_det=.6,min_sj=.6,max_ar=20,trials=6)
 c.update(json.loads(config.read_text(encoding='utf-8-sig')))
 require(0<c['tol']<1 and 1<=c['growth']<=1.2 and 0<c['target']<=1500000 and 1<=c['trials']<=20,'check input ranges')
 dump(out/'case.json',c)
 require(not out.is_relative_to(ROOT),'Output must be outside scripts')
 shutil.copytree(ROOT,out/'scripts',ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
 (out/'remesh.py').write_text('''from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/"scripts"))
from optimize import run
if len(sys.argv)!=3: raise SystemExit("python remesh.py model.step NEW_OUTPUT")
run(Path(sys.argv[1]).resolve(),base/"case.json",Path(sys.argv[2]).resolve())
''',encoding='utf8')
 s,g,org,B=read(step,out)
 for key,val in c.get('geometry',{}).items():
  require(key in g and abs(g[key]-val)<=.02,f'CAD mismatch {key}: STEP={g.get(key)} input={val}')
 h,src=wall_height(g,c)
 dump(out/'wall.json',dict(first_mm=h,basis=src,actual_yplus='Fluent verification required'))
 best=None;logs=[]
 for d,total in list(plans(g,c))[:c['trials']]:
  entry=dict(layers=d,expected=total);logs.append(entry)
  try:
   p,v,r,q,mx=make(g,c,d,h);require(len(v)==total,'topology count mismatch')
   t=grade(p,v,r);entry.update(t,ratio=q,max_cone_mm=mx)
   ok=t['nonpositive']==0 and t['det']>c['min_det'] and t['sj']>c['min_sj'] and t['ar']<=c['max_ar']
   entry['pass']=ok
   score=(round(min(t['sj'],t['det']),3),-round(t['ar'],2),-mx,-abs(total-c['target']))
   if ok and (best is None or score>best[0]):best=(score,p,v,entry)
  except ValueError as exc:entry['reason']=str(exc)
  dump(out/'trials.json',logs)
 require(best is not None,'No feasible candidate. Review budget, growth, topology and wall constraints.')
 _,p,v,entry=best;f=exterior(v);fam=np.ones(len(f),int)
 for num,axis,value in [(2,0,72*g['D']/150),(3,2,p[:,2].max()),(4,2,p[:,2].min())]:
  fam[(np.abs(p[f,axis]-value)<1e-5).all(1)]=num
 require(np.bincount(fam).tolist()[2:]==[6*entry['layers'][4],756,1764],'boundary counts')
 p=p@B+org
 report=fit(s,p,v,f);dump(out/'fit.json',report)
 require(report['max_mm']<=c.get('fit_mm',.1) and report['relative_volume_error']<.01,'CAD mismatch. Refit inlet or change template.')
 raw=export(p,v,f,fam)
 (out/'candidate.uns').write_bytes(raw)
 dump(out/'selected.json',entry)
 from audit import check
 require(check(out/'candidate.uns',len(f),c['max_ar'],limits=c),'Independent audit failed, do not release')
 print('Offline candidate',len(v),'hex',entry['layers'],report)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Run without -O')
 run(*map(lambda x:Path(x).resolve(),sys.argv[1:]))
