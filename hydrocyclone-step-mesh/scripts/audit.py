"""Run python audit_q5.py native.uns in a fresh run folder. No third-party packages."""
import sys,struct,csv,math,json,collections
from pathlib import Path
def sub(a,b):return a[0]-b[0],a[1]-b[1],a[2]-b[2]
def metrics(x):
 jac=[];sj=[];edges=[];cs=-1.
 for i,o in enumerate(x):
  base=4*(i//4)
  a,b,c=sub(x[base+(i+1)%4],o),sub(x[base+(i-1)%4],o),sub(x[i^4],o)
  t=(1 if i<4 else -1)*(c[0]*(a[1]*b[2]-a[2]*b[1])+c[1]*(a[2]*b[0]-a[0]*b[2])+c[2]*(a[0]*b[1]-a[1]*b[0]))
  la,lb,lc=math.hypot(*a),math.hypot(*b),math.hypot(*c)
  edges.extend((la,lc))
  d=la*lb*lc
  if d:
   for u,v,l in ((a,b,la*lb),(b,c,lb*lc),(c,a,lc*la)):
    cs=max(cs,(u[0]*v[0]+u[1]*v[1]+u[2]*v[2])/l)
  else:cs=1.
  jac.append(t);sj.append(t/d if d else -1.)
 return (min(jac)/max(jac) if max(jac)>0 else -1.),min(sj),max(edges)/min(edges) if min(edges)>0 else float("inf"),math.degrees(math.acos(min(1.,cs)))
def check(path,quads=None,max_ar=20.,min_angle=None,limits=None):
 cfg=limits or dict(target=220000,tol=.03,cap=220000,min_det=.6,min_sj=.6)
 peak=0.;amin=180.;over=0;nj=0;worst_ar=None
 data=path.read_bytes()
 ver,_,fmt,_,ns,meta,n,parts,pos=struct.unpack_from('>9I',data)
 if ver!=3 or fmt!=2 or meta!=pos+8*parts or not (0<n<3000000 and 0<parts<40 and meta<len(data)) or struct.unpack_from('>I',data,36+n*28)[0]!=n:raise ValueError('Unsupported UNS layout. Export ICEM unstructured binary v3.')
 pts=[r[1:] for r in struct.iter_unpack('>i3d',memoryview(data)[36:36+28*n])]
 if not all(math.isfinite(t) for p in pts for t in p):raise ValueError('Nonfinite coordinates')
 k=40+n*28;bad=[];nc=0;mins=[float('inf')]*2;negative=0;nf=0;worst=None;below=0
 for s in range(parts):
  typ,num=struct.unpack_from('>II',data,pos+8*s)
  if typ not in (1,2,6,14):raise ValueError('Unexpected section type '+str(typ))
  width={1:1,2:2,6:8,14:4}[typ]+2
  end=k+4*width*num
  if end>pos:raise ValueError('Truncated data')
  if typ==14:nf+=num
  if typ==6:
   for row in struct.iter_unpack('>10i',memoryview(data)[k:end]):
    ids=row[2:]
    if min(ids)<0 or max(ids)>=n:raise ValueError('Invalid connectivity')
    x=[pts[i] for i in ids];m,q,ar,ang=metrics(x)
    fail=m<=cfg["min_det"] or q<=cfg["min_sj"] or ar>max_ar or (min_angle is not None and ang<min_angle)
    nj+=min(m,q)<=.6;over+=ar>max_ar;amin=min(amin,ang)
    nc+=1;negative+=min(m,q)<=0;below+=m<=.6
    if m<mins[0] or ar>peak or fail:
     record=[row[0],m,q,ar,ang,*[sum(c)/8 for c in zip(*x)]]
     if m<mins[0]:worst=record
     if ar>peak:peak=ar;worst_ar=record
     if fail:bad.append(record)
    mins=[min(mins[0],m),min(mins[1],q)]
  k=end
 if k!=pos or not nc:raise ValueError('Missing or incomplete hex data')
 ok=not bad and abs(nc-cfg["target"])<cfg["target"]*cfg["tol"] and nc<=cfg.get("cap",float("inf")) and (quads is None or nf==quads)
 info=dict(file=path.name,hexa=nc,nodes=n,quads=nf,min_det=mins[0],min_scaled_J=mins[1],nonpositive=negative,det_le_06=below,either_le_06=nj,max_AR=peak,min_angle_deg=amin,AR_limit=max_ar,AR_exceeded=over,worst_AR_row=worst_ar,angle_limit=min_angle,expected_quads=quads,bad=len(bad),worst_det_row=worst,quality_and_count='PASS' if ok else 'FAIL')
 base=path.with_suffix('')
 with open(str(base)+'_bad.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow('element_id Det2x2x2 ScaledJacobian AR MinAngleDeg x_mm y_mm z_mm'.split());w.writerows(sorted(bad,key=lambda r:(-r[3],r[1])))
 Path(str(base)+'_quality.json').write_text(json.dumps(info,indent=2),encoding='utf-8')
 print(info['quality_and_count'],'hex',nc,'minDet',round(mins[0],7),'minSJ',round(mins[1],7),'nonpositive',negative,'maxAR',round(peak,4),'minAngle',round(amin,3),'bad',len(bad))
 return ok
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser()
 ap.add_argument('path',type=Path)
 ap.add_argument('--config',type=Path)
 ap.add_argument('--quads',type=int)
 ap.add_argument('--max-ar',type=float,default=20.)
 ap.add_argument('--min-angle',type=float)
 a=ap.parse_args()
 if not 0<a.max_ar<math.inf or a.min_angle is not None and not 0<=a.min_angle<=180:ap.error('Invalid limit')
 cfg=json.loads(a.config.read_text(encoding='utf8')) if a.config else None
 sys.exit(0 if check(a.path,a.quads,cfg['max_ar'] if cfg else a.max_ar,a.min_angle,cfg) else 2)
