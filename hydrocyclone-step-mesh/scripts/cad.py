"""Read a single fluid STEP solid. Frame origin at the cone shoulder."""
import cadquery as cq,numpy as np,json,hashlib
from pathlib import Path
def require(ok,msg):
 if not ok: raise ValueError(msg)
def read(file,out):
 s=cq.importers.importStep(str(file)).val()
 faces=s.Faces()
 def circle(e):return [round(e.radius(),7),*np.round(e.arcCenter().toTuple(),7)]
 rings=np.unique([circle(e) for e in s.Edges() if e.geomType()=='CIRCLE'],axis=0)
 info=dict(source_sha256=hashlib.sha256(Path(file).read_bytes()).hexdigest(),units='mm',solids=len(s.Solids()),volume=s.Volume(),valid=s.isValid(),rings=rings.tolist(),faces=[dict(id=i,kind=f.geomType(),area=f.Area(),center=f.Center().toTuple()) for i,f in enumerate(faces)])
 (out/'cad.json').write_text(json.dumps(info,indent=2))
 require(info['solids']==1 and info['valid'] and info['volume']>0,'Need one valid closed fluid volume')
 cones=[f for f in faces if f.geomType()=='CONE']
 require(cones,'Identify cone manually from cad.json')
 ends=np.unique([circle(e) for f in cones for e in f.Edges() if e.geomType()=='CIRCLE'],axis=0)
 require(len(ends)==2,'Multiple or clipped cones need new blocks')
 u,R=ends[:,0];org=ends[1,1:];z=org-ends[0,1:];L=np.linalg.norm(z);z=z/L
 rel=rings[:,1:]-org
 axial=np.linalg.norm(np.cross(rel,z),axis=1)<1e-4
 rr=rings[axial,0];zz=np.round(rel[axial]@z,6)
 radii=np.unique(rr);require(len(radii)==4 and u==radii[0] and R==radii[-1],'Review coaxial ring topology')
 _,o,b,_=radii
 top=zz[rr==R].max();lip=zz[rr==o].min();end=zz[rr==o].max();base=zz[rr==u].min()
 planes=[f for f in faces if f.geomType()=='PLANE' and abs(np.dot(f.normalAt().toTuple(),z))<1e-6]
 feed=[f for f in planes if abs(abs(np.dot(np.array(f.Center().toTuple())-org,f.normalAt().toTuple()))-R*72/75)<.02]
 require(len(feed)==1,'Inlet footprint is not the Q9 family. Refit inlet.')
 inlet=feed[0];x=np.array(inlet.normalAt().toTuple());y=np.cross(z,x)
 B=np.array([x,y,z]);corners=(np.array([v.toTuple() for v in inlet.Vertices()])-org)@B.T
 start=corners[:,2].min();k=R/75
 require(0<lip<start<top<end and base<-L and np.allclose([corners[:,0].mean(),corners[:,1].min(),corners[:,1].max(),corners[:,2].max()],[72*k,-143*k,-106*k,top],atol=.01),'Rebuild inlet or axial topology')
 g=dict(D=2*R,Do=2*o,Do_outer=2*b,Du=2*u,H=top,cone=L,angle=float(np.degrees(2*np.arctan((R-u)/L))),spigot=-base-L,insertion=top-lip,extension=end-top,width=37*k,height=top-start)
 info.update(geometry=g,origin=org.tolist(),basis=B.tolist())
 (out/'cad.json').write_text(json.dumps(info,indent=2))
 return s,g,org,B

def fit(s,p,v,faces):
 # Check sample distances to trimmed CAD faces and volume closure.
 shell=cq.Compound.makeCompound(s.Faces())
 ids=np.unique(faces)
 ids=ids[np.linspace(0,len(ids)-1,min(160,len(ids)),dtype=int)]
 ds=[shell.distance(cq.Vertex.makeVertex(*p[i])) for i in ids]
 volume=0.
 for a,b,c,d in [(0,3,2,1),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)]:
  A,C=p[v[:,a]],p[v[:,c]]
  volume+=np.einsum('ij,ij->',A,np.cross(p[v[:,b]]-p[v[:,d]],C))/6
 return dict(samples=len(ds),max_mm=max(ds),volume_mm3=float(volume),relative_volume_error=abs(volume/s.Volume()-1))
