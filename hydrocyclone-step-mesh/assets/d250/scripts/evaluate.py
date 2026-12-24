"""Reader for the verified D250 big-endian ICEM UNS variant only."""
import struct, csv
from pathlib import Path
import numpy as np

def read(path):
    data=Path(path).read_bytes()
    ver,_,_,_,_,_,n,_,offset=struct.unpack_from('>9I',data)
    if ver!=3 or not 0<n<3000000 or offset+32>len(data):
        raise ValueError('UNS header / version unsupported')
    t,h,s,f,line,nl,point,npnt=struct.unpack_from('>8I',data,offset)
    start=40+28*n
    if (t,s,line,point)!=(6,14,2,1) or not h*f or start+40*h+24*f+16*nl+12*npnt!=offset:
        raise ValueError('UNS layout unsupported: expected HEXA, QUAD, BAR, POINT')
    nodes=np.frombuffer(data,[('id','>i4'),('xyz','>f8',3)],n,36)
    p=nodes['xyz'].astype(float)
    hexes=np.frombuffer(data,'>i4',10*h,start).reshape(h,10)
    faces=np.frombuffer(data,'>i4',6*f,start+40*h).reshape(f,6)
    if not np.array_equal(nodes['id'],np.arange(n)) or not np.isfinite(p).all():
        raise ValueError('Invalid coordinates or indexing')
    for block in (hexes,faces):
        if block[:,2:].min()<0 or block[:,2:].max()>=n: raise ValueError('Invalid connectivity')
    if len(np.unique(hexes[:,1]))!=1 or len(np.unique(faces[:,1]))!=4:
        raise ValueError('Expected one volume and four surface groups')
    return p,hexes[:,2:].astype('i'),faces[:,2:].astype('i'),faces[:,1]
def quality(x):
    scores=[]
    for i in range(8):
        j=i//4*4
        u,w,t=[x[:,k]-x[:,i] for k in (j+(i+1)%4,j+(i-1)%4,i^4)]
        det=(1 if i<4 else -1)*np.sum(np.cross(u,w)*t,axis=1)
        scores.append(det/np.maximum(1.e-20,np.linalg.norm(u,axis=1)*np.linalg.norm(w,axis=1)*np.linalg.norm(t,axis=1)))
    return np.min(scores,axis=0)

def keys(x):
    return np.ascontiguousarray(np.sort(x,axis=1)).view('V16').ravel()

def evaluate(path,folder):
    p,v,q,g=read(path)
    faces=np.vstack([v[:,[0,1,2,3]],v[:,[4,5,6,7]]]+[v[:,[i,(i+1)%4,(i+1)%4+4,i+4]] for i in range(4)])
    a,c=np.unique(keys(faces),return_counts=True)
    if c.max()>2 or not np.array_equal(a[c==1],np.sort(keys(q))): raise ValueError('Boundary/topology mismatch')
    del faces,a,c
    # Identify openings by plane so family numbering can vary.
    result=dict(nodes=len(p),hex=len(v),quads=len(q))
    for name,axis,plane,target in [('inlet',0,-209,2640),('overflow',2,460,7839.2),('underflow',2,-707.77179,3841.32)]:
        sel=(abs(p[q,axis]-plane)<.005).all(axis=1)
        y=p[q[sel]]
        area=np.linalg.norm(np.cross(y[:,2]-y[:,0],y[:,3]-y[:,1]),axis=1).sum()/2
        if abs(area/target-1)>.01 or len(np.unique(g[sel]))!=1 or np.count_nonzero(g==g[sel][0])!=len(y):
            raise ValueError('Opening area or group mismatch: '+name)
        result[name]=len(y)
    scores=np.concatenate([quality(p[v[i:i+25000]]) for i in range(0,len(v),25000)])
    if not np.isfinite(scores).all(): raise ValueError('Nonfinite score')
    with (folder/'worst.csv').open('w',newline='') as out:
        w=csv.writer(out); w.writerow(['record_1based','scaled_J','X_mm','Y_mm','Z_mm'])
        for i in np.argsort(scores)[:30]: w.writerow([i+1,scores[i],*p[v[i]].mean(0)])
    result.update(minJ=float(scores.min()),p01=float(np.percentile(scores,1)),below05=int(sum(scores<.5)),nonpositive=int(sum(scores<=0)))
    return result

if __name__=='__main__':
    import argparse,json
    ap=argparse.ArgumentParser(description="D250 UNS independent screen")
    ap.add_argument('mesh',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--target',type=int,default=204230)
    ap.add_argument('--tol',type=float,default=.03)
    ap.add_argument('--min-j',type=float,default=.339236)
    ap.add_argument('--max-bad',type=int,default=8)
    args=ap.parse_args()
    if args.target<=0 or not 0<=args.tol<1 or not 0<=args.min_j<=1 or args.max_bad<0:ap.error('Invalid limits')
    args.out.mkdir(parents=True,exist_ok=False)
    r=evaluate(args.mesh,args.out)
    r['relative_error']=abs(r['hex']/args.target-1)
    r['screen_pass']=bool(r['nonpositive']==0 and r['below05']<=args.max_bad and r['minJ']>=args.min_j and r['relative_error']<=args.tol)
    s=json.dumps(r,indent=2)
    (args.out/'quality.json').write_text(s)
    print(s)
    if not r['screen_pass']:raise SystemExit(2)
