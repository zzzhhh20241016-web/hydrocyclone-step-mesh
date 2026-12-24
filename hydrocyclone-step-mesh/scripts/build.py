from wall import SHIFT,R,axial,radial,W,T
from design import angles
import numpy as np
def ray(t):return np.column_stack((np.cos(np.radians(t)),np.sin(np.radians(t))))
def planar():
    a=np.linspace(-1,1,19)
    x=11*a
    g=np.arange(361).reshape(19,19)
    edges=np.r_[g[:-1,-1],g[-1,:0:-1],g[:0:-1,0],g[0,:-1]]
    p=np.stack(np.meshgrid(x,x),-1).reshape(-1,2)
    q=[np.stack([g[:-1,:-1],g[:-1,1:],g[1:,1:],g[1:,:-1]],-1).reshape(-1,4)]
    unit=ray(np.arange(-45,315,5))
    square=p[edges]
    rings=[(1-w)*square+w*22.5*unit for w in T]
    rings+= [r*ray(np.arange(-45,315,5)+(angles()-np.arange(-45,315,5))*(r-22.5)/52.5) for r in R]
    for ring in rings:
        nxt=len(p)+np.arange(72)
        q.append(np.stack([edges,nxt,np.roll(nxt,-1),np.roll(edges,-1)],1))
        edges=nxt
        p=np.vstack((p,ring))
    q=np.vstack(q)
    p[361:649]+=SHIFT
    return p,q,edges

def build():
    p,q,edge=planar()
    from wall import CONTROL
    part={key:np.array(CONTROL[key]) for key in ("p","f")}
    j=part['p'];fq=part['f']
    bodymap={tuple(np.round(p[i],6)):i for i in edge}
    joint=np.array([bodymap.get(tuple(np.round(v,6)),-1) for v in j])
    assert (joint>=0).sum()==21
    full=np.vstack([p,j[joint<0]])
    joint[joint<0]=len(p)+np.arange(sum(joint<0))
    feed=joint[fq]
    zb=-360.126395545717;z0=-388.276909177055
    z,_=axial()
    core=q[:756];outer=q[972:]
    blocks=[];coords=[];regions=[];n=0;prev=None
    for i,h in enumerate(z):
        r=np.interp(h,[zb,0],[11.5,75])
        active= q if h<=30 else core if h>150 else np.vstack([core,outer,feed]) if h>=105 else np.vstack([core,outer])
        use=np.unique(active)
        ind=np.full(len(full),-1,int);ind[use]=np.arange(len(use))+n
        coords.append(np.c_[radial(full[use],r),np.full(len(use),h)])
        n+=len(use)
        if i:
            mid=(z[i-1]+h)/2
            layer=[(q,1 if mid<zb else 2 if mid<0 else 3)] if mid<30 else [(core,4)]
            if 30<mid<150:layer.append((outer,5))
            if 105<mid<150:layer.append((feed,6))
            for quads,reg in layer:
                blocks.append(np.column_stack([prev[quads],ind[quads]]))
                regions.extend([reg]*len(quads))
        prev=ind
    p=np.vstack(coords);v=np.vstack(blocks).astype('i'); reg=np.array(regions)
    # Use the same straight axial edges as the Q9 blocking between cone stations.
    cuts=[len(W["spigot"])+k for k in range(len(W["cone"])+1)]
    for lo,hi in zip(cuts,cuts[1:]):
        a,b=p[p[:,2]==z[lo],:2],p[p[:,2]==z[hi],:2]
        for k in range(lo+1,hi):
            t=(z[k]-z[lo])/(z[hi]-z[lo])
            p[p[:,2]==z[k],:2]=(1-t)*a+t*b
    assert v.min()==0 and len(np.unique(v))==len(p)
    return p,v,reg
if __name__=='__main__':
    p,v,reg=build()
    print(p.shape,v.shape,np.bincount(reg))
    np.savez('grid.npz',p=p,v=v,reg=reg)
