import numpy as np
def metrics(A):
 s=[];j=[]
 for i in range(8):
  a=4*(i//4)
  u,w,t=[A[:,k]-A[:,i] for k in (a+(i+1)%4,a+(i-1)%4,i^4)]
  d=(1 if i<4 else -1)*(np.cross(u,w)*t).sum(1)
  j.append(d);s.append(d/np.linalg.norm(u,axis=1)/np.linalg.norm(w,axis=1)/np.linalg.norm(t,axis=1))
 return np.min(j,0)/np.max(j,0),np.min(s,0)
if __name__=='__main__':
 from build import build
 p,v,r=build()
 m,q=metrics(p[v])
 for i in range(1,7):
  k=m[r==i];print(i,k.min(),(k<.5).sum(),(k<.6).sum(),q[r==i].min())
 print(np.histogram(m,np.arange(0,1.05,.05))[0]);print(p[v[m.argmin()]])
