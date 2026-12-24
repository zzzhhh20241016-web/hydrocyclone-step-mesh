from q5_params import *
import numpy as np
W=get_q5_distributions()
R=22.5+np.cumsum(W['lip']+W['annulus'])
def axial():
 z=[ZU]
 for k,h in zip(['spigot','cone','lower','middle','inlet','extension'],[ZB,0,30,105,150,190]):
  z.extend(z[-1]+np.cumsum(W[k]));z[-1]=h
 return np.array(z),[0,*range(12,45,4),45,46,*range(48,81,4),81,*range(82,90),*range(105,122),132]
def fractions():
 d=np.arange(-9,9)/9
 gap=22.5-11*np.sqrt(1+d*d)
 a=np.array([np.cumsum(geo(6,v,.45)[::-1])/v for v in gap]).T
 return np.tile(a,(1,4))[:,:,None]
T=fractions()
from pathlib import Path
import json
CONTROL=json.loads(Path(__file__).with_name("control.json").read_text())
SHIFT=np.array(CONTROL["shift"])
def radial(xy,r):
 if r>=75-1e-8:return xy.copy()
 f=(r-11.5)/63.5
 c=cone_core_half_width((1-f)*ZB)
 a=xy.copy();a[:361]*=c/11
 g=np.arange(361).reshape(19,19)
 square=a[np.r_[g[:-1,-1],g[-1,:0:-1],g[-1:0:-1,0],g[0,:-1]]]
 unit=xy[721:793]/22.5
 for k,t in enumerate(T):
  w=t*f+(k+1)/6*(1-f)
  a[361+k*72:433+k*72]=square*(1-w)+w*unit*(4.35*(1-f)+22.5*f)
 a[361:649]+=SHIFT*f
 for k,v in enumerate(np.r_[np.linspace(4.35,6.0,4)[1:],11.5-np.r_[np.cumsum(geo(11,5.5,.2))[:-1][::-1],0.]]):
  sl=slice(793+72*k,865+72*k)
  a[sl]=xy[sl]*f+xy[sl]/R[k]*v*(1-f)
 a[1657:1729]=xy[1657:1729]/R[-2]*(r-(.20+.45*f**.62))
 return a
