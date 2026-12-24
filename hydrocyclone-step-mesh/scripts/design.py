import numpy as np
def angles():
 a=np.arange(-45,315,5,dtype=float)
 d=np.array([1.48,1.94,2.57,3.35,4.2,5.2,6.1,6.9,7.4,7.35,6.9,6.25,5.65,5.1])
 a[40:54]=150+70*np.cumsum(d)/sum(d)
 a[34:39]=[125.4,131.3,137.2,142.8,147.0]
 a[55:59]=[232,240,246,249]
 return a
