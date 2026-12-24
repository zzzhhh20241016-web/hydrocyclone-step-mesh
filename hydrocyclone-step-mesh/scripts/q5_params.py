"""HC150 Q9 length unit: mm. No third-party dependencies."""
from math import log
from itertools import accumulate
ZB=-360.126395545717
ZU=-388.276909177055
def geo(n,L,h):
    lo,hi=1.,3.
    assert n*h<=L
    for _ in range(80):
        q=(lo+hi)/2
        if sum(h*q**k for k in range(n))>L:hi=q
        else:lo=q
    v=[h*q**k for k in range(n)]
    assert abs(sum(v)-L)<1e-8
    return v
def cone_core_half_width(z):
    r=max(11.5,min(75.,75+63.5*z/(-ZB)))
    return 11.*(r/75.)**(log(2/11)/log(11.5/75))

def capped(n,L,h):
    lo,hi=h,20.
    for _ in range(80):
        mid=(lo+hi)/2
        v=[min(mid,h*1.03**i) for i in range(n)]
        if sum(v)>L:hi=mid
        else:lo=mid
    return v
def get_q5_distributions():
    w=[.65,1.10,1.9,3.2,4.85]
    a=w+[5.6]+w[::-1]
    h=(ZB-ZU)/12
    return dict(ogrid=geo(6,11.5,.45)[::-1],lip=[23.5/3]*3,annulus=a,
      spigot=[h]*12,cone=capped(69,-ZB,h*1.03),lower=[6.30,5.95,5.40,4.65,3.55,2.25,1.25,.65],
      middle=[75/16]*16,inlet=[45./16]*16,extension=[40/11]*11)
