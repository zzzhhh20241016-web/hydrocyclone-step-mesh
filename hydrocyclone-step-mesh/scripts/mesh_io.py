"""HC150 only. Experimental writer for the big-endian ICEM domain revision
seen in the input project. Not a general-purpose ANSYS file converter.
Run with --from-grid PATH/grid.npz --out new.uns or check an existing UNS.
"""
import struct,sys,argparse,hashlib,json
from pathlib import Path
import numpy as np
pack=lambda *x:struct.pack('>'+str(len(x))+'I',*x)
widths={6:8,14:4,2:2,1:1}

def encode(points,sections,sets,stamp):
    data=bytearray(points.tobytes()+pack(len(points)))
    head=[]
    for k,rows in sections:
        data.extend(rows.astype('>i4',copy=False).tobytes())
        head.extend([k,len(rows)])
    pos=len(data)+36
    first=pack(3,stamp,2,0,len(sets),pos+len(head)*4,len(points),len(sections),pos)
    data.extend(pack(*head))
    for name,dim,kind,number,values in sets:
        data.extend(pack(len(name),dim,*([0]*10),kind,number,0))
        data.extend(name)
        if kind==1:data.extend(values.astype('>i4',copy=False).tobytes())
    return first+data

def decode(raw):
    hdr=struct.unpack_from('>9I',raw)
    ver,stamp,flag,_,ns,meta,n,nsec,offset=hdr
    if (ver,flag)!=(3,2) or not(0<n<3000000 and 0<nsec<32 and 0<ns<500 and offset+nsec*8==meta<len(raw)):
        raise ValueError('Unsupported UNS variant. Inspect in ICEM.')
    points=np.frombuffer(raw,[('id','>i4'),('xyz','>f8',3)],n,36)
    pos=36+28*n
    assert struct.unpack_from(">I",raw,pos)[0]==n
    pos+=4
    sec=[]; sets=[]
    for i in range(nsec):
        k,num=struct.unpack_from('>2I',raw,offset+8*i)
        w=widths[k]+2
        rows=np.frombuffer(raw,'>i4',num*w,pos).reshape(num,w)
        sec.append((k,rows));pos+=num*w*4
    assert pos==offset
    for _ in range(ns):
        h=struct.unpack_from('>15I',raw,meta);meta+=60
        name=raw[meta:meta+h[0]];meta+=len(name)
        kind,num=h[12:14]
        assert kind in (1,4)
        vals=None
        if kind==1:
            vals=np.frombuffer(raw,'>i4',num,meta);meta+=4*num
        sets.append((name,h[1],kind,num,vals))
    assert meta==len(raw)
    return points,sec,sets,stamp

def exterior(v):
    f=v[:,[[0,1,2,3],[7,6,5,4],[4,5,1,0],[5,6,2,1],[6,7,3,2],[7,4,0,3]]].reshape(-1,4)
    a=np.ascontiguousarray(np.sort(f,axis=1)).view('V16').ravel()
    i=a.argsort();eq=a[i[1:]]==a[i[:-1]]
    assert not (eq[:-1]&eq[1:]).any()
    return f[i[~(np.r_[eq,False]|np.r_[False,eq])]]

def export(p,v,f,family):
    v=v.astype('i')
    h=np.c_[1+np.arange(len(v)),np.full(len(v),5),v]
    q=np.c_[1+len(v)+np.arange(len(f)),family,f]
    points=np.empty(len(p),dtype=[('id','>i4'),('xyz','>f8',3)])
    points['id']=np.arange(len(p));points['xyz']=p
    sets=[(name,0,4,k,None) for k,name in enumerate([b'DEFAULT',b'WALL',b'INLET',b'OVERFLOW',b'UNDERFLOW',b'FLUID'])]
    surface=np.unique(f); interior=np.setdiff1d(np.arange(len(p)),surface)
    for dim,name,ids in [(2,b'surface nodes',surface),(3,b'volume nodes',interior)]:
        sets.append((name,dim,1,len(ids),ids))
    raw=encode(points,[(6,h),(14,q)],sets,1798027200)
    pts,sec,_,_=decode(raw)
    assert np.array_equal(pts['xyz'],p) and np.array_equal(dict(sec)[6],h) and np.array_equal(dict(sec)[14],q)
    return raw
