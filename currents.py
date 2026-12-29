import json
from math import floor,ceil,sqrt
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components
import numpy as np
def current(A,m,n,N=128,extra=False):
    D=(m+1)*A+n+1
    edges=[(i,j) for i in range(-N,N+1)
           for j in range(ceil(-i*A-1e-10),floor(D-i*A+1e-10)+1)]
    L=sorted(set(i for i,j in edges))
    R=sorted(set(j for i,j in edges))
    idx={x:i for i,x in enumerate(L)}
    jdx={y:len(L)+k for k,y in enumerate(R)}
    p=[idx[i] for i,j in edges]
    q=[jdx[j] for i,j in edges]
    B=coo_matrix(([1]*len(edges)+[-1]*len(edges),(p+q,list(range(len(edges)))*2)),shape=(len(L)+len(R),len(edges))).tocsr()
    M=(B@B.T).tocsr()
    _,labs=connected_components(M)
    keep=np.flatnonzero(labs==labs[idx[0]])
    keep=keep[keep!=jdx[0]]
    b=np.zeros(M.shape[0])
    b[idx[0]]=1
    a=np.zeros_like(b)
    a[keep]=spsolve(M[keep,:][:,keep],b[keep])
    if extra:
        print([(i,round(a[idx[i]],5)) for i in range(-10,20)])
        print([(j,round(a[jdx[-j]],5)) for j in range(-10,20)])
    assert labs[idx[m+1]]==labs[jdx[n+1]]
    return -(a[idx[m+1]]-a[jdx[n+1]])/(1-a[idx[0]])
if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('strip.json').read_text())
    for row in data:
        a,b,c,q,m,n=row['case']
        A=(a+b*sqrt(c))/q
        val=current(A,m,n)
        err=val-row['nearest']/1e10
        print(m,n,val,err)
        assert abs(err)<5e-11
