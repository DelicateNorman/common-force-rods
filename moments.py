"""Direct control minimization on finite bins using folded-force constraints."""
import numpy as np
from scipy.linalg import solve
from math import gcd

def cost(p,q,k):
    assert gcd(p,q)==1 and k>=0
    N=p+q+k
    t=np.arange(N)
    M=np.zeros((p+q+1,N))
    M[t%p,t]=1
    M[p+t%q,t]=1
    M[-1]=-t/N
    # Discard one force-sum equation implied by the others.
    Q=np.delete(M,-2,axis=0)
    b=np.zeros(p+q)
    b[-1]=p*q/N
    f=Q.T@solve(Q@Q.T,b,assume_a='pos')
    assert np.max(np.abs(M[:-1]@f))<1e-10
    assert abs(t@f+p*q)<1e-8
    return f@f

def ratio(p,q,m,n):
    k=m*p+n*q
    x,y,z=(cost(p,q,k+i) for i in (-1,0,1))
    return (x-2*y+z)/(x-z)

if __name__=='__main__':
    import json
    from pathlib import Path
    data=json.loads(Path(__file__).with_name('strip.json').read_text())
    print('Integer pair, ratio from finite bins, ratio from infinite strip certificate')
    for row in data:
        a,b,c,h,m,n=row['case']
        p,q={5:(55,89),2:(28,99),3:(112,153)}[c]
        x=ratio(p,q,m,n)
        y=row['nearest']/1e10
        assert abs(x-y)<1e-9
        print('%4d %4d  % .10f   % .10f'%(m,n,x,y))
