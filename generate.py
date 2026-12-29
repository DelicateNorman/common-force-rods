"""Construct approximate finite-column solutions. Only verify.py is needed for rigor."""
from mpmath import mp
from verify import cases, scale, geometry, stencil, validate
import json
from pathlib import Path
mp.dps=85
def trial(case,L):
    a,b,c,q,m,n=case
    A=(a+b*mp.sqrt(c))/q
    inside,norm=geometry(case)
    xy=[(i,j) for i in range(-L,L+1)
        for j in range(-i-1 if i>=0 else -1,abs(i)+abs(m)+abs(n)+3) if inside(i,j)]
    N=len(xy)
    ids={pair:k for k,pair in enumerate(xy)}
    cols=[{} for _ in xy]
    rhs=[mp.mpf(0)]*N
    rhs[ids[0,0]]=mp.mpf(1)
    for k,(i,j) in enumerate(xy):
        for x,y,t in stencil(i,j):
            if (x,y) in ids and ids[x,y]>=k: cols[k][ids[x,y]]=mp.mpf(t)
    for k in range(N):
        h=cols[k]
        for r in h:
            if r<=k: continue
            w=h[r]/h[k]
            rhs[r]-=w*rhs[k]
            for v in h:
                if v>=r: cols[r][v]=cols[r].get(v,0)-h[v]*w
    for k in reversed(range(N)):
        rhs[k]=(rhs[k]-sum(rhs[j]*w for j,w in cols[k].items() if j>k))/cols[k][k]
    label=int(mp.nint(10**10*rhs[ids[m,n]]/rhs[ids[0,0]]))
    return dict(case=list(case),nearest=label,values=[[i,j,int(mp.nint(x*scale))]
                        for (i,j),x in zip(xy,rhs) if abs(x*scale)>.5])
rows=[]
for case in cases:
    for L in [18,36,72,144,288,576]:
        row=trial(case,L)
        try: validate(row,case)
        except ValueError:continue
        print(case,L,row['nearest'])
        rows.append(row)
        break
    else: raise ArithmeticError(case)
Path(__file__).with_name('strip.json').write_text(json.dumps(rows,separators=(',',':'))+'\n')
