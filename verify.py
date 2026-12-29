"""Check exact certificates for entries of an infinite strip inverse. Standard library."""
import json
from pathlib import Path
from math import isqrt
from fractions import Fraction

# B=1, A=(a+b sqrt(c))/q. Each case lists (a,b,c,q,m,n).
cases=[(-1,1,5,2,-1,1),(-1,1,5,2,1,0),(-1,1,5,2,0,1),
       (-1,1,5,2,5,-2),(-1,1,5,2,-3,3),(-1,1,5,2,-1,2),
       (-1,1,5,2,3,0),(-1,1,5,2,8,-3),(-1,1,5,2,13,-5),
       (0,1,2,5,2,1),(0,1,2,5,-7,3),(0,1,2,5,9,-1),
       (-1,1,3,1,-2,3),(-1,1,3,1,7,-3)]
scale=10**40
def check(b,why):
    if not b: raise ValueError(why)

def geometry(case):
    a,b,c,q,m,n=case
    check(c>0 and isqrt(c)**2!=c and b>0 and q>0,'irrational')
    def sign(i,j):
        x=i*a+j*q
        y=i*b
        if y==0: return (x>0)-(x<0)
        if y<0: return -sign(-i,-j)
        return 1 if x>=0 or c*y*y>x*x else -1
    check(sign(1,0)>0 and sign(1,-1)<0 and sign(m,n)>0,'positive')
    inside=lambda i,j: sign(i,j)>=0 and sign(m-i,n-j)>=0
    na=1
    while sign(m-na,n)>=0: na+=1
    nb=1
    while sign(m+1,n-nb)>=0: nb+=1
    return inside,(na*nb)**2

def stencil(i,j):
    for p in (-1,0,1):
        for q in (-1,0,1):
            yield i+p,j+q,(2 if p==0 else -1)*(2 if q==0 else -1)

def validate(row,case):
    a,b,c,q,m,n=case
    inside,norm=geometry(case)
    check(row['case']==list(case),'case')
    residual={(0,0):-scale}
    approx={}
    for i,j,k in row['values']:
        check(all(type(x) is int for x in (i,j,k)),'integer')
        check(inside(i,j) and (i,j) not in approx,'domain')
        approx[i,j]=k
        for x,y,t in stencil(i,j):
            if inside(x,y):
                residual[x,y]=residual.get((x,y),0)+t*k
    err=norm*sum(abs(v) for v in residual.values())
    diag,off=approx.get((0,0),0),approx.get((m,n),0)
    check(diag>err and abs(off)>err,'nonzero')
    ratios=[Fraction(off+x*err,diag+y*err) for x in [-1,1] for y in [-1,1]]
    lo,hi=min(ratios),max(ratios)
    check(hi-lo<Fraction(1,10**12),'width')
    label=row['nearest']
    check(type(label) is int and 2*label-1<2*10**10*lo and 2*10**10*hi<2*label+1,'nearest')
    return label

if __name__=='__main__':
    import copy
    rows=json.loads(Path(__file__).with_name('strip.json').read_text())
    check(len(rows)==len(cases),'count')
    print('A=(a+b sqrt(c))/q, B=1. Case (a,b,c,q,m,n) and nearest integer to 10^10 r.')
    for row,case in zip(rows,cases):
        label=validate(row,case)
        print(case,label)
    for fault in ['outside','duplicate','coefficient','label']:
        bad=copy.deepcopy(rows[0])
        if fault=='outside':bad['values'].append([-20,0,scale])
        if fault=='duplicate':bad['values'].append(bad['values'][0])
        if fault=='coefficient':bad['values'][0][2]+=scale
        if fault=='label':bad['nearest']+=1
        try: validate(bad,cases[0])
        except ValueError: continue
        raise ValueError('accepted damaged certificate')
    print('all enclosures accepted, four malformed or altered records rejected')
