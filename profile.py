"""Two numerical routes to the large-time profile in Section 11."""
import numpy as np
from scipy.special import roots_legendre
from currents import current

def by_fourier(x):
    # Integrate to 4096 pi in panels of length pi.
    z,w=roots_legendre(32)
    z=np.pi*(np.arange(4096)[:,None]+(1+z)/2)
    s=np.sin(z)/z
    vals=2*w*s*s*(s-np.cos(z))/(1-s*s)
    return np.array([np.sum(np.cos((2*q-1)*z)*vals) for q in x])

def by_convolution(h=1024):
    # Solve the sampled convolution equation on a large periodic box.
    L=128
    x=np.arange(-L*h//2,L*h//2)/h
    b=np.maximum(1-np.abs(x),0)
    z=.5-np.abs(x-.5)
    g=np.where(z>=0,2*z*(1-z),np.where(z>=-1,z*(1+z),0))
    b0=np.fft.rfft(np.fft.ifftshift(b))/h
    g0=np.fft.rfft(np.fft.ifftshift(g))
    # Fix the zero mode by integral W=2, separately checked by quadrature.
    g0[0]=2*h
    g0[1:]/=1-b0[1:]
    return x,np.fft.fftshift(np.fft.irfft(g0))

if __name__=='__main__':
    x,y=by_convolution()
    q=np.array([-.75,-.5,0,.25,.5,1,1.25,1.5,1.7,2.,2.5,3])
    w=by_fourier(q)
    v=np.interp(q,x,y)
    print('x, Fourier W, sampled convolution W')
    for a,b,c in zip(q,w,v): print('%.5f % .9f % .9f'%(a,b,c))
    assert np.max(abs(w-v))<1e-4
    print('estimated integral of H squared',np.sum((y+2*((x>0)&(x<1)))**2)/1024)
    print('m,n,T, scaled position, finite graph ratio scaled by T^2/(AB), H(x)')
    A=(5**.5-1)/2
    for m,n in [(10,10),(20,20),(40,40),(1,40),(-2,40),(-15,20),(65,-8)]:
        T=(m+1)*A+n+1
        t=(m+1)*A/T
        g=current(A,m,n,N=int(7*T/A))*T*T/A
        target=np.interp(t,x,y)+2*(0<t<1)
        print('%3d %3d %.4f % .5f % .7f % .7f'%(m,n,T,t,g,target))
    print('axis alignment test, m=-1, n, T times finite ratio')
    for n in [10,20,40]:
        T=n+1
        print(n,T*current(A,-1,n,N=int(7*T/A)))
