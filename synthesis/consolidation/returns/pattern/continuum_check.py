"""Linear three-packet continuum check. Python 3 + NumPy, IEEE binary64.
Run without fast-math. See continuum_note.md for error analysis.
No calls to library FFT, trig or exponential functions.
"""
import numpy as np
assert np.finfo(float).eps == 2.**-52
m,L=256,2048
N=m*L
pi=3.141592653589793
def cis(x):
    # Taylor through degree 25 after reduction to [-pi,pi].
    y=x-(2*pi)*np.rint(x/(2*pi))
    assert np.max(np.abs(y))<3.142
    a=np.ones_like(y)
    b=np.zeros_like(y)
    for j in range(25,0,-1):
        a,b=1-y*b/j,y*a/j
    return a+1j*b
def expneg(x):
    # For 0 <= x <= 40. Horner exp(-x/64), then six squarings.
    a=np.ones_like(x)
    for j in range(18,0,-1):
        a=1-(x/64)*a/j
    for _ in range(6):
        a=a*a
    return a
# Radix two DIT. Exact binary scalings only.
j=np.arange(N,dtype=np.int64)
rev=np.zeros_like(j)
for i in range(19):
    rev=2*rev+((j>>i)&1)
roots=cis((-2*pi/N)*j[:N//2])
def fft(x,inverse=False):
    a=x[rev].astype(np.complex128)
    for i in range(19):
        h=1<<i
        M=a.reshape(-1,2*h)
        r=roots[::N//(2*h)]
        if inverse:
            r=r.conjugate()
        z=M[:,h:]*r
        M[:,h:]=M[:,:h]-z
        M[:,:h]+=z
    return a/N if inverse else a
x=(j-N//2)/m
f=np.zeros(N)
sel=abs(x)<4
s=1/(1-(x[sel]/4)**2)
f[sel]=np.where(s>40,0.,expneg(np.minimum(s,40)))
o=(np.roll(f,12*m)+np.roll(f,-12*m))/2
F,O=fft(f),fft(o)
k=(2*pi/L)*((j+N//2)%N-N//2)
w=np.sqrt(1+k*k)
def weights(count):
    i=np.arange(count+1)
    return np.where((i==0)|(i==count),1,2+2*(i%2))
# Common dx/3 and the factor of two for reflected component cancel.
den=np.sum(weights(32*m)*(f+o)[N//2-16*m:N//2+16*m+1]**2)
def reading(W,g1,g2,centre):
    i=N//2+int(centre*m)+np.arange(-12*m,12*m+1)
    a,b=fft(W*g1,True),fft(W*g2,True)
    return 50*np.sum(weights(24*m)*(abs2(a[i])+abs2(b[i])))/den
def abs2(x):
    return x.real*x.real+x.imag*x.imag
def values(t,centre):
    z=cis(t*w)
    g=z.real-1j*z.imag*((1+k)/w)
    g2=z.real-1j*z.imag*((1-k)/w)
    y0,y1,y2=[reading(F+p*O,g,g2,centre) for p in (1,1j,-1)]
    c=(y0+y2)/2
    return np.array([c,y0-c,y1-c])
A=np.array([values(t,0) for t in (200,400,600,800)])
B=values(200,116.25)
print('Rows c, a, b')
np.set_printoptions(precision=10)
print(A,B)
p=np.array([.35033313,.93662516])
p/=np.linalg.norm(p)
print('Opposite pair, last row displaced')
Y=np.vstack([A,B])
print(Y[:,0,None]+(Y[:,1:]@p)[:,None]*[1,-1])
# Rounded rational table used in the proof.
R=np.array([[13.88081,12.90068,-4.82534],[7.37553,7.25279,-1.31989],
 [4.97592,4.93961,-.59638],[3.75268,3.73743,-.33690]])
assert np.max(np.abs(A-R))<.00001

assert np.max(np.abs(B-[4.55047,-1.62969,1.83185])) < .00001
# Optional exact comparison with the supplied rational witness table.
from pathlib import Path
from fractions import Fraction as Fr
import json
source=Path('circle-margin.json')
if source.exists():
    coeff=json.loads(source.read_text())['coefficients']
    for row,ref in zip(R,coeff,strict=True):
        diff=sum(abs(Fr(str(x))-Fr(y)) for x,y in zip(row,ref,strict=True))
        assert diff<Fr('0.0024')
        print('row error bound before continuum allowance',float(diff))
