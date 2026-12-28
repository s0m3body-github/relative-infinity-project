"""Exact probabilities of ordered calibration records under several possible channel laws."""
from fractions import Fraction as F
from math import comb, factorial, lcm

BASE = 112  # in 256ths, skipping and sending scores 7/16


class Paths:
    """w[n][k] is the mass of one n-sample sequence with k hits, in common units."""
    def __init__(self, budget, weight):
        # Weight on the equal endpoint mixture. The remainder is uniform in b.
        self.scale = lcm(*range(1,budget+3))*2**(budget+2)*weight.denominator
        self.w = [[0]*(n+1) for n in range(budget+2)]
        for n,row in enumerate(self.w):
            endpoints = F(2**n+1, 2**(n+1))
            continuous = F(2**(n+1)-1, (n+1)*2**n)
            tickets = self.scale*(weight*endpoints+(1-weight)*continuous)
            if tickets.denominator!=1:
                raise ArithmeticError("nonintegral calibration mass")
            row[n] = int(tickets)
        for n in range(1,len(self.w)):
            for k in reversed(range(n)):
                self.w[n][k] = self.w[n-1][k]-self.w[n][k+1]

    def edge(self,n,k):
        # Joint advantage over skipping, in units of 1/(256*scale).
        return 98*self.w[n+1][k+1]-97*self.w[n][k]

    def first(self):
        return next((n for n in range(len(self.w)-1) if self.edge(n,n)>0),None)

    def gain(self,budget,risk):
        # Backward optimization. Stopping is always allowed. Loss on a paid
        # comparison destroys the entire baseline as well as future options.
        a,d = risk.numerator,risk.denominator
        scale = 1
        future = [max(0,self.edge(budget,i)) for i in range(budget+1)]
        for n in reversed(range(budget)):
            scores = []
            for k,mass in enumerate(self.w[n]):
                proceed = (d-a)*(future[k]+future[k+1])-a*BASE*mass*scale
                stop = max(0,self.edge(n,k))*scale*d
                scores.append(max(stop,proceed))
            future = scores
            scale *= d
        return F(future[0],scale*self.scale*256)

    def fixed(self,n):
        return F(sum(comb(n,k)*max(0,self.edge(n,k)) for k in range(n+1)),256*self.scale)


def matched(n):
    # Split the grid into two conditional binomial laws. Sum every possible
    # likelihood directly, then add a shared atom on a perfect channel.
    d = n+1
    den = 4*d
    scale = den**d*2**(d-1)

    def count(k,side,extra=0):
        return sum(comb(d,j)*(2*d+j)**(k+extra)*(2*d-j)**(n-k)*den**(1-extra)
                   for j in range(side,d+1,2))

    flags = []
    first = [count(n,t) for t in (0,1)]
    extra = [count(n,t,1) for t in (0,1)]
    atom = 97*sum(first)-98*sum(extra)
    total = 2*scale+atom
    if not (atom>0 and abs(extra[0]-extra[1])==factorial(d)):
        flags.append("tilt")
    mass = 0
    for k in range(n+1):
        w = [2*count(k,t)+atom*(k==n) for t in (0,1)]
        u = [2*count(k,t,1)+atom*(k==n) for t in (0,1)]
        if w[0]!=w[1] or (k<n and max(98*a-97*b for a,b in zip(u,w))>=0):
            flags.append(k)
        mass += comb(n,k)*w[0]
    high,low = sorted((F(98*a-97*b,256*total) for a,b in zip(u,w)),reverse=True)
    if mass!=total or high!=-low or high!=F(98*factorial(d),256*total):
        flags.append("gain")
    return dict(flags=flags,n=n,atom=F(atom,total),streak=F(w[0],total),
                high=high,low=low,next_gap=F(2*factorial(d),total))
