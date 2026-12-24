"""Finite bound on the 4.31 cm upper-channel phase for a common 5 mm displacement."""

from functools import cache
from math import factorial, hypot, radians, sin, sqrt

from . import phase as p

POWERS = ((0,0,0), (1,0,0),(0,0,1), (2,0,0),(0,2,0),(0,0,2),(1,0,1),
          (3,0,0),(1,2,0),(2,0,1),(0,2,1),(1,0,2),(0,0,3))


def polynomial(cert, direction):
    x,y,z = direction
    return sum(c*x**i*y**j*z**k for c,(i,j,k) in zip(cert['coefficients'],POWERS))


@cache
def upper_control(relative_speed=p.BRAGG_DRIFT):
    d = .005
    half_angle = radians(85)
    c1 = sin(half_angle)/half_angle
    c2 = .5 + sin(2*half_angle)/(4*half_angle)
    c3 = (3*sin(half_angle) + sin(3*half_angle)/3)/(4*half_angle)
    nodes = [(r, y, wr*wy*2*r/((p.OUTER**2-p.INNER**2)*p.HEIGHT))
             for r,wr in p.gauss4(p.INNER,p.OUTER,2) for y,wy in p.gauss4(-p.HEIGHT/2,p.HEIGHT/2,2)]
    strength = -13*p.RECOIL_MASS*p.G*p.MASS/p.HBAR
    total = [0.]*len(POWERS)
    for wt, split, middle, base in p.time_samples(.043118634, 512, relative_speed=relative_speed):
        upper, lower = middle+split+split/13, middle+split-split/13
        for z,sign in ((upper,1),(lower,-1),(upper-base,-1),(lower-base,1)):
            for r,y,ws in nodes:
                distance2 = r*r+(y-z)**2
                a, b, q = d*r/distance2, d*(y-z)/distance2, d*d/distance2
                # The degree-n Newton kernel term is |v|^n P_n(cos θ)/distance^(n+1).
                # Reflection across the sector bisector eliminates every odd power of y.
                coeff = (1, a*c1, b, (3*a*a*c2-q)/2, (3*a*a*(1-c2)-q)/2,
                         (3*b*b-q)/2, 3*a*b*c1,
                         (5*a**3*c3-3*q*a*c1)/2, (15*a**3*(c1-c3)-3*q*a*c1)/2,
                         (15*a*a*b*c2-3*q*b)/2, (15*a*a*b*(1-c2)-3*q*b)/2,
                         (15*a*b*b*c1-3*q*a*c1)/2, (5*b**3-3*q*b)/2)
                multiplier = strength*wt*sign*ws/sqrt(distance2)
                for i, value in enumerate(coeff):
                    total[i] += multiplier*value
    absolute_weight = 4*2*p.T*abs(strength)
    tail = absolute_weight/p.INNER * (d/p.INNER)**4/(1-d/p.INNER)
    spatial_radius, time_radius = (p.INNER-d)/2, .003
    max_speed = p.GRAVITY*(p.T+abs(p.APEX_DELAY))+30*p.RECOIL
    assert time_radius*(max_speed+p.GRAVITY*time_radius/2) < spatial_radius
    # The radial integral has weight 2r/(ro²-ri²); its mean is one.
    radial_factor = 2*(p.OUTER+spatial_radius)/(p.OUTER+p.INNER)
    gauss_error = absolute_weight/spatial_radius * factorial(4)**4/(9*factorial(8)**2) * (
        (p.T/512/time_radius)**8 + (p.HEIGHT/2/spatial_radius)**8
        + radial_factor*((p.OUTER-p.INNER)/2/spatial_radius)**8)
    remainder = tail + gauss_error + .00001
    spread = hypot(*total[1:3]) + sum(map(abs,total[3:])) + remainder
    return dict(coefficients=total, powers=POWERS, interval_rad=[total[0]-spread,total[0]+spread],
                placement_radius_m=d, series_tail_rad=tail, quadrature_bound_rad=gauss_error,
                arithmetic_allowance_rad=.00001, remainder_rad=remainder)
