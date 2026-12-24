"""Finite Newtonian mutual fall and a separate, local moving-source graph check."""
from argparse import ArgumentParser
import csv
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import potentials, radial_protocol, rational


def shell_resistance(inner, outer):
    a, b = map(rational, (inner, outer))
    if not 0 < a < b:
        raise ValueError("Require positive, outward-increasing radii.")
    return (b-a)/(a*b)


@dataclass(frozen=True)
class Pair:
    mass1: F
    mass2: F
    radius1: F
    radius2: F
    gravity: F

    def __post_init__(self):
        for key in self.__dataclass_fields__:
            val = rational(getattr(self, key))
            if val <= 0:
                raise ValueError("Masses, shell radii and G must be positive.")
            object.__setattr__(self, key, val)

    def field_energy(self, separation):
        """Eliminate a two-shell field using its graph conductances and energy functional."""
        r = rational(separation)
        a, b = self.radius1, self.radius2
        if r <= a+b:
            raise ValueError("The shell bodies must be disjoint.")
        # Inverse kernel has negative off-diagonal entry and positive row sums.
        k11, k22, k12 = 1/a, 1/b, 1/r
        determinant = k11*k22-k12*k12
        between = k12/determinant
        links = [(0,1,between), (0,2,(k22-k12)/determinant),
                 (1,2,(k11-k12)/determinant)]
        charges = [self.gravity*self.mass1, self.gravity*self.mass2, 0]
        phi = potentials(charges, links, {2:0})
        field_term = sum(w*(phi[i]-phi[j])**2 for i,j,w in links)/(2*self.gravity)
        total = field_term-self.mass1*phi[0]-self.mass2*phi[1]
        return phi[:2], total

    def crossing(self, release, separation):
        """Relative and barycentric speeds squared from field work and zero total momentum."""
        a, b = map(rational, (release, separation))
        if b > a:
            raise ValueError("Consider an inward drop from rest.")
        _, initial = self.field_energy(a)
        _, final = self.field_energy(b)
        m1, m2 = self.mass1, self.mass2
        total_mass = m1+m2
        relative2 = 2*(initial-final)*total_mass/(m1*m2)
        return relative2, (m2/total_mass)**2*relative2, (m1/total_mass)**2*relative2


def count_bounds(pair, release, crossing, frequency, tolerance):
    """Bound the oscillator count of every refinement of the returned separation mesh."""
    a, b, freq, tol = map(rational, (release, crossing, frequency, tolerance))
    if not (pair.radius1+pair.radius2 < b <= a and freq > 0 and tol > 0):
        raise ValueError("Require disjoint shells, an inward drop and positive frequency and tolerance.")
    if b == a:
        return F(0), F(0), 0
    d = a-b
    factor2 = 2*d*a*freq**2/(pair.gravity*(pair.mass1+pair.mass2))
    scale = max(1,ceil(4/tol))
    first_hi = root_bounds(factor2*a, scale)[1]
    last_lo = root_bounds(factor2*b, scale)[0]
    # Exact endpoint-sum width <= (g(0)-g(1))/n. Rounding adds <= 2/scale.
    n = max(1,ceil(2*(first_hi-last_lo)/tol))
    lo = hi = F(0)
    for i in range(n+1):
        r = a-d*F(i,n)**2
        lower, upper = root_bounds(factor2*r, scale)
        if i:
            lo += lower
        if i < n:
            hi += upper
    assert (hi-lo)/n <= tol
    return lo/n, hi/n, n


def tent_sources(last_site, positions, masses):
    rho = [F(0)]*(last_site+1)
    for x,m in zip(positions,masses,strict=True):
        i = floor(x)
        if not 1 <= i < x < i+1 < last_site:
            raise ValueError("The line example uses open interior cells away from grid vertices.")
        rho[i] += m*(i+1-x)
        rho[i+1] += m*(x-i)
    return rho


def moving_line(hold_first, steps=7):
    """Variational line patch with unit links, G=1 and h²/I=1/2 at each free site."""
    masses = [F(2),F(1)]
    x = [F(9,4),F(23,4)]
    h2 = F(1,400)
    last = 8
    links = [(i,i+1,1) for i in range(last)]
    phi = potentials(tent_sources(last,x,masses),links,{0:0,last:0})
    old_phi = phi
    # Centered-release velocities vanish for the free particles.
    old_x = [pos + h2*(phi[floor(pos)+1]-phi[floor(pos)])/2 for pos in x]
    for n in range(steps+1):
        yield n, *x, phi[5]
        if n == steps:
            break
        rho = tent_sources(last,x,masses)
        assert sum(rho)==sum(masses) and sum(i*q for i,q in enumerate(rho))==sum(m*p for m,p in zip(masses,x))
        next_phi = list(phi)
        for i in range(1,last):
            next_phi[i] = 2*phi[i]-old_phi[i]+(phi[i-1]+phi[i+1]-2*phi[i]+rho[i])/2
        next_x = [2*pos-prev+h2*(phi[floor(pos)+1]-phi[floor(pos)]) for pos,prev in zip(x,old_x)]
        if hold_first:
            next_x[0] = x[0]
        old_x, x = x, next_x
        old_phi, phi = phi, next_phi


def write_table(directory, name, header, rows):
    with (directory / (name+".csv")).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run(directory=None):
    from gravity.field_equations.hajduch import mass_at_edge, pi_bounds
    from gravity.orbits.finite_free_fall import radial_drop
    from gravity.mutual_fall.cubic_field import cubic_table
    a, b, c = F(2), F(11,4), F(7)
    assert shell_resistance(a,c)==shell_resistance(a,b)+shell_resistance(b,c)
    assert shell_resistance(3*a,3*c)==shell_resistance(a,c)/3
    assert radial_protocol([a,b,c],1,1)["potential"][:2]==(shell_resistance(a,c),shell_resistance(b,c))
    # Spherical area weighting checked with two independent distance-band partitions.
    for middle in [F(9,2),F(21,4)]:
        cuts = [F(4),middle,F(6)]  # shell radius 1 and centre separation 5
        mean = sum((v*v-u*u)/20 * 2/(v+u) for u,v in zip(cuts,cuts[1:]))
        assert mean==F(1,5)
    pair = Pair(2,1,1,"0.5",1)
    swapped = Pair(1,2,"0.5",1,1)
    rows = []
    initial_energy = pair.field_energy(6)[1]
    for r in [F(6),F(5),F(4),F(3)]:
        (f1,f2),energy = pair.field_energy(r)
        rel,u,v = pair.crossing(6,r)
        assert (f1,f2)==(2+1/r,2+2/r)
        assert rel==6*(1/r-F(1,6)) and (rel,v,u)==swapped.crossing(6,r)
        assert energy+(2*u+v)/2==initial_energy and 4*u==v
        rows.append([r,f1,f2,energy,initial_energy-energy,rel,u,v])
    assert pair.crossing(6,3)==(1,F(1,9),F(4,9))
    assert (initial_energy-pair.field_energy(3)[1])/3==F(1,9)
    assert Pair(2,1,"0.1","0.2",1).crossing(6,3)==pair.crossing(6,3)
    # Two finite impulses, using rational-speed crossings and the field-energy secants.
    for r0,r1,v0,v1 in [(F(6),F(24,5),F(0),F(1,2)), (F(24,5),F(3),F(1,2),F(1))]:
        dt = 2*(r0-r1)/(v0+v1)
        force = (pair.field_energy(r0)[1]-pair.field_energy(r1)[1])/(r0-r1)
        assert force==2/(r0*r1)
        assert force*dt==F(2,3)*(v1-v0)
        assert pair.crossing(6,r1)[0]==v1**2
    assert count_bounds(pair,6,6,1,1)==(0,0,0)
    # Independently integrated Newtonian fall for a half-radius drop: 3+3π/2.
    pl, ph = pi_bounds(10**19)
    counts = []
    for tol in [F(1,10),F(1,100),F(1,1000)]:
        lo,hi,n=count_bounds(pair,6,3,1,tol)
        assert lo < 3+3*pl/2 <= 3+3*ph/2 < hi and hi-lo<=tol
        counts.append([tol,n,lo,hi,hi-lo])
    # Test-body and weak-field bridge, dimensionless c=1, initial potential half the final.
    weak=[]
    for eps in (F(1,100),F(1,1000),F(1,10000)):
        old=radial_drop(eps/2,eps)
        new=2*(eps-eps/2)
        assert 0 < new-old < 2*eps**2
        weak.append([eps/2,eps,old,new,new-old])
    # Finite-cell dilation and an independent one-edge flat susceptibility check.
    pl,ph=pi_bounds(10**22)
    slope_lo,slope_hi = 7/(16*ph),7/(16*pl)
    cells=[]
    for eps in (F(1,8),F(1,32),F(1,128),F(1,512)):
        q = -2-eps
        branch_lo,branch_hi=mass_at_edge(q,F(5,2),8,"Hajduch",10**18)
        lo3,hi3=mass_at_edge(9*q,F(45,2),72,"Hajduch",10**18)
        assert max(branch_lo,lo3/3)<=min(branch_hi,hi3/3)
        assert slope_lo-eps < branch_lo/eps <= branch_hi/eps < slope_hi
        grid=10**12
        cells.append([eps,F(floor(grid*branch_lo/eps),grid),F(ceil(grid*branch_hi/eps),grid),
                      F(floor(grid*slope_lo),grid),F(ceil(grid*slope_hi),grid)])
    live=list(moving_line(False))
    control=list(moving_line(True))
    first_field=next(u[0] for u,v in zip(live,control) if u[3]!=v[3])
    first_body=next(u[0] for u,v in zip(live,control) if u[2]!=v[2])
    assert (first_field,first_body)==(4,5) and live[1][1]>live[0][1] and live[1][2]<live[0][2]
    cube_rows=cubic_table()
    if directory is not None:
        directory.mkdir(parents=True,exist_ok=True)
        write_table(directory,"cubic_field","box_half_width spacing direction sweeps potential_drop_lo potential_drop_hi ratio_to_newton_lo ratio_to_newton_hi",cube_rows)
        write_table(directory,"crossings","separation phi1 phi2 reduced_energy kinetic_gain relative_speed2 body1_speed2 body2_speed2",rows)
        write_table(directory,"cycle_bounds","requested_width cells count_lo count_hi certified_width",counts)
        write_table(directory,"weak_field","u_release u_crossing earlier_speed2 newton_test_speed2 difference",weak)
        write_table(directory,"cell_response","minus_dq secant_lo secant_hi flat_slope_lo flat_slope_hi",cells)
        write_table(directory,"moving_line","layer x1_free x2_free phi5_free x1_held x2_control phi5_control",
                    [[*u,*v[1:]] for u,v in zip(live,control)])
    print("Release 6 to 3: relative speed squared = 1, individual speeds squared = 1/9 and 4/9.")
    print(f"Clock count [{floor(lo*10**6)/10**6:.6f}, {ceil(hi*10**6)/10**6:.6f}] on {n} cells.")
    print("Moving versus held source: field at site 5 first differs on layer 4, second position on layer 5.")


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--write-tables",type=Path,help="Write the example tables to this directory.")
    run(parser.parse_args().write_tables)
