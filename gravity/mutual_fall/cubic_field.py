"""Certified field differences on a grounded three-dimensional nearest-neighbour cube."""
from collections import Counter
from fractions import Fraction as F
from functools import cache

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.field_equations.hajduch import pi_bounds


@cache
def cube_field(n):
    """Solve dimensionless L z = e_origin on the interior of [-n,n]^3."""
    # The domain and single central source are exactly invariant under signed permutations.
    nodes=[(x,y,z) for z in range(n) for y in range(z+1) for x in range(y+1)]
    index={xyz:i for i,xyz in enumerate(nodes)}
    neighbors=[]
    for xyz in nodes:
        targets=[]
        for axis in range(3):
            for direction in [-1,1]:
                adj=list(xyz)
                adj[axis]+=direction
                key=tuple(sorted(map(abs,adj)))
                if key[-1]<n:
                    targets.append(index[key])
        neighbors.append(list(Counter(targets).items()))
    scale=10**19
    rhs=[scale]+[0]*(len(nodes)-1)
    u=[0]*len(nodes)
    # Fixed-budget iteration. Only the measured exact residual enters the certificate.
    for sweep in range(1,4*n*n+1):
        for i,edges in enumerate(neighbors):
            residual=rhs[i]-6*u[i]+sum(weight*u[j] for j,weight in edges)
            u[i]+=(n*residual)//(3*(n+2))  # relaxation factor 2n/(n+2), with integer rounding
        if sweep%8==0 or sweep==4*n*n:
            residual_max=max(abs(rhs[i]-6*u[i]+sum(w*u[j] for j,w in edges)) for i,edges in enumerate(neighbors))
            if residual_max*n**2<=10**8:
                break
    # L [(3n²-|x|²)/6]=1 and this barrier is nonnegative on the boundary.
    error=F(residual_max*n*n,2*scale)
    return {k:F(u[i],scale) for k,i in index.items()}, error, sweep


def cubic_table():
    rows=[]
    pl,ph=pi_bounds(10**18)
    rtlo,rthi=root_bounds(F(2),10**18)
    for box in [4,8]:
        for subdivisions in [1,2,3,4]:
            n=box*subdivisions
            v,err,sweeps=cube_field(n)
            for direction in ["axis","face_diagonal"]:
                i = subdivisions
                first=(0,0,i) if direction=="axis" else (0,i,i)
                second=tuple(2*t for t in first)
                delta=v[first]-v[second]
                assert delta>2*err
                lo,hi=4*pl*i*(delta-2*err),4*ph*i*(delta+2*err)
                # Relative to the ideal Newton difference at these same physical points.
                ref_lo,ref_hi=(F(1,2),F(1,2)) if direction=="axis" else (1/(2*rthi),1/(2*rtlo))
                ratio_lo,ratio_hi=lo/ref_hi,hi/ref_lo
                scale=10**9
                row=[box,F(1,i),direction,sweeps]
                for lower,upper in [(lo,hi),(ratio_lo,ratio_hi)]:
                    row.extend([F((lower*scale)//1,scale),F(-((-upper*scale)//1),scale)])
                assert row[-1]-row[-2] < F(1,10**6)
                rows.append(row)
    # Independent rational check using the complete 3^3 interior, before symmetry reduction.
    from gravity.static_fields.finite_gravity import potentials
    coords=[(x,y,z) for x in range(-1,2) for y in range(-1,2) for z in range(-1,2)]
    index={xyz:i for i,xyz in enumerate(coords)}
    boundary=len(coords)
    links=[]
    for i,xyz in enumerate(coords):
        for axis in range(3):
            for d in [-1,1]:
                adj=list(xyz)
                adj[axis]+=d
                j=index.get(tuple(adj),boundary)
                if i<j:
                    links.append((i,j,1))
    charges=[int(xyz==(0,0,0)) for xyz in coords]+[0]
    exact=potentials(charges,links,{boundary:0})
    reduced,err,_=cube_field(2)
    assert all(abs(exact[i]-reduced[tuple(sorted(map(abs,k)))])<=err for i,k in enumerate(coords))
    return rows
