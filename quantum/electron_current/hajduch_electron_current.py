"""Generate and verify the finite-current study. All certificate arithmetic is rational."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.orbits.finite_free_fall import atan_small
from gravity.field_equations.hajduch import pi_bounds
from quantum.electron_current.field_analysis import HERE, outward, read, study_fields, write

SCALE = 10**28
ONE = (F(1), F(0))
IMAG = (F(0), F(1))


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def mul(a,b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def scale(a,k):
    return a[0]*k, a[1]*k


def conj(a):
    return a[0], -a[1]


def norm(a):
    return a[0]**2+a[1]**2


def phase(s):
    """Unit complex number at angle 2 atan(s)."""
    s = F(s)
    return (1-s*s)/(1+s*s), 2*s/(1+s*s)


def bond(psi, i, j, link, s):
    """Update the end sites of one edge and return signed probability sent to j."""
    return rotate_bond(psi, i, j, link, phase(s))


def rotate_bond(psi, i, j, link, rotation):
    """Apply a unit-circle (cosine, sine) pair to the two ends of a bond."""
    c,d = rotation
    a,b = psi[i],psi[j]
    psi[i] = add(scale(a,c), scale(mul(IMAG,mul(conj(link),b)),d))
    psi[j] = add(scale(b,c), scale(mul(IMAG,mul(link,a)),d))
    change = norm(psi[j])-norm(b)
    assert change == norm(a)-norm(psi[i])
    return change


def charge_ledger(directory):
    gauges=[phase(F(i-3,7)) for i in range(8)]
    init=[(F(i==0),F(0)) for i in range(8)]
    psi, changed = init.copy(), [mul(g,z) for g,z in zip(gauges,init)]
    # H_{j,i}=-t U_{ji}; positive gate s has infinitesimal generator -t U.
    edges=[(4*r+k,4*r+(k+1)%4,phase(F(r+1,7)),F(r+1,14))
           for r in range(2) for k in range(4)]
    edges += [(k,4+k,ONE,F(-1,12)) for k in range(4)]
    ledger=[]
    for n,(i,j,u,s) in enumerate(edges*2,1):
        before=norm(psi[j])
        transfer=bond(psi,i,j,u,s)
        gauge_link=mul(gauges[j],mul(u,conj(gauges[i])))
        assert bond(changed,i,j,gauge_link,s)==transfer
        assert all(z==mul(g,w) for z,g,w in zip(changed,gauges,psi))
        assert sum(map(norm,psi))==1
        ledger.append([n,i,j,*u,s,before,transfer,norm(psi[j]),sum(map(norm,psi))])
    write(directory,"bond_events","event from_site to_site U_re U_im gate_s to_before transfer_to to_after norm_total",ledger)


def current_examples(directory):
    rows=[]
    for amp in [F(0),F(1,5),F(1,3),F(1,2),F(2,3),F(3,4)]:
        # amp is the modulus of the compact-to-wide amplitude ratio.
        wide_probability = 1/(1+amp**2)
        p=amp**2/(1+amp**2)
        assert wide_probability+p==1
        # For this parametrization amplitude ratio = -amp, chosen gap=1.
        v=amp/(1-amp**2)
        assert (1-2*p)**2*(1+4*v*v)==1
        for chi in [F(1,9), F(1,4), F(1,2), F(3,4)]:
            for h in sorted({F(1),1/(2*chi),1/chi,2/chi,4/chi}):
                radius=(1-p)+p*chi
                ratio=(1-p)+p*h*chi
                # Direct current on each edge in units with ħ=t_W=|q|=A_W=1.
                iw,ic=wide_probability/2,h*p/2
                assert iw+ic*chi==ratio/2
                rows.append([amp,v,p,chi,h,radius,iw,ic,ratio,ratio/2])
    write(directory,"square_current_grid","amplitude_ratio v_over_gap p area_ratio hopping_ratio radius2_over_w I_W I_C moment_over_w moment_over_bohr",rows)


def mesh_bounds(directory):
    # Half-angle doubling: u_N=cos²(pi/N), u_2N=(1+sqrt(u_N))/2.
    n,lo,hi = 4,F(1,2),F(1,2)
    rows=[]
    for _ in range(16):
        rows.append([n,*outward(lo,hi,18),*outward(1-hi,1-lo,18)])
        assert F(0)<lo<=hi<1 and hi-lo<F(1,10**25)
        lo=(1+root_bounds(lo,SCALE)[0])/2
        hi=(1+root_bounds(hi,SCALE)[1])/2
        n*=2
    write(directory,"polygon_refinement","N moment_lo moment_hi deficit_lo deficit_hi",rows)


def spin_commutator(link, gauges=None):
    """Evaluate [P_x,P_y] on a locally flat test vector at the central site, ħ=ell=1."""
    def gauge(x,y):
        return ONE if gauges is None else phase(F(2*x+y+1,9))
    def step(f,x,y,axis,d):
        nx,ny = (x+d,y) if axis=="x" else (x,y+d)
        u=ONE
        if axis=="y" and x:
            u=conj(link) if x*d>0 else link  # |x| <= 1 on the central stencil.
        u=mul(gauge(x,y),mul(u,conj(gauge(nx,ny))))
        return mul(u,f(nx,ny))
    def momentum(f,x,y,axis):
        plus=step(f,x,y,axis,1)
        minus=step(f,x,y,axis,-1)
        return mul((0,F(-1,2)),add(plus,scale(minus,-1)))
    xy=momentum(lambda x,y: momentum(gauge,x,y,"y"),0,0,"x")
    yx=momentum(lambda x,y: momentum(gauge,x,y,"x"),0,0,"y")
    return mul(conj(gauge(0,0)),add(xy,scale(yx,-1)))


def flux_benchmarks(directory):
    spin,fields=[],[]
    for j in range(2,15):
        s=F(1,2**j)
        u=phase(s)
        assert spin_commutator(u)==spin_commutator(u,True)==(F(0),u[1])
        angle_lo,angle_hi=atan_small(s,SCALE)
        lo=u[1]/(2*angle_hi)
        hi=u[1]/(2*angle_lo)
        assert 1-(2*angle_hi)**2/6<=lo<=hi<=1 and hi-lo<F(1,10**20)
        spin.append([s,*u,*outward(lo,hi,18)])
        # Two squares, A_W=1, A_C=1/4. The outer phase is four times the inner.
        outer=mul(mul(u,u),mul(u,u))
        for h in (F(1),F(4),F(8)):
            for sign in (-1,1):
                wide=sign*2*outer[1]
                compact=sign*2*h*u[1]
                d_lo,d_hi=root_bounds((7+compact-wide)**2+4*12**2,SCALE)
                interval=((wide+7+compact-d_hi)/2,(wide+7+compact-d_lo)/2)
                if sign==-1:
                    minus=interval
            # Positive convention for energy separation; compare to 2 μ_W B=4 phi_W.
            split=(interval[0]-minus[1],interval[1]-minus[0])
            assert split[0]>0
            l,hig=split[0]/(32*angle_hi),split[1]/(32*angle_lo)
            moment=(F(16,25)+F(9,25)*h/4)
            assert hig-l<F(1,10**17)
            if h==4: assert hig<=1
            fields.append([s,h,*outward(8*angle_lo,8*angle_hi,18),moment,*outward(l,hig,18)])
    write(directory,"spin_plaquette","half_tangent link_re link_im coefficient_lo coefficient_hi",spin)
    write(directory,"finite_field_squares","inner_half_tangent hopping_ratio outer_phase_lo outer_phase_hi weak_moment_over_w secant_lo secant_hi",fields)


def fluctuating_flux(directory):
    """Lower-level splitting of a two-state quantum flux coupled to the local spin term."""
    rows = []
    for flux_s in [F(0), F(1,100), F(1,10), F(1,3), F(1,2)]:
        flux = phase(flux_s)
        for field_s in [F(1,1000), F(1,10)]:
            field = phase(field_s)
            plus = mul(field,flux)[1]
            minus = mul(field,conj(flux))[1]
            for gap in [F(1,5),F(1),F(5)]:
                levels = []
                for sigma in [1,-1]:
                    e1,e2 = -sigma*plus,-sigma*minus
                    dlo,dhi = root_bounds((e1-e2)**2+gap**2,SCALE)
                    levels.append(((e1+e2-dhi)/2,(e1+e2-dlo)/2))
                lo,hi = levels[1][0]-levels[0][1],levels[1][1]-levels[0][0]
                exact = 2*field[1]*flux[0]
                assert lo<=exact<=hi and hi-lo<=F(2,SCALE)
                rows.append([flux_s,field_s,gap,flux[0],exact,*outward(lo,hi,18)])
    write(directory,"quantum_flux_doublet","flux_half_tangent field_half_tangent gap_over_E weak_moment_over_bohr exact_split_over_E split_lo split_hi",rows)


def qed_targets(directory):
    inputs=read("published_values")
    measured=next(F(row["value"])-1 for row in inputs if row["id"]=="fan2023")
    rows=[]
    pl,ph=pi_bounds(SCALE)
    for r in inputs:
        if r["observable"]!="inverse_alpha": continue
        inv,unc=F(r["value"]),F(r["standard_u"])
        low,high=1/(2*ph*(inv+unc)),1/(2*pl*(inv-unc))
        rows.append([r["id"],*outward(low,high,18),*outward(low-measured,high-measured,18)])
    write(directory,"leading_qed","recoil_id one_loop_lo one_loop_hi minus_measured_central_lo minus_measured_central_hi",rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE/"results")
    directory=parser.parse_args().output
    directory.mkdir(parents=True,exist_ok=True)
    charge_ledger(directory)
    current_examples(directory)
    mesh_bounds(directory)
    flux_benchmarks(directory)
    fluctuating_flux(directory)
    study_fields(directory)
    qed_targets(directory)
    print("Verified charge, gauge, spin, finite-field and data checks.")
    print("Wrote results to",directory)


if __name__=="__main__":
    main()
