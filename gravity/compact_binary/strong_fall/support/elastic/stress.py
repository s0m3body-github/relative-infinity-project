"""Independent endpoint samples beyond the production grid."""
from . import matter as m
from rip_queue.science import evidence,verdict

def main():
    rows=[]
    for law in ("tov","once1","limit","ring32"):
        for material in ("free","rep16","helium"):
            x=1.6 if material=="helium" else m.momentum(material,1.14)
            a,b=(m.solve(law,material,x,t) for t in m.AXES)
            if abs(a["mass"]-b["mass"])>5e-6 or abs(a["radius_m"]/b["radius_m"]-1)>2e-6:
                raise ArithmeticError((law,material,a,b))
            rows.append(dict(law=law,material=material,radial=a,enthalpy=b))
    evidence("stress",dict(checks=rows))
    verdict("pass")

if __name__=="__main__":
    main()
