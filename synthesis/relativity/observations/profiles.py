"""Audit the 47 observed J1906 profiles before interpreting position angles."""
from astropy.io import fits
from rip_queue.science import dataset, evidence, verdict


def inventory():
    root=dataset("j1906-profiles")/"build/public-clock-data/j1906"
    files=sorted(root.glob("*.fits"))
    if len(files)!=47:
        raise ValueError("archive membership")
    rows=[]
    for f in files:
        with fits.open(f,memmap=False) as ff:
            a=ff[0].header
            sub=ff["SUBINT"].header
            h=ff["HISTORY"].data
            row={k:str(a.get(k)) for k in ("BACKEND","TELESCOP","STT_IMJD","FD_POLN","FD_HAND","BE_DCC")}
            row.update({k:str(sub.get(k)) for k in ("POL_TYPE","NBIN","NPOL","NCHAN","NAXIS2","DM","RM")})
            row.update({k:str(h[-1][k]) for k in ("POL_TYPE","DEDISP","RM_CORR","PR_CORR","FD_CORR","RM","SCALE") if k in h.names})
            row.update(file=f.name,original_pol_type=str(sub["POL_TYPE"]),
                       bon_rotation=90 if a["BACKEND"].strip()=="BON" and int(f.name[:5])<54500 else 0)
            rows.append(row)
    return rows


if __name__=="__main__":
    evidence("profiles",dict(rows=inventory()))
    verdict("diagnostic")
