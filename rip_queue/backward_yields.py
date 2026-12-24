"""Account for the signed change of the 140-degree 2s and 2p yields by partial wave."""

import json
from pathlib import Path
import numpy as np
from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS
from .matrix_search import Detector, couplings, sources
from .data import sha


def components(record, strengths):
    rows = [dict(angle=140,channel=ch) for ch in ("two_s","two_p")]
    det = Detector(record,rows)
    p = np.atleast_2d(strengths)
    terms = [det.base[0]]
    for j,(g,x,basis) in enumerate(det.modes):
        y = sources(couplings("spin-matrix",p,j),g,x)[0]
        terms.append(np.einsum("csi,si->cs",basis[0],y))
    terms = np.array(terms)*np.sqrt(det.speed[0])[None,:,None]
    return terms,det.predict("spin-matrix",p)[0]


def split_yields(first,second):
    # Re(conj(A+B)*(B-A)) = |B|^2 - |A|^2. The sector terms sum
    # before squaring, which assigns half of each cross term to each partner.
    change = ((first.sum(axis=0)+second.sum(axis=0)).conj() *
              (second-first)).real * SPIN_WEIGHTS
    return np.stack((change[:,1,:],change[:,2,:]+2*change[:,3,:]),axis=1)


def audit(root):
    manifest = json.loads((root/"manifest.json").read_bytes())
    seeds = json.loads(Path(__file__).with_name("shape_beam_witnesses.json").read_bytes())
    results = {}
    for law,seed in seeds.items():
        terms, endpoints = {}, {}
        hashes = {}
        for m in ("34","36","angular","radial"):
            p = root/f"{m}-54.4.json"
            hashes[m] = sha(p)
            if hashes[m]!=manifest[p.name]["sha256"]:
                raise ValueError("Detector checksum mismatch")
            env=json.loads(p.read_bytes())
            r=env["files"]["matrix-detector.json"]["data"]
            if (r["model"],r["energy"],env["run"]["id"])!=(m,54.4,manifest[p.name]["run"]):
                raise ValueError("Incorrect target or incident beam")
            terms[m],endpoints[m] = components(r,seed["strengths"])
        ablations = {}
        for m,t in terms.items():
            ablations[m] = {}
            for name,j,spin in (("singlet-P-off",1,0),("triplet-P-off",1,1),("singlet-D-off",2,0)):
                amp = t.sum(axis=0)
                amp[:,spin] -= t[1+j,:,spin]
                v = abs(amp)**2 @ SPIN_WEIGHTS
                p = v[2]+2*v[3]
                ablations[m][name] = dict(two_s=v[1],two_p=p,ratio=v[1]/p)
        comparisons = {}
        for m in ("36","angular","radial"):
            by_spin=split_yields(terms["34"],terms[m])
            np.testing.assert_allclose(by_spin.sum(axis=(0,2)),endpoints[m]-endpoints["34"],
                                       rtol=1e-10,atol=1e-15)
            comparisons[m]=dict(by_spin=by_spin.tolist(), by_sector=by_spin.sum(axis=2).tolist())
        results[law]=dict(inputs=hashes,endpoint_yields={m:v.tolist() for m,v in endpoints.items()},
                          relative_to_34=comparisons,single_sector_controls=ablations)
    return dict(order=["unperturbed amplitude","J=0 correction","J=1 correction","J=2 correction"],
                channels=["2s","2p"],spins=["singlet","triplet"],laws=results)


if __name__ == "__main__":
    print(json.dumps(audit(Path("build/brain-compute/satellites/inputs")),indent=2))
