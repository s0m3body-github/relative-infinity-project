"""Diagnose the source discrepancy with the frozen receiver and no new fitting."""
import csv
from itertools import product
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.study_inputs import load
from rip_queue.science import evidence,verdict
from .. import frames,records,receiver,contacts
from . import batch,device,direction,exposure,joint

FILE = Path(__file__).with_name("data")/"2node_fidelities_TH_filtering_7pts.csv"
PANEL = "ebc55eaea6f34409890cc1b03cb11bb1"
JOINT = "b8e92537d2bd4811972ed7b2c5ae6840"


def targets():
    with FILE.open(newline="") as src:
        data = {r[""]:float(r["15.00 ns (TH)"]) for r in csv.DictReader(src)}
    return {link:(data[link],data[link+" u"]) for link in ("AB","BC")}


def fidelity(rho):
    psi = contacts.BELL[2]
    return float((psi@rho@psi).real)


def aligned(rho):
    v = [np.trace(rho@np.kron(a,a)).real for a in frames.S]
    return np.array([v[0],v[1],-v[2]])


def populations(name):
    rows = records.table(name+"_correlations")
    if [r[""] for r in rows]!=list("0123"):
        raise ValueError("unexpected population order")
    p = np.mean([[float(r["ZZ_psi"+h]) for r in rows] for h in "01"],axis=0)
    np.testing.assert_allclose(p.sum(),1.,atol=1.e-10,rtol=0.)
    return p/p.sum()


def versions(name,state):
    measured = frames.pair(receiver.link(name))
    rho = measured.copy()
    np.fill_diagonal(rho,populations(name))
    # Swap the order of the two populations as a separate convention check.
    idx = [0,2,1,3]
    return dict(optical=state,twirled=frames.pair(aligned(state)),aligned=measured,
                populations=rho,swapped=rho[np.ix_(idx,idx)])


def compare():
    packets,hashes = load({
        PANEL:dict(recipe="cost-reduce",revision="68dbb603db367f77417a37842fb1e603079c3580",
                   parameters={"part":"retention"}),
        JOINT:dict(recipe="cost-joint",revision="80e94280b325ae8b15ccadf7d5accf9d4b94562a",parameters={})})
    panel = packets[PANEL]["panel.json"]
    frozen = packets[JOINT]["comparison.json"]
    if panel["archive"]!=batch.manifest() or panel["primary"]!="short/wP/XY/1/0":
        raise ValueError("storage inputs changed")
    _,scale,power = panel["data"]["idle"]["wP/XY"]
    f = panel["data"]["laws"]["shuffle"]["f"]
    history = np.exp(-exposure.loss("shuffle",np.arange(1,1000),scale,power,f))
    pairs = {k:versions(k,rho) for k,rho in zip(("AB","BC"),frames.source(),strict=True)}
    sources = {}
    for link,versions_ in pairs.items():
        sources[link] = {k:dict(fidelity=records.residual(fidelity(v),targets()[link]),
                                correlations=aligned(v).tolist(),populations=v.diagonal().real.tolist(),
                                minimum_eigenvalue=float(np.linalg.eigvalsh(v).min()))
                         for k,v in versions_.items()}
    cases = {}
    for (a,ab),(b,bc) in product(pairs["AB"].items(),pairs["BC"].items()):
        cell,_ = device.source_corners((ab,bc),"average","accepted",history)
        scores = device.report(cell.mean(axis=(0,1)))
        if a==b and a in ("optical","aligned"):
            batch.exposure_error(scores,frozen["joint"][a+"/shuffle/isotropic"]["predictions"])
        cases[a+"/"+b] = dict(predictions=scores,summary=direction.summarize(scores),
                              limits=joint.limits(cell))
    return dict(inputs=hashes,archive=direction.archive(),table=sha(FILE),sources=sources,cases=cases)


if __name__=="__main__":
    evidence("sources",compare())
    verdict("diagnostic")
