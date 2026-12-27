"""Ticked nearest-neighbour lines. Only local records reach the controller."""
from dataclasses import dataclass
from .. import traffic as flow

SIZE = flow.space(9)
PATHS = ("line","old","early","leak","fork","late","hidden","offset")


def pulse(bit,start,end):
    """One edge per step, no remote access."""
    sockets = [None]*9
    sockets[start] = bit
    for _ in range(end-start):
        sockets = [None]+sockets[:-1]
    return sockets[end]


def launch(face,last):
    return flow.prepare(9,[face<<8,0,0,0,last<<4])


@dataclass(frozen=True)
class Receipt:
    preview: int
    prediction: int | None
    display: int
    sign: int | None
    ticks: tuple


def fly(m,port,route,face,payload,pole,mask,path,*,write=False,side=0,
        guess=0,broken=False,fault=False):
    """One independently prepared opportunity. Route and pole belong to hardware."""
    if not (0<=port<m and 0<=route<m and path in PATHS):
        raise ValueError((m,port,route,path))
    lanes = [launch((face>>i)&1,(payload>>i)&1) for i in range(m)]
    # The common-cause control prepares the copy before the contact.
    bypass = [x.copy() for x in lanes] if path=="old" else None
    current = lanes[port][8]
    if write:
        # Exchange with a blank, retain the outgoing bit outside the receiver.
        outgoing = (current>>2)&1
        lanes[port][8] = (current&~4)|((current&1)<<2)
        preview = current&1
    else:
        # Classical copy from one named payload slot into an isolated blank.
        preview = (current>>2)&1
    if path in ("early","leak"):
        bypass = [x.copy() for x in lanes]
        if path=="leak":
            # Correlated initial supplies. The late mask was disclosed in advance.
            bypass[port][8] ^= mask<<2
    hidden = launch(0,side) if path=="hidden" else None
    # Address travels from eight to seven in one tick. The local mask joins
    # the tapped lane there. At tick one it is the second inactive slot.
    wire = [None]*8+[port]
    wire = wire[1:]+[None]
    lanes = [flow.move(SIZE,x) for x in lanes]
    target = lanes[wire[7]]
    _,length,_,other,_ = flow.unpack(SIZE,target[7])
    if other!=2:
        raise ValueError("Missing second left-moving slot")
    target[7] ^= mask<<(length+int(path!="offset"))
    if path=="fork":
        bypass = [x.copy() for x in lanes]
    # The forecast is fixed on the return of the local mask, before the display.
    ref = pulse(None if broken else mask,7,8)
    predicted = None if ref is None else preview^ref^guess
    # Independent lanes. The controller does not get to sample their interiors.
    for _ in range(3):
        lanes = [flow.move(SIZE,x) for x in lanes]
    if bypass is not None:
        for _ in range(3 if path=="fork" else 4):
            bypass = [flow.move(SIZE,x) for x in bypass]
    if hidden is not None:
        for _ in range(4):
            hidden = flow.move(SIZE,hidden)
        raw = hidden[4]&1
    elif path=="late":
        raw = side
    else:
        raw = (lanes if bypass is None else bypass)[route][4]&1
    display = raw^pole
    returned = pulse(display^int(fault),4,8)
    sign = None if ref is None else preview^ref^returned
    return Receipt(preview,predicted,display,sign,(2,4,8))
