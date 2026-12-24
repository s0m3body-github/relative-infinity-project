"""Deterministic vector plates for the proof. Only standard library modules."""
import json
from pathlib import Path
from math import atan, tan, tanh, sin, cos, cosh, pi, sqrt
from xml.etree import ElementTree as ET

HERE = Path(__file__).parent
INK, WHITE, GRAY = '#080f19','#fafcff','#b5c7d7'
BLUE, ORANGE = '#51baff','#ff892e'


def begin(title,desc):
    return ['<svg xmlns="http://www.w3.org/2000/svg" width="1240" height="510" viewBox="0 0 1240 510" role="img">',
            f'<title>{title}</title><desc>{desc}</desc>',
            f'<rect width="1240" height="510" rx="14" fill="{INK}"/>',
            '<g font-family="DejaVu Sans,Arial,sans-serif">']


def label(x,y,s,color=GRAY,size=20,anchor='start',weight=400):
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" '
            f'text-anchor="{anchor}" font-weight="{weight}">{s}</text>')


def rule(x,y,u,v,col='#324656',w=1):
    return f'<path d="M{x:.2f},{y:.2f} L{u:.2f},{v:.2f}" fill="none" stroke="{col}" stroke-width="{w}"/>'


def window(x,y,u,v,col):
    return (f'<rect x="{x:.2f}" y="{y:.2f}" width="{u-x:.2f}" height="{v-y:.2f}" '
            f'fill="{col}" fill-opacity=".12" stroke="{col}" stroke-width="2"/>')


def finish(items):
    s = '\n'.join(items+['</g></svg>'])+'\n'
    ET.fromstring(s)
    return s


def spectrum():
    # Coordinates are obtained directly from the four-corner certificate.
    source = json.loads((HERE/'endpoints.json').read_text())
    if not source['verified'] or not source['same_minima']:
        raise ValueError('incomplete contour certificate')
    if __package__:
        from .endpoints import CONTOURS
    else:
        from endpoints import CONTOURS
    fig = begin('Two disjoint endpoint boxes','One root in the large rectangle. Its certified height at phase 13 is below its height at phase 15.')
    fig += [label(38,45,'02    /    OUTGOING SPEED',ORANGE,19,weight=700),
            label(38,88,'The two endpoint roots cannot have the same speed',WHITE,30,weight=700)]
    def X(a): return 112+6*(a-180)
    def Y(h): return 444-4.3*(h-35)
    for a in range(190,301,20):
        fig += [rule(X(a),117,X(a),443),label(X(a),471,f'{a/1000:.2f}',anchor='middle')]
    for h in range(45,106,15):
        fig += [rule(112,Y(h),890,Y(h)),label(92,Y(h)+7,f'{h/1000:.3f}',anchor='end')]
    fig += [label(515,498,'Spectral angle a',WHITE,18,'middle'),
            label(40,119,'|h|',WHITE,20,weight=700)]
    for tag,col in [('branch','#8a9daf'),('j13',ORANGE),('j15',BLUE)]:
        path = CONTOURS[tag][0]
        a,h = zip(*path)
        fig.append(window(X(min(a)),Y(max(h)),X(max(a)),Y(min(h)),col))
    fig += [label(X(232),Y(64)+7,'13',ORANGE,24,weight=700),
            label(X(237),Y(84)+7,'15',BLUE,24,weight=700),
            label(931,151,'OUTER PHASE',GRAY,17,weight=700),
            label(931,193,'13π / 16',ORANGE,27,weight=700),label(931,224,'0.055 < |h| < 0.073'.replace('<','&lt;'),WHITE,20),
            label(931,281,'15π / 16',BLUE,27,weight=700),label(931,312,'0.076 < |h| < 0.092'.replace('<','&lt;'),WHITE,20),
            rule(931,351,1198,351),label(931,392,'Speed magnitude',GRAY,18),label(931,427,'tanh |h|',WHITE,25,weight=700)]
    return finish(fig)


def restricted():
    fig = begin('Aperture contrast for two exact pulses','The orange pulse lies inside the selected window. The faster blue pulse is far outside it.')
    def X(x): return 80+7.5*x
    def Y(y): return 391-420*y
    def density(x,b):
        g = 1/sqrt(1-b*b)
        a = pi/6
        return 4*g*sin(a)**2/(cosh(2*sin(a)*g*(x-b*192))+cos(a))
    fig += [label(38,45,'01    /    FINITE APERTURE',ORANGE,19,weight=700),
            label(38,88,'One installed window distinguishes the two speeds',WHITE,30,weight=700)]
    for k in (0,.2,.4,.6):
        fig += [rule(X(0),Y(k),X(144),Y(k)),label(66,Y(k)+7,f'{k:.1f}',anchor='end',size=17)]
    fig += [window(X(36),111,X(60),391,ORANGE),
            label(95,154,'Charge density',GRAY,18),
            label(X(48)-23,147,'¼',ORANGE,26,'end',700),label(X(96)+34,144,'½',BLUE,26,'start',700)]
    for b,col in [(.25,ORANGE),(.5,BLUE)]:
        points = ' '.join(f'{X(k/8):.2f},{Y(density(k/8,b)):.2f}' for k in range(1153))
        fig.append(f'<polyline points="{points}" stroke="{col}" stroke-width="4" fill="none"/>')
    for x in range(0,145,12):
        fig += [f'<circle cx="{X(x):.2f}" cy="406" r="5" fill="{WHITE}"/>',label(X(x),436,str(x),anchor='middle',size=17)]
    fig += [label(80,480,'Detector centres at x = 12k',GRAY,19),
            label(1165,480,'Laboratory time 192     /     Selected window [36, 60]',WHITE,19,'end')]
    return finish(fig)


def generate():
    return {'spectrum':spectrum(),'aperture':restricted()}


if __name__=='__main__':
    for name,value in generate().items():
        if (HERE/(name+'.svg')).read_text()!=value:
            raise ArithmeticError('figure mismatch '+name)
        print('Reproduced', name)
