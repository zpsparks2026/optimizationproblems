#!/usr/bin/env python3
"""Exact scalar interval-width inequalities for the pinned positive_bound.py.
This is a source-specific conditional IEEE-754 proof, not an energy replay.
"""
from fractions import Fraction as F
from pathlib import Path
import hashlib,json,sys

def d(k): return F(1,2**k)
def req(ok,name):
    if not ok: raise ValueError(name)
source_sha='71f754f885638ac27161d0aa3ed574208aa70fb5b811333ff7052d9888162dfb'
if len(sys.argv)>1:
    req(hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()==source_sha,'source SHA256')
b=[F(-91762684324025364521,50000000000000000000),F(2630271982013917217,6250000000000000000),F(-7544371695907842207,50000000000000000000),F(1412826035912896311,25000000000000000000),F(-1900116405707627717,100000000000000000000),F(106820616638860551,25000000000000000000)]
ell=F(17234670337576735171,20000000000000000000)
# RN + one adjacent endpoint pad, for exact endpoint results bounded by 2^k:
# e(k) = 2^(k-51); all inequalities use looser dyadic magnitude guards.
e,es,E=d(50),d(49),d(44)
checks=[]
def chk(name,v): req(v,name);checks.append(name)
chk('amplitude and slope ranges',0<ell<1-E and all(abs(c)+4*E<2 for c in b))
chk('exact center-frequency numerator under 2^53',40959*18<2**53)
chk('first product absolute range',90+d(46)<91)
chk('reciprocal magnitude',d(11)+d(63)<d(10))
chk('z magnitude',91*(d(11)+d(63))+d(55)<F(1,16))
wz=91*d(62)+d(10)*d(45)+2*d(55)
chk('z width',wz<e)
chk('zz magnitude',F(1,256)+d(59)<F(1,128))
wzz=F(1,8)*e+2*d(59)
chk('zz width',wzz<e/4)
chk('reciprocal denominator interval',F(1,2)+e<1)
chk('Taylor first product range',F(1,128)+e<F(1,64))
chk('Taylor divided term range',F(1,64)+e<F(1,32))
chk('Taylor term width invariant',8*e/128+e/4+6*e<8*e)
chk('Taylor sums and remainder magnitude',1+F(11,32)+12*e+d(90)<2)
chk('Taylor initial width bound',e+11*(8*e+2*e)+d(89)+2*e<128*e)
chk('Taylor analytic remainder',F(1,2)**24/F(620448401733239439360000)<d(90))
chk('double-angle intermediate range',2+es<3 and 1+es<2)
W=128*e
widths=[]
for j in range(11):
    W=4*W+6*es
    chk(f'double-angle width {j+1}',0<W<2)
    widths.append(str(W))
chk('closed recurrence',W==4**11*(128*e+2*es)-2*es)
g=ell+sum(abs(c)*F(3*(j+1),4) for j,c in enumerate(b))
chk('exact derivative constant',g==F(1387582793702795501459,400000000000000000000))
chk('G1 upper range',g+43*E<4)
chk('B center and interval magnitude guards',20+12+100*E<33 and 33+F(4,2048)+E<34)
center=12*W+90*E
extension=(g+43*E)/2048+E
Bwidth=center+2*extension+2*E
chk('bin integer range',34*128+1<2**53)
dev=F(1,256)+Bwidth/2+5*E
chk('deviation bound',dev<F(23,4096))
chk('radius upper bound with nextafter',4*dev+E<F(23,1024))
chk('fixed radius coverage',4*dev<F(49,2048))
# Falsification controls: intentionally undersized claimed upper bounds.
controls=[('z width zero',wz<0),('Taylor invariant 4e',8*e/128+e/4+6*e<4*e),('post-trig width 2^-22',W<d(22)),('dev 0.0056',dev<F(56,10000)),('radius 23 selected-window coverage',4*dev<F(47,2048)),('rad <=23 using ceiling gate',4*dev+E<F(22,1024))]
# The fifth control need not fail: 47/2048 is still above the actual deviation bound.
# It is a useful observation, not a red control; rad<=23 gate is stronger and fails.
red=[]
for name,v in controls:
    if name=='radius 23 selected-window coverage':
        chk('radius 23 geometric window is enough under bound',v);continue
    if v: raise RuntimeError('adverse control unexpectedly passed: '+name)
    red.append(name)
print(json.dumps(dict(scope='conditional universal source-specific bin radius, no original integrations replayed',source_sha256=source_sha,source_file_checked=len(sys.argv)>1,checks=len(checks),passed=checks,negative_controls=red,initial_trig_width=str(128*e),post_trig_width=str(W),post_trig_width_float=float(W),derivative_upper=str(g),B_center_width=str(center),deviation_upper=str(dev),deviation_upper_float=float(dev),threshold='23/4096',margin=float(F(23,4096)-dev),radius_upper=24),indent=2))
