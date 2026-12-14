"""Downstream fallback gate on fresh CPU intervals.
Run only after separate source-bound head/FLINT validation or with --surrogate
for diagnostics. This script checks numerical transfer, not artifact authenticity.
"""
import argparse, hashlib, json, re, sys
from pathlib import Path
from fractions import Fraction as Q
from decimal import ROUND_FLOOR, ROUND_CEILING
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_six import calculate,fmt

def check(ok,msg):
    if not ok: raise ValueError(msg)
def dyad(s):
    m=re.fullmatch(r'([+-]?)0x([0-9a-fA-F]+)(?:\.([0-9a-fA-F]*))?p([+-]?\d+)',s)
    check(m is not None,'invalid hexadecimal dyadic')
    sign,whole,frac,expo=m.groups();frac=frac or ''
    e=int(expo)-4*len(frac)
    check(abs(e)<=4096 and len(whole)+len(frac)<=64,'dyadic size')
    return (-1 if sign=='-' else 1)*int(whole+frac,16)*Q(2)**e

def evaluate(data):
    rows=data['coefficients_hex'];check(data.get('N')==1603 and data.get('F')==1408,'profile dimensions')
    check(len(rows)==1604 and all(isinstance(row,list) and len(row)==2 for row in rows),'coefficient count')
    h=[tuple(map(dyad,row)) for row in rows]
    check(all(l<=u for l,u in h),'interval order')
    check(all(l==u==0 for l,u in h[::2]),'parity')
    E=Q(2,10**15);t=Q(13376,10**10);C4=Q(847012311,1024)
    check(C4*C4<14*1604**7*t*t,'tail comparison')
    head=h[1][0]-sum(max(abs(l),abs(u)) for l,u in h[3::2])-E
    g=head-t
    check(Q('.882668')<h[1][0]-E and h[1][1]+E<Q('.882669'),'linear premise')
    A=tuple(max(Q(0),-h[k][1]-E)*10**12 for k in range(3,14,2))
    w,k,m,_=calculate(g=g,A=A)
    check(k<Q('1.7796685580'),'fallback target')
    return {'head_lower':fmt(head,ROUND_FLOOR),'g_lower':fmt(g,ROUND_FLOOR),'six_magnitudes_lower':[fmt(a/10**12,ROUND_FLOOR) for a in A],'W_lower':fmt(w,ROUND_FLOOR),'K_upper':fmt(k,ROUND_CEILING),'target':'1.7796685580','actual_derivative_cap_required':'847012311/1024','sum_interval_widths_upper':fmt(sum(u-l for l,u in h[1::2]),ROUND_CEILING)}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('head',type=Path);ap.add_argument('--surrogate',action='store_true');a=ap.parse_args()
    raw=a.head.read_bytes();d=json.loads(raw)
    if not a.surrogate:check(d.get('engine')=='C++20_MPFR1024_FE_UPWARD_FROM_SCRATCH','fresh CPU engine label')
    result=evaluate(d);result.update({'head_sha256':hashlib.sha256(raw).hexdigest(),'scope':'SURROGATE_ONLY' if a.surrogate else 'DOWNSTREAM_GATE_ONLY_SEPARATE_ACTUAL_SOURCE_RECEIPT_REQUIRED'})
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
