#!/usr/bin/env python3
"""Exact scalar overlap/width transfer. NOT a receipt authenticator.
The default uses Du's *reported* scalar and the recorded hybrid derivative result.
No upstream data redistributed. Never infer physical witness validity from this test.
"""
import argparse, itertools, json, re
from fractions import Fraction as F

S=1<<120; B=1173223864337317833232030203593058008; W=3475676288875
P=4175892906503776358826876457663558432
O=(10**10-8183)*10**24+8183*115776782209666459483199
Q=10**34; H=10**15; D=10**10
M=820486840641416542445405529825988194; MD=1<<80
TARGETS=(17796685580,17796685552,17796685465)

def ceil(x): return -((-x.numerator)//x.denominator)
def gate(t,e):
    if t not in TARGETS or type(e) is not int or e<0: raise ValueError('gate domain')
    g=2*t*(B*H*Q-S*e*O)-D*P*H*Q
    return g>0 and g*g*MD>4*t*t*S*W*M*H*H*O*O

def logged_width_bound(s):
    # Source prints %.3e. Allow a full last decimal unit (any conventional rounding direction).
    z=re.fullmatch(r'([0-9])\.([0-9]{3})e([+-][0-9]{2,3})',s)
    if not z: raise ValueError('expected finite nonnegative %.3e log token')
    d,tail,ex=z.groups(); exponent=int(ex)
    if not -324<=exponent<=308: raise ValueError('exponent outside binary64 finite log range')
    if d=='0' and (tail!='000' or exponent!=0): raise ValueError('noncanonical scientific log token')
    unit=F(10)**(exponent-3)
    return (int(d+tail)+1)*unit

def extension(l,u,v,w):
    if l>u or v>w or max(l,v)>min(u,w): raise ValueError('invalid/disjoint intervals')
    return max(0,l-v,w-u)

def controls():
    count=sharp=disjoint=0
    for l,u in itertools.combinations_with_replacement(range(-5,6),2):
        for v,w in itertools.combinations_with_replacement(range(-7,8),2):
            try: ext=extension(l,u,v,w)
            except ValueError: disjoint+=1; continue
            for a in range(l,u+1):
                for x in range(v,w+1):
                    if abs(x-a)>max(a-l,u-a)+ext or ext>w-v: raise ArithmeticError('transfer')
                    count+=1; sharp+=int(ext==w-v and w>v)
    rejected=0
    for bad in ('nan','inf','-1.290e-11','1.29e-11','1.290e-999','0.001e-11','1.290e-11 trailing'):
        try: logged_width_bound(bad)
        except ValueError: rejected+=1
        else: raise ArithmeticError('malformed log accepted')
    if not gate(TARGETS[-1],2020713) or gate(TARGETS[-1],2020714): raise ArithmeticError('boundary')
    return dict(integer_cases=count,sharp_cases=sharp,disjoint_pairs=disjoint,malformed_log_rejections=rejected)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--reported-width',default='1.290e-11');a=p.parse_args()
    width=logged_width_bound(a.reported_width);e=ceil(width*H)
    print(json.dumps(dict(classification='CONDITIONAL_ONLY_NO_AUTHENTICATION',reported_width=a.reported_width,conservative_width=str(width),additional_error_numerator=e,additional_error_denominator=H,strongest_budget_numerator=2020713,remaining_budget_numerator=2020713-e,targets=[dict(numerator=t,denominator=D,passes=gate(t,e)) for t in TARGETS],controls=controls()),indent=2))
if __name__=='__main__': main()
