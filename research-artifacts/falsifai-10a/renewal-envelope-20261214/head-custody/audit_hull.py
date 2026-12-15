#!/usr/bin/env python3
"""Conditional exact stored-interval audit, not physical verification."""
import hashlib,json,math,re,sys
from fractions import Fraction as Q
from decimal import Decimal
from pathlib import Path
def check(x,msg):
    if not x: raise ValueError(msg)
def pairs(items):
    out={}
    for k,v in items:
        check(k not in out,"duplicate key")
        out[k]=v
    return out
def read(p,sha):
    raw=p.read_bytes()
    check(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==sha,"source mismatch")
    def invalid(x): raise ValueError(x)
    doc=json.loads(raw,parse_float=Decimal,object_pairs_hook=pairs,parse_constant=invalid)
    check(doc["N"]==1603 and doc["F"]==1408,"profile")
    a=doc["coefficients_hex"]
    check(len(a)==1604,"row count")
    def hexq(s):
        check(isinstance(s,str) and re.fullmatch(r"-?0x[0-9a-fA-F](?:\.[0-9a-fA-F]{1,13})?p[+-]?\d{1,4}",s),"hex")
        x=float.fromhex(s);check(math.isfinite(x),"finite")
        return Q.from_float(x)
    out=[]
    for k,pair in enumerate(a):
        check(len(pair)==2,"pair")
        l,h=map(hexq,pair)
        check(l<=h and (k%2 or l==h==0),"interval/parity")
        out.append((l,h))
    return doc,out
root=Path(sys.argv[1])/"certificate"
c,C=read(root/"c10a_v2_eng1_p181.json","cc3c48376b87887d3dc40b27882af8cf54092ef0")
g,G=read(root/"c10a_v2_eng2_p181.json","451c5042befaf4e5eff96d778aa75af1d9beaa5b")
width=lambda a:sum((h-l for l,h in a),Q(0))
extra=sum((max(Q(0),a-c,d-b) for (a,b),(c,d) in zip(C,G)),Q(0))
check(width(C)==Q(183905796430281936583,2**103),"CPU width")
check(width(G)==Q(172561588346274043764929,2**109),"CUDA width")
check(extra==Q(80419679431526408325633,2**109),"hull extension")
check(all(c<=a<=b<=d for (a,b),(c,d) in zip(C,G)),"containment")
check(Q(g["sum_coeff_widths"])<width(G),"metadata")
H=10**15; e=-((-extra.numerator*H)//extra.denominator)
S=2**120;B=1173223864337317833232030203593058008;w=3475676288875;P=4175892906503776358826876457663558432
D=10**10;Qden=10**34;O=(10**10-8183)*10**24+8183*115776782209666459483199
m=820486840641416542445405529825988194;d=2**80
def gate(t,e):
    g=2*t*(B*H*Qden-S*e*O)-D*P*H*Qden
    return g>0 and g*g*d>4*t*t*S*w*m*H*H*O*O
check(e==123907,"ceil")
check(all(gate(t,e) for t in (17796685580,17796685552,17796685465)),"gates")
check(gate(17796685465,2020713) and not gate(17796685465,2020714),"strong gate boundary")
print(json.dumps({"scope":"conditional artifact arithmetic only","cpu_width":str(width(C)),"reported_cuda_width":str(width(G)),"containments":len(C),"hull_extra":str(extra),"extra_ceil_1e15":e,"remaining":2020713-e,"all_three_gates":True},indent=2))
