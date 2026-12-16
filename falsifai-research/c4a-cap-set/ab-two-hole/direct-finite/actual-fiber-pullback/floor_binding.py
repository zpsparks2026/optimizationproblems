#!/usr/bin/env python3
"""Bind prior exact macro coefficient file to the integer FloorCert interface.
No price search, no trace DP. The input is the pinned derived coefficient file.
"""
import hashlib,json,sys
from pathlib import Path
from fractions import Fraction
sys.set_int_max_str_digits(0)
EXPECTED='37090f8247575b546dca8797f7fb46271ae8fb1e16283401ce63dd9c0571c840'
W=10**8;T=W**138;G=10**12;D=994
ROWS=[('2','2.229','161.39369675','192.62447556',(612492839736,380011523885,916254825643,568695263478)),('2.229','2.2297185','161.66047314','192.70212832',(518686534612,321898529998,775477272549,481448960372)),('2.229709','2.2297192','161.66126071','192.70235619',(518760312771,321944576194,775586250432,481517004765))]
def need(p,m):
    if not p:raise ValueError(m)
def digestint(n):return hashlib.sha256(str(n).encode()).hexdigest()
def main(path):
    raw=Path(path).read_bytes();need(hashlib.sha256(raw).hexdigest()==EXPECTED,'coefficient digest')
    cs=json.loads(raw)['cells'];need([(c['in'],c['out']) for c in cs]==[(0,0),(0,1),(1,0),(1,1)],'orientation')
    out=[]
    for seed,target,X,O,J in ROWS:
        x=Fraction(X)*W;o=Fraction(O)*W;need(x.denominator==o.denominator==1,'weights not integers at scale')
        x,o=int(x),int(o);t=Fraction(target);p,q=t.numerator,t.denominator
        A=[];cert=[]
        den=p**D*T;scale=G*q**D
        for cell,j in zip(cs,J):
            a=list(map(int,cell['admitted']));need(len(a)==139 and min(a)>=0,'nonnegative coefficient length')
            # Integer evaluation from low to high, factored by powers of X.
            h=a[0];fac=x
            for k in a[1:]:h=h*o+k*fac;fac*=x
            need(h>0,'nonpositive entry'); A.append(str(h))
            num=scale*h
            # Both floor inequalities; the first is the actual FloorCert premise.
            rem=num-j*den;need(0<=rem<den,'floor mismatch')
            need((j+1)*den>num,'overstated entry accepted')
            cert.append({'cell':[cell['in'],cell['out']],'J':j,'numerator_bits':h.bit_length(),'floor_remainder_sha256':digestint(rem),'remainder_bits':rem.bit_length(),'strict_next_floor_rejected':True})
        out.append({'seed':seed,'target':target,'target_p':p,'target_q':q,'X_numerator':x,'O_numerator':o,'source_numerator_matrix':A,'floor_entries':cert,'exact_FloorCert':True})
    print(json.dumps({'scope':'exact integer rational-normalization binding only; not a native or kernel result','coefficient_sha256':EXPECTED,'D':D,'G':G,'T_power_of_ten':1104,'rows':out,'floor_checks':12,'strict_increment_controls':12},indent=2,sort_keys=True))
if __name__=='__main__':main(sys.argv[1])
