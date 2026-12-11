#!/usr/bin/env python3
"""Exact source-dependent arithmetic for a proposed SAW lower bound.
Requires the publicly available pinned Pinho checkout; does NOT regenerate enumeration.
No third-party numerical data is bundled. Use Python >=3.10 (stdlib only).
"""
from pathlib import Path
import hashlib, json, sys
from fractions import Fraction as F

PIN='0739e69c9edba7b79ee8fbd289ca72be670e380b'
D=1<<96; S=1<<80; J=1<<60
A=12770139511; E=33554432000
B=51081913; C=51082227; T=1<<27
WIDTHS=[41,62,82,103,125,146,168,189,212,234,257,280,303,327,351,376,401,72]
KS=[9,15,23,31,39,48,58,68,78,89,100,111,123,135,147,160]
EXPECTED_MARGIN=111032770777500
EXPECTED_STRICT=128003827898149380705744681620708
BLOBS_B='''b6228e1cd9042fdb088a2c3c6c217f65f73574eb edcb2a3ef5ceaf23fdd28562b6da7df50296261c 1d2581deac4ae681fbdbcee6065b9079ce3df4a9 d8a2d136d3fdc6d2e98ba2c5a53f0cfe8da25265 352d55f90179c373674374c47feb0cd4189017ec 8e8ed678123c4f76c07a3a3b003b5e46f58e7a5b c8de41559c4b698d39febe0e730fccc2536bd1f8 6056d7d0a0b7a21572812d2ae9bf0d20b62fbe76 e27860e58da4b483630d957358cd15b6607a2db6 d0a600ac0172f5f59efc864fa2479166d53680c6 c2515906839a0af350c2ad4e8190c08ba1a3c38d ffb4281473267b414fbdc56e0568932b370405be 04921726e38ca1c9cf6498ad22a67e3bd138c810 ee2a68c200e484dc8a329d768e8d6fceffc412fe cfdc1fb8161f82c987e0611631148a6c98c80384 f5aa1b3152f96bd502436c107757d2e279a1abe2 e49dd45f366111cf13a3525b60da2aa995db1911 fb969fb81ee5da0e9282c8d6175fd969f59690af'''.split()
BLOBS_C='''a69da35222aae401301744c51d44804ecd13a356 adc3be114f2a19a9e1f5ac917ebcd453642d32a4 256ead4704bb1a297df74d86c2d1c6776e265d54 6a8546edfb63aabd735b355a68a9b6970f352702 8f3a05b833a4df652ab098b51d3c9cbfce311a76 399e6ddf4f7de480e62fd12e7a521cfe8d2f78f7 9e67b254ce94b9b3ab5e4d33f23da2c6814bc390 7971c31becf9579f25351285b3b8b17704770533 505799d4bb3d238699c7d51bde40af2c803717e3 da0dbb40d05e786f415f6b884c220859aa2bfaa2 c00e9f778aef51df33a3d494c50f937d688ec21a fc6d1fe6f933e303c1388f995a163e4e89c78909 c89c6d69084ba6d6f196fa5bc4e83ebf05bf7579 4ae020c4ed2581425292b2d483119864c85a6131 55a438f01e2833b13a2d824af5e846c8085737f3 c95131365aab558e6fb96db64923d6fe6d432d5c 13ff65d7a9fbf9e0fc48aef6eae0b1e6fdcbef7c'''.split()
RECT=[('frozen/rectangle_point/w22_h18_30_c5/replay.json','67fac66c9614c8a7288d09e2dc7632f79ff804e2',22,30),('frozen/rectangle_point/w23_h18_18_c5_parallel/replay.json','db7ec8bb4cc54e58b8e43af741f0320fc94ef428',23,18)]

def need(ok, message):
    if not ok: raise ValueError(message)

def read(root,path,sha):
    raw=(root/path).read_bytes()
    need(hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha,'Git blob mismatch: '+path)
    return json.loads(raw)

def load(root):
    def rows(prefix,blobs,M):
        out=[]
        for h,sha in enumerate(blobs,1):
            z=read(root,f'{prefix}/span_{h}.json',sha)
            need((z['l'],z['w'],z['M'],z['S'])==(h,WIDTHS[h-1],M,96),'span, width, point or scale mismatch')
            need(z['status']=='COMPLETE_SEPARATE_SAME_AGENT_RECOMPUTATION','reported replay status')
            l,u,t=(int(z[k]) for k in ('num_lo','num_hi','num_tail'))
            need(0<=l<=u and t>=0,'invalid interval')
            if h==18: need(z['infinite_tail_certified'] is False and t==0,'last span must be finite-only')
            out.append((l,u+t))
        return out
    b=rows('frozen/c38_finite_strip/replay',BLOBS_B,B)
    c=rows('frozen/span17_all_length_stop/replay_public',BLOBS_C,C)
    rr=[]
    for path,sha,w,h in RECT:
        z=read(root,path,sha)
        need((z['W'],z['span_min'],z['span_max'],z['crossing_cap'],z['M'],z['S'])==(w,18,h,5,B,96),'rectangle scope')
        need(z['status']=='COMPLETE_SEPARATE_SAME_AGENT_POINT_REPLAY','rectangle status')
        l,u=int(z['num_lo']),int(z['num_hi']); need(0<=l<=u,'rectangle interval')
        rr.append((l,u))
    return b,c,rr

# Integer recurrence: entry h is the interval numerator with denominator D**h.
# Unlike the earlier Fraction implementation, no rational reduction is needed.
POW=[D**h for h in range(19)]
def renew(rows):
    lower=[0];upper=[0]
    for h,(l,u) in enumerate(rows,1):
        x=l*POW[h-1]-sum(upper[j]*rows[h-j-1][1]*POW[h-j-1] for j in range(1,h))
        y=u*POW[h-1]-sum(lower[j]*rows[h-j-1][0]*POW[h-j-1] for j in range(1,h))
        lower.append(max(0,x)); upper.append(y)
        need(0<=lower[h]<=upper[h],f'inverted renewal at span {h}')
    return lower,upper

WN=B*E-A*T; WD=(C-B)*E
need(WN>0 and WD>0,'point order')
A1=sum((1 if n==1 else 2)*A**n*E**(41-n) for n in range(1,42))*S//E**41
# Precompute fixed integer factors for repeated source-interval sensitivity evaluations.
COEFF=[((WD+WN)*C**k,WN*B**k,S*(A*T)**k,WD*POW[h]*E**k*B**k*C**k) for h,k in enumerate(KS,2)]
F18=(S*(A*T)**1296,POW[18]*(E*B)**1296)
FR=(S*(A*T)**690,D*(E*B)**690)

def evaluate(b,c,rect):
    need(len(b)==18 and len(c)==17 and len(rect)==2,'input count')
    need(all(0<=l<=u for l,u in b+c+rect),'invalid interval')
    lb,ub=renew(b[:17]);_,uc=renew(c)
    l18=max(0,b[17][0]*POW[17]-sum(ub[j]*b[17-j][1]*POW[17-j] for j in range(1,18)))
    extra=max(0,rect[0][0]-rect[1][1])
    v=[A1]
    for h,(x,y,n,d) in enumerate(COEFF,2):
        v.append(max(0,(x*lb[h]-y*uc[h])*n//d))
    v += [l18*F18[0]//F18[1],extra*FR[0]//FR[1]]
    m=sum(v)-S; strict=(J-6817)*(S+m)-J*S
    return {'term_floors':v,'margin':m,'strict_numerator':strict,'pass':strict>0}

def widen(rows,e):
    need(e>=0,'negative interval widening')
    return [(max(0,l-e),u+e) for l,u in rows]

def tolerance(b,c,rr):
    # Common absolute error on each reported interval endpoint at scale 2**96.
    # This is a sufficient contract, not a validation of new enclosures.
    def trial(e):
        try: return evaluate(widen(b,e),widen(c,e),widen(rr,e))['pass']
        except ValueError: return False
    lo,hi=0,1
    while trial(hi): lo,hi=hi,hi*2
    while hi-lo>1:
        mid=(lo+hi)//2
        if trial(mid): lo=mid
        else: hi=mid
    need(trial(lo) and not trial(hi),'boundary check')
    return {'endpoint_widening_units':lo,'scale':D,'next_fails':hi,
            'boundary_strict':evaluate(widen(b,lo),widen(c,lo),widen(rr,lo))['strict_numerator']}

def report(b,c,rr):
    r=evaluate(b,c,rr)
    need(r['margin']==EXPECTED_MARGIN and r['strict_numerator']==EXPECTED_STRICT and r['pass'],'unexpected frozen result')
    need(all(r['margin']-v<=0 for v in r['term_floors']),'term-deletion control')
    r['strict_denominator']=J*S
    r['comparison_numerator']=E*1021611161-2684354560*A
    r['comparison_denominator']=A*1021611161
    need(r['comparison_numerator']>0,'not a strict improvement')
    r['max_degree']=6817; r['scale']=S
    r['all_19_term_deletions_fail']=True
    r['uniform_widening']=tolerance(b,c,rr)
    r['scope']='Arithmetic on source-reported intervals, not regenerated high-span enumeration or native/kernel certification'
    return r

def json_strings(x):
    if isinstance(x,bool): return x
    if isinstance(x,int): return str(x)
    if isinstance(x,list): return [json_strings(z) for z in x]
    if isinstance(x,dict): return {k:json_strings(v) for k,v in x.items()}
    return x

if __name__=='__main__':
    if len(sys.argv)!=2: raise SystemExit('usage: python3 replay.py /path/to/pinned/c38/bridges-span18')
    print(json.dumps(json_strings(report(*load(Path(sys.argv[1])))),indent=2))
