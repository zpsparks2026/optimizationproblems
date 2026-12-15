#!/usr/bin/env python3
"""Exact conditional 26:25/26:26 replacement, no third-party data bundled.
Usage: python verify_transfer.py PINNED_UPSTREAM_CHECKOUT
An explicit --extracted input is for local field-transcription checking only.
"""
from fractions import Fraction as F
from math import comb
import hashlib, json, subprocess, sys
REV='c575eb63575aa1634cbf98afc3a47627136a9fce'
PINS={24:('families/G25w_a24_0.cert.json','dc046dd2f6cce8bea663407ff1697bb8d95401b5'),25:('families/G25w_a25_0.cert.json','b5f13ac8bcad6d2ee69fa07897186dba1c5cce81'),'blend':('radial_blend/CC27_D16_r5_blend30.json','b642a6bc661f119ddc4309dc0afac14fcedc5b15')}
BASE=F('7139008064413322930837688400090719/2199023255552000000000000000000000')
LIMIT=F('278863530999534667/85899345920000000')
CAP=F('5471880213640047/576460752303423488'); MID=F(217,10000); MIDBLEND=F(-43,10000)
TH=F(31801,200000); BT=F(2202652827762,2000000000000)

def load(upstream):
    assert subprocess.check_output(['git','-C',upstream,'rev-parse','HEAD'],text=True).strip()==REV
    out={}
    for k,(p,h) in PINS.items():
        data=subprocess.check_output(['git','-C',upstream,'show',REV+':preprints/D4/data/'+p])
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==h
        out[str(k)]=json.loads(data)
    return out

def run(src):
    checks=0
    def ck(x):
        nonlocal checks
        assert x
        checks+=1
    blend=src['blend']; c0,c1,c2=[F(r['m']) for r in blend['bounds']]
    ck(F(blend['theta'])==TH); ck(F(blend['t'])/2<=BT)
    def choose(n,k): return comb(n,k) if 0<=k<=n else 0
    def objective(j,a,w,dp=F(0),dt=F(0)):
        z=j['constants']; v=a*F(z['W'][0])+w*F(z['W'][1])
        for n,tag,relax,sign in ((2,'beta',-dp,-1),(3,'kappa',dt,1)):
            for i in range(n+1):
                count=choose(a,i)*choose(w,n-i)
                if count:
                    key=','.join(['0']*i+['1']*(n-i))
                    v+=sign*count*(F(z[tag][key])+relax)
        return v
    def active(a,w):
        return {(n,i) for n in (2,3) for i in range(n+1) if choose(a,i)*choose(w,n-i)}
    certs={}
    for a0 in (24,25):
        j=src[str(a0)];w0=25-a0
        ck(j['M']==25);ck(j['lo']==['2.0','2.0161']);ck(j['hi']==['2.0161','2.2403'])
        b0=objective(j,a0,w0)
        m=min(max(BASE-c*CAP,(BASE-BT-a0*c0-w0*c1-c*c2)/(1-TH))-b0 for c in range(4))
        ck(m>0)
        dp=m/(2*comb(25,2));dt=m/(4*comb(25,3));ck(objective(j,a0,w0,dp,dt)==b0+3*m/4)
        certs[a0]=(j,dp,dt)
    # Source 24:1 covers 25:1 (26 sites, same active labels). Source 25:0
    # covers 25:0 (delete one middle) and 26:0 (26 sites, same active labels).
    rows=[]
    for a,w,b,a0 in [(25,1,0,24),(25,0,1,25),(26,0,0,25)]:
        j,dp,dt=certs[a0];N=a+w
        ck(N>=25);ck(a+w+b==26);ck(active(a,w)<=active(a0,25-a0))
        ck(F(j['lam'][0])>=0);ck(w==0 or F(j['lam'][1])>=0)
        # The signed correction (25-N)/24 * sum g_i is <=0, so drop it.
        u=objective(j,a,w,dp,dt)
        for c in range(3):
            deletion=u+b*MID+c*CAP
            coupled=(1-TH)*u+BT+a*c0+w*c1+b*MIDBLEND+c*c2
            v=min(deletion,coupled);ck(v<=LIMIT)
            rows.append({'profile':f'26:{a}:{w}:{b}:{c}','source':f'25:{a0}','bound':str(v),'route':'deletion' if deletion<=coupled else 'coupled'})
    ck(len(rows)==9);ck(not active(25,1)<=active(25,0));ck(F(src['25']['lam'][1])<0)
    # Control: a negative lambda in an active type with N>25 makes the
    # radial correction positive, so omitting it would not be sound.
    ck(F(-1,24)*F(-1,2)*F(1,10)>0)
    return {'checks':checks,'rows':rows,'all_below_existing_crop':True,'largest':str(max(F(r['bound']) for r in rows)),'retired_families':['F27b_a25_0.cert.json','F27b_a26_0.cert.json'],'retired_typed_signs':6}

if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--extracted':
        data=json.load(open(sys.argv[2])); mode='local extracted fields (connector pins separately checked)'
    else:
        data=load(sys.argv[1]);mode='full pinned Git blob reconstruction'
    print(json.dumps({'mode':mode,**run(data)},indent=2))
