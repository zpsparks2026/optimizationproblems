#!/usr/bin/env python3
"""Compact exact spectral transfer from pinned Gu trace, not new trace enumeration."""
import json, sys, hashlib
from fractions import Fraction as F
from pathlib import Path
G=10**12
PIN='b58b84815b1a42aa59c81d9e80e8f660f5a00b239b151deb142dbb6bc65f98bc'
def ceildiv(a,b): return (a+b-1)//b
def enclose_power(t):
    f=F(t)*2500/5573
    l=f.numerator*G//f.denominator; u=ceildiv(f.numerator*G,f.denominator)
    base=(l,u); steps=[]; L=U=G
    # MSB-first: invariant [L/G,U/G] encloses f^prefix.
    for b in bin(994)[2:]:
        L0,U0=L,U
        L=L*L//G; U=ceildiv(U*U,G)
        squ=(L,U)
        if b=='1': L=L*l//G; U=ceildiv(U*u,G)
        steps.append(dict(bit=int(b),prior=[L0,U0],square=list(squ),out=[L,U]))
    return base,steps,L,U

def spectral(k,R,lower):
    a,b,c,d=k
    assert min(k)>0 and R>max(a,d)
    delta=b*c-(R-a)*(R-d)
    if lower:
        assert delta>0 and 2*a>=R and 2*b*c>=R*(R-a)
    else: assert delta<0
    return dict(R=R,K=k,det_margin=delta if lower else -delta,initial_margin=[2*a-R,2*b*c-R*(R-a)] if lower else None,vector=[b,R-a])

def main():
    if not __debug__: raise RuntimeError('assertions required')
    raw=Path(sys.argv[1]).read_bytes(); assert hashlib.sha256(raw).hexdigest()==PIN
    data=json.loads(raw); result=[]; lean=['/- Scoped arithmetic certificate only. Not a trace, cap construction, or capacity proof. -/','import Std','namespace CapSetGuCompact','set_option maxRecDepth 4096','set_option maxHeartbeats 8000000']; names=[]
    def emit(name,clauses):
        names.append(name);lean.append('theorem '+name+' :\n  '+' ∧\n  '.join('('+c+')' for c in clauses)+' := by decide +kernel\n')
    def floorceil(name,a,b,den,l,u):
        emit(name,[f'({l} : Nat) * {den} ≤ {a}',f'({a} : Nat) < ({l}+1)*{den}',f'({b} : Nat) ≤ {u}*{den}',f'({u}-1 : Nat)*{den} < {b}'])
    for i,row in enumerate(data['rounds'],1):
        target=row['target']; Q=int(row['scale']); assert Q==2**1344
        f=F(target)*2500/5573; base,steps,L,U=enclose_power(target)
        floorceil(f'r{i}_base',f.numerator*G,f.numerator*G,f.denominator,*base)
        for j,s in enumerate(steps):
            l,u=s['prior']; a,b=s['square']; c,d=s['out']
            floorceil(f'r{i}_square{j}',l*l,u*u,G,a,b)
            if s['bit']: floorceil(f'r{i}_mul{j}',a*base[0],b*base[1],G,c,d)
            else: assert (a,b)==(c,d)
        H=(f**994); assert F(L,G)<=H<=F(U,G) # separate direct rational cross-check; not needed by compact proof
        Rhi=ceildiv(U*100001,100000);Rlo=L
        emit(f'r{i}_slack',[f'({U} : Nat)*100001 ≤ {Rhi}*100000'])
        certs=[]
        for j,M in enumerate(row['matrices']):
            M=list(map(int,M)); low=j==0
            K=[x*G//Q if low else ceildiv(x*G,Q) for x in M]; R=Rhi if low else Rlo
            for k,(m,v) in enumerate(zip(M,K)):
                emit(f'r{i}_m{j}_entry{k}',[f'({v} : Nat)*{Q} ≤ {m}*{G}',f'({m} : Nat)*{G} < ({v}+1)*{Q}'] if low else [f'({m} : Nat)*{G} ≤ {v}*{Q}',f'({v}-1 : Nat)*{Q} < {m}*{G}'])
            cert=spectral(K,R,low);a,b,c,d=K; clauses=[f'({a} : Nat) < {R}',f'({d} : Nat) < {R}',f'0 < ({b} : Nat)',f'0 < ({c} : Nat)']
            clauses += [f'({R}-{a} : Nat)*({R}-{d}) < {b}*{c}',f'({R} : Nat) ≤ 2*{a}',f'({R} : Nat)*({R}-{a}) ≤ 2*{b}*{c}'] if low else [f'({b} : Nat)*{c} < ({R}-{a})*({R}-{d})']
            emit(f'r{i}_m{j}_spectral',clauses);certs.append(cert)
        # Adversarial: bad threshold 2.2297200 cannot pass the lower determinant even if the main is rounded upward.
        _,_,badL,_=enclose_power('2.2297200'); a,b,c,d=[ceildiv(int(x)*G,Q) for x in row['matrices'][0]]
        assert badL>max(a,d) and b*c<(badL-a)*(badL-d)
        # Direction-reversal control: the same matrix and threshold fail the opposite determinant test.
        for j,c in enumerate(certs):
            try: spectral(c['K'],c['R'],j!=0)
            except AssertionError: pass
            else: raise AssertionError('direction reversal accepted')
        result.append(dict(target=target,seed=row['seed'],base=list(base),power_steps=steps,H_interval=[L,U],main_rate=Rhi,tail_rate=Rlo,certificates=certs,overstatement_rejected=True,direction_reversals_rejected=3))
    lean += ['#print axioms '+n for n in names];lean+=['end CapSetGuCompact','']
    Path('GuCompact.lean').write_text('\n'.join(lean));print(json.dumps(dict(source_sha256=PIN,grid=G,scope='downstream exact arithmetic, no native receipt, trace not regenerated',theorems=len(names),rounds=result),indent=2))
if __name__=='__main__':main()
