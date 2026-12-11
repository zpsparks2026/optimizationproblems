"""Exact certificate for the two-cell refinement; requires pinned original JSON."""
import argparse, hashlib, json
from fractions import Fraction
from pathlib import Path

N=6848
D=2**40
OLD=1576496289984223177668478480
NEW=1576496289984218779621967380
OLD2=1576496289984200087924295184
NEW2=1576496289984200087924295188
DEN=N*D*D

def require(ok,msg):
    if not ok: raise ValueError(msg)

def valid(h):
    return len(h)==N and all(type(x) is int and 0<=x<=D for x in h) and 2*sum(h)==N*D

def direct(h,k):
    return sum(h[i]*(D-h[i-k]) for i in range(max(0,k),min(N,N+k)))

def packed(h):
    require(valid(h),"mass, bounds or length")
    require(N*D*D < 2**96,"carry bound")
    a=int.from_bytes(b"".join(x.to_bytes(12,"little") for x in h),"little")
    b=int.from_bytes(b"".join((D-x).to_bytes(12,"little") for x in reversed(h)),"little")
    c=a*b
    raw=c.to_bytes(12*(2*N-1),"little")
    return [int.from_bytes(raw[12*j:12*(j+1)],"little") for j in range(2*N-1)]

def verify_peak(h,scores,peak,runner):
    require(len(scores)==2*N-1,"all lags")
    require(max(scores)==peak and scores.count(peak)==1,"peak")
    require(scores[N-1+788]==peak and direct(h,788)==peak,"signed lag")
    require(sorted(scores)[-2]==runner,"runner-up")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("source")
    p.add_argument("--direct",action="store_true")
    args=p.parse_args()
    raw=Path(args.source).read_bytes()
    require(hashlib.sha256(raw).hexdigest()=="5ebda505e14a5b4f1fa4601e7194c3c5dd2a340288978389ad2b713e413178ce","source sha256")
    require(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\x00"+raw).hexdigest()=="faafff792e244a6398fef1df91048093f02e699b","source blob")
    data=json.loads(raw)
    require(data["N"]==N and data["D"]==D,"parameters")
    h=data["H"]
    require(valid(h) and h[174]==2 and h[6146]==2,"original witness")
    before=packed(h)
    verify_peak(h,before,OLD,OLD2)
    q=h[:];q[174]+=2;q[6146]-=2
    after=packed(q)
    verify_peak(q,after,NEW,NEW2)
    if args.direct:
        require(all(direct(q,k)==after[k+N-1] for k in range(1-N,N)),"direct replay")
    exact=Fraction(2*NEW,DEN)
    gain=Fraction(2*(OLD-NEW),DEN)
    require(exact==Fraction(394124072496054694905491845,1034840501590122573548486656),"exact new")
    require(gain==Fraction(1099511627775,1034840501590122573548486656) and gain>0,"strict gain")
    require(exact<Fraction(380854896856519171,10**18),"ceiling")
    require(exact>Fraction(380854896856519170,10**18),"negative ceiling")
    bad=q[:];bad[174]+=1
    require(not valid(bad),"mass mutation")
    require(not max(before)<OLD,"no-op mutation")
    print(json.dumps({"old_peak":OLD,"new_peak":NEW,"old_runner_up":OLD2,"new_runner_up":NEW2,"lag":788,"lags":2*N-1,"exact":str(exact),"gain":str(gain),"direct":args.direct,"controls":3},indent=2))
if __name__=="__main__": main()
