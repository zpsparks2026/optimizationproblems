"""Ordinary selective proof replay; no native admission or scientific release.
Requires independently reconciled host reservation and existing approved resources for --execute.
Upstream original caps only, with the source's original allowance exactly once in the cover.
"""
import argparse, base64, copy, hashlib, itertools, json, pathlib, runpy, subprocess, sys, zlib, os
from fractions import Fraction as F
PIN="c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2"
BLOB="7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc"
SLACK=F("15581146445850529313047/51933253570000000000000000000000")
L=F(1400951,1000000)
HERE=pathlib.Path(__file__).resolve().parent
def require(ok,m):
    if not ok: raise ValueError(m)
def blobhash(b): return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def pinned_source(path):
    b=path.read_bytes()
    require(hashlib.sha256(b).hexdigest()==PIN and blobhash(b)==BLOB,"source byte pin")
    return b
def source_objects(path):
    pinned_source(path)
    d = runpy.run_path(str(path),run_name="falsifai_pinned_source")
    decode = lambda x: json.loads(zlib.decompress(base64.b85decode(x)))
    groups, extra, old = decode(d["PRICE_DATA"]), decode(d["EXTRA_PRICES"]), dict(decode(d["OLD_POLYS"]))
    require(len(groups)==10 and len(extra)==19,"source groups")
    for i,g in enumerate(groups):
        g["polys"] = old.get(i,[])
        if g["polys"]:
            g["transfer"] = True
        require("source" not in g,"base penalty identity")
    profiles = [(g["source"],True,g) for g in extra]+[(i,False,g) for i,g in enumerate(groups) if g["polys"]]
    require(len(profiles)==28 and sum(len(g["nodes"]) for g in groups)==1116
            and sum(len(g["nodes"]) for _,_,g in profiles)==3173,"source counts")
    for parent,extra_flag,g in profiles:
        require(type(parent) is int and 0<=parent<len(groups) and len(g["nodes"])==len(groups[parent]["nodes"]),"profile parent")
        require(("source" in g)==extra_flag,"profile penalty")
    return d,groups,profiles

def integrate_group(d,groups,group,indices,binary,cache,out):
    g=groups[group]
    key=(g["step"],g["nt"])
    if key not in cache: cache[key]=d["polar_tables"](g)
    r,a,m,tail=cache[key]
    flat=itertools.chain.from_iterable
    params=flat(side for i in indices for side in g["nodes"][i][2])
    data=f"{len(r)} {len(a)} {len(indices)} {F(g['step']).denominator}\n"
    data+=" ".join(map(str,itertools.chain(flat(r),flat(a),flat(m),params)))
    proc=subprocess.run([str(binary)],input=data,text=True,capture_output=True,check=True)
    lines=proc.stdout.splitlines()
    require(len(lines)==len(indices),"raw row count")
    for line in lines:
        nums=list(map(int,line.split()))
        require(len(nums)==254 and all(v>=0 for v in nums[1::2]),"raw moment shape")
    evidence={"group":group,"step":g["step"],"nt":g["nt"],"indices":indices,"tail":[str(x) for x in tail],
              "engineInputSha256":hashlib.sha256(data.encode()).hexdigest(),"raw":lines}
    (out/f"group-{group:02}.json").write_text(json.dumps(evidence,separators=(",",":"))+"\n")
    return dict(zip(indices,lines,strict=True)),tail


def transfer(n,M):
    e=F(3707,5000)
    B=(1+e)*(1-F(1,4*n))*(1-F(n,2*M*M))-e
    U=1/L-SLACK
    return B-L*U
def validate(plan,groups,profiles):
    require(plan["schema"]=="falsifai.10b.reduced-plan.v1" and plan["sourceSha256"]==PIN and plan["candidate"]==str(L) and F(plan["minStrictSlack"])==SLACK and plan["algebraPassed"] is True,"plan identity")
    require(plan["counts"]=={"prices":1866,"integrations":864},"plan counts")
    keys=plan["keys"]
    require(len(keys)==len(set(keys))==1866,"duplicate root")
    tasks={}; price={}
    for k in keys:
        i,j,p=map(int,k.split("/"))
        require(k==f"{i}/{j}/{p}" and 0<=i<10 and i!=8 and 0<=p<28,"key format/group")
        parent,extra,g=profiles[p]
        require(parent==i and 0<=j<len(g["nodes"]),"profile binding")
        node,cap,recipe=g["nodes"][j]
        require(F(node)>=0 and F(cap)>0,"source cap/node")
        if extra: require(F(1,4)<=F(recipe)<=4,"positive extra scale")
        r=groups[i]["nodes"][j][2]
        require(type(r) is list and len(r)==2 and all(type(a) is list and len(a)==63 and all(type(v) is int for v in a) for a in r),"source weight recipe")
        tasks.setdefault(i,set()).add(j); price.setdefault(p,[]).append(j)
    require(sum(map(len,tasks.values()))==864 and len(price)==22,"integration/profile coverage")
    return {i:sorted(x) for i,x in sorted(tasks.items())},price
def main():
    require(__debug__ and sys.flags.isolated==1,"run python3 -I -B")
    ap=argparse.ArgumentParser(description=__doc__)
    for flag in ("source","private-clone","public-clone","out"): ap.add_argument("--"+flag,type=pathlib.Path,required=True)
    modes=ap.add_mutually_exclusive_group(required=True);modes.add_argument("--preflight",action="store_true");modes.add_argument("--execute",action="store_true")
    a=ap.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    def status(**kw): (out/"status.json").write_text(json.dumps(kw,indent=2)+"\n")
    status(state="ACTIVE",nativeReceipt=None)
    try:
        # Snapshot exact pinned source bytes before subprocesses/readbacks.
        source=out/"pinned-source.py";source.write_bytes(pinned_source(a.source.resolve()))
        plan_raw=subprocess.run(["node",str(HERE/"prepare-reduced.mjs"),str(source),str(a.private_clone.resolve()),str(a.public_clone.resolve())],capture_output=True,check=True).stdout
        plan=json.loads(plan_raw); d,groups,profiles=source_objects(source)
        tasks,price=validate(plan,groups,profiles)
        slack=transfer(1200000000,10000000000)
        require(slack==F("5235411523793664306641/111210000000000000000000000000000") and slack>0 and transfer(1000000000,20000000000)<0 and transfer(1200000000,1000000000)<0,"finite transfer arithmetic/controls")
        result=dict(candidate=str(L),sourceSha256=PIN,planSha256=hashlib.sha256(plan_raw).hexdigest(),counts=plan["counts"],scalarSlack=str(SLACK),finiteSlack=str(slack),nativeReceipt=None,governor=None,kernelCertified=False)
        if a.preflight:
            status(state="PREFLIGHT_PASS",physicalReplay=False,wickReplay=False,**result);return
        # No automatic dispatch. Operator must reconcile live jobs first.
        mbytes=subprocess.run(["git","-C",str(a.public_clone.resolve()),"cat-file","blob","76638d9d761ecfa3efa9327721281aeb5c216cd2"],capture_output=True,check=True).stdout
        require(blobhash(mbytes)=="76638d9d761ecfa3efa9327721281aeb5c216cd2","moment script pin")
        moment=out/"moment_transfer.py";moment.write_bytes(mbytes)
        m=subprocess.run([sys.executable,"-I","-B",str(moment)],check=True,capture_output=True);(out/"moment-results.json").write_bytes(m.stdout)
        d["cubic_check"]()
        cpp=out/"price.cpp";binary=out/"price";cpp.write_text(d["INTEGER_PRICE_SOURCE"])
        subprocess.run(["c++","-std=c++17","-O3",str(cpp),"-o",str(binary)],check=True)
        cache={};raw={}
        for i,indices in tasks.items():
            raw[i]=integrate_group(d,groups,i,indices,binary,cache,out)
            status(state="ACTIVE",completedIntegrationGroups=sorted(raw),**result)
        checked=[]
        for p,indices in sorted(price.items()):
            parent,extra,g=profiles[p];target=copy.copy(g);target["nodes"]=[g["nodes"][j] for j in indices]
            rows,tail=raw[parent]
            d["price_schur"](target,[rows[j] for j in indices],tail)
            checked.extend(f"{parent}/{j}/{p}" for j in indices)
        require(len(checked)==1866 and set(checked)==set(plan["keys"]),"price coverage")
        (out/"checked-keys.json").write_text(json.dumps(sorted(checked),indent=2)+"\n")
        status(state="COMPOSED_CONVENTIONAL_NUMERICAL_REPLAY_PASS",physicalReplay=True,wickReplay=True,pricesChecked=1866,integrationsChecked=864,**result)
    except BaseException as exc:
        status(state="FAILED",error=repr(exc),nativeReceipt=None,physicalReplayComplete=False);raise
if __name__=="__main__": main()
