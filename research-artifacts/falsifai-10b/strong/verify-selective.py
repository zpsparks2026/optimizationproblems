"""Private conventional numerical replay, not native admission or a kernel proof.
Run --preflight before --execute. Actual worker/resource reconciliation is external."""
import argparse, base64, copy, hashlib, inspect, itertools, json, pathlib, runpy, subprocess, sys, zlib
from fractions import Fraction as F

PIN = "c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2"
BLOB = "7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc"
SLACK = F("445731151101451/21890000000000000000000000")
DONORS = {"7/87/13": (8,88,F("0.948549041086")),
          "7/91/26": (9,91,F("0.913245417659"))}
ANCHOR = '        if "source" in g:\n            factor = F(recipe)'
REPLACEMENT = '        if "source" in g or "_falsifai_scale" in g:\n            factor = F(g["_falsifai_scale"]) if "_falsifai_scale" in g else F(recipe)'
HERE = pathlib.Path(__file__).resolve().parent

def require(ok, message):
    if not ok:
        raise ValueError(message)

def blobhash(data):
    return hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()

def pinned_source(path):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest()==PIN and blobhash(data)==BLOB,"source byte pin")
    return data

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

def bind_row(row,groups,profiles):
    i,k,j = row["group"],row["index"],row["profile"]
    require(all(type(x) is int and x>=0 for x in (i,k,j)) and i<len(groups) and j<len(profiles),"root index")
    parent,extra,g = profiles[j]
    require(parent==i and k<len(g["nodes"]) and row["key"]==f"{i}/{k}/{j}","source root")
    node,cap,recipe = g["nodes"][k]
    oldscale=F(recipe) if extra else F(1)
    require(F(row["point"])==F(node) and F(row["originalCap"])==F(cap)
            and F(row["originalScale"])==oldscale,"source parameters")
    wg,wi,scale = row["weightGroup"],row["weightIndex"],F(row["scale"])
    require(type(wg) is int and type(wi) is int and 0<=wg<len(groups) and 0<=wi<len(groups[wg]["nodes"]),"weight locator")
    require(F(1,4)<=scale<=4 and F(1,4)<=oldscale<=4,"positive scale")
    if F(row["cap"])<F(cap):
        require(row["route"]=="donor" and DONORS.get(row["key"])==(wg,wi,scale),"lowered cap donor")
    else:
        require(row["route"]=="original" and (wg,wi,scale)==(i,k,oldscale),"original weight/scale")
    source_recipe=groups[wg]["nodes"][wi][2]
    require(type(source_recipe) is list and len(source_recipe)==2 and all(type(a) is list and len(a)==63 and all(type(v) is int for v in a) for a in source_recipe),"weight recipe shape")
    return (wg,wi)

def validate_plan(plan,groups,profiles):
    require(plan["schema"]=="falsifai.10b.selective-conventional-plan.v1" and plan["candidate"]=="4378/3125"
            and plan["sourceSha256"]==PIN and F(plan["minStrictSlack"])==SLACK,"plan identity")
    rows=plan["rows"]
    require(len(rows)==2523 and len({r["key"] for r in rows})==2523,"root count/duplicates")
    tasks={}
    changed=0
    donor_keys=set()
    for row in rows:
        wg,wi=bind_row(row,groups,profiles)
        tasks.setdefault(wg,set()).add(wi)
        if F(row["cap"])>F(row["originalCap"]): changed+=1
        if row["route"]=="donor": donor_keys.add(row["key"])
    require(changed==7 and donor_keys==set(DONORS) and sum(map(len,tasks.values()))==956,"selection counts")
    require(plan["counts"]=={"prices":2523,"integrations":956,"increases":7,"decreases":2,"omittedPriceUses":650},"reported counts")
    return {g:sorted(indices) for g,indices in sorted(tasks.items())}

def patch_scale(code):
    require(code.count(ANCHOR)==1,"scale patch anchor")
    return code.replace(ANCHOR,REPLACEMENT)

def donor_checker(d):
    # Only the positive scaling branch changes. The source-vs-base penalty
    # remains based on the target profile, not on the donor's parent.
    namespace=dict(d)
    code=patch_scale(inspect.getsource(d["price_schur"]))
    exec(compile(code,"<pinned-price-scaling-adapter>","exec"),namespace)
    return namespace["price_schur"]

def prepare(source,private,public):
    cmd=["node",str(HERE/"prepare.mjs"),str(source),str(private),str(public)]
    raw=subprocess.run(cmd,check=True,capture_output=True).stdout
    return json.loads(raw),hashlib.sha256(raw).hexdigest()

def pinned_dependency(key,private,public):
    pins=json.loads((HERE/"PINS.json").read_text())
    repo,path,ref,sha=pins[key]
    local=private if repo=="zpsparks2026/falsifai-app" else public if repo=="zpsparks2026/optimizationproblems" else None
    require(local is not None,"dependency repository")
    data=subprocess.run(["git","-C",str(local),"show",ref+":"+path],capture_output=True,check=True).stdout
    require(blobhash(data)==sha,"dependency blob "+key)
    return data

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

def verify_prices(rows,profiles,raw_by_group,base_check,donor_check):
    batches={}
    for row in rows:
        key=(row["profile"],row["weightGroup"],row["key"] if row["route"]=="donor" else "")
        batches.setdefault(key,[]).append(row)
    checked=[]
    for (j,wg,donor_key),items in sorted(batches.items()):
        parent,extra,profile=profiles[j]
        g=copy.copy(profile)
        g["nodes"]=[]
        raws,tail=raw_by_group[wg]
        lines=[]
        for row in items:
            point,_,recipe=profile["nodes"][row["index"]]
            g["nodes"].append([point,row["cap"],recipe])
            lines.append(raws[row["weightIndex"]])
        if donor_key:
            require(len(items)==1 and items[0]["key"]==donor_key,"donor batch")
            g["_falsifai_scale"]=items[0]["scale"]
            donor_check(g,lines,tail)
        else:
            require(wg==parent and "_falsifai_scale" not in g,"original batch")
            base_check(g,lines,tail)
        checked.extend(row["key"] for row in items)
    require(len(checked)==len(rows) and len(set(checked))==len(rows),"price coverage")
    return checked

def main():
    if not __debug__: raise RuntimeError("Run without Python -O; upstream uses assertions.")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source",type=pathlib.Path,required=True)
    ap.add_argument("--private-clone",type=pathlib.Path,required=True)
    ap.add_argument("--public-clone",type=pathlib.Path,required=True)
    ap.add_argument("--out",type=pathlib.Path,required=True)
    mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--preflight",action="store_true")
    mode.add_argument("--execute",action="store_true")
    a=ap.parse_args()
    source=a.source.resolve();private=a.private_clone.resolve();public=a.public_clone.resolve();out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    def status(**kw):
        (out/"status.json").write_text(json.dumps(kw,indent=2)+"\n")
    status(state="ACTIVE",scope="conventional source-linked replay, no native claim")
    try:
        plan,plan_sha=prepare(source,private,public)
        d,groups,profiles=source_objects(source)
        tasks=validate_plan(plan,groups,profiles)
        donor=donor_checker(d)
        upper=F(3125,4378)-SLACK
        require(0<upper and 1/upper>F(4378,3125),"strict reciprocal")
        result={"candidate":"4378/3125","sourceSha256":PIN,"planSha256":plan_sha,"counts":plan["counts"],
                "minStrictSlack":str(SLACK),"scalarUpper":str(upper),"strictReciprocalGap":str(1/upper-F(4378,3125)),
                "nativeReceipt":None,"governor":None,"kernelCertified":False}
        if a.preflight:
            status(state="PREFLIGHT_PASS",physicalReplay=False,wickReplay=False,**result)
            return
        # Caller must reconcile live reservations and approved included resources
        # before using --execute. This is not a native admission token.
        moment=out/"moment_transfer.py"
        moment.write_bytes(pinned_dependency("moment_transfer.py",private,public))
        m=subprocess.run([sys.executable,str(moment)],check=True,capture_output=True)
        (out/"moment-results.json").write_bytes(m.stdout)
        d["cubic_check"]()
        cpp=out/"price.cpp";binary=out/"price"
        cpp.write_text(d["INTEGER_PRICE_SOURCE"])
        subprocess.run(["c++","-std=c++17","-O3",str(cpp),"-o",str(binary)],check=True)
        raw_by_group={};cache={}
        for group,indices in tasks.items():
            raw_by_group[group]=integrate_group(d,groups,group,indices,binary,cache,out)
            status(state="ACTIVE",completedIntegrationGroups=sorted(raw_by_group),**result)
        checked=verify_prices(plan["rows"],profiles,raw_by_group,d["price_schur"],donor)
        require(len(checked)==2523,"all price obligations")
        (out/"checked-keys.json").write_text(json.dumps(sorted(checked),indent=2)+"\n")
        status(state="COMPOSED_CONVENTIONAL_NUMERICAL_REPLAY_PASS",physicalReplay=True,wickReplay=True,
               pricesChecked=len(checked),integrationsChecked=sum(map(len,tasks.values())),**result)
        print("PASS: selected exact numerical components and strict transfer arithmetic. Review the universal analytical proof and rights; not a native/kernel/Governor receipt.")
    except BaseException as exc:
        status(state="FAILED",error=repr(exc),physicalReplayComplete=False,nativeReceipt=None)
        raise

if __name__=="__main__":
    main()
