#!/usr/bin/env python3
"""Replay the archived downstream proof; does not regenerate expensive energy rows."""
import argparse, hashlib, json, subprocess, tempfile
from fractions import Fraction as Q
from pathlib import Path
from urllib.request import urlopen

BASE="https://raw.githubusercontent.com/zpsparks2026/optimizationproblems/"
P="research-artifacts/falsifai-10a/"
C="e6899677c7873604a19d02739eaa3164f0e6ab73"
B="7e8e20c893797f9aa3661f764aacfee25d2c486f"
F="c53392969bab9f221e37f317ee2ea6362b14a43b"
D="adfda107986a8bbeb902a84808e6622303b50194"
SPECS=[
("conventional/energy.tsv",C,"81846e984b1c2f2a72be554a9899988bc96b775d"),
("conventional/analytic-results.json",C,"8ed6c8ee21080cc6670bd18af07d62c13dc45c91"),
("panel-bridge/fresh_all70.tsv",B,"81846e984b1c2f2a72be554a9899988bc96b775d"),
("panel-bridge/FRESH_ANALYTIC_ALLOWANCE.json",B,"8ed6c8ee21080cc6670bd18af07d62c13dc45c91"),
("panel-bridge/panel_bridge.mjs",B,"1baaee0f8c0f3409fc25cddc67e439b672824e44"),
("fresh-panel/gate_input.json",F,"9420e0247d760b1b8afef48d1e40f041417590c6"),
("direct-panel/direct_replay.mjs",D,"4addd5bd7333a52bf0cf8a7bcd03b20dfa70018e"),
("fresh-panel/results.json",F,"c551ecc298954b331a662ed82a7ce06c9b974936")]
def require(x,m):
    if not x: raise ValueError(m)
def blob(raw):
    return hashlib.sha1(("blob "+str(len(raw))+"\0").encode()+raw).hexdigest()
def endpoint(near,far):
    h=Q(88263349,10**8) # Peng v1 equation (4.10), not Pinho's sharper receipt
    k=Q(1779706022902,10**12)
    pi=Q(3141592653589794,10**15)
    n,f=Q(near),Q(far)
    require(n>=0 and f>=0,"negative tail")
    gamma=h-n-f
    margin=2*k*gamma-pi
    require(gamma>0 and margin>0,"strict endpoint fails")
    return {"published_head":str(h),"gamma":str(gamma),"strict_margin":str(margin)}
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--offline-dir",type=Path,help="directory with paths in SPECS, no network")
    args=ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        for path,ref,want in SPECS:
            if args.offline_dir:
                raw=(args.offline_dir/path).read_bytes()
            else:
                with urlopen(BASE+ref+"/"+P+path,timeout=60) as fp: raw=fp.read()
            require(blob(raw)==want,"source identity: "+path)
            out=root/path
            out.parent.mkdir(parents=True,exist_ok=True)
            out.write_bytes(raw)
        def read(p): return (root/p).read_bytes()
        require(read(SPECS[0][0])==read(SPECS[2][0]),"energy link")
        require(read(SPECS[1][0])==read(SPECS[3][0]),"allowance link")
        def node(*paths):
            return json.loads(subprocess.check_output(["node",*(str(root/p) for p in paths)],timeout=600))
        panel=node(SPECS[4][0],SPECS[5][0],SPECS[0][0],SPECS[1][0])
        gate=json.loads(read(SPECS[5][0]))
        require(panel["fail"]==0 and panel["passes"]==768 and len(panel["rows"])==768,"panel coverage")
        require(all(r["i"]==i and r["cap"]==gate["caps"][i] for i,r in enumerate(panel["rows"])),"panel identity")
        tail=node(SPECS[6][0],SPECS[5][0])
        old=json.loads(read(SPECS[7][0]))["result"]
        require(all(tail[k]==v for k,v in old.items() if k!="scope"),"archived tail mismatch")
        print(json.dumps({"source_blob_matches":len(SPECS),"producer_bridge_links":2,"panel_pass":768,
          "tail_matches":len(old)-1,"near":tail["near_out"],"far":tail["far_out"],
          **endpoint(tail["near_out"],tail["far_out"]),
          "scope":"Archived outputs through exact downstream arithmetic; not a new energy producer run, independent review, or native certification."},indent=2))
if __name__=="__main__": main()
