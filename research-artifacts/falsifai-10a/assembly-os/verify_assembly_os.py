#!/usr/bin/env python3
"""Actual process/file checks; energy inputs reconstructed from archived rows, not fresh producer."""
import hashlib, json, pathlib, subprocess, tempfile, time, platform
P=pathlib.Path
PIN={'assemble.mjs':'2e747f1119ad414446930638c6a395c926f3953a','analytic_allowance.cjs':'dc53a0161ad979b9dcfced6b8a0fa331494bfb6f','energy.tsv':'81846e984b1c2f2a72be554a9899988bc96b775d'}
OUTPUT={'energy.tsv':PIN['energy.tsv'],'analytic-results.json':'8ed6c8ee21080cc6670bd18af07d62c13dc45c91'}
def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def main():
 import sys
 root=P(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
 for k,v in PIN.items():
  if blob((root/k).read_bytes())!=v:raise RuntimeError('input identity '+k)
 data=(root/'energy.tsv').read_text().splitlines();header=data[0]+'\n';rows=data[1:];assert len(rows)==70
 raw=sorted(rows,key=lambda s:(int(s.split('\t')[0]),int(s.split('\t')[2])==0,int(s.split('\t')[1]),int(s.split('\t')[2])))
 exe=['node',str(root/'assemble.mjs')]; start=time.monotonic();a=subprocess.run(['node',str(root/'analytic_allowance.cjs')],capture_output=True,check=True);allowance=a.stdout;analytical_elapsed=time.monotonic()-start
 results=[]
 with tempfile.TemporaryDirectory() as td:
  w=P(td);(w/'a.tsv').write_text('\n'.join(raw[:14])+'\n');(w/'b.tsv').write_text('\n'.join(raw[14:])+'\n');(w/'allowance.json').write_bytes(allowance)
  def trial(name,args,success=False,existing=False,expected_message=None):
   dest=w/name
   if existing:dest.mkdir();(dest/'sentinel').write_text('unchanged')
   t=time.monotonic();p=subprocess.run(exe+[str(dest)]+[str(w/x) for x in args],capture_output=True);elapsed=time.monotonic()-t
   result={'name':name,'exit':p.returncode,'elapsed_s':round(elapsed,6),'stdout':p.stdout.decode(),'stderr':p.stderr.decode().replace(str(w),'<TMP>').replace(str(root),'<ROOT>')}
   if success:
    assert p.returncode==0 and set(x.name for x in dest.iterdir())==set(OUTPUT)
    result['output_blobs']={k:blob((dest/k).read_bytes()) for k in OUTPUT};assert result['output_blobs']==OUTPUT
   else:
    assert p.returncode!=0 and not p.stdout
    if expected_message:assert expected_message in result['stderr'],result
    if existing:assert list(dest.iterdir())==[dest/'sentinel'] and (dest/'sentinel').read_text()=='unchanged'
    else:assert not dest.exists(),name
   results.append(result)
  trial('canonical',['allowance.json','a.tsv','b.tsv'],True)
  trial('reverse',['allowance.json','b.tsv','a.tsv'],True)
  (w/'a-header.tsv').write_text(header+(w/'a.tsv').read_text());(w/'b-header.tsv').write_text(header+(w/'b.tsv').read_text())
  trial('headers',['allowance.json','a-header.tsv','b-header.tsv'],True)
  trial('existing',['allowance.json','a.tsv','b.tsv'],existing=True,expected_message='EEXIST')
  trial('missing-shard',['allowance.json','a.tsv','no.tsv'],expected_message='ENOENT')
  trial('missing-allowance',['no.json','a.tsv','b.tsv'],expected_message='ENOENT')
  trial('duplicate-shard',['allowance.json','a.tsv','b.tsv','a.tsv'],expected_message='duplicate key')
  trial('missing-rows',['allowance.json','a.tsv'],expected_message='missing energy rows')
  (w/'truncated.tsv').write_text((w/'a.tsv').read_text()[:-1]);trial('truncated',['allowance.json','truncated.tsv','b.tsv'],expected_message='incomplete shard line')
  r=raw[0].split('\t');r[5]=str(int(r[5])+1);(w/'changed-valid.tsv').write_text('\t'.join(r)+'\n'+'\n'.join(raw[1:14])+'\n');trial('valid-but-changed',['allowance.json','changed-valid.tsv','b.tsv'],expected_message='fresh outputs differ')
  r=raw[0].split('\t');r[6]='0';(w/'failed-row.tsv').write_text('\t'.join(r)+'\n'+'\n'.join(raw[1:14])+'\n');trial('failed-row',['allowance.json','failed-row.tsv','b.tsv'],expected_message='energy guard')
  j=json.loads(allowance);j['source_blob']='wrong';(w/'bad-source.json').write_text(json.dumps(j));trial('wrong-source',['bad-source.json','a.tsv','b.tsv'],expected_message='allowance source metadata')
  j=json.loads(allowance);j['scope']+=' altered';(w/'changed-metadata.json').write_text(json.dumps(j));trial('changed-metadata',['changed-metadata.json','a.tsv','b.tsv'],expected_message='fresh outputs differ')
  j=json.loads(allowance);j['rows'][0]['upper']='-1';(w/'negative.json').write_text(json.dumps(j));trial('negative-allowance',['negative.json','a.tsv','b.tsv'],expected_message='allowance row')
  j=json.loads(allowance);j['rows'][1]=j['rows'][0];(w/'duplicate.json').write_text(json.dumps(j));trial('duplicate-allowance',['duplicate.json','a.tsv','b.tsv'],expected_message='allowance row')
 print(json.dumps({'scope':'actual OS assembly only; archived energy rows rearranged, analytic source regenerated to reconstruct archive; no full producer replay or native validation','node':subprocess.check_output(['node','--version'],text=True).strip(),'python':platform.python_version(),'input_blobs':PIN,'output_blobs':OUTPUT,'analytical_elapsed_s':round(analytical_elapsed,6),'successes':sum(x['exit']==0 for x in results),'rejected':sum(x['exit']!=0 for x in results),'results':results},indent=2))
if __name__=='__main__':main()
