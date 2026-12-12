import hashlib,json,pathlib,subprocess,tempfile
D=pathlib.Path(__file__).resolve().parent
sha=lambda x:hashlib.sha256(x).hexdigest()
enc=lambda x:json.dumps(x,separators=(',',':')).encode('ascii')
assert sha((D/'kgagg.hpp').read_bytes())=='0906a7b9d540e395d26abdd9fc9ab5592887873e3b98cede2559ab449832b014'
assert sha((D/'shard_merge.js').read_bytes())=='4434ea4ad9d8d2193d6deed51f1c6daef009b2da9dea248b185ad4df9a8c3b1b'
assert sha((D/'merge_compose_cli.js').read_bytes())=='8faf99dc30e6e1aca13c99a46c9962cef512463aee36ad6cefabc66151add7b6'
exe=D/'bound_fixture'; prod=sha(exe.read_bytes())
def call(*args):return subprocess.run([str(exe),*map(str,args)],capture_output=True,check=True).stdout
cases=0;slots=0;shards=0;controls=[];large=None
with tempfile.TemporaryDirectory() as td:
 t=pathlib.Path(td)
 def case(n,m,parts):
  global cases,slots,shards
  total=(m+1)*(m+2)//2
  bounds=sorted(set([0,total]+[min(total,k*total//parts) for k in range(1,parts)]))
  p=call('profile',n,m);pf=t/'profile.json';pf.write_bytes(p);ph=sha(p)
  entries=[];sf=[]
  for lo,hi in zip(bounds,bounds[1:]):
   pairbytes=call('pairs',n,m,lo,hi);pairhash=sha(pairbytes)
   data=call('shard',n,m,lo,hi,ph,prod,pairhash)
   path=t/f'shard{lo}.json';path.write_bytes(data);sf.append(path)
   entries.append(dict(lo=lo,hi=hi,sha256=sha(data),pair_input_sha256=pairhash));shards+=1
  plan=enc(dict(schema='kgagg-shards-v1',n=n,m=m,profile_sha256=ph,producer_sha256=prod,shards=entries));planpath=t/'plan.json';planpath.write_bytes(plan)
  cmd=['node',str(D/'merge_compose_cli.js'),sha(plan),str(planpath),str(pf),*map(str,sf)]
  expected=call('finish',n,m);out=subprocess.check_output(cmd);assert out==f"{n} {(n+1)*(n+3)//4}\n".encode()+expected; assert subprocess.check_output([str(D/"compose")],input=out)==subprocess.check_output([str(D/"compose")],input=f"{n} {(n+1)*(n+3)//4}\n".encode()+expected)
  size=(n+1)*(n+3)//4;assert len(out.splitlines())==size+1
  cases+=1;slots+=size
  return cmd,planpath,pf,sf,sha(out)
 for n in (1,3,7,15,31):
  for m in (0,1,3,7,11):case(n,m,3)
 large=case(1401,0,1)[4]
 cmd,planpath,pf,sf,_=case(7,4,3)
 def red(name,args):
  r=subprocess.run(args,capture_output=True);assert r.returncode!=0 and not r.stdout,name;controls.append(name)
 red('bad pin',cmd[:2]+['0'*64]+cmd[3:])
 red('missing shard',cmd[:-1]);red('reversed',cmd[:5]+cmd[5:][::-1])
 for label,path in [('plan',planpath),('profile',pf),('shard',sf[0])]:
  old=path.read_bytes();path.write_bytes(old+b' ');red(label+' mutation',cmd);path.write_bytes(old)
 ph=sha(call('profile',7,4)); pairhash=sha(call('pairs',7,4,0,2)); red('partial producer',[str(exe),'partial','7','4','0','2',ph,prod,pairhash]); red('poisoned ordinal',[str(exe),'poison','7','4','0','2',ph,prod,pairhash]); red('false pair digest',[str(exe),'shard','7','4','0','2',ph,prod,'0'*64]) 
 red('bad producer digest',[str(exe),'shard','7','4','0','2',ph,'bad',pairhash])
print(json.dumps(dict(cases=cases,retained_slots_compared=slots,separate_producer_shards=shards,large_n1401_output_sha256=large,controls=controls,scope='synthetic C++ producer transport only; no production pairs'),indent=2))
