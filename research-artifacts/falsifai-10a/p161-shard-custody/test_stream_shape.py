# Structural memory test only: deliberately synthetic profile and accumulator bytes.
# No Hermite coefficients, FFT computation, or pair-stream proof is supplied here.
import hashlib,json,pathlib,subprocess,tempfile
D=pathlib.Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
enc=lambda x:json.dumps(x,separators=(',',':')).encode('ascii')
N=1401;M=2100;Q=2**62;count=(M+1)*(M+2)//2;slots=(N+1)*(N+3)//4
with tempfile.TemporaryDirectory() as td:
 t=pathlib.Path(td);pf=t/'profile.json'
 # Dense decimal strings in C and A make the parse/BigInt memory realistic.
 # A small enough to satisfy A norm; lin=0 makes the final correction zero.
 az=['0' if j%2==0 else '1000000000000000' for j in range(N+1)]
 ar=['1000000000000000']*(N+1);cz=[str(Q)]+['0']*N;cr=['1000000000000000000']*(N+1)
 prof=enc(dict(A=[az]+[ar]*M,C=[cz]+[cr]*M,lin=['0']*(N+1)));pf.write_bytes(prof);ph=sha(prof);profile_bytes=len(prof);del prof
 prod=sha(b'SYNTHETIC shape test only, no actual producer');entries=[];paths=[];shard_bytes=0
 for i in range(8):
  lo=i*count//8;hi=(i+1)*count//8;pairhash=sha(f'SYNTHETIC NOT COMPUTED {lo}:{hi}'.encode())
  # Big accumulator strings to exercise realistic data width, cancel exactly.
  acc=[str((1 if i%2==0 else -1)*10**24)]*slots
  data=enc(dict(schema='kgagg-q80-v1',lo=lo,hi=hi,profile_sha256=ph,producer_sha256=prod,pair_input_sha256=pairhash,acc=acc))
  path=t/f'shard{i}.json';path.write_bytes(data);paths.append(path);shard_bytes+=len(data)
  entries.append(dict(lo=lo,hi=hi,sha256=sha(data),pair_input_sha256=pairhash));del acc,data
 plan=enc(dict(schema='kgagg-shards-v1',n=N,m=M,profile_sha256=ph,producer_sha256=prod,shards=entries));pp=t/'plan.json';pp.write_bytes(plan)
 cmd=['node','--max-old-space-size=2048',str(D/'merge_stream_cli.js'),sha(plan),str(pp),str(pf),*map(str,paths)]
 r=subprocess.run(cmd,capture_output=True,check=True);lines=r.stdout.splitlines();assert lines[0]==f'{N} {slots}'.encode() and len(lines)==slots+1
 expected=(f'{j} {d} 0'.encode() for j in range(N+1) for d in range(1-j%2,N-j+1,2));assert all(a==b for a,b in zip(lines[1:],expected))
 # Corrupt the final shard: no stdout from already read valid predecessors.
 with paths[-1].open('ab') as f:f.write(b' ')
 red=subprocess.run(cmd,capture_output=True);assert red.returncode!=0 and not red.stdout
 print(json.dumps(dict(N=N,M=M,structural_pairs=count,retained_slots=slots,shards=len(paths),profile_bytes=profile_bytes,shard_bytes=shard_bytes,output_sha256=sha(r.stdout),late_corruption_rejected=True,status='SYNTHETIC STRUCTURE ONLY; no computed pair evidence'),indent=2))
