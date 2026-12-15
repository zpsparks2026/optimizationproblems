"""Execute mutation rejection controls without touching original evidence."""
import pathlib,tempfile,subprocess,json,struct
r=pathlib.Path.cwd();res=[]
for tag in ('V_interval_zero','seed_weight_zero'):
 with tempfile.TemporaryDirectory() as td:
  p=pathlib.Path(td)
  names=['full_seed.bin','V_REPAIRED_FULL_le64.bin','Z_REPAIRED_FULL_le64.bin','exact_laurent_local.txt']
  target='V_REPAIRED_FULL_le64.bin' if tag.startswith('V') else 'full_seed.bin'
  for f in names:
   if f!=target:(p/f).symlink_to(r/f)
  raw=bytearray((r/target).read_bytes())
  if tag.startswith('V'):
   # first nonzero archived interval in positive frequency 1
   i=next(i for i in range(1604) if struct.unpack_from('<dd',raw,16*i)!=(0.,0.));raw[16*i:16*i+16]=b'\0'*16;exe='v_mpfr_review';args=['1','1']
  else:
   # first row: header+delta+1603 sqrt intervals+row header+u,g; each x,w 24 bytes
   off=20+24*1604+8+48; k=struct.unpack_from('<i',raw,20+24*1604+4)[0];i=next(i for i in range(k) if any(struct.unpack_from('<qi qi',raw,off+48*i+24)[j] for j in (0,2)));start=off+48*i+24;raw[start:start+24]=b'\0'*24;exe='seed_mpfr';args=['0','0']
  (p/target).write_bytes(raw);x=subprocess.run([str(r/exe),*args],cwd=p,capture_output=True,text=True);assert x.returncode==2,(x.returncode,x.stderr);res.append({'test':tag,'returncode':x.returncode,'rejected':True,'stdout':x.stdout.strip(),'stderr':x.stderr.strip()})
(r/'SEED_V_NEGATIVE_CONTROLS.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
