// Exact local endpoint certificate; source table not redistributed.
// node reader_certificate.cjs /path/to/pinned/FlagTable.lean
const fs=require("node:fs"),crypto=require("node:crypto");
function audit(raw) {
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const data=raw.match(/def outgoing\s*:[^=]*:=\s*#\[([\s\S]*?)\]/);
 assert(data,"source mask array absent");
 const masks=data[1].match(/\d+/g).map(Number), widths=[1,2,2,1,1],rad=[2,5,5,2,2],starts=[0,1,4,7,8];
 assert(masks.length===200,"wrong mask count");
 const spaces=[[1,3],[1,3,5,9,15]], unpack=n=>rad.map(r=>{let d=n%r;n=Math.floor(n/r);return d}), pack=ds=>ds.reduceRight((v,d,i)=>v*rad[i]+d,0);
 const local=(p,i)=>spaces[widths[i]-1][unpack(p)[i]];
 const subset=(a,b)=>(a&b)===a, pop=x=>{let n=0;while(x){n+=x&1;x>>=1}return n}, bits=m=>[0,1,2,3].filter(x=>(m>>x)&1);
 const dim=m=>Math.log2(pop(m)), dot=(f,v)=>pop(f&v)%2;
 let ins=Array.from({length:200},()=>[]), outs=Array.from({length:200},()=>[]);
 for(let p=0;p<200;p++) {
  assert(masks[p]<512,"mask overflow");
  for(let d=0;d<9;d++)if(masks[p]&(1<<d)){
   const i=starts.findLastIndex(s=>s<=d), a=local(p,i), w=widths[i], ds=unpack(p);
   let candidates=spaces[w-1].filter(t=>subset(a,t)&&dim(t)===dim(a)+1);
   assert(candidates.length&&d-starts[i]<candidates.length,"invalid direction");
   let b=candidates[d-starts[i]];
   ds[i]=spaces[w-1].indexOf(b);let q=pack(ds);
   assert(unpack(p).reduce((n,_,j)=>n+dim(local(p,j)),0)<=3,"rank");
   const e={p,q,i,a,b};outs[p].push(e);ins[q].push(e);
  }
 }
 const res={edge_count:outs.flat().length,incoming_profiles:0,outgoing_profiles:0,upper_vector_constraints:0,lower_functional_constraints:0,upper_double_profiles:0,lower_double_profiles:0,upper_inside_pairs:0,lower_inside_pairs:0,upper_widths:[0,0],lower_widths:[0,0],upper_nonunique:0,lower_nonunique:0,plane_codewords:0,plane_pairs:0,decode_deletions:0,decode_additions:0,controls:{}};
 assert(res.edge_count===114,"edge count");
 for(let p=0;p<200;p++){
  let I=ins[p], O=outs[p];
  for(const group of [I,O])assert(group.length<=2&&group.every(e=>e.i===group[0].i),"degree/common block");
  if(I.length){
   const {i,b}=I[0];let options=bits(b).filter(v=>I.every(e=>!((e.a>>v)&1)));
   assert(options.length,"upper representative impossible");
   let v=options[0];res.incoming_profiles++;res.upper_widths[widths[i]-1]++;if(options.length>1)res.upper_nonunique++;
   for(const e of I){assert((e.b>>v)&1 && !((e.a>>v)&1),"upper choice invalid");res.upper_vector_constraints++}
   if(I.length===2){res.upper_double_profiles++;if(dim(b)===2&&I.every(e=>dim(e.a)===1)){assert(I[0].a!==I[1].a,"lower lines not distinct");res.lower_inside_pairs++}}
  }
  if(O.length){
   const {i,a}=O[0];let opts=Array.from({length:1<<widths[i]},(_,f)=>f).filter(f=>bits(a).every(v=>dot(f,v)===0)&&O.every(e=>bits(e.b).filter(v=>!((a>>v)&1)).every(v=>dot(f,v)===1)));
   assert(opts.length,"lower functional impossible");
   let f=opts[0];res.outgoing_profiles++;res.lower_widths[widths[i]-1]++;if(opts.length>1)res.lower_nonunique++;
   for(const e of O){assert(bits(e.b).every(v=>dot(f,v)===(((a>>v)&1)?0:1)),"lower functional invalid");res.lower_functional_constraints++}
   if(O.length===2){res.lower_double_profiles++;if(dim(a)===0&&O.every(e=>dim(e.b)===1)){assert(O[0].b!==O[1].b,"upper lines not distinct");res.upper_inside_pairs++}}
  }
 }
 const planes=[];for(let mask=0;mask<256;mask++)if(pop(mask)===4&&Array.from({length:8},(_,i)=>i).filter(i=>mask&(1<<i)).reduce((x,y)=>x^y,0)===0)planes.push(mask);
 res.plane_codewords=planes.length;assert(planes.length===14,"plane count");
 for(let i=0;i<planes.length;i++)for(let j=0;j<i;j++){assert(pop(planes[i]^planes[j])>=4,"code distance");res.plane_pairs++}
 // Prefix is common and all positions outside the 8-row window are equivalent for ambiguity.
 // Use one common prefix bit and one representative outside-window bit, with plane bits shifted 1.
 const deletions=new Map, additions=new Map;
 for(const P of planes){let code=1|(P<<1);
  for(let i=0;i<10;i++){let bit=1<<i;let map=(code&bit)?deletions:additions;let neighbor=code^bit;assert(!map.has(neighbor)||map.get(neighbor)===code,"ambiguous decode");map.set(neighbor,code);}
 }
 res.decode_deletions=deletions.size;res.decode_additions=additions.size;
 const allLines=[3,5,9],full=15;
 res.controls.three_incoming_lines_rejected=bits(full).every(v=>allLines.some(a=>(a>>v)&1));
 res.controls.three_outgoing_lines_rejected=[0,1,2,3].every(f=>allLines.some(a=>bits(a).filter(v=>v).some(v=>dot(f,v)!==1)));
 res.controls.distance_two_code_rejected=pop(15^23)===2 && pop(15&23)===3;
 res.controls.zero_vector_rejected=outs.flat().every(e=>(e.a&1)!==0);
 res.controls.zero_functional_rejected=outs.flat().every(e=>bits(e.b).some(v=>!((e.a>>v)&1)&&dot(0,v)!==1));
 assert(Object.values(res.controls).every(Boolean),"negative control");
 return res;
}
const raw=fs.readFileSync(process.argv[2]);
const blob=crypto.createHash("sha1").update(Buffer.from("blob "+raw.length+"\0")).update(raw).digest("hex");
if(blob!=="57f231d7846da6195f0bce23b5779efb80757313")throw Error("source Git blob mismatch");
console.log(JSON.stringify(audit(raw.toString("utf8")),null,2));
