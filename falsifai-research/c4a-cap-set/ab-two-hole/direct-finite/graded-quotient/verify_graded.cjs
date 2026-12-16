const fs = require('node:fs');
const crypto = require('node:crypto');
const raw = fs.readFileSync(process.argv[2]);
if (crypto.createHash('sha256').update(raw).digest('hex') !== '735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52') throw Error('source digest mismatch');
const masks = raw.toString().split('def outgoing : Array ℕ := #[')[1].split(']')[0].match(/\d+/g).map(Number);
const m = [1,2,10,50,100], radix = [2,5,5,2,2], start = [0,1,4,7,8], width = [1,2,2,1,1];
const block = [0,1,1,1,2,2,2,3,4];
const idx=(p,i)=>Math.floor(p/m[i])%radix[i];
const dim=(p,i)=>idx(p,i)===0?0:idx(p,i)===4?2:1;
const rank=p=>width.reduce((s,_,i)=>s+dim(p,i),0);
const range=n=>Array.from({length:n},(_,i)=>i);
const valid=(p,d)=>dim(p,block[d])<width[block[d]] && (idx(p,block[d])===0||d===start[block[d]]);
const rise=(p,d)=>{const i=block[d],e=idx(p,i);return p+((e===0?d-start[i]+1:4)-e)*m[i]};
const hit=(p,d)=>Boolean(masks[p]&(1<<d));
const arc=(p,x,y)=>x!==y&&hit(rise(p,x),block[x]===block[y]?start[block[y]]:y);
const out={selected_edges:0,rows:0,bad_rows:0,profiles:0,vertices:0,ordered_pairs:0,ordered_distinct_triples:0,arcs:0,mutual_pairs:0,cross_block_mutual_pairs:0,directed_triangles:0};
if(masks.length!==200)throw Error('length');
for(const p of range(200)){
  out.rows++;const sel=range(9).filter(d=>hit(p,d));out.selected_edges+=sel.length;
  if(masks[p]>=512||sel.length>2||sel.some(d=>rank(p)>3||!valid(p,d)||sel.some(e=>block[d]!==block[e])))out.bad_rows++;
  if(rank(p)>2)continue;
  out.profiles++;const u=range(9).filter(d=>valid(p,d));out.vertices+=u.length;
  for(const x of u)for(const y of u)if(x!==y){
    out.ordered_pairs++;if(arc(p,x,y))out.arcs++;
    if(x<y&&arc(p,x,y)&&arc(p,y,x)){out.mutual_pairs++;if(block[x]!==block[y])out.cross_block_mutual_pairs++;}
    for(const z of u)if(z!==x&&z!==y){out.ordered_distinct_triples++;if(arc(p,x,y)&&arc(p,y,z)&&arc(p,z,x))out.directed_triangles++;}
  }
}
if(out.selected_edges!==114||out.bad_rows||out.cross_block_mutual_pairs||out.directed_triangles)throw Error('certificate rejected');
console.log(JSON.stringify(out,null,2));
