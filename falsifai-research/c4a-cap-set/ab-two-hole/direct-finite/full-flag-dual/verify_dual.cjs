const fs=require('node:fs'), crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(raw).digest('hex')!=='735c11d69be4a5001eb8c19f93e4216a599132d0a6e5321cf35bf6804d481b52')throw Error('source digest');
const ck=(x,s)=>{if(!x)throw Error(s)}, range=n=>Array.from({length:n},(_,i)=>i), rev=(x,n)=>{let y=0;for(let i=0;i<n;i++)y=2*y+((x>>i)&1);return y}, parity=x=>{let p=0;while(x){p^=1;x&=x-1}return p};
const masks=raw.toString().split('def outgoing : Array ℕ := #[')[1].split(']')[0].match(/\d+/g).map(Number);
const weights=[1,2,10,50,100],radix=[2,5,5,2,2],width=[1,2,2,1,1],start=[0,1,4,7,8],block=[0,1,1,1,2,2,2,3,4];
const idx=(p,i)=>Math.floor(p/weights[i])%radix[i], dim=(p,i)=>idx(p,i)===0?0:idx(p,i)===4?2:1, d2=d=>d===0?4:d===4?0:d;
const dual=p=>1-idx(p,4)+2*(1-idx(p,3))+4*d2(idx(p,2))+20*d2(idx(p,1))+100*(1-idx(p,0));
const inv=q=>1-Math.floor(q/100)%2+2*d2(Math.floor(q/20)%5)+10*d2(Math.floor(q/4)%5)+50*(1-Math.floor(q/2)%2)+100*(1-q%2);
const di=(p,i)=>Math.floor(p/[1,2,4,20,100][i])%[2,2,5,5,2][i],dd=(p,i)=>di(p,i)===0?0:di(p,i)===4?2:1;
let edges=[];ck(masks.length===200,'shape');for(const p of range(200)){ck(dual(p)<200&&inv(dual(p))===p&&dual(inv(p))===p,'involution');for(const d of range(9))if(masks[p]&(1<<d)){let i=block[d],e=idx(p,i);ck(dim(p,i)<width[i]&&(e===0||d===start[i]),'invalid edge');let q=p+((e===0?d-start[i]+1:4)-e)*weights[i];edges.push([p,q,i]);}}
ck(edges.length===114,'edge count');const de=edges.map(([p,q,i])=>[dual(q),dual(p),4-i]);for(const [p,q,i] of de)ck(dd(q,i)===dd(p,i)+1&&range(5).every(j=>j===i||di(p,j)===di(q,j)),'dual edge');
function degrees(es){return range(200).map(p=>[es.filter(e=>e[0]===p),es.filter(e=>e[1]===p)].map(a=>{ck(a.length<=2&&new Set(a.map(e=>e[2])).size<=1,'degree');return a.length}))};const ds=degrees(edges),dt=degrees(de);for(const p of range(200))ck(ds[p][0]===dt[dual(p)][1]&&ds[p][1]===dt[dual(p)][0],'degree swap');
// Actual subspaces independently represented by 128-bit masks, not Python sets.
const U=range(128), bit=U.map(x=>1n<<BigInt(x)), full=(1n<<128n)-1n;
const values=m=>U.filter(x=>(m&bit[x])!==0n), orth=U.map(h=>U.reduce((m,x)=>parity(x&h)?m:m|bit[x],0n));
const complement=m=>values(m).reduce((a,h)=>a&orth[h],full), reverse=m=>values(m).reduce((a,x)=>a|bit[rev(x,7)],0n), dspace=m=>reverse(complement(m));
const prof=(m,bs)=>{let shift=0;return bs.map(w=>{let t=0;for(const x of values(m))if(!(x&((1<<shift)-1)))t|=1<<((x>>shift)&((1<<w)-1));shift+=w;return t})};
const localDual=(m,w)=>range(1<<w).reduce((a,x)=>range(1<<w).every(y=>!(m&(1<<y))||!parity(x&y))?a|(1<<rev(x,w)):a,0);
const piv=m=>values(m).reduce((p,x)=>p|(x&-x),0);
let levels=[new Set([1n])];for(let k=0;k<7;k++){let next=new Set;for(const m of levels[k]){let v=values(m);for(const x of U)if(!(m&bit[x])){let s=m;for(const y of v)s|=bit[x^y];next.add(s)}}levels.push(next)}
ck(levels.map(x=>x.size).join(',')==='1,127,2667,11811,11811,2667,127,1','subspace counts');let count=0;for(const level of levels)for(const m of level){let d=dspace(m),p=prof(m,width),q=prof(d,width.slice().reverse()),want=p.map((x,i)=>localDual(x,width[i])).reverse();ck(dspace(d)===m&&piv(d)===rev(127^piv(m),7)&&want.every((x,i)=>x===q[i]),'actual duality');count++}
console.log(JSON.stringify({actual_subspaces:count,double_duals:count,pivot_checks:count,local_block_checks:5*count,source_profiles:200,dual_profiles:200,source_edges:edges.length,dual_edges:de.length,edge_direction_checks:de.length,degree_swap_checks:400},null,2));
