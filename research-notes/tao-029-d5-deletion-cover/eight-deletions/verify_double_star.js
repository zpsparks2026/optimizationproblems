(function(){
// Exact K+2 deletion mask enumeration. Node.js, integer arithmetic.
const assert=(x,m)=>{if(!x)throw Error(m)};
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const s of [-1,1])for(const t of [-1,1]){let v=Array(5).fill(0);v[i]=s;v[j]=t;R.push(v)}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function det(rows){let M=rows.map(r=>r.slice()),sgn=1,prev=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!M[j][k])j++;if(j===5)return 0;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn}let pivot=M[k][k];for(let i=k+1;i<5;i++){for(let j=k+1;j<5;j++){let z=M[i][j]*pivot-M[i][k]*M[k][j];assert(z%prev===0,"Bareiss");M[i][j]=z/prev}M[i][k]=0}prev=pivot}return sgn*M[4][4]}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function* comb(n,k,a=[],s=0){if(!k){yield a;return}for(let i=s;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1)}

const star=(i,s,signs)=>R.filter(v=>v[i]===s&&v.every((x,j)=>j===i||x===0||x===signs[j]));
const F=star(0,1,[1,1,1,1,1]), p1=[1,0,0,0,0], msk=(v)=>R.reduce((m,r,i)=>dot(v,r)>1?m|(1n<<BigInt(i)):m,0n), rm=rs=>R.reduce((m,r,i)=>rs.includes(r)?m|(1n<<BigInt(i)):m,0n);
const KM=[];for(let I of comb(5,4))for(let b=0;b<16;b++){let v=Array(5).fill(0);I.forEach((i,j)=>v[i]=(b>>j&1)?1:-1);KM.push(msk(v))}
const types=[];for(let k=0;k<=4;k++)types.push({j:0,s:-1,sg:[-1,...Array.from({length:4},(_,i)=>i<k?1:-1)],id:"opp"+k});
for(let s of [-1,1])for(let t of [-1,1])for(let k=0;k<=3;k++)types.push({j:1,s,sg:[t,s,...Array.from({length:3},(_,i)=>i<k?1:-1)],id:[s,t,k].join(":")});
const stats={bases:0,singular:0,retainedCases:0,skippedK:0},hist={},residual=[];
for(const ty of types){const F2=star(ty.j,ty.s,ty.sg),D=[...new Set([...F,...F2])],A=R.filter(v=>!D.includes(v)),p2=Array(5).fill(0);p2[ty.j]=ty.s;const extra=8-D.length;assert(extra===0||extra===1,"mask size");const V=new Map();
for(const cuts of [[],[p1],[p2],[p1,p2]])for(const I of comb(A.length,5-cuts.length)){
 stats.bases++;const rows=[...I.map(i=>A[i]),...cuts];let d=det(rows);if(!d){stats.singular++;continue}
 const n=Array.from({length:5},(_,j)=>det(rows.map(r=>r.map((x,k)=>k===j?1:x))));
 if(d<0){d=-d;for(let j=0;j<5;j++)n[j]=-n[j]}let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;for(let j=0;j<5;j++)n[j]/=g;
 assert(rows.every(r=>dot(r,n)===d),"Cramer");
 let q=dot(n,n);if(dot(p1,n)>d||dot(p2,n)>d||q<2*d*d||(q===2*d*d&&(dot(p1,n)===d||dot(p2,n)===d))||R.some(r=>r.every((x,i)=>x*d===n[i])))continue;
 let bad=[];for(let i=0;i<A.length;i++)if(dot(A[i],n)>d)bad.push(i);if(bad.length>extra)continue;V.set([...n,d].join(","),{n,d,bad,q});
}
for(const I of comb(A.length,extra)){const del=[...D,...I.map(i=>A[i])],m=rm(del);if(KM.some(k=>(k&m)===k)){stats.skippedK++;continue}stats.retainedCases++;const vs=[...V.values()].filter(v=>v.bad.every(i=>I.includes(i)));
const high=(F0,j,s)=>{const q=del.filter(r=>r[j]===s&&!F0.includes(r)).length;return [2,3,6,7,8][q]};
let h=high(F,0,1)+high(F2,ty.j,ty.s),l=0;for(const v of vs){if(v.q*4===11*v.d*v.d&&ty.j===1&&v.n[0]===v.d&&v.n[1]===ty.s*v.d&&vs.filter(w=>w.q===3*w.d*w.d&&w.n[0]===w.d&&w.n[1]===ty.s*w.d&&[2,3,4].every(j=>w.n[j]===0||w.n[j]*v.n[j]>0)).length===3){assert([2,3,4].every(j=>2*Math.abs(v.n[j])===v.d),'half-leaf shape');const ss=[1,ty.s,...[2,3,4].map(j=>Math.sign(v.n[j]))];for(const j of [2,3,4])assert([0,1].some(i=>!del.some(r=>r[i]===ss[i]&&r[j]===-ss[j])),'retained opposite center-leaf edge');for(const [i,j] of [[2,3],[2,4],[3,4]])assert(!del.some(r=>r[i]===ss[i]&&r[j]===ss[j]),'retained positive leaf pair');stats.redundancy=(stats.redundancy||0)+1;continue;}let z=v.q<4*v.d*v.d?Math.floor(v.q/(4*v.d*v.d-v.q)):100;if(v.q===3*v.d*v.d&&v.n.filter(x=>Math.abs(x)===v.d).length===3){const outs=[0,1,2,3,4].filter(i=>v.n[i]===0);const strict=[0,ty.j].filter(j=>(j===0&&v.n[j]===v.d)||(j===ty.j&&v.n[j]===ty.s*v.d));const unsafe=outs.map(i=>[-1,1].filter(s=>{const missing=[0,1,2,3,4].filter(j=>j!==i&&Math.abs(v.n[j])===v.d&&del.some(r=>r[i]===s&&r[j]*v.n[j]===v.d));return missing.length>1||(missing.length===1&&!strict.includes(missing[0]));}));if(unsafe.every(x=>x.length<2))z=2;}l+=z;}let c=h+l;if(c===11&&ty.j===1&&((h===5&&l===6)||(h===4&&l===7))){const ts=vs.filter(v=>v.q===3*v.d*v.d&&v.n[0]===v.d&&v.n[1]===ty.s*v.d);assert(ts.length===3,'three common-center triangles');const leaves=ts.map(v=>v.n.findIndex((x,i)=>i>=2&&x!==0));assert(new Set(leaves).size===3,'one triangle per leaf');const ss=[1,ty.s,...[2,3,4].map(j=>Math.sign(ts.find(v=>v.n[j]!==0).n[j]))];const q0=[{F:F,j:0,s:1},{F:F2,j:1,s:ty.s}].filter(o=>del.filter(r=>r[o.j]===o.s).length===4);assert(q0.length>=1,'q0 group');assert(q0.some(o=>[0,1,2,3,4].filter(j=>j!==o.j).every(j=>o.F.some(r=>r[o.j]===o.s&&r[j]===ss[j]))),'aligned q0 group');for(const i of [2,3,4])assert([2,3,4].some(j=>i!==j&&[-1,1].every(s=>!del.some(r=>r[i]===ss[i]&&r[j]===s))),'triangle leaf bounded by one');stats.blocking=(stats.blocking||0)+1;c=10;}hist[c]=(hist[c]||0)+1;if(c>10)residual.push({id:ty.id,h,l,extra:I.map(i=>A[i]),vs});
}
}
assert(residual.length===0,'all cases covered');const result={stats,hist,residual};if(typeof console!=="undefined")console.log(JSON.stringify(result));return result;
})();
