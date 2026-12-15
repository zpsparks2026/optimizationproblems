(function(){
// Exact K+2 deletion mask enumeration. Node.js, integer arithmetic.
const assert=(x,m)=>{if(!x)throw Error(m)};
const R=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const s of [-1,1])for(const t of [-1,1]){let v=Array(5).fill(0);v[i]=s;v[j]=t;R.push(v)}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const K=R.filter(v=>v[4]===0&&v.every(x=>x>=0)), A=R.filter(v=>!K.includes(v)), p=[1,1,1,1,0];
assert(K.length===6&&A.length===34,"root counts");
function det(rows){let M=rows.map(r=>r.slice()),sgn=1,prev=1;for(let k=0;k<4;k++){let j=k;while(j<5&&!M[j][k])j++;if(j===5)return 0;if(j!==k){[M[j],M[k]]=[M[k],M[j]];sgn=-sgn}let pivot=M[k][k];for(let i=k+1;i<5;i++){for(let j=k+1;j<5;j++){let z=M[i][j]*pivot-M[i][k]*M[k][j];assert(z%prev===0,"Bareiss");M[i][j]=z/prev}M[i][k]=0}prev=pivot}return sgn*M[4][4]}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b){[a,b]=[b,a%b]}return a}
function* comb(n,k,a=[],s=0){if(!k){yield a;return}for(let i=s;i<=n-k;i++)yield*comb(n,k-1,[...a,i],i+1)}
const V=new Map(),stats={bases:0,singular:0,lowNonrootBases:0};
for(const cut of [false,true])for(const I of comb(34,cut?4:5)){
 stats.bases++;const rows=I.map(i=>A[i]);if(cut)rows.push(p);let d=det(rows);if(!d){stats.singular++;continue}
 const b=I.map(()=>1);if(cut)b.push(2);
 const n=Array.from({length:5},(_,j)=>det(rows.map((r,i)=>r.map((x,k)=>k===j?b[i]:x))));
 if(d<0){d=-d;for(let j=0;j<5;j++)n[j]=-n[j]}
 let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;for(let j=0;j<5;j++)n[j]/=g;
 assert(rows.every((r,i)=>dot(r,n)===b[i]*d),"Cramer");
 if(dot(p,n)>2*d||dot(n,n)<2*d*d||R.some(r=>r.every((x,i)=>x*d===n[i])))continue;
 let bad=[];for(let i=0;i<34;i++)if(dot(A[i],n)>d)bad.push(i);
 if(bad.length>3)continue;
 stats.lowNonrootBases++;
 const key=[...n,d].join(",");
 V.set(key,{n,d,bad,q:dot(n,n)});
}
const hist={},witnesses=[];let badMasks=[];let max=0;let noStar=0,noStarBad=0,starBad=0,noStarHist={},exceptional=new Set();
function hasStar(D){for(let i=0;i<5;i++)for(let a of [-1,1]){let good=true;for(let j=0;j<5;j++)if(i!==j&&!D.some(v=>v[i]===a&&Math.abs(v[j])===1))good=false;if(good)return true}return false}
for(let i=0;i<4;i++){let m=[];for(let j=0;j<4;j++)if(i!==j){let v=[0,0,0,0,0];v[i]=-1;v[j]=1;m.push(v.join())}exceptional.add(m.sort().join(";"))}for(const I of comb(34,3)){
 const vs=[...V.values()].filter(v=>v.bad.every(i=>I.includes(i)));
 let cap=0;for(const v of vs){if(v.q===2*v.d*v.d&&vs.some(w=>w.q>2*w.d*w.d&&dot(v.n,w.n)>=2*v.d*w.d))continue;cap+=v.q>=4*v.d*v.d?1000:Math.floor(v.q/(4*v.d*v.d-v.q))}
 const D=[...K,...I.map(i=>A[i])],star=hasStar(D);if(!star){noStar++;noStarHist[cap]=(noStarHist[cap]||0)+1;if(cap>6){noStarBad++;assert(exceptional.has(I.map(i=>A[i].join()).sort().join(";")),"unclassified no-star K residual")}}else if(cap>6)starBad++;if(cap>6)badMasks.push({cap,extra:I.map(i=>A[i]),vs});hist[cap]=(hist[cap]||0)+1;if(cap>max){max=cap;witnesses.length=0}if(cap===max)witnesses.push({extra:I.map(i=>A[i]),vertices:vs});
}
assert(Object.values(hist).reduce((a,b)=>a+b,0)===5984,'K+3 mask count');
assert(noStarBad===4&&exceptional.size===4&&starBad===188,"bad-mask partition");
const excRows=R.filter(v=>!K.includes(v)&&!([-1].includes(v[0])&&v.slice(1,4).some(x=>x===1)&&v[4]===0)),E=new Map();assert(excRows.length===31,"exceptional rows");let excBases=0;
for(const I of comb(31,5)){excBases++;const rows=I.map(i=>excRows[i]);let d=det(rows);if(!d)continue;const n=Array.from({length:5},(_,j)=>det(rows.map(r=>r.map((x,k)=>k===j?1:x))));if(d<0){d=-d;for(let j=0;j<5;j++)n[j]=-n[j]}let g=n.reduce((g,x)=>gcd(g,x),d);d/=g;for(let j=0;j<5;j++)n[j]/=g;
assert(rows.every(r=>dot(r,n)===d),"exceptional Cramer");if(dot(n,n)<2*d*d||R.some(r=>r.every((x,i)=>x*d===n[i]))||excRows.some(r=>dot(r,n)>d))continue;E.set([...n,d].join(),{n,d,q:dot(n,n)})}
const expected=new Set();for(let a of [-1,1]){for(let j=1;j<4;j++){let v=[a,1,1,1,0];v[j]=0;expected.add([...v,1].join())}expected.add([a,1,1,1,0,1].join())}
assert(E.size===8&&[...E.keys()].every(k=>expected.has(k))&&excBases===169911,"exceptional vertex classification");
const result={stats,vertices:V.size,hist,max,noStar,noStarHist,noStarBad,starBad,exceptionalBases:excBases,exceptionalVertices:[...E.values()],badCount:badMasks.length};

console.log(JSON.stringify(result,null,2));return result;
})();
