// Read-only pinned source reconstruction. No source matching entries redistributed.
const fs=require('fs'),crypto=require('crypto');
const src=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha1').update('blob '+src.length+'\0').update(src).digest('hex')!=='52d0b9b3399b6233ea815dc6f5838473f2ce62cf')throw Error('source pin mismatch');
const run=(src) => {
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const tables=[26,410].map(n=>new Map([...src.match(new RegExp(`def table${n}[^\\n]*\\n\\s*\\[([\\s\\S]*?)\\]`))[1].matchAll(/\((\d+),\s*(\d+)\)/g)].map(x=>[+x[1],+x[2]])));
 const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c},bit=x=>31-Math.clz32(x&-x),idx=(x,j)=>{while(j--)x&=x-1;return bit(x)};
 let state=123456789;const rng=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state};
 function basis(cols,mask,b){
  const a=Array(b).fill(0);let p=0;
  for(let j=0;j<b;j++)if(mask>>j&1){let v=cols[j];for(let k=0;k<b;k++)if(a[k]&&(v>>k&1))v^=a[k];if(!v)continue;let k=bit(v);for(let i=0;i<b;i++)if(a[i]>>k&1)a[i]^=v;a[k]=v;p|=1<<k}
  return {a,p};
 }
 function dual(cols,b){let a=Array.from({length:b},(_,i)=>cols.reduce((v,c,j)=>v|((c>>i&1)<<j),0)),I=Array.from({length:b},(_,i)=>1<<i);
  for(let j=0;j<b;j++){let k=a.findIndex((r,i)=>i>=j&&(r>>j&1));assert(k>=0,"singular");[a[j],a[k]]=[a[k],a[j]];[I[j],I[k]]=[I[k],I[j]];for(let i=0;i<b;i++)if(i!==j&&(a[i]>>j&1)){a[i]^=a[j];I[i]^=I[j]}}
  return I.map(x=>{let y=0;for(let i=0;i<b;i++)y|=(x>>i&1)<<(b-1-i);return y});
 }
 function match(p,b){let s=pc(p);if(!s)return -1;if(s===1){let d=bit(p)+1;return d<b?d:-1}let u=s>4?idx(p,s-5)+1:0,w=s===2?6:10,t=tables[s===2?0:1].get((p>>u)&((1<<w)-1));return t===undefined||u+t>=b?-1:u+t}
 const counts=[];
 for(let b of [7,8,9,10,12]){let c={b,matrices:8,mixed_candidates:0,mixed_accepted:0,cyclic_candidates:0,cyclic_accepted:0,duality_checks:0};let full=(1<<b)-1;
 for(let rep=0;rep<c.matrices;rep++){
  let cols=[];do{cols=Array.from({length:b},()=>rng()&full)}while(pc(basis(cols,full,b).p)!==b);
  let dcols=dual(cols,b),cache=[new Map(),new Map()];
  const get=(o,m)=>{let x=cache[o].get(m);if(!x){x=basis(o?dcols:cols,m,b);cache[o].set(m,x)}return x};
  const col=(p,z)=>{let s=pc(p);if(z===0)return s>=3&&s<=b-3&&get(0,p).p===(1<<s)-1?0:-1;let neg=full^p^z;if(!p||!neg)return 1;let o=s*2>b-1?1:0,S=o?neg:p;s=pc(S);let L=get(o,S),d=match(L.p,b);if(d<0)return -1;let U=get(o,S|z);if(U.p!==(L.p|(1<<d)))return -1;let rr=((1<<(s+2))-1)&~U.p,lr=L.p&~((1<<(s-1))-1),u=pc(rr)===1?(U.a[d]>>bit(rr)&1):0,l=pc(lr)===1?(L.a[bit(lr)]>>d&1):0;return 1+(u^l)};
  for(let P=0;P<=full;P++){let n=pc(P);assert((get(0,P).p===(1<<n)-1)===(get(1,full^P).p===(1<<(b-n))-1),"duality");c.duality_checks++;
   if(col(P,0)!==0)continue;
   for(let i=0;i<b;i++)for(let j=i+1;j<b;j++)if((P>>i&1)===(P>>j&1)){
    c.mixed_candidates++;let a=col((P^(1<<j))&~(1<<i),1<<i),q=col((P^(1<<i))&~(1<<j),1<<j);
    if(a>=0&&q>=0){c.mixed_accepted++;assert((a+q)%3===0,"mixed violation")}
   }
  }
  for(let i=0;i<b;i++)for(let j=i+1;j<b;j++)for(let k=j+1;k<b;k++){let special=(1<<i)|(1<<j)|(1<<k),outside=full^special;
   for(let a=outside;;a=(a-1)&outside){for(let reverse=0;reverse<2;reverse++){let [x,y,z]=reverse?[i,k,j]:[i,j,k];c.cyclic_candidates++;if(col(a|(1<<y),1<<x)>=0&&col(a|(1<<z),1<<y)>=0&&col(a|(1<<x),1<<z)>=0){c.cyclic_accepted++;throw Error("cycle violation")}}if(!a)break}
  }
 }
 counts.push(c)}
 return {seed:123456789,scope:"finite deterministic stress tests, not the universal proof",counts};
};
console.log(JSON.stringify(run(src.toString('utf8')),null,2));
