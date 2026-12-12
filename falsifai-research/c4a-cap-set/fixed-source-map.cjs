const fs=require('fs'),crypto=require('crypto');
function fixedMapModule(mtext,rtext,paths){
 const ok=(v,s)=>{if(!v)throw Error(s)}, B=i=>1n<<BigInt(i-1), low=x=>(x&-x).toString(2).length, high=x=>x.toString(2).length, has=(x,i)=>Boolean(x&B(i)), range=n=>Array.from({length:n},(_,i)=>i+1), mask=p=>p.reduce((a,i)=>a|B(i),0n), eq=(p,q)=>p.length===q.length&&p.every((x,i)=>x===q[i]), xorRead=(x,rr)=>rr.reduce((z,i)=>z^+has(x,i),0);
 const matching=new Map(), readers=new Map();
 for(const line of mtext.trim().split(/\r?\n/).slice(1)){const [m,w,h,t]=line.split("\t"), key=m+","+w+","+parseInt(h,16);ok(!matching.has(key),"matching duplicate");matching.set(key,+t)}
 for(const line of rtext.trim().split(/\r?\n/).slice(1)){const [mode,leg,h,rs]=line.split("\t"),key=[mode,leg,parseInt(h,16)].join(",");ok(!readers.has(key),"reader duplicate");readers.set(key,rs.split(",").map(Number))}
 ok(matching.size===16497&&readers.size===207654,"source counts");
 const orients=new Map();
 for(const row of paths.results){const a=Array(row.b).fill(-1);row.paths.forEach((s,j)=>[...s].forEach((x,i)=>{ok(j+3*i<row.b&&a[j+3*i]===-1&&/[01]/.test(x),"path index");a[j+3*i]=+x}));ok(a.every(x=>x===0||x===1),"path coverage");orients.set(row.b,a)}
 function reduce(cols){
   const basis=new Map(), coeff=new Map();
   for(let i=0;i<cols.length;i++){let x=cols[i],c=B(i+1);while(x){const p=low(x);if(!basis.has(p)){basis.set(p,x);coeff.set(p,c);break}x^=basis.get(p);c^=coeff.get(p)}}
   const p=[...basis.keys()].sort((a,b)=>a-b);
   for(let i=p.length-1;i>=0;i--)for(let j=0;j<i;j++)if(has(basis.get(p[j]),p[i])){basis.set(p[j],basis.get(p[j])^basis.get(p[i]));coeff.set(p[j],coeff.get(p[j])^coeff.get(p[i]))}
   return {p,basis,coeff};
 }
 function dual(cols,b){const c=reduce(cols);ok(c.p.length===b,"singular flag");return range(b).map(j=>range(b).reduce((v,i)=>has(c.coeff.get(i),j)?v|B(b+1-i):v,0n))}
 function target(p,b){const s=p.length;if(s===0)return -1;if(s===1)return p[0]<b?p[0]+1:0;const m=s===2?2:s<5?3:s<7?5:7,w={2:6,3:7,5:10,7:15}[m],u=s===m?0:p[s-m-1];let h=0;for(const i of p)if(i>u&&i<=u+w)h|=1<<(i-u-1);let t=matching.get([m,w,h].join(","));return t&&u+t<=b?u+t:0}
 function role(b,h,kind){
   const a=orients.get(b);ok(a&&h>=0&&h<b,"height");const e=a[h], k=kind==="upper"?(e?h-1:h+2):(e?h+2:h-1);
   if(k<9||b-k<9)return null;
   const l=a[k-2],r=a[k+1],mode=l===r?"same":l===0?"upper":"lower",leg=l===r?(kind==="upper"?0:1):e;
   ok((mode==="same"||mode===kind),"reader kind");
   ok(h===(kind==="upper"?(e?k+1:k-2):(e?k-2:k+1)),"role inverse");
   return {k,e,mode,leg,kp:e?b-k:k}
 }
 function rows(b,h,kind,q){
   const r=role(b,h,kind);if(!r)return [];
   const {k,kp,mode,leg}=r;
   if(Math.min(k,b-k)<16){
     const missing=range(kp).filter(i=>!q.includes(i)),extra=q.filter(i=>i>kp);
     if(kind==="upper"&&missing.length===1&&extra.length===0)return missing;
     if(kind==="lower"&&missing.length===0&&extra.length===1)return extra;
     return [];
   }
   const u=kp-16;
   if(q.slice(0,u).some((x,i)=>x!==i+1)||q.length<u||q.some(x=>x>u+32))return [];
   const local=q.slice(u).map(i=>i-u), key=[mode,leg,Number(mask(local))].join(",");
   return (readers.get(key)||[]).map(i=>i+u)
 }
 function createFlag(cols,b){
   ok(cols.length===b&&cols.every(x=>x>0n&&x<(1n<<BigInt(b))),"flag bounds");const ds=dual(cols,b), a=orients.get(b);ok(a,"unsupported arity");
   function edge(rawPlus,zero){
     const h=rawPlus.length,e=a[h],v=e?ds:cols,raw=new Set(rawPlus);ok(!raw.has(zero),"zero is plus");
     const S=e?range(b).filter(j=>j!==zero&&!raw.has(j)):rawPlus.slice().sort((i,j)=>i-j);
     if(S.length===0)return 1;
     const lo=reduce(S.map(j=>v[j-1])),hi=reduce(S.concat(zero).map(j=>v[j-1])),d=target(lo.p,b);
     if(!d||!eq(hi.p,lo.p.concat(d).sort((i,j)=>i-j)))return null;
     const up=rows(b,h,"upper",hi.p),dn=rows(b,h,"lower",lo.p);
     let bit=xorRead(hi.basis.get(d),up);for(const p of dn){ok(lo.basis.has(p),"lower read not pivot");bit^=+has(lo.basis.get(p),d)}
     return bit?-1:1;
   }
   // Exact column-pair enumeration in the oriented flag; the direct edge function is separate.
   function leg(rawPlus,side,verify){
     const k=rawPlus.length,h=side==="plus"?k-2:k+1;if(h<0||h>=b)return {pairs:0,selected:0,failed:0,checked:0,skippedChecks:0};
     const e=a[h],v=e?ds:cols,raw=new Set(rawPlus),X=e?range(b).filter(j=>!raw.has(j)):rawPlus.slice(),Y=range(b).filter(j=>!X.includes(j));
     const isDel=(side==="plus")!==Boolean(e), W=reduce(X.map(j=>v[j-1])),p=W.p;
     const S=isDel?X:Y, values=S.map((j,i)=>isDel?p.reduce((z,r)=>has(W.coeff.get(r),i+1)?z|B(r):z,0n):p.reduce((z,r)=>has(v[j-1],r)?z^W.basis.get(r):z,v[j-1]));
     let pairs=0,selected=0,failed=0,checked=0,skippedChecks=0;
     function rawEdges(i,j){if(side==="plus"){const s=rawPlus.filter(x=>x!==i&&x!==j);return [edge(s,i),edge(s,j)]}return [edge(rawPlus.concat(j),i),edge(rawPlus.concat(i),j)]}
     for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){
       pairs++;const vi=values[i],vj=values[j];ok(vi&&vj&&vi!==vj,"independent basis values");
       let active=false,diff=0;
       if(isDel){const u=high(vi),w=high(vj);if(u===w){const d=high(vi^vj),q=p.filter(x=>x!==u);if(target(q.filter(x=>x!==d),b)===d){active=true;diff=xorRead(W.basis.get(u),rows(b,h,"upper",q))}}}
       else{const u=low(vi),w=low(vj);if(u===w){const d=low(vi^vj),q=p.concat(u).sort((x,y)=>x-y);if(target(q,b)===d){active=true;diff=rows(b,h,"lower",q).reduce((z,r)=>z^(r===u?1:+has(W.basis.get(r),u)),0)}}}
       if(active){selected++;if(!diff)failed++;if(verify){const [c1,c2]=rawEdges(S[i],S[j]);ok(c1!==null&&c2!==null&&+(c1!==c2)===diff,"actual edge color disagrees");checked++}}
       else if(verify&&skippedChecks<3){const [c1,c2]=rawEdges(S[i],S[j]);ok(c1===null||c2===null,"nonselected pair unexpectedly selected");skippedChecks++}
     }
     return {pairs,selected,failed,checked,skippedChecks};
   }
   function evaluate(word,verify=false){
     ok(word.length===b&&word.every(x=>x===-1||x===0||x===1),"word");const plus=range(b).filter(i=>word[i-1]===1),zero=range(b).filter(i=>word[i-1]===0);
     if(zero.length>1)return {color:null};if(zero.length===1)return {color:edge(plus,zero[0])};
     // Reject all unpriced words, rather than silently relying on the positive-rank pair classifier at boundary ranks.
     if(Math.min(plus.length,b-plus.length)<9)return {color:null,unpriced:true};
     const legs=[leg(plus,"plus",verify),leg(plus,"minus",verify)];return {color:legs.some(z=>z.failed)?null:0,legs};
   }
   function literalAllNonzero(rawPlus){
     const k=rawPlus.length;if(Math.min(k,b-k)<9)return {color:null,unpriced:true};
     const raw=new Set(rawPlus),negative=range(b).filter(j=>!raw.has(j));let pairs=0,selected=0,failed=0;
     for(const [side,S] of [["plus",rawPlus],["minus",negative]])for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++){
       const x=S[i],y=S[j];let c1,c2;
       if(side==="plus"){const s=rawPlus.filter(z=>z!==x&&z!==y);c1=edge(s,x);c2=edge(s,y)}
       else{c1=edge(rawPlus.concat(y),x);c2=edge(rawPlus.concat(x),y)}
       pairs++;if(c1!==null&&c2!==null){selected++;if(c1===c2)failed++}
     }
     return {color:failed?null:0,pairs,selected,failed};
   }
   return {edge,evaluate,literalAllNonzero};
 }
 function regression(){
   let rng=0x63c00f17;function rand(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng>>>0}function bit(){return rand()&1}
   let roles=0,priced=0;for(const [b,a] of orients)for(let h=0;h<b;h++)for(const kind of ["upper","lower"]){roles++;const r=role(b,h,kind);if(r)priced++}
   const b=144,a=orients.get(b), modes={};for(let k=16;k<=b-16;k++){const m=""+a[k-2]+a[k+1];if(!modes[m]||Math.abs(k-b/2)<Math.abs(modes[m]-b/2))modes[m]=k}
   const tests=Object.entries(modes).map(([mode,k])=>({mode,k,central:true}));for(const k of [9,13])tests.push({mode:""+a[k-2]+a[k+1],k,central:false});
   let pairs=0,selected=0,failed=0,checked=0,skippedChecks=0,accepted=0,rejected=0,onezero=0,onezeroAccepted=0,results=[],literal=[],cycles=0,boundaryRejects=0;
   for(const {mode,k,central} of tests)for(let rep=0;rep<2;rep++){
     let p=range(k);if(central&&rep===1){p[k-1]+=3;p[k-2]+=1}const f=range(b).filter(i=>!p.includes(i)),w=p.map(i=>f.reduce((z,j)=>j>i&&bit()?z|B(j):z,B(i))),q=f.map(B);
     function mix(xs){for(let t=0;t<3*xs.length;t++){let i=rand()%xs.length,j=rand()%xs.length;if(i!==j)xs[i]^=xs[j]}}
     mix(w);mix(q);for(let i=0;i<q.length;i++)q[i]^=w[rand()%w.length];
     const F=createFlag(w.concat(q),b),word=range(b).map(i=>i<=k?1:-1),v=F.evaluate(word,true);
     for(const t of v.legs){pairs+=t.pairs;selected+=t.selected;failed+=t.failed;checked+=t.checked;skippedChecks+=t.skippedChecks}
     if(v.color===0)accepted++;else rejected++;
     for(const pos of [1,k,k+1,b]){const u=word.slice();u[pos-1]=0;const r=F.evaluate(u);onezero++;if(r.color!==null)onezeroAccepted++}
     if(!rep&&(!central&&k===9||central&&mode==="01")){
       const z=F.literalAllNonzero(range(k));ok(z.color===v.color&&z.pairs===v.legs.reduce((s,t)=>s+t.pairs,0)&&z.selected===v.legs.reduce((s,t)=>s+t.selected,0)&&z.failed===v.legs.reduce((s,t)=>s+t.failed,0),"literal full filter mismatch");literal.push({mode,k,...z});
     }
     for(let t=0;t<12;t++){
       const ijk=[];while(ijk.length<3){const j=rand()%b+1;if(!ijk.includes(j))ijk.push(j)}
       const [i,j,l]=ijk,A=range(b).filter(z=>!ijk.includes(z)).slice(0,Math.max(0,k-2));
       const C=[F.edge(A.concat(j),i),F.edge(A.concat(l),j),F.edge(A.concat(i),l)];
       ok(C.some(z=>z===null),"accepted proper one-zero cycle");cycles++;
     }
     for(const k0 of [0,1,8,b-8,b-1,b]){ok(F.evaluate(range(b).map(j=>j<=k0?1:-1)).color===null,"unpriced accepted");boundaryRejects++}
     results.push({mode,k,central,rep,color:v.color,legs:v.legs})
   }
   ok(checked===selected&&selected>0&&failed>0&&accepted>0&&rejected>0,"coverage");
   return {roles,priced,flagCount:results.length,pairs,selected,failed,checked,skippedChecks,accepted,rejected,onezero,onezeroAccepted,literal,cycles,boundaryRejects,results,scope:"Actual fixed source-path and matching/readers, deterministic nonuniform flags; exact per-pair evaluation cross-check, not rate estimation."}
 }
 return {createFlag,role,regression};
}
function pinned(p,s){const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s)throw Error('blob mismatch '+p);return b.toString('utf8')}
if(require.main===module){const m=fixedMapModule(pinned(process.argv[2],'a433193c06f45de389e13a50a155a2d18e3e4adc'),pinned(process.argv[3],'5ac14565bbb83c857a56df1f42d30599a97d2e69'),JSON.parse(pinned(process.argv[4],'89fd395508f3ff8efa3e5939033eaacc2ff0a635')));console.log(JSON.stringify(m.regression(),null,2))}
module.exports={fixedMapModule};
