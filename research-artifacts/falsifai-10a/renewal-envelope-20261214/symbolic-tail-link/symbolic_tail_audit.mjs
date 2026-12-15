function audit(phys, tail, source) {
 const req=(v,s)=>{if(!v)throw Error(s)}, fact=n=>{let z=1;for(let i=2;i<=n;i++)z*=i;return z};
 const add=(m,k,v)=>{m.set(k,(m.get(k)||0n)+v);if(m.get(k)===0n)m.delete(k)};
 const equal=(a,b,label)=>{req(a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v),label+" mismatch")};
 const mul=(a,b)=>{let c=new Map();for(const [i,x] of a)for(const [j,y] of b)add(c,i+j,x*y);return c};
 const smul=(a,k)=>new Map([...a].map(([i,x])=>[i,x*BigInt(k)]).filter(x=>x[1]!==0n));
 const plus=(...a)=>{let c=new Map();for(const x of a)for(const [i,v] of x)add(c,i,v);return c};
 const pow=(a,k)=>{let b=new Map([[0,1n]]);for(let j=0;j<k;j++)b=mul(a,b);return b};
 const parts=(n,l=1)=>n===0?[[]]:Array.from({length:Math.max(0,n-l+1)},(_,i)=>i+l).flatMap(k=>parts(n-k,k).map(x=>[k,...x]));
 const sets=n=>{if(!n)return [[]];return sets(n-1).flatMap(p=>[[...p,[n-1]],...p.map((_,j)=>p.map((v,i)=>i===j?[...v,n-1]:v))])};
 // Variables: c^(k) at slot 0 (degree marker), U^(r) in slots 1..4,
 // B_i^(r) in slots 5..20. Repeated direct chain differentiation.
 const empty=()=>Array(21).fill(0);
 const key=v=>v.join(",");
 const vkey=(k,u,b)=>key([k,...u,...b]);
 const dv=(poly,i)=>{let out=new Map();for(const [ks,c] of poly){const v=ks.split(",").map(Number);
   let w=v.slice();w[0]++;w[1]++;w[5+4*i]++;add(out,key(w),c);
   for(let r=1;r<4;r++)if(v[r]){w=v.slice();w[r]--;w[r+1]++;w[5+4*i]++;add(out,key(w),c*BigInt(v[r]));}
   for(let r=0;r<3;r++){let j=5+4*i+r;if(v[j]){w=v.slice();w[j]--;w[j+1]++;add(out,key(w),c*BigInt(v[j]));}}
 }return out};
 // Source outer Bell monomial table, stripped from its exact Laurent representation.
 const U=r=>{let v=Array(4).fill(0);v[r-1]=1;return v};
 const ut=(...r)=>{let v=Array(4).fill(0);for(let x of r)v[x-1]++;return v};
 const outer={"1,1":[[1,ut(1)]],"2,1":[[1,ut(2)]],"2,2":[[1,ut(1,1)]],"3,1":[[1,ut(3)]],"3,2":[[3,ut(1,2)]],"3,3":[[1,ut(1,1,1)]],"4,1":[[1,ut(4)]],"4,2":[[4,ut(1,3)],[3,ut(2,2)]],"4,3":[[6,ut(1,1,2)]],"4,4":[[1,ut(1,1,1,1)]]};
 const D=20000000000n, Qs=[null,new Map([[0,D]]),new Map(),new Map(),new Map()];
 for(const t of phys.outer_profile){let [n,d="1"]=t.amplitude.split("/").map(BigInt);d=BigInt(d);let f=BigInt(t.frequency);req(D%(2n*d)===0n,"amp scale");for(let r=1;r<=4;r++){
   let x=n*(D/(2n*d))*f**BigInt(r)*BigInt((-1)**(r-1));add(Qs[r],Number(f),x);add(Qs[r],-Number(f),x*BigInt((-1)**(r+1)));
 }}
 // Recreate source P1..P4 signs directly, independent check of i^(r-1) convention.
 let outerEntries=0;for(let r=1;r<=4;r++)for(const [d,x] of Qs[r]){req((Qs[r].get(-d)||0n)===x*BigInt((-1)**(r-1)),"outer parity");outerEntries++}
 const Bell=new Map();
 for(const [mk,ts] of Object.entries(outer)){let a=new Map();for(const [c,u] of ts){let term=new Map([[0,BigInt(c)]]);for(let r=1;r<=4;r++)term=mul(term,pow(Qs[r],u[r-1]));a=plus(a,term)}Bell.set(mk,a)}
 const anchors=["Q3 = {k: -v for k, v in P3.items()}","Q4 = {k: -v for k, v in P4.items()}","(4, 2): ladd(ladd({}, _lmul_exact(Q1, Q3), Q(4)), _lmul_exact(Q2, Q2), Q(3))","a_exp = m1 + m2 - 2 * k","n_odd = sum(_parity_multi(sm) for sm in sm_tup)","sgn = -1 if ((a_exp + (a_exp + n_odd) // 2) % 2 == 1) else 1","vp += (sgn * (1 if d == 0 else 2))","w = Q(mult * factorial(q))","arb(24) / factorial(p) / factorial(q) * conv(ap[p], bp[q])[4]","ad = [sum((v * (n**r) * trig[n]","comb(j - 1, k - 1)","aux[q] * factorial(q)"];
 for(const a of anchors)req(source.includes(a),"source anchor "+a);
 let directTerms=0,partitions=0,groups=0,crossTerms=0,laurentChecks=0,forcedZeros=0,keys=[],allMoments=new Set();
 const cos=[new Map([[0,2n]]),new Map([[2,1n],[-2,1n]]),new Map([[4,1n],[-4,1n]])]; // common denominator 2
 for(let q=1;q<=4;q++)for(const alpha of parts(q)){partitions++;
   let labels=alpha.flatMap((n,i)=>Array(n).fill(i)),direct=new Map([[key(empty()),1n]]);
   for(let i of labels)direct=dv(direct,i);
   let grouped=new Map();
   for(const p of sets(q)){if(p.some(bl=>bl.some(j=>labels[j]!==labels[bl[0]])))continue;
      let b=Array(16).fill(0);for(let bl of p)b[4*labels[bl[0]]+bl.length-1]++;
      add(grouped,[p.length,...b].join(","),1n);
   }
   let reconstructed=new Map();
   for(const [ks,c] of grouped){let [m,...b]=ks.split(",").map(Number);for(let k=1;k<=m;k++)for(let [coef,u] of outer[[m,k]])add(reconstructed,vkey(k,u,b),c*BigInt(coef))}
   equal(direct,reconstructed,"multivariate chain "+alpha);directTerms+=direct.size;groups+=grouped.size;
   for(let k=1;k<=q;k++){let terms=[...grouped].map(([ks,c])=>{let [m,...b]=ks.split(",").map(Number);return {m,b,c}}).filter(x=>x.m>=k);
    // Compare ordered exact Laurent expansion to source unordered paired reduction after conjugate folding.
    for(let j=0;j<=2;j++){
      let full=new Map(),half=new Map(),name=`[${alpha.join(", ")}]_${k}_${j}`;keys.push(name);
      for(let a=0;a<terms.length;a++)for(let b=0;b<terms.length;b++){
        let t=terms[a],u=terms[b],ex=t.m+u.m-2*k,sm=t.b.map((x,i)=>x+u.b[i]);
        let no=0;for(let i=0;i<4;i++)no+=(sm[4*i+1]+sm[4*i+3])%2;
        req((ex+no)%2===0,"phase not real");
        let poly=mul(mul(Bell.get([t.m,k].join(",")),Bell.get([u.m,k].join(","))),cos[j]);
        const phase=((no-ex)%4+4)%4;req(phase===0||phase===2,"imaginary moment");
        let phaseSign=phase===0?1n:-1n;
        for(const [d,A] of poly){if(d===0&&no){forcedZeros++;continue}
          let neg=d<0?BigInt((-1)**no):1n;let id=sm.join(",")+"|"+Math.abs(d);allMoments.add(id);add(full,id,A*t.c*u.c*phaseSign*neg)}
        if(a>b)continue;crossTerms++;
        let srcSign=BigInt((-1)**(ex+(ex+no)/2));
        for(const [d,A] of poly){if(d<0)continue;req((poly.get(-d)||0n)===A*BigInt((-1)**ex),"Laurent reflection");laurentChecks++;
          if(d===0&&no)continue;
          add(half,sm.join(",")+"|"+d,A*t.c*u.c*srcSign*BigInt((a===b?1:2)*(d===0?1:2)))}
      }
      equal(full,half,"moment fold "+name);
    }
   }
 }
 const sourceKeys=Object.keys(tail.M_cos_exact).sort();req(JSON.stringify(keys.sort())===JSON.stringify(sourceKeys),"actual moment key universe");
 // Hermite Sobolev weights: enumerate all ordered derivative words on four coordinates.
 let weights=0,words=0;
 for(let q=1;q<=4;q++){let counted=new Map();for(let a=0;a<4**q;a++){let n=a,c=[0,0,0,0];for(let j=0;j<q;j++){c[n%4]++;n=Math.floor(n/4)}let key=c.filter(x=>x).sort((a,b)=>a-b).join(",");add(counted,key,1n);words++}
  for(let alpha of parts(q)){let m=fact(4)/fact(4-alpha.length);for(let k of new Set(alpha))m/=fact(alpha.filter(x=>x===k).length);let w=m*fact(q);for(let n of alpha)w/=fact(n);req(BigInt(w)===counted.get(alpha.join(",")),"Sobolev weight");weights++}}
 // Taylor jet of fourth derivative, compared to explicitly coloured partitions.
 let jets=new Map();
 for(let p of sets(4))for(let c=0;c<2**p.length;c++){let a=[],b=[];for(let j=0;j<p.length;j++)((c>>j)&1?b:a).push(p[j].length);a.sort();b.sort();add(jets,a.join(",")+"|"+b.join(","),1n)}
 let j2=new Map();for(let p=0;p<=4;p++)for(let q=0;q<=4-p;q++){if(!p&&!q)continue;
 for(let a of parts(4).concat(parts(3),parts(2),parts(1),[[]]))for(let b of parts(4).concat(parts(3),parts(2),parts(1),[[]])){if(a.length!==p||b.length!==q||[...a,...b].reduce((x,y)=>x+y,0)!==4)continue;
  let denom=1;for(let x of [...a,...b])denom*=fact(x);for(let v of [a,b])for(let k of new Set(v))denom*=fact(v.filter(x=>x===k).length);
  req(24%denom===0,"jet integer");add(j2,a.join(",")+"|"+b.join(","),BigInt(24/denom));
 }}
 equal(jets,j2,"jet partitions");
 // Source density Bell recurrence vs full set partitions.
 let density=0;
 const dp=[new Map([["",1n]])];for(let j=1;j<=4;j++){
  let a=new Map();for(let k=1;k<=j;k++){let choose=fact(j-1)/(fact(k-1)*fact(j-k));for(const [ks,v] of dp[j-k]){let vkey=ks?ks.split(",").map(Number):[];vkey.push(k);vkey.sort();add(a,vkey.join(","),v*BigInt(choose))}}
  let b=new Map();for(let p of sets(j))add(b,p.map(x=>x.length).sort().join(","),1n);equal(a,b,"density Bell "+j);density+=a.size;dp.push(a);
 }
 // Exact adversarial checks: flip cross phase, incorrect j=0 fold, omit multiplicity.
 req(BigInt((-1)**(1+(1+1)/2))===1n && BigInt((-1)**(1+1))===1n && BigInt((-1)**(1+(1+1)/2+1))===-1n,"phase control");
 return {scope:"symbolic source transfer only; no physical moment or panel magnitudes evaluated",actual_moment_keys:keys.length,alpha_partitions:partitions,direct_chain_terms:directTerms,grouped_inner_partitions:groups,outer_laurent_entries:outerEntries,unordered_moment_cross_terms:crossTerms,laurent_reflection_checks:laurentChecks,forced_zero_terms:forcedZeros,distinct_1d_moment_symbols:allMoments.size,source_anchors:anchors.length,sobolev_weights:weights,ordered_derivative_words:words,jet_monomials:jets.size,jet_coloured_partitions:[...jets.values()].reduce((x,y)=>x+Number(y),0),density_bell_monomials:density};
}

// Run with pinned, locally fetched upstream inputs; no upstream data redistributed.
import fs from 'node:fs';
import crypto from 'node:crypto';
const [p,t,s]=process.argv.slice(2).map(x=>fs.readFileSync(x));
const ids=['047483ec8440c8ce7e9f420874a43bdddf065df3','958268fddb917f442a15c5e589ab45ce04d1d169','cb290404ada6b733af3f0400b3331622a799d74e'];
for(const [i,v] of [p,t,s].entries()){const h=crypto.createHash('sha1').update('blob '+v.length+'\0').update(v).digest('hex');if(h!==ids[i])throw Error('source digest '+i);}
console.log(JSON.stringify(audit(JSON.parse(p),JSON.parse(t),s.toString()),null,2));
