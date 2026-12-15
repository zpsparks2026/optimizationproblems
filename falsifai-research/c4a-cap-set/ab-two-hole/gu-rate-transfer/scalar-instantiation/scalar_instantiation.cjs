// Restricted-domain end-to-end scalar forest test using actual pinned node evaluator.
// This is not a competitive-size witness or rate verification.
function scalarTest(makeFiniteNode,source) {
  const assert=(p,m)=>{if(!p)throw Error(m)};
  const mod=x=>(x%3+3)%3;
  let seed=0x251a5b31c08b71e9n,mask=(1n<<64n)-1n;
  function rand(){seed=(seed+0x9e3779b97f4a7c15n)&mask;let z=seed;z=((z^(z>>30n))*0xbf58476d1ce4e5b9n)&mask;z=((z^(z>>27n))*0x94d049bb133111ebn)&mask;return z^(z>>31n)}
  function bits(n){let z=0n;for(let i=0;i<n;i+=64)z|=rand()<<BigInt(i);return z&((1n<<BigInt(n))-1n)}
  function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
  function frac(a,b=1n){let g=gcd(a,b);return [a/g,b/g]}
  const add=(a,b)=>frac(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>frac(a[0]*b[0],a[1]*b[1]),div=(a,b)=>frac(a[0]*b[1],a[1]*b[0]);
  const F=n=>frac(BigInt(n)),shrink=frac(999999997n,1000000000n);
  const s=mul(frac(100398638907519n,100000000000000n),shrink),v=mul(frac(100155933150965n,100000000000000n),shrink);
  const z=frac(2229206468135n,1000000000000n),D0=add(F(12),mul(F(44),s)),N=add(F(48),mul(F(2),mul(D0,v)));
  const weights={s:frac(1n,22n),v:div(F(1),D0),x:div(add(F(4),mul(F(4),z)),N),y:frac(1n,16n)};
  function words(k){let r=[[]];for(let i=0;i<k;i++)r=r.flatMap(a=>[0,1,2].map(x=>[...a,x]));return r}
  function topology(name){
    let sites=[],nodes=[],free=[];
    function node(layer,inputs,types,freeIx){
      const i=nodes.length,ws=inputs.map(id=>({id}));
      for(let j=0;j<types.length;j++){let k=sites.length,site={type:types[j],fixed:1+Number(rand()&1n),free:-1};if(freeIx.includes(j)){site.free=free.length;free.push(site.type)}sites.push(site);ws.push({leaf:k})}
      nodes.push({layer,ws});return i;
    }
    const fixed=-1;
    if(name==='star-chain'){let a=node(0,[fixed],Array(251).fill('s'),[0,17]);node(1,[a],Array(251).fill('s'),[0,29])}
    if(name==='side-chain'){let a=node(0,[fixed],Array(640).fill('v'),[0,17]);node(1,[a],Array(640).fill('v'),[0,29])}
    if(name==='first-ray'){let a=node(0,[fixed],[...Array(137).fill('x'),...Array(6).fill('y')],[0,137]);node(1,[a],[...Array(137).fill('x'),...Array(6).fill('y')],[1,138])}
    if(name==='second-ray'){let a=[];for(let j=0;j<3;j++)a.push(node(0,[],[...Array(3).fill('x'),...Array(180).fill('y')],[j]));node(1,[...a,fixed],Array(178).fill('y'),[0])}
    assert(free.length===4,'free dimension');return {nodes,sites,free};
  }
  const w=words(4),idx=a=>a.reduce((x,y)=>3*x+y,0);
  const run=[];
  for(const name of ['star-chain','side-chain','first-ray','second-ray']){
    let t=topology(name),mass=w.map(a=>a.reduce((p,x,i)=>{let [n,d]=weights[t.free[i]];return p*(x===0?2n*n:d)},1n));
    // Every point has same denominator product(2*d) times common nonzero fixed-leaf factor.
    let den=t.free.reduce((p,k)=>p*2n*weights[k][1],1n);
    let opts=words(t.nodes.length),records=[],best=null,pairTests=0,translateCount=0,coverage=0,signedSumChecks=0,badControl=false;
    for(let trial=0;trial<24;trial++){
      let rules=t.nodes.map(({ws})=>{let b=ws.length,sgn=bits(b),cols=Array.from({length:b},()=>bits(2*b+11));let rule=makeFiniteNode(source,b,cols,sgn,!!(rand()&1n));assert(rule.fullRank,'full rank control');return {rule,sgn}});
      let survivors=[];
      for(let k=0;k<w.length;k++){
        let a=w[k],out=[],pis=[],ok=true;
        for(let j=0;j<t.nodes.length;j++){
          let ws=t.nodes[j].ws,values=ws.map(e=>e.id!==undefined?(e.id<0?1:out[e.id]):(t.sites[e.leaf].free<0?t.sites[e.leaf].fixed:a[t.sites[e.leaf].free]));
          let plus=0n,zero=-1,nz=0;for(let i=0;i<values.length;i++){if(values[i]===0){zero=i;nz++}else if(values[i]===1)plus|=1n<<BigInt(i)}
          if(nz>1){ok=false;break}
          let r=rules[j].rule.evaluate(plus,zero);if(!r){ok=false;break}
          let pi=mod(values.reduce((acc,x,i)=>acc+(((rules[j].sgn>>BigInt(i))&1n)?-x:x),0));
          assert(pi===r.pi,'signed sum mismatch');signedSumChecks++;
          out.push(mod(r.colour));pis.push(pi);
        }
        if(ok&&out.at(-1)!==0)survivors.push({k,pis});
      }
      let W=survivors.reduce((p,a)=>p+mass[a.k],0n),sum=0n,trialBest=0n,pointFreq=new Map();
      for(let tr of opts){
        let cap=survivors.filter(a=>a.pis.every((x,j)=>x!==tr[j])).map(a=>a.k),set=new Set(cap),m=cap.reduce((p,k)=>p+mass[k],0n);
        sum+=m;translateCount++;
        for(let k of cap)pointFreq.set(k,(pointFreq.get(k)||0)+1);
        for(let i=0;i<cap.length;i++)for(let j=i+1;j<cap.length;j++){
          pairTests++;let c=idx(w[cap[i]].map((x,l)=>mod(-x-w[cap[j]][l])));assert(!set.has(c),'physical zero sum triple');
        }
        if(m>trialBest)trialBest=m;
        if(!best||m>best.mass)best={mass:m,cap,trial,tr};
      }
      let factor=2**t.nodes.length;
      assert(sum===W*BigInt(factor),'exact translate average identity');
      for(let a of survivors){assert(pointFreq.get(a.k)===factor,'pointwise translate incidence');coverage++}
      assert(trialBest*BigInt(opts.length)>=sum,'maximum less than average');
      records.push({trial,pretranslateWords:survivors.length,pretranslateMass:String(W),sumTranslatedMass:String(sum),bestMass:String(trialBest)});
      if(best.cap.length>=2)break;
    }
    // Independent explicit unrestricted line is not a cap. Every fixed physical leaf is identical.
    const a=[0,0,0,0],b=[1,0,0,0],c=[2,0,0,0];badControl=a.every((x,i)=>mod(x+b[i]+c[i])===0);
    assert(badControl,'negative control');assert(best,'no evaluated fixture');
    run.push({name,arity:t.nodes.map(n=>n.ws.length),physicalFreshLeaves:t.sites.length,freeLeaves:4,weights:t.free,commonDenominator:String(den),fixedLeafFactorPowerOfTwo:t.sites.length-4,translateCount,pairTests,pointwiseIncidencesChecked:coverage,signedSumChecks,records,best:{...best,mass:String(best.mass)},unrestrictedLineRejected:badControl});
  }
  return {scope:'restricted actual-arity scalar forest tests, deterministic matrices, not random-rate evidence or competitive witness',sourceBlob:'57f231d7846da6195f0bce23b5779efb80757313',ruleBlob:'0b0bc14710e711df0da8d5b98d786ec6261d75a7',run};
}
if(typeof module!=='undefined')module.exports={scalarTest};
