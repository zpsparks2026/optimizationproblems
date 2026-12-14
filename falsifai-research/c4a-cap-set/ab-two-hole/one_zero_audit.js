// Independently authored; input is the pinned source file, not bundled here.
// Run: node one_zero_audit.js WindowDPAndMatching.lean
const fs=require("node:fs");
const crypto=require("node:crypto");
const assert=require("node:assert/strict");
const bytes=fs.readFileSync(process.argv[2]);
const blob=crypto.createHash("sha1").update("blob "+bytes.length+"\0").update(bytes).digest("hex");
function audit(src,blob,assert) {
  assert.equal(blob,"52d0b9b3399b6233ea815dc6f5838473f2ce62cf");
  function parse(name) {
    const m=src.match(new RegExp("def "+name+"\\s*:[^=]+:=\\s*\\[([\\s\\S]*?)\\]"));
    assert(m && !m[1].replace(/\((\d+)\s*,\s*(\d+)\)/g,"").replace(/[\s,]/g,""));
    return [...m[1].matchAll(/\((\d+)\s*,\s*(\d+)\)/g)].map(x=>[Number(x[1]),Number(x[2])]);
  }
  const tab26=parse("table26"),tab410=parse("table410");
  const pow=n=>1n<<BigInt(n);
  function pop(x){let k=0;while(x){x&=x-1;k++;}return k;}
  function checkTable(tab,m,w){
    const H=new Map(),U=new Set();
    for(const [h,t] of tab){
      assert(h>=0&&h<(1<<w)&&t>=0&&t<w&&pop(h)<=m&&!(h>>t&1)&&!H.has(h)&&!U.has(h|(1<<t)));
      H.set(h,t);U.add(h|(1<<t));
    }
    const adj=new Map([...H].map(([h,t])=>{
      let u=h|(1<<t),a=[];
      for(let j=0;j<w;j++)if(u>>j&1){let v=u^(1<<j);if(v!==h&&H.has(v))a.push(v);}
      return[h,a];
    }));
    let edges=0,twoStepPaths=0;
    for(const [h,a] of adj){
      edges+=a.length;
      for(const k of a)for(const l of adj.get(k)){twoStepPaths++;assert(!adj.get(l).includes(h));}
    }
    return {entries:tab.length,edges,twoStepPaths};
  }
  function products(tab,m,w){
    let total=0n;
    for(const [h,t] of tab){
      if(pop(h)>m)continue;
      let l=m,p=1n;
      for(let j=0;j<w;j++){
        if(h>>j&1){p*=(pow(l)-1n)*pow(m+1-l);l--;}
        else p*=pow(m-l+(j>t?1:0));
      }
      total+=p;
    }
    return total;
  }
  function forward(tab,m,w){
    const lookup=new Map(tab);
    let dp=new Map([["0,-1",1n]]);
    for(let j=0;j<w;j++){
      const next=new Map();
      const add=(h,d,v)=>{const key=h+","+d;next.set(key,(next.get(key)||0n)+v);};
      for(const [key,v] of dp){
        const [h,d]=key.split(",").map(Number),l=m-pop(h);
        if(l>0)add(h|(1<<j),d,v*(pow(l)-1n)*pow(m+1-l));
        if(d<0){const n=v*pow(m-l);add(h,-1,n);add(h,j,n);}
        else add(h,d,v*pow(m+1-l));
      }
      dp=next;
      assert.equal([...dp.values()].reduce((a,b)=>a+b,0n),pow((j+1)*(m+1)));
    }
    return [...dp].reduce((a,[key,v])=>{
      const [h,d]=key.split(",").map(Number);
      return a+(d>=0&&lookup.get(h)===d?v:0n);
    },0n);
  }
  const struct=[checkTable(tab26,2,6),checkTable(tab410,4,10)],cases=[];
  for(const [tab,m,w,want] of [[tab26,2,6,93248n],[tab410,3,10,367422078976n],[tab410,4,10,364305053745152n]]){
    const x=products(tab,m,w),y=forward(tab,m,w);
    assert.equal(x,y);assert.equal(x,want);
    cases.push({m,w,count:String(x),denominator:String(pow(w*(m+1)))});
  }
  let controls=0;
  for(const [tab,m,w] of [[tab26,2,6],[tab410,4,10]]){
    for(const mutant of [[...tab,tab[0]],[[tab[0][0]|1<<tab[0][1],tab[0][1]],...tab.slice(1)]]){
      assert.throws(()=>checkTable(mutant,m,w));controls++;
    }
  }
  assert.throws(()=>checkTable([[1,1],[2,2],[4,0]],1,3));controls++;
  const target=313456390457n,den=10n**12n;
  const frac=(n,d)=>({n,d});
  const sub=(a,b)=>frac(a.n*b.d-b.n*a.d,a.d*b.d);
  const mul=(a,b)=>frac(a.n*b.n,a.d*b.d);
  const gt=(a,b)=>a.n*b.d>b.n*a.d;
  let rankCount=0,rankSummaries=[];
  for(const b of [144,182,183,252,641]){
    let thisMin=null,ms=0;
    for(let s=1;2*s<=b-1;s++){
      let lower;
      if(s===1)lower=frac(pow(2*(b-1))-1n,3n*pow(2*(b-1)));
      else {
        const m=Math.min(s,4),w=s===2?6:10,c=cases.find(x=>x.m===m);
        const window=frac(BigInt(c.count),BigInt(c.denominator));
        const pre=frac((pow(m+1)-1n)*pow(s+1),pow(m+1)*(pow(s+1)-1n));
        lower=sub(mul(window,pre),frac(1n,pow(b-w-s)));
      }
      assert(gt(lower,frac(target,den)));rankCount++;
      if(!thisMin||gt(thisMin,lower)){thisMin=lower;ms=s;}
    }
    rankSummaries.push({arity:b,rankAtMinimum:ms,lowerFloor18:String(thisMin.n*10n**18n/thisMin.d)});
  }
  const universal=sub(frac(344648946109n,pow(40)),frac(1n,pow(63)));
  assert(gt(universal,frac(target,den)));
  assert(!gt(universal,frac(target+1n,den)));controls++;
  const two=sub(frac(93248n,pow(18)),frac(1n,pow(136)));
  const three=sub(frac(367422078976n,pow(40)),frac(1n,pow(131)));
  const one=frac(pow(286)-1n,3n*pow(286));
  for(const bound of [one,two,three])assert(gt(bound,frac(target,den)));
  return {sourceBlob:blob,struct,cases,controls,rankCount,rankSummaries,uniformLowerFloor18:String(universal.n*10n**18n/universal.d)};
}
console.log(JSON.stringify(audit(bytes.toString("utf8"),blob,assert),null,2));
