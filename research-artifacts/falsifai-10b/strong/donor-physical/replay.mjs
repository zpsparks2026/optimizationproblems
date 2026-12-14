// Zach Sparks, falsIF.ai. GPT-assisted source-linked donor proof replay. No source data bundled.
import fs from 'node:fs';
import crypto from 'node:crypto';
const run=function(source,extractor,checker,gateText){
 const req=(v,m)=>{if(!v)throw Error(m)};
 const patch=(s,a,b)=>{req(s.split(a).length===2,"patch anchor "+a);return s.replace(a,b)};
 let ex=patch(extractor,"return extra.map","return {groups,profiles:extra.map");
 ex=patch(ex,"g.transfer?row.slice(0,2):row)}));","g.transfer?row.slice(0,2):row)}))};");
 ex=patch(ex,"export {extractR3};","return extractR3;");
 const data=new Function(ex)()(source);
 // Separate precision and numerical method: signed endpoint product instead of four products,
 // 70-digit outward rounding. Any positive weights selected by the dyadic recipe are valid.
 let c=patch(checker,"const Q=10n**65n","const Q=10n**70n");
 c=patch(c,`const vv=[v[0]*a[0],v[0]*a[1],v[1]*a[0],v[1]*a[1]];
      let l=vv[0],h=vv[0];for(let z of vv){if(z<l)l=z;if(z>h)h=z}`,`let l,h;
      if(v[0]>=0n){l=(a[0]>=0n?v[0]:v[1])*a[0];h=(a[1]>=0n?v[1]:v[0])*a[1]}
      else if(v[1]<=0n){l=(a[1]>=0n?v[0]:v[1])*a[1];h=(a[0]>=0n?v[1]:v[0])*a[0]}
      else {l=v[0]*a[1]<v[1]*a[0]?v[0]*a[1]:v[1]*a[0];h=v[0]*a[0]>v[1]*a[1]?v[0]*a[0]:v[1]*a[1];if(a[0]>=0n){l=v[0]*a[1];h=v[1]*a[1]}else if(a[1]<=0n){l=v[1]*a[0];h=v[0]*a[0]}}`);
 // Signed formula includes every sign class. Exhaustive small integer product test.
 function bounds(v,a){let l,h;if(v[0]>=0n){l=(a[0]>=0n?v[0]:v[1])*a[0];h=(a[1]>=0n?v[1]:v[0])*a[1]}else if(v[1]<=0n){l=(a[1]>=0n?v[0]:v[1])*a[1];h=(a[0]>=0n?v[1]:v[0])*a[0]}else {l=v[0]*a[1]<v[1]*a[0]?v[0]*a[1]:v[1]*a[0];h=v[0]*a[0]>v[1]*a[1]?v[0]*a[0]:v[1]*a[1];if(a[0]>=0n){l=v[0]*a[1];h=v[1]*a[1]}else if(a[1]<=0n){l=v[1]*a[0];h=v[0]*a[0]}}return [l,h]}
 let tests=0;for(let i=-4;i<=4;i++)for(let j=i;j<=4;j++)for(let k=-4;k<=4;k++)for(let l=k;l<=4;l++){let v=[BigInt(i),BigInt(j)],a=[BigInt(k),BigInt(l)],prod=v.flatMap(x=>a.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);let bb=bounds(v,a);req(bb[0]===prod[0]&&bb[1]===prod[3],"signed product control");tests++}
 // Direct interval Schur also uses the strict cap, without the source allowance.
 c=patch(c,'cap=add(parse(point[1]),parse("0.0000001"))','cap=parse(point[1])');
 const replay=new Function(c+";return replayR3;")();
 const old='(!old&&p.nodes[x.index][2]!==c.lambda)||(old&&c.lambda!=="1")';
 const gate=new Function(patch(patch(gateText,old,'p.nodes[x.index][2]!==c.lambda'),"export {independentGate};","return independentGate;"))();
 const div=100000n;const floor=x=>x>=0n?x/div:(x-div+1n)/div;const ceil=x=>-floor(-x);
 const down=a=>[floor(BigInt(a[0])).toString(),ceil(BigInt(a[1])).toString()];
 let results=[];
 for(const [id,k,g,j,cap,lambda] of [[13,87,8,88,"1.639378091937","0.948549041086"],[26,91,9,91,"1.730163606661","0.913245417659"]]){
  const p=data.profiles[id],donor=data.groups[g];req(p.parent_source===7&&p.nodes[k],"profile binding");
  const nodes=[];nodes[j]=[p.nodes[k][0],cap,lambda];
  const profile={...p,id,penalty:p.transfer?"0.74":"0.7414",nodes};
  const out=replay(donor,[profile],[j]);req(out.scale==="1"+"0".repeat(70),"precision");
  const x=out.results[0];req(x.weight_count===204800,"cell count");
  const raw={...x,index:k,mass:down(x.mass),symmetric:x.symmetric.map(row=>row.map(down)),antisymmetric:x.antisymmetric.map(row=>row.map(down))};
  const pp={...p,nodes:p.nodes.slice()};pp.nodes[k]=[p.nodes[k][0],cap,lambda];
  const cc={profile:(p.transfer?"base":"extra")+id,node:p.nodes[k][0],cap,lambda};
  const z=gate(raw,cc,pp);
  req(x.checks[0].pass&&x.checks[0].red&&z.positiveLeadingMinors===13&&z.negativeControlLastMinor===-1,"strict gate");
  results.push({key:`7/${k}/${id}`,donor:`${g}/${j}`,cells:x.weight_count,grid:x.grid,strictMargin70:x.checks[0].margin,positiveDirectPivots:x.checks[0].pivots.length,dominancePivots:x.checks[0].dominance.length,positiveBorderedMinors:z.positiveLeadingMinors,loweredCapRejected:z.negativeControlLastMinor===-1,gate:z});
 }
 return {stage:"C",scope:"Independent two altered target gates, 70-digit interval physical replay; not original reserved production work",productSignTests:tests,results};
};
const args=process.argv.slice(2);
if(args.length!==2)throw Error('usage: node replay.mjs /lawful/verify_r3.py /public/extract-r3-nodes.mjs');
const inputs=[fs.readFileSync(args[0]),fs.readFileSync(args[1]),fs.readFileSync(new URL('./moment-checker.mjs',import.meta.url)),fs.readFileSync(new URL('./bordered-gate.mjs',import.meta.url))];
const pins=["7100a8b771d7cbd45559d8cb4a3bb4b2cbd697cc","65c665f8b5097d13a329823794f79b380814d88c","df806c5353ced8cb0163250c1c078dabef033ebd","ee22ed324ab50635cbe228db79e115bde32bf5ac"];
inputs.forEach((x,i)=>{if(crypto.createHash('sha1').update('blob '+x.length+'\0').update(x).digest('hex')!==pins[i])throw Error('pin mismatch '+i)});
const out=run(...inputs.map(x=>x.toString('utf8')));
console.log(JSON.stringify(out,null,2));
