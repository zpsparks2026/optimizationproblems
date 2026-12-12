#!/usr/bin/env node
// Source-linked canonical assembly. No expensive producer replay here.
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join} from 'node:path';
function assemble(rawShards,rawAllowance) {
 const require=(v,m)=>{if(!v)throw Error(m)};
 const header="r\tp\tq\tcap_1e8\tlo_2e80\thi_2e80\tpass\tadverse";
 const validKeys=[]; for(let r=81;r<=89;r+=2)for(let p=0;p<=4;p++)for(let q=0;q<=4-p;q++)if(p+q)validKeys.push([r,p,q].join(","));
 const expected=new Set(validKeys), rows=new Map(), S=2n**80n, B=2n**384n, D=10n**8n;
 require(rawShards.length>0,"no shards");
 for(const raw of rawShards){
   require(typeof raw==="string"&&raw.endsWith("\n"),"incomplete shard line");
   let lines=raw.slice(0,-1).split("\n");
   if(lines[0]===header)lines.shift();
   require(lines.length>0,"empty shard");
   for(const line of lines){
     require(/^\d+(?:\t-?\d+){7}$/.test(line),"malformed row");
     const f=line.split("\t").map(BigInt),[r,p,q,c,l,h,pass,adv]=f,k=[r,p,q].join(",");
     require(f.map(String).join("\t")===line,"noncanonical integer");
     require(expected.has(k)&&!rows.has(k),"unknown or duplicate key "+k);
     require(c>0n&&l>0n&&l<=h&&h*D<c*S&&l*10n**12n>c*9998n*S&&pass===1n&&adv===1n,"energy guard "+k);
     rows.set(k,{line,c,h});
   }
 }
 require(rows.size===70,"missing energy rows");
 const a=JSON.parse(rawAllowance), pin="dc53a0161ad979b9dcfced6b8a0fa331494bfb6f";
 require(a.bits===384&&BigInt(a.scale)===B&&a.passed===70&&Array.isArray(a.rows)&&a.rows.length===70,"allowance metadata");
 require(!Object.hasOwn(a,"source_blob")||a.source_blob===pin,"allowance source metadata");
 let seen=new Set();
 for(const x of a.rows){
   const k=[x.r,x.p,x.q].join(","), v=BigInt(x.upper), parts=[x.spatial,x.frequency,x.translate].map(BigInt);
   require(expected.has(k)&&!seen.has(k)&&x.pass===true&&v>=0n&&parts.every(z=>z>=0n),"allowance row "+k);
   seen.add(k);let t=parts.reduce((s,z)=>s+z,0n),u=v>t?v:t;
   require(u*10n**16n<B,"allowance pad "+k);
   const {c,h}=rows.get(k);require(c*S*B-h*D*B-u*D*S>0n,"combined guard "+k);
 }
 a.source_blob=pin;
 return {energy:header+"\n"+validKeys.map(k=>rows.get(k).line).join("\n")+"\n",allowance:JSON.stringify(a,null,2),rows:rows.size};
}
const [dest,a,...shards]=process.argv.slice(2);
if(!dest||!a||!shards.length)throw Error('usage: node assemble.mjs OUTPUT RAW_ALLOWANCE RAW_SHARD [RAW_SHARD ...]');
const out=assemble(shards.map(p=>readFileSync(p,'utf8')),readFileSync(a,'utf8'));
function blob(s){return createHash('sha1').update('blob '+Buffer.byteLength(s)+'\0').update(s).digest('hex')}
const hashes={energy:blob(out.energy),allowance:blob(out.allowance)};
if(hashes.energy!=='81846e984b1c2f2a72be554a9899988bc96b775d'||hashes.allowance!=='8ed6c8ee21080cc6670bd18af07d62c13dc45c91')throw Error('fresh outputs differ from pinned archive; investigate, do not bypass');
mkdirSync(dest,{recursive:false});
writeFileSync(join(dest,'energy.tsv'),out.energy,{flag:'wx'});
writeFileSync(join(dest,'analytic-results.json'),out.allowance,{flag:'wx'});
console.log(JSON.stringify({rows:out.rows,hashes,scope:'Fresh inputs if actually produced; assembly alone does not establish provenance or proof validity.'},null,2));
