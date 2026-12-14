'use strict';
// Exact linkage of HJM lower_rows.json rational transcription to frozen_rows.json.
// Parse JSON decimal tokens as strings before arithmetic; no binary64 numerical conversion.
function losslessJSON(text){return JSON.parse(text.replace(/"(?:\\.|[^"\\])*"|-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?/g,m=>m[0]==='"'?m:JSON.stringify(m)))}
function fraction(s){if(typeof s!=='string')throw Error('non-string scalar');if(/^-?\d+\/[1-9]\d*$/.test(s))return s.split('/').map(BigInt);let m=s.match(/^(-?)(\d+)(?:\.(\d+))?(?:[eE]([+-]?\d+))?$/);if(!m)throw Error('bad rational '+s);let a=BigInt(m[2]+(m[3]||''))*(m[1]?-1n:1n),k=(m[3]||'').length-Number(m[4]||0);if(!Number.isSafeInteger(k)||Math.abs(k)>10000)throw Error('exponent');return k<0?[a*10n**BigInt(-k),1n]:[a,10n**BigInt(k)]}
function equal(a,b){let [x,y]=fraction(a),[u,v]=fraction(b);return x*v===u*y}
function verifySourceLink(H,F){
 const fail=(v,m)=>{if(!v)throw Error(m)};
 fail(H.degree===21&&String(F.D)==='21'&&H.rows.length===35&&F.rows.length===35,'scope');
 let counts={},unusedCdiff=0;
 function check(key,a,b,row){fail(equal(a,b),'source mismatch row '+row+' field '+key);counts[key]=(counts[key]||0)+1}
 for(let i=0;i<35;i++){const h=H.rows[i],v=F.rows[i];fail(h.index===i,'row index');
   fail(v.matrices.length===4,'matrix count');
   for(const [j,k] of ['H0','H1','K0','K1'].entries()){
     fail(h[k].length===11&&v.matrices[j].length===11&&h[k].every(a=>a.length===11)&&v.matrices[j].every(a=>a.length===11),'matrix shape');
     for(let a=0;a<11;a++)for(let z=0;z<11;z++)check(k,h[k][a][z],v.matrices[j][a][z],i)
   }
   for(const [k,l] of [['ell_h','lh'],['ell_k','lk']]){fail(h[k].length===11&&v[l].length===11,'linear shape');for(let j=0;j<11;j++)check(k,h[k][j],v[l][j],i)}
   check('t',h.t,v.t,i);check('c_h_unused',h.c_h,v.ch,i);check('c_k_unused',h.c_k,v.ck,i);
   fail(h.interval.length===2&&v.interval.length===2,'interval shape');for(let j=0;j<2;j++)check('original_interval',h.interval[j],v.interval[j],i);
   fail(h.angular.length===v.caps.length&&h.angular.length===2,'angular shape');
   for(const cap of h.angular){const x=v.caps.find(z=>String(z.N)===String(cap.N));fail(x&&x.weights.length===cap.weights.length,'angular identity');for(let j=0;j<cap.weights.length;j++)check('angular',cap.weights[j],x.weights[j],i)}
   if(!equal(h.C,v.C))unusedCdiff++;
 }
 const required=counts.H0+counts.H1+counts.K0+counts.K1+counts.ell_h+counts.ell_k+counts.t+counts.angular;
 return {rows:35,requiredScalarSourceMatches:required,allComparedMatches:Object.values(counts).reduce((a,b)=>a+b,0),counts,unusedCdiff,scope:'H.C is not the scalar proof constant; use Uyar exact base/E/T receipts and their independent analytic/graph bindings'}
}
module.exports={losslessJSON,verifySourceLink};
if(require.main===module){const fs=require('node:fs');const [h,f]=process.argv.slice(2);if(!h||!f)throw Error('usage: node source_link.js lower_rows.json frozen_rows.json');console.log(JSON.stringify(verifySourceLink(JSON.parse(fs.readFileSync(h,'utf8')),losslessJSON(fs.readFileSync(f,'utf8'))),null,2))}
