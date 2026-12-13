#!/usr/bin/env node
// Reconstruct the finite predicates in MacroBinding.lean. Node stdlib only.
const fs=require('node:fs');
const src=fs.readFileSync(process.argv[2]||'MacroBinding.lean','utf8');
const rows=src.match(/def rows : Array Nat := #\[([^\]]+)\]/)[1].split(",").map(Number);
const expected=[209,57,85,177,29,109,205,229,233,173,99,139,39,120,75,135,180,216,116,236,226,18,156,198,170,46,78];
if(JSON.stringify(rows)!==JSON.stringify(expected))throw Error("row transcription mismatch");
const rank=a=>a===2?0:a===1?2:1,diag=a=>a===0||a===3,bit=(r,k)=>Math.floor(r/2**k)%2;
const score=(l,hi,r)=>{const i=bit(r,0),j=1-bit(r,1),h=1-bit(r,4),P=3*(i+j)-2,Q=Math.abs(i-j)-2*h*(i+j-1),D=i-j;return hi?(l?4*P:3*Q-4*D):(l?3*Q:4*P-2*D)};
function check(rs,mut){let total=0,compat=0,locked=0,violations=[];let hist={};for(const l of [false,true])for(let i=0;i<27;i++)for(let j=0;j<27;j++)for(let k=0;k<27;k++){total++;let a=[rs[i],rs[j],rs[k]];if([2,3,4,5,6,7].some(b=>a.reduce((z,r)=>z+bit(r,b),0)===2))continue;compat++;let s=a.reduce((z,r)=>z+bit(r,l?1:0),0),t=a.reduce((z,r)=>z+1-bit(r,l?0:1),0),same=i===j&&j===k,blocked=a.includes(mut==="blocker"?209:236),lo=a.reduce((z,r)=>z+score(l,false,r)+(mut==="score"?1:0),0),hi=a.reduce((z,r)=>z+score(l,true,r)+(mut==="score"?1:0),0);let ok=s<=3&&t<=3&&rank(s)<=rank(t);if(rank(s)===rank(t)){locked++;if(diag(s))ok&&=diag(t)&&same;else{ok&&=s===t&&!blocked&&(s!==1||lo<=0)&&(s!==2||hi<=0);const q=String(+l)+":"+s;hist[q]=Math.max(hist[q]??-Infinity,s===1?lo:hi)}}if(!ok&&violations.length<5)violations.push({l,i,j,k,s,t,lo,hi});}return {total,compat,locked,max_selected_score:hist,violations}}
const base=check(rows,"none");const controls={blocker:check(rows,"blocker"),score:check(rows,"score"),row:check([0,...rows.slice(1)],"none")};
if(base.violations.length||base.total!==39366||base.compat!==1614||base.locked!==684||Object.values(controls).some(v=>!v.violations.length))throw Error("failed binding check");
console.log(JSON.stringify({row_count:rows.length,unique_rows:new Set(rows).size,base,controls},null,2));
