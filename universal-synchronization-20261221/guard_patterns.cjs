"use strict";
const guardAudit=function guardAudit(){
 // Normalize the at most three distinct f positions; common g positions elsewhere cancel.
 const letters=["e","f","g"];const allowed=new Set(["eef","efg","ffg","fff"]);
 let counts={};let total=0,adjacent=0,bad=[],examples={},allPatterns=[];
 for(let n=1;n<=3;n++)for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++){
  let f=[a,b,c];if(new Set(f).size!==n)continue;
  let options=[];
  for(let i=0;i<n;i++){let cur=[];
   for(let x of letters)for(let y of letters)for(let z of letters){
    let v=[x,y,z];if(v.some((r,k)=>(r==="f")!==(f[k]===i)))continue;
    if(allowed.has(v.slice().sort().join("")))cur.push(v)
   }options.push(cur)
  }
  function rec(i,cols){
   if(i<n){for(const v of options[i])rec(i+1,[...cols,v]);return;}
   total++;
   let G=[0,1,2].map(k=>cols.flatMap((v,i)=>v[k]==="g"?[i]:[]));
   let h=G.map(s=>s.length),mn=Math.min(...h),mx=Math.max(...h);
   if(mx-mn>1){counts.residue=(counts.residue||0)+1;return}
   adjacent++;
   let kind;
   if(mx===0)kind="equal_empty";
   else if(mx===mn){
    if(mx!==1||n!==3||new Set(G.map(s=>s[0])).size!==3||G.some((s,k)=>s[0]===f[k])){bad.push({f,G,h,why:"not a derangement"});return}
    kind="equal_three_cycle";
   }else {
    if(mn!==0||mx!==1){bad.push({f,G,h,why:"not zero-one"});return}
    let lows=[0,1,2].filter(k=>h[k]===0),highs=[0,1,2].filter(k=>h[k]===1);
    if(highs.some(k=>lows.some(l=>G[k][0]===f[l])))kind="low_upper_equals_high_lower";
    else if(highs.length===2&&G[highs[0]][0]===f[highs[1]]&&G[highs[1]][0]===f[highs[0]])kind="high_cross";
    else{bad.push({f,G,h,why:"missing adjacent case"});return}
   }
   counts[kind]=(counts[kind]||0)+1;if(!examples[kind])examples[kind]={f,G,h};allPatterns.push({f,G,kind});
  }
  rec(0,[]);
 }
 if(bad.length)throw Error(JSON.stringify(bad));
 return {scope:"Exhaustive normalized f-position class configurations at any positive group width; class-level reduction only, geometric pivot contradictions imported from Lu Lemma 7.1.",total,adjacent,counts,examples,bad};
};
console.log(JSON.stringify(guardAudit(),null,2));
