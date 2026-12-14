/* Actual full column-span reader/cycle stress test, b=10; not a universal proof. */
function stress(source, trials=64) {
 const insist=(x,m)=>{if(!x)throw Error(m)}, maskData=source.match(/def outgoing\s*:\s*Array ℕ\s*:=\s*#\[([\s\S]*?)\]/)[1].match(/\d+/g).map(Number);
 const b=10,n=31,R=24,all=(1<<b)-1,width=[1,2,2,1,1],off=[0,1,3,5,6],rad=[1,2,10,50,100],base=[0,1,4,7,8],vals=[1,3,5,9,15];
 const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k}, bit=x=>31-Math.clz32(x&-x), bits=x=>{let a=[];for(;x;x&=x-1)a.push(bit(x));return a}, digit=(p,i)=>Math.floor(p/rad[i])%(width[i]===1?2:5);
 let fw=Array.from({length:200},()=>[]),rv=Array.from({length:200},()=>[]);
 for(let p=0;p<200;p++)for(let i=0;i<5;i++){let x=digit(p,i),ys=x===0?(width[i]===1?[1]:[1,2,3]):(width[i]===2&&x<4?[4]:[]);for(let y of ys){let k=base[i]+(x===0?y-1:0);if((maskData[p]>>k)&1){let q=p+(y-x)*rad[i];fw[p].push({p:q,i});rv[q].push({p,i})}}}
 let planes=[];for(let z=0;z<256;z++)if(pop(z)===4&&bits(z).reduce((x,y)=>x^y,0)===0)planes.push(z);
 let code=Array.from({length:b+1},(_,k)=>k>=5&&k<=b-5?planes.map(z=>((1<<(k-4))-1)|(z<<(k-4))):[]);
 let rng=0x9e3779b9;const rand=()=>{rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng>>>0};
 let result={trials,acceptedMatrices:0,rejectedRank:0,oneZeroEdges:0,nonzeroWords:0,commonLowerPairs:0,commonUpperPairs:0,upperInside:0,upperOutside:0,lowerInside:0,lowerOutside:0,cycleCandidates:0,cycleTwoEdges:0,cycleViolations:0,constantReaderCounterexamples:0,allEdgesCycleControl:false};
 for(let trial=0;trial<trials;trial++){
  let col=Array.from({length:b},()=>rand()&0x7fffffff),span=[[0]],pm=[0],piv=[[]],ranks=[0];
  for(let s=1;s<=all;s++){let i=bit(s),a=span[s^(1<<i)],w=col[i];span[s]=a.concat(a.map(x=>x^w));let m=0;for(let v of span[s])if(v)m|=v&-v;pm[s]=m;piv[s]=bits(m);ranks[s]=piv[s].length}
  if(pop(pm[all]&((1<<R)-1))!==b){result.rejectedRank++;continue}
  result.acceptedMatrices++;
  let pc=new Map();
  function prof(s,start){let k=s*32+start;if(pc.has(k))return pc.get(k);let p=0;for(let i=0;i<5;i++){let sh=start+off[i],low=(1<<sh)-1,im=0;for(let v of span[s])if((v&low)===0)im|=1<<((v>>sh)&((1<<width[i])-1));let d=vals.indexOf(im);insist(d>=0,"local image");p+=rad[i]*d}pc.set(k,p);return p}
  function pre(s,h){return h===3?0:piv[s][h-4]+1}
  let hit=Array.from({length:all+1},()=>new Uint8Array(b));
  for(let s=0;s<=all;s++){let h=pop(s);if(h<3)continue;let start=pre(s,h),p=prof(s,start);for(let i=0;i<b;i++)if(!(s&(1<<i))){let u=s|(1<<i);if(piv[s].slice(0,h-3).some((x,j)=>x!==piv[u][j]))continue;let q=prof(u,start);if(fw[p].some(e=>e.p===q)){hit[s][i]=1;result.oneZeroEdges++}}}
  const findVector=(s,want)=>{let found=span[s].filter(x=>(x&pm[s])===want);insist(found.length===1,"pivot coordinate not unique");return found[0]};
  const member=(p,i,w)=>((vals[digit(p,i)]>>w)&1)!==0;
  function upper(u){let k=pop(u)+1,can=(code[k]??[]).filter(z=>(z&pm[u])===pm[u]);insist(can.length===1,"upper code decode");let e=bit(can[0]^pm[u]),start=pre(u,k-2),p=prof(u,start),choices=rv[p];insist(choices.length>0,"upper choices");let i=choices[0].i,sh=start+off[i],inD=e>=sh&&e<sh+width[i];if(inD){insist(width[i]===2&&digit(p,i)>0&&digit(p,i)<4,"upper line geometry");let low=p-digit(p,i)*rad[i],list=fw[low].map(a=>a.p).sort((x,y)=>x-y);let v=list.indexOf(p);insist(v>=0&&v<2,"upper index");return {v,inD}}
   let w=-1;for(let j=1;j<(1<<width[i]);j++)if(member(p,i,j)&&choices.every(a=>!member(a.p,i,j))){w=j;break}insist(w>=0,"upper outside vector");let x=findVector(u,(w<<sh)&pm[u]);return {v:(x>>e)&1,inD}
  }
  function lower(s){let k=pop(s)-1,can=(code[k]??[]).filter(z=>(z&pm[s])===z);insist(can.length===1,"lower code decode");let e=bit(can[0]^pm[s]),start=pre(s,k+1),p=prof(s,start),choices=fw[p];insist(choices.length>0,"lower choices");let i=choices[0].i,sh=start+off[i],inD=e>=sh&&e<sh+width[i];if(inD){insist(width[i]===2&&digit(p,i)>0&&digit(p,i)<4,"lower line geometry");let up=p+(4-digit(p,i))*rad[i],list=rv[up].map(a=>a.p).sort((x,y)=>x-y),v=list.indexOf(p);insist(v>=0&&v<2,"lower index");return {v,inD}}
   let l=0;for(let a=1;a<(1<<width[i]);a++){let nonzero=q=>Array.from({length:1<<width[i]},(_,w)=>w).some(w=>member(q,i,w)&&(pop(a&w)%2));if(!nonzero(p)&&choices.every(z=>nonzero(z.p))){l=a;break}}insist(l>0,"lower separating functional");let x=findVector(s,1<<e);return {v:pop(l&(x>>sh))%2,inD}
  }
  for(let x=0;x<=all;x++){let k=pop(x);if(!(code[k]??[]).includes(pm[x]))continue;result.nonzeroWords++;
   for(let i=0;i<b;i++)for(let j=i+1;j<b;j++){
    let a=1<<i,c=1<<j;
    if((x&a)&&(x&c)){let s=x^a^c;if(!hit[s][i]||!hit[s][j])continue;let g=upper(s|a),g2=upper(s|c);insist(g.inD===g2.inD&&g.v!==g2.v,"upper pair collision");result.commonLowerPairs++;result[g.inD?"upperInside":"upperOutside"]++;result.constantReaderCounterexamples++}
    if(!(x&a)&&!(x&c)){let s1=x|a,s2=x|c;if(!hit[s1][j]||!hit[s2][i])continue;let f=lower(s1),f2=lower(s2);insist(f.inD===f2.inD&&f.v!==f2.v,"lower pair collision");result.commonUpperPairs++;result[f.inD?"lowerInside":"lowerOutside"]++;result.constantReaderCounterexamples++}
   }
  }
  for(let k=0;k<=all;k++)if(pop(k)>=2){let a=bits(all^k);for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)for(let l=j+1;l<a.length;l++){let x=a[i],y=a[j],z=a[l];for(let dir=0;dir<2;dir++){let u=dir?z:y,v=dir?y:z;let c=hit[k|(1<<x)][u]+hit[k|(1<<u)][v]+hit[k|(1<<v)][x];result.cycleCandidates++;if(c>=2)result.cycleTwoEdges++;if(c===3)result.cycleViolations++;result.allEdgesCycleControl=true}}}
 }
 insist(result.cycleViolations===0&&result.commonLowerPairs>0&&result.commonUpperPairs>0&&result.upperInside>0&&result.upperOutside>0&&result.lowerInside>0&&result.lowerOutside>0&&result.allEdgesCycleControl,"coverage or cycle failure");
 return result
}
const fs=require('node:fs');console.log(JSON.stringify(stress(fs.readFileSync(process.argv[2],'utf8'),64),null,2));
