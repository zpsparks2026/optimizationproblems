"use strict";
function verifyTernary(){
  const req=(v,msg)=>{if(!v)throw new Error(msg)};
  const r=[],diags=[];for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)if((a+b+c)%3===0){if(a===b&&b===c)diags.push([a,b,c]);else{req(new Set([a,b,c]).size===3,"coordinate dichotomy");r.push([a,b,c])}}
  req(r.length===6&&diags.length===3,"coordinate inventory");
  const allLists=(alphabet,k)=>k===0?[[]]:allLists(alphabet,k-1).flatMap(x=>alphabet.map(y=>[...x,y]));
  const z=cols=>[0,1,2].map(i=>cols.filter(c=>c[i]===0).length);
  const pi=cols=>[0,1,2].map(i=>cols.reduce((s,c)=>s+c[i],0)%3);
  const eq=cols=>new Set(pi(cols)).size===1;
  const classCounts={diagonal:0,mixedLower:0,mixedUpper:0,cycle:0};
  const levels=[];let flipChecks=0,diagonalChecks=0;
  for(let k=0;k<=3;k++){
    let budget=0,accepted=0;
    for(const cols of allLists(r,k)){
      const zz=z(cols);if(zz.some(x=>x>1))continue;budget++;if(!eq(cols))continue;accepted++;
      if(k===0)classCounts.diagonal++;
      else if(k===2){const j=zz.indexOf(0);req(j>=0&&cols[0][j]===cols[1][j],"mixed sign");classCounts[cols[0][j]===1?"mixedLower":"mixedUpper"]++;}
      else if(k===3){req(zz.every(x=>x===1),"cycle zero count");const plus=[0,1,2].map(i=>cols.findIndex(c=>c[i]===1)),zero=[0,1,2].map(i=>cols.findIndex(c=>c[i]===0));req(plus.every(x=>x>=0)&&new Set(plus).size===3&&plus.every((x,i)=>x!==zero[i]),"cycle orbit");const succ=zero.map(x=>plus.indexOf(x));req(succ.every((j,i)=>j!==i&&succ[succ[j]]===i),"directed three cycle");classCounts.cycle++;}
      else throw Error("one rainbow");
      req(eq(cols.map(c=>c.map(v=>(3-v)%3))),"global sign");flipChecks++;
      for(const d of [[1,1,1],[2,2,2]]){req(eq([...cols,d]),"common nonzero diagonal");diagonalChecks++;}
      req(z([...cols,[0,0,0]]).every(x=>x<=1)===(k===0),"common zero");
    }
    levels.push([k,6**k,budget,accepted]);
  }
  let checked=0,valid=0;
  for(let b=0;b<=4;b++){
    const w=allLists([0,1,2],b).filter(x=>x.filter(v=>v===0).length<=1);
    for(const u of w)for(const v of w){checked++;const t=u.map((x,i)=>(6-x-v[i])%3);if(t.filter(x=>x===0).length>1)continue;
      const sum=x=>x.reduce((a,b)=>a+b,0)%3;if(sum(u)!==sum(v)||sum(v)!==sum(t))continue;valid++;
      const cols=u.map((x,i)=>[x,v[i],t[i]]),rain=cols.filter(c=>new Set(c).size===3);req([0,2,3].includes(rain.length)&&eq(rain),"independent pair completion");
    }
  }
  let orientations=0;for(const b of [131,141,181,249,637])for(let k=5;k<=b-5;k++)for(const h of [k-2,k+1]){req(h>=3&&h<=b-1,"orientation");orientations++}
  req(!eq([[0,1,2]])&&z([[0,1,2],[0,1,2],[0,1,2]]).some(x=>x>1),"hypothesis controls");
  req(eq([[0,1,2],[1,0,2]])&&!eq([[0,2,1],[1,0,2]]),"signed filter control");
  return {levels,classCounts,checked,valid,orientations,flipChecks,diagonalChecks};
}
console.log(JSON.stringify(verifyTernary()));
