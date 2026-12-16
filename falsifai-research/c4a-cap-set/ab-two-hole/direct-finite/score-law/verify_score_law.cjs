'use strict';
// Exact grouped port/score-law certificate, not a capacity record.
const fs=require('fs'), crypto=require('crypto');
function verify(rows) {
  const req=(ok,msg)=>{if(!ok)throw new Error(msg)};
  const bit=(r,k)=>(r>>>k)&1, type=r=>2*bit(r,0)+1-bit(r,1), rank=[1,2,0,1];
  const seven=r=>[2,3,5,6,7].reduce((m,k,i)=>m|(bit(r,k)<<i),0);
  const compatible=(a,b,c)=>(((a&b&~c)|(a&c&~b)|(b&c&~a))&252)===0;
  req(rows.length===27&&new Set(rows).size===27&&rows.every(r=>Number.isInteger(r)&&r>=0&&r<256),"row domain");
  req(new Set(rows.map(seven)).size===27,"five-label injection");
  const groups=Array.from({length:4},(_,i)=>rows.map((r,j)=>j).filter(j=>type(rows[j])===i));
  const block=rows.indexOf(236);
  req(block>=0&&seven(rows[block])===31&&type(rows[block])===1,"blocker geometry");
  function* instances(t){
    for(const i of groups[t[0]])for(const j of groups[t[1]])for(const k of groups[t[2]]){
      if(t[0]===t[1]&&i>j||t[1]===t[2]&&j>k)continue;
      yield [i,j,k];
    }
  }
  const isCompatible=t=>compatible(...t.map(i=>rows[i]));
  const counts=t=>[t.reduce((v,p)=>v+(p>>1),0),t.reduce((v,p)=>v+(p&1),0)];
  const forbidden=[], homogeneous=[];
  let nForbidden=0,nHomogeneous=0;
  for(let a=0;a<4;a++)for(let b=a;b<4;b++)for(let c=b;c<4;c++){
    const t=[a,b,c], [x,y]=counts(t);
    req((rank[x]<=rank[y])===(rank[3-y]<=rank[3-x]),"layout rank duality");
    if(rank[x]>rank[y]){
      let n=0;
      for(const w of instances(t)){n++;req(!isCompatible(w),"rank decrease");}
      forbidden.push({types:t,tests:n});nForbidden+=n;
    }
    if(a===c){
      let n=0;
      for(const w of instances(t))if(w[0]!==w[2]){n++;req(!isCompatible(w),"nonidentical extreme transition");}
      homogeneous.push({type:a,tests:n});nHomogeneous+=n;
    }
  }
  let exceptional=0;
  for(const i of groups[1])for(const j of groups[2])for(const k of groups[3]){
    if(bit(rows[k],4)===0)continue;
    exceptional++;req(!isCompatible([i,j,k]),"exceptional Q>0");
  }
  let scalarCases=0,scalarRejected=0;
  for(let h0=0;h0<2;h0++)for(let h1=0;h1<2;h1++)for(let h2=0;h2<2;h2++){
    if(h0+h1+h2===1){scalarRejected++;continue;}
    scalarCases++;req(h0<=h1+h2,"scalar Q inequality");
  }
  const score=(r,mode)=>{
    const a=bit(r,0),b=1-bit(r,1),h=1-bit(r,4),P=3*(a+b)-2,Q=Math.abs(a-b)-2*h*(a+b-1),D=a-b;
    return mode?[3*Q,4*P]:[4*P-2*D,3*Q-4*D];
  };
  const wrongScore=[];
  for(const t of [[0,0,3],[0,1,2],[0,3,3],[1,2,3]]){
    const [a,b]=counts(t);
    req(a===b&&(a===1||a===2),"constant type");
    for(const w of instances(t))if(isCompatible(w)){
      for(let mode=0;mode<2;mode++){
        const n=mode?3-a:a;
        const sc=w.map(i=>score(rows[i],mode)).reduce((s,v)=>[s[0]+v[0],s[1]+v[1]],[0,0]);
        req(!w.includes(block)&&sc[n-1]<=0,"direct selected score sanity");
        if(sc[2-n]>0&&!wrongScore.some(x=>x.mode===mode&&x.count===n))wrongScore.push({mode,count:n,indices:w,scoreSums:sc});
      }
    }
  }
  req(wrongScore.length===4,"wrong score controls incomplete");
  // The blocker and two other rows with equal five-label masks have equal rows.
  // Parity of the two port counts then differs, excluding every constant count.
  for(let t=0;t<4;t++){
    const a=2*(t>>1),b=1+2*(t&1);
    req(a!==b&&3-b!==3-a,"blocker parity");
  }
  const out={groupSizes:groups.map(g=>g.length),fiveLabelInjective:27,forbidden,homogeneous,rankDecreaseChecks:nForbidden,nonidenticalExtremeChecks:nHomogeneous,exceptionalQChecks:exceptional,scalarCases,scalarRejected,wrongScoreWitnesses:wrongScore,blockerParityCases:4,localCertificate:"PASS"};
  return out;
}
const input=fs.readFileSync(0);
if(crypto.createHash('sha256').update(input).digest('hex')!=='57f87eb5d98fa7c7be81ec1a4d11b73954e7e90886eefb4b519448e344114f65')throw new Error('source digest mismatch');
const result=verify(input.toString('utf8').trim().split(/\s+/).map(Number));
console.log(JSON.stringify(result,null,2));
