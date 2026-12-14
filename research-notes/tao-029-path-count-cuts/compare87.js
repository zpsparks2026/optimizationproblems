// Exact integer comparison. Place the two pinned predecessor coefficient files in this directory.
const inh=require('./inherited_coefficients.json'),weak=require('./weak_coefficients.json'),newdata=require('./certificates.json');
const D=500000000,U0=6032359920,ts=[8624,870,900,950,970,990,995,1000];
function row(c,cs,pen){let U=172*(100000000+42*c+cs.reduce((a,b)=>a+b,0)),terms=pen.map(([t,w])=>[ts.indexOf(t),5*w]).filter(x=>x[1]);if(!Number.isSafeInteger(U)||terms.some(([i,w])=>i<0||!Number.isSafeInteger(w)||w<0)||!Number.isSafeInteger(U+43*terms.reduce((s,[i,w])=>s+w,0)))throw Error("unsafe row");return {U,terms}}
const cum=[3500000,8200000,25000000,36500000,52000000,52000000,61600000];
const old=[row(-10458050,[47777360,138146190,112670130,61056830,14659450],cum.map((x,i)=>[ts[i+1],x-(i?cum[i-1]:0)])),...inh.single.map(r=>row(r[2],r.slice(4),[[r[0],r[3]]])),...inh.joint.map(r=>row(r[4],r.slice(7),[[r[0],r[5]],[r[1],r[6]]]))];
const weakrows=weak.rows.map(r=>row(r[0],r.slice(1,12),[[8624,r[12]],[870,r[13]],[990,r[14]]]));
const newrows=newdata.cuts.map(r=>row(r.c0,Object.values(r.ck),[[8624,r.weights[0]],[870,r.weights[1]],[990,r.weights[2]]]));
function cap(rows,c){let v=U0;for(let r of rows){let x=r.U;for(let [i,w]of r.terms)x-=w*c[i];v=Math.min(v,x)}return v}
const ks=Array.from({length:22},()=>new Set());
for(let n5=0;n5<=8;n5++)for(let n4=0;5*n5+4*n4<=43;n4++)for(let n3=0;5*n5+4*n4+3*n3<=43;n3++)for(let n2=0;5*n5+4*n4+3*n3+2*n2<=43;n2++){let K=n2+2*n3+3*n4+4*n5;for(let B=0;B<=n2;B++)ks[B].add(K)}
let proj=0,strict=0,max=0,ex=null,br=Array.from({length:6},()=>[0,0]),fullbr=Array.from({length:6},()=>[0,0]),fullstrict=0,fulltotal=0;const tab=new Map();
for(let B=0;B<22;B++)for(let K of ks[B])for(let C=0;C<=Math.min(B,19);C++){let c=[K,B,C,C,C,C,0,0],prev=cap([...old,...weakrows],c),next=cap(newrows,c),v=Math.min(prev,next);tab.set(`${K},${B},${C}`,[cap(weakrows,c),next]);proj++;if(v<prev){strict++;if(prev-v>max){max=prev-v;ex={K,B,C,prev,v}}}for(let i=0;i<3;i++){let l=[0,4*D,9*D][i],a=br[2*i+(C>=6?1:0)];a[0]+=prev>=l?1:0;a[1]+=v>=l?1:0}}
for(let B=0;B<22;B++){function rec(i,left,m){if(i===6){let M=[...m,left],C=M[4]+M[5]+M[6];if(C>19)return;let c=[0,B];for(let j=0;j<6;j++)c.push(c.at(-1)-M[j]);let f=cap(old,c);for(let K of ks[B]){let [w,n]=tab.get(`${K},${B},${C}`),prev=Math.min(f,w),v=Math.min(prev,n);fulltotal++;if(v<prev)fullstrict++;for(let i=0;i<3;i++){let l=[0,4*D,9*D][i],a=fullbr[2*i+(C>=6?1:0)];a[0]+=prev>=l?1:0;a[1]+=v>=l?1:0}}return}for(let j=0;j<=left;j++)rec(i+1,left-j,[...m,j])}rec(0,B,[])}
const result={rows:[old.length,weakrows.length,newrows.length],proj,strict,max,ex,br,fulltotal,fullstrict,fullbr,denominator:D};
console.log(JSON.stringify(result,null,2));
