function replay(){
 const abs=x=>x<0n?-x:x;
 function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a}
 class Q{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}
 add(q){return new Q(this.n*q.d+q.n*this.d,this.d*q.d)} sub(q){return this.add(new Q(-q.n,q.d))} mul(q){return new Q(this.n*q.n,this.d*q.d)} div(q){return new Q(this.n*q.d,this.d*q.n)} sq(){return this.mul(this)} cmp(q){let t=this.n*q.d-q.n*this.d;return t<0n?-1:t>0n?1:0} abs(){return new Q(abs(this.n),this.d)} floor(){return this.n>=0n?this.n/this.d:-((-this.n+this.d-1n)/this.d)} toString(){return this.d===1n?String(this.n):this.n+"/"+this.d}}
 const q=(n,d)=>new Q(n,d),z=q(0),one=q(1),sum=a=>a.reduce((s,v)=>s.add(v),z),max=a=>a.reduce((s,v)=>s.cmp(v)>=0?s:v),min=a=>a.reduce((s,v)=>s.cmp(v)<=0?s:v);
 function need(b){if(!b)throw Error("replay failed")}
 function rows(n,fn){return Array.from({length:n},(_,i)=>fn(i))}
 function det(A){A=A.map(r=>r.slice());let d=one;for(let k=0;k<A.length;k++){let i=k;while(i<A.length&&A[i][k].cmp(z)===0)i++;if(i===A.length)return z;if(i!==k){[A[k],A[i]]=[A[i],A[k]];d=d.mul(q(-1))}const p=A[k][k];d=d.mul(p);for(let j=k+1;j<A.length;j++){const t=A[j][k].div(p);for(let l=k+1;l<A.length;l++)A[j][l]=A[j][l].sub(t.mul(A[k][l]));A[j][k]=z}}return d}
 const f=t=>t.sq().sq().sub(t.sq().div(q(4)));
 function evaluate(G,w,l){let n=w.length,E=sum(rows(n,i=>sum(rows(n,j=>w[i].mul(w[j]).mul(f(G[i][j])))))).sub(sum(w).mul(q(3,4))),d=rows(n,i=>q(21,5).sub(sum(rows(n,j=>w[j].mul(G[i][j].sq()))))),C=sum(rows(n,i=>sum(rows(n,j=>q(l[i]*l[j]).mul(G[i][j].sq().sub(q(1,5))))))),W=max(rows(n,i=>l[i]?q(Math.abs(l[i])).div(w[i]):z)),k=l.reduce((g,v)=>gcd(g,BigInt(v)),0n),a=sum(rows(n,i=>q(l[i]).mul(d[i]))).mul(q(4,k)),u=a.sub(q(a.floor())),D=min([u,one.sub(u)]).mul(q(k,4));return {E,d,C,W,D,margin:D.sq().sub(bound(E,C,W))}}
 function bound(E,C,W){need(E.cmp(z)>=0&&C.cmp(z)>=0&&W.cmp(z)>0);return C.cmp(q(80,3).mul(W.sq()).mul(E))<=0?q(4).mul(W).mul(E).add(q(3,20).mul(C).div(W)).sq():q(12,5).mul(E).mul(C)}
 const G=[[1000000,479920,-717209,-898000,140387],[479920,1000000,253815,-810863,-797862],[-717209,253815,1000000,338901,-775386],[-898000,-810863,338901,1000000,305223],[140387,-797862,-775386,305223,1000000]].map(r=>r.map(v=>q(v,1000000)));
 const w=rows(5,()=>q(3,5)),l=[1,0,-1,0,1],v=evaluate(G,w,l);
 need(v.E.toString()==="39205523323485369342459/6250000000000000000000000");need(v.margin.toString()==="6081713610721671595224465401308579/976562500000000000000000000000000000");
 let minors=[];for(let mask=1;mask<32;mask++){let I=rows(5,i=>i).filter(i=>mask&(1<<i));minors.push(det(I.map(i=>I.map(j=>G[i][j].sub(i===j?q(1,1000000):z)))))}need(min(minors).cmp(z)>0);
 let single=rows(5,i=>evaluate(G,w,rows(5,j=>+(i===j))).margin);need(max(single).cmp(z)<0);
 let eps=q(1,10000),Ehi=v.E.add(q(126,5).mul(eps)),Chi=v.C.add(q(12).mul(eps)),Dlo=v.D.sub(q(72,5).mul(eps)),bm=Dlo.sq().sub(bound(Ehi,Chi,v.W));need(Dlo.cmp(z)>0&&bm.toString()==="210412218037697253976252733941416385331092591/97656250000000000000000000000000000000000000000");
 let cuts=[];for(let n=0;n<243;n++){let a=n,s=rows(5,()=>{let v=a%3-1;a=Math.floor(a/3);return v});if(s.find(t=>t)!==1)continue;if(evaluate(G,w,s).margin.cmp(z)>0)cuts.push(s)}need(cuts.length===6);
 const old=[207,224,244,134,191].map(i=>q(i,1000));let cp=sum(rows(5,i=>sum(rows(5,j=>old[i].mul(old[j]).mul(f(G[i][j]).sub(q(1,4)))))));need(cp.toString()==="-1573452820490601293809959041/500000000000000000000000000000");
 let roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let r=rows(5,()=>0);r[i]=a;r[j]=b;roots.push(r)}const dot=(a,b)=>q(a.reduce((s,v,i)=>s+v*b[i],0),2);for(let i=0;i<40;i++)for(let j=i+1;j<40;j++)need(dot(roots[i],roots[j]).cmp(q(1,2))<=0);let lines=roots.filter(v=>v.find(t=>t)!==-1),res=lines.slice(18).flatMap(v=>[v,v.map(t=>-t)]),G0=res.map(a=>res.map(b=>dot(a,b))),w0=rows(4,()=>q(3,4)),controls=0;for(let n=0;n<625;n++){let a=n,l=rows(4,()=>{let v=a%5-2;a=Math.floor(a/5);return v});if(!l.some(t=>t))continue;need(evaluate(G0,w0,l).margin.cmp(z)<=0);controls++}
 return {E:String(v.E),C:String(v.C),distance:String(v.D),center_squared_margin:String(v.margin),box_squared_margin:String(bm),single_squared_margins:single.map(String),shifted_principal_minors:31,minimum_shifted_minor:String(min(minors)),positive_ternary_directions:cuts,old_copositivity_overlap:String(cp),D5_controls:controls};
}
console.log(JSON.stringify(replay(),null,2));
