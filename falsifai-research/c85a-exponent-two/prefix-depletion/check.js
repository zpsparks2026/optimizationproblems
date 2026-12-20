function run(){
 const assert=(x)=>{if(!x)throw Error("control failed")};
 const words=(l)=>Array.from({length:2**l},(_,i)=>i.toString(2).padStart(l,"0")).map(x=>l?x:"");
 const uz=x=>[...x].filter(c=>c==="0").length;
 const compose=(a,b)=>{if(!a||!b)return null;let [o,i]=a,[p,q]=b;if(p.startsWith(i))return [o+p.slice(i.length),q];if(i.startsWith(p))return [o,q+i.slice(p.length)];return null};
 let local=0,composition=0,dyadic=0,negative=0,threshold=0;
 const sets={};
 for(let d=1;d<=2;d++){
  const ops=[];
  for(let l=d;l<=4;l++)for(let j=0;j<=2;j++)for(let i of words(l))for(let o of words(l+j))if(uz(i)-uz(o)>=d){ops.push([o,i]);for(let M=l;M<=5;M++)for(let suf of words(M-l)){let a=i+suf,b=o+suf;assert(uz(b.slice(0,M))<=uz(a)-d);local++;}}
  sets[d]=ops;
  for(let m=1;m<=4;m++){
   const M=m*d-1;if(M>4)continue;
   const xs=ops.filter(x=>x[1].length<=M && x[0].length<=x[1].length+1);
   let states=new Map([["|",["",""]]]);
   for(let k=0;k<m;k++){let next=new Map();for(let a of xs)for(let b of states.values()){const c=compose(a,b);composition++;if(c)next.set(c.join("|"),c);}states=next;}
   assert(states.size===0);threshold++;
  }
 }
 for(let d=1;d<=12;d++)for(let p=0;p<=13;p++){let m=2**p,depth=[];for(let i=1;i<=m;i++){let t=i,v=1;while(t%2===0){t/=2;v*=2;}depth.push(d*v);}for(let s=0;s<=p;s++)for(let k=0;k<m;k+=2**s){assert(depth[k+2**s-1]>=d*2**s);dyadic++;}assert(depth.reduce((a,b)=>a+b,0)*2===d*m*(2+p));threshold++;}
 let a=["","0"],b=["1",""];let aa=a,bb=b;for(let i=0;i<64;i++){aa=compose(a,aa);bb=compose(b,bb);assert(aa&&bb);negative+=2;}
 let charges=0;
 for(let n=3;n<=18;n++){let states=new Set([`${n},0,0`]);for(let k=0;k<=16;k++){let next=new Set();for(let state of states){let [i,u,v]=state.split(",").map(Number);assert(u===i-n&&v===n-i);charges++;if(i>2)next.add(`${i-1},${u-1},${v+1}`);if(i<n)next.add(`${i+1},${u+1},${v-1}`);next.add(state);}states=next;}}
 return {local,composition,dyadic,threshold,negative,charges};
}
console.log(JSON.stringify(run(),null,2));
