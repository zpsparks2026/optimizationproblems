'use strict';
// Independent polynomial construction via explicit binomial coefficients, Gram-first
// contraction, and direct edge-index mapping. No sign tree is replayed here.
function audit(bundle,cert,scope,extended=false){
 const need=(v,m)=>{if(!v)throw Error(m)}, eq=(a,b,m)=>need(a===b,m);
 const fac=n=>{let z=1n;for(let j=2;j<=n;j++)z*=BigInt(j);return z};
 const ch=(n,k)=>k<0||k>n?0n:fac(n)/(fac(k)*fac(n-k));
 const sign=n=>n%2?-1n:1n;
 const zeros=n=>Array(n).fill(0n);
 const dot=(a,b)=>a.reduce((s,x,i)=>s+BigInt(x)*BigInt(b[i]),0n);
 const T=Array.from({length:9},(_,k)=>{let a=zeros(9);for(let j=0;j<=Math.floor(k/2);j++)for(let l=0;l<=j;l++)a[k-2*j+2*l]+=ch(k,2*j)*ch(j,l)*sign(j-l);return a});
 const U=Array.from({length:15},(_,k)=>{let a=zeros(17);for(let j=0;j<=Math.floor(k/2);j++)a[k-2*j]+=sign(j)*ch(k-j,j)*(2n**BigInt(k-2*j));return a});
 const Q=Array.from({length:9},(_,k)=>{
  let m=new Map();
  for(let j=0;j<=Math.floor(k/2);j++){
   let p=k-2*j,num=256n*fac(2*k-2*j),den=(2n**BigInt(k))*fac(j)*fac(k-j)*fac(p);
   need(num%den===0n,'Legendre denominator');
   for(let a=0;a<=p;a++)for(let b=0;b<=j;b++)for(let c=0;c<=j;c++){
    let i=a+2*b,l=a+2*c,w=p-a,key=i*81+l*9+w;
    m.set(key,(m.get(key)||0n)+(num/den)*ch(p,a)*ch(j,b)*ch(j,c)*sign(j+a+b+c));
   }
  }
  return Array.from(m.entries()).filter(x=>x[1]!==0n).map(([i,v])=>[Math.floor(i/81),Math.floor(i/9)%9,i%9,v]);
 });
 const gram=cert.L.map(cls=>cls.map(mat=>mat.map(a=>mat.map(b=>dot(a,b)))));
 const radial=cert.LR.map(mat=>mat.map(a=>mat.map(b=>dot(a,b))));
 const scale=2n**BigInt(2*cert.qexp), lcm=360360n;
 eq(cert.deg,8,'degree');eq(cert.qexp,44,'factor scale');eq(cert.q,2,'radial feature dimension');eq(cert.cls.join(','),'0,1','classes');
 eq(cert.M,scope[0],'M');eq(scope[1]+scope[2],cert.M,'counts');
 eq(cert.lo.join(','),'2.0,2.0161','radial lower');eq(cert.hi.join(','),'2.0161,'+scope[3],'radial upper');
 need(cert.ks.every((k,i)=>k===i)&&cert.ks.length<=15,'Gegenbauer degree indices');
 need(cert.L.flat(3).every(Number.isSafeInteger)&&cert.LR.flat(2).every(Number.isSafeInteger),'safe factors');
 // The pair polynomial is H_st(u,t_s,t_t); its radial degree is at most (1,1).
 function pairDirect(s,t,mode='correct'){
  const out=Array.from({length:4},()=>zeros(17));
  for(let [c,a] of [[s,t],[t,s]]){
   const G0=gram[c][0];
   if(mode!=='drop-repeat')for(let j=0;j<9;j++)for(let i=0;i<9;i++)for(let v=0;v<=j;v++)
      out[0][v]+=2n*G0[c*9+i][a*9+j]*T[j][v]*lcm;
   for(let k=0;k<9;k++){
    let m=9-k,G=gram[c][k];
    for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let v=0;v<=i;v++)for(let w=0;w<=j;w++)for(let l=0;l<=k;l++)
     out[0][v+w+2*l]+=G[a*m+i][a*m+j]*T[i][v]*T[j][w]*ch(k,l)*sign(l)*lcm;
   }
  }
  for(const k of cert.ks){
   let d=mode==='unnormalized'?1n:BigInt(k+1);need(lcm%d===0n,'Gegenbauer denominator');
   for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let v=0;v<=k;v++)
    out[2*i+j][v]+=2n*radial[k][2*s+i][2*t+j]*U[k][v]*(lcm/d);
  }
  return out;
 }
 // Cyclic R = 2 sum over anchor; reconstruct polynomial directly using the
 // closed Legendre expansion rather than the source recurrence.
 function tripleDirect(types,mode='correct'){
  let out=zeros(729);
  const edge=(a,b)=>{if(a>b)[a,b]=[b,a];return a===0?b-1:2};
  for(let c=0;c<3;c++){
   const [a,b]=[0,1,2].filter(i=>i!==c);
   const perm=[edge(c,a),edge(c,b),edge(a,b)];
   for(let k=0;k<9;k++){
    let m=9-k,G=gram[types[c]][k];
    let P=Array.from({length:m},()=>zeros(m));
    for(let i=0;i<m;i++)for(let j=0;j<m;j++)for(let v=0;v<=i;v++)for(let w=0;w<=j;w++)
     P[v][w]+=G[types[a]*m+i][types[b]*m+j]*T[i][v]*T[j][w];
    for(let [u,v,w,q] of Q[k])for(let i=0;i<m;i++)for(let j=0;j<m;j++){
      if(P[i][j]===0n)continue;
      let powers=[0,0,0],ind=mode==='swap-edge'&&c===2?[perm[1],perm[0],perm[2]]:perm;
      powers[ind[0]]=u+i;powers[ind[1]]=v+j;powers[ind[2]]=w;
      need(powers.every(x=>x<9),'degree overflow');
      out[powers[0]*81+powers[1]*9+powers[2]]+=(mode==='half'?1n:2n)*q*P[i][j];
    }
   }
  }
  return out;
 }
 const once=(s,a,b)=>{eq(s.split(a).length,2,'instrumentation anchor '+a);return s.replace(a,b)};
 let raw=bundle.split('const verifiers=makeVerifiers')[0];
 if(extended){eq(raw.split('2.0161,2.3').length,3,'extension profile anchors');eq(raw.split('23000n').length,2,'extension radius anchor');raw=raw.replaceAll('2.0161,2.3','2.0161,2.3004').replace('23000n','23004n')}
 const {SOURCE,makeVerifiers}=new Function(raw+'\nreturn {SOURCE,makeVerifiers}')();
 const pairSrc=once(SOURCE.pairSrc,'const tau=(d,e)=>','return C;\nconst tau=(d,e)=>');
 const tripleSrc=once(SOURCE.tripleSrc,'  // Check the origin is feasible;','  return R;\n  // Check the origin is feasible;');
 const v=makeVerifiers(pairSrc,SOURCE.guardPatch,tripleSrc);
 const pairKeys=['0,0','0,1','1,1'],tripleKeys=['0,0,0','0,0,1','0,1,1','1,1,1'];
 const active=key=>{let a=key.split(',').filter(x=>x==='0').length;return a<=scope[1]&&key.split(',').length-a<=scope[2]};
 let result={scope,extended,pairs:0,triples:0,pairCoefficients:0,tripleCoefficients:0,negativeControls:[]};
 const comparePair=(x,y)=>x.every((a,i)=>a.every(([n,d],j)=>n*scale*lcm===y[i][j]*d));
 const compareTriple=(x,y)=>x.length===729&&x.every((a,i)=>a===y[i]);
 for(const key of pairKeys.filter(active)){
   let [a,b]=key.split(',').map(Number),x=v.pair(cert,key),y=pairDirect(a,b);
   need(x.length===4&&x.every(z=>z.length===17)&&comparePair(x,y),'pair coefficient identity '+key);
   result.pairs++;result.pairCoefficients+=68;
   if(result.pairs===1)for(const mode of ['unnormalized','drop-repeat']){
     need(!comparePair(x,pairDirect(a,b,mode)),'adverse pair control '+mode);result.negativeControls.push(mode);
   }
 }
 for(const key of tripleKeys.filter(active)){
   let a=key.split(',').map(Number),x=v.triple(cert,null,key,'0'),y=tripleDirect(a);
   need(compareTriple(x,y),'cyclic coefficient identity '+key);
   result.triples++;result.tripleCoefficients+=729;
   if(result.triples===1){need(!compareTriple(x,tripleDirect(a,'half')),'adverse triple control half');result.negativeControls.push('half')}
   if(key==='0,0,1'||key==='0,1,1'){let z=tripleDirect(a,'swap-edge');if(!compareTriple(x,z))result.negativeControls.push('swap-edge-'+key)}
 }
 return result;
}
// Standalone CLI: node audit.cjs PUBLIC_PACKAGE UPSTREAM_CHECKOUT [start] [end]
// Reads lawful pinned objects by Git, verifies byte identities, does not redistribute them.
if(typeof require!=='undefined'&&require.main===module){
 const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),{execFileSync}=require('node:child_process');
 const [pkg,up,start='0',end='32']=process.argv.slice(2);
 const pin=JSON.parse(fs.readFileSync(path.join(pkg,'SOURCE_PINS.json')));
 const bundle=fs.readFileSync(path.join(pkg,'replay_bundle.cjs'),'utf8');
 const blob=b=>crypto.createHash('sha1').update('blob '+Buffer.byteLength(b)+'\0').update(b).digest('hex');
 if(blob(bundle)!=='c022c6829a35a586792737948198ed59fa2ff5f3')throw Error('bundle identity');
 let list=pin.families.map(x=>({...x,file:'families/'+x.family}));
 list.push({family:'binding',file:pin.sources.binding[0],sha:pin.sources.binding[1],scope:[25,22,3,'2.2403']});
 list.push({family:'extension',file:pin.sources.extension[0],sha:pin.sources.extension[1],scope:[26,22,4,'2.3004'],extended:true});
 for(const item of list.slice(Number(start),Number(end))){
  let raw=execFileSync('git',['-C',up,'show',pin.revision+':'+pin.root+item.file]);
  if(blob(raw)!==item.sha)throw Error('source identity '+item.family);
  let cert=JSON.parse(raw);
  if(item.extended)cert.hi[1]='2.3004';
  console.log(JSON.stringify({family:item.family,sha:item.sha,...audit(bundle,cert,item.scope,!!item.extended)}));
 }
}
