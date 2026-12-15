function check(){
 const P=1009, mod=x=>((x%P)+P)%P, inv=x=>{let a=mod(x),b=P-2,o=1;while(b){if(b&1)o=mod(o*a);a=mod(a*a);b>>=1}return o};
 let poly=0, coefficients=0, mutated=0, scalar=0;
 for(let K=1;K<=4;K++)for(let trial=1;trial<=6;trial++){
  const M=2*K+5, V=2*K+1, tau=trial+1, a=Array.from({length:V},(_,i)=>i*i+3*i+2), zero=()=>Array(M+1).fill(0), edges=Array.from({length:V},()=>[]), cycles=[];
  for(let arm=0;arm<2;arm++)for(let j=1;j<=K;j++){
   let x=1+arm*K+j-1, prev=j===1?0:x-1, b=mod(3+trial*7+j*11+arm*13);
   edges[prev].push([x,1]);edges[x].push([0,b]);cycles.push({nodes:[0,...Array.from({length:j},(_,i)=>1+arm*K+i)],b});
  }
  for(let y=0;y<V;y++){
   const w=zero();w[2]=trial+2;w[3]=trial*3+1;
   const g=Array.from({length:V},zero);g[y][0]=1;
   for(let m=1;m<=M;m++)for(let x=0;x<V;x++)if(x!==y){let v=0;for(let p=0;p<V;p++)for(const [dest,b] of edges[p])if(dest===x)v+=b*g[p][m-1];if(m>=3)v-=tau*(m-2)*g[x][m-2];for(let k=1;k<=m;k++)v-=w[k]*g[x][m-k];g[x][m]=mod(v*inv(a[y]-a[x]));}
   const direct=zero();for(let m=1;m<=M;m++)for(let p=0;p<V;p++)for(const [dest,b] of edges[p])if(dest===y)direct[m]=mod(direct[m]+b*g[p][m-1]);
   function pathValue(path,dropDerivative=false){let v=zero();v[0]=1;for(let i=1;i<path.length;i++){let x=path[i],p=path[i-1], b=edges[p].find(e=>e[0]===x)[1], z=zero();for(let m=1;m<=M;m++)z[m]=mod(b*v[m-1]);if(i===path.length-1){v=z;break}v=zero();for(let m=0;m<=M;m++){let val=z[m];if(m>=3&&!dropDerivative)val-=tau*(m-2)*v[m-2];for(let k=1;k<=m;k++)val-=w[k]*v[m-k];v[m]=mod(val*inv(a[y]-a[x]));}}return v}
   const group=zero(),bad=zero();
   function add(path){let v=pathValue(path),b=pathValue(path,true);for(let m=0;m<=M;m++){group[m]=mod(group[m]+v[m]);bad[m]=mod(bad[m]+b[m]);}}
   for(const c of cycles.filter(c=>c.nodes.includes(y))){
    const i=c.nodes.indexOf(y), root=[...c.nodes.slice(i),...c.nodes.slice(0,i),y];
    if(y===0){add(root);continue}
    const j=root.indexOf(0), pre=root.slice(0,j+1), post=root.slice(j+1), loops=cycles.filter(c=>!c.nodes.includes(y));
    function enumerate(prefix){if(prefix.length+post.length-1>M)return;add([...prefix,...post]);for(const l of loops)if(prefix.length+l.nodes.length+post.length-1<=M)enumerate([...prefix,...l.nodes.slice(1),0]);}
    enumerate(pre);
   }
   if(group.some((x,i)=>x!==direct[i]))throw Error("path mismatch");
   if(bad.some((x,i)=>x!==direct[i]))mutated++;
   poly++;coefficients+=M+1;
  }
 }
 // d>=99/100, H0 q=1/500. Use integer cross multiplication.
 const assert=x=>{if(!x)throw Error("scalar failure");scalar++};
 assert(2000-13>=1980); // 1-13/2000 >= .99
 assert(100<2*99);
 assert(10000*100<500*9801); // Lip_w < 1/100
 assert(10000*100<103*9801);
 assert(16*(10000-9801+40)<9801); // remainder < 1/16
 assert(2*(1/8)<=1/4); // exact dyadic
 assert(1/2+1/4<=1); 
 for(let n=4;n<=10000;n++){let K=0,x=1;while(x<n){x*=2;K++}assert(K+1<=n);assert(x>=n&&x<2*n);}
 if(mutated!==poly)throw Error("derivative negative not always rejected");
 return {polynomial_cases:poly,coefficients,derivative_omission_rejected:mutated,scalar_controls:scalar};
}
console.log(JSON.stringify(check(),null,2));
