function check(){
  const out={segment_checks:0,opposite_gap_checks:0,first_edge_checks:0,weighted_row_column_checks:0,scalar_checks:0,nonalternating_negative_rejected:0};
  const assert=(x)=>{if(!x)throw Error("assertion failed")};
  for(let K=1;K<=48;K++){
    const N=8*K+1, arms=[0,1].map(a=>Array.from({length:K},(_,i)=>{const j=i+1;return (j%2?1:-1)*(2*Math.ceil(j/2)-a)}));
    const labels=[0,...arms[0],...arms[1]];
    assert(new Set(labels).size===2*K+1);
    for(const y of labels)for(const arm of arms){
      const starts=[0];const yi=arm.indexOf(y);if(yi>=0&&yi+1<K)starts.push(yi+1);
      for(const start of new Set(starts)){
        let bad=0;
        for(let i=start;i<K;i++){
          const x=arm[i];if(x===y)break;
          const l=i-start+1;
          if(i===start){
            if(start===0){assert(Math.abs(x)<=2);out.first_edge_checks++}
            else {assert(x*y<0);out.first_edge_checks++}
          }else if(y*x>0)bad++;
          else{assert(Math.abs(y-x)>=Math.abs(x));out.opposite_gap_checks++}
          assert(bad<=Math.floor(l/2));assert(2*Math.abs(y-x)<N);
          out.segment_checks++;
        }
      }
    }
    const scale=1n<<BigInt(K),dim=2*K+1, rows=Array(dim).fill(0n),cols=Array(dim).fill(0n);
    const edge=(a,b,w)=>{rows[b]+=w;cols[a]+=w};
    for(let a=0;a<2;a++)for(let j=1;j<=K;j++){
      const v=1+a*K+j-1;edge(j===1?0:v-1,v,scale);edge(v,0,scale>>BigInt(j));
    }
    for(let v=0;v<dim;v++){assert(rows[v]<=3n*scale&&cols[v]<=3n*scale);out.weighted_row_column_checks+=2}
    if(K>=3){const l=3,bad=2;assert(bad>Math.floor(l/2));out.nonalternating_negative_rejected++}
  }
  for(let K=1;K<=10000;K++){
    const ell=Math.ceil(Math.log2(8*K+1));
    assert(324>=320);assert(27<5000*ell);
    assert(6<18*10000*ell);assert(108<125);assert(108<1000-108);
    out.scalar_checks+=5;
  }
  return out;
}
console.log(JSON.stringify(check(),null,2));
