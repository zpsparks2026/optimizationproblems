function check(raw){
 const S=1n<<256n,Q=1000000000000000n,R=415037499278844n;
 function lg(a,b){let v=a-b,w=a+b,l=2n*S*v/w,h=(2n*S*v+w-1n)/w,L=0n,U=0n,i=1n;while(h>2n){L+=l;U+=h;l=l*v*v*i/(w*w*(i+2n));h=(h*v*v*i+w*w*(i+2n)-1n)/(w*w*(i+2n));i+=2n;}return [L,U+3n]}
 const l2=lg(2n,1n),l32=lg(3n,2n),lA=lg(37n,24n);
 const a=(b,msg)=>{if(!b)throw Error(msg)};
 let word=[[0n,1n,0n,0n],[0n,1n,0n,0n]];
 for(let i=2;i<=68;i++){let w=[[0n,0n,0n,0n],[0n,0n,0n,0n]];for(let b=0;b<2;b++)for(let j=1;j<=(b===0?2:3);j++){w[1-b][1]+=word[b][j];if(j<(b===0?2:3))w[b][j+1]+=word[b][j]}word=w}
 const C=word.flat().reduce((x,y)=>x+y,0n);
 a(C===24589469950191200n,"word count");
 a(3n*l2[0]>2n*S && 37n*16n<81n*8n,"amplitude and log");
 a(lA[1]*8n*(1n<<69n)+37n*C*l2[0]<5n*(1n<<69n)*l2[0],"span");
 a((Q-R-1n)*l2[1]<Q*l32[0]&&Q*l32[1]<(Q-R+1n)*l2[0],"rotation");
 a((1n<<69n)>Q,"rotation correction");
 const pts=Array.from({length:41},(_,i)=>(BigInt(i)*R)%Q).sort((x,y)=>x<y?-1:x>y?1:0);
 const gaps=pts.map((x,i)=>i===40?Q-x+pts[0]:pts[i+1]-x);
 const mg=gaps.reduce((x,y)=>x>y?x:y),ng=gaps.reduce((x,y)=>x<y?x:y);
 a(ng>160n&&27n*(mg+160n)<Q,"cell gap");
 a(28n*(mg-160n)>Q,"negative width control");
 a(26n*(37n*(1n<<39n)+972n)<972n*(1n<<39n),"diameter");
 let j=36,minEll=1e9,minDiff=1e9,minSlack=1e9,lim=null,oldFailed=0,rows=0;
 for(const tok of raw.trim().split(/\s+/)){
   const [us,ns,kind,bs]=tok.split(":");const u=Number(us),b=Number(bs);
   a(j<u&&u<=32768&&b-u>=39&&["s","t","f"].includes(kind),"band");
   const target=1n<<BigInt(b);let ell=Math.max(1,Math.floor(12*(b-6)/19));
   while(52n*3n**BigInt(ell)<=target)ell++;
   while(ell>1&&52n*3n**BigInt(ell-1)>target)ell--;
   a(52n*3n**BigInt(ell)>target&&52n*3n**BigInt(ell-1)<=target,"minimal modulus");
   const N=ell+1,T=2*N,e=200*j-125*N-1;
   a(ell>=40&&200n*BigInt(N)<(1n<<BigInt(j)),"height");
   const bits=(BigInt(T)**200n).toString(2).length;
   a(e>0&&bits<=e,"word bound "+j);
   const N0=Math.ceil(12*(b-1)/19)+1,e0=200*j-125*N0-1;
   if(e0<=0||(BigInt(2*N0)**200n).toString(2).length>e0)oldFailed++;
   if(e-bits<minSlack){minSlack=e-bits;lim=[j,u,b,ell,minSlack]}
   minEll=Math.min(minEll,ell);minDiff=Math.min(minDiff,b-u);j=u;rows++;
 }
 a(j===32768&&rows===179&&oldFailed>0,"end");
 return {bands:rows,end:j,word_count:Number(C),max_gap_numerator:Number(mg),min_gap_numerator:Number(ng),gap_denominator:Number(Q),min_ell:minEll,min_b_minus_u:minDiff,minimum_scaled_bit_slack:minSlack,old_global_failed_bands:oldFailed,limiting_row:lim};
}
const fs=require('fs'); console.log(JSON.stringify(check(fs.readFileSync(process.argv[2],'utf8')),null,2));
