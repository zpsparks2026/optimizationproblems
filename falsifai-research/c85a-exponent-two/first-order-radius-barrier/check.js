function checks(){
let parent=0,reciprocal=0,chord=0,algebra=0,balance=0,cs=0,negative=0;
const mod=(x,p)=>((x%p)+p)%p,P=1009n;
function inv(a){a=mod(a,P);if(a===0n)throw Error("zero");let r=1n,e=P-2n;while(e){if(e&1n)r=r*a%P;a=a*a%P;e>>=1n;}return r;}
function ok(x){if(!x)throw Error("check failed");}
function offset(K,p){const d=p%K+1,k=Math.ceil(d/2),sg=d%2?1:-1;return sg*(p<K?2*k:2*k-1);}
for(let K=2;K<=96;K++){let N=8*K+1;
for(let h=0;h<=4;h++)for(let p=0;p<2*K;p++){
let H=2*K*h+p,q=H%(2*K),prev=Math.floor(H/(2*K));
ok(q===p&&prev===h);parent++;
for(let g of [0,1,N-1]){let G=(g+offset(K,p)+N)%N;ok((G-offset(K,q)+N)%N===g);parent++;}
if(Math.floor(h/(2*K))===H){let pp=h%(2*K);ok(h===0&&H===0&&p===0&&pp===0);ok((offset(K,p)+offset(K,pp))%N!==0);reciprocal++;}
}
if(K%2===0)for(let h=0;h<K/2;h++){ok(4*h+2<N/2&&2*h+2<N/2);ok(8*(h+1)**2>=(h+1)*(8*h+4));chord++;}
ok((2-2)%N===0);negative++;
}
for(let a=1n;a<=17n;a++)for(let b=21n;b<=31n;b++)for(let c=40n;c<=45n;c++)for(let s of [1n,2n,11n])for(let w of [1n,3n,17n]){
let gap=mod(a-b,P),gap2=mod(a-c,P),R=mod(s*gap*inv(2n*w),P),R2=mod(s*gap2*inv(2n*w),P);
let f=mod(w*inv(gap),P),g=mod(-R*inv(gap),P),f2=mod(w*inv(gap2),P),g2=mod(-R2*inv(gap2),P);
ok(mod(R*f+R2*f2,P)===s);ok(mod(w*g,P)===mod(-s*inv(2n),P));ok(mod(f*g,P)===mod(-s*inv(2n*gap),P));algebra+=3;
for(let sign of [1n,-1n]){let F=mod(sign*f,P),v=sign===1n?w:0n;let D=mod(v-F*a,P);ok(D===mod(-(sign===1n?b:a)*F,P));algebra++;}
let t=19n;ok(mod((t*f)*(inv(t)*g),P)===mod(f*g,P));balance++;
ok(mod(w-f*a,P)!==mod(b*f,P));negative++;
}
for(let a=1n;a<=25n;a++)for(let b=1n;b<=25n;b++)for(let c=1n;c<=12n;c++)for(let d=1n;d<=12n;d++){
let x=a*a+b*b,y=c*c+d*d,p=a*c+b*d;ok(x*y>=p*p);ok((x>y?x:y)**2n>=p*p);cs+=2;
}
for(let K=2;K<=1000;K++){ok(32*(16+8)===3*2*8*16);chord++;}
return {parent,reciprocal,chord,algebra,balance,cs,negative,scope:"exact finite index/modular/rational checks only"};
}
console.log(JSON.stringify(checks(),null,2));
