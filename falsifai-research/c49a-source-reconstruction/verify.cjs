// Node.js 18+. Download the pinned source separately; this script does not contain it.
const fs=require("node:fs"),crypto=require("node:crypto");
if(process.argv.length!==3)throw Error("usage: node verify.cjs c49.json");
const raw=fs.readFileSync(process.argv[2]);
const digest=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
if(digest!=="38bd6333b242a63ee301e3c09f71071bdb4c0308")throw Error("wrong pinned source");
const recipe={
  "remove": [
    5,
    12,
    26,
    30,
    31,
    32,
    34,
    35,
    38,
    40,
    42,
    43,
    63,
    64,
    82,
    86,
    92,
    95,
    98,
    119,
    143,
    144,
    150,
    155,
    286,
    324,
    351,
    417,
    419,
    427,
    430
  ],
  "add": [
    [
      {
        "ref": [
          200,
          0
        ]
      },
      {
        "ref": [
          208,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          150,
          0
        ]
      },
      {
        "ref": [
          98,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          201,
          0
        ]
      },
      {
        "ref": [
          208,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          233,
          0
        ]
      },
      {
        "ref": [
          278,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          142,
          0
        ]
      },
      {
        "ref": [
          98,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          118,
          0
        ]
      },
      {
        "ref": [
          98,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          205,
          0
        ]
      },
      {
        "ref": [
          208,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          150,
          0
        ]
      },
      {
        "ref": [
          11,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          112,
          0
        ]
      },
      {
        "ref": [
          98,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          19,
          0
        ]
      },
      {
        "ref": [
          56,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          206,
          0
        ]
      },
      {
        "ref": [
          208,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          19,
          0
        ]
      },
      {
        "ref": [
          62,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          91,
          0
        ]
      },
      {
        "ref": [
          88,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          31,
          0
        ]
      },
      {
        "ref": [
          27,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          17,
          0
        ]
      },
      {
        "new": [
          400,
          17,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          31,
          0
        ]
      },
      {
        "new": [
          528,
          3,
          3
        ]
      }
    ],
    [
      {
        "ref": [
          31,
          0
        ]
      },
      {
        "new": [
          784,
          17,
          3
        ]
      }
    ],
    [
      {
        "new": [
          833,
          17,
          0
        ]
      },
      {
        "new": [
          336,
          3,
          0
        ]
      }
    ],
    [
      {
        "new": [
          833,
          3,
          0
        ]
      },
      {
        "ref": [
          344,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          35,
          0
        ]
      },
      {
        "new": [
          290,
          12,
          8
        ]
      }
    ],
    [
      {
        "ref": [
          35,
          0
        ]
      },
      {
        "new": [
          736,
          0,
          8
        ]
      }
    ],
    [
      {
        "new": [
          449,
          17,
          0
        ]
      },
      {
        "new": [
          96,
          17,
          3
        ]
      }
    ],
    [
      {
        "ref": [
          82,
          0
        ]
      },
      {
        "new": [
          130,
          19,
          17
        ]
      }
    ],
    [
      {
        "ref": [
          448,
          0
        ]
      },
      {
        "ref": [
          98,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          448,
          0
        ]
      },
      {
        "ref": [
          11,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          112,
          0
        ]
      },
      {
        "ref": [
          99,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          118,
          0
        ]
      },
      {
        "ref": [
          99,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          142,
          0
        ]
      },
      {
        "ref": [
          99,
          0
        ]
      }
    ],
    [
      {
        "ref": [
          150,
          0
        ]
      },
      {
        "ref": [
          99,
          0
        ]
      }
    ],
    [
      {
        "new": [
          672,
          17,
          0
        ]
      },
      {
        "new": [
          256,
          1,
          19
        ]
      }
    ]
  ]
};
function verify(O,R){
 const require=(p,m)=>{if(!p)throw Error(m)};
 const ie=(x,y,z)=>((x&y&~z)|(x&z&~y)|(y&z&~x))===0;
 const D=O.pendant_families,P=O.products;
 require(D.length===20&&P.length===459,"shape");
 let dict=0;for(const a of D){require(a.length&&new Set(a).size===a.length&&a.every(x=>Number.isInteger(x)&&x>=0&&x<1024),"dictionary");for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++)for(let k=j;k<a.length;k++)if(i!==k){dict++;require(!ie(a[i],a[j],a[k]),"dictionary IE")}}
 const e=new Uint8Array(8000);for(let a=0;a<20;a++)for(let b=0;b<20;b++)for(let c=0;c<20;c++){outer:for(const x of D[a])for(const y of D[b])for(const z of D[c])if(ie(x,y,z)){e[400*a+20*b+c]=1;break outer;}}
 const rel=(a,b,c)=>ie(a[0],b[0],c[0])&&e[400*a[1]+20*b[1]+c[1]]&&e[400*a[2]+20*b[2]+c[2]];
 const exist=(a,b,c)=>{for(const x of a)for(const y of b)for(const z of c)if(rel(x,y,z))return true;return false};
 require(R.remove.length===31&&new Set(R.remove).size===31&&R.remove.every(i=>Number.isInteger(i)&&i>=0&&i<P.length),"removals");
 const add=R.add.map(p=>p.map((b,s)=>[b.ref?P[b.ref[0]][s][b.ref[1]]:b.new]));
 require(add.length===30&&new Set(add.map(JSON.stringify)).size===30&&add.every(p=>!P.some(q=>JSON.stringify(p)===JSON.stringify(q))),"original addition products");
 const Q=P.filter((p,i)=>!R.remove.includes(i)).concat(add);
 function check(F){
 require(new Set(F.map(JSON.stringify)).size===F.length,"duplicate product");
 let inner=0,cross=0,hits=0;let N=[0n,0n,0n,0n];
 for(const p of F){require(p.length===2,"product shape");const W=p.map((h,s)=>{require(h.length&&new Set(h.map(JSON.stringify)).size===h.length,"duplicate or empty box");let w=[0n,0n];for(const b of h){require(b.length===3&&b.every(Number.isInteger)&&b[0]>=0&&b[0]<1024&&(b[0]&~(s?1010:1009))===0&&b[1]>=0&&b[1]<20&&b[2]>=0&&b[2]<20,"box range");w[(b[0]>>s)&1]+=BigInt(D[b[1]].length)*BigInt(D[b[2]].length)}for(let i=0;i<h.length;i++)for(let j=i;j<h.length;j++)for(let k=j;k<h.length;k++)if(i!==k){inner++;require(!rel(h[i],h[j],h[k]),"within-product IE")}return w;});for(let i=0;i<2;i++)for(let j=0;j<2;j++)N[2*i+j]+=W[0][i]*W[1][j];}
 for(let i=0;i<F.length;i++)for(let j=i;j<F.length;j++)for(let k=j;k<F.length;k++)if(i!==k){cross++;if(exist(F[i][0],F[j][0],F[k][0])){hits++;require(!exist(F[i][1],F[j][1],F[k][1]),"cross-product IE "+[i,j,k]);}}
 return {N,inner,cross,hits};
 }
 const old=check(P),nu=check(Q);
 require(old.N.join()==="4397940852,7212117527,7211947658,11504671880","old counts");
 require(nu.N.join()==="4397947596,7212127346,7211954490,11504691990","new counts");
 function sign(N,q){const[a,b,c,d]=N,x=q**52n,y=(10n**19n)**52n;require(x>b*y&&x>c*y,"root branch");const v=(x-b*y)*(x-c*y)-a*d*y*y;return v<0n?-1:v>0n?1:0;}
 const q=15678684781350837082n,p=15678684360476304383n,D0=10n**19n;
 require([sign(old.N,p),sign(old.N,p+1n),sign(nu.N,q),sign(nu.N,q+1n)].join()==="-1,1,-1,1","exact brackets");
 const [a,b,c,d]=nu.N,w=[10n**18n,1617361854402083924n],H=86413016n,L=3621444255944389421n,t=588895582570830835n,x=q**52n,y=D0**52n;
 const tests=[H*(a+b)>=w[0],H*(c+d)>=w[1],L*y*(b*w[0]+a*w[1])>=(L+1n)*x*w[0],L*y*(d*w[0]+c*w[1])>=(L+1n)*x*w[1],(L+t)*(w[0]+w[1])*D0**54n>L*H*q**54n];require(tests.every(Boolean),"finite amplification");
 return {dictionaryTriples:dict,old:{...old,N:old.N.map(String)},new:{...nu,N:nu.N.map(String)},oldTotal:String(old.N.reduce((x,y)=>x+y)),newTotal:String(nu.N.reduce((x,y)=>x+y)),tests,coordinates:String(52n*t+54n)};
}
console.log(JSON.stringify(verify(JSON.parse(raw.toString("utf8")),recipe),null,2));
