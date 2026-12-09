const C={complement:0,relation:0,annihilator:0,degree:0,cover:0,periodic:0};
const ck=(x,k)=>{if(!x)throw Error(k);C[k]++};
for(let a=0;a<16;a++)for(let b=0;b<16;b++){ck((15^(a&b))===((15^a)|(15^b)),"complement");ck((15^(a|b))===((15^a)&(15^b)),"complement")}
const ex=(R,S)=>{let T=0;for(let x=0;x<2;x++)for(let y=0;y<2;y++)if((R&(1<<(2*x+y)))&&(S&(1<<y)))T|=1<<x;return T};
const un=(R,S)=>{let T=0;for(let x=0;x<2;x++){let ok=true;for(let y=0;y<2;y++)if((R&(1<<(2*x+y)))&&!(S&(1<<y)))ok=false;if(ok)T|=1<<x}return T};
const comp=(R,S)=>{let T=0;for(let x=0;x<2;x++)for(let z=0;z<2;z++)for(let y=0;y<2;y++)if((R&(1<<(2*x+y)))&&(S&(1<<(2*y+z))))T|=1<<(2*x+z);return T};
for(let R=0;R<16;R++)for(let S=0;S<4;S++){ck(un(R,S)===(3^ex(R,3^S)),"relation");for(let Q=0;Q<16;Q++)ck(un(comp(R,Q),S)===un(R,un(Q,S)),"relation")}
const dot=(x,y)=>{let z=x&y;return ((z&1)+((z>>1)&1)+((z>>2)&1))%2};
const ann=A=>{let R=0;for(let x=0;x<8;x++){let ok=true;for(let y=0;y<8;y++)if((A&(1<<y))&&dot(x,y))ok=false;if(ok)R|=1<<x}return R};
const sub=[];for(let A=1;A<256;A+=2){let ok=true;for(let x=0;x<8;x++)for(let y=0;y<8;y++)if((A&(1<<x))&&(A&(1<<y))&&!(A&(1<<(x^y))))ok=false;if(ok)sub.push(A)}
const add=(A,B)=>{let S=0;for(let x=0;x<8;x++)for(let y=0;y<8;y++)if((A&(1<<x))&&(B&(1<<y)))S|=1<<(x^y);return S};
for(let A of sub){ck(ann(ann(A))===A,"annihilator");for(let B of sub){ck(ann(add(A,B))===(ann(A)&ann(B)),"annihilator");ck(ann(A&B)===add(ann(A),ann(B)),"annihilator")}}
for(let a=1;a<128;a++)for(let b=1;b<128;b++){let A=[],B=[];for(let i=0;i<7;i++){if(a&(1<<i))A.push(i-3);if(b&(1<<i))B.push(i-3)}let sums=A.flatMap(x=>B.map(y=>x+y));ck(Math.max(...sums)===Math.max(...A)+Math.max(...B),"degree");for(let t=-6;t<=6;t++){let lhs=A.filter(x=>B.includes(t-x)).map(x=>-x).sort((a,b)=>a-b);let rhs=A.map(x=>-x).filter(x=>B.map(y=>-y).includes(-t-x)).sort((a,b)=>a-b);ck(JSON.stringify(lhs)===JSON.stringify(rhs),"degree")}}
for(let a=0;a<4;a++)for(let b=0;b<8;b++)for(let c=0;c<32;c++){let is=n=>!!((a&(1<<(n%2)))||(b&(1<<(n%3)))||(c&(1<<(n%5))));let cover=Array.from({length:30},(_,n)=>is(n)).every(Boolean);ck(cover===Array.from({length:90},(_,n)=>is(n)).every(Boolean),"cover")}
for(let B=2;B<=9;B++)for(let L=1;L<=4;L++){let b=BigInt(B),Lx=BigInt(L),P=b**Lx-1n;for(let w=0n;w<b**Lx;w++){let T=w*(1n+b**Lx+b**(2n*Lx));ck((P*T+w)%(b**(3n*Lx))===0n,"periodic")}}
console.log(JSON.stringify({counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),subspacesF2_3:sub.length},null,2));


let count=0;let intervals=[];for(let a=-2;a<=2;a++)for(let b=a;b<=2;b++)intervals.push([a,b]);
for(const A of intervals)for(const B of intervals)for(const C of intervals)for(const T of intervals){
 let I=[A,B,C],full=I.map(([l,u])=>Array.from({length:u-l+1},(_,i)=>l+i));
 for(let i=0;i<3;i++){
 let obs=new Set();for(const a of full[0])for(const b of full[1])for(const c of full[2])if(a+b+c>=T[0]&&a+b+c<=T[1])obs.add([a,b,c][i]);
 let lo=Math.max(I[i][0],T[0]-I.reduce((s,x,j)=>s+(i===j?0:x[1]),0));
 let hi=Math.min(I[i][1],T[1]-I.reduce((s,x,j)=>s+(i===j?0:x[0]),0));
 let pred=full[i].filter(x=>x>=lo&&x<=hi);if(pred.length!==obs.size||pred.some(x=>!obs.has(x)))throw Error("support");count++;
 }}
console.log(JSON.stringify({intervals:intervals.length,cases:intervals.length**4,assertions:count}));
