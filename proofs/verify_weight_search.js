// Exact finite controls; Node.js
const C={scc:0,leastWeight:0,feasibility:0,minCost:0,capacity:0,tradeoff:0};
const ck=(ok,k)=>{if(!ok)throw Error(k);C[k]++};
function feasible(rows,n){let R=rows.map(r=>r.map(BigInt));for(let k=n;k>0;k--){let P=[],N=[],Z=[];for(let r of R){let v=r[k-1];(v>0n?P:v<0n?N:Z).push(r)}let S=Z.map(r=>r.slice(0,k-1).concat(r[k]));for(let p of P)for(let q of N){let a=p[k-1],b=-q[k-1];S.push(p.slice(0,k-1).map((v,j)=>b*v+a*q[j]).concat(b*p[k]+a*q[k]))}R=S;if(R.some(r=>r.slice(0,-1).every(x=>x===0n)&&r.at(-1)>0n))return false;}return R.every(r=>r[0]<=0n)}
const ex=[[0,0],[1,0],[0,1],[2,0],[1,1],[0,2]];
function rows(ts,c){return [[1,0,1],[0,1,1],...ts.map(([j,b,v])=>[(j===0?1:0)-b[0],(j===1?1:0)-b[1],-c*v])]}
function check(a,ts,c){return ts.every(([j,b,v])=>a[j]+c*v>=a[0]*b[0]+a[1]*b[1])}
function iterate(ts,c){let a=[1,1];for(let k=0;k<1000;k++){let v=a.slice();for(let [j,b,w]of ts)v[j]=Math.max(v[j],a[0]*b[0]+a[1]*b[1]-c*w);if(v.every((x,j)=>x===a[j]))return a;a=v;if(a.some(x=>x>10000))throw Error("unexpected bound")}throw Error("no convergence")}
for(let z=0;z<1296;z++){let x=z,ts=[];for(let j=0;j<2;j++)for(let k=0;k<2;k++){ts.push([j,ex[x%6],0]);x=Math.floor(x/6)}
let reach=[[true,false],[false,true]];for(let[j,b]of ts)for(let i=0;i<2;i++)if(b[i])reach[j][i]=true;for(let k=0;k<2;k++)for(let i=0;i<2;i++)for(let j=0;j<2;j++)reach[i][j]||=reach[i][k]&&reach[k][j];
let ok=!ts.some(([j,b])=>b[0]+b[1]>1&&b.some((v,i)=>v&&reach[i][j]));
let f=feasible(rows(ts,0),2);ck(ok===f,"scc");if(f){let a=iterate(ts,0);ck(check(a,ts,0)&&a.every(x=>x<=2),"leastWeight");for(let i=1;i<=4;i++)for(let j=1;j<=4;j++)if(check([i,j],ts,0))ck(i>=a[0]&&j>=a[1],"leastWeight")}
}
let seed=33213;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n};
for(let n=0;n<400;n++){let ts=Array.from({length:4},(_,j)=>[j>>1,ex[rnd(6)],rnd(3)]);let found=-1;for(let c=0;c<=4;c++){let f=feasible(rows(ts,c),2);let candidates=[];for(let i=1;i<=20;i++)for(let j=1;j<=20;j++)if(check([i,j],ts,c))candidates.push([i,j]);ck(f===(candidates.length>0),"feasibility");if(f){let a=iterate(ts,c);ck(check(a,ts,c)&&candidates.every(b=>a.every((x,j)=>x<=b[j])),"leastWeight");if(found<0)found=c;}}if(found>=0)ck(feasible(rows(ts,found),2)&&(found===0||!feasible(rows(ts,found-1),2)),"minCost")}
for(let degree=1;degree<=4;degree++)for(let v=0;v<=2;v++){
if(degree>1&&!v)continue;
let B=3*(1+(degree-1)*2+1),best=Infinity;
for(let k0=0;k0<B;k0++)for(let k1=k0;k1<B;k1++)for(let k2=k1;k2<B;k2++){
let cap=k0+k1+k2+3;if(cap>B||cap>=best)continue;
let R=[[1,0,0,1],[0,1,0,0],[0,0,1,0],[1-degree,v,0,0],[-1,0,1,0]];
for(let [k,n]of [k0,k1,k2].map((x,j)=>[j,x]))R.push([-n,k,1,0],[n+1,-k,-1,1]);
if(feasible(R,3))best=cap;
}
let brute=Infinity;for(let a=1;a<=12;a++)for(let c=0;c<=36;c++)if(a*(degree-1)<=c*v)brute=Math.min(brute,Array.from({length:3},(_,k)=>1+Math.floor((a+c*k)/a)).reduce((x,y)=>x+y,0));
ck(best===brute,"capacity")
}
ck(feasible(rows([[0,[0,2],0],[1,[2,0],1]],3),2)&&!feasible(rows([[0,[0,2],0],[1,[2,0],1]],2),2),"tradeoff")
console.log(JSON.stringify({counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"1296 exhaustive zero-order 2-variable systems; 400 sampled 2-variable systems, c=0..4; exact Fourier-Motzkin feasibility vs bounded integer enumeration; 9 one-variable capacity profile cases"},null,2))
