function verify(){
const C={scalarRank:0,precisionCost:0,imageLength:0,sharedRank:0,sliceBound:0,complex:0};
const ck=(b,k)=>{if(!b)throw Error(k);C[k]++};
function env(m,d){let n=m**d,pow=Array.from({length:d},(_,i)=>m**i),vs=Array.from({length:n},(_,i)=>pow.map(k=>Math.floor(i/k)%m)),enc=a=>a.reduce((s,x,i)=>s+((x%m+m)%m)*pow[i],0),add=(a,b)=>enc(vs[a].map((x,i)=>x+vs[b][i]));return{n,vs,enc,add}}
for(let [p,h] of [[2,1],[3,1],[2,2]]){
let m=p**h,{n,vs,enc,add}=env(m,4),V=env(m,2).vs,terms=new Map();
function val(x){if(!x)return h;let v=0;while(x%p===0){x/=p;v++}return v}
for(let u of V)for(let v of V){let a=enc([u[0]*v[0],u[0]*v[1],u[1]*v[0],u[1]*v[1]]);if(a)terms.set(a,h-Math.min(...vs[a].map(val)))}
let rank=Array(n).fill(Infinity),cost=rank.slice(),Q=[0];rank[0]=cost[0]=0;
for(let i=0;i<Q.length;i++)for(let t of terms.keys()){let a=add(Q[i],t);if(rank[a]===Infinity){rank[a]=rank[Q[i]]+1;Q.push(a)}}
for(let pass=0;pass<h*4;pass++){let change=false;for(let i=0;i<n;i++)for(let [t,c]of terms){let j=add(i,t);if(cost[j]>cost[i]+c){cost[j]=cost[i]+c;change=true}}if(!change)break}
for(let i=0;i<n;i++){let a=vs[i],s=Math.min(...a.map(val)),e=h;if(s<h){let q=p**s,B=a.map(x=>x/q),det=B[0]*B[3]-B[1]*B[2],v=0;if(det===0)v=h;else while(det%p===0){det/=p;v++}e=Math.min(h,s+v)}
let expected=+(s<h)+ +(e<h),ell=Math.max(0,h-s)+Math.max(0,h-e);
let image=new Set(V.map(x=>((a[0]*x[0]+a[1]*x[1])%m)+m*((a[2]*x[0]+a[3]*x[1])%m)));
ck(rank[i]===expected,"scalarRank");ck(cost[i]===ell,"precisionCost");ck(image.size===p**ell,"imageLength")}
}
for(let p of [2,3]){
let M=env(p,4),T=env(p,8),V=env(p,2).vs,one=new Set();
for(let u of V)for(let v of V){let a=M.enc([u[0]*v[0],u[0]*v[1],u[1]*v[0],u[1]*v[1]]);if(a)one.add(a)}
let generators=new Set();for(let a of one)for(let w of V){let t=T.enc([...M.vs[a].map(x=>x*w[0]),...M.vs[a].map(x=>x*w[1])]);if(t)generators.add(t)}
let rank=Array(T.n).fill(-1),Q=[0];rank[0]=0;for(let i=0;i<Q.length;i++)for(let a of generators){let z=T.add(Q[i],a);if(rank[z]<0){rank[z]=rank[Q[i]]+1;Q.push(z)}}
const span=G=>{let S=new Set([0]);for(let g of G){let old=[...S];for(let j=1;j<p;j++)for(let x of old)S.add(M.enc(M.vs[x].map((v,i)=>v+j*M.vs[g][i])))}return S};
let spaces=new Map();for(let a=0;a<M.n;a++)for(let b=0;b<M.n;b++){let s=span([a,b]),k=[...s].sort((a,b)=>a-b).join(",");if(!spaces.has(k))spaces.set(k,{s,a,b})}
let cache=new Map();for(let k=0;k<=4;k++){let G=[...one];function rec(start,B){if(B.length===k){let S=span(B);if(S.size!==p**k)return;let key=[...S].sort((a,b)=>a-b).join(",");if(!cache.has(key))cache.set(key,{S,k});return}for(let i=start;i<G.length;i++){if(span(B.concat(G[i])).size===p**(B.length+1))rec(i+1,B.concat(G[i]))}}rec(0,[])}
for(let {s,a,b} of spaces.values()){let d=s.size===1?0:s.size===p?1:2,delta=d?Math.min(...[...s].filter(x=>x).map(x=>one.has(x)?1:2)):0;let best=Infinity;for(let {S,k} of cache.values())if(k<best&&[...s].every(x=>S.has(x)))best=k;let t=a+M.n*b;ck(best===rank[t],"sharedRank");ck(!d||rank[t]>=d+delta-1,"sliceBound")}
if(p===3){let a=M.enc([1,0,0,-1]),b=M.enc([0,1,1,0]);ck(rank[a+M.n*b]===3,"complex")}
}
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"all 2x2 matrices over F2,F3,Z/4; shortest rank-one sums and weighted precision costs; all 2x2x2 tensors over F2,F3 BFS, slice-space comparison for all dimension <=2 spaces"}
}
function verifyLift(){
let C={lift:0,identity:0,obstruction:0};const ck=(b,k)=>{if(!b)throw Error(k);C[k]++};let seed=12251;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n};
function value(a,r,m){let t=Array(8).fill(0);for(let l=0;l<r;l++)for(let k=0;k<2;k++)for(let i=0;i<2;i++)for(let j=0;j<2;j++)t[k*4+i*2+j]=(t[k*4+i*2+j]+a[l*6+i]*a[l*6+2+j]*a[l*6+4+k])%m;return t}
const bits=a=>a.reduce((s,x,i)=>s|((x&1)<<i),0);
for(let k of [1,2,3])for(let r of [1,2])for(let z=0;z<30;z++){
let m=2**k,a=Array.from({length:6*r},()=>rnd(m)),base=value(a,r,2*m),cols=a.map((_,j)=>{let b=a.slice();b[j]+=m;return bits(value(b,r,2*m).map((x,i)=>((x-base[i]+2*m)%(2*m))/m))});
let span=new Set([0]);for(let c of cols)for(let s of [...span])span.add(s^c);
let real=new Set();
for(let s=0;s<2**a.length;s++){let b=a.map((x,j)=>x+m*((s>>j)&1)),delta=bits(value(b,r,2*m).map((x,i)=>((x-base[i]+2*m)%(2*m))/m)),expected=cols.reduce((v,c,j)=>v^(((s>>j)&1)?c:0),0);ck(delta===expected,"identity");real.add(delta)}
for(let t=0;t<256;t++)ck(real.has(t)===span.has(t),"lift");
if(span.size<256)ck([...Array(256).keys()].some(t=>!real.has(t)),"obstruction");
}
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"180 sampled fixed decompositions of length 1 or 2, over Z/2^k, k=1,2,3, exhaustive binary corrections vs linearized coefficient image"}
}
function certificate(){const first=verify(),second=verifyLift();return {first,second,total:first.total+second.total}}

console.log(JSON.stringify(certificate(),null,2));
