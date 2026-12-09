function verify(){
const C={kernel:0,transition:0,capacity:0,coordinate:0,rectangle:0,dp:0};
const ck=(v,k)=>{if(!v)throw Error(k);C[k]++};
let seed=78329;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n};
function env(p,h,d){let m=p**h,n=m**d,mod=x=>(x%m+m)%m,vs=Array.from({length:n},(_,i)=>Array.from({length:d},()=>{let x=i%m;i=Math.floor(i/m);return x})),enc=v=>v.reduceRight((s,x)=>s*m+mod(x),0),add=(a,b,k=1)=>enc(vs[a].map((x,j)=>x+k*vs[b][j])),dot=(a,b)=>mod(vs[a].reduce((s,x,j)=>s+x*vs[b][j],0)),span=(G,S=new Set([0]))=>{S=new Set(S);for(let g of G){if(S.has(g))continue;let old=[...S];for(let k=1;k<m;k++)for(let x of old)S.add(add(x,g,k))}return S},act=(r,A)=>enc(Array.from({length:d},(_,j)=>mod(vs[r].reduce((s,x,i)=>s+x*A[i][j],0)))),forward=(A,x)=>enc(A.map(r=>mod(r.reduce((s,v,j)=>s+v*vs[x][j],0)))),len=n=>{let k=0;while(n>1){if(n%p)throw Error("length");n/=p;k++}return k};return{m,n,vs,enc,add,dot,span,act,forward,len}}
for(const [p,h] of [[2,1],[3,1],[2,2],[2,3],[3,2]]){
let {m,n,vs,enc,add,dot,span,act,forward}=env(p,h,2);
for(let z=0;z<60;z++){
let A=Array.from({length:3},()=>Array.from({length:2},()=>[rnd(m),rnd(m)])),B=Array.from({length:3},()=>rnd(n)),Q=Array.from({length:3},()=>rnd(n)),H=Array.from({length:3},()=>rnd(h+1)),rows=Q.map((q,t)=>enc(vs[q].map(v=>v*p**(h-H[t])))),W=new Set([0]),next=Array(n).fill("");
for(let t=2;t>=0;t--){
W=span([rows[t],...[...W].map(r=>act(r,A[t]))]);
let keys=vs.map((_,x)=>dot(rows[t],x)+":"+next[forward(A[t],x)]),groups=new Map();
for(let x=0;x<n;x++){let k=keys[x],v=[...W].every(r=>dot(r,x)===0);ck(v===(k===keys[0]),"kernel");for(let u=0;u<m;u++){let a=k+"|"+u,b=dot(rows[t],x)+":"+next[add(forward(A[t],x),B[t],u)];if(groups.has(a))ck(groups.get(a)===b,"transition");else groups.set(a,b)}}
ck(new Set(keys).size===W.size,"capacity");
let need=[0,0];for(let j=0;j<2;j++){let unit=k=>enc([j===0?p**k:0,j===1?p**k:0]);while(need[j]<h&&[...W].some(r=>dot(r,unit(need[j]))!==0))need[j]++;let brute=0;while(brute<h&&keys[unit(brute)]!==keys[0])brute++;ck(brute===need[j],"coordinate")}
for(let x=0;x<n;x++)if(vs[x].every((v,j)=>v%p**need[j]===0))ck(keys[x]===keys[0],"rectangle");
next=keys;
}
}
}
let {n,span,len}=env(2,1,3);let spaces=new Map();for(let s=0;s<(1<<n);s++){let S=span(Array.from({length:n},(_,i)=>i).filter(i=>s&(1<<i)));spaces.set([...S].sort((a,b)=>a-b).join(","),S)}let V=[...spaces.values()],zero=V.findIndex(s=>s.size===1);
for(let z=0;z<80;z++){
let initial=V[rnd(V.length)],start=V.indexOf(initial),Q=Array.from({length:3},()=>rnd(n)),R=Array.from({length:3},()=>rnd(n)),cost=Array.from({length:3},()=>1+rnd(3));
function step(t,i,j,b){let S=span(b?[R[t]]:[],V[i]);return S.has(Q[t])&&[...V[j]].every(x=>S.has(x))?len(V[j].size)+b*cost[t]:Infinity}
let D=V.map((_,i)=>i===start?0:Infinity);for(let t=0;t<3;t++){let E=V.map(()=>Infinity);for(let i=0;i<V.length;i++)for(let j=0;j<V.length;j++)for(let b=0;b<2;b++)E[j]=Math.min(E[j],D[i]+step(t,i,j,b));D=E}
let brute=Infinity;for(let i=0;i<V.length;i++)for(let j=0;j<V.length;j++)for(let b=0;b<8;b++)brute=Math.min(brute,step(0,start,i,b&1)+step(1,i,j,b>>1&1)+step(2,j,zero,b>>2&1));ck(D[zero]===brute,"dp")
}
return{counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"300 sampled 3-stage modular systems, independent fresh inputs, exact state enumeration; 80 finite-field reacquisition models, DP vs full schedules"}
}
console.log(JSON.stringify(verify(),null,2));
