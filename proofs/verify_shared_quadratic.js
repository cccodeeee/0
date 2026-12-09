function verify(){
const C={productMinimum:0,quotient:0,restriction:0,precision:0,pointTrap:0};
const ck=(v,k)=>{if(!v)throw Error(k);C[k]++};
let seed=153821;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n};
function env(m,n){let mod=x=>(x%m+m)%m,pow=Array.from({length:n},(_,i)=>m**i),N=m**n,vs=Array.from({length:N},(_,x)=>pow.map(k=>Math.floor(x/k)%m)),enc=a=>a.reduce((s,x,i)=>s+mod(x)*pow[i],0),add=(a,b)=>enc(vs[a].map((v,i)=>v+vs[b][i]));return{mod,N,vs,enc,add}}
function model(p,h,n){
let m=p**h,V=env(m,n),pairs=[];for(let i=0;i<n;i++)for(let j=i;j<n;j++)pairs.push([i,j]);let A=env(m,pairs.length),{mod}=A;
let products=new Set();for(let u of V.vs)for(let v of V.vs){let z=A.enc(pairs.map(([i,j])=>u[i]*v[j]+(i!==j?u[j]*v[i]:0)));if(z)products.add(z)}
function bfs(seeds){let D=Array(A.N).fill(-1),Q=[];for(let s of seeds){D[s]=0;Q.push(s)}for(let i=0;i<Q.length;i++)for(let b of products){let z=A.add(Q[i],b);if(D[z]<0){D[z]=D[Q[i]]+1;Q.push(z)}}return D}
let D=bfs([0]);
const evalQ=(q,v)=>mod(q.reduce((s,c,i)=>s+c*v[pairs[i][0]]*v[pairs[i][1]],0));
function restriction(q,B){let out=[];for(let i=0;i<B.length;i++)for(let j=i;j<B.length;j++){let v=evalQ(q,B[i]);out.push(i===j?v:mod(evalQ(q,B[i].map((x,k)=>x+B[j][k]))-v-evalQ(q,B[j])))}return out}
let charts=[];for(let mask=0;mask<2**n;mask++){let piv=[],rest=[];for(let i=0;i<n;i++)((mask>>i&1)?piv:rest).push(i);let k=piv.length;
for(let s=0;s<m**(k*rest.length);s++){let v=s,B=piv.map(i=>Array.from({length:n},(_,j)=>+(j===i)));for(let j of rest)for(let i=0;i<k;i++){B[i][j]=v%m;v=Math.floor(v/m)}let E=env(m,k*(k+1)/2);charts.push({k,B,E,tab:A.vs.map(q=>E.enc(restriction(q,B)))})}}
for(let q=0;q<A.N;q++){let w=0;for(let c of charts)if(c.tab[q]===0)w=Math.max(w,c.k);ck(D[q]===n-w,"productMinimum")}
for(let t=0;t<20;t++){
let rel=Array.from({length:1+rnd(2)},()=>rnd(A.N)),J=new Set([0]);for(let g of rel){let old=[...J],s=0;for(let k=1;k<m;k++){s=A.add(s,g);for(let x of old)J.add(A.add(x,s))}}
let Q=bfs(J);
let images=charts.map(c=>new Set([...J].map(j=>c.tab[j])));
for(let q=0;q<A.N;q++){let w=0;for(let i=0;i<charts.length;i++)if(images[i].has(charts[i].tab[q]))w=Math.max(w,charts[i].k);ck(Q[q]===n-w,"quotient");ck(Q[q]===Math.min(...[...J].map(j=>D[A.add(q,j)])),"restriction")}
}
if(h===2&&n===2){let q=A.enc([1,0,p]);ck(D[q]===2,"precision")}
}
for(let [p,h,n] of [[2,1,3],[3,1,3],[2,2,2],[3,2,2]])model(p,h,n);
ck([0,2].every(x=>x*x%4===0)&&![0,2].includes(1),"pointTrap");
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"all quadratic forms in 3 variables over F2,F3, in 2 variables over Z/4,Z/9; shortest product sums vs all free direct-summand charts; 80 sampled homogeneous quadratic relation modules, all targets; precision and pointwise trap controls"}
}
function verifyShared(){
const C={common:0,single:0,span:0};const ck=(v,k)=>{if(!v)throw Error(k);C[k]++};let V=Array.from({length:8},(_,x)=>Array.from({length:3},(_,j)=>(x>>j)&1)),pairs=[[0,0],[0,1],[0,2],[1,1],[1,2],[2,2]],prod=new Set();
for(let a of V)for(let b of V){let q=pairs.reduce((s,[i,j],k)=>s|(((a[i]*b[j]+(i===j?0:a[j]*b[i]))%2)<<k),0);if(q)prod.add(q)}
let G=[];for(let q of prod)G.push(q,q<<6,q|(q<<6));let D=Array(4096).fill(-1),Q=[0];D[0]=0;for(let i=0;i<Q.length;i++)for(let g of G){let t=Q[i]^g;if(D[t]<0){D[t]=D[Q[i]]+1;Q.push(t)}}
let spaces=new Map();for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++){let S=new Set([0,a,b,c,a^b,a^c,b^c,a^b^c]);spaces.set([...S].sort((a,b)=>a-b).join(","),S)}
let evalQ=(q,v)=>pairs.reduce((s,[i,j],k)=>s^(((q>>k)&1)*V[v][i]*V[v][j]),0);
for(let a=0;a<64;a++)for(let b=0;b<64;b++){let w=0;for(let S of spaces.values())if([...S].every(v=>!evalQ(a,v)&&!evalQ(b,v)))w=Math.max(w,Math.log2(S.size));let c=3-w,r=D[a|(b<<6)],d=(!a&&!b)?0:(!a||!b||a===b)?1:2;ck(r>=c&&r<=3*c-c*(c-1)/2,"common");ck(r>=D[a]&&r>=D[b<<6]&&r<=D[a]+D[b<<6],"single");ck(r>=d,"span")}
return{counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"all 4096 pairs of ternary quadratic forms over F2, shortest shared product BFS vs all common zero subspaces, separate and output-span bounds"}
}
function certificate(){const first=verify(),second=verifyShared();return {first,second,total:first.total+second.total}}

console.log(JSON.stringify(certificate(),null,2));
