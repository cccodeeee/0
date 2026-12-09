// Exact finite controls, Node.js.
function verify(){
const C={prefix:0,pair:0,stop:0,prune:0,compression:0,decode:0,examples:0};
function ck(v,k){if(!v)throw Error(k);C[k]++}
let seed=874201;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n}
function run(m,d,delta,M,F,J,L){
const q=d.length,mod=x=>(x%m+m)%m,zero=n=>Array(n).fill(0),key=x=>x.join(","),eq=(a,b)=>a.size===b.size&&[...a.keys()].every(x=>b.has(x)),add=(a,b)=>a.map((x,i)=>mod(x+b[i])),sc=(a,k)=>a.map(x=>mod(x*k)),sub=(a,b)=>add(a,sc(b,-1)),rv=(a,B)=>B[0].map((_,j)=>mod(a.reduce((s,x,i)=>s+x*B[i][j],0)));
function span(S,n){let R=new Map([[key(zero(n)),zero(n)]]);for(const x of S){if(R.has(key(x)))continue;const old=[...R.values()];for(let k=1;k<m;k++)for(const y of old){let z=add(y,sc(x,k));R.set(key(z),z)}}return R}
const pk=(a,b)=>a*q+b,states=Array.from({length:q*q},(_,k)=>[Math.floor(k/q),k%q]),ok=new Set(states.filter(([a,b])=>F[a]&&F[b]).map(([a,b])=>pk(a,b)));
let change=true;while(change){change=false;for(const [a,b] of states)if(!ok.has(pk(a,b)))for(let c=0;c<2;c++)if(delta[a][c]>=0&&delta[b][c]>=0&&ok.has(pk(delta[a][c],delta[b][c]))){ok.add(pk(a,b));change=true;break}}
function seedPairs(W,emit){for(let a=0;a<q;a++){let b=delta[a][0],c=delta[a][1];if(b<0||c<0)continue;let u=delta[b][1],v=delta[c][0];if(u<0||v<0)continue;for(const w of W[a].values())emit(u,v,rv(rv(w,M[a][0]),M[b][1]),rv(rv(w,M[a][1]),M[c][0]))}}
function rawOrbit(){
let W=d.map(()=>new Map()),queue=[];
function put(a,x){let k=key(x);if(!W[a].has(k)){W[a].set(k,x);queue.push([a,x])}}
for(const l of L)put(0,l);for(let j=0;j<queue.length;j++){let[a,x]=queue[j];for(let c=0;c<2;c++)if(delta[a][c]>=0)put(delta[a][c],rv(x,M[a][c]))}
let P=states.map(()=>new Map()),Q=[];
function push(a,b,x,y){let z=x.concat(y),k=key(z),R=P[pk(a,b)];if(!R.has(k)){R.set(k,z);Q.push([a,b,x,y])}}
seedPairs(W,push);
for(let j=0;j<Q.length;j++){let[a,b,x,y]=Q[j];for(let c=0;c<2;c++)if(delta[a][c]>=0&&delta[b][c]>=0)push(delta[a][c],delta[b][c],rv(x,M[a][c]),rv(y,M[b][c]))}
let rows=[];for(const[a,b,x,y]of Q)if(F[a]&&F[b])rows.push(sub(rv(x,J[a]),rv(y,J[b])));
return{W,T:span(rows,2)}
}
function closure(pruned,compressed){
let pairs=states.filter(([a,b])=>!compressed||a<=b),len=(a,b)=>compressed&&a===b?d[a]:d[a]+d[b],W=d.map((n,a)=>span(a===0?L:[],n)),P=new Map(pairs.map(([a,b])=>[pk(a,b),span([],len(a,b))])),steps=0;
const D=d.reduce((x,y)=>x+y,0),initial=Math.round(Math.log2(W[0].size)),cap=Math.log2(m)*(compressed?(q+1)*D:(2*q+1)*D);
while(true){
let wnew=W.map(R=>[...R.values()]),pnew=new Map([...P].map(([k,R])=>[k,[...R.values()]]));
function emit(a,b,x,y){if(pruned&&!ok.has(pk(a,b)))return;if(compressed&&a>b){[a,b]=[b,a];[x,y]=[sc(y,-1),sc(x,-1)]}pnew.get(pk(a,b)).push(compressed&&a===b?sub(x,y):x.concat(y))}
for(let a=0;a<q;a++)for(let c=0;c<2;c++)if(delta[a][c]>=0)for(const w of W[a].values())wnew[delta[a][c]].push(rv(w,M[a][c]));
seedPairs(W,emit);
for(const[a,b]of pairs)for(const z of P.get(pk(a,b)).values())for(let c=0;c<2;c++){let u=delta[a][c],v=delta[b][c];if(u<0||v<0)continue;let x=z.slice(0,d[a]),y=compressed&&a===b?zero(d[b]):z.slice(d[a]);emit(u,v,rv(x,M[a][c]),rv(y,M[b][c]))}
let W1=wnew.map((x,a)=>span(x,d[a])),P1=new Map(pairs.map(([a,b])=>[pk(a,b),span(pnew.get(pk(a,b)),len(a,b))]));
if(W.every((R,a)=>eq(R,W1[a]))&&[...P].every(([k,R])=>eq(R,P1.get(k))))break;
W=W1;P=P1;steps++;if(steps>cap)throw Error("bound")
}
let rows=[];for(const[a,b]of pairs)if(F[a]&&F[b])for(const z of P.get(pk(a,b)).values())rows.push(sub(rv(z.slice(0,d[a]),J[a]),rv(compressed&&a===b?zero(d[b]):z.slice(d[a]),J[b])));
return{W,T:span(rows,2),steps,bound:cap-initial}
}
let R=rawOrbit(),A=closure(false,false),B=closure(true,false),H=closure(true,true);
ck(A.W.every((x,a)=>eq(x,span([...R.W[a].values()],d[a]))),"prefix");
ck(eq(A.T,R.T),"pair");ck(eq(B.T,A.T),"prune");ck(eq(H.T,A.T),"compression");ck([A,B,H].every(x=>x.steps<=x.bound),"stop");
let all=Array.from({length:m*m},(_,j)=>[j%m,Math.floor(j/m)]),a=all[rnd(all.length)],AA=span([a],2),AT=span([...AA.values(),...H.T.values()],2),APT=span([...AA.values(),...[...H.T.values()].map(x=>sc(x,2))],2);
let mu=Math.round(Math.log2(AT.size/APT.size)),min=[...H.T.keys()].every(x=>AA.has(x))?0:all.some(x=>{let B=span([a,x],2);return [...H.T.keys()].every(y=>B.has(y))})?1:2;
ck(mu===min,"decode");
}
for(let n=0;n<625;n++){let v=n,d=[1,1],delta=[[],[]],M=[[],[]];for(let a=0;a<2;a++)for(let c=0;c<2;c++){let e=v%5;v=Math.floor(v/5);delta[a][c]=e===0?-1:Math.floor((e-1)/2);M[a][c]=[[(e-1)&1]]}
for(let f=1;f<4;f++)run(2,d,delta,M,[f&1,f&2],[[[1,0]],[[0,1]]],[[1]])}
for(const m of [2,4,8])for(let n=0;n<(m===8?48:144);n++){let d=[1,2,1],delta=d.map(()=>[rnd(4)-1,rnd(4)-1]),M=d.map((u,a)=>delta[a].map(v=>Array.from({length:u},()=>Array.from({length:v<0?1:d[v]},()=>rnd(m))))),F=d.map(()=>rnd(2)),J=d.map(u=>Array.from({length:u},()=>[rnd(m),rnd(m)]));run(m,d,delta,M,F,J,[[1]])}
const words=["abc","cba"],swap=(s,i)=>s.slice(0,i)+s[i+1]+s[i]+s.slice(i+2);
ck(words.every(w=>[0,1].every(i=>!words.includes(swap(w,i)))),"examples");
ck(words[0].split("").sort().join("")===words[1].split("").sort().join("")&&1!==2,"examples");
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),cases:2211,scope:"1875 exhaustive scalar two-state binary models over F2 (625 transitions x 3 accept sets); 336 deterministic sampled typed three-state models over Z/2,4,8; accepted adjacent swap only"}
}
console.log(JSON.stringify(verify(),null,2));
