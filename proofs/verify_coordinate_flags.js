// Node.js: exact finite controls for formal quadratic maps.
function verify(){
const C={existence:0,filtration:0,weights:0,obstruction:0,adapted:0,affine:0};const ck=(v,k)=>{if(!v)throw Error(k);C[k]++};
let seed=631219;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>9)%n}
for(const [p,d,cases] of [[2,2,1024],[3,2,100],[2,3,60]]){
const mod=x=>(x%p+p)%p,N=p**d,zero=Array(d).fill(0),vec=k=>Array.from({length:d},()=>{let v=k%p;k=Math.floor(k/p);return v}),enc=v=>v.reduceRight((s,x)=>s*p+x,0),all=Array.from({length:N},(_,k)=>vec(k)),dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0)),rv=(a,A)=>Array.from({length:d},(_,j)=>mod(a.reduce((s,x,i)=>s+x*A[i][j],0))),plus=(a,b,k=1)=>a.map((x,i)=>mod(x+k*b[i])),eq=(A,B)=>A.size===B.size&&[...A].every(x=>B.has(x)),S0=()=>new Set([0]);
function extend(S,v){let R=new Set(S);for(let x of S)for(let k=1;k<p;k++)R.add(enc(plus(vec(x),v,k)));return R}
function span(rows){let S=S0();for(let r of rows)if(!S.has(enc(r)))S=extend(S,r);return S}
function fullBases(B,S,ans){if(B.length===d){ans.push(B);return}for(let v of all)if(!S.has(enc(v)))fullBases(B.concat([v]),extend(S,v),ans)}
let GL=[];fullBases([],S0(),GL);
const pairs=[];for(let i=0;i<d;i++)for(let j=i;j<d;j++)pairs.push([i,j]);
function transform(B,C){let inv=Array.from({length:d},(_,j)=>all.find(x=>B.every((r,i)=>dot(r,x)===(i===j?1:0))));
let out=pairs.map(()=>zero.slice());
for(let k=0;k<pairs.length;k++){let [i,j]=pairs[k];for(let l=0;l<pairs.length;l++){let [u,v]=pairs[l],a=mod(inv[u][i]*inv[v][j]+(u===v?0:inv[v][i]*inv[u][j]));out[l]=plus(out[l],C[k],a)}}
return {out,inv}}
function transformed(A,C,B){let {out,inv}=transform(B,C);return B.map(l=>({linear:inv.map(x=>dot(rv(l,A),x)),quad:out.map(x=>dot(l,x))}))}
const cap=2**(d-1);
function minWeights(F){let a=Array(d).fill(1);for(let k=0;k<30;k++){let b=a.slice();for(let j=0;j<d;j++){F[j].linear.forEach((u,i)=>{if(u)b[j]=Math.max(b[j],a[i])});F[j].quad.forEach((u,i)=>{if(u)b[j]=Math.max(b[j],a[pairs[i][0]]+a[pairs[i][1]])})}if(b.some(x=>x>cap))return null;if(a.every((x,i)=>x===b[i]))return a;a=b}throw Error("weight iteration")}
function stable(A,R){while(true){let S=new Set([...R].filter(l=>R.has(enc(rv(vec(l),A)))));if(eq(S,R))return R;R=S}}
for(let n=0;n<cases;n++){
let A=Array.from({length:d},(_,i)=>vec(p===2&&d===2?((n>>(2*i))&3):rnd(N)));
let coeff=pairs.map((_,k)=>vec(p===2&&d===2?((n>>(4+2*k))&3):rnd(N)));
let expected=Array.from({length:cap+1},S0),feasible=false;
for(let B of GL){let a=minWeights(transformed(A,coeff,B));if(!a)continue;feasible=true;for(let t=1;t<=cap;t++)for(let j=0;j<d;j++)if(a[j]<=t)expected[t]=extend(expected[t],B[j])}
let prev=S0(),B=[],weights=[],actual=[prev];
for(let t=1;t<=cap;t++){
let ext=B.slice(),S=span(ext);for(let v of all)if(!S.has(enc(v))){ext.push(v);S=extend(S,v)}
let w=weights.concat(Array(d-B.length).fill(t+1)),{out}=transform(ext,coeff);
let forbidden=out.filter((_,k)=>w[pairs[k][0]]+w[pairs[k][1]]>t);
let R=stable(A,new Set(all.filter(l=>forbidden.every(v=>dot(l,v)===0)).map(enc)));
ck([...prev].every(x=>R.has(x)),"filtration");
let X=span(B);for(let l of R)if(!X.has(l)){B.push(vec(l));weights.push(t);X=extend(X,vec(l))}
ck(eq(X,R),"adapted");actual.push(R);prev=R
}
ck((prev.size===N)===feasible,"existence");
if(feasible){for(let t=1;t<=cap;t++)ck(eq(actual[t],expected[t]),"weights");ck(minWeights(transformed(A,coeff,B)).every((w,j)=>w===weights[j]),"adapted")}
else ck(prev.size<N,"obstruction");
}
}
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),scope:"1024 exhaustive F2 quadratic maps d=2 (linear plus quadratic parts); 100 sampled F3 d=2, 60 sampled F2 d=3; all invertible linear bases independently compared; formal polynomial coefficients"}
}
console.log(JSON.stringify(verify(),null,2));
