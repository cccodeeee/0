// Node.js; exact small finite module controls.
function verify(){
let C={closure:0,length:0,annihilator:0,minimal:0,depth:0,plateau:0},maxSteps={};
function ck(v,k){if(!v)throw Error(k);C[k]++}
for(const m of [2,4,8]){
const p=2,k=Math.log2(m),mod=x=>(x%m+m)%m,enc=(a,b)=>a+m*b,dec=x=>[x%m,Math.floor(x/m)],add=(x,y)=>{let [a,b]=dec(x),[c,d]=dec(y);return enc(mod(a+c),mod(b+d))},scale=(x,n)=>{let [a,b]=dec(x);return enc(mod(n*a),mod(n*b))},rv=(x,[a,b,c,d])=>{let [u,v]=dec(x);return enc(mod(u*a+v*c),mod(u*b+v*d))},mul=([a,b,c,d],[e,f,g,h])=>[mod(a*e+b*g),mod(a*f+b*h),mod(c*e+d*g),mod(c*f+d*h)],sub=(A,B)=>A.map((a,i)=>mod(a-B[i])),all=Array.from({length:m*m},(_,i)=>i);
const span=S=>{let R=new Set([0]);for(let x of S){if(R.has(x))continue;const old=[...R];for(let j=1;j<m;j++)for(let y of old)R.add(add(y,scale(x,j)))}return R};
const equal=(A,B)=>A.size===B.size&&[...A].every(x=>B.has(x));
const close=(S,ops)=>span([...S,...[...S].flatMap(x=>ops.map(A=>rv(x,A)))]);
const orbit=(S,ops)=>{let seen=new Set(S),q=[...seen];for(let j=0;j<q.length;j++)for(let A of ops){let y=rv(q[j],A);if(!seen.has(y)){seen.add(y);q.push(y)}}return seen};
const dot=(x,y)=>{let[a,b]=dec(x),[c,d]=dec(y);return mod(a*c+b*d)};
const ann=S=>new Set(all.filter(y=>[...S].every(x=>dot(x,y)===0)));
const mat=x=>Array.from({length:4},()=>{let y=x%m;x=Math.floor(x/m);return y});
let seed=1234567;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>12};
const cases=m===2?4096:m===4?512:192;
for(let c=0;c<cases;c++){
let ops=m===2?[mat(c%16),mat(Math.floor(c/16)%16),mat(Math.floor(c/256))]:Array.from({length:3},()=>mat(rnd()%(m**4)));
let L=m===2?[1]:[rnd()%(m*m),rnd()%(m*m)];
let Ds=[];for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)Ds.push(sub(mul(ops[a],ops[b]),mul(ops[b],ops[a])));
let W=span(L),T=new Set([0]),s=0,initial=Math.log2(W.size);
while(true){let W1=close(W,ops),T1=span([...close(T,ops),...[...W].flatMap(x=>Ds.map(D=>rv(x,D)))]);if(equal(W,W1)&&equal(T,T1))break;W=W1;T=T1;s++;if(s>4*k)throw Error("loop")}
maxSteps[m]=Math.max(maxSteps[m]||0,s);
ck(s<=4*k-initial,"length");
let OW=orbit(L,ops),OT=orbit([...OW].flatMap(x=>Ds.map(D=>rv(x,D))),ops);
ck(equal(W,span(OW))&&equal(T,span(OT))&&[...T].every(x=>W.has(x)),"closure");
let A=span([m===2?(c%4):rnd()%(m*m)]),M=span([...A,...T]),P=span([...A,...[...T].map(x=>scale(x,p))]);
let mu=Math.log2(M.size/P.size);
let min=[...T].every(x=>A.has(x))?0:all.some(y=>{let R=span([...A,y]);return [...T].every(x=>R.has(x))})?1:2;
ck(mu===min,"minimal");
ck(equal(ann(ann(T)),T)&&([...ann(A)].every(x=>ann(T).has(x))===[...T].every(x=>A.has(x))),"annihilator");
for(let h=1;h<=k;h++){let q=2**h;ck([...T].every(x=>dec(x).every(a=>a%q===0))===[...OT].every(x=>dec(x).every(a=>a%q===0)),"depth")}
}
if(m===4){let A=span([enc(2,0),enc(0,1)]),W=close(A,[[0,1,1,0]]);ck(A.size===8&&W.size===16,"plateau")}
}
return {counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),maxSteps,scope:"4096 exhaustive triples over F2, 512 deterministic sampled triples over Z/4, 192 over Z/8; dimension 2; finite tests only"}
}
console.log(JSON.stringify(verify(),null,2));
