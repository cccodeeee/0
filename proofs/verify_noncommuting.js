// Run with Node.js. Exact finite-field controls; no approximation.
const counts={central:0,intertwine:0,square:0,block:0,rank:0,quotient:0,words:0,three:0,algebra:0,kernel:0,ordered:0};
function ck(ok,k){if(!ok)throw Error(k);counts[k]++}
for(const p of [2,3,5]){
const m=x=>(x%p+p)%p,I=[1,0,0,1],Z=[0,0,0,0],eq=(a,b)=>a.every((x,j)=>x===b[j]),add=(a,b)=>a.map((x,j)=>m(x+b[j])),sub=(a,b)=>a.map((x,j)=>m(x-b[j])),mul=([a,b,c,d],[e,f,g,h])=>[m(a*e+b*g),m(a*f+b*h),m(c*e+d*g),m(c*f+d*h)],rank=a=>eq(a,Z)?0:m(a[0]*a[3]-a[1]*a[2])?2:1,rv=(l,a)=>[m(l[0]*a[0]+l[1]*a[2]),m(l[0]*a[1]+l[1]*a[3])],rz=l=>l.every(x=>x===0);
const rowrank=rows=>{let a=rows.map(x=>x.slice()),r=0;for(let j=0;j<4;j++){let i=a.findIndex((x,k)=>k>=r&&x[j]!==0);if(i<0)continue;[a[i],a[r]]=[a[r],a[i]];let inv=1;while(m(inv*a[r][j])!==1)inv++;a[r]=a[r].map(x=>m(x*inv));for(let k=r+1;k<a.length;k++){let v=a[k][j];a[k]=a[k].map((x,l)=>m(x-v*a[r][l]));}r++}return r};
const ids=[];for(let j=0;j<p**4;j++){let x=j,a=Array.from({length:4},()=>{let v=x%p;x=Math.floor(x/p);return v});if(eq(mul(a,a),a))ids.push(a)}
for(const P of ids)for(const Q of ids){
 const R=sub(I,P),S=sub(I,Q),D=sub(mul(P,Q),mul(Q,P)),C=mul(sub(P,Q),sub(P,Q)),K=sub(I,C),B=mul(mul(P,Q),R),E=mul(mul(R,Q),P);
 ck(eq(mul(C,P),mul(P,C))&&eq(mul(C,Q),mul(Q,C)),"central");
 ck(eq(mul(P,D),mul(D,R))&&eq(mul(Q,D),mul(D,S))&&eq(mul(D,P),mul(R,D))&&eq(mul(D,Q),mul(S,D)),"intertwine");
 ck(eq(mul(D,D),mul(C,sub(C,I))),"square");
 ck(eq(Q,add(add(mul(K,P),mul(C,R)),add(B,E)))&&eq(mul(B,E),mul(mul(C,K),P))&&eq(mul(E,B),mul(mul(C,K),R))&&eq(mul(B,B),Z)&&eq(mul(E,E),Z),"block");
 ck(rank(D)===rank(B)+rank(E),"rank");
 let contexts=[I],front=[I];
 for(let n=1;n<=4;n++){front=front.flatMap(w=>[mul(w,P),mul(w,Q)]);contexts.push(...front)}
 for(let x=0;x<p;x++)for(let y=0;y<p;y++){
  const l=[x,y];ck(rz(rv(l,D))===contexts.every(w=>rz(rv(l,mul(w,D)))),"quotient")
 }
 let W=mul(P,Q),V=W;
 for(let k=1;k<=8;k++){ck(eq(W,V),"words");W=mul(W,mul(P,Q));V=mul(K,V)}
 let gen=[I,P,Q,mul(P,Q)],basis=gen.concat(gen.map(a=>mul(C,a))),r=rowrank(basis);
 for(let a of basis)for(let b of [P,Q])ck(rowrank(basis.concat([mul(a,b)]))===r,"algebra");
 for(let x=0;x<p;x++)for(let y=0;y<p;y++){let v=[x,0,y,0];if(eq(mul(D,v),Z))ck(eq(mul(D,mul(P,v)),Z)&&eq(mul(D,mul(Q,v)),Z),"kernel")}
 let W2=mul(mul(Q,P),mul(Q,P)),V2=mul(mul(P,Q),mul(P,Q));ck(eq(sub(W2,V2),mul(K,sub(mul(Q,P),mul(P,Q)))),"ordered");
}
}
const mm=(a,b)=>a.map(row=>b[0].map((_,j)=>row.reduce((s,x,k)=>s+x*b[k][j],0)));
const P=[[1,0,0],[0,0,0],[0,0,0]],Q=[[1,1,0],[0,0,0],[0,0,0]],R=[[0,0,0],[0,0,0],[1,0,1]],L=[[0,0,1]];
const D=mm(P,Q).map((row,i)=>row.map((x,j)=>x-mm(Q,P)[i][j]));
ck([P,Q,R].every(a=>JSON.stringify(mm(a,a))===JSON.stringify(a)),"three");
ck(mm(L,D)[0].every(x=>x===0)&&JSON.stringify(mm(mm(L,R),D))==="[[0,1,0]]","three");
console.log(JSON.stringify({counts,total:Object.values(counts).reduce((a,b)=>a+b,0),scope:"all 2x2 idempotents over F2,F3,F5; finite controls only; third-projector counterexample over Z"},null,2));
