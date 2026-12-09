// Exact finite controls; analytical proof in 00.md / cancellation audit.
const counts={lattice:0,witness:0,orbit:0,block:0};
const ck=(ok,k)=>{if(!ok)throw Error(k);counts[k]++};
const seen=new Map();
for(let i=0;i<=8;i++)for(let j=0;j<=8;j++)for(let k=0;k<=8;k++)for(let l=0;l<=8;l++){
 const h=Math.min(i,j),a=[i-h,j-h,k+h,l+h],key=[i+k,j+l,i+l,j+k].join(","),s=a.join(",");
 ck(!seen.has(key)||seen.get(key)===s,"lattice");seen.set(key,s);
}
for(let t=-200;t<=200;t++){
 let T=6n*BigInt(t),X=4n*BigInt(t),Y=BigInt(t),Z=-2n*BigInt(t),W=Z;
 ck(X*Y===Z*W,"witness");ck(T+2n*Y+4n*W===0n,"witness");ck(T+2n*Y+4n*Z===0n,"witness");ck(T+2n*X+2n*Y+4n*Z+4n*W===0n,"witness");
}
const m=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
let a=[1n,0n],b=[1n,0n],c=[1n,0n],d=[1n,0n];
for(let n=0;n<=128;n++){
 ck(eq(m(a,b),m(c,d)),"orbit");a=m(a,[-4n,7n]);b=m(b,[-4n,-7n]);c=m(c,[8n,1n]);d=m(d,[8n,-1n]);
}
let roots=[[-4n,7n],[-4n,-7n],[8n,1n],[8n,-1n]],det=[1n,0n];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)det=m(det,[roots[j][0]-roots[i][0],roots[j][1]-roots[i][1]]);
ck(det[0]!==0n||det[1]!==0n,"block");
console.log(JSON.stringify({counts,total:Object.values(counts).reduce((a,b)=>a+b,0),distinctNormalMonomials:seen.size,det:det.map(String),scope:"finite exact controls only"},null,2));
