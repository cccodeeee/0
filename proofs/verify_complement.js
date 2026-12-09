const counts={decomposition:0,unit:0,bound:0,negative:0};const ck=(v,k)=>{if(!v)throw Error(k);counts[k]++};
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],sum=([a,b],[c,d])=>[a+c,b+d],sc=([a,b],n)=>[a*n,b*n],eq=([a,b],[c,d])=>a===c&&b===d;
function vg([a,b],[x,y]){if(!a&&!b)return Infinity;let k=0,p=x*x+y*y;while(true){let c=a*x+b*y,d=b*x-a*y;if(c%p||d%p)return k;[a,b]=[c/p,d/p];k++}}
let a=[1n,0n],b=[1n,0n],c=[1n,0n],d=[1n,0n],delta=[1n,2n],gamma=[2n,3n],max13=0,deep5=0;
for(let n=0;n<=512;n++){if(n%4===0){let t=BigInt(n),u=[t+2n*(a[0]+b[0])+4n*(c[0]+d[0]),0n],g5=sum([t,0n],sum(sc(b,2n),sc(d,4n))),h5=sum(sc(a,2n),sc(c,4n)),g13=sum([t,0n],sum(sc(b,2n),sc(c,4n))),h13=sum(sc(a,2n),sc(d,4n));ck(eq(sum(g5,h5),u),"decomposition");ck(eq(sum(g13,h13),u),"decomposition");ck(vg(h5,delta)===n,"unit");ck(vg(h13,gamma)===n,"unit");
if(n>=8){let v=vg(g13,gamma),w=vg(g5,delta),j=0;while(13n**BigInt(2*j)<=169n*65n**t)j++;ck(v<=n,"bound");ck((v===n)===(u[0]===0n),"bound");ck(v<j||v===n,"bound");if(w>=n&&u[0]!==0n){ck(5n**(2n*t)*13n**BigInt(2*v)<169n*65n**t,"bound");deep5++}if(u[0]===0n)ck(w===n,"bound");max13=Math.max(v,max13)}}
a=mul(a,[-4n,7n]);b=mul(b,[-4n,-7n]);c=mul(c,[8n,1n]);d=mul(d,[8n,-1n]);}
for(let n=1;n<=20;n++){let t=BigInt(n),h=[13n**t,0n],g=[-(13n**t),0n];ck(vg(h,gamma)===n&&vg(g,gamma)===n&&eq(sum(h,g),[0n,0n]),"negative")}
console.log(JSON.stringify({counts,total:Object.values(counts).reduce((a,b)=>a+b,0),max13,deep5,scope:"finite controls; exact boundary equality remains possible abstractly; no Skolem solution claimed"},null,2));
