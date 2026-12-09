const C={nineGrid:0,scalar:0,duality:0,associativity:0,phase:0,gram:0};
const ck=(a,k)=>{if(!a)throw Error(k);C[k]++};
const mask=511, comp=a=>mask^a;
function mul(x,y){let a=x%3,b=Math.floor(x/3),c=y%3,d=Math.floor(y/3);return ((a*c-b*d)%3+3)%3+3*((a*d+b*c)%3)}
function prod(A,B){let z=0;for(let x=0;x<9;x++)if(A&(1<<x))for(let y=0;y<9;y++)if(B&(1<<y))z|=1<<mul(x,y);return z}
const star=(A,B)=>comp(prod(comp(A),comp(B)));
const Z=[0,1,1|8|64], all=Z.map(comp), subfield=1|2|4,table=[];
for(let i=0;i<3;i++){let row=[];for(let j=0;j<3;j++){let count=0;for(let x=0;x<=mask;x++){
const X=comp(x);let expected;if(j===0)expected=i===0;else if(i===0)expected=X===0;else if(j===1)expected=i===1&&X!==0;else if(i===1)expected=X===1;else expected=(X&~subfield)===0&&(X&6)!==0;
ck((star(all[j],x)===all[i])===expected,"nineGrid");if(expected)count++;
}row.push(count)}table.push(row)}
for(let a=0;a<9;a++)for(let b=0;b<9;b++)ck(star(comp(1<<a),comp(1<<b))===comp(1<<mul(a,b)),"scalar");
for(let a=0;a<=mask;a++)for(let b=0;b<=mask;b++)ck(comp(star(a,b))===prod(comp(a),comp(b)),"duality");
const m3=7,p3=(a,b)=>{let x=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if((a&(1<<i))&&(b&(1<<j)))x|=1<<((i*j)%3);return x};const s3=(a,b)=>m3^p3(m3^a,m3^b);
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++)ck(s3(s3(a,b),c)===s3(a,s3(b,c)),"associativity");
for(let a=-64;a<=64;a++)for(let b=-64;b<=64;b++)ck(((a+b===0)&&(a-b===0))===(a===0&&b===0),"phase");
for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++)for(let c=-4;c<=4;c++)for(let d=-4;d<=4;d++){let det=(a*d-b*c)**2;if(!det)continue;let g=a*a+c*c,h=a*b+c*d,j=b*b+d*d,S=g+j,x=S*g-det,y=S*h,z=S*j-det;ck(x>=0&&z>=0&&x*z-y*y>=0,"gram")}
console.log(JSON.stringify({counts:C,total:Object.values(C).reduce((a,b)=>a+b,0),table,order:"A_A,A_M,A_G",scope:"finite controls only"},null,2));