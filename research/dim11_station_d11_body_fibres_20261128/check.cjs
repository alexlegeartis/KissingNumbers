
function decode64(x){
 const A="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
 let acc=0,q=0,k=0,y=new Uint8Array(x.length);
 for(const c of x){const a=A.indexOf(c);if(a<0)continue;acc=((acc<<6)|a);q+=6;if(q>=8){q-=8;y[k++]=(acc>>q)&255;}}
 return y.slice(0,k);
}function inflate(a,size){
let p=0,B=0,W=0;
function bits(n){while(W<n){if(p===a.length)throw Error("eof");B|=a[p++]<<W;W+=8;}let x=B&((1<<n)-1);B>>>=n;W-=n;return x}
function code(l){let ct=new Uint16Array(16),nx=new Uint16Array(16),max=Math.max(...l);for(let n of l)if(n)ct[n]++;for(let i=1;i<=max;i++)nx[i]=(nx[i-1]+ct[i-1])<<1;let out=new Int32Array(1<<max);
for(let i=0;i<l.length;i++){let n=l[i];if(!n)continue;let c=nx[n]++,r=0;for(let j=0;j<n;j++){r=(r<<1)|(c&1);c>>=1;}for(let j=r;j<out.length;j+=1<<n)out[j]=i*16+n;}return [out,max]}
function get(d){let [t,n]=d;if(W<n&&p<a.length){B|=a[p++]<<W;W+=8;if(W<n&&p<a.length){B|=a[p++]<<W;W+=8}}let c=t[B&((1<<n)-1)];if(!(c&15)||(c&15)>W)throw Error("code");B>>>=c&15;W-=c&15;return c>>4}
let f=0,j=0,out=new Uint8Array(size),LL=Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8),DD=Array(32).fill(5);
let lbase=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],lex=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0];
let dbase=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],dex=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
while(!f){f=bits(1);let typ=bits(2);if(!typ){bits(W%8);let n=bits(16),k=bits(16);if((n^k)!==65535)throw Error("stored");while(n--)out[j++]=bits(8);continue}let ld,dd;
if(typ===1){ld=code(LL);dd=code(DD)}else if(typ===2){let nl=bits(5)+257,nd=bits(5)+1,nc=bits(4)+4;let cc=Array(19).fill(0),ix=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];for(let i=0;i<nc;i++)cc[ix[i]]=bits(3);
let cd=code(cc),all=[];while(all.length<nl+nd){let z=get(cd);if(z<16)all.push(z);else{let q=z===16?bits(2)+3:z===17?bits(3)+3:bits(7)+11,x=z===16?all[all.length-1]:0;while(q--)all.push(x);}}ld=code(all.slice(0,nl));dd=code(all.slice(nl))}
else throw Error("typ");
for(;;){let z=get(ld);if(z<256){out[j++]=z;continue}if(z===256)break;let l=lbase[z-257]+bits(lex[z-257]),d0=get(dd),d=dbase[d0]+bits(dex[d0]);while(l--) {out[j]=out[j-d];j++;}}
}if(j!==size)throw Error("bad inflate size "+j+" expected "+size);return out;
}
function npz(b64){
let a=decode64(b64),v=new DataView(a.buffer),dest={};let end=a.length-22;while(end>=0&&v.getUint32(end,true)!==0x06054b50)end--;let p=v.getUint32(end+16,true);
for(let count=v.getUint16(end+10,true);count--;){if(v.getUint32(p,true)!==0x02014b50)throw Error("bad cd");let l=v.getUint16(p+28,true),e=v.getUint16(p+30,true),c=v.getUint16(p+32,true),off=v.getUint32(p+42,true);let s=String.fromCharCode(...a.subarray(p+46,p+46+l));let len=v.getUint32(p+20,true),size=v.getUint32(p+24,true),start=off+30+v.getUint16(off+26,true)+v.getUint16(off+28,true);
let raw=v.getUint16(p+10,true)===0?a.slice(start,start+len):inflate(a.subarray(start,start+len),size);let n=new DataView(raw.buffer),wide=raw[6]!==1?4:2,hl=wide===2?n.getUint16(8,true):n.getUint32(8,true),head=String.fromCharCode(...raw.subarray(8+wide,8+wide+hl));if(!head.match(/'descr': '[<|=][iu](\d+)'/)){p+=46+l+e+c;continue;}let shape=head.match(/'shape': \(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number),sz=Number(head.match(/'descr': '[<|=][iu](\d+)'/)[1]),data=[];
for(let j=8+wide+hl;j<raw.length;j+=sz){let x=sz===8?Number(n.getBigInt64(j,true)):sz===4?n.getInt32(j,true):sz===2?n.getInt16(j,true):n.getInt8(j);if(!Number.isSafeInteger(x))throw Error("non-safe");data.push(x);}
if(shape.reduce((x,y)=>x*y,1)!==data.length)throw Error("bad width");dest[s.replace(/\.npy$/,"")]={shape,data};p+=46+l+e+c;
}return dest;
}

function mix138(){
 const s=arguments[0],V=Array.from({length:3},(_,i)=>Array.from({length:604},(_,j)=>s.slice((i*604+j)*22,(i*604+j+1)*22)));
 const dot=(u,v)=>{let a=0,b=0;for(let k=0;k<22;k+=2){a+=u[k]*v[k]+2*u[k+1]*v[k+1];b+=u[k]*v[k+1]+u[k+1]*v[k];}return [a,b]};
 function gt(a,b){if(a>=0&&b>=0)return a+b>0;if(a<=0&&b<=0)return false;return a>0?a*a>2*b*b:2*b*b>a*a}
 const key=x=>x.join(',');
 function check(V){let t=0;for(let i=0;i<V.length;i++){if(dot(V[i],V[i]).join(',')!=='144,0')throw Error('norm');
 for(let j=0;j<i;j++){const [a,b]=dot(V[i],V[j]);if(gt(a-72,b))throw Error('bad');t+=a===72&&b===0;}}
 return t;
 }
 function match(A,B){
  const a=new Set(A.map(key)),b=new Set(B.map(key)),R=A.filter(x=>b.has(key(x))),L=A.filter(x=>!b.has(key(x))),W=B.filter(x=>!a.has(key(x)));
  const E=L.map(u=>W.flatMap((v,j)=>{const [a,b]=dot(u,v);return gt(a-72,b)?[j]:[];}));
  const M=new Int32Array(W.length).fill(-1),N=new Int32Array(L.length).fill(-1);let n=0;
  for(let i=0;i<L.length;i++){let visit=new Uint8Array(L.length);
    function f(i){if(visit[i])return false;visit[i]=1;for(let j of E[i])if(M[j]===-1||f(M[j])){M[j]=i;N[i]=j;return true;}return false;}
    n+=Number(f(i));
  }
  let S=new Uint8Array(L.length),T=new Uint8Array(W.length),Q=[];for(let i=0;i<L.length;i++)if(N[i]===-1){S[i]=1;Q.push(i);}
  for(let k=0;k<Q.length;k++)for(const j of E[Q[k]])if(j!==N[Q[k]]&&!T[j]){T[j]=1;let x=M[j];if(x<0)throw Error('augment');if(!S[x]){S[x]=1;Q.push(x);}}
  const Y=R.concat(L.filter((_,i)=>S[i]),W.filter((_,j)=>!T[j]));
  if(Y.length!==R.length+L.length+W.length-n)throw Error('cover');
  return {common:R.length,edges:E.reduce((p,e)=>p+e.length,0),match:n,count:Y.length,Y};
 }
 return {V,dot,gt,key,check,match};
}
function chartD11(x,log=console.log){
const P=[[0,3],[2,7],[4,10],[5,9]],r=1,t=6,s=8;
function tr(z){
 const A=i=>z[2*i],B=i=>z[2*i+1],u=[];
 for(const [a,b] of P)for(const e of [1,-1])u.push(2*(B(a)+e*B(b)),A(a)+e*A(b));
 for(const e of [1,-1])u.push(2*B(r)+e*(A(t)+A(s)), A(r)+e*(B(t)+B(s)));
 u.push(2*(B(t)-B(s)),A(t)-A(s));
 return u;
}
let out=[];
for(let j=1;j<=2;j++){
 const V=x.V[j].map(tr),hist={},one={},X=[];
 for(const a of V){const k=a.filter((_,i)=>!(i&1)).map(Math.abs).filter(Boolean).sort((a,b)=>a-b).join(':')+'/'+a.filter((_,i)=>(i&1)).map(Math.abs).filter(Boolean).sort((a,b)=>a-b).join(':');hist[k]=(hist[k]||0)+1;if(!one[k])one[k]=a;if(k!=='/12:12')X.push(a)}
 log({j,hist,one});out.push({V,X});
}
return out;
}
function chart11(){
 const pairs=[[0,6],[1,4],[2,5],[3,7]], T=[],edges=[];
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(const a of pairs[i])for(const b of pairs[j])edges.push([Math.min(a,b),Math.max(a,b)]);
 for(let m=0;m<4;m++)for(let u=0;u<8;u++){
   let S=[], r=0;for(let i=0;i<4;i++)if(i!==m)S.push(pairs[i][(u>>r++)&1]);S.sort((a,b)=>a-b);
   let p=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)p|=1<<edges.findIndex(([a,b])=>a===S[i]&&b===S[j]);
   T.push({S,p,mask:S.reduce((t,j)=>t|(1<<j),0)});
 }
 const d=[];
 function dfs(U,A,bs){
   if(!U){d.push([A,bs]);return}
   const b=U&-U;
   for(let i=0;i<T.length;i++)if((T[i].p&b)&&(T[i].p&U)===T[i].p)dfs(U^T[i].p,[...A,i],bs|(1<<i));
 }
 dfs((1<<24)-1,[],0);
 const X=[], face=[];
 for(let s=0;s<16;s++){
  const a=pairs.map((p,i)=>p[(s>>i)&1]),m=a.reduce((t,j)=>t|1<<j,0);
  const F=T.map((t,j)=>[(t.mask&m)===t.mask,j]).filter(z=>z[0]).reduce((s,z)=>s|1<<z[1],0);
  X.push([a,m,F]);
 }
 const pc=n=>{let k=0;for(n>>>=0;n;n&=n-1)++k;return k};
 const cH={},F=[];
 for(let a=0;a<d.length;a++)for(let b=a+1;b<d.length;b++)if(!(d[a][1]&d[b][1]))for(let c=b+1;c<d.length;c++)if(!((d[a][1]|d[b][1])&d[c][1])){
  const Q=d[a][1]|d[b][1]|d[c][1],E=X.map(v=>pc(v[2]&Q));
  const s=Array.from({length:5},(_,i)=>E.filter(q=>q===i).length).join(',');
  cH[s]=(cH[s]||0)+1;F.push([a,b,c,Q,E]);
 }
 return {pairs,edges,T,d,X,cH,F,pc};
}

function replay138(data,log=console.log){
 const x=mix138(data),assert=(b,e)=>{if(!b)throw Error(e);};
 assert(x.V.map(v=>x.check(v)).join(',')==='19704,22904,22840','independent reconstruction of Station fixture');
 const q=chartD11(x,()=>{});
 const ds=[220,128,256];
 for(const [i0,group] of q.entries()){
  let all=new Set(group.V.map(x.key));
  assert(all.size===604,'uniqueness');
  let roots=0;
  for(let i=0;i<11;i++)for(let j=i+1;j<11;j++)for(const a of [-12,12])for(const b of [-12,12]){
    const w=Array(22).fill(0);w[2*i+1]=a;w[2*j+1]=b;
    assert(all.has(x.key(w)),'complete D11 roots');roots++;}
  assert(roots===220&&group.X.length===384,'layer sizes');
  for(let i=0;i<604;i++){
   const a=group.V[i];assert(x.dot(a,a).join(',')==='576,0','transform norm');
   for(let j=0;j<i;j++){const [u,v]=x.dot(a,group.V[j]);assert(!x.gt(u-288,v),'transformed pair');}
  }
  const allB=new Map;
  for(const a of group.X){
   let h=0,s=0;
   for(let j=0;j<8;j++){
    assert(a[2*j]===0&&(a[2*j+1]===0||Math.abs(a[2*j+1])===6),'body coefficients');
    if(a[2*j+1])h|=1<<j;
    if(a[2*j+1]<0)s|=1<<j;
   }
   let i=[252,243,207,63].indexOf(h);assert(i>=0,'matching support');
   let L=allB.get(h*256+s)||[];L.push(a.slice(16));allB.set(h*256+s,L);
  }
  assert(allB.size===(i0===0?192:256)&&Array.from(allB.values()).filter(v=>v.length===2).length===(i0===0?192:128),'body fibre sizes');
  let bins=0;
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   const h=(3<<(2*i))|(3<<(2*j));
   for(let k=h;k>=0;k=k?(k-1)&h:-1){
    let n=0;
    for(const [key,V] of allB){
     const H=key>>8,s=key&255;
     if((h&H)===h&&(s&h)===k)n+=V.length;
    }
    assert(n===12,'exact signed pair context');bins++;
   }
  }
  assert(bins===96,'all contexts');
 }
 const t=chart11();
 assert(t.d.length===8&&t.F.length===8&&JSON.stringify(t.cH)==='{"0,0,0,16,0":8}','four-color triangle decks');
 const h=[];
 for(let i=0;i<3;i++)for(let j=0;j<i;j++){
  const {Y,...w}=x.match(x.V[i],x.V[j]);assert(w.count===604,'unregistered variant growth');h.push(w);
 }
 log({StationContacts:[19704,22904,22840],originalPairSplice:h,commonD11:220,pairedLeafCore:384,signedPairContexts:96,needBigger:true});
}

const fs = require('node:fs'),crypto=require('node:crypto');
const B=fs.readFileSync(process.argv[2]);const id=crypto.createHash('sha1').update('blob '+B.length+'\0').update(B).digest('hex');
if(id!=='09f5739f85866886e8c75ecaac2b91d26bb43b8c')throw Error('wrong pinned Station input');
replay138(npz(B.toString('base64')).config_coefficients.data);
