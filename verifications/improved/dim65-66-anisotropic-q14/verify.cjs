'use strict';
const fs=require('node:fs'), path=require('node:path'), crypto=require('node:crypto'), assert=require('node:assert/strict');
const root=process.argv[2]||'.';
const pinned='verifications/improved/dim62-67-rm2-cubic-cosets/witness.txt';
const raw=fs.readFileSync(path.join(root,pinned));
assert.equal(crypto.createHash('sha256').update(raw).digest('hex'),'5173adcf040a2c2978522f781aef88cab6cbfad7c7bcde6f1c99584554f32c8f');
const input=process.argv.slice(3);
function pinBlob(f,expected){
 const bytes=fs.readFileSync(path.join(root,'verifications/improved/dim65-68-dg-diagonal-triples/',f));
 const hash=crypto.createHash('sha1').update('blob '+bytes.length+'\0').update(bytes).digest('hex');
 assert.equal(hash,expected);return bytes;
}
const trip=pinBlob('triple_assignment.txt','b59d97220036ed6900db59c9837349212e4ff880').toString('utf8').trim().split(/\r?\n/);
pinBlob('verify_diagonal.py','cd487a89ff05172735ec1668aa442ad9f24eb1e2');
assert.equal(Number(trip[0]),21);
const marks=trip.slice(1,22).map(x=>x.trim().split(/\s+/).map(Number));
assert.equal(new Set(marks.map(r=>r[0])).size,21);
assert.equal(new Set(marks.flatMap(r=>r.slice(1))).size,63);
assert.ok(input.length===1||input.length===3,'usage: node verify.cjs REPO W2422.bin [W5073.bin W6823.bin]');

function tripleFacts154(){
 const D=100000n;
 const P=[[-558229n,105952n,154047n,40547n],
          [160809n,-557420n,100000n,40547n],
          [103127n,157232n,-557870n,-40547n]];
 const abs=x=>x<0n?-x:x;
 for(let i=0;i<3;i++){
   const p=P[i],t=abs(p[3]);
   const N=61n*D*D+p.slice(0,3).reduce((s,x)=>s+x*x,0n)+2n*t*t;
   for(let j=0;j<3;j++){assert.ok(abs(p[j])>=D);assert.equal(p[j]<0n,j===i);}
   for(let m=0;m<8;m++){
     const extra=p.slice(0,3).reduce((s,x,j)=>s+(m>>j&1?abs(x)-D:0n),0n);
     const parityReduction=(m>>i&1)?2n*D:0n;
     const old=16n*D+extra-parityReduction;
     const new0=14n*D+extra+2n*t-parityReduction;
     assert.ok(4n*old*old<=16n*N);assert.ok(4n*new0*new0<=16n*N);
   }
   // The old four-site layer lives on the original 64 coordinates; all three large
   // magnitudes plus a fourth one are the worst possible bound.
   const four=D+p.slice(0,3).reduce((s,x)=>s+abs(x),0n);
   assert.ok(four*four<=N);
   assert.ok(8n*t*t<=N); // all normalized pure-tail rays, regardless of their angle to the line
 }
 return (2*21-32)*131072;
}
function verify154(C,D) {
 const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const a=n=>Number(n&0xffffffffn)>>>0,b=n=>Number(n>>32n)>>>0,wt=n=>pc(a(n))+pc(b(n)), theta=n=>(wt(n)>>1)&1; 
 const V=Array.from({length:64},(_,i)=>i), mon=m=>V.reduce((z,i)=>(i&m)===m?z|(1n<<BigInt(i)):z,0n);
 const m3=V.filter(i=>pc(i)===3), m2=V.filter(i=>pc(i)<=2), G=m3.map(mon), Q=m2.map(mon); 
 const word=u=>G.reduce((w,g,i)=>w^(u>>i&1?g:0n),0n);
 const span=new Set([0]);for(const c of C)if(!span.has(c))for(const d of [...span])span.add(c^d);
 assert.equal(span.size,256);
 const R=[...Q,...[...span].map(word)];
 for(const u of R){assert.equal(wt(u)%4,0);for(const v of R)assert.equal(wt(u&v)%2,0);}
 // Independent small proof of the only weight gap used in our quotient.
 // Cyclic adjacent transvections generate GL(6,2); homogeneous cubic terms transform as a 3-form.
 const orb=gl145(false), small=orb.reps.map(shell145);
 assert.deepEqual(orb.reps,[0,1,20,1064,1536,12640]);
 assert.equal(orb.cnt.reduce((a,b)=>a+b,0),1<<20);
 for(const x of small)for(let w=1;w<14;w++)if(w!==8&&w!==12)assert.equal(x.cnt[w],0);
 const rep=[2422,5073,6823].slice(0,D.length);
 for(const q of rep){
  assert.ok(!span.has(q));const u=word(q);assert.equal(wt(u)%4,2);
  for(const v of R)assert.equal(wt(u&v)%2,0);
 }
 for(let i=0;i<rep.length;i++)for(let j=0;j<i;j++){
  assert.ok(!span.has(rep[i]^rep[j]));assert.equal(wt(word(rep[i]^rep[j]))%4,2);
 }
 // Uniform old interface: genuine Delsarte–Goethals split donor has squared norm 38185/400.
 // Worst absolute dot 381/20=max(14,13+a,13+b,12+a+b), a=28/5, b=29/20.
 for(const dot of [280,372,289,381])assert.ok(4*dot*dot<=38185*16);
 function anf(v){const f=Uint8Array.from(V,i=>Number(v>>BigInt(i)&1n));
   for(let i=0;i<6;i++)for(const j of V)if(j>>i&1)f[j]^=f[j^(1<<i)];
   assert.ok(V.every(j=>pc(j)<=3||f[j]===0));return m3.reduce((n,j,k)=>n|(f[j]<<k),0);
 }
 let counts=[], guarded=[];
 for(let k=0;k<D.length;k++){
   const u=D[k];assert.ok(u.length%16===0);let last=-1n;const S=[];
   for(let i=0;i<u.length;i+=16){
     let s=0n;for(let j=0;j<8;j++)s|=BigInt(u[i+j])<<BigInt(8*j);
     assert.ok(s>last);last=s;assert.equal(wt(s),14);assert.ok(span.has(anf(s)^rep[k]));
     const J=V.filter(x=>s>>BigInt(x)&1n).map(x=>1n<<BigInt(x));
     const L=Array.from({length:14},(_,j)=>u[i+8+(j>>1)]>>(4*(j%2))&15),p=u[i+15];
     assert.equal(new Set(L).size,14);assert.ok(p<32&&p%2===0);
     const bank=new Map();
     for(let z=0;z<32;z++){
       const q=L.reduce((r,l,k)=>r^(pc(z&(1|l<<1))%2?J[k]:0n),0n);
       assert.ok(!bank.has(q));bank.set(q,pc(z&p)%2);
     }
     S.push({s,x:a(s),y:b(s),bank});
   }
   let count=0;
   for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){
     const A=S[i],B=S[j],x=(A.x&B.x)>>>0,y=(A.y&B.y)>>>0, d=pc(x)+pc(y);
     if(d<=6)continue;
     assert.ok(d<=8);
     const L=BigInt(x)|(BigInt(y)<<32n);
     assert.ok([...A.bank].some(([m,p])=>(m&L)===m&&B.bank.get(m)===(p^1)),'same tail unsupported intersection');
     count++;
   }
   counts.push(S.length);guarded.push(count);
 }
 const pureTail=D.length===1?2:6, old=423592704, newDelta=tripleFacts154();
 const conservative=old+1024*counts.reduce((a,b)=>a+b,0)+pureTail;
 return {dimension:D.length===1?65:66,counts,guarded,old,newDelta,pureTail,conservative,total:conservative+newDelta};
}
function gl145(track=true) {
 const pc=n=>{let j=0;for(;n;n&=n-1)j++;return j;};
 const ms=Array.from({length:64},(_,i)=>i).filter(i=>pc(i)===3), ln=ms.length, N=1<<ln;
 const idx=new Map(ms.map((x,i)=>[x,i]));
 const look=Array.from({length:6},(_,i)=>{
  const j=(i+1)%6, e=ms.map((m,k)=>((m>>i&1)&&!(m>>j&1))?(1<<k)|(1<<idx.get(m^(1<<i)^(1<<j))):1<<k);
  const lo=new Int32Array(1024),hi=new Int32Array(1024);
  for(let q=1;q<1024;q++){const k=31-Math.clz32(q&-q), x=q&(q-1);lo[q]=lo[x]^e[k];hi[q]=hi[x]^e[k+10];}
  return [lo,hi];
 });
 const orbit=new Uint8Array(N), parent=new Int32Array(N), op=new Uint8Array(N), reps=[], cnt=[];
 const queue=new Int32Array(N);
 for(let x=0;x<N;x++)if(!orbit[x]){
  const id=reps.length+1;reps.push(x);orbit[x]=id;parent[x]=-1;queue[0]=x;let end=1;
  for(let t=0;t<end;t++){const a=queue[t],b=a&1023,c=a>>10;
   for(let i=0;i<6;i++){const s=look[i][0][b]^look[i][1][c];if(!orbit[s]){
    orbit[s]=id;parent[s]=a;op[s]=i;queue[end++]=s;
   }}
  }
  cnt.push(end);
 }
 return {reps,cnt,orbit,parent,op};
}
function shell145(c){
 const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const mon=s=>{let a=0,b=0;for(let j=0;j<64;j++)if((j&s)===s){if(j<32)a|=1<<j;else b|=1<<(j-32);} return [a,b];};
 const is=Array.from({length:64},(_,i)=>i), Q=is.filter(i=>pc(i)<=2).map(mon),G=is.filter(i=>pc(i)===3).map(mon);
 let a=0,b=0;for(let i=0;i<G.length;i++)if(c>>i&1){a^=G[i][0];b^=G[i][1];}
 const J=[a,b],lo=Int32Array.from(Q,q=>q[0]),hi=Int32Array.from(Q,q=>q[1]),m=[];
 let pmin=64, cnt=new Uint32Array(65),small=[];
 for(let i=0;i<1<<22;i++){
  if(i){const z=31-Math.clz32(i&-i);a^=lo[z];b^=hi[z];}
  const w=pc(a)+pc(b);if(w<pmin)pmin=w;cnt[w]++;
  if(w===16)m.push([a,b]);if(w>0&&w<16)small.push([a,b]);
 }
 return {pmin,m,small,cnt:Array.from(cnt),G,Q,J};
}
const claims=verify154(raw.toString('utf8').trim().split(/\s+/).map(Number),input.map(p=>fs.readFileSync(p)));
console.log(JSON.stringify(claims));
