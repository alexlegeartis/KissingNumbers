'use strict';
const fs=require('node:fs'), path=require('node:path'), gz=require('node:zlib'),
      assert=require('node:assert/strict'), crypto=require('node:crypto');
const repo=path.resolve(process.argv[2]||'.'), dir=path.join(repo,'verifications/improved');
const pc=w=>{w-=(w>>>1)&0x55555555;w=(w&0x33333333)+((w>>>2)&0x33333333);return Math.imul((w+(w>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
const pc64=w=>pc(Number(w&0xffffffffn))+pc(Number(w>>32n));
const hash=(b,name='sha256')=>crypto.createHash(name).update(b).digest('hex');
const get=(f,id,zip=false)=>{let b=fs.readFileSync(path.join(dir,f));if(zip)b=gz.gunzipSync(b);assert.equal(hash(b),id,f);return b.toString('utf8');};
const prior='dim64-65-rank30-guard-transfer';
const source=fs.readFileSync(path.join(dir,prior,'verify.cjs'));
assert.equal(crypto.createHash('sha1').update('blob '+source.length+'\0').update(source).digest('hex'),'42607b43a4b553ce39a670b393567a70007fc463');
const s=source.toString(), rv='return {status:"PASS",other65';
assert.equal(s.split(rv).length,2);
const s0=s.slice(0,s.indexOf('const fs=require')).replace(rv,'return {banks,F,result}; '+rv);
const previous=new Function(s0+'\nreturn certificate150;')();
const witness=JSON.parse(fs.readFileSync(path.join(dir,prior,'witness.json'),'utf8'));
const cubic=get('dim63-67-signed-overlap/cubic80.txt','5173adcf040a2c2978522f781aef88cab6cbfad7c7bcde6f1c99584554f32c8f');
const old=previous({
 cubic,
 signed:get('dim63-67-signed-overlap/signed_witness.txt.gz','5173fabd124bd23e077d00c956534e7f56543101b28903cbac017ed252c34be7',true),
 joint:get('dim63-68-affine-hyperplane-heads/joint_witness.txt','ff1375eff3010defcdd57145c402d17664adac39eea8d1fcddc084e08d67b87e'),
 phase:JSON.parse(get('dim64-65-dg-split-amplitudes/phase64screen.json','6f414a7994352ed0beafad182d7e664f293fed94dfb87ec468ab00464279094e')),
 decode:b=>Buffer.from(b,'base64')
},witness);
assert.equal(old.result,423592704);assert.equal(old.banks.length,40863);
const C=cubic.trim().split(/\s+/).map(Number), R=new Set([0]);
for(const u of C)if(!R.has(u))for(const v of [...R])R.add(u^v);
assert.equal(R.size,256);
const q=[0,380,4640,4956], E=new Set(q.flatMap(a=>[...R].map(b=>a^b)));
assert.equal(E.size,1024);
const atom=s.slice(0,s.indexOf('function certificate150'))
 .replace('function shape150(cubic){','function newShape(cubic,span2){')
 .replace('if(span.length!==256)throw Error("cubic rank");','if(span.length!==256)throw Error("cubic rank"); span=span2;')
 .replace('(w===16?S:D).push(BigInt(a)|(BigInt(b)<<32n));','if(w===12)D.push(BigInt(a)|(BigInt(b)<<32n));');
const spectra=new Function(atom+'\nreturn newShape;')()(cubic,[...E]);
const diff=spectra.shortdiff.map(x=>BigInt('0x'+x));
assert.equal(new Set(diff).size,2976);
assert.ok(spectra.answers.every(x=>x[5]>=12));
const V=Array.from({length:64},(_,i)=>i), M=V.filter(i=>pc(i)===3), M2=V.filter(i=>pc(i)<=2);
const mon=u=>V.reduce((v,i)=>(i&u)===u?v|(1n<<BigInt(i)):v,0n);
const rows=M2.map(mon).concat(C.map(c=>M.reduce((v,m,i)=>c>>i&1?v^mon(m):v,0n)));
function anf(w){
 const f=V.map(i=>Number(w>>BigInt(i)&1n));
 for(let k=0;k<6;k++)for(const i of V)if(i>>k&1)f[i]^=f[i^(1<<k)];
 assert.ok(V.every(i=>pc(i)<=3||!f[i]));
 return M.reduce((s,m,i)=>s|(f[m]<<i),0);
}
const B=old.banks,F=old.F,D=new Map(B.map((m,i)=>[m,i]));
function add(i,g,p){
 assert.equal(pc64(g),8);assert.equal(g&B[i],g);assert.ok(p===0||p===1);const f=F[i];
 if(f.has(g)){assert.equal(f.get(g),p);return;}
 assert.ok(f.size<32);
 for(const [x,y] of [...f]){assert.equal(pc64(x^g),8);f.set(x^g,y^p);}
}
const input=fs.readFileSync(process.argv[3]||path.join(__dirname,'witness.bin'));
let o=0,n=0,guards=0;const per={};
while(o<input.length){
 const m=input.readBigUInt64LE(o);o+=8;assert.equal(pc64(m),16);
 const c=anf(m),U=q.find(x=>R.has(x^c));assert.ok(U&&E.has(c));
 assert.ok(!D.has(m)&&rows.every(r=>!(pc64(r&m)&1)));
 const N=new Set();for(const d of diff){const j=D.get(m^d);if(j!==undefined)N.add(j);}
 const count=input.readUInt8(o++);assert.equal(count,N.size);
 const i=B.length;B.push(m);F.push(new Map([[0n,0],[m,0]]));D.set(m,i);
 for(let k=0;k<count;k++){
   const j=input.readUInt16LE(o);o+=2;
   const b=input.readUInt8(o++);assert.ok(N.delete(j)&&b<128);const p=b>>6,t=b&63;assert.ok(t<45);
   const I=m&B[j];assert.equal(pc64(I),10);
   const bits=[];for(let u=I;u;u^=u&-u)bits.push(u&-u);
   let v=1;while(v*(v+1)/2<=t)v++;
   const u=t-v*(v-1)/2;assert.ok(0<=u&&u<v&&v<10);
   const g=I^bits[v]^bits[u];add(i,g,p);add(j,g,p^1);guards++;
 }
 assert.equal(N.size,0);per[U]=(per[U]||0)+1;n++;
}
assert.equal(o,input.length);
// Split DG vs added support: all new signatures and unmodified mother are even
// on that support. The same actual four norm-scaled cases therefore apply.
for(const k of [12*20+112+29,13*20+112,15*20+29,16*20])assert.ok(4*k*k<=38185*16);
console.log(JSON.stringify({status:'PASS',lower_bound:423592704+2048*n,added_banks:n,guards,per}));
