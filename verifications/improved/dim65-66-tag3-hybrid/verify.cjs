'use strict';
const fs=require('node:fs'), path=require('node:path'), crypto=require('node:crypto'), zlib=require('node:zlib'),
      assert=require('node:assert/strict'), {execFileSync}=require('node:child_process');
const root=path.resolve(process.argv[2]||'.'), folder=path.join(root,'verifications/improved');
function pin(p,h){
  const b=fs.readFileSync(path.join(folder,p));
  assert.equal(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex'),h,p);
  return b;
}
// These are the exact archived phase charts/angle checks; the full historical native
// replay is inherited, not re-executed by this incremental verifier.
pin('dim65-68-dg-diagonal-triples/verify.py','beb5b1f921b2a542a1179fa7cc858cca3a1cb887');
const hist=pin('dim65-68-dg-diagonal-triples/verify_atlas46.cpp','11cffff3c20066810da57d35106e2d9ef5c06095').toString();
pin('dim65-68-dg-diagonal-triples/rephase.json','1d72d5c5d77a9797d22f82f9ed8c74ef42cca294');
pin('dim65-68-dg-diagonal-triples/claims.json','f7b9969d2405099e5fa08f1cf68e56bdb2316bd4');
const base=path.join(folder,'dim65-66-anisotropic-q14');
pin('dim65-66-anisotropic-q14/verify.cjs','0cdf74af6f2888269c809cf8de8dd2d80a503559');
const prior=JSON.parse(execFileSync(process.execPath,[path.join(base,'verify.cjs'),root,...[2422,5073,6823].map(j=>path.join(base,'w'+j+'.bin'))],{encoding:'utf8'}).trim());
assert.deepEqual(prior.counts,[3892,3914,3996]);assert.equal(prior.total,436988678);
const C=pin('dim62-67-rm2-cubic-cosets/witness.txt','5d374d5e49ab72f28d580008868330a47dcfa390').toString().trim().split(/\s+/).map(Number);
const R=new Set([0]);for(const x of C)if(!R.has(x))for(const y of [...R])R.add(x^y);
assert.equal(R.size,256);
const arrays=(key)=>hist.match(new RegExp('array<unsigned,7>'+key+'=\\{([0-9,]+)\\}'))[1].split(',').map(Number);
const S=arrays('S'), T=arrays('T'), count=arrays('ct'); 
const k=T.indexOf(3);
assert.equal(k,1);assert.equal(count[k],3904);
assert.ok(C.every(c=>R.has(c^S[k]^5073)));
const gz=zlib.gunzipSync(pin('dim63-68-affine-hyperplane-heads/tagged_witness.txt.gz','536d25e7f70606910220cd06ba24927f940bc69a'));
assert.equal(crypto.createHash('sha256').update(gz).digest('hex'),'cb51472a7bcbe09f85728b54f74ff1780afaf3a817f4bc442dd7d8b65ba26fb2');
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const V=Array.from({length:64},(_,i)=>i),m3=V.filter(i=>pc(i)===3);
const ANF=(lo,hi)=>{
 const f=V.map(i=>i<32?lo>>>i&1:hi>>>(i-32)&1);
 for(let k=0;k<6;k++)for(const i of V)if(i>>k&1)f[i]^=f[i^(1<<k)];
 assert.ok(V.every(i=>pc(i)<=3||!f[i]));
 return m3.reduce((n,i,k)=>n|(f[i]<<k),0);
};
const added=new Set();
for(const line of gz.toString().trim().split(/\n/)){
 const [i,j,t,l,h]=line.trim().split(/\s+/).map(Number);
 if(j!==-1||t!==3)continue;
 assert.ok(!added.has(i));added.add(i);
 assert.equal(pc(l>>>0)+pc(h>>>0),14);assert.ok(R.has(ANF(l,h)^5073));
}
assert.equal(added.size,863);
const old=3904+863;assert.equal(old,4767);
// 16 distinct extended-Hamming affine columns have dual min 8. Thus any
// fixed pair of tail bits has original 2^11 /4 =512 signs; retain 00 and 11.
const rows=Array.from({length:32},(_,z)=>Array.from({length:16},(_,c)=>pc(z&(1|(c<<1)))%2).reduce((a,b)=>a+b,0));
assert.equal(Math.min(...rows.filter(Boolean)),8);
// All outer cross-axis cases use even coset difference in B=1 triangle,
// hence overlap<=7 as in predecessor. New mixed triple gates were verified
// there uniformly for any orientation, while archived tags keep their
// original axis and body signs (restrict to original ++/-- tails).
const baseTotal=prior.old+prior.newDelta;
const total65=baseTotal+old*1024+2, total66=baseTotal+(old+prior.counts[0]+prior.counts[2])*1024+6;
assert.equal(total65,429784834);assert.equal(total66,437862150);
console.log(JSON.stringify({status:'PASS',original:3904,additional:863,oldTag3:old,signsPerTail:512,lower_bounds:{65:total65,66:total66}}));
