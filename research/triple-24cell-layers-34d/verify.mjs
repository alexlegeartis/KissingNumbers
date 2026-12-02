// Run from the repository root: node research/triple-24cell-layers-34d/verify.mjs
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
import assert from "node:assert/strict";
function read(path,sha) {
  const b=readFileSync(path);
  assert.equal(createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex"),sha);
  return JSON.parse(b);
}
const C=read("verifications/improved/dim32-35-signed-layers/rotated34/certificate.json","6a9e1b95d6813dcf23dd72edfe24c16b8a536f56");
const W=read("verifications/improved/dim34-octad-switches/witness.json","3c7b7771e3b00858916f22c0103b96feb2c16acd");
const occ=C.full_even_supports.map(BigInt);
const mask=A=>A.reduce((s,j)=>s|1n<<BigInt(j),0n);
for(const [i,a,b] of W.octads){assert.equal(occ[i],mask(a));occ[i]=mask(b);}
const groups=Array.from({length:8},(_,i)=>Array.from({length:4},(_,j)=>2+4*i+j));
let total=0;
for(let g=0;g<8;g++)for(let h=g+1;h<8;h++)for(let j=h+1;j<8;j++){
  const G=[groups[g],groups[h],groups[j]], S=mask(G.flat());
  const ext=occ.filter(O=>O&~S).map(O=>G.map(A=>A.reduce((r,c,k)=>r+((O>>BigInt(c)&1n)?1<<k:0),0)));
  for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)for(let k=0;k<3;k++){
    const t=[a,b,c];
    assert(ext.some(R=>R.every((r,i)=>t[i]<4?Boolean(r&(1<<t[i])):i===k?!!r:!!(r&(r-1)))),JSON.stringify([g,h,j,t,k]));
    total++;
  }
}
assert.equal(total,21000);
console.log("PASS:",total,"signed-template coverage classes");

let small=0;
for(let g=0;g<8;g++)for(let h=g+1;h<8;h++)for(let j=h+1;j<8;j++){
  if([g,h,j].includes(3))continue;
  const G=[groups[g],groups[h],groups[j]],S=mask(G.flat());
  const ext=occ.filter(O=>O&~S).map(O=>G.map(A=>A.reduce((r,c,k)=>r+((O>>BigInt(c)&1n)?1<<k:0),0)));
  const hit=(r,t)=>t<4?Boolean(r&(1<<t)):Boolean(r&(r-1));
  for(let k=0;k<3;k++)for(let a=0;a<5;a++)for(let b=0;b<5;b++)
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
    const pair=(1<<i)|(1<<j);
    assert(ext.some(R=>(R[k]&pair)===pair&&hit(R[(k+1)%3],a)&&hit(R[(k+2)%3],b)),JSON.stringify([g,h,k,a,b,i,j]));
    small++;
  }
}
assert.equal(small,15750);
console.log("PASS:",small,"smallest-block pair certificates");
