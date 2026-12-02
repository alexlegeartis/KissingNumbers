// Run from the repository root: node research/root-safe-medium-layers-34d/verify.mjs
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
const parse = (path,expected) => { const a = readFileSync(path); if (createHash("sha1").update("blob "+a.length+"\0").update(a).digest("hex")!==expected) throw Error("source blob "+path); return JSON.parse(a); };
const cert = parse("verifications/improved/dim32-35-signed-layers/rotated34/certificate.json","6a9e1b95d6813dcf23dd72edfe24c16b8a536f56");
const w = parse("verifications/improved/dim34-octad-switches/witness.json","3c7b7771e3b00858916f22c0103b96feb2c16acd");
const r = (() => {
const d=34, oct=cert.full_even_supports.map(x=>Array.from({length:d},(_,i)=>i).filter(i=>BigInt(x)>>BigInt(i)&1n));for(let [k,a,b] of w.octads){if(oct[k].join(",")!==a.join(","))throw Error("certificate switch");oct[k]=b;}
const key=(...a)=>a.sort((a,b)=>a-b).reduce((u,v)=>(u<<6)|v,0), s4=new Set(),s5=new Set();
const co=(a,k,F,st=0,seq=[])=>{if(!k){F(...seq);return;}for(let i=st;i<=a.length-k;i++)co(a,k-1,F,i+1,[...seq,a[i]]);};
for(let a of oct){co(a,4,(...x)=>s4.add(key(...x)));co(a,5,(...x)=>s5.add(key(...x)));}


const hit5=new Map;for(let i=0;i<oct.length;i++)co(oct[i],5,(...x)=>hit5.set(key(...x),i));const dims=Array.from({length:d},(_,i)=>i);
const hist={},one=[],best=[];
const pick=[];
function go(i){let k=pick.length;if(k===7){leaf();return;}for(let j=i;j<=d-(7-k);j++){let okay=true;if(k>=4)co(pick,4,(...a)=>{if(s5.has(key(...a,j)))okay=false;});if(okay){pick.push(j);go(j+1);pick.pop();}}}
function leaf(){const avail=dims.filter(x=>!pick.includes(x));const a=[], b=[];
 for(let x of avail){let z=new Set;co(pick,4,(...m)=>{let key5=key(...m,x);if(hit5.has(key5))z.add(hit5.get(key5));});if(!z.size)a.push(x);if(z.size===1)b.push([x,[...z][0]]);}
 hist[a.length]=(hist[a.length]||0)+1;if(a.length<3)return;
 for(let [l,oi] of b)co(a,3,(...rest)=>{let L=[l,...rest],ignore=2*[0,2].filter(x=>pick.includes(x)).length+[0,2].filter(x=>L.includes(x)).length;
 if(ignore<2)return;
 if(oct.some((O,i)=>i!==oi&&O.reduce((z,j)=>z+(pick.includes(j)?2:L.includes(j)?1:0),0)>8))return;
 one.push({med:pick.slice(),L,oi,lit:l});});
}
go(0);
return {hist,one,nFive:s5.size};
})();
if (JSON.stringify(r.hist) !== '{"0":2470}' || r.nFive !== 112728) throw Error("incomplete coverage");
console.log({fiveSubsets:r.nFive,cores:r.hist[0],extendible:0});
