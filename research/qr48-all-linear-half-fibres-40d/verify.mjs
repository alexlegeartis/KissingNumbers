// Run with node verify.mjs. No imports or external data.
const result = (() => {
const P=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24};let R=0n;for(let j=1;j<47;j++)R|=1n<<BigInt(j*j%47);
const b=new Array(48).fill(0n);for(let j=0;j<47;j++){let x=((R<<BigInt(j)|R>>BigInt(47-j))&((1n<<47n)-1n))|1n<<47n;for(let k=47;k>=0;k--)if(x>>BigInt(k)&1n){if(b[k])x^=b[k];else{b[k]=x;break}}}
const B=b.filter(Boolean);if(B.length!==24)throw Error('dim');
const low=B.map(x=>Number(x&0xffffffn)),hi=B.map(x=>Number(x>>24n));const pv=new Uint8Array(8),selected=new Set;
for(let j=0;j<24;j++){let v=low[j]&255;for(let a=7;a>=0;a--)if(v>>a&1){if(pv[a])v^=pv[a];else{pv[a]=v;selected.add(j);break}}}
const free=[];for(let j=0;j<24;j++)if(!selected.has(j))free.push(j);if(free.length!==16)throw Error();
const A=Array.from({length:256},()=>new Uint16Array(16)),rep=new Int32Array(256).fill(-1);
let lo=0,h=0,v=0;const fmap=Array.from({length:24},(_,j)=>free.includes(j)?1<<free.indexOf(j):0),bad=new Uint16Array(256);let total=0;
for(let i=1;i<1<<24;i++){let j=31-Math.clz32(i&-i);lo^=low[j];h^=hi[j];v^=fmap[j];let u=lo&255,w=P(lo)+P(h)-P(u);if(w>=10)continue;total++;bad[u]++;if(rep[u]<0){rep[u]=v;continue;}let x=rep[u]^v;while(x){let k=31-Math.clz32(x);if(A[u][k])x^=A[u][k];else {A[u][k]=x;break}}}
const rank=A.map((a,i)=>rep[i]<0?-1:Array.from(a).filter(Boolean).length),ranks={};for(let x of rank)ranks[x]=(ranks[x]||0)+1;
const relevant=A.map((a,i)=>[i,Array.from(a).filter(Boolean)]).filter(([i,a])=>rep[i]>=0&&a.length<16);
let masks=new Map();for(let l=1;l<65536;l++){let sig=relevant.filter(([i,a])=>a.every(x=>!(P(x&l)&1))).map(([i])=>i+256*(P(rep[i]&l)&1)).join(',');if(!masks.has(sig))masks.set(sig,l);}
let res=[],largest=0;
for(let [sig,l] of masks){let d=new Uint8Array(512);for(let u=0;u<256;u++)if(rep[u]>=0)d[u]=d[u+256]=1;for(let x of sig?sig.split(',').map(Number):[])d[x^256]=0;
 let v=Array.from({length:511},(_,i)=>i+1).filter(i=>!d[i]),best=[0],count=0,truncated=false;
 function search(v,path){if(++count>200000){truncated=true;return}if(path.length>best.length)best=path.slice();if(best.length>=19)return;let ordered=[],bound=[],groups=[];
 for(let x of v){let found=false;for(let a of groups)if(a.every(y=>d[x^y])){a.push(x);found=true;break;}if(!found)groups.push([x]);}
 for(let j=0;j<groups.length;j++)for(let x of groups[j]){ordered.push(x);bound.push(j+1);}
 for(let i=ordered.length-1;i>=0;i--){if(path.length+bound[i]<=best.length)return;let x=ordered[i];search(ordered.slice(0,i).filter(y=>!d[x^y]),[...path,x]);if(truncated||best.length>=19)return;}
 }
 search(v,[0]);for(let i=0;i<best.length;i++)for(let j=0;j<i;j++)if(d[best[i]^best[j]])throw Error('bad');largest=Math.max(largest,best.length);res.push({l,sig,best,count,truncated});if(best.length>=19)break;
}
return {free,total,ranks,types:masks.size,largest,res};
})();
if (result.total !== 5970 || result.types !== 65535 || result.res.length !== 65535 || result.res.some(x => x.truncated || x.best.length !== 18)) throw new Error("half-fibre certificate mismatch");
console.log({badDifferences:result.total, exactGraphs:result.types, maximum:result.largest, largestSearch:Math.max(...result.res.map(x=>x.count))});
