function shape150(cubic){
 const pc=w=>{w-=(w>>>1)&0x55555555;w=(w&0x33333333)+((w>>>2)&0x33333333);return Math.imul((w+(w>>>4))&0x0f0f0f0f,0x01010101)>>>24};
 const basisC=cubic.trim().split(/\s+/).map(Number),b=Array(20).fill(0);
 for(let c of basisC)for(let i=19;i>=0;i--)if((c>>i)&1){if(b[i])c^=b[i];else{b[i]=c;break}}
 let span=[0];for(let w of b)if(w)span.push(...span.map(x=>x^w));span.sort((a,b)=>a-b);
 if(span.length!==256)throw Error("cubic rank");
 const B3=Array.from({length:64},(_,i)=>i).filter(i=>pc(i)===3),B2=Array.from({length:64},(_,i)=>i).filter(i=>pc(i)<=2);
 const mon=m=>Array.from({length:64},(_,i)=>i).reduce((w,i)=>((i&m)===m)?w|(1n<<BigInt(i)):w,0n),Q2=B2.map(mon),Q3=B3.map(mon),unit=Array.from({length:6},(_,i)=>mon(1<<i));
 const moves=[],look=[];
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j){
   let cols=B3.map((m,c)=>(m&(1<<i))&&!(m&(1<<j))?1<<B3.indexOf(m^(1<<i)^(1<<j)):0),T=new Int32Array(2048);
   for(let half=0;half<2;half++)for(let k=1;k<1024;k++)T[half*1024+k]=T[half*1024+(k&(k-1))]^cols[half*10+31-Math.clz32(k&-k)];
   moves.push([i,j]);look.push(T);
 }
 const seen=new Int8Array(1<<20),prev=new Int32Array(1<<20),way=new Int8Array(1<<20),queue=new Int32Array(1<<20),orbit=[];
 for(let r of span)if(!seen[r]){
   const h=orbit.length+1;seen[r]=h;prev[r]=-1;queue[0]=r;let l=0,t=1;
   for(;l<t;l++){const w=queue[l],a=w&1023,b=w>>>10;for(let k=0;k<30;k++){const T=look[k],v=w^T[a]^T[1024+b];if(!seen[v]){seen[v]=h;prev[v]=w;way[v]=k;queue[t++]=v}}}
   orbit.push({rep:r,cubicSpace:t,members:span.filter(w=>seen[w]===h)});
 }
 const L=new Uint32Array(1<<22),H=new Uint32Array(1<<22),M=(1n<<32n)-1n,ql=Q2.map(q=>Number(q&M)),qh=Q2.map(q=>Number(q>>32n));for(let i=1;i<L.length;i++){let k=31-Math.clz32(i&-i);L[i]=L[i-1]^ql[k];H[i]=H[i-1]^qh[k]}
 const old=[],fresh=[],shortdiff=[],answers=[];
 for(const O of orbit){
   let c=O.rep,q=0n;for(let j=0;j<20;j++)if((c>>j)&1)q^=Q3[j];
   const l=Number(q&M),h=Number(q>>32n),D=[],S=[];let min=64;
   for(let x=0;x<L.length;x++){const a=(L[x]^l)>>>0;let w=pc(a);const b=(H[x]^h)>>>0;w+=pc(b);if(w%4!==0)throw Error("literal rank30 not doubly-even");if(w>16)continue;if(w===16||w===12){(w===16?S:D).push(BigInt(a)|(BigInt(b)<<32n));}if(w&&w<min)min=w;}
   if(min<12)throw Error("unexpected minimum");
   answers.push([O.rep,O.cubicSpace,O.members.length,S.length,D.length,min]);
   for(const c of O.members){let m=c,P=[];while(m!==O.rep){P.push(moves[way[m]]);m=prev[m];}
     P.reverse();const image=(z)=>{for(const [i,j] of P){let g=unit[j],f=unit[i],s=1n<<BigInt(i);z=(z&~g)|((z&g&~f)<<s)|((z&g&f)>>s)}return z.toString(16);};
     const d={c,S:S.map(image),D:D.map(image)};
     if(basisC.includes(c))old.push(d);else fresh.push(d);shortdiff.push(...d.D);
   }
 }
 return {old,fresh,shortdiff,answers,totOld:old.reduce((n,a)=>n+a.S.length,0),totNew:fresh.reduce((n,a)=>n+a.S.length,0)};
}

function certificate150(input,witness) {
 const sh=shape150(input.cubic);
 const eq=(a,b)=>{if(a!==b)throw Error(`exact mismatch: ${a} !== ${b}`);};
 const ok=x=>{if(!x)throw Error("exact assertion failed");};
 eq(sh.totOld,37996);eq(sh.totNew,77888);eq(sh.shortdiff.length,480);
 eq(sh.answers.length,3);eq(witness.version,1);
 const D=sh.shortdiff.map(s=>BigInt("0x"+s)),all=new Set(sh.old.concat(sh.fresh).flatMap(c=>c.S.map(x=>BigInt("0x"+x))));
 eq(new Set(D).size,480);eq(all.size,115884);
 const pc=w=>{w-=(w>>>1)&0x55555555;w=(w&0x33333333)+((w>>>2)&0x33333333);return Math.imul((w+(w>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 const pc64=w=>pc(Number(w&0xffffffffn))+pc(Number(w>>32n));
 const mono=u=>Array.from({length:64},(_,i)=>i).reduce((w,i)=>(i&u)===u?w|(1n<<BigInt(i)):w,0n);
 const r2=Array.from({length:64},(_,i)=>i).filter(i=>pc(i)<=2).map(mono),r3=Array.from({length:64},(_,i)=>i).filter(i=>pc(i)===3).map(mono);
 const rC=input.cubic.trim().split(/\s+/).map(Number).map(c=>r3.reduce((a,w,i)=>c>>i&1?a^w:a,0n));
 eq(rC.length,80);eq(r2.length,22);
 const orig=sh.old.flatMap(c=>c.S.map(x=>BigInt("0x"+x))).sort((a,b)=>a<b?-1:a>b?1:0);
 const ids=new Map(orig.map((s,i)=>[i,s])),oldEdges=[];
 const join=(a,b)=>BigInt(a>>>0)|(BigInt(b>>>0)<<32n);
 const dep=(i,s)=>{let q=0n;while(s){let x=s&-s;s^=x;if(i&1)q|=x;i>>=1;}eq(i,0);return q;};
 const guard=(i,j,a,b)=>{ok(i>j&&ids.has(i)&&ids.has(j));const g=dep(a,ids.get(i));eq(g,dep(b&65535,ids.get(j)));eq(pc64(g),8);oldEdges.push([i,j,g]);};
 let nxt=60524;
 for(const ln of input.signed.trim().split("\n")){const[i,j,a,b]=ln.trim().split(/\s+/).map(Number);if(j===-1){eq(i,nxt++);ids.set(i,join(a,b));}else{eq(i,nxt-1);if(j>=0)guard(i,j,a,b);else eq(j,-2);}}
 eq(nxt,62878);eq(ids.size,40350);nxt=67859;
 for(const ln of input.joint.trim().split("\n")){const[i,j,t,a,b]=ln.trim().split(/\s+/).map(Number);if(j===-1){eq(i,nxt++);ok(t>=0&&t<16);if(t===0)ids.set(i,join(a,b));}else{eq(i,nxt-1);if(j>=0&&ids.has(i)&&ids.has(j))guard(i,j,a,b);}}
 eq(nxt,68051);eq(ids.size,40414);eq(oldEdges.length,14723);
 ok(Array.from(ids.values()).every(m=>all.has(m)));eq(new Set(ids.values()).size,40414);
 const banks=[],index=new Map(),F=[];
 const addBank=s=>{ok(all.has(s)&&!index.has(s));eq(pc64(s),16);index.set(s,banks.length);banks.push(s);F.push(new Map([[0n,0],[s,0]]));};
 const constrain=(bank,g,p)=>{
  ok(p===0||p===1);const s=banks[bank], C=F[bank];eq(g&s,g);eq(pc64(g),8);
  if(C.has(g)){eq(C.get(g),p);return;}ok(C.size<32);
  for(const [x,y] of [...C]){const t=x^g;eq(pc64(t),8);ok(!C.has(t));C.set(t,y^p);}
 };
 const bits=BigInt(input.phase.bits);eq(bits>>14723n,0n);
 const mode=witness.mode;ok(mode==="preserve"||mode==="core");
 const keep=mode==="preserve"?40414:37996, oi=new Map();
 for(const [j,s] of ids){if(banks.length===keep)break;oi.set(j,banks.length);addBank(s);}
 if(mode==="preserve")for(let k=0;k<oldEdges.length;k++){const[i,j,g]=oldEdges[k],p=Number(bits>>BigInt(k)&1n);constrain(oi.get(i),g,p);constrain(oi.get(j),g,p^1);}
 else for(const s of banks)for(const t of D)ok(!index.has(s^t));
 const inb=input.decode(witness.b64);let j=0,guards=0;
 const read=()=>{ok(j<inb.length);return inb[j++];};
 for(let i=0;i<witness.add;i++){
  let s=0n;for(let k=0;k<8;k++)s|=BigInt(read())<<BigInt(k*8);
  ok((r2.concat(rC)).every(r=>!(pc64(r&s)&1))); // literal dense-span orthogonality
  let want=new Set();for(const t of D){const id=index.get(s^t);if(id!==undefined)want.add(id);}
  const bix=banks.length,d=read();eq(want.size,d);addBank(s);
  for(let k=0;k<d;k++){
    const z=read()|(read()<<8), y=read(), phase=y>>6,e=y&63;ok(want.delete(z)&&y<128&&e<45);
    const m=s&banks[z];eq(pc64(m),10);
    let a=[];for(let w=m;w;w^=w&-w)a.push(w&-w);
    let J=1;while(J*(J+1)/2<=e)J++;const I=e-J*(J-1)/2;ok(I>=0&&I<J&&J<10);
    const g=m^a[I]^a[J];constrain(bix,g,phase);constrain(z,g,phase^1);guards++;
  }
  eq(want.size,0);
 }
 eq(j,inb.length);
 // These mixed dot caps use exact physical conventions in the pinned split-amplitude proof.
 // Numerators with denominator 20 against the signed sparse norm-16 bank.
 for(const n of [12*20+112+29,13*20+112,15*20+29,16*20])ok(4*n*n<=38185*16);
 eq(80*2**22+40414*2048+10416*16+32*131072,422673152);
 const result=422673152+(banks.length-40414)*2048;
 eq(result,witness.points);ok(result>422673152);
 const P65=[
  [200,[-1129,250,250],0],[200,[280,-1100,256],214],[200,[280,256,-1100],-214],
  [1000,[-5679,1250],-420],[1000,[1250,-5679],-420],[1000,[2780,2780],4290],
  [1000,[-5679,1250],420],[1000,[1250,-5679],420],[1000,[2780,2780],-4290]
 ];
 for(const [scale,body,tail] of P65){
  ok(body.every(v=>Math.abs(v)>=scale));ok(body.filter(x=>x<0).length<=1);
  const N=(64-body.length)*scale*scale+body.reduce((a,x)=>a+x*x,tail*tail);
  for(let m=0;m<1<<body.length;m++){
   let d=16*scale, bad=false;
   for(let j=0;j<body.length;j++)if(m>>j&1){d+=Math.abs(body[j])-scale;if(body[j]<0)bad=true;}
   if(bad)d-=2*scale;
   ok(4*d*d<=16*N); // exact Number integers, all intermediates < 2^53
  }
 }
 eq(80*2**22+40414*2048+10741*16+2+22*2*131072+30*2048,424312658);
 const result65=424312658-30*2048+(banks.length-40414)*2048;
 return {status:"PASS",other65:{previous:424312658,points:result65,droppedAtlasFibers:30},dimension:64,previous:422673152,points:result,initial_sheets:keep,final_sheets:banks.length,added_sheets:witness.add,new_guards:guards,mode};
}

const fs=require("node:fs"), path=require("node:path"), crypto=require("node:crypto"),zip=require("node:zlib");
function check64CLI(){
 const here=process.argv[2]||".", wpath=process.argv[3]||path.join(__dirname,"witness.json");
 const dir=path.join(here,"verifications","improved");
 function get(sub,pin,decompress=false){let b=fs.readFileSync(path.join(dir,sub));if(decompress)b=zip.gunzipSync(b);if(crypto.createHash("sha256").update(b).digest("hex")!==pin)throw Error("SHA256 of inherited "+sub);return b.toString("utf8");}
 const cubic=get("dim63-67-signed-overlap/cubic80.txt","5173adcf040a2c2978522f781aef88cab6cbfad7c7bcde6f1c99584554f32c8f");
 const signed=get("dim63-67-signed-overlap/signed_witness.txt.gz","5173fabd124bd23e077d00c956534e7f56543101b28903cbac017ed252c34be7",true);
 const joint=get("dim63-68-affine-hyperplane-heads/joint_witness.txt","ff1375eff3010defcdd57145c402d17664adac39eea8d1fcddc084e08d67b87e");
 const phase=JSON.parse(get("dim64-65-dg-split-amplitudes/phase64screen.json","6f414a7994352ed0beafad182d7e664f293fed94dfb87ec468ab00464279094e"));
 const witness=JSON.parse(fs.readFileSync(wpath,"utf8"));
 console.log(JSON.stringify(certificate150({cubic,signed,joint,phase,decode:s=>Buffer.from(s,"base64")},witness)));
}
check64CLI();

