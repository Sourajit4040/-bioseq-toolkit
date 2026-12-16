'use strict';
const $=id=>document.getElementById(id);
const code={};
const bases='TCAG', aa='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
let pos=0;
for(const a of bases)for(const b of bases)for(const c of bases)code[a+b+c]=aa[pos++];
function normalize(s){const v=s.replace(/\s/g,'').toUpperCase();if(!v||/[^ACGTN]/.test(v))throw Error('Enter a nonempty DNA sequence containing A, C, G, T or N.');return v;}
function translate(s){let p='';for(let i=0;i+2<s.length;i+=3)p+=code[s.slice(i,i+3)]||'X';return p;}
function align(a,b,local){
 const n=a.length,m=b.length;
 if((n+1)*(m+1)>1000000)throw Error('Alignment is too large for this browser demo.');
 const d=Array.from({length:n+1},()=>new Int32Array(m+1)),t=Array.from({length:n+1},()=>new Uint8Array(m+1));
 if(!local){for(let i=1;i<=n;i++){d[i][0]=-2*i;t[i][0]=2;}for(let j=1;j<=m;j++){d[0][j]=-2*j;t[0][j]=3;}}
 let best=0,bi=0,bj=0;
 for(let i=1;i<=n;i++)for(let j=1;j<=m;j++){
  const opts=[d[i-1][j-1]+(a[i-1]===b[j-1]?2:-1),d[i-1][j]-2,d[i][j-1]-2],v=Math.max(...opts);
  if(local&&v<=0)continue;d[i][j]=v;t[i][j]=opts.indexOf(v)+1;
  if(v>best){best=v;bi=i;bj=j;}
 }
 let i=local?bi:n,j=local?bj:m,score=d[i][j],x=[],y=[];
 while(t[i][j]){const move=t[i][j];if(move===1){x.push(a[--i]);y.push(b[--j]);}else if(move===2){x.push(a[--i]);y.push('-');}else{x.push('-');y.push(b[--j]);}}
 return {first:x.reverse().join(''),second:y.reverse().join(''),score,first_start:i,second_start:j};
}
$('operation').addEventListener('change',()=>{$('second-box').hidden=!['global','local'].includes($('operation').value);});
$('run').addEventListener('click',()=>{try{
 const s=normalize($('seq').value),op=$('operation').value;
 let result;
 if(op==='translate')result={protein:translate(s)};
 else if(op==='global'||op==='local')result=align(s,normalize($('second').value),op==='local');
 else{const known=s.replace(/N/g,'').length;result={length:s.length,gc_percent:known?100*(s.match(/[GC]/g)||[]).length/known:null,reverse_complement:[...s].reverse().map(c=>({A:'T',T:'A',C:'G',G:'C',N:'N'})[c]).join(''),rna:s.replace(/T/g,'U'),protein:translate(s)};}
 $('output').textContent=JSON.stringify(result,null,2);$('save').disabled=false;
 }catch(e){$('output').textContent=e.message;$('save').disabled=true;}});
$('save').addEventListener('click',()=>{const url=URL.createObjectURL(new Blob([$ ('output').textContent],{type:'application/json'}));const a=document.createElement('a');a.href=url;a.download='bioseq-results.json';a.click();URL.revokeObjectURL(url);});
