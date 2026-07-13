const $=s=>document.querySelector(s), $$=s=>[...document.querySelectorAll(s)];
const INHCLS={AR:"ar","AR+XL":"arxl",XL:"arxl",AD:"ad"};
let CUR=BUNDLE.panel_order[0], SEL=null, SORT={k:"vps",dir:-1}, viewer=null, spin=false;
function vpsColor(v){return v>=65?"#27ae60":v>=50?"#e67e22":v>=35?"#b7950b":"#7f8c8d";}
function axColor(v){return v==null?"#333":`hsl(${Math.round(210-150*v)},70%,52%)`;}

// ---- tabs ----
function buildTabs(){
  const t=$("#tabs");t.innerHTML="";
  BUNDLE.panel_order.forEach(pk=>{
    const p=BUNDLE.panels[pk];
    const d=document.createElement("div");d.className="tab"+(pk===CUR?" on":"");
    d.innerHTML=`${p.label}<span class="inh">${p.inheritance}</span>`;
    d.onclick=()=>{CUR=pk;SEL=null;renderPanel();};
    t.appendChild(d);
  });
}
// ---- panel bar ----
function renderPbar(){
  const p=BUNDLE.panels[CUR];
  $("#pbar").innerHTML=`
   <span class="pill ${INHCLS[p.inheritance]}">${p.inheritance}</span>
   <div class="q">${p.clinical_q}</div>
   <span class="stat"><b>${p.n_genes}</b> genes</span>
   <span class="stat"><b>${p.n_scored}</b> scored / <b>${p.n_novel}</b> novel</span>
   <span class="stat">MCAF <b>${p.mcaf_default.toExponential(2)}</b></span>
   <span class="stat">prev <b>${fmtPrev(p.prevalence)}</b> &middot; pen <b>${p.penetrance}</b></span>`;
}
function fmtPrev(x){const n=Math.round(1/x);return "1/"+n.toLocaleString();}

// ---- table ----
function curVars(){
  let v=BUNDLE.panels[CUR].variants.slice();
  const q=$("#q").value.trim().toLowerCase(), fg=$("#fgene").value, fh=$("#fhi").checked, fc=($("#fclass")?$("#fclass").value:"");
  if(q)v=v.filter(r=>(r.gene+" "+r.hgvsp).toLowerCase().includes(q));
  if(fg)v=v.filter(r=>r.gene===fg);
  if(fc)v=v.filter(r=>(r.variant_class||"missense")===fc);
  if(fh)v=v.filter(r=>r.vps!=null&&r.vps>=50);
  const k=SORT.k,d=SORT.dir;
  const PMAP={esm2:"esm2_llr",evo2:"evo2_dll",revel:"revel",am:"alphamissense",cadd:"cadd"};
  const getv=(r)=>{
    if(k==="pathv")return r.ax.path;
    if(k==="class")return r.variant_class||"missense";
    if(k==="splice")return r.consequence||"";
    if(k==="pos")return r.pos;
    if(k==="refalt")return (r.ref||"")+">"+(r.alt||"");
    if(PMAP[k])return (r.pred||{})[PMAP[k]];
    return r[k];
  };
  v.sort((a,b)=>{let x=getv(a),y=getv(b);
    if(typeof x==="string"||typeof y==="string"){x=(x==null?"":String(x));y=(y==null?"":String(y));return d*x.localeCompare(y);}
    return d*((x==null?-1e9:x)-(y==null?-1e9:y));});
  return v;
}
function renderTable(){
  const tb=$("#vtab tbody");tb.innerHTML="";
  curVars().forEach(r=>{
    const tr=document.createElement("tr");
    if(SEL&&SEL.gene===r.gene&&SEL.hgvsp===r.hgvsp)tr.className="sel";
    const p=r.pred||{};
    const nz=(x,d=2)=>x==null?'<span class="na">&mdash;</span>':(+x).toFixed(d);
    const esm=p.esm2_llr==null?'<span class="na">&mdash;</span>':`<span style="color:${p.esm2_llr<-2?'#e0554a':(p.esm2_llr<0?'var(--ink)':'var(--mut)')}">${p.esm2_llr>0?'+':''}${(+p.esm2_llr).toFixed(2)}</span>`;
    const evo=p.evo2_dll==null?'<span class="na">&mdash;</span>':`<span style="color:${p.evo2_dll<-2?'#e0554a':(p.evo2_dll<0?'var(--ink)':'var(--mut)')}">${p.evo2_dll>0?'+':''}${(+p.evo2_dll).toFixed(2)}</span>`;
    const cls=r.variant_class||'missense';
    const splice=(r.consequence||'').replace(/_variant$/,'').replace(/_/g,' ');
    tr.innerHTML=`<td class="gene">${r.gene}</td><td class="mono">${r.hgvsp}</td>
      <td><span class="pill ${cls==='LOF'?'ad':(cls==='missense'?'ar':'arxl')}" style="font-size:9px">${cls}</span></td>
      <td class="mono" style="font-size:10px">chr${r.chrom||'?'}:${r.pos==null?'&mdash;':r.pos.toLocaleString()}</td>
      <td class="mono" style="font-size:10.5px">${r.ref||'?'}&gt;${r.alt||'?'}</td>
      <td><span class="vps" style="background:${vpsColor(r.vps)}">${r.vps==null?'&mdash;':r.vps.toFixed(1)}</span></td>
      <td class="mono" style="font-size:11px">${esm}</td>
      <td class="mono" style="font-size:11px">${evo}</td>
      <td class="mono" style="font-size:11px">${nz(p.revel)}</td>
      <td class="mono" style="font-size:11px">${nz(p.alphamissense)}</td>
      <td class="mono" style="font-size:11px">${nz(p.cadd,0)}</td>
      <td style="font-size:10px;color:var(--mut)">${splice||'&mdash;'}</td>
      <td>${r.ax.path==null?'<span class="na">&mdash;</span>':r.ax.path.toFixed(2)}</td>
      <td style="font-size:11px;color:var(--mut)">${r.domain||'&mdash;'}</td>`;
    tr.onclick=()=>{SEL=r;renderTable();renderExplorer(r);render3D(r);renderChrom();};
    tb.appendChild(tr);
  });
}
// ---- explorer ----
const AXES=[["path","Pathogenicity",.30],["freq","Population frequency",.25],["dom","Module criticality",.20],["dens","Regional density",.15],["struc","Structure (pLDDT)",.10]];
function renderExplorer(r){
  $("#exname").innerHTML=`${r.gene} <span class="mono">${r.hgvsp}</span>`;
  const g=BUNDLE.panels[CUR].genes[r.gene];
  let h=`<div class="kv">
    <span class="k">Condition</span><span>${r.inheritance!=null?g.condition:''}</span>
    <span class="k">Inheritance</span><span><span class="pill ${INHCLS[r.inheritance]||'ar'}">${r.inheritance}</span></span>
    <span class="k">Treatment</span><span class="tx">${g.treatment}</span>
    <span class="k">VPS</span><span><span class="vps" style="background:${vpsColor(r.vps)}">${r.vps.toFixed(1)}</span></span>
    <span class="k">Residue</span><span class="mono">${r.resnum??'&mdash;'} &middot; ${r.domain||'outside annotated domain'}</span>
    <span class="k">IndiGenomes</span><span>${r.sample_count!=null?r.sample_count+' carriers &middot; cohort AF '+(r.cohort_maf?r.cohort_maf.toExponential(1):'&mdash;'):'&mdash;'}</span>
    <span class="k">ClinVar (gene)</span><span>${g.clinvar_plp} P/LP &middot; ${g.clinvar_blb} B/LB</span>
   </div><div style="margin-top:8px">`;
  AXES.forEach(([k,name,w])=>{
    const v=r.ax[k];
    h+=`<div class="axrow"><div class="axname">${name} <span style="opacity:.5">&times;${w}</span></div>
      <div class="axbar"><div class="axfill" style="width:${v==null?0:Math.round(v*100)}%;background:${axColor(v)}"></div></div>
      <div class="axval">${v==null?'<span class="na">n/a</span>':v.toFixed(2)}</div></div>`;
  });
  h+=`</div>`;
  // predictor panel (REVEL / AlphaMissense / CADD + categorical calls)
  const pr=r.pred||{};
  const num=(x,d=3)=>x==null?'<span class="na">&mdash;</span>':(+x).toFixed(d);
  const damaging=v=>v!=null&&["D","P","A"].includes(String(v)[0]);
  const chip=(lab,v)=>v==null?'':`<span class="chip" style="background:${damaging(v)?'rgba(192,57,43,.25)':'rgba(39,174,96,.22)'};color:${damaging(v)?'#ff9b8f':'#8fe0b0'}">${lab} ${v}</span>`;
  h+=`<div style="margin-top:10px"><div class="axname" style="width:auto;margin-bottom:4px">Protein language / genomic models (computed de novo for every missense)</div>
    <div class="kv">
      <span class="k">ESM-2 650M (LLR)</span><span>${pr.esm2_llr==null?'<span class="na">&mdash;</span>':(pr.esm2_llr>0?'+':'')+(+pr.esm2_llr).toFixed(2)+(pr.esm2_llr<-2?' <b style="color:#ff9b8f">damaging</b>':'')}</span>
      <span class="k">Evo2-7B (ΔLL)</span><span>${pr.evo2_dll==null?'<span class="na">&mdash;</span>':(pr.evo2_dll>0?'+':'')+(+pr.evo2_dll).toFixed(2)}</span>
    </div>
    <div class="axname" style="width:auto;margin:8px 0 4px">Ensemble predictors (dbNSFP)</div>
    <div class="kv">
      <span class="k">REVEL</span><span>${num(pr.revel)}</span>
      <span class="k">AlphaMissense</span><span>${num(pr.alphamissense)} ${pr.am_pred?('('+pr.am_pred+')'):''}</span>
      <span class="k">CADD (phred)</span><span>${num(pr.cadd,1)}</span>
    </div>
    <div style="margin-top:6px">${['sift','polyphen2','primateai','provean','clinpred','bayesdel','metasvm'].map(k=>chip(k,pr[k])).join(' ')}</div>
    <div class="legend" style="margin-top:4px">ESM-2 masked-marginal log-likelihood ratio (negative = variant disfavoured) and Evo2 zero-shot genomic ΔLL were computed for <b>all</b> panel missense variants &mdash; including the ~10% absent from dbNSFP, which get their pathogenicity axis entirely from these two models.</div>
  </div>`;
  h+=`<div class="reason">${r.reasoning||'Weighted mean of available axes; missing axes renormalised.'}</div>`;
  // ---- proximity: nearby known P/LP and B/LB ----
  const px=r.prox||{plp:[],blb:[],cross:[],n_plp_1mb:0,n_blb_1mb:0};
  const prow=(x,badge)=>`<tr><td>${badge}</td><td class="mono" style="font-size:10.5px">${x.name}</td>`+
    `<td class="mono" style="font-size:10px">chr:${x.pos.toLocaleString()} ${x.chg}</td>`+
    `<td style="font-weight:700;color:${x.dist_bp===0?'#e0554a':'var(--ink)'}">${x.dist}${x.same_res?' <span style="color:#e0554a">same residue</span>':''}</td>`+
    `<td style="color:var(--mut)">${x.sub!=null?x.sub+' sub':''}</td></tr>`;
  const clsBadge=(c)=>{const isp=(c==='P'||c==='LP'||c==='P/LP');return `<span class="pill ${isp?'ad':'hi'}" style="font-size:9px;background:${isp?'#c0392b':'#27ae60'};color:#fff">${c}</span>`;};
  let ph="";
  if(px.plp.length||px.blb.length){
    ph+=`<div style="margin-top:12px"><div class="axname" style="width:auto;margin-bottom:4px">Nearby known variants within 1&nbsp;Mb &mdash; <b style="color:#e0554a">${px.n_plp_1mb} P/LP</b>, <b style="color:#27ae60">${px.n_blb_1mb} B/LB</b> total (closest shown)</div>`;
    ph+=`<div class="tbox" style="max-height:230px"><table style="width:100%;font-size:11px"><thead><tr><th>Class</th><th>Variant</th><th>Position / change</th><th>Distance</th><th>Submitters</th></tr></thead><tbody>`;
    px.plp.slice(0,6).forEach(x=>ph+=prow(x,clsBadge(x.cls)));
    px.blb.slice(0,4).forEach(x=>ph+=prow(x,clsBadge(x.cls)));
    ph+=`</tbody></table></div>`;
    if(px.cross&&px.cross.length){
      ph+=`<div class="legend" style="margin-top:6px"><b>Nearby other panel genes with P/LP:</b> `+
        px.cross.map(c=>`${c.gene} (${c.name}, ${c.dist})`).join(" &middot; ")+`</div>`;
    }else{
      ph+=`<div class="legend" style="margin-top:6px">No other panel gene carries a P/LP variant within 1&nbsp;Mb of this position.</div>`;
    }
    ph+=`</div>`;
  }else{
    ph=`<div class="legend" style="margin-top:12px">No known ClinVar P/LP or B/LB variant within 1&nbsp;Mb in ${r.gene}.</div>`;
  }
  h+=ph;
  $("#exbody").innerHTML=h;
}
// ---- 3D ----
function render3D(r){
  const g=BUNDLE.panels[CUR].genes[r.gene];
  $("#s3name").innerHTML=`${r.gene} (${g.uniprot})`;
  const NOSTRUCT=["APOB","ATM","BRCA2","FBN1","LRBA","RYR2"];
  const box=$("#viewer3d");
  if(NOSTRUCT.includes(r.gene)){box.innerHTML=`<div style="padding:40px;color:var(--mut);text-align:center">No single-fragment AlphaFold model for ${r.gene} (large multi-fragment protein).<br>Structural axis renormalised for its variants.</div>`;$("#s3note").textContent="";return;}
  box.innerHTML="";
  const bg=document.body.classList.contains("light")?"#eef2f7":"#0a0e12";
  viewer=$3Dmol.createViewer(box,{backgroundColor:bg});
  const url=`https://alphafold.ebi.ac.uk/files/AF-${g.uniprot}-F1-model_v4.cif`;
  $("#s3note").textContent="loading structure\u2026";
  fetch(url).then(x=>x.ok?x.text():fetch(`https://alphafold.ebi.ac.uk/files/AF-${g.uniprot}-F1-model_v6.cif`).then(y=>y.text())).then(cif=>{
    viewer.addModel(cif,"cif");applyColor();
    if(r.resnum){viewer.addStyle({resi:r.resnum},{stick:{colorscheme:"magentaCarbon",radius:.35}});
      viewer.addSphere({center:{resi:r.resnum},radius:2.2,color:"magenta"});}
    viewer.zoomTo();viewer.render();$("#s3note").textContent=r.resnum?`residue ${r.resnum} highlighted`:"";
  }).catch(e=>{box.innerHTML=`<div style="padding:40px;color:var(--mut);text-align:center">Could not load structure (network).</div>`;});
}
function applyColor(){
  if(!viewer)return;const m=$("#d3color").value;
  if(m==="spectrum")viewer.setStyle({},{cartoon:{color:"spectrum"}});
  else viewer.setStyle({},{cartoon:{colorfunc:a=>{const b=a.b;return b>90?"#0053d6":b>70?"#65cbf3":b>50?"#ffdb13":"#ff7d45";}}});
  const r=SEL;if(r&&r.resnum){viewer.addStyle({resi:r.resnum},{stick:{colorscheme:"magentaCarbon",radius:.35}});}
  viewer.render();
}
// ---- chromosome/locus ----
function renderChrom(){
  const p=BUNDLE.panels[CUR];
  const box=$("#chrom");
  // group scored variants by gene, draw a per-gene lane
  const genes=[...new Set(p.variants.map(v=>v.gene))];
  $("#chrname").textContent=SEL?`${SEL.gene} ${SEL.chr||''}`:`${p.label}`;
  const axC=getComputedStyle(document.body).getPropertyValue('--mut').trim()||'#9aa7b4';
  const lineC=getComputedStyle(document.body).getPropertyValue('--line').trim()||'#2a3441';
  const W=Math.min(1340,box.clientWidth||1000),rowH=44,X0=96,X1=W-16,H=genes.length*rowH+34;
  const fmtbp=(n)=>{const v=n/1e6;return v.toFixed(v<10?3:2)+" Mb";};
  let svg=`<svg width="${W}" height="${H}" font-family="sans-serif">`;
  genes.forEach((gn,i)=>{
    const g=p.genes[gn];const y=i*rowH+22;
    const vs=p.variants.filter(v=>v.gene===gn&&v.pos!=null);
    const lo=Math.min(g.start,g.end),hi=Math.max(g.start,g.end),span=(hi-lo)||1;
    const xof=(pos)=>X0+Math.max(0,Math.min(1,(pos-lo)/span))*(X1-X0);
    svg+=`<text x="4" y="${y-6}" fill="#7fb8ff" font-size="11" font-weight="700">${gn}</text>`;
    svg+=`<text x="4" y="${y+7}" fill="${axC}" font-size="8.5">${g.chr||''}</text>`;
    // gene body axis line + ticks
    svg+=`<line x1="${X0}" y1="${y}" x2="${X1}" y2="${y}" stroke="${lineC}" stroke-width="2"/>`;
    // 5 position ticks along the gene span
    for(let t=0;t<=4;t++){
      const pos=lo+span*t/4, x=xof(pos);
      svg+=`<line x1="${x.toFixed(1)}" y1="${y}" x2="${x.toFixed(1)}" y2="${y+5}" stroke="${axC}" stroke-width="1"/>`;
      svg+=`<text x="${x.toFixed(1)}" y="${y+15}" fill="${axC}" font-size="8" text-anchor="${t===0?'start':(t===4?'end':'middle')}">${fmtbp(pos)}</text>`;
    }
    vs.forEach(v=>{
      const x=xof(v.pos);
      const sel=SEL&&SEL.gene===v.gene&&SEL.hgvsp===v.hgvsp;
      const shape=v.variant_class==="missense"?"circle":(v.variant_class==="LOF"?"lof":"nc");
      const col=vpsColor(v.vps);
      const attrs=`data-g="${v.gene}" data-h="${v.hgvsp}" data-v="${v.vps}" data-p="${v.pos}" data-c="${v.variant_class}" data-chr="${v.chrom||''}" data-ref="${v.ref||''}" data-alt="${v.alt||''}" class="cdot" style="cursor:pointer"`;
      if(shape==="circle") svg+=`<circle cx="${x.toFixed(1)}" cy="${y}" r="${sel?5:3.4}" fill="${col}" stroke="${sel?'#fff':'none'}" stroke-width="${sel?1.5:0}" ${attrs}/>`;
      else if(shape==="lof") svg+=`<rect x="${(x-3.4).toFixed(1)}" y="${y-3.4}" width="6.8" height="6.8" fill="${col}" stroke="${sel?'#fff':'none'}" stroke-width="${sel?1.5:0}" ${attrs}/>`;
      else svg+=`<path d="M${x.toFixed(1)},${y-4} L${(x+3.8).toFixed(1)},${y} L${x.toFixed(1)},${y+4} L${(x-3.8).toFixed(1)},${y} Z" fill="${col}" opacity="0.85" stroke="${sel?'#fff':'none'}" stroke-width="${sel?1.3:0}" ${attrs}/>`;
    });
  });
  svg+=`</svg>`;box.innerHTML=svg;
  $$(".cdot").forEach(c=>{
    c.onmousemove=e=>{const t=$("#tip");t.style.display="block";t.style.left=(e.clientX+12)+"px";t.style.top=(e.clientY+12)+"px";
      t.innerHTML=`<b>${c.dataset.g}</b> ${c.dataset.h}<br>chr${c.dataset.chr}:${(+c.dataset.p).toLocaleString()} ${c.dataset.ref}>${c.dataset.alt}<br>VPS ${(+c.dataset.v).toFixed(1)} &middot; ${c.dataset.c}`;};
    c.onmouseleave=()=>{$("#tip").style.display="none";};
    c.onclick=()=>{const v=BUNDLE.panels[CUR].variants.find(x=>x.gene===c.dataset.g&&x.hgvsp===c.dataset.h);
      if(v){SEL=v;renderTable();renderExplorer(v);render3D(v);renderChrom();window.scrollTo({top:0,behavior:"smooth"});}};
  });
}
// ---- world map (cohort provenance) ----
function drawMap(){
  if(typeof Plotly==="undefined")return;
  const pc=GEO.panel_counts[CUR], c=GEO.cohort;
  const light=document.body.classList.contains("light");
  const paper=light?"#ffffff":"#1a2028", land=light?"#dde4ec":"#243040", ink=light?"#1a2028":"#e6edf3";
  const cohortTrace={type:"scattergeo",mode:"markers+text",lon:[c.lon],lat:[c.lat],
    text:[`IndiGenomes<br>${pc.n_novel} novel in ${pc.label}`],textposition:"top center",
    textfont:{color:ink,size:11},
    marker:{size:Math.max(18,Math.sqrt(pc.n_novel)*2.2),color:"#c0392b",opacity:.75,line:{color:"#fff",width:1}},
    hovertemplate:`<b>IndiGenomes cohort</b><br>${c.n_wgs} Indian whole genomes<br>`+
      `${pc.n_novel} novel variants in ${pc.label}<br>${pc.n_scored} scored missense<br>All absent from gnomAD<extra></extra>`};
  const refTrace={type:"scattergeo",mode:"markers",lon:GEO.gnomad_ref.map(d=>d.lon),lat:GEO.gnomad_ref.map(d=>d.lat),
    text:GEO.gnomad_ref.map(d=>d.anc),
    marker:{size:9,color:"#7f8c8d",opacity:.55,symbol:"circle"},
    hovertemplate:"gnomAD ancestry: %{text}<extra></extra>",name:"gnomAD ancestries"};
  Plotly.newPlot("worldmap",[refTrace,cohortTrace],{
    geo:{projection:{type:"natural earth"},showland:true,landcolor:land,showcountries:true,
      countrycolor:light?"#c2ccd8":"#2f3d4d",bgcolor:paper,showframe:false,showcoastlines:false},
    paper_bgcolor:paper,margin:{l:0,r:0,t:6,b:0},showlegend:false,font:{color:ink}
  },{displayModeBar:false,responsive:true});
}
// ---- model score explorer (interactive) ----
function plotlyTheme(){
  const light=document.body.classList.contains("light");
  return {paper:light?"#ffffff":"#1a2028",plot:light?"#f4f6f9":"#141b23",
          ink:light?"#1a2028":"#e6edf3",grid:light?"#e2e8f0":"#2a3441"};
}
function drawModelScatter(){
  if(typeof Plotly==="undefined")return;
  const cls=($("#scatterclass")?$("#scatterclass").value:"missense");
  const th=plotlyTheme();
  const vs=BUNDLE.panels[CUR].variants.filter(v=>(v.variant_class||"missense")===cls);
  const missMode=(cls==="missense");
  const xs=[],ys=[],cs=[],tx=[];
  vs.forEach(v=>{
    const p=v.pred||{};
    const x=missMode?p.esm2_llr:p.evo2_dll;
    const y=missMode?p.evo2_dll:v.vps;
    if(x==null||y==null)return;
    xs.push(x);ys.push(y);cs.push(v.vps);
    const gstr=`chr${v.chrom}:${(v.pos||0).toLocaleString()} ${v.ref}>${v.alt}`;
    tx.push(`<b>${v.gene}</b> ${v.hgvsp}<br>${gstr}<br>VPS ${v.vps==null?'n/a':v.vps.toFixed(1)}`+
      `<br>ESM-2 ${p.esm2_llr==null?'n/a':(+p.esm2_llr).toFixed(2)}`+
      `<br>Evo2 ΔLL ${p.evo2_dll==null?'n/a':(+p.evo2_dll).toFixed(2)}`+
      (p.revel!=null?`<br>REVEL ${(+p.revel).toFixed(2)}`:"")+
      (p.alphamissense!=null?`<br>AlphaMissense ${(+p.alphamissense).toFixed(2)}`:""));
  });
  const trace={type:"scattergl",mode:"markers",x:xs,y:ys,text:tx,hoverinfo:"text",
    marker:{size:8,color:cs,colorscale:"Magma",reversescale:true,cmin:38,cmax:72,
      colorbar:{title:{text:"VPS",side:"right"},thickness:12,len:.8},opacity:.85,line:{width:0}}};
  const shapes=[{type:"line",x0:0,x1:0,yref:"paper",y0:0,y1:1,line:{color:th.grid,width:1}}];
  if(missMode)shapes.push({type:"line",xref:"paper",x0:0,x1:1,y0:0,y1:0,line:{color:th.grid,width:1}});
  Plotly.newPlot("modelscatter",[trace],{
    xaxis:{title:missMode?"ESM-2 LLR  (← damaging)":"Evo2 ΔLL  (← damaging)",gridcolor:th.grid,zeroline:false,color:th.ink},
    yaxis:{title:missMode?"Evo2 ΔLL  (← damaging)":"VPS",gridcolor:th.grid,zeroline:false,color:th.ink},
    shapes,paper_bgcolor:th.paper,plot_bgcolor:th.plot,font:{color:th.ink},margin:{l:60,r:10,t:10,b:50},
    annotations:xs.length?[]:[{text:"no variants of this class in this panel",showarrow:false,font:{color:th.ink}}]
  },{displayModeBar:false,responsive:true});
}
function drawModelBox(){
  if(typeof Plotly==="undefined")return;
  const th=plotlyTheme();
  const classes=["missense","LOF","non-coding","in-frame indel"];
  const CC={missense:"#2c6fbb",LOF:"#c0392b","non-coding":"#e67e22","in-frame indel":"#8e44ad"};
  const byc={}; classes.forEach(c=>byc[c]=BUNDLE.panels[CUR].variants.filter(v=>(v.variant_class||"missense")===c));
  const vpsTraces=[],evoTraces=[];
  classes.forEach(c=>{
    const vps=byc[c].map(v=>v.vps).filter(x=>x!=null);
    const evo=byc[c].map(v=>(v.pred||{}).evo2_dll).filter(x=>x!=null);
    const lbl=`${c} (n=${byc[c].length})`;
    if(vps.length)vpsTraces.push({type:"box",y:vps,name:lbl,marker:{color:CC[c]},boxpoints:"outliers",xaxis:"x",yaxis:"y"});
    if(evo.length)evoTraces.push({type:"box",y:evo,name:lbl,marker:{color:CC[c]},boxpoints:"outliers",xaxis:"x2",yaxis:"y2",showlegend:false});
  });
  Plotly.newPlot("modelbox",vpsTraces.concat(evoTraces),{
    grid:{rows:1,columns:2,pattern:"independent"},
    xaxis:{domain:[0,.46],color:th.ink,showticklabels:false},yaxis:{title:"VPS",gridcolor:th.grid,color:th.ink,zeroline:false},
    xaxis2:{domain:[.54,1],color:th.ink,showticklabels:false},yaxis2:{title:"Evo2 ΔLL",gridcolor:th.grid,color:th.ink,zeroline:true,zerolinecolor:th.grid},
    paper_bgcolor:th.paper,plot_bgcolor:th.plot,font:{color:th.ink},margin:{l:60,r:10,t:26,b:24},
    legend:{orientation:"h",y:1.14,font:{color:th.ink}},
    annotations:[{text:"VPS by variant type",x:.23,xref:"paper",y:1.07,yref:"paper",showarrow:false,font:{color:th.ink,size:11}},
                 {text:"Evo2 ΔLL by variant type",x:.77,xref:"paper",y:1.07,yref:"paper",showarrow:false,font:{color:th.ink,size:11}}]
  },{displayModeBar:false,responsive:true});
}
// ---- panel switch ----
function renderPanel(){
  buildTabs();renderPbar();
  const p=BUNDLE.panels[CUR];
  const fg=$("#fgene");fg.innerHTML='<option value="">all genes</option>'+[...new Set(p.variants.map(v=>v.gene))].map(g=>`<option>${g}</option>`).join("");
  if(FIGS[CUR])$("#panelfig").src="data:image/png;base64,"+FIGS[CUR];
  drawMap();
  drawModelScatter();
  drawModelBox();
  renderTable();
  // default-select the top missense (so the 3D viewer shows a structure); fall back to top of table
  const cv=curVars();
  const first=cv.find(r=>(r.variant_class||"missense")==="missense"&&r.resnum!=null)||cv[0];
  if(first){SEL=first;renderTable();renderExplorer(first);render3D(first);renderChrom();}
  else{$("#exbody").innerHTML='<div class="na">No variants in this panel.</div>';$("#viewer3d").innerHTML="";$("#chrom").innerHTML="";}
}
// ---- wire ----
$("#q").oninput=renderTable;$("#fgene").onchange=renderTable;$("#fhi").onchange=renderTable;if($("#fclass"))$("#fclass").onchange=renderTable;
if($("#scatterclass"))$("#scatterclass").onchange=drawModelScatter;
$$("#vtab th").forEach(th=>th.onclick=()=>{const k=th.dataset.k;SORT.dir=SORT.k===k?-SORT.dir:(["gene","hgvsp","domain","class","splice","refalt"].includes(k)?1:-1);SORT.k=k;renderTable();});
$("#d3color").onchange=applyColor;
$("#d3spin").onclick=()=>{spin=!spin;if(viewer){viewer.spin(spin?"y":false);}};
// ---- day/night theme toggle ----
function applyTheme(mode){
  const light=(mode==="light");
  document.body.classList.toggle("light",light);
  $("#themebtn").innerHTML=light?"\u2600 Day":"\u263E Night";
  try{localStorage.setItem("vps_theme",mode);}catch(e){}
  // repaint 3D viewer background to match theme
  if(viewer){viewer.setBackgroundColor(light?"#eef2f7":"#0a0e12");viewer.render();}
  if(typeof Plotly!=="undefined"&&document.getElementById("worldmap")&&document.getElementById("worldmap").data){drawMap();drawModelScatter();drawModelBox();}
}
$("#themebtn").onclick=()=>applyTheme(document.body.classList.contains("light")?"dark":"light");
(function(){let saved="dark";try{saved=localStorage.getItem("vps_theme")||"dark";}catch(e){}applyTheme(saved);})();
renderPanel();
