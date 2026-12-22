#!/usr/bin/env python3
"""Generate a self-contained side-by-side WT vs C25A/C27A 3Dmol viewer.
Reuses the inline 3Dmol lib already committed in viewer/alpha2_akap6_complex_3d.html.
Coordinates are base64-embedded (injection-safe for the untrusted mutant cif).
Usage: python3 -I make_wt_vs_2CA_viewer.py <repo_root_syne1_alpha2> <out_html>
"""
import sys, os, base64

ROOT, OUT = sys.argv[1], sys.argv[2]
SRC = os.path.join(ROOT, "viewer", "alpha2_akap6_complex_3d.html")
WT   = os.path.join(ROOT, "complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0.cif")
MUT0 = os.path.join(ROOT, "complex/af3_output/nes2CA_AKAP6_585_1180_Zn/fold_nes2ca_akap6_585_1180_zn_model_0.cif")
MUT2 = os.path.join(ROOT, "complex/af3_output/nes2CA_AKAP6_585_1180_Zn/fold_nes2ca_akap6_585_1180_zn_model_2.cif")

# --- reuse the inline 3Dmol library block from the existing viewer ---
html = open(SRC, encoding="utf-8", errors="replace").read()
p0 = html.find("<script>/*! For license")
p1 = html.find("</script>", p0)
LIB = html[p0:p1+9]            # full <script>...3Dmol...</script>
assert "$3Dmol" in html and len(LIB) > 100000, "lib extraction failed"

def b64(path):
    return base64.b64encode(open(path, "rb").read()).decode("ascii")

DWT, DM0, DM2 = b64(WT), b64(MUT0), b64(MUT2)

APP = r"""
const NES='#2a9d8f', AK='#e76f51', ZNC='#6f7378', TNES='#15635a', TAK='#a63c1c';
function dec(id){return atob(document.getElementById(id).textContent.replace(/\s+/g,''));}
const DATA={wt:dec('d_wt'), mut0:dec('d_mut0'), mut2:dec('d_mut2')};
const MUTCAP={
  mut0:'model 0 \u2014 Zn traps on AKAP6 backbone (Asp1149), not the His site',
  mut2:'model 2 (top rank) \u2014 Zn uncoordinated / adrift'
};
let vWT,vMUT,curView='clasp',spin=false,curMut='mut0',linked=false;

function dist(a,b){return Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);}
function znOf(v){for(const a of v.selectedAtoms({})){if(a.elem==='Zn'||a.resn==='ZN')return a;}return null;}

function baseStyle(v){
  v.setStyle({},{});
  v.setStyle({chain:'A'},{cartoon:{color:NES,opacity:0.5}});
  v.setStyle({chain:'B'},{cartoon:{color:AK,opacity:0.5}});
  v.setStyle({chain:'C'},{sphere:{color:ZNC,radius:1.0}});
  v.addStyle({chain:'A',resi:[25,27]},{stick:{colorscheme:'default',color:NES,radius:0.35}});
  v.addStyle({chain:'B',resi:[238,295]},{stick:{color:AK,radius:0.35}});
}
function labelRes(v,ch,resi,txt,tcol){
  const s=v.selectedAtoms({chain:ch,resi:resi,atom:'CA'});
  if(s.length){const a=s[0];
    v.addLabel(txt,{position:{x:a.x,y:a.y,z:a.z},backgroundColor:'white',backgroundOpacity:0.62,
      fontColor:tcol,fontSize:11,inFront:true,borderThickness:0});}
}
function decorate(v,isMut){
  v.removeAllLabels(); v.removeAllShapes();
  labelRes(v,'A',25,isMut?'Ala25':'Cys25',TNES);
  labelRes(v,'A',27,isMut?'Ala27':'Cys27',TNES);
  labelRes(v,'B',238,'His822',TAK);
  labelRes(v,'B',295,'His879',TAK);
  const zn=znOf(v); if(!zn) return;
  // live coordination: nearest atom per residue within 3.0 A of Zn
  const byres={};
  for(const a of v.selectedAtoms({})){
    if(a.resn==='ZN'||a.elem==='H') continue;
    const d=dist(a,zn);
    if(d<=3.0){const k=a.chain+'/'+a.resi; if(!byres[k]||d<byres[k].d) byres[k]={a,d};}
  }
  let n=0;
  Object.values(byres).forEach(function(o){
    n++;
    v.addCylinder({start:{x:zn.x,y:zn.y,z:zn.z},end:{x:o.a.x,y:o.a.y,z:o.a.z},
      radius:0.09,dashed:true,fromCap:1,toCap:1,color:'#333'});
    v.addLabel(o.d.toFixed(2),{position:{x:(zn.x+o.a.x)/2,y:(zn.y+o.a.y)/2,z:(zn.z+o.a.z)/2},
      backgroundColor:'white',backgroundOpacity:0.5,fontColor:'#333',fontSize:9,inFront:true,borderThickness:0});
  });
  v.addLabel('Zn\u00b2\u207a',{position:{x:zn.x,y:zn.y,z:zn.z},backgroundColor:'#333',
    backgroundOpacity:0.85,fontColor:'white',fontSize:12,inFront:true,borderThickness:0});
  const tag=document.getElementById(isMut?'coord-mut':'coord-wt');
  if(tag) tag.textContent = n? (n+' bond'+(n>1?'s':'')+' \u22643.0\u00c5') : 'no Zn bond \u22643.0\u00c5';
}
function applyOne(v,isMut){
  baseStyle(v); decorate(v,isMut);
  if(curView==='clasp'){
    v.zoomTo({or:[{chain:'A',resi:[25,27]},{chain:'B',resi:[238,295]}]});
  } else { v.zoomTo(); }
  v.render();
}
function applyView(){ applyOne(vWT,false); applyOne(vMUT,true); }

function setView(w){
  curView=w;
  ['clasp','all'].forEach(k=>document.getElementById('b-'+k).classList.toggle('on',k===w));
  applyView();
}
function toggleSpin(){spin=!spin;document.getElementById('b-spin').classList.toggle('on',spin);
  vWT.spin(spin?'y':false); vMUT.spin(spin?'y':false);}
function swapMut(sel){
  curMut=sel.value;
  vMUT.removeAllModels(); vMUT.addModel(DATA[curMut],'cif');
  document.getElementById('mutcap').textContent=MUTCAP[curMut];
  applyOne(vMUT,true);
}
function toggleLink(){
  linked=!linked; document.getElementById('b-link').classList.toggle('on',linked);
  if(linked && typeof vWT.getView==='function'){
    (function loop(){ if(!linked) return;
      try{ vMUT.setView(vWT.getView()); vMUT.render(); }catch(e){}
      requestAnimationFrame(loop); })();
  }
}

vWT=$3Dmol.createViewer(document.getElementById('vp-wt'),{backgroundColor:'white'});
vWT.addModel(DATA.wt,'cif');
vMUT=$3Dmol.createViewer(document.getElementById('vp-mut'),{backgroundColor:'white'});
vMUT.addModel(DATA[curMut],'cif');
document.getElementById('mutcap').textContent=MUTCAP[curMut];
setView('clasp');
window.__ready=true;
"""

OUT_HTML = (
"<!DOCTYPE html><html><head><meta charset=\"utf-8\">"
"<title>nesprin-1\u03b12 \u2013 AKAP6 zinc clasp: WT vs C25A/C27A</title>\n"
"<style>\n"
":root{--nes:#2a9d8f;--ak:#e76f51}\n"
"*{box-sizing:border-box}html,body{margin:0;height:100%;font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;color:#1c1c1c;background:#fafafa}\n"
"#app{display:flex;flex-direction:column;height:100vh}\n"
"header{padding:9px 16px;border-bottom:1px solid #e7e7e7;background:#fff}\n"
"header h1{font-size:15px;margin:0 0 2px}header p{margin:0;font-size:12px;color:#666}\n"
".bar{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin-top:7px}\n"
"button,select{font:inherit;font-size:12px;padding:5px 9px;border:1px solid #d6d6d6;background:#fff;border-radius:6px;cursor:pointer}\n"
"button.on{background:#1c1c1c;color:#fff;border-color:#1c1c1c}\n"
".body{flex:1;display:flex;min-height:0}\n"
".col{flex:1;display:flex;flex-direction:column;min-width:0;border-right:1px solid #ececec}\n"
".colhead{padding:7px 12px;background:#fff;border-bottom:1px solid #efefef}\n"
".colhead b{font-size:13px}.colhead .cap{font-size:11px;color:#777;display:block;margin-top:1px}\n"
".tag{display:inline-block;font-size:10.5px;padding:1px 7px;border-radius:9px;margin-left:6px;vertical-align:1px}\n"
".tag.ok{background:#e6f5f1;color:#15635a}.tag.no{background:#fdebe4;color:#a63c1c}\n"
".vp{flex:1;position:relative;min-height:0;background:#fff}\n"
"aside{width:300px;background:#fff;padding:12px 14px;overflow:auto;font-size:12.5px;line-height:1.5}\n"
".sw{display:inline-block;width:11px;height:11px;border-radius:2px;vertical-align:-1px;margin-right:5px}\n"
"h2{font-size:12px;margin:13px 0 5px;text-transform:uppercase;letter-spacing:.03em;color:#555}\n"
"table{border-collapse:collapse;width:100%;font-size:11.5px}td,th{text-align:left;padding:2px 4px;border-bottom:1px solid #eee;vertical-align:top}\n"
".mono{font-family:ui-monospace,Menlo,Consolas,monospace}.muted{color:#888}\n"
"@media(max-width:860px){.body{flex-direction:column}aside{width:auto;border-top:1px solid #e7e7e7;max-height:40vh}.col{border-right:none;border-bottom:1px solid #ececec}}\n"
"</style></head><body><div id=\"app\">\n"
"<header><h1>nesprin-1\u03b12 \u2013 AKAP6 zinc clasp &mdash; WT vs C25A/C27A (2CA)</h1>\n"
"<p>AlphaFold3: nesprin-1\u03b12 1\u2013450 + AKAP6 585\u20131187 + Zn\u00b2\u207a. Dashed lines = Zn\u2013ligand distances computed live from the coordinates (\u22643.0 \u00c5). Drag to rotate &middot; scroll to zoom.</p>\n"
"<div class=\"bar\">\n"
"<button id=\"b-clasp\" class=\"on\" onclick=\"setView('clasp')\">Zinc-clasp site</button>\n"
"<button id=\"b-all\" onclick=\"setView('all')\">Whole complex</button>\n"
"<button id=\"b-spin\" onclick=\"toggleSpin()\">Spin</button>\n"
"<button id=\"b-link\" onclick=\"toggleLink()\" title=\"left panel drives right panel orientation\">Link rotation</button>\n"
"<span style=\"margin-left:8px\"><span class=\"sw\" style=\"background:var(--nes)\"></span>nesprin-1\u03b12 "
"<span class=\"sw\" style=\"background:var(--ak)\"></span>AKAP6 "
"<span class=\"sw\" style=\"background:#6f7378\"></span>Zn\u00b2\u207a</span>\n"
"</div></header>\n"
"<div class=\"body\">\n"
"  <div class=\"col\">\n"
"    <div class=\"colhead\"><b>WT</b><span class=\"tag ok\" id=\"coord-wt\">\u2026</span>"
"<span class=\"cap\">Cys25/Cys27 (nesprin) + His822/His879 (AKAP6) clasp one Zn\u00b2\u207a between the chains</span></div>\n"
"    <div class=\"vp\" id=\"vp-wt\"></div>\n"
"  </div>\n"
"  <div class=\"col\">\n"
"    <div class=\"colhead\"><b>C25A / C27A</b><span class=\"tag no\" id=\"coord-mut\">\u2026</span>\n"
"      <select onchange=\"swapMut(this)\" style=\"margin-left:8px\">\n"
"        <option value=\"mut0\">mutant model 0</option>\n"
"        <option value=\"mut2\">mutant model 2 (top rank)</option>\n"
"      </select>\n"
"      <span class=\"cap\" id=\"mutcap\">\u2026</span></div>\n"
"    <div class=\"vp\" id=\"vp-mut\"></div>\n"
"  </div>\n"
"  <aside>\n"
"    <h2>What you're looking at</h2>\n"
"    <p>Same construct, two AF3 runs. <b>Left (WT):</b> the Zn\u00b2\u207a is held by four ligands from "
"<i>both</i> proteins \u2014 a Cys\u2082His\u2082 clasp. <b>Right (2CA):</b> the two nesprin cysteines are Ala; "
"across all 5 models the AKAP6 histidines never coordinate Zn and the N-terminus detaches.</p>\n"
"    <h2>WT Zn coordination</h2>\n"
"    <table><tr><td class=\"mono\">nesprin Cys27</td><td class=\"mono\">1.82 \u00c5</td></tr>\n"
"      <tr><td class=\"mono\">AKAP6 His822</td><td class=\"mono\">2.01 \u00c5</td></tr>\n"
"      <tr><td class=\"mono\">AKAP6 His879</td><td class=\"mono\">2.69 \u00c5</td></tr>\n"
"      <tr><td class=\"mono\">nesprin Cys25</td><td class=\"mono\">2.87 \u00c5</td></tr></table>\n"
"    <h2>Zn\u2194AKAP6 PAE (all 5 models)</h2>\n"
"    <table><tr><td>WT</td><td class=\"mono\">2.2 \u00c5</td></tr>\n"
"      <tr><td>2CA</td><td class=\"mono\">10.6\u201324.7 \u00c5</td></tr></table>\n"
"    <p class=\"muted\" style=\"margin-top:6px\">Interface still forms in both (ipTM \u2248 0.5; nesprin\u2194AKAP6 PAE \u2248 1.5 \u00c5): "
"the spectrin contact (Contact 1) is intact; only the zinc clasp (Contact 2) is lost. "
"A separation-of-function mutant.</p>\n"
"    <p class=\"muted\">Independent predictions &mdash; no global overlay is shown (AKAP6 curvature differs run-to-run). "
"His822/His879 is an AF3 prediction to test at the bench (e.g. AKAP6 H822A/H879A).</p>\n"
"  </aside>\n"
"</div></div>\n"
"<script type=\"application/base64\" id=\"d_wt\">" + DWT + "</script>\n"
"<script type=\"application/base64\" id=\"d_mut0\">" + DM0 + "</script>\n"
"<script type=\"application/base64\" id=\"d_mut2\">" + DM2 + "</script>\n"
+ LIB + "\n<script>\n" + APP + "\n</script>\n</body></html>\n"
)

with open(OUT, "w", encoding="utf-8") as f:
    f.write(OUT_HTML)
print("wrote", OUT, "(%.2f MB)" % (len(OUT_HTML)/1e6))
