#!/usr/bin/env python3
"""Build self-contained 3Dmol.js pages for the nesprin-1a2 / AKAP6 two-contact model.
Usage: python3 -I build_viz.py <model.cif> <3Dmol-min.js> <coords.json> <outdir>
Writes complex_fig.html (2-panel static figure) and complex_interactive.html (viewer).
"""
import sys, json
cif_path, lib_path, coords_path, outdir = sys.argv[1:5]
CIF = open(cif_path).read()
LIB = open(lib_path).read()
C = json.load(open(coords_path))
cif_js = json.dumps(CIF)
zn = C["zn"]; c1 = C["contact1_centroid"]; c2 = C["contact2_centroid"]
mid = [(c1[i] + c2[i]) / 2 for i in range(3)]
lig = C["ligands"]

def pos(p): return "{x:%.3f,y:%.3f,z:%.3f}" % (p[0], p[1], p[2])

CONSTS = """
const NES='#2a9d8f', AK='#e76f51', ZN='#6f7378';
const ZNPOS=%s, C1POS=%s, MIDPOS=%s;
const TNES='#1f7a6d', TAK='#b5461f';   // darker label text for readability on white
const CLASP=[
 {resi:'Cys25', chain:'nesprin', color:NES, tcol:TNES, pos:%s, d:%.2f},
 {resi:'Cys27', chain:'nesprin', color:NES, tcol:TNES, pos:%s, d:%.2f},
 {resi:'His822', chain:'AKAP6', color:AK, tcol:TAK, pos:%s, d:%.2f},
 {resi:'His879', chain:'AKAP6', color:AK, tcol:TAK, pos:%s, d:%.2f}
];
function baseCartoon(v){
  v.setStyle({chain:'A'},{cartoon:{color:NES,opacity:0.5}});
  v.setStyle({chain:'B'},{cartoon:{color:AK,opacity:0.5}});
  v.setStyle({chain:'C'},{sphere:{color:ZN,radius:1.05}});
}
function markContacts(v){
  v.addStyle({chain:'A',resi:'277-449'},{cartoon:{color:NES,opacity:1.0}});
  v.addStyle({chain:'B',resi:'491-559'},{cartoon:{color:AK,opacity:1.0}});
  v.addStyle({chain:'A',resi:'5-43'},{cartoon:{color:NES,opacity:1.0}});
  v.addStyle({chain:'B',resi:'178-300'},{cartoon:{color:AK,opacity:1.0}});
  v.addStyle({chain:'A',resi:[25,27]},{stick:{color:NES,radius:0.3}});
  v.addStyle({chain:'B',resi:[238,295]},{stick:{color:AK,radius:0.3}});
}
""" % (pos(zn), pos(c1), pos(mid),
       pos(lig['nesprin Cys25']['xyz']), lig['nesprin Cys25']['zn_dist_A'],
       pos(lig['nesprin Cys27']['xyz']), lig['nesprin Cys27']['zn_dist_A'],
       pos(lig['AKAP6 His822']['xyz']), lig['AKAP6 His822']['zn_dist_A'],
       pos(lig['AKAP6 His879']['xyz']), lig['AKAP6 His879']['zn_dist_A'])

# ---------------- static two-panel figure ----------------
FIG = """<!DOCTYPE html><html><head><meta charset="utf-8"><title>two-contact model</title>
<script>__LIB__</script><style>
 html,body{margin:0;background:#fff;font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;color:#1a1a1a}
 .wrap{width:1440px}
 .title{padding:14px 20px 8px}
 .title h1{font-size:20px;margin:0 0 3px}.title p{font-size:13px;margin:0;color:#555}
 .panels{display:flex}
 .panel{position:relative;width:719px;height:600px}
 .vp{width:719px;height:600px;position:relative}
 .cap{position:absolute;left:16px;top:12px;z-index:5;font-size:15px;font-weight:650}
 .cap small{display:block;font-weight:400;font-size:11.5px;color:#666;margin-top:1px}
 .legend{position:absolute;left:16px;bottom:14px;z-index:5;font-size:12px;background:rgba(255,255,255,.85);
    padding:7px 10px;border-radius:7px;border:1px solid #e3e3e3;line-height:1.6}
 .sw{display:inline-block;width:11px;height:11px;border-radius:2px;vertical-align:-1px;margin-right:5px}
 .foot{padding:6px 20px 12px;font-size:11px;color:#8a8a8a;border-top:1px solid #f0f0f0}
 .divider{width:1px;background:#ececec}
</style></head><body><div class="wrap">
 <div class="title"><h1>The nesprin-1&alpha;2 &ndash; AKAP6 interface is bipartite</h1>
   <p>AlphaFold3 model (nesprin-1&alpha;2 1&ndash;450 + AKAP6 585&ndash;1187 + Zn&sup2;&#8314;). Two tethers ~135&nbsp;&#8491; apart, formed independently.</p></div>
 <div class="panels">
  <div class="panel"><div class="cap">Overview &mdash; two independent contacts<small>opaque = the two contact patches; translucent = rest of each chain</small></div>
    <div class="vp" id="ov"></div>
    <div class="legend"><span class="sw" style="background:#2a9d8f"></span>nesprin-1&alpha;2 (1&ndash;450)<br>
      <span class="sw" style="background:#e76f51"></span>AKAP6 / mAKAP (585&ndash;1187)<br>
      <span class="sw" style="background:#6f7378"></span>Zn&sup2;&#8314;</div></div>
  <div class="divider"></div>
  <div class="panel"><div class="cap">Contact 2 &mdash; the zinc clasp<small>2 Cys (nesprin) + 2 His (AKAP6) coordinate one Zn&sup2;&#8314;</small></div>
    <div class="vp" id="cl"></div>
    <div class="legend">Zn&sup2;&#8314; coordination (&#8491;)<br>
      <span class="sw" style="background:#2a9d8f"></span>Cys27 1.82 &middot; Cys25 2.87<br>
      <span class="sw" style="background:#e76f51"></span>His822 2.01 &middot; His879 2.69</div></div>
 </div>
 <div class="foot"><b>Contact 1</b> (constitutive, no Zn): nesprin spectrin 277&ndash;449 &harr; AKAP6 Spectrin-2 (1075&ndash;1143) &mdash; the published Pare&nbsp;2005 contact. &nbsp;&nbsp;<b>Contact 2</b> (&alpha;2-specific): the zinc clasp &mdash; novel.</div>
</div>
<script>
const CIFDATA=__CIF__;
__CONSTS__
function overview(){
  const v=$3Dmol.createViewer(document.getElementById('ov'),{backgroundColor:'white'});
  v.addModel(CIFDATA,'cif'); baseCartoon(v); markContacts(v);
  v.addLabel('Contact 1',{position:C1POS,backgroundColor:AK,backgroundOpacity:0.92,fontColor:'white',fontSize:15,borderThickness:0,inFront:true});
  v.addLabel('Contact 2',{position:ZNPOS,backgroundColor:NES,backgroundOpacity:0.92,fontColor:'white',fontSize:15,borderThickness:0,inFront:true});
  v.addCylinder({start:C1POS,end:ZNPOS,radius:0.12,dashed:true,fromCap:1,toCap:1,color:'#555'});
  v.addLabel('≈135 Å',{position:MIDPOS,backgroundColor:'#333',backgroundOpacity:0.9,fontColor:'white',fontSize:13,borderThickness:0,inFront:true});
  v.zoomTo(); v.rotate(ROT_Y,'y'); v.rotate(ROT_X,'x'); v.zoom(ZOOM_OV); v.render(); return v;
}
function clasp(){
  const v=$3Dmol.createViewer(document.getElementById('cl'),{backgroundColor:'white'});
  v.addModel(CIFDATA,'cif');
  v.setStyle({},{});
  v.setStyle({chain:'A',resi:'5-43'},{cartoon:{color:NES,opacity:0.16}});
  v.setStyle({chain:'B',resi:'178-310'},{cartoon:{color:AK,opacity:0.16}});
  v.addStyle({chain:'A',resi:[25,27]},{stick:{color:NES,radius:0.2}});
  v.addStyle({chain:'B',resi:[238,295]},{stick:{color:AK,radius:0.2}});
  v.setStyle({chain:'C'},{sphere:{color:ZN,radius:0.7}});
  CLASP.forEach(function(L){
    v.addCylinder({start:ZNPOS,end:L.pos,radius:0.05,dashed:true,fromCap:1,toCap:1,color:'#777'});
    v.addLabel(L.resi,{position:L.pos,backgroundColor:'white',backgroundOpacity:0.55,fontColor:L.tcol,fontSize:13,borderThickness:0,inFront:true});
  });
  v.addLabel('Zn²⁺',{position:ZNPOS,backgroundColor:'#333',backgroundOpacity:0.85,fontColor:'white',fontSize:12,borderThickness:0,inFront:true});
  v.zoomTo({chain:'A',resi:[25,27]}); v.zoom(ZOOM_CL); v.render(); return v;
}
const ROT_Y=__ROTY__, ROT_X=__ROTX__, ZOOM_OV=__ZOV__, ZOOM_CL=__ZCL__;
overview(); clasp(); window.__ready=true;
</script></body></html>"""

# tunable camera params (adjusted after first screenshot)
params = dict(ROTY="90", ROTX="10", ZOV="1.3", ZCL="0.45")
fig = (FIG.replace("__LIB__", LIB).replace("__CIF__", cif_js).replace("__CONSTS__", CONSTS)
          .replace("__ROTY__", params["ROTY"]).replace("__ROTX__", params["ROTX"])
          .replace("__ZOV__", params["ZOV"]).replace("__ZCL__", params["ZCL"]))
open(outdir + "/complex_fig.html", "w").write(fig)
print("wrote complex_fig.html", len(fig), "bytes")

# ---------------- interactive single-viewer page ----------------
INTER = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>nesprin-1α2 – AKAP6 complex (interactive)</title>
<script>__LIB__</script><style>
 :root{--nes:#2a9d8f;--ak:#e76f51}
 *{box-sizing:border-box}
 html,body{margin:0;height:100%;font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;color:#1c1c1c;background:#fafafa}
 #app{display:flex;flex-direction:column;height:100vh}
 header{padding:10px 16px;border-bottom:1px solid #e7e7e7;background:#fff}
 header h1{font-size:16px;margin:0 0 2px}header p{margin:0;font-size:12px;color:#666}
 .body{flex:1;display:flex;min-height:0}
 #viewer{flex:1;position:relative;min-width:0;background:#fff}
 aside{width:290px;border-left:1px solid #e7e7e7;background:#fff;padding:12px 14px;overflow:auto;font-size:12.5px;line-height:1.5}
 .btns{display:flex;flex-wrap:wrap;gap:6px;margin-bottom:10px}
 button{font:inherit;font-size:12px;padding:6px 10px;border:1px solid #d6d6d6;background:#fff;border-radius:6px;cursor:pointer}
 button:hover{background:#f2f2f2}button.on{background:#1c1c1c;color:#fff;border-color:#1c1c1c}
 .sw{display:inline-block;width:11px;height:11px;border-radius:2px;vertical-align:-1px;margin-right:5px}
 h2{font-size:12.5px;margin:12px 0 5px;text-transform:uppercase;letter-spacing:.03em;color:#555}
 table{border-collapse:collapse;width:100%;font-size:11.5px}td,th{text-align:left;padding:2px 4px;border-bottom:1px solid #eee;vertical-align:top}
 .muted{color:#888}.mono{font-family:ui-monospace,Menlo,Consolas,monospace}
 @media(max-width:720px){.body{flex-direction:column}aside{width:auto;border-left:none;border-top:1px solid #e7e7e7;max-height:44vh}}
</style></head><body><div id="app">
 <header><h1>nesprin-1&alpha;2 &ndash; AKAP6 complex &mdash; bipartite interface</h1>
   <p>AlphaFold3 (nesprin-1&alpha;2 1&ndash;450 + AKAP6 585&ndash;1187 + Zn&sup2;&#8314;). Drag to rotate &middot; scroll to zoom.</p></header>
 <div class="body">
   <div id="viewer"></div>
   <aside>
     <div class="btns">
       <button id="b-ov" class="on" onclick="setView('ov')">Overview</button>
       <button id="b-c1" onclick="setView('c1')">Contact 1</button>
       <button id="b-c2" onclick="setView('c2')">Zinc clasp</button>
       <button id="b-spin" onclick="toggleSpin()">Spin</button>
     </div>
     <div><span class="sw" style="background:var(--nes)"></span>nesprin-1&alpha;2 &nbsp;
       <span class="sw" style="background:var(--ak)"></span>AKAP6 &nbsp;
       <span class="sw" style="background:#6f7378"></span>Zn&sup2;&#8314;</div>
     <h2>The two contacts</h2>
     <table><tr><th></th><th>Contact 1</th><th>Contact 2</th></tr>
       <tr><td class="muted">nesprin</td><td>spectrin 277&ndash;449</td><td>N-term 5&ndash;43 (CxCD)</td></tr>
       <tr><td class="muted">AKAP6</td><td>Spectrin-2 1075&ndash;1143</td><td>Spectrin-1 His822/His879</td></tr>
       <tr><td class="muted">bond</td><td>spectrin&ndash;spectrin</td><td>Zn&sup2;&#8314; clasp</td></tr>
       <tr><td class="muted">zinc?</td><td>no</td><td><b>yes</b></td></tr>
       <tr><td class="muted">source</td><td>Pare 2005</td><td><b>novel</b></td></tr></table>
     <p class="muted" style="margin-top:8px">The two patches sit ~135&nbsp;&#8491; apart and share no residues &mdash; a constitutive spectrin anchor plus a zinc-gated, &alpha;2-specific reinforcement.</p>
     <h2>Zn&sup2;&#8314; coordination</h2>
     <table><tr><td class="mono">nesprin Cys27</td><td class="mono">1.82 &#8491;</td></tr>
       <tr><td class="mono">nesprin Cys25</td><td class="mono">2.87 &#8491;</td></tr>
       <tr><td class="mono">AKAP6 His822</td><td class="mono">2.01 &#8491;</td></tr>
       <tr><td class="mono">AKAP6 His879</td><td class="mono">2.69 &#8491;</td></tr></table>
     <p class="muted" style="margin-top:10px;font-size:11px">Model-based hypothesis (AF3 + published biochemistry); not experimental proof.</p>
   </aside>
 </div></div>
<script>
const CIFDATA=__CIF__;
__CONSTS__
let spinning=false;
const v=$3Dmol.createViewer(document.getElementById('viewer'),{backgroundColor:'white'});
v.addModel(CIFDATA,'cif');
function dashesAndLabels(){
  CLASP.forEach(function(L){
    v.addCylinder({start:ZNPOS,end:L.pos,radius:0.05,dashed:true,fromCap:1,toCap:1,color:'#777'});
    v.addLabel(L.resi,{position:L.pos,backgroundColor:'white',backgroundOpacity:0.55,fontColor:L.tcol,fontSize:12,borderThickness:0,inFront:true});
  });
  v.addLabel('Zn²⁺',{position:ZNPOS,backgroundColor:'#333',backgroundOpacity:0.85,fontColor:'white',fontSize:12,borderThickness:0,inFront:true});
}
function setView(which){
  ['ov','c1','c2'].forEach(k=>document.getElementById('b-'+k).classList.toggle('on',k===which));
  v.removeAllLabels(); v.removeAllShapes(); v.setStyle({},{});
  if(which==='ov'){
    baseCartoon(v); markContacts(v);
    v.addLabel('Contact 1',{position:C1POS,backgroundColor:AK,backgroundOpacity:0.92,fontColor:'white',fontSize:14,borderThickness:0,inFront:true});
    v.addLabel('Contact 2',{position:ZNPOS,backgroundColor:NES,backgroundOpacity:0.92,fontColor:'white',fontSize:14,borderThickness:0,inFront:true});
    v.addCylinder({start:C1POS,end:ZNPOS,radius:0.12,dashed:true,fromCap:1,toCap:1,color:'#555'});
    v.addLabel('≈135 Å',{position:MIDPOS,backgroundColor:'#333',backgroundOpacity:0.9,fontColor:'white',fontSize:12,borderThickness:0,inFront:true});
    v.zoomTo();
  } else if(which==='c1'){
    v.setStyle({chain:'A'},{cartoon:{color:NES,opacity:0.25}});
    v.setStyle({chain:'B'},{cartoon:{color:AK,opacity:0.25}});
    v.addStyle({chain:'A',resi:'277-449'},{cartoon:{color:NES,opacity:1.0}});
    v.addStyle({chain:'B',resi:'491-559'},{cartoon:{color:AK,opacity:1.0}});
    v.zoomTo({chain:'B',resi:'491-559'}); v.zoom(0.8);
  } else {
    v.setStyle({chain:'A',resi:'5-43'},{cartoon:{color:NES,opacity:0.16}});
    v.setStyle({chain:'B',resi:'178-310'},{cartoon:{color:AK,opacity:0.16}});
    v.addStyle({chain:'A',resi:[25,27]},{stick:{color:NES,radius:0.2}});
    v.addStyle({chain:'B',resi:[238,295]},{stick:{color:AK,radius:0.2}});
    v.setStyle({chain:'C'},{sphere:{color:ZN,radius:0.7}});
    dashesAndLabels();
    v.zoomTo({chain:'A',resi:[25,27]}); v.zoom(0.5);
  }
  v.render();
}
function toggleSpin(){spinning=!spinning;document.getElementById('b-spin').classList.toggle('on',spinning);v.spin(spinning?'y':false);}
setView('ov'); window.__ready=true;
</script></body></html>"""
inter = (INTER.replace("__LIB__", LIB).replace("__CIF__", cif_js).replace("__CONSTS__", CONSTS))
open(outdir + "/complex_interactive.html", "w").write(inter)
print("wrote complex_interactive.html", len(inter), "bytes")
