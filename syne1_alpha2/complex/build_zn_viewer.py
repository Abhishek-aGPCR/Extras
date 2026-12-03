#!/usr/bin/env python3
"""Assemble a self-contained 3Dmol.js viewer of the AF3 zinc site into complex/af3_zinc_site.html.
Embeds the model_0.cif coordinates inline; loads 3Dmol from CDN (cdnjs->jsdelivr->unpkg fallback)."""
from pathlib import Path

COMPLEX = Path(__file__).resolve().parent
cif = (COMPLEX / "af3_output/nesWT_SR1_585_880_Zn/model_0.cif").read_text()
assert "</script" not in cif.lower()

HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Zinc Bridge</title>
<meta name="description" content="AlphaFold3 model of the Zn2+-bridged nesprin-1a2 / AKAP6 first-spectrin-repeat interface: a 2-Cys/2-His intermolecular zinc site (nesprin C25/C27 + AKAP6 H822/H879).">
<style>
  :root{
    --bg:#0d1117; --panel:#161b22cc; --border:#30363d; --fg:#e6edf3; --muted:#9da7b3;
    --nes:#4fd1c5; --akap:#f6ad55; --zn:#c4a7f5; --sulfur:#f2c94c; --nitro:#6ea8ff; --line:#e8c35a;
  }
  :root:not([data-theme="light"]){ color-scheme:dark; }
  @media (prefers-color-scheme: light){
    :root:not([data-theme="dark"]){
      --bg:#0d1117; --panel:#161b22cc; --fg:#e6edf3; --muted:#9da7b3;
    } /* keep the molecular view dark in both schemes for contrast */
  }
  *{box-sizing:border-box}
  html,body{margin:0;height:100%;background:var(--bg);color:var(--fg);
    font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;}
  #viewport{position:fixed;inset:0;width:100vw;height:100vh;}
  .overlay{position:fixed;z-index:5;background:var(--panel);border:1px solid var(--border);
    border-radius:10px;padding:12px 14px;backdrop-filter:blur(6px);-webkit-backdrop-filter:blur(6px);}
  #title{top:14px;left:14px;max-width:min(92vw,520px);}
  #title h1{margin:0 0 2px;font-size:15px;letter-spacing:.2px;}
  #title p{margin:0;font-size:12px;color:var(--muted);line-height:1.5;}
  #legend{top:14px;right:14px;font-size:12px;line-height:1.9;}
  #legend .sw{display:inline-block;width:11px;height:11px;border-radius:3px;margin-right:7px;vertical-align:-1px;}
  #controls{bottom:14px;left:14px;display:flex;gap:8px;flex-wrap:wrap;background:none;border:none;padding:0;backdrop-filter:none;}
  #controls button{font:inherit;font-size:12px;color:var(--fg);background:var(--panel);
    border:1px solid var(--border);border-radius:8px;padding:7px 11px;cursor:pointer;}
  #controls button:hover{border-color:var(--nes);}
  #caption{bottom:14px;right:14px;max-width:min(92vw,430px);font-size:11.5px;line-height:1.6;color:var(--muted);}
  #caption b{color:var(--fg);} #caption .mono{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;}
  #fallback{display:none;position:fixed;inset:0;z-index:9;padding:8vh 6vw;overflow:auto;}
  #fallback h2{color:var(--akap);} #fallback table{border-collapse:collapse;margin:10px 0;}
  #fallback td{border:1px solid var(--border);padding:5px 10px;font-family:ui-monospace,monospace;font-size:13px;}
  @media (max-width:640px){
    #legend{display:none;} #caption{max-width:72vw;} #title{max-width:72vw;}
  }
</style>
</head>
<body>
<div id="viewport"></div>

<div class="overlay" id="title">
  <h1>A zinc bridge joins nesprin-1&alpha;2 to AKAP6</h1>
  <p>AlphaFold3 top model &mdash; a <b style="color:var(--fg)">2-Cys / 2-His</b> intermolecular zinc site
     stitches the nesprin-1&alpha;2 CxCD N-terminus (<span style="color:var(--nes)">chain A</span>)
     to the AKAP6 first spectrin repeat (<span style="color:var(--akap)">chain B</span>). Drag to rotate; scroll to zoom.</p>
</div>

<div class="overlay" id="legend">
  <div><span class="sw" style="background:var(--nes)"></span>nesprin-1&alpha;2 (1&ndash;450)</div>
  <div><span class="sw" style="background:var(--akap)"></span>AKAP6 / m&beta;AKAP (585&ndash;880)</div>
  <div><span class="sw" style="background:var(--zn)"></span>Zn<sup>2+</sup></div>
  <div><span class="sw" style="background:var(--sulfur)"></span>Cys S&gamma; &nbsp;<span class="sw" style="background:var(--nitro)"></span>His N</div>
</div>

<div class="overlay" id="controls">
  <button id="btnSite">Zinc site</button>
  <button id="btnAll">Whole complex</button>
  <button id="btnSpin">Spin</button>
  <button id="btnLabels">Labels</button>
</div>

<div class="overlay" id="caption">
  <b>Zn coordination (model_0.cif):</b>
  <span class="mono">AKAP6 His822 N&epsilon;2 1.63&#8239;&Aring; &middot; nesprin Cys27 S&gamma; 2.41&#8239;&Aring; &middot;
  nesprin Cys25 S&gamma; 2.46&#8239;&Aring; &middot; AKAP6 His879 N&delta;1 2.31&#8239;&Aring;</span>.
  Cys&ndash;Zn&ndash;Cys = <b>108.3&deg;</b> (tetrahedral ideal 109.5&deg;); distorted tetrahedron.
  <i>AF3 places metals geometrically, not with QM &mdash; ligand identity is firm; the 1.63&#8239;&Aring; distance
  is unphysically short and the exact metrics are approximate (site pLDDT ~61&ndash;75).</i>
</div>

<div id="fallback">
  <h2>3D viewer could not load</h2>
  <p>The 3Dmol.js library did not load (no network, or a blocked CDN). The result it would show:</p>
  <p><b>A tetrahedral 2-Cys / 2-His intermolecular zinc site.</b></p>
  <table>
    <tr><td>AKAP6 His822 N&epsilon;2</td><td>1.63 &Aring;</td></tr>
    <tr><td>nesprin Cys27 S&gamma;</td><td>2.41 &Aring;</td></tr>
    <tr><td>nesprin Cys25 S&gamma;</td><td>2.46 &Aring;</td></tr>
    <tr><td>AKAP6 His879 N&delta;1</td><td>2.31 &Aring;</td></tr>
  </table>
  <p>nesprin C25/C27 = CxCD-motif thiolates; AKAP6 H822/H879 = first-spectrin-repeat imidazoles.
     Open this file in a browser with internet to see the interactive structure.</p>
</div>

<script id="cif" type="text/plain">__CIF__</script>
<script>
(function(){
  var CDNS = [
    "https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.1.0/3Dmol-min.js",
    "https://cdn.jsdelivr.net/npm/3dmol@2.1.0/build/3Dmol-min.js",
    "https://unpkg.com/3dmol@2.1.0/build/3Dmol-min.js"
  ];
  function load(i){
    if(i>=CDNS.length){ document.getElementById("fallback").style.display="block"; return; }
    var s=document.createElement("script"); s.src=CDNS[i];
    s.onload=function(){ (window.$3Dmol)?build():load(i+1); };
    s.onerror=function(){ load(i+1); };
    document.head.appendChild(s);
  }

  // biological labels: model resi -> display name (AKAP6 chain B is numbered 1..296 = 585..880)
  var LIG = [
    {sel:{chain:"A",resi:25,atom:"SG"},  name:"Cys25",  bg:"#2f7d76"},
    {sel:{chain:"A",resi:27,atom:"SG"},  name:"Cys27",  bg:"#2f7d76"},
    {sel:{chain:"B",resi:238,atom:"NE2"},name:"His822", bg:"#b9772f"},
    {sel:{chain:"B",resi:295,atom:"ND1"},name:"His879", bg:"#b9772f"}
  ];
  var SITE = {or:[{chain:"C"},{chain:"A",resi:[25,27]},{chain:"B",resi:[238,295]}]};
  var viewer, labelsOn=true, spinning=false;

  function drawLabels(){
    var m=viewer.getModel();
    var zn=m.selectedAtoms({chain:"C"})[0];
    if(zn) viewer.addLabel("Zn²⁺",{position:{x:zn.x,y:zn.y,z:zn.z},fontSize:13,
      fontColor:"#ffffff",backgroundColor:"#7d5fb2",backgroundOpacity:0.92,inFront:true,borderThickness:0});
    LIG.forEach(function(L){
      var a=m.selectedAtoms(L.sel)[0]; if(!a) return;
      viewer.addLabel(L.name,{position:{x:a.x,y:a.y,z:a.z},fontSize:12,fontColor:"#ffffff",
        backgroundColor:L.bg,backgroundOpacity:0.92,inFront:true,borderThickness:0});
    });
  }

  function build(){
    try{
      var cif=document.getElementById("cif").textContent;
      viewer=$3Dmol.createViewer("viewport",{backgroundColor:"#0d1117"});
      viewer.addModel(cif,"cif");
      viewer.setStyle({chain:"A"},{cartoon:{color:"#4fd1c5",opacity:0.95}});
      viewer.setStyle({chain:"B"},{cartoon:{color:"#f6ad55",opacity:0.95}});
      viewer.setStyle({chain:"C"},{sphere:{color:"#c4a7f5",scale:0.42}});
      // ligand side chains as CPK/Jmol element-coloured sticks (S yellow, N blue)
      viewer.addStyle({or:[{chain:"A",resi:[25,27]},{chain:"B",resi:[238,295]}]},
                      {stick:{radius:0.17,colorscheme:"Jmol"}});
      var m=viewer.getModel();
      var zn=m.selectedAtoms({chain:"C"})[0];
      var znp={x:zn.x,y:zn.y,z:zn.z};
      LIG.forEach(function(L){
        var a=m.selectedAtoms(L.sel)[0]; if(!a) return;
        viewer.addCylinder({start:znp,end:{x:a.x,y:a.y,z:a.z},radius:0.06,
                            color:"#e8c35a",dashed:true,fromCap:1,toCap:1});
      });
      drawLabels();
      viewer.zoomTo(SITE); viewer.zoom(0.82); viewer.render();

      document.getElementById("btnSite").onclick=function(){viewer.zoomTo(SITE);viewer.zoom(0.82);viewer.render();};
      document.getElementById("btnAll").onclick =function(){viewer.zoomTo();viewer.render();};
      document.getElementById("btnSpin").onclick=function(){spinning=!spinning;viewer.spin(spinning?"y":false);};
      document.getElementById("btnLabels").onclick=function(){
        labelsOn=!labelsOn; viewer.removeAllLabels(); if(labelsOn) drawLabels(); viewer.render();
      };
    }catch(e){
      document.getElementById("fallback").style.display="block";
      if(window.console) console.error("zinc viewer build failed:", e);
    }
  }
  load(0);
})();
</script>
</body>
</html>
"""

out = COMPLEX / "af3_zinc_site.html"
out.write_text(HTML.replace("__CIF__", cif))
print(f"wrote {out}  ({out.stat().st_size/1024:.0f} KB)")
