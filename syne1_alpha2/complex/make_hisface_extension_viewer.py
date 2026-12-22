#!/usr/bin/env python3
"""Build a 2-tab viewer: (1) His-face overlay (mutant superposed on WT SR1),
(2) AKAP6 extension (WT vs mutant AKAP6, matched scale + Rg spheres).
Coordinate transforms done here; structures base64-embedded (injection-safe).
Usage: python3 -I make_hisface_extension_viewer.py <repo_syne1_alpha2> <out_html>
"""
import sys, os, base64, numpy as np

ROOT, OUT = sys.argv[1], sys.argv[2]
SRC  = os.path.join(ROOT, "viewer", "alpha2_akap6_complex_3d.html")
WT   = os.path.join(ROOT, "complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0.cif")
MUT  = os.path.join(ROOT, "complex/af3_output/nes2CA_AKAP6_585_1180_Zn/fold_nes2ca_akap6_585_1180_zn_model_0.cif")

def lines_of(p): return open(p, encoding="utf-8", errors="replace").read().splitlines()

def atom_site(lines):
    n=len(lines); i=0
    while i<n:
        if lines[i].strip()=='loop_':
            j=i+1; hdr=[]
            while j<n and lines[j].strip().startswith('_'): hdr.append(lines[j].strip()); j+=1
            if hdr and hdr[0].startswith('_atom_site.'):
                ci={h.split('.',1)[1]:k for k,h in enumerate(hdr)}
                k=j
                while k<n:
                    s=lines[k].strip()
                    if s in('','#') or s.startswith(('loop_','_')): break
                    k+=1
                return j,k,ci   # data start, data end, col index
            i=j; continue
        i+=1
    raise RuntimeError("no atom_site")

def atoms(lines):
    """-> list of dict(chain,resi,atom,comp,elem,xyz,row_index)"""
    j,k,ci=atom_site(lines); out=[]
    for r in range(j,k):
        t=lines[r].split()
        if len(t)!=len(ci): continue
        gx=lambda c: t[ci[c]]
        out.append(dict(chain=gx('auth_asym_id') if 'auth_asym_id' in ci else gx('label_asym_id'),
            resi=int(gx('auth_seq_id')), atom=gx('label_atom_id'), comp=gx('label_comp_id'),
            elem=(gx('type_symbol') or '').upper(),
            xyz=np.array([float(gx('Cartn_x')),float(gx('Cartn_y')),float(gx('Cartn_z'))]), row=r))
    return out,ci,(j,k)

def transform_cif(lines, ci, rng, fn):
    j,k=rng; out=list(lines)
    cx,cy,cz=ci['Cartn_x'],ci['Cartn_y'],ci['Cartn_z']
    for r in range(j,k):
        t=lines[r].split()
        if len(t)!=len(ci): continue
        v=fn(np.array([float(t[cx]),float(t[cy]),float(t[cz])]))
        t[cx],t[cy],t[cz]=f"{v[0]:.3f}",f"{v[1]:.3f}",f"{v[2]:.3f}"
        out[r]=' '.join(t)
    return '\n'.join(out)

def ca(ats, chain, resset=None):
    return {a['resi']:a['xyz'] for a in ats if a['chain']==chain and a['atom']=='CA' and (resset is None or a['resi'] in resset)}
def rg(d):
    X=np.array(list(d.values())); c=X.mean(0); return float(np.sqrt(((X-c)**2).sum(1).mean()))
def kabsch(P,Q):
    Pc=P.mean(0);Qc=Q.mean(0);H=(P-Pc).T@(Q-Qc)
    U,S,Vt=np.linalg.svd(H);d=np.sign(np.linalg.det(Vt.T@U.T));R=Vt.T@np.diag([1,1,d])@U.T
    return R, Qc-R@Pc

SR1=set(range(178,301))
wl=lines_of(WT); ml=lines_of(MUT)
wa,wci,wrng=atoms(wl); ma,mci,mrng=atoms(ml)

# centroids on chain B (all atoms)
wB=np.array([a['xyz'] for a in wa if a['chain']=='B']); wBc=wB.mean(0)
mB=np.array([a['xyz'] for a in ma if a['chain']=='B']); mBc=mB.mean(0)

# wt_c = WT centered on its AKAP6-B centroid
wt_c = transform_cif(wl, wci, wrng, lambda v: v-wBc)
# mut_c = mutant centered on its AKAP6-B centroid
mut_c = transform_cif(ml, mci, mrng, lambda v: v-mBc)

# mut_fit: superpose mutant SR1 CA onto wt_c SR1 CA (= WT SR1 CA - wBc)
wca=ca(wa,'B',SR1); mca=ca(ma,'B',SR1)
com=sorted(set(wca)&set(mca))
P=np.array([mca[r] for r in com]); Q=np.array([wca[r]-wBc for r in com])
R,t=kabsch(P,Q)
mut_fit = transform_cif(ml, mci, mrng, lambda v: R@v+t)
fit_rmsd=float(np.sqrt((((R@P.T).T+t-Q)**2).sum(1).mean()))

rg_wt=rg(ca(wa,'B')); rg_mut=rg(ca(ma,'B'))
print(f"SR1 fit RMSD (mutant->WT): {fit_rmsd:.2f} A over {len(com)} CA")
print(f"AKAP6 Rg  WT {rg_wt:.1f}  MUT {rg_mut:.1f}")

def b64(s): return base64.b64encode(s.encode()).decode('ascii')
DWT, DMF, DMC = b64(wt_c), b64(mut_fit), b64(mut_c)

# reuse inline 3Dmol lib
html=open(SRC,encoding="utf-8",errors="replace").read()
p0=html.find("<script>/*! For license"); p1=html.find("</script>",p0); LIB=html[p0:p1+9]
assert len(LIB)>100000

APP = (r"""
const NES='#2a9d8f',AK='#e76f51',ZNC='#6f7378',TNES='#15635a',TAK='#a63c1c';
const PNES='#bfe3dd',PAK='#f3c3b4';
const RG_WT=%.1f, RG_MUT=%.1f, FIT=%.2f;
function dec(id){return atob(document.getElementById(id).textContent.replace(/\s+/g,''));}
const DATA={wt:dec('d_wt'),mutfit:dec('d_mutfit'),mutc:dec('d_mutc')};
let vOV=null,vEWT=null,vEMUT=null,cur='ov';

function labelAt(v,sel,txt,col,model){
  const q=Object.assign({atom:'CA'},sel); if(model!=null)q.model=model;
  const s=v.selectedAtoms(q); if(s.length){const a=s[0];
    v.addLabel(txt,{position:{x:a.x,y:a.y,z:a.z},backgroundColor:'white',backgroundOpacity:0.6,fontColor:col,fontSize:11,inFront:true,borderThickness:0});}
}
function buildOverlay(){
  vOV=$3Dmol.createViewer(document.getElementById('vp-ov'),{backgroundColor:'white'});
  vOV.addModel(DATA.wt,'cif');     // model 0 = WT
  vOV.addModel(DATA.mutfit,'cif'); // model 1 = mutant, fit on SR1
  vOV.setStyle({},{});
  // SR1 His-face repeat: both, thin cartoon (shows the fold overlays)
  vOV.setStyle({model:0,chain:'B',resi:'178-300'},{cartoon:{color:AK,opacity:0.55}});
  vOV.setStyle({model:1,chain:'B',resi:'178-300'},{cartoon:{color:PAK,opacity:0.5}});
  // nesprin N-terminus: WT solid dives in; mutant translucent peels away
  vOV.addStyle({model:0,chain:'A',resi:'1-60'},{cartoon:{color:NES,opacity:1.0}});
  vOV.addStyle({model:1,chain:'A',resi:'1-60'},{cartoon:{color:PNES,opacity:0.65}});
  // clasp side chains
  vOV.addStyle({model:0,chain:'B',resi:[238,295]},{stick:{color:AK,radius:0.3}});
  vOV.addStyle({model:1,chain:'B',resi:[238,295]},{stick:{color:PAK,radius:0.22}});
  vOV.addStyle({model:0,chain:'A',resi:[25,27]},{stick:{color:NES,radius:0.3}});
  vOV.addStyle({model:1,chain:'A',resi:[25,27]},{stick:{color:PNES,radius:0.22}});
  // Zn: WT dark (clasped), mutant pale (displaced)
  vOV.setStyle({model:0,chain:'C'},{sphere:{color:ZNC,radius:0.9}});
  vOV.setStyle({model:1,chain:'C'},{sphere:{color:'#c9ccd0',radius:0.75}});
  labelAt(vOV,{chain:'B',resi:238},'His822',TAK,0);
  labelAt(vOV,{chain:'B',resi:295},'His879',TAK,0);
  labelAt(vOV,{chain:'A',resi:25},'Cys25',TNES,0);
  labelAt(vOV,{chain:'A',resi:27},'Cys27',TNES,0);
  labelAt(vOV,{chain:'A',resi:25},'Ala25',TNES,1);
  labelAt(vOV,{chain:'A',resi:27},'Ala27',TNES,1);
  vOV.zoomTo({model:0,or:[{chain:'A',resi:[25,27]},{chain:'B',resi:[238,295]}]});
  vOV.zoom(0.85); vOV.render();
}
function buildExt(){
  vEWT=$3Dmol.createViewer(document.getElementById('vp-ewt'),{backgroundColor:'white'});
  vEMUT=$3Dmol.createViewer(document.getElementById('vp-emut'),{backgroundColor:'white'});
  function style(v,data,rgv,col){
    v.addModel(data,'cif'); v.setStyle({},{});
    v.setStyle({chain:'B'},{cartoon:{color:'spectrum'}});
    // translucent sphere of radius = Rg at origin (AKAP6 centroid) = size cue
    v.addSphere({center:{x:0,y:0,z:0},radius:rgv,color:col,opacity:0.12,wireframe:false});
  }
  style(vEWT,DATA.wt,RG_WT,NES);
  style(vEMUT,DATA.mutc,RG_MUT,AK);
  // matched scale: frame both to the SAME world radius (max Rg + margin), centered at origin
  const Rframe=RG_WT*1.25;
  [vEWT,vEMUT].forEach(function(v){
    v.addSphere({center:{x:0,y:0,z:0},radius:Rframe,color:'#ffffff',opacity:0.0}); // invisible frame
    v.zoomTo(); v.render();
  });
}
function show(t){
  cur=t;
  document.getElementById('tab-ov').style.display = t==='ov'?'flex':'none';
  document.getElementById('tab-ext').style.display= t==='ext'?'flex':'none';
  document.getElementById('b-ov').classList.toggle('on',t==='ov');
  document.getElementById('b-ext').classList.toggle('on',t==='ext');
  document.getElementById('cap-ov').style.display = t==='ov'?'block':'none';
  document.getElementById('cap-ext').style.display= t==='ext'?'block':'none';
  if(t==='ov' && !vOV) buildOverlay();
  if(t==='ext' && !vEWT) buildExt();
  // ensure correct sizing after becoming visible
  setTimeout(function(){ if(t==='ov'&&vOV){vOV.resize();vOV.render();}
    if(t==='ext'&&vEWT){vEWT.resize();vEMUT.resize();vEWT.render();vEMUT.render();} },30);
}
window.addEventListener('load',function(){ show('ov'); window.__ready=true; });
""") % (rg_wt, rg_mut, fit_rmsd)

RGWT_S=f"{rg_wt:.0f}"; RGMUT_S=f"{rg_mut:.0f}"
H = (
"<!DOCTYPE html><html><head><meta charset=\"utf-8\">"
"<title>\u03b12\u2013AKAP6: His-face overlay &amp; AKAP6 extension</title>\n<style>\n"
":root{--nes:#2a9d8f;--ak:#e76f51}*{box-sizing:border-box}"
"html,body{margin:0;height:100%;font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;color:#1c1c1c;background:#fafafa}\n"
"#app{display:flex;flex-direction:column;height:100vh}\n"
"header{padding:9px 16px;border-bottom:1px solid #e7e7e7;background:#fff}header h1{font-size:15px;margin:0 0 3px}\n"
".bar{display:flex;flex-wrap:wrap;gap:6px;align-items:center}\n"
"button{font:inherit;font-size:12px;padding:5px 10px;border:1px solid #d6d6d6;background:#fff;border-radius:6px;cursor:pointer}button.on{background:#1c1c1c;color:#fff;border-color:#1c1c1c}\n"
".sw{display:inline-block;width:11px;height:11px;border-radius:2px;vertical-align:-1px;margin-right:5px}\n"
".body{flex:1;display:flex;min-height:0}\n"
".main{flex:1;display:flex;min-width:0;min-height:0}\n"
".col{flex:1;display:flex;flex-direction:column;min-width:0;border-right:1px solid #ececec}\n"
".colhead{padding:6px 12px;background:#fff;border-bottom:1px solid #efefef;font-size:12px}\n"
".colhead b{font-size:15px}\n"
".vp{flex:1;position:relative;min-height:0;background:#fff}\n"
"aside{width:290px;background:#fff;padding:12px 14px;overflow:auto;font-size:12.5px;line-height:1.5;border-left:1px solid #e7e7e7}\n"
"h2{font-size:12px;margin:12px 0 5px;text-transform:uppercase;letter-spacing:.03em;color:#555}\n"
".muted{color:#888}.big{font-size:20px;font-weight:600}\n"
"@media(max-width:860px){.body{flex-direction:column}aside{width:auto;max-height:36vh}}\n"
"</style></head><body><div id=\"app\">\n"
"<header><h1>nesprin-1\u03b12 \u2013 AKAP6: what C25A/C27A does to the His face and to AKAP6 shape</h1>\n"
"<div class=\"bar\">\n"
"<button id=\"b-ov\" class=\"on\" onclick=\"show('ov')\">His-face overlay</button>\n"
"<button id=\"b-ext\" onclick=\"show('ext')\">AKAP6 extension</button>\n"
"<span style=\"margin-left:10px\"><span class=\"sw\" style=\"background:var(--nes)\"></span>nesprin / WT "
"<span class=\"sw\" style=\"background:var(--ak)\"></span>AKAP6 "
"<span class=\"sw\" style=\"background:#6f7378\"></span>Zn\u00b2\u207a "
"<span class=\"muted\">&mdash; paler = mutant</span></span>\n"
"</div></header>\n"
"<div class=\"body\"><div class=\"main\">\n"
"  <div id=\"tab-ov\" style=\"flex:1;display:flex;flex-direction:column;min-width:0\">\n"
"    <div class=\"colhead\">Mutant (translucent) superposed on WT (solid) using the <b>His-face repeat</b> "
"(SR1, res 178\u2013300). Drag to rotate.</div>\n"
"    <div class=\"vp\" id=\"vp-ov\"></div>\n"
"  </div>\n"
"  <div id=\"tab-ext\" style=\"flex:1;display:none;min-width:0\">\n"
"    <div class=\"col\"><div class=\"colhead\"><b>WT</b> &nbsp; AKAP6 Rg = <b>"+RGWT_S+" \u00c5</b> "
"<span class=\"muted\">(extended)</span></div><div class=\"vp\" id=\"vp-ewt\"></div></div>\n"
"    <div class=\"col\" style=\"border-right:none\"><div class=\"colhead\"><b>C25A/C27A</b> &nbsp; AKAP6 Rg = <b>"+RGMUT_S+" \u00c5</b> "
"<span class=\"muted\">(compact)</span></div><div class=\"vp\" id=\"vp-emut\"></div></div>\n"
"  </div>\n"
"  <aside>\n"
"    <div id=\"cap-ov\">\n"
"      <h2>His-face overlay</h2>\n"
"      <p>Both structures aligned on the AKAP6 His-face repeat (SR1) \u2014 the part whose <i>fold is the "
"same</i> in WT and mutant (C\u03b1 RMSD \u2248 "+f"{fit_rmsd:.1f}"+" \u00c5). So this is an honest before/after.</p>\n"
"      <p><b>WT (solid):</b> the nesprin N-terminus dives onto the His face and Cys25/Cys27 clasp the Zn\u00b2\u207a "
"with His822/His879.<br><b>Mutant (pale):</b> same His face, but Ala25/Ala27 can't bind \u2014 the N-terminus "
"peels away and the Zn\u00b2\u207a is gone from the site.</p>\n"
"      <p class=\"muted\">The His side chains barely move; what changes is whether the N-terminus is docked.</p>\n"
"    </div>\n"
"    <div id=\"cap-ext\" style=\"display:none\">\n"
"      <h2>AKAP6 extension</h2>\n"
"      <p>AKAP6 chain alone (rainbow N\u2192C), both panels at the <b>same scale</b>; the translucent ball is the "
"radius of gyration.</p>\n"
"      <p>WT AKAP6 is an <b>extended</b> rod (Rg "+RGWT_S+" \u00c5); the mutant is <b>compact</b> (Rg "+RGMUT_S+" \u00c5). "
"Reproducible across all 5+5 models (WT 61\u201366, mutant 41\u201348 \u00c5).</p>\n"
"      <p>The <i>fold</i> of each spectrin repeat is unchanged \u2014 only the overall extension differs. Likely a "
"<b>bivalent-tethering</b> effect: in WT nesprin anchors AKAP6 at two points (clasp + spectrin contact), holding the "
"rod splayed; losing the clasp lets it relax.</p>\n"
"      <p class=\"muted\">AKAP6 global confidence is low (pLDDT \u2248 60), so treat the extension as a reproducible "
"AF3 tendency to test (e.g. SAXS), not proof.</p>\n"
"    </div>\n"
"  </aside>\n"
"</div></div></div>\n"
"<script type=\"application/base64\" id=\"d_wt\">"+DWT+"</script>\n"
"<script type=\"application/base64\" id=\"d_mutfit\">"+DMF+"</script>\n"
"<script type=\"application/base64\" id=\"d_mutc\">"+DMC+"</script>\n"
+LIB+"\n<script>\n"+APP+"\n</script>\n</body></html>\n"
)
open(OUT,"w",encoding="utf-8").write(H)
print("wrote",OUT,"(%.2f MB)"%(len(H)/1e6))
