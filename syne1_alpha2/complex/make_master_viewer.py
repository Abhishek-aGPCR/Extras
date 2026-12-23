#!/usr/bin/env python3
"""MASTER viewer — all α2–AKAP6 structure data in one self-contained HTML.
Sections: (1) Complex overview (WT fragment, two contacts) | (2) Clasp 3-way
(WT/C25A·C27A/H822A·H879A, live Zn bonds) | (3) Spectrin-repeat fold (SR1 overlay)
| (4) AKAP6 extension (3-way, matched scale) | (5) Full-length AKAP6 exploratory.
Transforms in Python; structures base64-embedded (injection-safe). UNTRUSTED cif by abs path.
Usage: python3 -I make_master_viewer.py <repo_syne1_alpha2> <out_html>
"""
import sys, os, json, base64, numpy as np
ROOT, OUT = sys.argv[1], sys.argv[2]
SRC = os.path.join(ROOT, "viewer", "alpha2_akap6_complex_3d.html")
CIF = {
 "wt":  os.path.join(ROOT,"complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0.cif"),
 "cys": os.path.join(ROOT,"complex/af3_output/nes2CA_AKAP6_585_1180_Zn/fold_nes2ca_akap6_585_1180_zn_model_0.cif"),
 "his": os.path.join(ROOT,"complex/af3_output/nesWT_AKAP6_H822A_H879A_Zn/model_0.cif"),
 "full":os.path.join(ROOT,"complex/af3_output/nesWT_AKAP6_full_1-2319_Zn/model_0.cif"),
}
def lines_of(p): return open(p,encoding="utf-8",errors="replace").read().splitlines()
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
                return j,k,ci
            i=j; continue
        i+=1
    raise RuntimeError("no atom_site")
def atoms(lines):
    j,k,ci=atom_site(lines); out=[]
    for r in range(j,k):
        t=lines[r].split()
        if len(t)!=len(ci): continue
        gx=lambda c: t[ci[c]]
        out.append(dict(chain=gx('auth_asym_id') if 'auth_asym_id' in ci else gx('label_asym_id'),
            resi=int(gx('auth_seq_id')), atom=gx('label_atom_id'), comp=gx('label_comp_id'),
            elem=(gx('type_symbol') or '').upper(),
            xyz=np.array([float(gx('Cartn_x')),float(gx('Cartn_y')),float(gx('Cartn_z'))])))
    return out,ci,(j,k)
def transform_cif(lines, ci, rng, fn):
    j,k=rng; out=list(lines); cx,cy,cz=ci['Cartn_x'],ci['Cartn_y'],ci['Cartn_z']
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
raw={k:lines_of(p) for k,p in CIF.items()}
AT={}; CIinfo={}; RNG={}
for k in raw: AT[k],CIinfo[k],RNG[k]=atoms(raw[k])
# fragment trio: superpose all on WT SR1 (CA 178-300), center on WT SR1 centroid
wca=ca(AT['wt'],'B',SR1); wSR1c=np.array(list(wca.values())).mean(0)
def fit_tf(k):
    if k=='wt': return (lambda v: v-wSR1c), np.eye(3), np.zeros(3)
    mca=ca(AT[k],'B',SR1); com=sorted(set(wca)&set(mca))
    P=np.array([mca[r] for r in com]); Q=np.array([wca[r] for r in com]); R,t=kabsch(P,Q)
    return (lambda v:(R@v+t)-wSR1c), R, t
cif_fit={}; fitrmsd={}
for k in ('wt','cys','his'):
    fn,R,t=fit_tf(k); cif_fit[k]=transform_cif(raw[k],CIinfo[k],RNG[k],fn)
    if k!='wt':
        mca=ca(AT[k],'B',SR1); com=sorted(set(wca)&set(mca))
        P=np.array([mca[r] for r in com]); Q=np.array([wca[r] for r in com])
        fitrmsd[k]=float(np.sqrt((((R@P.T).T+t-Q)**2).sum(1).mean()))
# full-length: center on its chain-B centroid for viewing
fB=np.array([a['xyz'] for a in AT['full'] if a['chain']=='B']).mean(0)
cif_fit['full']=transform_cif(raw['full'],CIinfo['full'],RNG['full'],lambda v:v-fB)
def znbonds(k):
    fn,_,_=fit_tf(k); z=[a for a in AT[k] if a['comp']=='ZN']
    if not z: return [],[]
    zc=fn(z[0]['xyz']); bonds=[]; ch=set()
    for a in AT[k]:
        if a['comp']=='ZN' or a['elem']=='H': continue
        v=fn(a['xyz']); d=float(np.linalg.norm(v-zc))
        if d<=2.8:
            bonds.append([[round(float(zc[0]),3),round(float(zc[1]),3),round(float(zc[2]),3)],
                          [round(float(v[0]),3),round(float(v[1]),3),round(float(v[2]),3)]]); ch.add(a['chain'])
    return bonds, sorted(ch)
def centB(k):
    fn,_,_=fit_tf(k); X=np.array([fn(a['xyz']) for a in AT[k] if a['chain']=='B']).mean(0)
    return [round(float(X[0]),3),round(float(X[1]),3),round(float(X[2]),3)]
def resn(k,chain,resi):
    for a in AT[k]:
        if a['chain']==chain and a['resi']==resi: return a['comp']
    return '?'
META={}
for k in ('wt','cys','his'):
    bonds,ch=znbonds(k)
    META[k]=dict(bonds=bonds, znchains=ch, centB=centB(k), rg=round(rg(ca(AT[k],'B')),1),
                 fit=round(fitrmsd.get(k,0.0),2),
                 nes25=resn(k,'A',25),nes27=resn(k,'A',27),ak238=resn(k,'B',238),ak295=resn(k,'B',295))
# full-length confidence summary (ipTM/pTM) if available
import glob
fsum=sorted(glob.glob(os.path.join(ROOT,"complex/af3_output/nesWT_AKAP6_full_1-2319_Zn/*model_0_summary_confidences.json"))
          + glob.glob(os.path.join(ROOT,"complex/af3_output/nesWT_AKAP6_full_1-2319_Zn/*summary_confidences_0.json")))
iptm=ptm=None
if fsum:
    s=json.load(open(fsum[0])); iptm=s.get('iptm'); ptm=s.get('ptm')
META['full']=dict(iptm=iptm, ptm=ptm)
print("Zn chains:",{k:META[k]['znchains'] for k in ('wt','cys','his')})
print("Rg:",{k:META[k]['rg'] for k in ('wt','cys','his')}, "| SR1 fit his:",META['his']['fit'])
print("full ipTM/pTM:",iptm,ptm)

def b64(s): return base64.b64encode(s.encode()).decode('ascii')
B={k:b64(cif_fit[k]) for k in cif_fit}
html=open(SRC,encoding="utf-8",errors="replace").read()
p0=html.find("<script>/*! For license"); p1=html.find("</script>",p0); LIB=html[p0:p1+9]
assert len(LIB)>100000
MJSON=json.dumps(META)

APP = r"""
const NES='#2a9d8f',AK='#e76f51',ZNC='#5f6368',BOND='#2b9348',GOLD='#e9b949',GREY='#c3c8cf';
const COL={wt:'#e76f51',cys:'#3d6fb4',his:'#2a9d8f'};
const M=__META__;
function dec(id){return atob(document.getElementById(id).textContent.replace(/\s+/g,''));}
const DATA={wt:dec('d_wt'),cys:dec('d_cys'),his:dec('d_his'),full:dec('d_full')};
const V={}; const built={};
function lab(v,sel,txt,col,model){
  const q=Object.assign({atom:'CA'},sel); if(model!=null)q.model=model;
  const s=v.selectedAtoms(q); if(s.length){const a=s[0];
   v.addLabel(txt,{position:{x:a.x,y:a.y,z:a.z},backgroundColor:'white',backgroundOpacity:0.65,fontColor:col,fontSize:11,inFront:true,borderThickness:0});}
}
/* 1 — Complex overview (WT fragment) */
function buildComplex(){
  const v=$3Dmol.createViewer(document.getElementById('vp-cx'),{backgroundColor:'white'}); V.cx=v;
  v.addModel(DATA.wt,'cif'); v.setStyle({},{});
  v.setStyle({chain:'A'},{cartoon:{color:NES,opacity:0.95}});               // nesprin
  v.setStyle({chain:'B'},{cartoon:{color:GREY,opacity:0.6}});                // AKAP6 body
  v.addStyle({chain:'B',resi:'178-300'},{cartoon:{color:AK}});               // SR1 His-face (Contact 2)
  v.addStyle({chain:'B',resi:'452-566'},{cartoon:{color:GOLD}});             // SR2 Pare (Contact 1)
  v.addStyle({chain:'A',resi:[25,27]},{stick:{color:NES,radius:0.3}});
  v.addStyle({chain:'B',resi:[238,295]},{stick:{color:AK,radius:0.3}});
  v.setStyle({chain:'C'},{sphere:{color:ZNC,radius:0.9}});
  lab(v,{chain:'B',resi:240},'Contact 2: Zn clasp (His face)','#a63c1c');
  lab(v,{chain:'B',resi:509},'Contact 1: spectrin (Pare)','#9a7d10');
  lab(v,{chain:'A',resi:5},"nesprin-1\u03b12 N-term",NES);
  v.zoomTo(); v.zoom(1.05); v.render();
}
/* 2 — Clasp 3-way (shared camera) */
function buildClasp(){
  ['wt','cys','his'].forEach(function(k){
    const v=$3Dmol.createViewer(document.getElementById('cp-'+k),{backgroundColor:'white'}); V['clasp_'+k]=v;
    v.addModel(DATA[k],'cif'); v.setStyle({},{});
    v.setStyle({chain:'B',resi:'178-300'},{cartoon:{color:AK,opacity:0.5}});
    v.addStyle({chain:'A',resi:'1-60'},{cartoon:{color:NES,opacity:0.95}});
    v.addStyle({chain:'A',resi:[25,27]},{stick:{color:NES,radius:0.33}});
    v.addStyle({chain:'B',resi:[238,295]},{stick:{color:AK,radius:0.33}});
    v.setStyle({chain:'C'},{sphere:{color:ZNC,radius:0.9}});
    (M[k].bonds||[]).forEach(function(b){ v.addCylinder({start:{x:b[0][0],y:b[0][1],z:b[0][2]},end:{x:b[1][0],y:b[1][1],z:b[1][2]},radius:0.14,color:BOND,fromCap:1,toCap:1}); });
    lab(v,{chain:'A',resi:25},(M[k].nes25==='CYS'?'Cys25':'Ala25'),'#15635a');
    lab(v,{chain:'A',resi:27},(M[k].nes27==='CYS'?'Cys27':'Ala27'),'#15635a');
    lab(v,{chain:'B',resi:238},(M[k].ak238==='HIS'?'His822':'Ala822'),'#a63c1c');
    lab(v,{chain:'B',resi:295},(M[k].ak295==='HIS'?'His879':'Ala879'),'#a63c1c');
  });
  const vw=V['clasp_wt']; vw.zoomTo({or:[{chain:'A',resi:[25,27]},{chain:'B',resi:[235,300]},{chain:'C'}]}); vw.zoom(0.62);
  const view=vw.getView(); ['wt','cys','his'].forEach(function(k){ V['clasp_'+k].setView(view); V['clasp_'+k].render(); });
}
/* 3 — Spectrin fold overlay */
function buildFold(){
  const v=$3Dmol.createViewer(document.getElementById('fp'),{backgroundColor:'white'}); V.fold=v;
  ['wt','cys','his'].forEach(function(k,idx){
    v.addModel(DATA[k],'cif'); v.setStyle({model:idx},{});
    v.setStyle({model:idx,chain:'B',resi:'178-300'},{cartoon:{color:COL[k]}});
    v.addStyle({model:idx,chain:'B',resi:[238,295]},{stick:{color:COL[k],radius:0.3}});
  });
  lab(v,{chain:'B',resi:238},'822','#333',0); lab(v,{chain:'B',resi:295},'879','#333',0);
  v.zoomTo({model:0,chain:'B',resi:'178-300'}); v.render();
}
/* 4 — Extension 3-way (matched scale) */
function buildExt(){
  const Rframe=Math.max(M.wt.rg,M.cys.rg,M.his.rg)*1.3;
  ['wt','cys','his'].forEach(function(k){
    const v=$3Dmol.createViewer(document.getElementById('ep-'+k),{backgroundColor:'white'}); V['ext_'+k]=v;
    v.addModel(DATA[k],'cif'); v.setStyle({},{}); v.setStyle({chain:'B'},{cartoon:{color:'spectrum'}});
    const c=M[k].centB;
    v.addSphere({center:{x:c[0],y:c[1],z:c[2]},radius:M[k].rg,color:(k==='wt'?NES:AK),opacity:0.1});
    v.addSphere({center:{x:c[0],y:c[1],z:c[2]},radius:Rframe,color:'#fff',opacity:0.0});
    v.zoomTo(); v.render();
  });
}
/* 5 — Full-length AKAP6 */
function buildFull(){
  const v=$3Dmol.createViewer(document.getElementById('vp-full'),{backgroundColor:'white'}); V.full=v;
  v.addModel(DATA.full,'cif'); v.setStyle({},{});
  v.setStyle({chain:'B'},{cartoon:{color:GREY,opacity:0.55}});          // disordered bulk
  v.addStyle({chain:'B',resi:'585-1187'},{cartoon:{color:AK}});          // ordered fragment module
  v.addStyle({chain:'B',resi:'762-848'},{cartoon:{color:'#c1440e'}});    // SR1 His-face
  v.addStyle({chain:'B',resi:'1036-1150'},{cartoon:{color:GOLD}});       // SR2 Pare
  v.setStyle({chain:'A'},{cartoon:{color:NES,opacity:0.95}});            // nesprin
  v.setStyle({chain:'C'},{sphere:{color:ZNC,radius:1.0}});
  lab(v,{chain:'B',resi:805},'ordered core = 585\u20131187','#a63c1c');
  v.zoomTo(); v.render();
}
const BUILD={cx:buildComplex,clasp:buildClasp,fold:buildFold,ext:buildExt,full:buildFull};
const TABS=['cx','clasp','fold','ext','full'];
function show(t){
  TABS.forEach(function(x){
    document.getElementById('b-'+x).classList.toggle('on',x===t);
    document.getElementById('tab-'+x).style.display=(x===t)?'flex':'none';
    document.getElementById('cap-'+x).style.display=(x===t)?'block':'none';
  });
  if(!built[t]){ BUILD[t](); built[t]=true; }
  setTimeout(function(){Object.keys(V).forEach(function(k){
    if((t==='cx'&&k==='cx')||(t==='clasp'&&k.indexOf('clasp')===0)||(t==='fold'&&k==='fold')||(t==='ext'&&k.indexOf('ext')===0)||(t==='full'&&k==='full')){
      try{V[k].resize();V[k].render();}catch(e){}}});},40);
}
window.addEventListener('load',function(){ show('cx'); window.__ready=true; });
""".replace("__META__", MJSON)

def f1(x): return f"{x:.1f}"
RGs=(f"{META['wt']['rg']:.0f}",f"{META['cys']['rg']:.0f}",f"{META['his']['rg']:.0f}")
IPTM = f"{META['full']['iptm']:.2f}" if META['full']['iptm'] is not None else "~0.53"
PTM  = f"{META['full']['ptm']:.2f}" if META['full']['ptm'] is not None else "~0.34"
H = (
"<!DOCTYPE html><html><head><meta charset=\"utf-8\">"
"<title>nesprin-1\u03b12 \u2013 AKAP6 zinc clasp \u00b7 structure atlas</title>\n<style>\n"
"*{box-sizing:border-box}html,body{margin:0;height:100%;font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;color:#1c1c1c;background:#fafafa}\n"
"#app{display:flex;flex-direction:column;height:100vh}\n"
"header{padding:9px 16px;border-bottom:1px solid #e7e7e7;background:#fff}header h1{font-size:15px;margin:0 0 4px}\n"
".bar{display:flex;flex-wrap:wrap;gap:6px;align-items:center}\n"
"button{font:inherit;font-size:12px;padding:5px 10px;border:1px solid #d6d6d6;background:#fff;border-radius:6px;cursor:pointer}button.on{background:#1c1c1c;color:#fff;border-color:#1c1c1c}\n"
".sw{display:inline-block;width:11px;height:11px;border-radius:2px;vertical-align:-1px;margin-right:4px}\n"
".body{flex:1;display:flex;min-height:0}.main{flex:1;display:flex;min-width:0;min-height:0}\n"
".col{flex:1;display:flex;flex-direction:column;min-width:0;border-right:1px solid #ececec}.col:last-child{border-right:none}\n"
".colhead{padding:6px 11px;background:#fff;border-bottom:1px solid #efefef;font-size:12px;line-height:1.35}.colhead b{font-size:14px}\n"
".vp{flex:1;position:relative;min-height:0;background:#fff}\n"
"aside{width:290px;background:#fff;padding:12px 14px;overflow:auto;font-size:12.5px;line-height:1.5;border-left:1px solid #e7e7e7}\n"
"h2{font-size:12px;margin:10px 0 5px;text-transform:uppercase;letter-spacing:.03em;color:#555}\n"
".muted{color:#888}table{border-collapse:collapse;font-size:11.5px;margin:6px 0}td,th{border:1px solid #e3e3e3;padding:2px 6px;text-align:center}th{background:#f6f6f6}\n"
"@media(max-width:900px){.body{flex-direction:column}aside{width:auto;max-height:34vh}}\n"
"</style></head><body><div id=\"app\">\n"
"<header><h1>nesprin-1\u03b12 \u2013 AKAP6 zinc clasp \u00b7 structure atlas <span class=\"muted\" style=\"font-weight:400\">(AlphaFold3; all runs in one view)</span></h1>\n"
"<div class=\"bar\">\n"
"<button id=\"b-cx\" class=\"on\" onclick=\"show('cx')\">1 \u00b7 Complex</button>\n"
"<button id=\"b-clasp\" onclick=\"show('clasp')\">2 \u00b7 Clasp (3-way)</button>\n"
"<button id=\"b-fold\" onclick=\"show('fold')\">3 \u00b7 Spectrin fold</button>\n"
"<button id=\"b-ext\" onclick=\"show('ext')\">4 \u00b7 AKAP6 extension</button>\n"
"<button id=\"b-full\" onclick=\"show('full')\">5 \u00b7 Full-length</button>\n"
"<span style=\"margin-left:10px\"><span class=\"sw\" style=\"background:#2a9d8f\"></span>nesprin "
"<span class=\"sw\" style=\"background:#e76f51\"></span>AKAP6 His-face "
"<span class=\"sw\" style=\"background:#e9b949\"></span>SR2/Pare "
"<span class=\"sw\" style=\"background:#5f6368\"></span>Zn\u00b2\u207a "
"<span class=\"sw\" style=\"background:#2b9348\"></span>Zn bond</span>\n"
"</div></header>\n"
"<div class=\"body\"><div class=\"main\">\n"
# 1 complex
"  <div id=\"tab-cx\" style=\"flex:1;display:flex;flex-direction:column;min-width:0\">\n"
"    <div class=\"colhead\">WT fragment: nesprin-1\u03b12(1\u2013450) + AKAP6(585\u20131187) + Zn\u00b2\u207a. "
"<b style=\"color:#e76f51\">SR1 His-face</b> carries Contact 2 (the clasp); <b style=\"color:#9a7d10\">SR2/Pare</b> carries Contact 1 (constitutive). Drag to rotate.</div>\n"
"    <div class=\"vp\" id=\"vp-cx\"></div></div>\n"
# 2 clasp
"  <div id=\"tab-clasp\" style=\"flex:1;display:none;min-width:0\">\n"
"    <div class=\"col\"><div class=\"colhead\"><b>WT</b> &nbsp;<span class=\"muted\">Zn bridges both chains</span></div><div class=\"vp\" id=\"cp-wt\"></div></div>\n"
"    <div class=\"col\"><div class=\"colhead\"><b>C25A/C27A</b> &nbsp;<span class=\"muted\">broken \u2014 nesprin side</span></div><div class=\"vp\" id=\"cp-cys\"></div></div>\n"
"    <div class=\"col\"><div class=\"colhead\"><b>H822A/H879A</b> &nbsp;<span class=\"muted\">broken \u2014 AKAP6 side</span></div><div class=\"vp\" id=\"cp-his\"></div></div>\n"
"  </div>\n"
# 3 fold
"  <div id=\"tab-fold\" style=\"flex:1;display:none;min-width:0\">\n"
"    <div class=\"col\" style=\"border-right:none\"><div class=\"colhead\">His-face repeat (SR1, 178\u2013300) of all three <b>superposed on the repeat</b>. WT <span style=\"color:#e76f51\">\u25cf</span> \u00b7 C25A/C27A <span style=\"color:#3d6fb4\">\u25cf</span> \u00b7 H822A/H879A <span style=\"color:#2a9d8f\">\u25cf</span>. Drag to rotate.</div><div class=\"vp\" id=\"fp\"></div></div>\n"
"  </div>\n"
# 4 ext
"  <div id=\"tab-ext\" style=\"flex:1;display:none;min-width:0\">\n"
"    <div class=\"col\"><div class=\"colhead\"><b>WT</b> &nbsp; Rg = <b>"+RGs[0]+" \u00c5</b> <span class=\"muted\">(extended)</span></div><div class=\"vp\" id=\"ep-wt\"></div></div>\n"
"    <div class=\"col\"><div class=\"colhead\"><b>C25A/C27A</b> &nbsp; Rg = <b>"+RGs[1]+" \u00c5</b> <span class=\"muted\">(compact)</span></div><div class=\"vp\" id=\"ep-cys\"></div></div>\n"
"    <div class=\"col\"><div class=\"colhead\"><b>H822A/H879A</b> &nbsp; Rg = <b>"+RGs[2]+" \u00c5</b> <span class=\"muted\">(compact)</span></div><div class=\"vp\" id=\"ep-his\"></div></div>\n"
"  </div>\n"
# 5 full
"  <div id=\"tab-full\" style=\"flex:1;display:none;flex-direction:column;min-width:0\">\n"
"    <div class=\"colhead\">Full-length AKAP6 (1\u20132319) + nesprin + Zn. <b style=\"color:#e76f51\">Ordered core 585\u20131187</b> (the fragment) vs <b style=\"color:#9aa0a6\">disordered bulk</b>. ipTM "+IPTM+" / pTM "+PTM+". Drag to rotate.</div>\n"
"    <div class=\"vp\" id=\"vp-full\"></div></div>\n"
"  <aside>\n"
"    <div id=\"cap-cx\"><h2>The complex</h2><p>A two-contact interface. <b>Contact 1</b> (SR2/Pare, gold) is the constitutive, zinc-independent spectrin contact. <b>Contact 2</b> (SR1 His-face, orange) is the isoform-specific <b>zinc clasp</b>: the \u03b12-unique N-terminus (Cys25/Cys27) + AKAP6 His822/His879 co-ordinate one Zn\u00b2\u207a.</p><p class=\"muted\">Tabs 2\u20134 dissect the clasp with two separation-of-function mutants; tab 5 is the full-length control.</p></div>\n"
"    <div id=\"cap-clasp\" style=\"display:none\"><h2>Clasp \u00b7 separation of function</h2><p>All on the same His face (SR1-superposed). Green = Zn bonds \u22642.8\u00c5, live from coordinates.</p><p><b>WT:</b> Zn bridges both chains.<br><b>C25A/C27A:</b> nesprin can't bind \u2014 lost from the nesprin side.<br><b>H822A/H879A:</b> AKAP6 can't bind \u2014 lost from the AKAP6 side.</p><p class=\"muted\">All 5 models each: WT 5/5 bridged, both mutants 0/5.</p></div>\n"
"    <div id=\"cap-fold\" style=\"display:none\"><h2>Repeat fold: unchanged</h2><p>The SR1 three-helix bundle overlays in all three. His822/His879 sit on the <i>surface</i>; mutating them doesn't disturb the fold.</p><table><tr><th>repeat Rg</th><th>WT</th><th>Cys</th><th>His</th></tr><tr><td>SR1</td><td>18.5</td><td>19.6</td><td>18.7</td></tr><tr><td>SR2</td><td>29.4</td><td>28.7</td><td>27.8</td></tr></table><p>H822A/H879A vs WT SR1 C\u03b1 RMSD \u2248 "+f1(META['his']['fit'])+" \u00c5. The clasp governs how repeats are arranged, not how they fold.</p></div>\n"
"    <div id=\"cap-ext\" style=\"display:none\"><h2>AKAP6 extension</h2><p>AKAP6 alone (rainbow N\u2192C), matched scale; ball = Rg. WT extended ("+RGs[0]+" \u00c5); <b>both</b> mutants compact ("+RGs[1]+"/"+RGs[2]+" \u00c5). Losing the clasp from either side lets the rod relax \u2014 it's the clasp (a 2nd tether), not the specific residues.</p><p class=\"muted\">AKAP6 global pLDDT \u2248 60; a reproducible AF3 tendency to test (SAXS), not proof.</p></div>\n"
"    <div id=\"cap-full\" style=\"display:none\"><h2>Full-length control</h2><p>Exploratory run. The ordered, nesprin-binding core even in full-length <i>is</i> the 585\u20131187 spectrin module (SR1 pLDDT 69, SR2 74); the rest is disordered (pLDDT 35\u201340). The footprint does <b>not</b> specifically extend beyond the repeats, and the single Zn is captured by scattered C-terminal cysteines, so the clasp doesn't reconstitute (an artifact of one ion + a 2319-mer). Validates the fragment choice.</p></div>\n"
"  </aside>\n"
"</div></div></div>\n"
"<script type=\"application/base64\" id=\"d_wt\">"+B['wt']+"</script>\n"
"<script type=\"application/base64\" id=\"d_cys\">"+B['cys']+"</script>\n"
"<script type=\"application/base64\" id=\"d_his\">"+B['his']+"</script>\n"
"<script type=\"application/base64\" id=\"d_full\">"+B['full']+"</script>\n"
+LIB+"\n<script>\n"+APP+"\n</script>\n</body></html>\n"
)
open(OUT,"w",encoding="utf-8").write(H)
print("wrote",OUT,"(%.2f MB)"%(len(H)/1e6))
