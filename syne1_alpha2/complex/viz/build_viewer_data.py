#!/usr/bin/env python3
"""Bundle the two-contact model into results/two_contact_model.json for the HTML viewer.
Embeds the figure (base64 JPEG), the AF3 interface patch table, the Zn-coordination
shell, and the prose the 'Complex model' tab renders.
Usage: python3 build_viewer_data.py <fig.jpg> <af3_interface_two_contact.json> <out.json>
"""
import sys, json, base64

fig_path, iface_path, out_path = sys.argv[1:4]
jpg_b64 = base64.b64encode(open(fig_path, "rb").read()).decode()
iface = json.load(open(iface_path))


def rng(xs):
    return [min(xs), max(xs)] if xs else None


# AF3 interface patches -> compact rows (ordered along AKAP6)
order = ["SR1 (Spectrin-1)", "SR1-SR2 linker", "SR2 (Spectrin-2)", "post-SR2"]
patch_rows = []
for k in order:
    p = iface["patches"].get(k)
    if not p:
        continue
    patch_rows.append(dict(
        region=k, pairs=p["pairs"],
        nesprin=rng(p["nesprin_residues"]), akap6=rng(p["akap6_residues"]),
        best_pae=p["best_min_pae"], median_pae=p["median_min_pae"]))

data = dict(
    title="The nesprin-1α2 – AKAP6 interface is bipartite",
    subtitle="AlphaFold3 model (nesprin-1α2 1–450 + AKAP6 585–1187 + Zn²⁺). "
             "Two tethers ~135 Å apart, forming independently.",
    figure_jpg_b64=jpg_b64,
    interactive_file="viewer/alpha2_akap6_complex_3d.html",
    note_file="complex/alpha2_akap6_two_contact_model.md",
    separation_A=134.9,
    contacts=[
        dict(name="Contact 1", kind="constitutive",
             nesprin="spectrin region 277–449", akap6="Spectrin-2 (1075–1143)",
             bond="spectrin–spectrin", zinc=False, source="published (Pare 2005)"),
        dict(name="Contact 2", kind="α2-specific",
             nesprin="N-terminus 5–43 (CxCD; Cys25/Cys27)", akap6="Spectrin-1 His822/His879",
             bond="Zn²⁺ clasp (2-Cys/2-His)", zinc=True, source="novel (this work)"),
    ],
    zn_shell=[
        dict(residue="nesprin Cys27", atom="Sγ", dist=1.82),
        dict(residue="AKAP6 His822", atom="Nε", dist=2.01),
        dict(residue="AKAP6 His879", atom="N", dist=2.69),
        dict(residue="nesprin Cys25", atom="Sγ", dist=2.87),
    ],
    patches=patch_rows,
     iptm_note="Extending AKAP6 from SR1-only (585–880) to 585–1187 raises nesprin–AKAP6 "
              "ipTM 0.29→0.50 and min-PAE 2.7→1.7 Å — the longer construct adds Contact 1 "
              "on top of the Contact 2 the short construct already shows.",
    novelty="The zinc-clasp architecture is precedented (CD4/CD8–Lck: disordered-until-zinc-then-cofolds) "
            "and alternative-promoter N-termini carrying a zinc module are precedented (TET3CXXC, intramolecular) "
            "— but the conjunction (an isoform-specific intermolecular zinc clasp on an alt-promoter N-terminus) "
            "has no published precedent.",
    caveat="Model-based hypothesis (AlphaFold3 + published biochemistry); not experimental proof. "
           "AF3 places Zn²⁺ near Cys/His readily, so the evidence is the perturbation pattern "
           "(no-Zn / CxCD→Ala / Δ1–29 collapse the bridge), not any single ipTM.",
)
json.dump(data, open(out_path, "w"), ensure_ascii=False)
print("wrote", out_path, "(figure", len(jpg_b64) // 1024, "KB b64,", len(patch_rows), "patch rows)")
