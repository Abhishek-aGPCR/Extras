# Does T3 / dexamethasone BLOCK or DECREASE nesprin-1α2? (2026-12-06)

**Question (user):** We established that a regular maturation push raises α2, while the two suppressor
media (MM11, C16) and the inducer (Feyen MM) differ in that the suppressors add defined **T3 +
glucocorticoid** and the inducer does not. Do T3/dexamethasone **block** α2 from rising (gating), or
**decrease** α2 that is already high (active repression)? i.e. if you mature cells to high α2 and then
add the metabolic/hormonal adult components, does the already-high α2 fall?

## Headline: the decisive experiment does not exist in public data

A focused literature + GEO/SRA sweep found **no public hiPSC-CM RNA-seq** that can separate block from
decrease:

- **No ±T3 / ±glucocorticoid factorial (2×2) with RNA-seq.** The gold design — hiPSC-CMs differentiated
  ±T3 and/or ±dexamethasone — is **Parikh, Wu … Knollmann/Bers, *Circ Res* 2017**
  ([doi:10.1161/CIRCRESAHA.117.311920](https://doi.org/10.1161/CIRCRESAHA.117.311920)), a true 2×2, but
  its readouts are **functional/imaging only** (T-tubules, Ca²⁺ sparks). It deposited **no GEO/SRA data**
  (confirmed by elink). So the perfect design yields no α2 splice-junction counts.
- **No sequential "mature-to-high-α2 → add hormone → re-sequence" design** exists in any hiPSC/hESC-CM
  series. The *decrease* (active-repression) arm of the question therefore **cannot be answered from
  existing data** — it would have to be generated.

## The one usable proxy (GSE125862) is confounded AND underpowered

The only hiPSC-CM RNA-seq where T3+dexamethasone are actually present in a treatment arm is **GSE125862**
(Gentillon, Xu et al., *J Mol Cell Cardiol* 2019,
[doi:10.1016/j.yjmcc.2019.05.003](https://doi.org/10.1016/j.yjmcc.2019.05.003)): a 5-factor "TDI"
cocktail (**T3 + Dexamethasone + IGF-1 + HIF-1α-inhibitor + PPARα-agonist**) vs DMSO vs adult LV.

Two independent problems make it unable to answer the question:
1. **Confounded:** T3+Dex are bundled with the metabolic factors; the medium cannot isolate the hormones.
   And it is applied *throughout* maturation, so at best it probes **block/gating**, never *decrease*.
2. **Underpowered at accessible depth.** I ran it through the pipeline (one ~9 M-pair 2×75 lane per
   biosample). Junction coverage at SYNE1/PCNT is far too low — **even the adult-LV positive control
   floors** (giant 2–9, α2 0–2 reads/sample), so DMSO, Treat and LV all read α2 ≈ 0. The arms are
   indistinguishable at the detection floor (like the KDM5 dataset). Rescuing it would need all 4 lanes
   per biosample (36 STAR runs) and would *still* be confounded and gating-only — not worth it.

Sheet `atlas/hipsc_tdi_gse125862.json`; runs settled, all at floor.

## What the existing evidence does say (mechanism, not block-vs-decrease)

From the media co-segregation (established earlier in this project): across the α2-lever datasets, added
defined **T3 + glucocorticoid co-segregate with α2 *suppression*** — both are in the two suppressor media
(MM11 = GSE312218; C16) and absent from the α2-inducing Feyen MM (GSE151279); glucose and insulin do
**not** track. So the working hypothesis is that the T3/glucocorticoid-driven adult metabolic program
**opposes** the α2 (NE-MTOC) program. But co-segregation across whole media cannot tell block from
decrease, and no single-knob dataset (RBFOX2, KDM5, physical cues) raised α2 on its own.

## Bottom line / recommendation

- **Block vs decrease is currently unanswerable from public data.** The clean test must be generated:
  mature hiPSC-CMs to high α2 (e.g. Feyen MM or long-term/3D culture), **then** add T3 ± dexamethasone
  for a defined window, and RNA-seq a later timepoint — with a ±T3/±dex factorial so the hormones are
  isolated. Reading α2 (and giant, mAKAPβ, Pcnt S) junctions would then show directly whether already-high
  α2 **falls** (repression) or merely **fails to rise** when hormones are present from the start (gating).
- If only public data can be used, the least-bad option is to re-run GSE125862 at full depth (all 36
  lane-runs) for a confounded, gating-only, DMSO-vs-TDI contrast — but its positive control floors at one
  lane, so expectations should be low.
