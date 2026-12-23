# Full-length AKAP6 × nesprin-1α2 — exploratory AF3 run (does the footprint extend?)

**Construct:** nesprin-1α2(1–450, WT) + **full-length AKAP6 (Q13023, native 1–2319)** + 1 Zn²⁺,
monomer:monomer (`af3_jobs/job_nesWT_AKAP6_full_Zn.json`, seed 131313131; 5 models). This was the
one-off sanity run flagged in `af3_jobs/README.md` — *not* a controlled comparison. Reproduce:
`python3 -I complex/fulllength_analyze.py <run_dir>` (archive: `af3_output/nesWT_AKAP6_full_1-2319_Zn/`;
the 69 MB/model `full_data` JSONs are not committed).

## Bottom line
Full-length **does not change the conclusions and validates the fragment choice.** The nesprin
footprint does **not** specifically extend beyond the spectrin repeats; the clasp does not reconstitute
in full-length context (a single-ion / cysteine-rich-chain artifact, not evidence against it); and the
ordered core of AKAP6 is exactly the 585–1187 spectrin module we isolated. Keep the 585–1187 fragment
for all mechanistic/controlled work.

## Confidence
pTM **0.34–0.35** (low — dragged down by ~1,700 disordered residues), ipTM **0.51–0.54** (the model
still finds *an* interface, same ballpark as the fragment job). So the complex still forms; the
question is *where*.

## 1. The nesprin footprint does not specifically extend beyond the spectrin repeats
Per model, nesprin contacts (≤4 Å) **128–159** AKAP6 residues, but most land in the **disordered
C-terminal half (>1187): 59–106 per model**, vs only 25–56 in 585–1187. The consensus interface
(≥3/5 models) spans 159–2304 with just **20/50 residues inside 585–1187** — superficially "extended."

But those extra contacts are **not real**: AKAP6 per-region mean CA pLDDT is

| region | pLDDT | |
|---|---|---|
| SR2/Pare (1036–1150) | **74.0** | ordered — Contact 1 |
| SR1/His-face (762–848) | **69.3** | ordered — clasp site |
| fragment 585–1187 | 57.1 | moderate |
| N-term <585 | 39.8 | disordered |
| C-term >1187 | **34.6** | disordered — where the extra contacts landed |

The >1187 contacts are low-confidence floppy chain draping over nesprin, not a specific footprint.
The one reproducible structured contact outside the immediate clasp is still a **spectrin repeat** —
the SR2/Pare cluster (consensus residues ~1095–1190 = **Contact 1**). Net: the specific, ordered
interface is the spectrin module; everything else is disorder.

## 2. The clasp does not reconstitute in full-length (and why that's expected)
Zn bridges the two chains in **0/5** models. The single Zn is captured by cysteines scattered across
the huge C-terminal region (Cys1964, Cys2018, Cys2122) rather than the His822/His879 site; only
model 1 puts it on nesprin Cys25/Cys27, and even there the AKAP6 histidines don't complete the bridge.
This is the predicted failure mode of **one Zn²⁺ competed for by dozens of cysteines across a
2,319-residue, mostly-disordered chain**, compounded by lower overall confidence — *not* evidence
against the clasp. The clasp needs the precise SR1 His-face docking, which is reproducible only when
the disordered bulk is removed (the 585–1187 fragment: 5/5 bridged; see
`alpha2_akap6_cys_mutant_clasp.md`).

## 3. Why the fragment was the right call
SR1 (762–848, pLDDT 69) and SR2 (1036–1150, pLDDT 74) remain the ordered core of AKAP6 even in
full-length; the rest (pLDDT 35–40) is disordered. 585–1187 brackets exactly that ordered,
nesprin-binding spectrin module (the Pare-mapped region) and removes the ionic/steric competition that
buries the clasp signal. Full-length is a useful negative/sanity control; the fragment is the construct
for mechanism.
