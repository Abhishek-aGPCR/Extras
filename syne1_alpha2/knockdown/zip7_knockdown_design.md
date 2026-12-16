# Pan-species ZIP7 (SLC39A7) knockdown — shRNA / siRNA / miR-E design

*Design (2026-12-15). Goal: a single knockdown reagent that silences ZIP7 in **human, mouse and
rat** — to test whether the α2–AKAP6 zinc clasp / NE-MTOC assembly depends on ZIP7-supplied Zn²⁺.
Sequences computed in `knockdown/zip7_conserved_knockdown.py`; not yet wet-validated.*

## Strategy

One construct works across species only if its target site is **identical** in all three
orthologs. We scanned the RefSeq CDS of human `NM_006979.3`, mouse `NM_008202.2` and rat
`NM_001008885.2` for 21-mers that are **exactly conserved and transcript-unique in all three**
(and, as a bonus, present in human isoform 2 `NM_001288777.2`), then scored them on standard siRNA
rules (Ui-Tei asymmetry/AU-richness, Reynolds GC 30–52 %, no ≥4-nt runs, no `UGUGU`
immunostimulatory motif). **33 conserved sites passed**; they cluster in two regions. The panel
below takes the two best (a conserved patch at codon ~321–325) plus one independent site at codon
~39 — **all three hit human iso1 + iso2 + mouse + rat**.

## The panel (all 100 % conserved h / m / r / human-iso2)

| name | region (human) | target mRNA 19-mer (5′→3′) | GC | notes |
|---|---|---|---|---|
| **ZIP7-sh1** *(lead)* | CDS 962, aa ~321 | `UGAAUCUGGCUGCUGACUU` | 47 % | clean; guide 5′-A (good asymmetry); no `UGUGU` |
| **ZIP7-sh2** | CDS 974, aa ~325 | `CUGACUUGGCACACAACUU` | 47 % | Ui-Tei 4/4 — but guide carries a `UGUGU` motif (see caveats) |
| **ZIP7-sh3** | CDS 116, aa ~39 | `AAGAGGACUUCCAUGGCCA` | 53 % | **independent region** → orthogonal off-target profile |

Use **sh1 as the lead**; run **sh3** in parallel as an independent-site confirmation (two
non-overlapping shRNAs agreeing = phenotype is on-target). sh2 is a strong backup in the same patch.

## Ready-to-order sequences

### A. Synthetic siRNA duplexes (transfection; 19 + dTdT)

| | sense / passenger (5′→3′) | antisense / guide (5′→3′) |
|---|---|---|
| **sh1** | `UGAAUCUGGCUGCUGACUU`dTdT | `AAGUCAGCAGCCAGAUUCA`dTdT |
| **sh2** | `CUGACUUGGCACACAACUU`dTdT | `AAGUUGUGUGCCAAGUCAG`dTdT |
| **sh3** | `AAGAGGACUUCCAUGGCCA`dTdT | `UGGCCAUGGAAGUCCUCUU`dTdT |
| **shSCR** (control) | `GGUUACUUUCUAACGGUCG`dTdT | `CGACCGUUAGAAAGUAACC`dTdT |

The **guide** (antisense) is the strand that base-pairs ZIP7 mRNA.

### B. Vector shRNA — expressed hairpins + pLKO.1 cloning oligos

Hairpin = sense21 – `CTCGAG` loop – antisense21 – `TTTTT`. pLKO.1-TRC oligos anneal to give
AgeI (`CCGG`) / EcoRI (`AATT`) ends (confirm against your pLKO.1 protocol before ordering).

**ZIP7-sh1** (lead)
```
hairpin (expressed): TGAATCTGGCTGCTGACTTGG CTCGAG CCAAGTCAGCAGCCAGATTCA TTTTT
pLKO.1 fwd: 5'-CCGGTGAATCTGGCTGCTGACTTGGCTCGAGCCAAGTCAGCAGCCAGATTCATTTTTG-3'
pLKO.1 rev: 5'-AATTCAAAAATGAATCTGGCTGCTGACTTGGCTCGAGCCAAGTCAGCAGCCAGATTCA-3'
```
**ZIP7-sh2**
```
hairpin (expressed): CTGACTTGGCACACAACTTCA CTCGAG TGAAGTTGTGTGCCAAGTCAG TTTTT
pLKO.1 fwd: 5'-CCGGCTGACTTGGCACACAACTTCACTCGAGTGAAGTTGTGTGCCAAGTCAGTTTTTG-3'
pLKO.1 rev: 5'-AATTCAAAAACTGACTTGGCACACAACTTCACTCGAGTGAAGTTGTGTGCCAAGTCAG-3'
```
**ZIP7-sh3** (independent region)
```
hairpin (expressed): AAGAGGACTTCCATGGCCACA CTCGAG TGTGGCCATGGAAGTCCTCTT TTTTT
pLKO.1 fwd: 5'-CCGGAAGAGGACTTCCATGGCCACACTCGAGTGTGGCCATGGAAGTCCTCTTTTTTTG-3'
pLKO.1 rev: 5'-AATTCAAAAAAAGAGGACTTCCATGGCCACACTCGAGTGTGGCCATGGAAGTCCTCTT-3'
```

### C. miR-E (optimized miR-30) shRNAmir — full 97-nt hairpin cassettes

For potent single-copy / inducible / in-vivo knockdown (LT3GEPIR, SGEP, etc.). These are the
**functional miR-E hairpins only** — the mature cassette that gets transcribed and processed,
with **no XhoI/EcoRI PCR or cloning arms** (add those for your vector when you clone).

**Architecture** (DNA, 5′→3′, each exactly **97 nt**):

```
[5′ arm 18]        [passenger 22]          [loop 19]            [guide 22]            [3′ arm 16]
TGCTGTTGACAGTGAGCG — passenger — TAGTGAAGCCACAGATGTA — guide — TGCCTACTGCCTCGGA
```

The **passenger** = reverse-complement of the guide, with its 5′-most base swapped to create the
single **base-of-stem mismatch** that mimics endogenous miR-30 (needed for correct Drosha/Dicer
processing): guide-3′ = A/T → passenger starts `C`; guide-3′ = C/G → passenger starts `A`.
Constants and rule taken verbatim from the published miR-E 97-mer template and verified against
three independent published miR-E constructs (shLuc, shNFAT5, miGPIbα).

**ZIP7-sh1** *(lead)*  — guide `GCCAAGUCAGCAGCCAGAUUCA`
```
TGCTGTTGACAGTGAGCGCGAATCTGGCTGCTGACTTGGCTAGTGAAGCCACAGATGTAGCCAAGTCAGCAGCCAGATTCATGCCTACTGCCTCGGA
```
**ZIP7-sh2**  — guide `GUGAAGUUGUGUGCCAAGUCAG`
```
TGCTGTTGACAGTGAGCGATGACTTGGCACACAACTTCACTAGTGAAGCCACAGATGTAGTGAAGTTGTGTGCCAAGTCAGTGCCTACTGCCTCGGA
```
**ZIP7-sh3** *(independent region)*  — guide `CUGUGGCCAUGGAAGUCCUCUU`
```
TGCTGTTGACAGTGAGCGCAGAGGACTTCCATGGCCACAGTAGTGAAGCCACAGATGTACTGTGGCCATGGAAGTCCTCTTTGCCTACTGCCTCGGA
```

**Controls (miR-E):**
```
shSCR (22-nt shuffle of sh1 guide; BLAST before use):
TGCTGTTGACAGTGAGCGATCGGTTCCTCGAAATGGTGTCTAGTGAAGCCACAGATGTAGACACCATTTCGAGGAACCGACTGCCTACTGCCTCGGA

shLuc (luciferase-directed, field-standard neutral control; verbatim from a published miR-E):
TGCTGTTGACAGTGAGCGCCCGCCTGAAGTCTCTGATTAATAGTGAAGCCACAGATGTATTAATCAGAGACTTCAGGCGGTTGCCTACTGCCTCGGA
```

To go into a vector these 97-mers are normally PCR-amplified with the standard miR-E primers
(`miRE-Xho-fw` / `miRE-EcoR-rev`), which add the XhoI/EcoRI arms — intentionally **omitted here**.

## Caveats — read before ordering

1. **Genome-wide specificity — screened (`knockdown/offtarget/`).** Each 22-nt guide was searched
   exhaustively (≤3 mismatches) against the full human + mouse + rat RefSeq mRNA transcriptome.
   **sh1 and sh2 are clean** — no non-ZIP7 transcript within 3 mm in any species; **sh3** has only 3
   off-targets, all at 3 mm, none human, **none an SLC39A paralog** (one seed-intact rat *Ric8a*).
   All three hit **all seven ZIP7 transcripts** (human SLC39A7 var 1/2/3 + mouse ×2 + rat ×2) at 0 mm.
   Still **not** screened: seed-mediated (miRNA-like) 3′UTR off-targets — use siSPOTR/TargetScan for
   that. See `knockdown/offtarget/zip7_offtarget_report.md`.
2. **sh2 guide contains `UGUGU`** (a TLR7/8 motif). Minor for an *expressed* shRNA; more relevant for
   *synthetic* siRNA, where a 2′-OMe on the passenger or choosing sh1 avoids it. **sh1 is the lead.**
3. **Isoform coverage:** all three target CDS, so they hit both annotated human isoforms + mouse +
   rat. They do **not** distinguish ZIP7 variants (total knockdown, as intended).
4. Docking ≠ function: pair ZIP7 knockdown with the zinc/CK2 readouts below to connect it to the
   clasp hypothesis.

## Validation plan

- **Knockdown:** RT-qPCR with the **pan-species (h/m/r) ZIP7 primers in `knockdown/qpcr/`** (lead
   assay: 103 bp, spans the exon 6/7 junction, 0 in-silico off-targets) + ZIP7 Western; expect both
   sh1 and sh3 to drop it (two independent sites ⇒ on-target).
- **Mechanistic readouts tied to the model:** cytosolic labile Zn²⁺ (FluoZin-3), phospho-ZIP7
   (Ser275/276), and clasp-dependent AKAP6 nuclear-envelope retention / NE-MTOC MT regrowth.
- **Controls:** shSCR above (GC-matched, no 15-mer match to h/m/r ZIP7 CDS); rescue with an
   RNAi-resistant ZIP7 (silent mutations in the sh1 site) is the cleanest specificity control.

## Provenance / reproduce

- CDS: NCBI RefSeq via E-utilities — human `NM_006979.3`, mouse `NM_008202.2`, rat
  `NM_001008885.2`, human iso2 `NM_001288777.2` (saved in `knockdown/cds/`; fetch in
  `knockdown/fetch_cds.sh`).
- `python3 -I knockdown/zip7_conserved_knockdown.py knockdown/cds > knockdown/zip7_knockdown_constructs.json`
  regenerates the full ranked list + all construct sequences (incl. pLKO.1 oligos + scramble).
- Design rules: Ui-Tei et al. 2004; Reynolds et al. 2004. Vector format: Addgene pLKO.1-TRC.
- miR-E backbone (5′ arm `TGCTGTTGACAGTGAGCG`, loop `TAGTGAAGCCACAGATGTA`, 3′ arm
  `TGCCTACTGCCTCGGA`; 18+22+19+22+16 = 97) and the base-of-stem passenger mismatch rule are
  from Fellmann et al. 2013 *Cell Rep* (doi:10.1016/j.celrep.2013.11.020) and the Nat-Protoc
  shRNA-transgenic-mouse pipeline, cross-checked against three independent published miR-E/miR-30
  constructs. SplashRNA guide prediction: Pelossof et al. 2017.
