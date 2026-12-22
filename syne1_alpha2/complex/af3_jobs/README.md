# AF3 job specs (AlphaFold Server, dialect v3)

Ready-to-run AlphaFold3 Server jobs for the α2–AKAP6 zinc-clasp model. Each is
`[{name, modelSeeds, sequences:[nesprin, AKAP6, Zn], dialect, version}]`. Upload the JSON,
or build on the server from the two protein sequences + 1 Zn²⁺ ion. Each job returns 5 models;
download the zip and analyze with `complex/akap6_ensemble.py` (clasp bridging, His-face/N-term
ordering, Rg) the same way as WT/2CA.

Chain A (nesprin-1α2 1–450) and AKAP6 numbering are consistent across all jobs: the 585–1187
fragment is exactly `Q13023[585:1187]`, so His822/His879 and Cys25/Cys27 keep their native numbers.

| job file | nesprin | AKAP6 | purpose |
|---|---|---|---|
| (run) `af3_output/nesWT_AKAP6_585_1180_Zn/` | WT | 585–1187 | WT reference (5 models) |
| (run) `af3_output/nes2CA_AKAP6_585_1180_Zn/` | C25A/C27A | 585–1187 | cysteine mutant (5 models) |
| `job_nesWT_AKAP6_H822A_H879A_Zn.json` | WT | 585–1187, **H822A+H879A** | symmetric 2+2 control — should phenocopy C25A/C27A (clasp lost, spectrin contact kept) |
| `job_nesWT_AKAP6_full_Zn.json` | WT | **full-length 1–2319** | exploratory — does the nesprin footprint extend beyond 585–1187? does full context change the extended↔compact behavior? (~2770 tokens; expect mostly low-confidence disorder outside the spectrin repeats — not a controlled comparison) |

Predicted results:
- **H822A/H879A**: Zn no longer bridges; Zn↔nesprin PAE collapses (mirror of 2CA's Zn↔AKAP6);
  nesprin N-terminus undocks; Contact 1 (spectrin) retained. If it does NOT phenocopy, the
  His822/His879 assignment is wrong — a real falsification test.
- **Full-length**: use as a one-off sanity/exploration; keep the 585–1187 fragment for all
  controlled comparisons.
