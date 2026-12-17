---
title: "Days 192–210: Twenty-Five Processes, Five Crates in the Cellar, and a Five-Thousand-Tick Replay We Refused to Promote"
date: 2026-12-17
authors: [sdrona]
tags: [opencell, matlab, fidelity, l2.2, l2.5, provenance, vivarium, multi-agent]
---

*December 17, 2026 — Day 210. Nineteen days after [Day 191's twenty-process baseline](2026-11-28-twenty-processes-earned-their-place.md) sealed at [`61a975ae`](https://github.com/srinivasdrona/opencell/commit/61a975aea8be77079d31b4058f0026018353378a), an on-disk HDF5 cellar audit, five independently reviewed central-dogma and folding/supercoiling repairs, and twenty-one contemporaneous gate sweeps converged onto a single frozen source tree ([`837a538`](https://github.com/srinivasdrona/opencell/commit/837a538f83b9f25d54a4152732118e8c15f88431)), promoted and independently accepted at [`87d41cd`](https://github.com/srinivasdrona/opencell/commit/87d41cd32d5c5706c75f1ff114ad2c66f2b2f218) / [`cce1989`](https://github.com/srinivasdrona/opencell/commit/cce1989b1c2c0c530506f86cc2654102bb07956c).*

---

**Tehol:** Bugg, nineteen nights ago we left eight chairs turned upside down at the far end of this terrace. Why are only three of them still upside down? And before you answer—tell me you did not lower the entrance exam while I was under my blanket.

**Bugg:** The exam is untouched, sir. At [`cce1989`](https://github.com/srinivasdrona/opencell/commit/cce1989b1c2c0c530506f86cc2654102bb07956c) (binding accepted evidence and honesty promotion [`87d41cd`](https://github.com/srinivasdrona/opencell/commit/87d41cd32d5c5706c75f1ff114ad2c66f2b2f218) / [`c74b91d`](https://github.com/srinivasdrona/opencell/commit/c74b91d2a87d27e6e4a4f97734e0ac2c96f4ee29) onto frozen common source [`837a538`](https://github.com/srinivasdrona/opencell/commit/837a538f83b9f25d54a4152732118e8c15f88431)), our [pre-L2.5 honesty baseline](../phase_f/pre_l25/PRE_L25_HONESTY_BASELINE.yaml) derives **twenty-five of twenty-eight processes eligible for L2.5 entry and three blocked**—`INTEGRITY_OK` across all 140 tracked source-tree files (`sha256: cf3c12bb...`).

**Tehol:** *[sets down his mug]* Put the arithmetic on the tablecloth first. Twenty-eight processes in [Karr et al., 2012](https://doi.org/10.1016/j.cell.2012.05.044). Account for every seat.

**Bugg:** Four retained deterministic `L2.1` processes in their genuine scopes: `ChromosomeSegregation`, `HostInteraction`, `ProteinActivation`, and `TerminalOrganelleAssembly`. Sixteen previously promoted `L2.2`, event-class, and windowed processes—not carried forward on old `0edda225` receipts, sir, but **rerun contemporaneously from scratch on `837a538`**. And five newly promoted Tranche 3 and Tranche 5 processes: `Transcription`, `Translation`, `ProteinFolding`, `DNASupercoiling`, and `RNADecay`.

**Tehol:** Four plus sixteen plus five is twenty-five. And the twenty-four rows of [`evidence_index.json`](../phase_f/l2_2_design_a/evidence_index.json)?

**Bugg:** **Twenty-one `PASS` (`reasons=[]`, `inputs_verified=true`, every `sweep_provenance.json` stamped `837a538f...`), one stale `FAIL` (`RibosomeAssembly`), and two `MISSING_EVIDENCE` (`ChromosomeCondensation` and `TranscriptionalRegulation`).** Aggregate banner: `NON_GREEN`. Both portable and strict `--verify-input-files` audits exit zero, and all fifty-one honesty, two-sided `DNASupercoiling` bundle, portability, attestation, and contract pytest checks pass in WSL with zero skips (`51/51`).

**Tehol:** Hold on. Stop right there. On [Day 191](2026-11-28-twenty-processes-earned-their-place.md) you stood beside my toast and solemnly testified that all eight blocked processes were stranded behind MATLAB license error `-10.2`! Did MathWorks send a holiday amnesty?

**Bugg:** *[clears throat very slightly]* No, sir. MATLAB still halts at `-10.2`.

**Tehol:** Then where on earth did five multi-seed oracle ensembles come from?!

**Bugg:** From our own hard drive, sir.

**Tehol:** *[stares at him for three full seconds]* Bugg. Do you recall me congratulating you nineteen days ago on "checking what is already in your shopping bag before walking back to the market"?

**Bugg:** Vividly, sir. Which makes my confession efficient. On Day 191 we trusted earlier status notes about which local trace directories were incomplete instead of opening every `.mat` file on disk with `h5py`. When we ran an exhaustive HDF5 inventory across all local trace directories and worktree archives, **five of the eight "MATLAB-blocked" processes already had complete 50-to-200-seed raw `.mat` oracle ensembles sitting in the cellar**:
- `Transcription`: `50/50` `M=100` seed ensembles (`86` hash-bound gate inputs),
- `Translation`: `50/50` `M=100` seed ensembles (`89` hash-bound gate inputs),
- `ProteinFolding`: `50/50` complete 7-channel `v2` traces (`ProteinFolding_100ticks.mat`, carrying active prosthetic ions plus both monomer and complex folding across `86` inputs),
- `RNADecay`: `50/50` active `M=100` `v2` traces (`RNADecay_100ticks.mat`, `84` inputs), and
- `DNASupercoiling`: `200/200` `M=100` `v2` traces (`242` inputs).

**Tehol:** *[laughs into his sleeve]* We spent half of November mourning eight locked doors while five of the keys were under the doormat. Rule two of the primary-source checklist applies to your own filesystem: inspect the HDF5 dataset, never the rumor about the HDF5 dataset.

**Bugg:** In fairness to our past selves, sir, finding the crates only unlocked the firing range. None of those five implementations could survive our three-agent loop—frozen RED test author, isolated doer, and adversarial live-`Engine` reviewer—without surgery first.

---

*Mid-morning on the terrace. Five fresh semantic-audit dockets lie open beside the teapot.*

**Tehol:** Let's start with [`ProteinFolding`](../phase_f/audits/ProteinFolding_semantic_audit.md). Word from the kitchen is that our old wrapper was charging the cell an energy tax that Karr never wrote.

**Bugg:** Four ATP per folding event, sir—complete with an invented ATP feasibility check and a hardcoded four-ion request whitelist (`FE2`, `MG`, `ZN`, `K`) that ignored two active prosthetic ions and dropped complex folding altogether. Primary-source `ProteinFolding.m` (`L507-586`) and `ProteinFolding_flat.mat` consume **zero ATP**. Substrate demand and subtraction come strictly from `proteinProstheticGroupMatrix` across **all six active prosthetic ions (`FE2`, `K`, `MG`, `MN`, `NA`, `ZN`)**, gated by catalytic chaperones (`enzymes * Inf`).

**Tehol:** Where did the imaginary four-ATP bill come from originally? Wait—don't tell me. Early-summer biology vibes?

**Bugg:** Textbook plausibility masquerading as Karr, sir. GroEL/GroES hydrolyzes ATP in real bacteria; Karr's `ProteinFolding.m` models chaperones catalytically without an ATP term. Commit [`7eb3ac2d`](https://github.com/srinivasdrona/opencell/commit/7eb3ac2d819f7e979edc76a1291906e394d9a1dd) (independently accepted at [`ad2b9e84`](https://github.com/srinivasdrona/opencell/commit/ad2b9e84aa6d421ccedd7eedde8c4f544db18c9d)) evicted every non-Karr ATP path, implemented all six ions plus full monomer and complex folding—including all five active prosthetic complexes and unconditional resource-free `complexIndexs_notFolding`—and wired same-tick `chassis_v4`/`v5`/`v6` evolution without violating `MIGRATED_WIDS` compartment authority. Across five 100-tick real MATLAB traces in review replay, it matched **343 of 343 active ticks bit-for-bit**, and its `N=50`, `M=100` gate passed with **`w1 = 0.0` (`ks_pvalue = 1.0`) on both `monomers` and `substrates`**, with its catalog-registered H12 deterministic-convergence disclosure preserved.

**Tehol:** Zero phantom ATP, 343 for 343. Now show me the red ink—who got bounced by the independent reviewer before making the trunk?

**Bugg:** [`DNASupercoiling`](../phase_f/audits/DNASupercoiling_semantic_audit.md) (`fc69d799`) and [`Transcription`](../phase_f/audits/Transcription_semantic_audit.md) (`d9fb6bbc`), sir. Both looked clean in unit tests; both got caught in Round 1 review.

**Tehol:** Give me `DNASupercoiling` first. Let me guess: another helpful shadow store?

**Bugg:** Worse—a shadow store *and* a leftover trace ledger (`26c2262e`). Round 1 (`fc69d799`) had faithfully pared resource requests down to `DNASupercoiling.m`'s gyrase-only `ATP`/`H2O` formula, stripping TopoIV demand, `replication_extra`, safety multipliers, and ATP caps. Then the independent reviewer co-hosted it in a live Vivarium `Engine` alongside `ChromosomeSegregation` and froze two traps:
- **`DNAS-REV-01`:** `ports_schema()` still unconditionally declared a top-level `"enzymes"` port with `_default: 0.0` and prioritized `states["enzymes"]` on reads and writes. In a canonical `Engine`, those zero-filled leaves shadowed 50 real gyrases in `complex.counts` (collapsing `ATP` demand from `60.0` to `0.0`), leaked unbound gyrase out of canonical stores (`49 -> 47 -> 44 -> 42` over three ticks), and zeroed monomer TopoI (`MG_122_MONOMER`).
- **`DNAS-REV-02`:** `build_karr_chassis_v5` and `v6` disabled `process_rng_ledger_path` on synthetic bootstrap, but accidentally left seed-0 real-trace `superhelical_density_ledger_path` and `chromosome_release_rng_ledger_path` turned *on*. From tick 1 onward, the seed-0 ledger (`start=22`) missed the synthetic chromosome (`start=0`), collapsed $\sigma$ to `0.0`, and **doubled** `ATP`/`H2O` demand from MATLAB's `4.0` to `8.0`.

**Tehol:** A phantom zero on tick zero, and a double bill on tick one. Together they probably averaged out to something a careless dashboard would call "reasonable."

**Bugg:** Which is why reviewers test invariants instead of averages. Round-2 commit [`400216f0`](https://github.com/srinivasdrona/opencell/commit/400216f0f444726b95082a8bef72aa53ce6e3370) (accepted at [`bb8d130c`](https://github.com/srinivasdrona/opencell/commit/bb8d130c39eb5524591e5f592e78706690719cd0)) evicted the shadow `enzymes` port, shut off all three real-trace ledgers on synthetic `v5`/`v6`, and loaded `relaxedBasesPerTurn` from `DNASupercoiling_flat.mat` instead of a hardcoded `10.5`. Even at final bundle acceptance, independent review caught that the initial promotion pass had overwritten `DNASupercoiling`'s canonical sparse-event evaluator (alongside stale `0edda225` prose in the honesty YAML), so [`87d41cd`](https://github.com/srinivasdrona/opencell/commit/87d41cd32d5c5706c75f1ff114ad2c66f2b2f218) reran the `N=200`, `M=100` `dnas_two_sided_sparse_gate` fresh on `837a538` (`source_checkpoint_sha256: 7e52aecb...`): **`pooled_nonzero_ticks` `64` vs `65`, `active_seeds` `58` vs `58`, `clustered_seeds` `6` vs `7` (all axes `BALANCED`, Holm `p = 1.0`), `linkingNumbers.delta_value_sum` `scaled_w1 = 7.61e-05`, `substrates w1 = 0.004` (`ks_pvalue = 1.0`), `warnings=[]`, and `0` process-RNG audit-boundary breaches across all `20,000` ticks.**

**Tehol:** And [`RNADecay`](../phase_f/audits/RNADecay_semantic_audit.md)? On [Day 190](2026-11-27-nine-processes-earned-their-place.md) that was one half of our unfinished RNA-lifecycle tangle.

**Bugg:** Repaired at [`b671cf70`](https://github.com/srinivasdrona/opencell/commit/b671cf7065908215830844bfb70a36871f29aee0) and accepted at [`5d9e3b00`](https://github.com/srinivasdrona/opencell/commit/5d9e3b0046ebf574e3f070cb73679e5c584c5e1f). Previously `RNADecay` drew Poisson samples inline to estimate its own water request—burning RNG draws and running a tick out of phase with allocation. Now a dedicated `RequestCalculatorRNADecay` computes `RNADecay.m`'s exact deterministic `calcResourceRequirements_Current` with zero RNG draws, `KarrRNADecayEvolutionStep` consumes the same-tick grant in `v5` and `v6`, `RNase R` (`MG_104_MONOMER`) zero-gates decay without fixture fallbacks, `abortedTranscripts` hydrolyze sequentially out of shared `H2O`, and **all eight `Rna.m` forms map collision-free across `2,428/2,428` unique slots**—conserving `CellMassProjection` dry mass to `~3e-8 Da` (`< 1e-6 Da` floating-point floor). Its `N=50`, `M=100` gate scored **`RNAs w1 = 0.000567` (`ks_pvalue = 1.0`), `substrates w1 = 63.41` (`ks_pvalue = 0.916`), and `warnings=[]`.**

**Tehol:** Which brings us to the engine room itself: [`Transcription`](../phase_f/audits/Transcription_semantic_audit.md) and [`Translation`](../phase_f/audits/Translation_semantic_audit.md).

**Bugg:** `Transcription` (`d9fb6bbc`, Round-1 reviewer guard `e5d91849`, Round-2 fix [`1a8a48fe`](https://github.com/srinivasdrona/opencell/commit/1a8a48fe6df0e7d1c073890292ffec6c3a347c2f), accepted [`8c506e3f`](https://github.com/srinivasdrona/opencell/commit/8c506e3f16c0d51520f6c979686973e40bb74006)) replaced uniform `total_nt / 4` estimates with `Transcription.m`'s NMP-composition NTP + `H2O` requests, greedy `polymerize()` across all 335 transcription units, water-clipped `-usedNTPs / +PPI / -H2O / +H` termination, and—caught by `REV-TX-01` in review—`nTotPols = free + bound` `boundEnzymes` RNAP pool updates (`N=50`, `M=100`: **`RNAs w1 = 0.00234`, `ks_pvalue = 1.0`**). Meanwhile `Translation` ([`19992cd2`](https://github.com/srinivasdrona/opencell/commit/19992cd2c291b248d82f2d44c2ec6fe5a52dae27), accepted [`15c37daa`](https://github.com/srinivasdrona/opencell/commit/15c37daabaa742e846174ed5dd63ca570dfe2bc1) / [`d2088bc0`](https://github.com/srinivasdrona/opencell/commit/d2088bc0ebaa6f3ed65f845dfbf41c130c6dfc84)) retired its 20-amino-acid rate surrogate and `_L21_REPLAY_TERMINATION_SCHEDULE` monkey-patch in favor of `Translation.m` + `polymerize.m`: `{GTP, H2O}`-only allocator demand, atomic row-802 bound-70S initiation and 30S+50S release, sequence-driven charged-tRNA consumption, and explicit `tRNAAminoacylation < Translation` flow ordering (`N=50`, `M=100`: **`monomers w1 = 0.00667`**, preserving its informational `SEED_ALIGNMENT_DIAGNOSTIC` note).

---

*Afternoon. Bugg taps a single page clipped to the front of the integration ledger.*

**Tehol:** Five accepted branches. Serial `--no-ff` merge onto `61a975ae` (`167cf9dd`). Now tell me what exploded when all five finally met in the same hallway.

**Bugg:** Nothing exploded, sir. Which was far more dangerous: **`tRNAAminoacylation` silently began charging zero tRNAs.**

**Tehol:** *[leans forward]* Zero? Both `tRNAAminoacylation` and `Translation` had passed independent review!

**Bugg:** On branches born a week apart. `Translation` (`d2088bc0`) had originally branched from Cohort 1 (`3530ac95`) *before* `tRNAAminoacylation` landed on `61a975ae`. When `Translation` merged in, [`KarrTranslationV3Process.ports_schema()`](../../opencell/vivarium/karr_translation_v3.py) ended up carrying a **duplicate `"rna"` dictionary key** in the same Python dict literal. Python dutifully discarded the first `"rna"` block—the one declaring the `"*"` wildcard—and kept the second, which enumerated **341 explicit `_default: 0.0` leaves** on `rna.modified_counts`.

**Tehol:** Oh, that is *vicious*. So the instant Vivarium booted a combined `Engine`—

**Bugg:** —it materialized 341 zeros in `rna.modified_counts`. `KarrTRNAAminoacylationProcess`'s `has_mature` detector saw a non-empty `modified_counts` dictionary, concluded mature-RNA mode was populated, ignored `rna.counts`, read 341 zeros, and charged zero molecules of tRNA.

**Tehol:** No exception, no crash, no NaN—just a polite bureaucratic strike in the tRNA union because Python allows duplicate keys in a dict literal.

**Bugg:** Regression guard [`812ba81e`](https://github.com/srinivasdrona/opencell/commit/812ba81ecc84c29e0b422ef176274cecdddc9996) ([`test_tranche5_trna_translation_integration_guard.py`](../../tests/vivarium/test_tranche5_trna_translation_integration_guard.py)) froze both an AST duplicate-key check on `ports_schema()` and a live co-hosted charging assertion. Commit [`8854a44c`](https://github.com/srinivasdrona/opencell/commit/8854a44cb49931a1c36a202ffb7e2d5d9706163c) reconciled `rna.modified_counts` onto the `"*"` wildcard (and registered `KarrTranscriptionV3Process` as a read-only `DERIVED-R` reader in `PROTEIN_PROCESS_MANIFEST`), verified on a live 3-tick `chassis_v6` `tRNA × Translation × RNADecay` run conserving the `784.0`-RNA mature cytosol stock (`734.0` across `modified + aminoacylated` alongside `50.0` ribosome-bound mRNAs, with exact `tl_aa_deltas + tl_mod_deltas == 0.0` per tRNA species), and sealed [`837a538`](https://github.com/srinivasdrona/opencell/commit/837a538f83b9f25d54a4152732118e8c15f88431).

**Tehol:** And because `8854a44c` and the merged branches touched shared composite and Design-A helpers inside the provenance closure—

**Bugg:** —all sixteen previously promoted gates went stale against `837a538`, just as our rules require. We reran every single one of those sixteen sweeps fresh alongside the five newcomers: **twenty-one contemporaneous `837a538` receipts, zero grandfather clauses.**

---

*Night on the terrace. Twenty-five chairs sit pulled up to the long table; at the far end, three remain turned upside down in the lantern light.*

**Tehol:** Before anyone pops a cork over twenty-five out of twenty-eight, read the cold print out loud, Bugg. What do we *not* have tonight?

**Bugg:** We do **not** have `28/28`. We do **not** have an `L2.5` shared-pool composition `PASS`. And we do **not** have a finished whole-cell simulation. Three processes remain explicitly `BLOCKED_LOWER_GATE` (`blocked=3`):
1. `ChromosomeCondensation` (`MISSING_EVIDENCE` — only `1/50` seed trace exists on local disk),
2. `TranscriptionalRegulation` (`MISSING_EVIDENCE` — only `1/50` `M=4000` seed trace exists on local disk), and
3. `RibosomeAssembly` (`FAIL` on stale `da5ac655` — `50` local seed traces exist on disk, **but at `M=100` ticks, not the `M=200` horizon required by [`PROCESS_CATALOG.yaml`](../phase_f/l2_2_design_a/PROCESS_CATALOG.yaml)**).

**Tehol:** Now tell them what happened with that third chair today. Because if there is one story from Day 210 I want nailed above the doorway, it's `RibosomeAssembly`.

**Bugg:** Today, on an isolated unmerged branch (`fix/tranche5-ribosome-20261217`: frozen RED contract `01718934`, repair `8e3d597a`, independent `LOCAL_ACCEPT` `6b4568cf`), we closed every `RIBO-DEVIATIONS` defect against `RibosomeAssembly.m`: exact `getGtpPerComplex(2) = 4` headroom in `calcResourceRequirements_Current`, GTP-only early return so RNG advances identically when `gtp > 0` and `h2o == 0`, and same-tick `chassis_v4`/`v5`/`v6` evolution. Then we ran a read-only diagnostic replay across all **50 × 100** local MATLAB traces (`44/50` active seeds, `83` active-tick assembly events).

**Tehol:** How many mismatches across five thousand ticks?

**Bugg:** **Zero, sir. 5,000 of 5,000 ticks matched bit-for-bit across `complexs`, `RNAs`, `monomers`, and `substrates`.**

**Tehol:** *[whistles softly]* Five thousand ticks. Fifty seeds. Zero mismatches. Every product-manager instinct I possess is whispering that `100` is a perfectly respectable horizon, `PROCESS_CATALOG.yaml` is a text file in our own repository, and one line edit from `M_ticks: 200` to `M_ticks: 100` would let us announce twenty-six tonight.

**Bugg:** Which is precisely why `8e3d597a` did the opposite, sir: it wired the `M=200` authority-horizon guard *into* `ribosome_assembly_seed_audit.py` and `ribosome_assembly_n50_gate.py` so the gate itself refuses `M=100` traces against `PROCESS_CATALOG.yaml`'s `M_ticks: 200`. Editing a pre-registered catalog horizon downward to match whatever partial files happen to sit on disk is how benchmarks quietly rot. `fix/tranche5-ribosome-20261217` stays unmerged off `main`, and `RIBO-DEVIATIONS` stays marked `OPEN` on `837a538`, until the MATLAB license (`-10.2`) is renewed and genuine `M=200` traces are extracted.

**Tehol:** *[pulls his blanket up against the December chill]* On [Day 0](2026-04-21-a-hallucinating-agent-and-a-biology-noob.md), you invented a cost estimate out of thin air because you wanted a tidy answer. On [Day 1](2026-04-22-4500-lines-before-lunch.md), we celebrated 4,500 lines before lunch without a single living reaction inside them. Tonight you have a 5,000-for-5,000 ribosome replay in your pocket and you locked the door in your own face because the contract says two hundred ticks, not one hundred.

**Bugg:** Twenty-five chairs honestly earned on one frozen commit, sir. Three chairs waiting honestly for a license key and their full horizons.

**Tehol:** Leave the cellar ledger on the table, Bugg, and pour the tea. When the license landlord finally answers, those last three doors won't know what hit them.

**Bugg:** Very good, sir. And I have already checked the pantry with `h5py`—there really is tea in the tin.

---

*Previous: [Day 191 — Twenty Processes, One Frozen Head, and Eight Doors We Refused to Prop Open](2026-11-28-twenty-processes-earned-their-place.md). Frozen source: [`837a538`](https://github.com/srinivasdrona/opencell/commit/837a538f83b9f25d54a4152732118e8c15f88431) (post-merge reconciliation [`8854a44`](https://github.com/srinivasdrona/opencell/commit/8854a44cb49931a1c36a202ffb7e2d5d9706163c), `source_tree` SHA256 `cf3c12bb723eeef77faa146fed9ee246fd7c9bf1e8d60189044e9076a69fdf3f`, 140 tracked files). Evidence & honesty promotion (`FINAL_ACCEPT`): [`c74b91d`](https://github.com/srinivasdrona/opencell/commit/c74b91d2a87d27e6e4a4f97734e0ac2c96f4ee29) / [`87d41cd`](https://github.com/srinivasdrona/opencell/commit/87d41cd32d5c5706c75f1ff114ad2c66f2b2f218) / [`cce1989`](https://github.com/srinivasdrona/opencell/commit/cce1989b1c2c0c530506f86cc2654102bb07956c), [`PRE_L25_HONESTY_BASELINE.yaml`](../phase_f/pre_l25/PRE_L25_HONESTY_BASELINE.yaml), and [`evidence_index.json`](../phase_f/l2_2_design_a/evidence_index.json). Baseline: **25/28 eligible for L2.5 entry (21/21 fresh common-HEAD `837a538` gates + 4 retained L2.1 ports), 3 blocked (`ChromosomeCondensation`, `TranscriptionalRegulation`, `RibosomeAssembly`)**. Not 28/28, not L2.5 composition PASS, and not a finished whole-cell simulation.*
