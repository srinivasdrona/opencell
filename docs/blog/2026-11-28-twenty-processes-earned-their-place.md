---
title: "Day 191: Twenty Processes, One Frozen Head, and Eight Doors We Refused to Prop Open"
date: 2026-11-28
authors: [sdrona]
tags: [opencell, matlab, fidelity, l2.2, l2.5, provenance, vivarium, multi-agent]
---

*November 28, 2026 — Day 191. Twenty-four hours after [Day 190's nine-process baseline](2026-11-27-nine-processes-earned-their-place.md) landed at `3530ac95`, eleven repaired processes and five refreshed Cohort 1 soloists converged onto a single frozen source tree (`0edda225`), with final gate bundles and honesty audits sealing across the UTC midnight boundary (`2026-11-28T23:51Z`).*

---

**Tehol:** Bugg, the scale is gone from my breakfast table, there is actual toast on my plate, and you are standing at attention like a man about to confess to an arithmetic crime. Speak before the butter cools.

**Bugg:** Twenty processes on one frozen head, sir.

**Tehol:** *[pauses with toast halfway to his mouth]* Phrasing, Bugg. I just woke up.

**Bugg:** Frozen Git `HEAD` [`0edda225`](https://github.com/srinivasdrona/opencell/commit/0edda225c487360ab3fcbb0d5ef9ee0e3e9cf98b), sealing reconciled source [`d37154c`](https://github.com/srinivasdrona/opencell/commit/d37154c4d4021ac4af0ba7eed0cb6f11689694d9), sir. Yesterday our [honesty baseline](../phase_f/pre_l25/PRE_L25_HONESTY_BASELINE.yaml) stood at **nine of twenty-eight processes eligible for L2.5 entry and nineteen blocked**. Today, at [`c0893502`](https://github.com/srinivasdrona/opencell/commit/c08935027dea181cc4395e841f2ed010a4635697) (binding evidence promotion [`ad001293`](https://github.com/srinivasdrona/opencell/commit/ad0012932d350bbcbd75c59f3f9c8e8eef0658ba)), it derives **twenty of twenty-eight eligible and eight blocked**—`INTEGRITY_OK` across all 140 tracked source-tree files (`sha256: 6f99316c...`).

**Tehol:** Hold everything. It took us five weeks and three treasury scales to climb from four to nine. How did we climb from nine to twenty in a single day without firing the auditor?

**Bugg:** Because we spent those five weeks building the floor instead of painting the ceiling. Once Cohort 1 closed the three-reader `CellMassProjection`, the monomer-only `P10b` subtotal, the private `mcg16807` RNG codec, and the strict input-hash capture contract, eleven blocked processes no longer needed new philosophy. They needed primary-source MATLAB repairs run through three separate pairs of hands: **a test author who freezes a failing contract, a separate doer who may not edit the tests, and an independent reviewer paid to break the result in a live Vivarium `Engine`.**

**Tehol:** Put the whole roster on the table before I touch the marmalade. No category errors, no mystery denominators. Twenty-eight processes in [Karr et al., 2012](https://doi.org/10.1016/j.cell.2012.05.044). Show me the twenty.

**Bugg:** Four retained deterministic `L2.1` processes, unchanged in their genuine scopes: `ChromosomeSegregation`, `HostInteraction`, `ProteinActivation`, and `TerminalOrganelleAssembly`. Five Cohort 1 `L2.2` processes—`ProteinTranslocation`, `ProteinModification`, `RNAProcessing`, `RNAModification`, and `ProteinProcessingII`—not grandfathered in from yesterday, sir, but **rerun from scratch on `0edda225`**. And eleven newly promoted processes across Tranches 2, 3, and 4: `ProteinProcessingI`, `tRNAAminoacylation`, `ProteinDecay`, `MacromolecularComplexation`, `ReplicationInitiation`, `Metabolism`, `DNADamage`, `DNARepair`, `Replication`, `FtsZPolymerization`, and `Cytokinesis`.

**Tehol:** Four plus five plus eleven is twenty. And the [L2.2 evidence index](../phase_f/l2_2_design_a/evidence_index.json) across its twenty-four stochastic, event, and windowed rows?

**Bugg:** **Sixteen `PASS` (`reasons=[]`, `inputs_verified=true`), six stale `FAIL`, and two `MISSING_EVIDENCE`.** Aggregate verdict: `NON_GREEN`. Both portable and strict `--verify-input-files` audits exit zero, and every single one of the sixteen green packets carries a contemporaneous `0edda225` `sweep_provenance.json` sentinel—zero retrospective paperwork.

**Tehol:** *[takes a bite of toast]* Sixteen fresh receipts, zero retrospective waivers, and an aggregate banner that still refuses to turn green while eight processes remain outside. Now tell me what tried to sneak past the reviewers while nobody was looking.

---

*Mid-morning on the terrace. Bugg spreads five red-inked rejection dockets across the warm flagstones.*

**Tehol:** Start with my favorite genre: the module that aces its unit tests and burns down the house the moment you plug it into the wall.

**Bugg:** That would be `ProteinDecay`, sir. The doer faithfully implemented all five stages of `ProteinDecay.m` across canonical six-compartment vectors. Isolated unit calls looked spotless. Then the independent reviewer dropped it into an actual `Engine.update(1.0)` tick and froze two production blockers (`6f14f44`).

**Tehol:** How bad?

**Bugg:** First, `ports_schema()` still declared `"set"` updaters on `monomers`, `complexs`, and `RNAs` instead of an elementwise `_accumulate_vector` callable. The instant `ProteinDecay` emitted a signed delta of `-1` to degrade one molecule, Vivarium dutifully *overwrote* the cell's entire pool stock with `-1`. Second, `build_karr_chassis_v3`, `v4`, and `v5` wired `substrates_allocated` to a dead-end path, so `KarrAllocationStep` grants never arrived. Both were repaired at [`40b8494`](https://github.com/srinivasdrona/opencell/commit/40b84940d028c4f0bb846fef22fd0f717c98d4a6) before `ProteinDecay` ever saw its fifty-seed, two-hundred-tick gate.

**Tehol:** A garbage disposal wired to replace the kitchen with `-1` kitchens. Magnificent. Next docket?

**Bugg:** `DNADamage`. When cytosine deaminates on the chromosome, it releases free small-molecule cytosine—`CSN`, molecular weight `111.1018 Da`. To keep our eight-species dry-mass ledger honest, [`cell_mass.py`](../../opencell/analysis/cell_mass.py) needed `CSN`'s weight. The doer's first patch opened `DNADamage_flat.mat` inside `CellMassProjection.build()` and appended `"DNADamage"` to `SHARED_MASS_CONSTRUCTOR_FILES` in `schema.py`.

**Tehol:** Wait. Yesterday we locked Cohort 1's `ProteinModification` capture guard to an exact thirty-five-file union!

**Bugg:** And the independent reviewer caught the thirty-sixth footprint immediately (`1a7eef0`). Touching `schema.py` would have broken Cohort 1's frozen 35-path capture contract. Instead of loosening the guard, [`ab3c901`](https://github.com/srinivasdrona/opencell/commit/ab3c901afcb5758854725eb9349096d852768a73) looked inside `ProteinActivation_flat.mat`—a file *already* loaded and hash-bound inside the thirty-five—found the full 722-metabolite WholeCellKB `states[Metabolite]` table sitting right there, read `CSN`'s `111.1018 Da` from it, and left `schema.py` byte-identical to `3530ac95`.

**Tehol:** *[grins]* Rule two of the primary-source checklist again: check what is already in your shopping bag before walking back to the market. What about its sister process, `DNARepair`?

**Bugg:** Standalone `KarrDNARepairProcess` (`75c00e3`) matched `DNARepair.m` across all twenty-six active and eight consumed substrates—`AMET`, `ATP`, the four dNTPs, `H2O`, and `NAD`—running BER, NER, HR, Polymerize, Ligate, RM, and DisA in `randperm(8)` order against shared `ChromosomeStore` footprints. The reviewer rejected it anyway (`5a44b78`): `chassis_v6` still lacked same-tick pre-allocation request and post-allocation evolution steps, leaving live chassis repair a tick behind its own resource request. [`d90668d`](https://github.com/srinivasdrona/opencell/commit/d90668d351c5135d8401e9d1a378ece0952ce4d5) wired `RequestCalculatorDNARepair -> karr_allocation_step -> KarrDNARepairEvolutionStep` across `v5` and `v6`.

**Tehol:** That's three. Give me the two shadow-store ghosts—I saw you underlining `Replication` and `FtsZPolymerization` twice.

**Bugg:** Both are object lessons in why schema defaults are sharp knives, sir. In `Replication`, the doer evicted every legacy `trace_hint` and hardcoded replay table, added `NAD` to the seven-substrate demand, and implemented sequence-exact `polymerize()` dNTP limiting (`983d6c3`). Yet in `build_karr_chassis_v5`, `KarrReplicationProcess` still declared an `enzymes` port alongside canonical `protein` and `complex`. Vivarium saw an unmapped port and politely materialized an anonymous, zero-filled thirteen-key `states["enzymes"]` dictionary. Inside `next_update()`, a guard checked `"enzymes" in states`, concluded flat-store mode was active, silently disabled split-store mode, and poured enzyme deltas into the anonymous void. Reviewer guard `5e486e2` caught it; [`f23edcd`](https://github.com/srinivasdrona/opencell/commit/f23edcd7c2363f8e26f2ec9431faa7746a421f2d) added explicit `use_split_enzyme_stores=True` so `v5` and `v6` never declare the shadow port at all.

**Tehol:** And `FtsZPolymerization` found an even cleverer way to haunt itself?

**Bugg:** A two-tick delayed haunting, sir. On tick 1 of a canonical standalone `Engine`, `evolve_state` dual-wrote its enzyme deltas to *both* canonical `protein.counts`/`complex.counts` and the unseeded default-zero `enzymes` port. Because tick 1 mutated `enzymes` away from zero, tick 2's owner resolver saw non-zero entries in `enzymes`, promoted the shadow store to active owner, and let the ghost take the wheel! Reviewer guard `1b7db65` froze the bug; [`71501da`](https://github.com/srinivasdrona/opencell/commit/71501da9e702058ae0678cd13bc8fe50fa47edb5) enforced strict single-owner resolution—`'canonical'`, `'flat'`, or `'internal'`—never dual-writing across surfaces.

**Tehol:** Five processes where isolated tests smiled and live integration sharpened the axe. If a single agent had written both test and fix, all five would be wearing green ribbons on `main` right now.

---

*Late afternoon. The wind off the canal rattles the ledger clips as Bugg opens the gate logs.*

**Tehol:** Tell me about `ReplicationInitiation`. Rumor from the cellar says MATLAB and Python disagreed on how to count to one.

**Bugg:** On tick zero, no less. `ReplicationInitiation`'s fifty-seed `M=200` ensemble lives in zero-based directories `s000` through `s049`, while MATLAB's embedded `metadata/rng_seed` is documented one-based: `1` through `50`. In October, shared input-binding commit [`5a94d0f`](https://github.com/srinivasdrona/opencell/commit/5a94d0fdd107f19f3b639b6aa8ab4792619cb427) added a strict `embedded_seed == seed` check. The moment `ReplicationInitiation` opened `s000`, `1 != 0` tripped the alarm.

**Tehol:** And the lazy fix—editing `_l2_2_design_a_runner_helpers.py` to forgive `seed + 1`—would have changed the shared helper hash and invalidated fifteen sibling gates.

**Bugg:** Precisely. So the test author froze [`b9b4d29`](https://github.com/srinivasdrona/opencell/commit/b9b4d2981e48f8b9903ead4f4041174c480c00e8) pinning both shared runner files and `schema.py` byte-identical to `3530ac95`. Then [`2cfbbc3`](https://github.com/srinivasdrona/opencell/commit/2cfbbc36b0cbc156c1b8ad46a90b4dffa8e1c09d) built a fail-closed loader inside `ReplicationInitiation`'s own `_l2_2_repinit_runner_helpers.py`: enforcing exact `embedded_seed == seed + 1`, rejecting duplicates or schema drift, and verifying pre- and post-load SHA256 hashes across all eighty-nine inputs. Once unlocked, the `N=50`, `M=200` [gate](../phase_f/audits/ReplicationInitiation_semantic_audit.md) passed cleanly: **`complexs` `w1 = 0.0324`, `substrates` `w1 = 0.00376`, and `ks_pvalue = 1.0` on both channels.**

**Tehol:** Not a single sibling packet disturbed. What about the division pair—`FtsZPolymerization` and `Cytokinesis`? In September those two nearly monopolized a month of wall time.

**Bugg:** On the twenty-cell division cohort, `FtsZPolymerization`'s `M=200` windowed gate scored `0.0227` on enzymes (against threshold `0.1339`), `0.0065` on substrates (against `0.0802`), and `0.0` maximum monomer projection discrepancy. And [`Cytokinesis`](../phase_f/audits/Cytokinesis_semantic_audit.md)—after [`5009ce6`](https://github.com/srinivasdrona/opencell/commit/5009ce6111ba903739f76e02fc5a45948b13288b) and [`89c542f`](https://github.com/srinivasdrona/opencell/commit/89c542f515c44f1d75b6717cc452c90063409862) removed the legacy zero-GTP `gtp_wid` slot and wired MATLAB's `147`-cycle, `39,834`-`H2O` lifecycle contract—ran `N=20`, `M=5000` ticks of event-class authority replay: **100,000 checked ticks, 2,940 ring-contraction transitions, and 0 mismatches across all fifteen channels (`w1 = 0.0` everywhere).**

**Tehol:** One hundred thousand ticks without missing a single pinch. Meanwhile `MacromolecularComplexation` (`7d5cce8`) evicted its silent cluster-1 Monte Carlo fallback, `ProteinProcessingI` (`fd847c2`) and `tRNAAminoacylation` (`4ceca28`) closed their primary-source stoichiometry with registered H12 deterministic-convergence disclosures intact, and `Metabolism` (`82d049b`) unified chassis `v5`/`v6` and Design-A on `glpk` with live compartmented flux bounds and seeded `randperm` ordering. Surely merging eleven accepted branches onto one trunk was a victory lap?

**Bugg:** *[coughs politely]* Never call a merge a victory lap before running the combined topology, sir.

**Tehol:** Who collided with whom?

**Bugg:** `Metabolism` and `Cytokinesis`. Each branch had passed every check in its own worktree. When we merged all eleven serially and extracted `composite.topology['karr_allocation_step']` for `Cytokinesis`'s engine, Vivarium port validation blew up immediately. `Metabolism` had wired `substrates_allocated_compartments`, which [`karr_allocation_step.py`](../../opencell/vivarium/karr_allocation_step.py) only declared conditionally when `compartmented_consumer_wids` was non-empty. Two lines in [`d37154c`](https://github.com/srinivasdrona/opencell/commit/d37154c4d4021ac4af0ba7eed0cb6f11689694d9)—declaring the port unconditionally as `{}` when empty, alongside registering the six new protein-port classes in the no-dual-writer manifest—reconciled the combined tree before [`0edda225`](https://github.com/srinivasdrona/opencell/commit/0edda225c487360ab3fcbb0d5ef9ee0e3e9cf98b) was sealed.

**Tehol:** *Before* the gates ran. And because `d37154c` touched `karr_allocation_step.py` and runner helpers inside Cohort 1's hash closure—

**Bugg:** —yesterday's five Cohort 1 packets immediately went stale against `0edda225`, as designed. Rather than inventing an exemption, we reran all five Cohort 1 sweeps contemporaneously alongside the eleven newcomers. Sixteen gates, one frozen `HEAD`, forty-seven of forty-seven honesty, portability, and contract pytest assertions green with zero skips.

---

*Night on the terrace. Bugg lights the storm lantern; eight chairs at the far end of the table remain turned upside down.*

**Tehol:** Let's look at those eight chairs before anyone mistakes twenty-of-twenty-eight for a victory parade. Say clearly what we do *not* have tonight.

**Bugg:** We do **not** have `28/28`. We do **not** have an `L2.5` shared-pool composition `PASS`. And we do **not** have a finished whole-cell simulation. Eight processes remain explicitly `BLOCKED_LOWER_GATE`: `ChromosomeCondensation`, `DNASupercoiling`, `ProteinFolding`, `RNADecay`, `RibosomeAssembly`, `Transcription`, `TranscriptionalRegulation`, and `Translation`.

**Tehol:** Now tell the reader the part that actually hurt. We didn't ignore those eight today, did we?

**Bugg:** Quite the opposite, sir. Parallel Tranche 3 and Tranche 4 chains ran on isolated worktrees for several of them too. Separate test-author, doer, and independent-reviewer loops reached local code acceptance (`LOCAL_ACCEPT`) on isolated branches for `Transcription`, `Translation`—including the public normal-binding writer that `RNADecay`'s lifecycle had been waiting on—`ChromosomeCondensation`, and `TranscriptionalRegulation`, alongside bounded adapters and input guards for `ProteinFolding`, `RNADecay`, `RibosomeAssembly`, and `DNASupercoiling`.

**Tehol:** Pause right there. A product manager with a slide deck due Monday would ask: if independent reviewers accepted the code on local worktrees, why not merge them tonight and announce twenty-four—or at least claim "code complete, oracle pending"?

**Bugg:** Because on `main`, unit tests and code review are the ticket *to* the gate, not a substitute *for* the gate. Without a live MATLAB license (still halted at startup error `-10.2`), we cannot extract the missing `F`-traces or statistical ensembles those processes require: `DNASupercoiling`'s shared-stream provider still lacks an embedded RNG `Seed` across its 20,000 `State` frames; `ProteinFolding`'s `v2` trace corpus lacks prosthetic-group and complex-channel coverage; `RibosomeAssembly` still has zero of fifty genuine `M=200` event captures; `RNADecay` still lacks its full 1,041-RNA stock lifecycle and fresh oracle runs; and `Transcription`, `Translation`, `ChromosomeCondensation`, and `TranscriptionalRegulation` cannot execute honest current-source statistical or event gates locally without those missing providers.

**Tehol:** So those branches stay unmerged in their worktrees. Not hidden, not deleted—and not promoted.

**Bugg:** Not a line of their runtime code sits on `0edda225`. Merging un-gated rewrites onto `main` would replace source-bound proof with an IOU—the exact habit we spent Autumn curing.

**Tehol:** *[leans back and pulls his blanket over his shoulders]* On [Day 0](2026-04-21-a-hallucinating-agent-and-a-biology-noob.md), you made up a dollar estimate and I read most of a Wikipedia page. On [Day 1](2026-04-22-4500-lines-before-lunch.md), we cheered 4,500 lines before lunch with zero biology inside them. Today we left four locally reviewed rewrites sitting in the hallway because the oracle's landlord hasn't renewed the key—and we still put twenty processes through the front door on a single frozen commit.

**Bugg:** Twenty chairs honestly occupied, sir. Eight chairs honestly turned up until their real oracle traces arrive.

**Tehol:** Leave the lantern burning by the eight, Bugg. And tomorrow—do try not to lead with "frozen head" before the tea is poured.

**Bugg:** Noted, sir. Perhaps "immutable tree tip" pairs better with marmalade.

---

*Previous: [Days 185–190 — Nine Processes, One Honest Scale, and the Front Door](2026-11-27-nine-processes-earned-their-place.md). Frozen source: [`0edda225`](https://github.com/srinivasdrona/opencell/commit/0edda225c487360ab3fcbb0d5ef9ee0e3e9cf98b) (reconciled source [`d37154c`](https://github.com/srinivasdrona/opencell/commit/d37154c4d4021ac4af0ba7eed0cb6f11689694d9), `source_tree` SHA256 `6f99316ccc664a86c67bf3e6075d691f79499fdfea3199d18b9c2deed83e49af`). Evidence & honesty promotion: [`ad001293`](https://github.com/srinivasdrona/opencell/commit/ad0012932d350bbcbd75c59f3f9c8e8eef0658ba) / [`c0893502`](https://github.com/srinivasdrona/opencell/commit/c08935027dea181cc4395e841f2ed010a4635697), [`PRE_L25_HONESTY_BASELINE.yaml`](../phase_f/pre_l25/PRE_L25_HONESTY_BASELINE.yaml), and [`evidence_index.json`](../phase_f/l2_2_design_a/evidence_index.json). Baseline: **20/28 eligible for L2.5 entry (16/16 fresh common-HEAD gates + 4 retained L2.1 ports), 8 blocked**. Not 28/28, not L2.5 composition PASS, and not a finished whole-cell simulation.*
