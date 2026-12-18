# Project OsHV-PPI — Execution Plan

Structural interaction discovery between **Ostreid herpesvirus 1** (OsHV-1 RefSeq `NC_005881.2` and OsHV-1 µVar variant A `KY242785.1`) and the **Pacific oyster** (*Crassostrea gigas* / *Magallana gigas*, RefSeq `GCF_963853765.1`, assembly `xbMagGiga1.1`) on **UW Hyak Tillicum** NVIDIA H200 GPUs, adapting the calibrated Boltz-2 co-folding framework from [`101-caligus-ppi-v2`](https://sr320.github.io/tumbling-oysters/posts/101-caligus-ppi-v2/).

---

## 1. Goal & Biological Rationale

Pacific Oyster Mortality Syndrome (POMS), driven by OsHV-1 and virulent µVar lineages, causes acute juvenile seed mortality in hatcheries and grow-out beds. *Crassostrea gigas* lacks vertebrate adaptive immunity, yet exhibits durable **within-generation innate immune priming** (lasting up to 4 months after poly(I:C) or inactivated virion exposure) and **trans-generational immune priming (TGIP)** when broodstock are conditioned prior to spawning, transmitting elevated antiviral readiness (`IRF2`, `Viperin`, `ADAR`, `MyD88`, `STING`, JAK-STAT, and apoptosis/autophagy regulators) to D-veliger larvae.

Current priming approaches face an operational trade-off:
- **Inactivated whole virions** carry biosecurity and batch-standardization risks in commercial hatcheries.
- **Generic dsRNA mimics (`poly(I:C)`)** trigger broad interferon-like alertness without targeting the specific viral entry, immune-evasion, or apoptosis-hijacking interfaces that govern OsHV-1 µVar pathogenesis.

This project applies **fold-level host–pathogen protein–protein interaction (PPI) screening** with Boltz-2 (`2.2.1`) to identify structurally stable, seed-reproducible viral–oyster binding pairs that point to:
1. **Seed bath-immersion priming targets:** Soluble viral envelope/class I membrane ectodomains and secreted proteins (`Arm A1`, `Arm A2`) that engage host hemocyte/gill pattern recognition receptors (TLRs, C1qDC, lectins, integrins, scavenger receptors) to elicit targeted antiviral priming without infectious virus.
2. **Broodstock TGIP & pathway-modulating targets:** Viral secreted immunomodulators, BIR/IAP apoptosis inhibitors, RING-finger E3 ubiquitin ligases, and µVar-divergent ORFs (`Arm A2`, `Arm A3`, `Arm A4`) that directly target host `MyD88`/`TLR`/`RIG-I`/`STING`/`IRF2`, caspase, or ubiquitin pathways—identifying exact host checkpoints to prime or mimic in broodstock conditioning.

---

## 2. Methodological Rules Carried Forward from `101-caligus-ppi-v2`

Round 1 of the *Caligus rogercresseyi* × *Salmo salar* screen showed that folding an uncalibrated sequence-filtered shortlist without a measured background yields uninterpretable enrichment (`1.58%` vs `1.25%` random, Fisher *p* = `0.65`). Round 2 (`101-caligus-ppi-v2`, 12,451 seed-1 runs + 856 seed-replication runs) established five load-bearing design rules that govern this campaign:

1. **Fold exhaustively where the biological prior is high, never on an uncalibrated shortlist.** Rather than sampling all ~3 million `118 × 26,073` combinations, enumerate four mechanistically matched host–pathogen axes (`A1`–`A4`) cleanly separated by subcellular compartment and molecular mechanism.
2. **Measure the background properly on a low-MSA grid (`R1`).** Draw `R1` as a `48 × 40` grid (`1,920` pairs) rather than independent random pairs. Because MSAs are computed per chain, a grid cuts host MSA generation to 40 non-immune chains while giving a direct empirical base rate. Estimate all arm 95% confidence intervals by **clustered block bootstrap over viral chains** (not over pairs).
3. **Control the MSA-depth confound explicitly.** In `caligus-ppi-v2`, annotated biological arms had median min-of-pair MSA depth >8,100 whereas random secretome pairs had median depth 1,813. This confound is **more acute for OsHV-1**, because Malacoherpesviridae are taxonomically isolated from vertebrate herpesviruses and many viral ORFs have shallow public MSAs. Every chain's MSA depth will be logged (`results/phase2_msas/msa_depth.tsv`), viral chains will be augmented with a custom Malacoherpesviridae / multi-isolate OsHV-1 alignment (`NC_005881.2`, `KY242785.1`, `MG561751.2`, `OM811578.1`, AbHV), and calibration thresholds will be reported across depth-stratified null subsets (`<50`, `50–500`, `≥500`) alongside `R2` (depth- and length-matched random pairs).
4. **Dual-metric structural calling; never threshold on BSA.** Confirm at calibration time using ~35 PDB positive complexes (`P`) against depth-matched nulls (`R1`/`R2`):
   - **Initial prior call rule:** `ipSAE >= 0.7007 AND interface pLDDT >= 78.39` (one PAE-family metric + one local-confidence metric), re-checked at 5% and 1% FPR on the OsHV-1/oyster null.
   - **Buried surface area (`bsa_a2`) is strictly excluded from thresholding** (anti-predictive in `caligus-ppi-v2`, AUROC `0.351`).
   - **`pDockQ` is descriptive only** (saturates early).
   - **Shuffled controls (`C`) are secondary only**, because scrambling a sequence destroys evolutionary MSA signal alongside physical complementarity.
5. **Construct hygiene before folding, and seed replication after:**
   - **Terminal-repeat deduplication:** Collapse identical OsHV-1 inverted-repeat CDS copies (`NC_005881.2`: 127 CDS → 116 unique; `KY242785.1`: 129 CDS → 118 unique) before pairing.
   - **Compartment & topology trimming:** Predict signal peptides and transmembrane helices (SignalP 6 / DeepTMHMM). Trim signal peptides and transmembrane anchors so `A1` pairs **soluble viral ectodomains × host extracellular receptor domains**, while `A2`/`A3` pair **mature/cytosolic viral ORFs × host intracellular signaling domains**.
   - **Host redundancy collapse:** Map `GCF_963853765.1` (`xbMagGiga1.1`, 26,073 protein-coding genes) to canonical representative proteins per gene and cluster at 90% sequence identity (CD-HIT) so expanded oyster gene families (e.g., C1qDC, TLRs) do not artificially inflate hit counts.
   - **Complex length cap (`<= 1,500 aa`):** Split multi-domain giant proteins (>1,000 aa) into annotated Pfam/InterPro domains prior to pairing so every complex fits comfortably in H200 141 GB HBM3 without OOM or truncation.
   - **Seed replication (`seeds 2 & 3`):** Run two additional diffusion seeds on 100% of seed-1 passing hits plus an arm-matched sample of non-hits (`Crog2_017961` in `caligus-ppi-v2` had tier-A secretion and 775 TPM yet 0/3 seed stability). Primary pass rates use seed 1 only; `3/3` seed survival acts as the downstream triage gate.

---

## 3. Campaign Arm Architecture & Sizing

| Arm | Category | Axis & Pairing Definition | Viral Chains | Host Chains | Planned Pairs | New MSAs | Est. H200-h | Priming / Calibration Role |
|---|---|---|---|---:|---:|---:|---:|---|
| **A1** | Biological | Surface & Entry: OsHV-1 membrane/envelope ectodomains × *C. gigas* extracellular PRRs, TLRs, C1qDC, lectins, integrins | 20 | 160 | 3,200 | 180 | 26.7 | Seed bath-immersion subunit priming antigens |
| **A2** | Biological | Secreted & Early Immunomodulators: OsHV-1 secreted + early µVar-divergent ORFs × *C. gigas* IFN-like, MyD88, RIG-I, STING, IRF2, JAK-STAT, RNAi, autophagy | 24 | 130 | 3,120 | 145 | 26.0 | Broodstock TGIP & antiviral checkpoint targets |
| **A3** | Biological | Apoptosis & Ubiquitin Hijacking: OsHV-1 BIR/IAP (`ORF42/87/99/106`) + RING-finger E3s × *C. gigas* caspases, Bcl-2, FADD, E2-ubiquitin, adaptors | 15 | 110 | 1,650 | 115 | 13.8 | Internal biochemical specificity check + anti-apoptosis priming |
| **A4** | Biological | µVar Virulence Divergence: µVar-divergent ORFs + capsid/protease × *C. gigas* poly(I:C)/TGIP priming-responsive effectors | 15 | 80 | 1,200 | 60 | 10.0 | Tests whether µVar polymorphisms alter host effector binding |
| **R1** | Control | Random Background Grid: representative OsHV-1 ORFs × random non-immune *C. gigas* proteins | 48 | 40 | 1,920 | 40 | 16.0 | Empirical base rate + viral-chain-clustered bootstrap CI |
| **R2** | Control | Depth/Length-Matched Random: stratified sample of non-pathway pairs matched to A1–A4 MSA depth & length | — | — | 600 | 250 | 5.0 | Controls for annotation/MSA-depth bias |
| **C** | Control | Sequence-Shuffled Controls: viral chain residue-shuffled from A1–A3 pairs | 100 | — | 300 | 100 | 2.5 | Secondary sanity check on PAE vs pLDDT separation |
| **P** | Benchmark | Positive Structural Benchmarks: PDB viral–host, BIR–caspase, RING–E2, PRR–ligand complexes | 35 | 35 | 35 | 70 | 0.3 | Empirical sensitivity & AUROC calibration |
| **Total (Seed 1)** | — | **All 8 arms** | — | — | **12,025** | **~960** | **~100.3** | **Primary discovery + calibration screen** |
| **Replication** | Post-screen | Seeds 2 & 3 on all Seed-1 hits (~250–450 est.) + equal arm-matched non-hits (~650 pairs × 2 seeds) | — | — | **~1,300 runs** | **0** | **~10.8** | Eliminates single-seed interface artifacts |

*Note on `A1`–`A4` viral chain selection:* Phase 0 (`scripts/00_fetch_and_triage.py`) establishes the exact non-redundant OsHV-1 µVarA (`KY242785.1`) inventory (`118` unique CDS from `129` total CDS, cross-mapped to `NC_005881.2`'s `116` unique CDS from `127` total CDS). Transmembrane and signal-peptide trimming during Phase 1 construct design will finalize exact ectodomain vs cytosolic chain boundaries.

---

## 4. Tillicum H200 Execution Architecture, Budget & Storage

### Compute Basis & Calibration Benchmark
- **Anchor benchmark (`101-caligus-ppi-v2`):** 12,451 Boltz-2 `2.2.1` runs consumed 256 NVIDIA A40-hours (`~48.6 pairs / A40-h`).
- **Tillicum hardware:** 24 Dell XE9680 nodes, each with 8× **NVIDIA H200 SXM (141 GB HBM3)**, 64 Intel Emerald Rapids CPUs, 2 TB RAM (`8 CPUs` and `~200 GB` max per requested GPU).
- **Expected H200 throughput:** Conservative `~2.5×` A40 speed (`~120 pairs / H200-h`), verified directly in Phase 3 (`slurm/03_benchmark_and_calibration.sbatch` under `--qos=debug` or short `normal`) before launching the full array.
- **GPU-hour budget & cost:**
  - Seed-1 screen (`12,025` pairs) + Seed 2–3 replication (`~1,300` runs) + monomer folding/sanity checks: **~113 H200-h** at `120 pairs/h` (or **~155 H200-h** if empirical throughput is `~85 pairs/h`).
  - `srlab` includes **100 free GPU-hours** (`$0.90 / GPU-h` thereafter), putting total out-of-pocket compute at **~$12–$50**. Monitor via `hyakusage`.

### Storage & Data Lifecycle
| Tier | Path | Quota / Retention | What Lives Here |
|---|---|---|---|
| **Lab project space** | `/gpfs/projects/srlab/project-oshv-ppi` | 100 GB shared across lab | Repository code, pair manifests, lightweight TSV summaries |
| **Scrubbed scratch** | `/gpfs/scrubbed/$USER/project-oshv-ppi` | 60-day purge | Boltz-2 Apptainer `.sif`, weights/CCD cache, `.a3m` MSAs, `.cif`/PAE arrays |
| **Gannet archive** | `gannet.fish.washington.edu:/volume1/v1_web/project-oshv-ppi` | Persistent lab archive | Finished TSVs, curated top-hit CIFs, dashboard mirror |
| **GitHub repo** | `sr320/project-oshv-ppi` | Tracked in git | `PLAN.md`, scripts, `slurm/`, `metadata/phase0_snapshot.json`, `metadata/results_snapshot/`, `site/` |

### Pipeline Phases (`0`–`6`)
- **Phase 0 (`scripts/00_fetch_and_triage.py`):** Fetch `NC_005881.2`, `KY242785.1`, and `GCF_963853765.1` metadata; deduplicate OsHV-1 terminal repeats; map µVarA divergence vs RefSeq; classify ORFs and write `metadata/phase0_snapshot.json`.
- **Phase 1 (`slurm/01_stage_boltz_and_dbs.sbatch`):** Build Boltz-2 `2.2.1` Apptainer container (in node-local `/tmp`), stage model weights/CCD on `/gpfs/scrubbed`, download *C. gigas* RefSeq proteome & GFF3, and generate trimmed construct manifests (`A1`–`A4`, `R1`, `R2`, `C`, `P`).
- **Phase 2 (`slurm/02_generate_msas.sbatch`):** Generate per-chain MSAs (~960 new chains), augment viral MSAs with Malacoherpesviridae sequences, and record `results/phase2_msas/msa_depth.tsv`.
- **Phase 3 (`slurm/03_benchmark_and_calibration.sbatch`):** Fold Positive benchmarks (`P`), shuffled controls (`C`), and an `R1` timing slice on 1× H200 to measure empirical throughput and verify zero `sasa_failed` / `pae_shape_mismatch` errors.
- **Phase 4 (`slurm/04_boltz2_screen_array.sbatch`):** Sharded Slurm array (`--array=0-15`, 1× H200, 8 CPUs, `190G` RAM, 8 h walltime) running seed-1 co-folding across all 12,025 pairs and extracting PAE/pLDDT metrics (`ipSAE`, `pDockQ2`, `if_pLDDT`, `cross_iptm`, `pDockQ`, `bsa_a2`).
- **Phase 5 (`slurm/05_seed_replication.sbatch`):** Replicate seeds 2 and 3 on all passing hits + arm-matched non-hits; run depth-stratified calibration (`structural_calibration.tsv`) and clustered bootstrap enrichment (`arm_rates.tsv`).
- **Phase 6 (Four-axis Priming Triage & Dashboard Sync):** Band surviving hits across structure/seed stability, OsHV-1 early kinetics & µVar conservation, *C. gigas* tissue/priming expression (`poly(I:C)` / TGIP public RNA-seq), and recombinant expressibility; sync snapshots to `gannet` and `metadata/results_snapshot/`.

---

## 5. Four-Axis Priming Triage & Wet-Lab Validation Roadmap

Following `101-caligus-ppi-v2`—where structural score, seed stability, and transcript abundance were nearly orthogonal—passing pairs will be triaged sequentially across four independent axes:

1. **Axis 1 — Structure & Seed Stability:** Passes calibrated dual-metric gate (`ipSAE >= 0.7007 AND if_pLDDT >= 78.39` or updated 5%/1% FPR cutoffs) and survives **3/3 seeds** without single-chain promiscuity.
2. **Axis 2 — Viral Expression & µVar Conservation:** Expressed early during OsHV-1 infection (0–12 hpi) or present in virion envelope/tegument; evaluated for µVar (`KY242785.1`) vs reference (`NC_005881.2`) sequence conservation or interface-altering polymorphism.
3. **Axis 3 — Host Priming & Tissue Specificity:** Host partner expressed in **hemocytes/gill/mantle/spat** (for seed bath priming) or **gonad/oocytes/D-veliger larvae** (for broodstock TGIP), and differentially responsive in published `poly(I:C)` or OsHV-1 survival-selection RNA-seq datasets.
4. **Axis 4 — Construct Expressibility & Delivery Fit:** Soluble ectodomain or compact domain (<400 aa, low disorder, few unpaired cysteines) amenable to *E. coli* / cell-free / baculovirus expression or peptide synthesis.

### Decisive Wet-Lab Next Steps
1. **Cell-free / *E. coli* expression + pull-down / BLI/SPR assay** on top 3–5 seed-stable pairs (e.g., viral ectodomain–oyster PRR or BIR–caspase) to confirm physical binding (*K*d).
2. **Hatchery seed bath-immersion trial:** Expose *C. gigas* spat to purified soluble viral ectodomain peptides/proteins (with and without mild carrier) prior to OsHV-1 challenge; track survival and antiviral qPCR markers (`IRF2`, `Viperin`, `ADAR`, `MyD88`).
3. **Broodstock TGIP conditioning screen:** Test top intracellular/secreted immunomodulator leads or pathway agonists in adult broodstock prior to spawning; quantify maternal mRNA provisioning and D-veliger larval survival under challenge.

---

## 6. What This Does and Does Not Establish

- **Established by the screen:** Whether specific host–pathogen structural families (e.g., viral envelope ectodomains × oyster C1qDC/TLRs, or viral BIR × oyster caspases) show statistically enriched, seed-reproducible co-folding above a depth-matched genomic background, and which exact residue interfaces mediate those predicted contacts.
- **Not established without wet-lab validation:**
  - *In vivo* complex formation or physiological affinity (*K*d).
  - Glycosylation-dependent receptor binding (Boltz-2 protein-only co-folding does not model N-/O-linked viral envelope glycans unless explicitly specified).
  - Obligate homomeric/trimeric viral glycoprotein complexes (heterodimer 1:1 co-folding misses multi-subunit quaternary epitopes).
  - Large conformational-change mechanisms (analogous to serpins in `caligus-ppi-v2`).
