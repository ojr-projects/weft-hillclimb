# SHA256-Locked Split Protocol (`SPLIT_PROTOCOL.md`) — Track 01 (`01_weft_skeleton`)

> **Locked:** 2026-12-04 (BEFORE measuring any real biological signal in `v0.3`)
> **Governance:** Two-Speed `SANDBOX` (`DEV` only) $\to$ Builder-Submitted `CONFIRMATORY` (`AUDIT 1` on `DEV` $\to$ `AUDIT 2` on `VAL_DEV` $\to$ `AUDIT 3` single-shot unseal of `VAULT_FINAL`).
> **Hard Vault Rule (`AGENTS.md` §2.6):** During `SANDBOX`, **ONLY `DEV`** may be parsed or measured. Every parser script MUST place the `DEV`-only exclusion guard as its **very first filter statement** inside the read loop and MUST NEVER open `VAL_DEV` or `VAULT_FINAL` files.

---

## 1. Per-Target Disjoint Split Definitions

| Target | Dataset | `DEV` (`SANDBOX` Allowed) | `VAL_DEV` (**SEALED**) | `VAULT_FINAL` (**SEALED**) | First-Line Parser Guard |
|---|---|---|---|---|---|
| **1. HARPE DPR** | Randomized `+17..+35` synthetic promoters (`GSM4144994` / `GSM4144995`) | Exact upstream `weft-audit` manifest `harpe_dpr_cell_dev.tsv` (`N = 121,930` seqs) | `harpe_dpr_cell_val_dev.tsv` (`N = 60,664`) — **NEVER OPENED** | `harpe_dpr_cell_vault_final.tsv` (`N = 90,676`) — **NEVER OPENED** | `if seq not in dev_seq_set: continue` |
| **2A. Human 5'SS** | `GENCODE v46` canonical `hg38` protein-coding introns (`[-3..+6]` + flanks) | Odd autosomes: `chr1,3,5,7,9,11,13,15,17,19,21` (~50%) | Even autosomes A: `chr2,4,6,8,10,12` (~25%) | Even autosomes B + sex: `chr14,16,18,20,22,chrX,chrY` (~25%) | `if chrom not in DEV_CHROMS: continue` |
| **2B. `Wong 2018` MPSA** | `psi_9nt.txt` (`32,768` 9-nt 5'SS variants in `BRCA2`, `IKBKAP`, `SMN1`) | `sha256("weft_skeleton_wong2018_v1:" + ss_dna)[:8] % 100 < 50` (normalized `U->T`, ~50%, `16,209` finite) | Bucket `50..74` (25%) | Bucket `75..99` (25%) | `if bucket >= 50: continue` |
| **3. APOBEC3A Hairpins** | `PCAWG` `SBS2.tsv.gz` & `SBS13.tsv.gz` (`30`-nt anchored windows, `y in {0,1}`) | `discovery/` odd autosomes (`chr1,3,5,7,9,11,13,15,17,19,21`, ~50% of `discovery/`) | `discovery/` even autosomes + `chrX` | `~/data/weft_shared/pcawg/cohorts/validation/` — **NEVER OPENED** | `if chrom not in DEV_CHROMS: continue` |
| **4. Stretch: Rfam Base Triples** | `RF00005` (tRNA, `954` seqs) & `RF00162` (SAM-I riboswitch, `457` unique seqs interleaved across 914 lines) | `sha256("weft_skeleton_rfam_v1:" + seq_id)[:8] % 100 < 60` (60%: `600` tRNA, `267` SAM-I) | Bucket `60..79` (20%) | Bucket `80..99` (20%) | `if bucket >= 60: continue` |

---

## 2. Locked Input & Manifest SHA256 Checksums

| File Path | Role | SHA256 |
|---|---|---|
| `/home/oliver/code/weft-audit/splits/manifests/habitat3_harpe/harpe_dpr_cell_dev.tsv` | Target 1 `DEV` manifest | `d7e72bdd0606377440a222b6ff34937ae47fe00786da1cab37a42cb9816ded33` |
| `/home/oliver/code/weft-audit/splits/manifests/habitat3_harpe/harpe_dpr_cell_val_dev.tsv` | Target 1 `VAL_DEV` (**SEALED**) | `6f820cd5e06d8f956559afd87ec9ced68a20e76b2e9ca064f90caaa8e176d9d6` |
| `/home/oliver/code/weft-audit/splits/manifests/habitat3_harpe/harpe_dpr_cell_vault_final.tsv` | Target 1 `VAULT_FINAL` (**SEALED**) | `bae8c23c3631e6fd8b354e1b235bea1ed5d433df860b7cd580de7d999219962e` |
| `/home/oliver/code/weft-audit/data/raw/harpe/GSM4144994_DPR_cell_rep1.txt.gz` | Target 1 raw rep1 | `6e6c1cd8656f51d49c4cb26c379e09c0398472bb6f9379efd69ab60ca93bc02d` |
| `/home/oliver/code/weft-audit/data/raw/harpe/GSM4144995_DPR_cell_rep2.txt.gz` | Target 1 raw rep2 | `5ec2c9358e31ff668cd04a6c53b829e0ee92eb601ff004bfd1811d977ec02964` |
| `/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz` | Target 2A GTF | `d620d548ad23dad6c2d67486b7679d12f00f02f66dd5787183d8e6678dceb9b4` |
| `/home/oliver/data/weft_shared/wong2018_loci/psi_9nt.txt` | Target 2B `Wong 2018` MPSA | `c86059ef2d89179f04a604b5a730751c3f55fbb7e918c33593427245350f3984` |
| `/home/oliver/data/weft_shared/pcawg/cohorts/discovery/SBS2.tsv.gz` | Target 3 `SBS2` (`DEV`+`VAL_DEV` split by chrom) | `765ba9ed3151288ed8a6777ef07b274f5802553e0650970dc7d39be431439975` |
| `/home/oliver/data/weft_shared/pcawg/cohorts/discovery/SBS13.tsv.gz` | Target 3 `SBS13` (`DEV`+`VAL_DEV` split by chrom) | `cd05cd39e86c89f587c33a61ddb7ecaae7e59c4e1422265dff61d3a74c8f267e` |
| `/home/oliver/data/weft_shared/pcawg/cohorts/validation/SBS2.tsv.gz` | Target 3 `VAULT_FINAL` (**SEALED**) | `8183cf369e930446888436d56c0e827522ae30e85f54f01dba5693a0bf97e06c` |
| `/home/oliver/data/weft_shared/pcawg/cohorts/validation/SBS13.tsv.gz` | Target 3 `VAULT_FINAL` (**SEALED**) | `5249b64bf191dd986a681198adcd6591db32c924066ec816505e5b010a444fe64` |
| `scratch/01_weft_skeleton/rfam/RF00005.sto` | Target 4 Rfam tRNA seed (`954` seqs) | `d1a66517066e6d4fbad3bd382934406df3018ff9bdaf72f22732f4c9740c9505` |
| `scratch/01_weft_skeleton/rfam/RF00162.sto` | Target 4 Rfam SAM-I seed (`914` seqs) | `5e11139e9d0befb1b4529a9d113fc9fedff8fc85eb93145c5059c73799f21535` |

---

## 3. Verification Checksum of This Protocol
- Sealed splits (`VAL_DEV` and `VAULT_FINAL`) remain untouched until `AUDIT 1` and `AUDIT 2` clear respectively.
- Any modification to split definitions requires explicit documentation and resets confirmatory eligibility.
