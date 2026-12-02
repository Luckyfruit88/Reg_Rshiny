# Reg_Shiny

Reg_Shiny compares RNA-seq splice evidence by DNA genotype at a selected WGS variant. Run your own clone inside **SCC Interactive RStudio Server**. Its default dataset preset is FHS WGS/RNA, and the **Data sources** tab lets you select other indexed VCF/BCF and BAM files already on SCC.

[中文使用说明](README_zh.md) · [Data-source formats](docs/DATA_SOURCES.md) · [Metric definitions](docs/METRICS.md) · [Variant interpretation](docs/INTERPRETATION.md)

## Start in SCC RStudio

1. Start an SCC OnDemand **RStudio Server** session with **R 4.5.2**, **3 cores**, no GPU and your authorized project. Set Extra qsub options to `-l mem_per_core=4G`. Choose your own writable, persistent SCC project directory; allow about 3 GB for the v48 and v50 indexes together, plus result storage. Do not use another member's clone or a node's temporary directory for persistent results.
2. In the RStudio **Terminal**, clone the repository using your existing GitHub access:

   ```bash
   git clone https://github.com/Luckyfruit88/Reg_Rshiny.git
   ```

   If GitHub requests authentication, use your existing authorized account. Repository access and SCC data-group permissions are separate.
3. In RStudio, use **File → Open Project** to open the cloned `Reg_R-shiny.Rproj`. This sets the R Console's working directory correctly; a Terminal `cd` alone does not change it.
4. In the R Console, run:

   ```r
   source("run_app.R")
   run_reg_shiny()
   ```

   Opening `app.R` and using **Run App** uses the same initialization. The launcher loads missing SCC native-tool paths into the R session. Supported modules are `samtools/1.23 regtools/1.0.0 bcftools/1.23`; SCC R 4.5.2 already supplies the R packages. If R dependencies are missing in another environment, `source("scripts/install_dependencies.R")` installs only missing packages into your personal library.

On first launch, open **Data sources → Output workspace**, choose a persistent directory, then select **Prepare and connect**. The FHS connection builds account-private manifests and GENCODE v48/v50 indexes. Reopening a workspace exposes its saved profiles and results. Explicitly configured datasets may prepare at startup.

Default FHS access requires existing **mtdna-alcohol** and **sequencing** authorization. Cloning code does not grant data access. The application does not change source-file permissions, rewrite BAM/VCF files or create their indexes.

## Choose data and inspect a variant

- Keep **FHS on SCC (default)**, or select **Custom SCC files** in **Data sources**. Enter a single indexed VCF/BCF or a chromosome-to-VCF registry, then a BAM directory/file or an explicit DNA-to-RNA mapping TSV. For genotype comparison, use an explicit mapping or verified exact BAM read-group `SM` / VCF sample-name matches. Filenames are never guessed as participant IDs. See the [format examples](docs/DATA_SOURCES.md).
- Click **Prepare and connect**. Validation succeeds before the active dataset changes. A failed preparation preserves the current connection; a successful switch clears the previous viewer and keeps persistent jobs under their original dataset.
- Search `CHROM:POS` or `CHROM:POS:REF:ALT`, select the exact VCF record and compare genotypes. **All matched BAMs** is the default. Optional preview is labelled and limited only when explicitly selected. A missing genotype is not invented or treated as reference homozygous.
- Inspect depth, exact junction support, GENCODE transcript/exon/CDS/UTR models and the base-resolution **RNA allele evidence** view. The latter keeps the RNA base table and aligns genotype mean coverage with reference sequence and GT/AG changes. Raw counts and genotype differences are descriptive evidence, not formal PSI or causal inference.
- The **Genotype association** tab also runs Model 1 on the **splice-site bin ratio**, `1 − intron reads / exon reads`, at every GENCODE donor/acceptor (the release selected in the top bar, v48 by default or v50) within 50 bp of the variant (one row per site; BH across sites, separate from the junction rows). Bin reads are the retained reads used for depth, junctions and the denominator; RF/FR count only reads on the site strand, XS counts all strands. Intron/exon bin widths (default 25 bp) and the minimum exon-bin reads per sample (default 10) are set in step 2 and frozen with the job; bins must lie inside the analysis interval. In batch input, end a line with `site=none` to skip the ratio. See [Metric definitions](docs/METRICS.md#splice-site-bin-ratio).
- The **Genotype association** tab runs Model 1 for each observed intron boundary pair: OLS of `100 × exact junction reads / denominator reads` on additive ALT dosage (biallelic diploid calls only), unadjusted for covariates or relatedness. Samples need ≥ 20 denominator reads. A pair is fitted only if `mac` ≥ 5 with at least 2 dosage groups of ≥ 5 samples (otherwise `LOW_MAC`) and at least 10 samples with exact reads and ≥ 20 exact reads in total (otherwise `LOW_SUPPORT`); other statuses are `TOO_FEW_SAMPLES`, `SINGLE_DOSAGE`, `CONSTANT_OUTCOME` and `PERFECT_FIT`. Only `OK` rows get p-values, and BH q-values are computed over the `OK` rows of one result. p-values below 1e-300 are shown as `< 1e-300` with `log10_p_value` alongside. Each fitted row also has a 95% confidence interval, a permutation p-value (`p_permutation`, which stays valid with few carriers or a junction seen in few samples, where the t test is far too optimistic) and a `caution` flag for those cases; `usage_start_*`/`usage_end_*` give the pair's share among observed pairs with the same boundary. Per-sample junction and bin counts can be exported for a model with covariates or kinship. Junctions are kept when the exonic base next to at least one boundary is inside the analysis interval. See [Metric definitions](docs/METRICS.md#genotype-association-model-1).

- The **Variant interpretation** tab says what the variant does and what is known about it: consequences on every GENCODE transcript and protein (computed in the app), the predicted protein consequence of the splice change it is tied to (frame, premature stop, nonsense-mediated decay), CADD, local TOPMed cis-eQTL/sQTL in six tissues and cell types with a shared-or-specific comparison and a cross-context model trained on those data, FHS whole-blood QTL, GTEx cis-eQTL in 50 tissues, cis-pQTL scans of plasma proteins (UKB-PPP and FHS) with single-signal fine-mapping, colocalisation of the splicing, expression and protein signals at the variant, GWAS Catalog associations and the ClinVar record of the allele, pathways of the genes it overlaps or is a QTL for (all read from local copies on SCC), and on request SpliceAI, linkage disequilibrium with nearby GWAS Catalog variants from the dataset's own genotypes, and public databases (Open Targets, GTEx, MyVariant.info) for GWAS fine-mapping, pQTL and tissue expression. An evidence summary grades seven questions with fixed rules; `scripts/interpret_variants.R` writes the same local reading for a list of variants. It works as soon as a record is selected, before any RNA comparison; a public query sends only the variant and gene IDs. See [Variant interpretation](docs/INTERPRETATION.md).

To run several variants, open the **Jobs** tab (or click **Batch submissions and saved jobs** in the sidebar), enter one `CHROM:POS` or exact `CHROM:POS:REF:ALT` per line under **Batch variants**, then click **Review batch and resources**. The review dialog shows the upper bound of the resource request (16 cores per unique query line); no job is submitted until you click **Confirm and submit full jobs**. Batch jobs always use all matched BAMs, and the current interval/filter settings are frozen separately around each variant. Lookup and submission run in the background; submitted jobs can overlap while later lines are prepared. Every resolved variant is submitted at once, but only **Variants running at the same time** of them (default 8, 1–16) run together: each batch job takes the next lane and the scheduler starts it when the earlier job in that lane ends, whether that job succeeded or not and whether or not the app is open. Lanes are shared by all your batches. **Batch progress** counts finished, running, waiting and failed jobs per batch, and **Resume all failed batch jobs** sends every failed or interrupted batch job back to its lane. The outcome table reports each accepted job or lookup/preparation failure. An ambiguous position requires an exact REF/ALT query; it is never silently assigned an allele. Open an individual job to inspect its own result and logs.

VCF may be left blank for **Single BAM / demo** use. Optional FASTA/GENCODE inputs are configurable. GENCODE v48 and the current splice-motif reference overlay require compatible GRCh38 inputs; other declared assemblies can still use their compatible BAM/VCF counting views without a false GRCh38 overlay.

## Compare a variant set

1. In **Variant sets**, paste 1-based variant keys, upload a TSV/CSV list or enter its SCC path. Select the input assembly, GENCODE release and splice-boundary window. The GLGC adapter accepts the native `chrom_hg38`, `pos_b38`, `ea` and `nea` columns. For a historical subset, use its original rows or original filters.
2. Select **Compare variants**. Keep duplicate trait/credible-set rows and review exact VCF matches, unmatched alleles and transcript-level boundaries. The RNA tables show verified saved runs. You can open a selected variant in **Variant details** or send missing records to **Jobs** for resource review.
3. Use **Variant summary TSV** or **All comparison tables (.zip)**. The TSV contains all summary rows. The ZIP includes all nine tables and provenance. After RNA jobs finish, reopen the snapshot and use **Refresh evidence** to create a new comparison from the saved inputs, release and window. To pick a directory on the browser computer, use **Data sources → Download destination on this computer**. Browsers without directory-picker support use their ordinary download settings.

**Splice-site usage** provides separate stages to validate BAM and annotation inputs, count site usage, combine samples, export SSE and test a two-group contrast. [SpliSER inputs and worked checks](docs/SpliSER.md)

## Private state and full-cohort jobs

The selected workspace stores private profiles, manifests, indexes and results under `uid-<uid>/`. A new checkout can open the same workspace. To read an older installation, select its original `.reg_shiny` directory. **Recover results from an earlier version** can copy verified completed jobs to an external workspace. Keep the original available for jobs still running. Original BAM/VCF files stay in place.

Each new full comparison submits its own SCC job with **16 cores** (15 RNA workers plus a coordinator), 4 GB/core and a 12-hour walltime. Multiple variants can run concurrently in the same dataset. Three running variants therefore reserve **48 cores**, not a shared 16-core pool; a batch reserves at most lanes × 16 cores at a time (128 with the default 8 lanes), and a single submission is not held in a lane. SCC may queue jobs until resources are available; doubling the allocation does not guarantee twice the speed.

Each variant independently freezes its exact VCF record, genotype/BAM matches, analysis settings and source snapshot, and owns its checkpoints, progress, logs and result. A failed variant does not stop the other jobs. Closing the browser does not cancel submitted jobs. Reopen or resume an individual job from the same prepared dataset's saved-job list. Historical jobs retain their frozen resources when resumed.

Before starting the app, you may set `REGSHINY_SGE_PROJECT` and `REGSHINY_FULL_WALLTIME` for your authorized allocation, and `REGSHINY_BATCH_LANES` (1–16) for the default number of batch variants that run at the same time. New full jobs always request 16 cores; the legacy `REGSHINY_FULL_CORES` setting no longer controls their allocation.

The interactive session uses two background workers when `NSLOTS >= 3`, otherwise one, while the main process handles the UI. `REGSHINY_UI_WORKERS` may reduce this within the detected budget. Thread limits set after RStudio has started cannot retroactively reconfigure already initialized numeric libraries.

To update, stop the app, run `git pull --ff-only` in the repository's Terminal, then restart. Do not commit `.reg_shiny`, participant tables, sequencing files or analysis outputs. Existing private data and job directories are not deleted by an update; frozen-source checks determine whether a profile/result can be reused.

## Validation and scope

The repository includes synthetic native-tool, backend, source-import, asynchronous UI and saved-job tests. [Validation instructions](docs/VALIDATION.md) distinguish those checks from real SCC acceptance. No controlled dataset or individual-level output is distributed with the code. An owner-account run and permission inspection do not substitute for a member's own GitHub/SCC login.

BAM counts use retained primary alignment records (paired ends separately), with explicit index, coordinate and reference checks. NA and measured zero remain different. RNA base observations do not replace DNA genotype calls; inferred GT/AG changes apply only to the selected SNV and do not reconstruct an allele-phased RNA haplotype. See [METRICS.md](docs/METRICS.md) for complete definitions.

GENCODE sources: [human release 48](https://www.gencodegenes.org/human/release_48.html) and [release 50](https://www.gencodegenes.org/human/release_50.html); choose the release with the GENCODE selector in the top bar (annotation views and new comparisons only). Native tools: [RegTools](https://github.com/griffithlab/regtools), [samtools](https://www.htslib.org/), [bcftools](https://samtools.github.io/bcftools/).

## Repository layout

`app.R` composes the application and `run_app.R` launches it. Application code is in `src/` (`*_backend.R` computation, `*_module.R` Shiny modules, including `interpretation_*.R` for the Variant interpretation tab, plus `data_sources.R`, `variant_jobs.R` and `runtime_setup.R`); helper programs are in `scripts/`, tests in `tests/`, configuration templates in `config/` and `examples/`, and the stylesheet in `www/`. Run `Rscript tests/run_tests.R` from the repository root; see [Validation instructions](docs/VALIDATION.md).

## License

Reg_Shiny source code and documentation are licensed under the [MIT License](LICENSE). Upstream attribution is recorded in [third-party notices](THIRD_PARTY_NOTICES.txt).

This software license does not grant access to or rights to redistribute FHS or other controlled datasets, BAM/VCF files, or external reference resources. Their own access and reuse terms apply. Third-party software dependencies retain their respective licenses.
