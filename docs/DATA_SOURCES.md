# Data sources

All paths refer to files on the host running Reg_Shiny (SCC for the documented workflow). Selecting a path does not upload, copy, modify or index the original BAM/VCF. Use the same assembly and literal chromosome names across the inputs; there is no automatic liftover or chromosome-prefix conversion.

## Default FHS connection

The FHS preset uses the original RNA-ID / BAM-location CSVs under the project's shared FHS RNA-seq `IDs` directory and the sequencing project's `freeze_10a/passgt.minDP10.fhsids` chromosome VCFs. It reconstructs each member's manifests from those original sources. The exact default paths are centralized in `default_fhs_spec()` in `src/data_sources.R`.

The preset includes chr1–22 and chrX and all unique DNA/RNA matches with a readable BAM and existing index. It does not use the old 8,973-pair candidate list or filter to a covariate-selected research cohort. Preparation records exclusions and actual counts privately. Every member still requires the source owners' existing SCC data permissions.

GENCODE v48 is indexed once in this account's private resources and reused across compatible profiles. GENCODE v50 is indexed beside it the first time a profile with a GENCODE annotation is prepared (about 5 minutes, once per account); its GTF defaults to `Reg_Shiny_output/resources/gencode_v50/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz` (downloaded from the GENCODE release 50 FTP and checked against its MD5SUMS) and can be changed with `REGSHINY_GENCODE_V50_GTF` (empty disables v50). v50 is not part of the profile spec, so profile ids and saved jobs are unchanged. Connecting a saved profile without preparing it reports v50 as unavailable until it is built. No index or sample manifest in another user's Reg_Shiny deployment is required. Reference/annotation availability is reported independently of RNA-count availability.

## Custom WGS + RNA inputs

Choose one DNA input in **Data sources → Custom SCC files**:

- An indexed `.vcf.gz`, `.vcf.bgz` or `.bcf` containing one or more chromosomes. Automatic configuration uses contigs with records reported by the existing index, so unused header declarations do not block a normal chromosome file.
- A tab-separated registry with columns `chrom`, `vcf`, `build`, with one row per unique literal chromosome. One multichromosome VCF may appear in several rows. VCF paths must be absolute. A readable `.tbi` or `.csi` must already exist beside each DNA file. See [vcf_registry.example.tsv](../examples/vcf_registry.example.tsv).

Choose one matching rule:

1. **Explicit mapping TSV** (recommended): `vcf_sample` is an exact VCF sample-column name; `bam` is an absolute BAM path. Optional `build` must agree with the selected assembly. See [sample_mapping.example.tsv](../examples/sample_mapping.example.tsv). Participant/RNA library IDs that differ require this explicit mapping.
2. **Exact read-group SM matching**: specify a BAM file or directory. Each BAM must have one unambiguous read-group sample identity matching the VCF sample name exactly. The importer does not infer identity from a filename, prefix or numeric conversion.

Every mapped DNA sample and BAM must be unique. Duplicate physical BAMs, multiple BAMs for one DNA ID, ambiguous read-group identities and incompatible headers require correction. The app never resolves these cases by selecting an arbitrary row. Reads from technical replicates must be resolved by an explicit upstream data decision.

BAM directory discovery examines direct `.bam` children; it is not a recursive filesystem scan. BAM indexes may use `.bam.bai`, `.bai`, `.bam.csi` or `.csi`. Other sample rows in a VCF can remain unmatched, and the interface reports the resulting unmatched-DNA counts. Missing/partial DNA GT stays missing and does not join a reference-homozygous group.

## BAM-only and optional references

For Single BAM exploration, omit both DNA fields and the sample mapping, and specify one BAM or a directory. A synthetic `chrDemo` remains available independently of source preparation.

An optional FASTA needs an existing `.fai`. An optional GENCODE input is either a complete v48 GTF/GTF.gz to index or a compatible SQLite index produced by `scripts/build_annotation.py`. GENCODE v48 and the current splice-sequence overlay require GRCh38; other explicitly declared assemblies retain compatible DNA/RNA count views and do not receive a false GRCh38 annotation.

## Reference sources for Variant interpretation

The Variant interpretation tab reads shared reference files on SCC (CADD, the Ensembl VEP cache, TOPMed, FHS and GTEx QTL summary statistics, cis-pQTL summary statistics, the GWAS Catalog, ClinVar, Reactome and MSigDB gene sets, SpliceAI). They are not part of a dataset profile: defaults point at the lab's copies and each can be redirected with a `REGSHINY_*` variable in `config/runtime.Renviron`. A source that is not readable is skipped and listed as unavailable. See [Variant interpretation](INTERPRETATION.md#local-sources).

## Reuse and switch

**Prepare and connect** publishes validated manifests atomically. A failed attempt leaves the current connected dataset unchanged. A successful switch uses a fresh viewer, and results from the prior source are not reused under new labels. Each profile's saved jobs retain their own data identity.

### Output workspace and recovery

1. In **Data sources → Output workspace**, enter an absolute folder on the host running R. **Open or create workspace** accepts an existing directory or creates it. An ordinary folder gets a dedicated `regshiny-data` child. An existing Reg Shiny state directory, including a previous checkout’s `.reg_shiny`, opens directly.
2. **Prepare and connect** writes the source manifests and private GENCODE indexes there. Profiles, full-cohort jobs and interactive Single BAM / WGS preview snapshots are private to the current Unix account. Reopen a saved interactive analysis under **Export and audit** (Single BAM) or **Export and provenance** (WGS). The synthetic demo without a connected profile uses session storage.
3. Future launches read the last chosen path from the account’s R configuration directory, including when the code is replaced. With no remembered choice, the app checks `REGSHINY_OUTPUT_ROOT`, then an existing private workspace in the checkout, then a sibling `Reg_Shiny_output/regshiny-data`. A new unconfigured installation waits for the first **Prepare and connect** before building indexes. Reopening validates source identity and manifest checksums.

To retain old results before replacing a checkout, open an external destination and expand **Recover results from an earlier version**. Enter the previous state directory, usually `/previous/checkout/.reg_shiny`, and choose **Copy legacy jobs and previews**. The copy includes the account’s published profiles, private GENCODE indexes, saved Single BAM / WGS interactive analyses, and full jobs with a verified result and successful scheduler accounting. Allow space for their data. Whole job snapshots publish after checksum verification, and a retry reuses completed copies. Queued, running and unfinished jobs stay in the original directory. To continue those jobs, open the original workspace in place. Select the imported dataset under **Your prepared datasets** to reconnect. Recovery requires readable original files. Reopen the existing external workspace to use saved batch comparisons and SpliSER outputs.

An SCC-hosted R process can write only to folders mounted on SCC. For a local copy of an authorized export, choose **Download destination on this computer** and use the result’s **Download** button. An embedded or unsupported browser uses its usual download controls. Running R locally uses that machine’s filesystem and still requires access to the configured input files.

To choose a custom initial profile in the R Console, copy [profile.example.json](../config/profile.example.json) to a private location, edit its server paths, and run:

```r
Sys.setenv(REGSHINY_PROFILE_CONFIG = "/absolute/path/to/my-profile.json")
source("run_app.R")
run_reg_shiny()
```

No personal manifest or reference index should be committed to Git. Only explicitly synthetic templates are tracked in `examples/`.
