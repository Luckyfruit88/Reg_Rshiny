# Splice-site usage with SpliSER

Open **Splice-site usage** after connecting a GRCh38 dataset in **Data sources**. Select RNA samples, a reference chromosome and the library protocol. Enter `All` for a whole-reference run. That mode checks every BAM contig against the reference and requires a shared set of contigs across the selected BAMs. The saved run records sample names, original BAM paths, annotation release, source checksum, chromosome and strand protocol. Its private directory is in the selected output workspace under the active profile’s `spliser/` directory. Reopen the same workspace and dataset to find a saved run after an update.

## Runtime

Reg_Shiny imports individual Python functions from the authors’ v1.0.5 speedups revision. The original study and older v0.1.8 scripts use a different input and output contract. Version 1 reads aligned RNA BAMs directly. It requires a coordinate index and measures primary mapped alignments. Version 0.1.8 BED12 and processed TSV files cannot be substituted into the v1 workflow. Reg_Shiny validates the actual installed component files because the upstream package metadata reports 1.0.0. [Study](https://doi.org/10.1093/nargab/lqab041) · [Pinned upstream source](https://github.com/CraigIDent/SpliSER/tree/544320060416d0287bcd58b2215efe4342e39358)

Install once into an account-owned environment accessible to the Shiny compute node, using a Python installation with venv and pip. Retain this environment separately from the Git checkout.

```sh
python3 -m venv ~/regshiny-spliser-venv
~/regshiny-spliser-venv/bin/python -m pip install 'git+https://github.com/CraigIDent/SpliSER.git@544320060416d0287bcd58b2215efe4342e39358'
```

Set `REGSHINY_SPLISER_PYTHON` to the **absolute path** of this environment’s `bin/python` in the app’s runtime configuration, then start a new Shiny session. The other workspaces run independently of this optional Python environment. The two-group differential test also requires Bioconductor **edgeR** in the R library used by the app.

## Inputs and stages

1. **Prepare.** The app matches the BAM chromosome name and length to the active reference. It checks the BAM assembly tag when present and verifies the GTF against the SHA-256 stored by the selected GENCODE v48 or v50 index. With no assembly tag, the declared profile assembly and length comparison are the available evidence. The worker extracts unaltered GTF rows for the selected region. If you choose a different release or library protocol, create a new run.
2. **Discover shared introns** (optional). Scan the selected samples and save the observed introns with their two interbase boundaries and strand. Run this before per-sample counting when you want all samples evaluated against that intron set.
3. **Count, then combine.** Each BAM produces a native per-sample TSV. Combining reconciles the site set and queries the original BAMs for missing observations. The default streams the per-sample files. Choose **Fewer open files** when the sample count would exceed the host’s file descriptor limit and sufficient RAM is available. It invokes upstream `combineShallow` with its optional prefilters disabled. Both methods preserve the native counts, partners and competitors.
4. **Export.** `phenotypes.tsv` holds a row for each sample at each retained site, keyed by region, boundary and strand. It includes coverage and a low-read status. `diff_counts.tsv` holds the site-level alpha, beta and SSE columns for each sample. The minimum-samples filter applies to phenotype sites. Sample/site values below the minimum-read threshold remain missing. The result preview shows up to 10 rows and 10 columns. Downloading the selected table returns the complete TSV.
5. **Differential usage** (optional). Supply a tab-separated file with header `Sample`, `Group`, `Library_size`. Use the exact sample names shown in the saved evidence, two independent groups, at least two biological samples per group and mapped library sizes from the original BAMs. The worker joins targets by sample name. It fits the authors’ unadjusted edgeR read-type by group likelihood-ratio model across sites with complete coverage and mean SSE between 0.05 and 0.95. Positive logFC and delta SSE indicate greater relative usage in group 2. The results report both group labels, raw P values and Benjamini–Hochberg FDR. Related individuals, paired samples and covariate-adjusted designs require a separate model using the exported counts.

SSE is alpha divided by the sum of alpha, beta1 and beta2. `Site` is the interbase boundary immediately after the indicated 1-based base. For an intron spanning bases 121–220 inclusive on the reference, the two SpliSER boundaries are 120 and 220. The SSE quantifies use of that splice site in the RNA sample. Genotype association requires its own analysis.

Each stage publishes only its completed output directory. Retrying a failed stage creates a new attempt. Successful results are immutable within the app. Select the original run to resume after a session restart. The native logs remain on the analysis host. Choose thresholds again to generate another export from the same combined evidence.

## Reproduce the engineering checks

From the repository root, with the component interpreter configured, run:

```sh
"$REGSHINY_SPLISER_PYTHON" tests/test_spliser_modules.py --shiny
Rscript tests/test_spliser_diff.R
```

The generated BAM fixture checks strand and boundary positions, alpha/beta decomposition, recovery at an absent junction, both combine modes, low coverage, stale annotation rejection and the Shiny workflow. The differential fixture checks a known contrast direction and shuffled target rows. These checks use synthetic inputs.
