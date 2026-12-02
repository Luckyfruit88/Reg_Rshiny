"""Component-level SpliSER workflow for a private Reg_Shiny data profile."""
import argparse
import contextlib
import csv
import fcntl
import gzip
import hashlib
import itertools
import json
import os
from datetime import datetime, timezone
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from importlib.metadata import version

PIN = "544320060416d0287bcd58b2215efe4342e39358"
# The upstream package metadata says 1.0.0 for multiple code versions.
SOURCE = {
    "Gene_Site_Iter_Graph_v1": "2c78293d8aca551ad836934a795088f5c503ae87edf634c9364fb2b43db30714",
    "bam_parser_v1": "6d7d492e24ebd13e68b83fd7ce0a6d187464d7ddc7f5ed2d0cfaee79955a6d7b",
    "binary_searches_v1": "eda59940fb691a10c093d117687575f37877b909adc5fe8cebc5bb788397911f",
    "combine_v1": "641c5af1a0337c58ea93032d602a1d048c84985873567a40c4531523f4d36235",
    "gene_creator_v1": "31a17ca102b7a9abc52f9eaa96dccbc5670911d9ea7d95c2e89d5253558bf723",
    "process_v1": "088d56138f6fd82707e2e7b7692a351f497187a25a73349ea5afc2c1975d2de2",
    "site_ops_v1": "4a13faffac1f66b97aaffc781d085a1b8153bbeb5e2f657692f02bf409c3a9d3",
}
SITE = ["Region", "Site", "Strand", "Gene"]
COUNTS = ["SSE", "alpha_count", "beta1_count", "beta2_count"]
NATIVE = SITE + COUNTS + ["MultiGeneFlag", "Others", "Partners", "Competitors"]


def sha(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def check_engine():
    try:
        import spliser
        import HTSeq
        import pysam
    except ImportError as exc:
        raise ValueError("SpliSER modules unavailable. Set REGSHINY_SPLISER_PYTHON as described in docs/SpliSER.md.") from exc
    pkg = Path(spliser.__file__).parent
    if any(sha(pkg / (name + ".py")) != wanted for name, wanted in SOURCE.items()):
        raise ValueError("SpliSER source differs from the supported v1.0.5 revision " + PIN)
    return {name: version(name) for name in ("pysam", "HTSeq", "numpy")}


def managed_file(path):
    if path.is_symlink() or path.parent.is_symlink() or not path.is_file():
        raise ValueError("Missing or linked saved artifact: " + path.name)
    return path


def read_json(path):
    return json.loads(managed_file(path).read_text())


def file_stat(path):
    info = Path(path).stat()
    return [info.st_size, info.st_mtime_ns, info.st_ino]


def evidence_state(bam):
    indexes = [Path(bam + suffix) for suffix in (".bai", ".csi")]
    indexes.extend(Path(bam).with_suffix(suffix) for suffix in (".bai", ".csi"))
    return {str(p): file_stat(p) for p in [Path(bam), *indexes] if p.is_file()}


def check_request(spec):
    chrom = spec["chromosome"]
    if spec["build"] != "GRCh38" or str(spec["release"]) not in ("48", "50"):
        raise ValueError("Choose a GRCh38 dataset and a supported GENCODE index.")
    if not chrom or not reference_scope(spec):
        raise ValueError("Select a chromosome or All using the active reference dictionary.")
    if spec["protocol"] not in ("unstranded", "fr", "rf"):
        raise ValueError("Select the RNA library strand protocol.")
    samples = spec["samples"]
    names = [s["sample"] for s in samples]
    paths = [str(Path(s["bam"]).resolve(strict=True)) for s in samples]
    if not names or len(set(names)) != len(names) or len(set(paths)) != len(paths):
        raise ValueError("Each sample name and original BAM must occur exactly once.")
    if any(not v.strip() or any(c in v for c in "\r\n\t") for v in names + paths) or any("," in p for p in paths):
        raise ValueError("Sample names and paths must fit TSV fields. BAM paths cannot contain commas.")


def reference_scope(spec):
    if spec["chromosome"] == "All":
        return {k: int(v) for k, v in spec["reference_lengths"].items() if int(v) > 0}
    return {spec["chromosome"]: int(spec["contig_length"])} if spec["contig_length"] > 0 else {}


def prepare(spec, dest):
    import pysam
    check_request(spec)
    chrom = spec["chromosome"]
    expected = reference_scope(spec)
    scope = None
    states = {}
    for sample in spec["samples"]:
        path = sample["bam"]
        original = evidence_state(path)
        with pysam.AlignmentFile(path, "rb", require_index=True) as bam:
            targets = set(bam.references) if chrom == "All" else {chrom}
            if (not bam.is_bam or not targets or (scope is not None and targets != scope) or
                    any(c not in bam.references or bam.get_reference_length(c) != expected.get(c) for c in targets)):
                raise ValueError("A BAM or its contig name/length disagrees with the active reference.")
            scope = targets
            header = bam.header.to_dict()
            if header.get("HD", {}).get("SO") not in ("coordinate", None):
                raise ValueError("SpliSER requires coordinate-sorted, indexed BAMs.")
            assemblies = {sq.get("AS", "").lower() for sq in header["SQ"] if sq["SN"] in targets}
            if any(a and a not in ("hg38", "b38") and not a.startswith("grch38") for a in assemblies):
                raise ValueError("A BAM @SQ assembly tag disagrees with the GRCh38 profile.")
            next(bam.fetch(next(iter(targets)), 0, 1), None)
        if original != evidence_state(path):
            raise ValueError("BAM or index changed during validation.")
        states.update(original)
    gtf = Path(spec["gtf"])
    before = file_stat(gtf)
    if sha(gtf) != spec["gtf_sha256"]:
        raise ValueError("GENCODE source checksum differs from the selected annotation index.")
    opener = gzip.open if gtf.suffix == ".gz" else open
    # HTSeq reads this chromosome repeatedly. Preserve all nine original GTF fields.
    features = set()
    with opener(gtf, "rt") as source, (dest / "annotation.gtf").open("w") as subset:
        for line in source:
            if line.startswith("#"):
                subset.write(line)
            elif line.partition("\t")[0] in scope:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 9 or int(fields[4]) > expected[fields[0]]:
                    raise ValueError("Malformed GTF feature or reference coordinate mismatch.")
                subset.write(line)
                features.add(fields[2])
    if not {"gene", "exon"}.issubset(features) or before != file_stat(gtf):
        raise ValueError("GENCODE source changed or lacks gene/exon features for this chromosome.")
    return {"bam_state": states, "validated_contigs": len(scope), "annotation_sha256": sha(dest / "annotation.gtf"),
            "coordinate_system": "interbase boundary, immediately following 1-based base Site"}


def verify_inputs(spec, run):
    saved = read_json(run / "prepare" / "receipt.json")
    states = {}
    for sample in spec["samples"]:
        states.update(evidence_state(sample["bam"]))
    if states != saved["bam_state"] or sha(managed_file(run / "prepare" / "annotation.gtf")) != saved["annotation_sha256"]:
        raise ValueError("A source BAM, index or prepared annotation changed. Create a new run.")


def quantify(stage, spec, run, dest, combine_mode):
    chrom = spec["chromosome"]
    protocol = spec["protocol"]
    stranded = protocol != "unstranded"
    gtf = str(run / "prepare" / "annotation.gtf")
    samples = spec["samples"]
    prefix = str(dest / "cohort")
    verify_inputs(spec, run)
    if stage == "introns":
        from spliser.bam_parser_v1 import preCombineIntrons
        preCombineIntrons(",".join(s["bam"] for s in samples), prefix, chrom, stranded, protocol, gtf)
    elif stage == "process":
        from spliser.process_v1 import process
        introns = run / "introns" / "cohort.introns.tsv"
        if introns.exists() and sha(managed_file(introns)) != read_json(run / "introns" / "receipt.json")["product_sha256"][introns.name]:
            raise ValueError("Shared introns changed after discovery.")
        for i, s in enumerate(samples):
            process(s["bam"], str(dest / str(i)), "All", chrom, 0, gtf, "gene", stranded, protocol,
                    str(introns) if introns.exists() else "")
        return {"used_shared_introns": introns.exists(), "sample_count": len(samples)}
    else:
        from spliser.combine_v1 import combine, combineShallow
        processed = read_json(run / "process" / "receipt.json")["product_sha256"]
        has_sites = False
        sample_file = dest / "samples.tsv"
        with sample_file.open("w") as output:
            for i, s in enumerate(samples):
                measured = run / "process" / (str(i) + ".SpliSER.tsv")
                if sha(managed_file(measured)) != processed[measured.name]:
                    raise ValueError("Per-sample counts changed after measurement. Start a new run.")
                with measured.open() as stream:
                    if stream.readline().rstrip().split("\t") != NATIVE:
                        raise ValueError("Process files must have the v1.0.5 column schema.")
                    has_sites = bool(stream.readline()) or has_sites
                output.write("\t".join([s["sample"], str(measured), s["bam"]]) + "\n")
        if not has_sites:
            (dest / "cohort.combined.tsv").write_text("\t".join(["Sample"] + NATIVE) + "\n")
        elif combine_mode == "shallow":
            # The file-handle workaround uses more RAM. Disable its optional discovery filters.
            combineShallow(str(sample_file), prefix, "All", stranded, 0, 0, 0.0, protocol)
        else:
            combine(str(sample_file), prefix, "All", stranded, protocol)
        # Verify full per-site sample membership before publishing.
        nsites = sum(1 for _ in site_blocks(dest / "cohort.combined.tsv", samples))
        return {"sites": nsites, "sample_count": len(samples), "combine_mode": combine_mode}
    return {}


def site_blocks(path, samples):
    names = [s["sample"] for s in samples]
    with path.open() as source:
        reader = csv.DictReader(source, delimiter="\t")
        if reader.fieldnames != ["Sample"] + NATIVE:
            raise ValueError("Combined evidence must have the SpliSER v1.0.5 schema.")
        for site, group in itertools.groupby(reader, lambda r: tuple(r[k] for k in SITE[:3])):
            rows = list(group)
            if [r["Sample"] for r in rows] != names or len({r["Gene"] for r in rows}) != 1:
                raise ValueError("Sample order, membership or gene labels differ within a combined site.")
            for row in rows:
                alpha, beta1, beta2 = [int(row[k]) for k in COUNTS[1:]]
                total = alpha + beta1 + beta2
                sse = float(row["SSE"])
                if min(alpha, beta1, beta2) < 0 or not 0 <= sse <= 1 or abs(sse - (alpha / total if total else 0)) > 0.000501:
                    raise ValueError("SSE disagrees with native alpha/beta counts.")
            yield list(site) + [rows[0]["Gene"]], rows


def export_counts(spec, run, dest, min_reads, min_samples):
    samples = spec["samples"]
    if not (1 <= min_samples <= len(samples) and min_reads >= 1):
        raise ValueError("Minimum reads must be positive and minimum samples must fit the cohort.")
    nsites = retained = 0
    with (dest / "phenotypes.tsv").open("w") as long, (dest / "diff_counts.tsv").open("w") as wide:
        phen = csv.writer(long, delimiter="\t", lineterminator="\n")
        diff = csv.writer(wide, delimiter="\t", lineterminator="\n")
        phen.writerow(SITE + ["Sample", "SSE", "evidence_reads", "coverage_status"])
        diff.writerow(SITE + [s["sample"] + "_" + k for s in samples for k in ("alpha", "beta", "SSE")])
        for key, rows in site_blocks(run / "combine" / "cohort.combined.tsv", samples):
            nsites += 1
            fields = []
            values = []
            for row in rows:
                alpha = int(row["alpha_count"])
                beta = int(row["beta1_count"]) + int(row["beta2_count"])
                depth = alpha + beta
                passed = depth >= min_reads
                fields.extend([alpha, beta, row["SSE"]] if passed else ["NA"] * 3)
                values.append((row["Sample"], row["SSE"] if passed else "NA", depth, "pass" if passed else "low_reads"))
            diff.writerow(key + fields)
            if sum(v[-1] == "pass" for v in values) >= min_samples:
                retained += 1
                phen.writerows(key + list(v) for v in values)
    return {"sites": nsites, "phenotype_sites": retained, "min_reads": min_reads, "min_samples": min_samples}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("prepare", "introns", "process", "combine", "export", "diff"))
    parser.add_argument("run", type=Path)
    parser.add_argument("--combine-mode", choices=("stream", "shallow"), default="stream")
    parser.add_argument("--min-reads", type=int, default=10)
    parser.add_argument("--min-samples", type=int, default=1)
    parser.add_argument("--targets", type=Path)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    os.umask(0o077)
    if args.run.is_symlink() or args.run.parent.is_symlink():
        raise ValueError("Saved run directories cannot be symbolic links.")
    run = args.run.resolve(strict=True)
    # Pinned upstream reads argv[1] to distinguish process/combine in its BAM parser.
    stage = args.stage
    lock_fd = os.open(run / ".stage.lock", os.O_RDWR | os.O_CREAT | os.O_NOFOLLOW, 0o600)
    with os.fdopen(lock_fd, "r+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("Another stage is running in this run directory.") from None
        request_bytes = managed_file(run / "request.json").read_bytes()
        spec_hash = hashlib.sha256(request_bytes).hexdigest()
        spec = json.loads(request_bytes)
        suffix = f"-r{args.min_reads}-n{args.min_samples}"
        key = stage
        if stage in ("export", "diff"):
            key += suffix
        if stage == "diff":
            if not args.targets:
                raise ValueError("Provide a targets TSV with Sample, Group and Library_size columns.")
            target_hash = sha(args.targets)
            key += "-" + target_hash[:16]
        if os.path.lexists(run / key):
            raise ValueError("This stage already finished. Its tables are available in " + key)
        dep = {"introns": "prepare", "process": "prepare", "combine": "process", "export": "combine", "diff": "export" + suffix}
        if stage in dep and not (run / dep[stage] / "receipt.json").is_file():
            raise ValueError("Complete the " + dep[stage] + " stage first.")
        if stage == "introns" and (run / "process").exists():
            raise ValueError("Counts already exist. Start a new run to use shared introns.")
        if stage != "prepare" and spec_hash != read_json(run / "prepare" / "receipt.json")["request_sha256"]:
            raise ValueError("Run specification changed. Create a new run with the desired settings.")
        dest = Path(tempfile.mkdtemp(dir=run, prefix=".attempt-" + key + "-"))
        if stage in ("prepare", "introns", "process", "combine"):
            versions = check_engine()
        else:
            versions = read_json(run / "prepare" / "receipt.json")["dependencies"]
        if stage == "prepare":
            info = prepare(spec, dest)
        elif stage in ("introns", "process", "combine"):
            with (dest / "native.log").open("w") as log, contextlib.redirect_stdout(log):
                info = quantify(stage, spec, run, dest, args.combine_mode)
            verify_inputs(spec, run)
        elif stage == "export":
            if sha(managed_file(run / "combine" / "cohort.combined.tsv")) != read_json(run / "combine" / "receipt.json")["product_sha256"]["cohort.combined.tsv"]:
                raise ValueError("Combined evidence changed after completion.")
            info = export_counts(spec, run, dest, args.min_reads, args.min_samples)
        else:
            if sha(managed_file(run / dep[stage] / "diff_counts.tsv")) != read_json(run / dep[stage] / "receipt.json")["product_sha256"]["diff_counts.tsv"]:
                raise ValueError("Exported counts changed after completion.")
            shutil.copyfile(args.targets, dest / "targets.tsv")
            if sha(dest / "targets.tsv") != target_hash:
                raise ValueError("Targets file changed while being read.")
            subprocess.run([args.rscript, str(Path(__file__).with_name("spliser_diff.R")),
                            str(run / dep[stage] / "diff_counts.tsv"), str(dest / "targets.tsv"),
                            str(dest / "differential.tsv")], check=True)
            info = {"targets_sha256": target_hash}
        if sha(managed_file(run / "request.json")) != spec_hash:
            raise ValueError("Run specification changed during execution. Outputs were not published.")
        products = {p.name: sha(p) for p in dest.glob("*.tsv")}
        receipt = dict(info, product_sha256=products, stage=stage, upstream=PIN, dependencies=versions,
                       completed_utc=datetime.now(timezone.utc).isoformat(), worker_sha256=sha(__file__), build=spec["build"],
                       release=spec["release"], chromosome=spec["chromosome"], strand=spec["protocol"],
                       source_gtf_sha256=spec["gtf_sha256"], request_sha256=spec_hash)
        (dest / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        dest.rename(run / key)
        print("Saved", key, flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("SpliSER stage failed:", exc, file=sys.stderr)
        sys.exit(1)
