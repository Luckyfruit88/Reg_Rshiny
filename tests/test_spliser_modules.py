"""Run with the pinned SpliSER interpreter; uses only generated BAMs."""
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import pysam

APP = Path(__file__).resolve().parents[1]
WORKER = APP / "scripts" / "spliser_stages.py"


def sample_bam(path, junctions):
    with pysam.AlignmentFile(str(path), "wb", header={
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chrT", "LN": 3000, "AS": "GRCh38"}]}) as bam:
        for i, cigar in enumerate(junctions):
            r = pysam.AlignedSegment(bam.header)
            r.query_name = "read" + str(i)
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 100
            r.mapping_quality = 60
            r.cigarstring = cigar
            r.query_sequence = "A" * r.infer_query_length()
            bam.write(r)
    pysam.index(str(path))


def command(stage, run, *args, success=True):
    p = subprocess.run([sys.executable, str(WORKER), stage, str(run), *args], text=True, capture_output=True)
    if (p.returncode == 0) != success:
        raise AssertionError((p.stdout, p.stderr))
    return p


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp)
        gtf = run / "test.gtf"
        gtf.write_text('chrT\ttest\tgene\t1\t1200\t.\t+\t.\tgene_id "G";\n'
                       'chrT\ttest\texon\t1\t120\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
                       'chrT\ttest\texon\t221\t1200\t.\t+\t.\tgene_id "G"; transcript_id "T";\n')
        samples = [{"sample": name, "bam": str(run / (name + ".bam"))} for name in ("A", "B")]
        sample_bam(run / "A.bam", ["20M100N30M"] * 3 + ["150M"] * 2 + ["10M110N30M"])
        sample_bam(run / "B.bam", ["10M110N30M"] * 2 + ["150M"])
        spec = dict(build="GRCh38", release="50", chromosome="chrT", contig_length=3000, protocol="fr",
                    samples=samples, gtf=str(gtf), gtf_sha256=hashlib.sha256(gtf.read_bytes()).hexdigest())
        request = run / "request.json"
        request.write_text(json.dumps(dict(spec, contig_length=2999)))
        assert "contig" in command("prepare", run, success=False).stderr
        assert not (run / "prepare").exists()
        request.write_text(json.dumps(dict(spec, gtf_sha256="stale")))
        assert "checksum" in command("prepare", run, success=False).stderr
        request.write_text(json.dumps(spec))
        with (run / ".stage.lock").open("a+") as held:
            fcntl.flock(held, fcntl.LOCK_EX | fcntl.LOCK_NB)
            assert "Another stage" in command("prepare", run, success=False).stderr
        assert not (run / "prepare").exists()
        for stage in ("prepare", "introns", "process", "combine"):
            command(stage, run)
        assert "already finished" in command("combine", run, success=False).stderr
        assert (run / "introns/cohort.introns.tsv").read_text().splitlines() == ["chrT\t110\t220\t+", "chrT\t120\t220\t+"]
        evidence = {(r["Sample"], r["Site"]): r for r in rows(run / "combine/cohort.combined.tsv")}
        assert len(evidence) == 6
        a = evidence["A", "120"]
        assert [a[k] for k in ("alpha_count", "beta1_count", "beta2_count", "SSE")] == ["3", "2", "1", "0.500"], a
        b = evidence["B", "120"]
        assert [b[k] for k in ("alpha_count", "beta1_count", "beta2_count")] == ["0", "1", "2"], b
        command("export", run, "--min-reads", "4")
        phen = rows(run / "export-r4-n1/phenotypes.tsv")
        assert any(r["Sample"] == "B" and r["Site"] == "120" and r["SSE"] == "NA" for r in phen)
        wide = rows(run / "export-r4-n1/diff_counts.tsv")
        assert next(r for r in wide if r["Site"] == "120")["A_SSE"] == "0.500"
        # Exercise the optional no-precombine path, which must regenerate missing-sample evidence.
        other = run / "without-precombine"
        other.mkdir()
        (other / "request.json").write_text(json.dumps(spec))
        for stage in ("prepare", "process", "combine"):
            command(stage, other)
        shallow = run / "shallow"
        shallow.mkdir()
        (shallow / "request.json").write_text(json.dumps(spec))
        for stage in ("prepare", "process"):
            command(stage, shallow)
        command("combine", shallow, "--combine-mode", "shallow")
        def measurements(table):
            return sorted(tuple(r[k] for k in ("Sample", "Site", "Strand", "alpha_count", "beta1_count", "beta2_count", "SSE")) for r in table)
        assert measurements(rows(shallow / "combine/cohort.combined.tsv")) == measurements(evidence.values())
        again = rows(other / "combine/cohort.combined.tsv")
        assert sorted((r["Sample"], r["Site"], r["SSE"]) for r in again) == sorted(
            (r["Sample"], r["Site"], r["SSE"]) for r in evidence.values())
        whole = run / "all-contigs"
        whole.mkdir()
        (whole / "request.json").write_text(json.dumps(dict(spec, chromosome="All", reference_lengths={"chrT": 3000})))
        for stage in ("prepare", "introns", "process", "combine"):
            command(stage, whole)
        assert measurements(rows(whole / "combine/cohort.combined.tsv")) == measurements(evidence.values())
        if "--shiny" in sys.argv:
            subprocess.run(["Rscript", str(APP / "tests" / "test_spliser_ui.R"), str(request), sys.executable], check=True, cwd=APP)
        print("SpliSER native stages passed: synthetic indexed BAMs, held-out junction recovery, SSE, missingness and version guards.")


if __name__ == "__main__":
    main()
