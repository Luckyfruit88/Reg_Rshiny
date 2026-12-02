"""Read splice boundaries for a batch from the active Reg_Shiny GENCODE index."""
import argparse
import csv
from bisect import bisect_left, bisect_right
from collections import defaultdict

from build_annotation import open_readonly, source_state


def run(db, build, release, queries, output, window):
    before = source_state(db)
    connection, metadata = open_readonly(db)
    columns = ["chrom", "pos1", "gene_id", "gene_name", "transcript_id", "strand",
               "intron_number", "intron_start1", "intron_end1", "site_type",
               "site_pos1", "distance_bp"]
    try:
        if (metadata["build"], metadata["release"]) != (build, release):
            raise ValueError("Source assembly or GENCODE release changed")
        positions = defaultdict(set)
        with open(queries, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                positions[row["chrom"]].add(int(row["pos1"]))
        with open(output, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            for chrom, requested in sorted(positions.items()):
                ordered = sorted(requested)
                # A long intron can have one boundary in either window. A single
                # bounded chromosome scan avoids launching one process per SNP.
                rows = connection.execute("""
                    SELECT i.gene_id, g.gene_name, i.transcript_id, i.strand,
                           i.intron_number, i.start1, i.end1
                    FROM introns i JOIN genes g ON g.gene_id=i.gene_id
                    WHERE i.chrom=? AND i.start1<=? AND i.end1>=?
                    ORDER BY i.start1,i.end1,i.transcript_id
                """, (chrom, ordered[-1] + window, ordered[0] - window))
                for gene, name, tx, strand, number, start, end in rows:
                    if strand not in ("+", "-"):
                        continue
                    endpoints = ((start, "donor"), (end, "acceptor")) if strand == "+" else (
                        (start, "acceptor"), (end, "donor"))
                    for site, kind in endpoints:
                        left = bisect_left(ordered, site - window)
                        right = bisect_right(ordered, site + window)
                        for pos in ordered[left:right]:
                            writer.writerow((chrom, pos, gene, name, tx, strand, number, start, end,
                                             kind, site, abs(pos - site)))
    finally:
        connection.close()
    if before != source_state(db):
        raise ValueError("GENCODE index changed during the batch query")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("db", "build", "release", "queries", "output"):
        parser.add_argument("--" + key, required=True)
    parser.add_argument("--window", required=True, type=int)
    args = parser.parse_args()
    if not 0 <= args.window <= 125000:
        parser.error("window must be between 0 and 125000 bp")
    run(**vars(args))
