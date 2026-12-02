"""Regression test for the Python bindings.

Usage: python tests/test_python.py DATABASE

Scans tests/test.faa with the parameters used by InterProScan and checks that
the hits are those of tests/expected.out.
"""

import re
import sys
import threading
from dataclasses import asdict, replace
from pathlib import Path

import fingerprintscan
from fingerprintscan import Hit, MotifMatch


TESTS = Path(__file__).resolve().parent
PARAMS = {
    "evalue": 1e-4,
    "distance": 10,
    "num_sequences": 257043,
    "num_residues": 84355444,
}

# Columns are separated by spaces: only the description (table 1) contains spaces
TABLE1_ROW = re.compile(r"1TBH (\S+) +\S+ +(.*?) +(\S+) *$")


def parse(path):
    """Parse the output of the CLI into ``(header, hits)`` pairs.

    The CLI prints the first ten hits of each sequence (tables 2 and 3), with
    values rounded, and the accession and description of significant hits only
    (table 1). ``truncated`` is not printed.
    """
    results = []
    for block in re.split(r"^Sn; ", path.read_text(), flags=re.M)[1:]:
        header, *lines = block.splitlines()
        table1, table2, motifs = {}, [], {}
        for line in lines:
            match line.split():
                case ["1TBH", *_]:
                    name, description, accession = TABLE1_ROW.match(line).groups()
                    table1[name] = {"description": description, "accession": accession}
                case [
                    ("2TBH" | "2TBN") as tag,
                    name,
                    matched,
                    "of",
                    num,
                    sum_id,
                    avg_id,
                    score,
                    pvalue,
                    evalue,
                    graphscan,
                ]:
                    table2.append(
                        {
                            "name": name,
                            "num_motifs": int(num),
                            "matched_motifs": int(matched),
                            "sum_id": float(sum_id),
                            "avg_id": float(avg_id),
                            "profile_score": int(score),
                            "pvalue": float(pvalue),
                            "evalue": float(evalue),
                            "significant": tag == "2TBH",
                            "graphscan": graphscan,
                        }
                    )
                case [
                    "3TBH" | "3TBN",
                    name,
                    number,
                    "of",
                    _,
                    id_score,
                    score,
                    pvalue,
                    sequence,
                    length,
                    low,
                    pos,
                    high,
                ]:
                    motifs.setdefault(name, []).append(
                        MotifMatch(
                            number=int(number),
                            id_score=float(id_score),
                            profile_score=int(score),
                            pvalue=float(pvalue),
                            sequence=sequence,
                            length=int(length),
                            position=int(pos),
                            low=int(low),
                            high=int(high),
                        )
                    )
                case ["2TBH" | "2TBN" | "3TBH" | "3TBN", *_]:
                    raise ValueError(f"cannot parse {line!r}")
        # Every significant hit (table 1) is also among the first ten (table 2)
        assert table1.keys() == {h["name"] for h in table2 if h["significant"]}, header
        hits = [
            Hit(
                **h,
                **table1.get(h["name"], {"description": "", "accession": ""}),
                truncated=False,
                motifs=tuple(motifs[h["name"]]),
            )
            for h in table2
        ]
        results.append((header, hits))
    return results


def rounded(value, spec):
    return float(format(value, spec))


def as_printed(hit):
    """``hit`` as the CLI prints it (see ``parse``)."""
    return replace(
        hit,
        accession=hit.accession if hit.significant else "",
        description=hit.description if hit.significant else "",
        sum_id=rounded(hit.sum_id, ".2f"),
        avg_id=rounded(hit.avg_id, ".2f"),
        pvalue=rounded(hit.pvalue, ".3g"),
        evalue=rounded(hit.evalue, ".2g"),
        truncated=False,
        motifs=tuple(
            replace(
                m, id_score=rounded(m.id_score, ".2f"), pvalue=rounded(m.pvalue, ".2e")
            )
            for m in hit.motifs
        ),
    )


def main():
    database = sys.argv[1]
    db = fingerprintscan.Database(database)
    results = db.scan_fasta(TESTS / "test.faa", **PARAMS)

    # 1. The hits are those printed by the CLI, in the same order: the first
    #    ten hits, plus any further significant hits
    expected = parse(TESTS / "expected.out")
    for (header, hits), (expected_header, expected_hits) in zip(
        results, expected, strict=True
    ):
        assert header == expected_header, (header, expected_header)
        observed = [
            as_printed(h) for i, h in enumerate(hits) if i < 10 or h.significant
        ]
        if observed == expected_hits:
            continue
        if [h.name for h in observed] != [h.name for h in expected_hits]:
            sys.exit(
                f"{header}: hits differ\n"
                f"expected: {[h.name for h in expected_hits]}\n"
                f"observed: {[h.name for h in observed]}"
            )
        for e, o in zip(expected_hits, observed):
            if e != o:
                e, o = asdict(e), asdict(o)
                diff = {k: (e[k], o[k]) for k in e if e[k] != o[k]}
                sys.exit(f"{header}: {e['name']} differs (expected, observed): {diff}")

    # 2. Truncated path searches are those reported on stderr by the CLI
    reported = {
        line.split()[1]
        for line in (TESTS / "expected.err").read_text().splitlines()
        if line.startswith("Fingerprint ")
    }
    truncated = {h.name for _, hits in results for h in hits if h.truncated}
    assert truncated and truncated <= reported, (truncated, reported)

    # 3. Scanning sequences one by one gives the same hits, and repeated scans
    #    are identical (no state carried over between scans)
    records = [
        r.split("\n", 1) for r in (TESTS / "test.faa").read_text().split(">")[1:]
    ]
    for (header, sequence), (name, hits) in zip(records, results, strict=True):
        assert header == name
        assert db.scan(sequence, **PARAMS) == hits, name
    assert db.scan_fasta(TESTS / "test.faa", **PARAMS) == results

    # 4. Concurrent scans from several threads are serialised correctly
    sequences = [s for _, s in records[:8]]
    expected_hits = [hits for _, hits in results[:8]]
    observed_hits = [None] * len(sequences)

    def worker(i):
        observed_hits[i] = db.scan(sequences[i], **PARAMS)

    threads = [
        threading.Thread(target=worker, args=(i,)) for i in range(len(sequences))
    ]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert observed_hits == expected_hits

    # 5. Error handling
    for call, exception in [
        (lambda: fingerprintscan.Database(TESTS / "missing.pval"), FileNotFoundError),
        (lambda: fingerprintscan.Database(TESTS / "test.faa"), ValueError),
        (lambda: db.scan_fasta(TESTS / "missing.faa"), FileNotFoundError),
        (lambda: db.scan("ACDEF", distance=101), ValueError),
        (lambda: db.scan("ACDEF", evalue=0), ValueError),
    ]:
        try:
            call()
        except exception:
            pass
        else:
            raise AssertionError(f"{exception.__name__} not raised")

    print("OK")


if __name__ == "__main__":
    main()
