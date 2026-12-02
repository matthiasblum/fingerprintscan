# FingerPRINTScan

FingerPRINTScan is a sequence analysis tool that classifies protein sequences using diagnostic family "fingerprints" (groups of conserved motifs) from the PRINTS database.

## Quickstart

Build from the `src/` directory:

```bash
cd src
./configure
make
```

Run the scanner:

```bash
./fingerPRINTScan database fasta [options] > output.txt
```

You can download the database file from the InterPro FTP site: [prints42_0.pval_blos62](https://ftp.ebi.ac.uk/pub/databases/interpro/databases/prints/42.0/prints42_0.pval_blos62).

## Python bindings

The `fingerprintscan` Python package runs the scanner in-process: the database is loaded once and results are returned as Python objects.

```bash
pip install fingerprintscan
```

```python
from fingerprintscan import Database

db = Database("prints42_0.pval_blos62")

params = {"evalue": 1e-4, "distance": 10, "num_sequences": 257043, "num_residues": 84355444}

for hit in db.scan("MRSPRTRGRSGRPLSLLLALLCALRAKVCG...", **params):
    if hit.significant:
        print(hit.accession, hit.name, hit.evalue)
        for motif in hit.motifs:
            print("   ", motif.number, motif.position, motif.sequence, motif.pvalue)

results = db.scan_fasta("proteins.faa", **params)  # [(header, hits), ...]
```

## References

FingerPRINTScan was originally described in the following publication:

> Scordis P, Flower DR, Attwood TK. FingerPRINTScan: intelligent searching of the PRINTS motif database. *Bioinformatics*. 1999 Oct;15(10):799-806. [10.1093/bioinformatics/15.10.799](https://doi.org/10.1093/bioinformatics/15.10.799)
