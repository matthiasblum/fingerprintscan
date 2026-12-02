import os
from dataclasses import dataclass, field
from importlib.metadata import version

from . import _core

__all__ = ["Database", "Hit", "MotifMatch", "__version__"]
__version__ = version("fingerprintscan")

type PathLike = str | os.PathLike[str]


@dataclass(frozen=True)
class MotifMatch:
    """A motif of a fingerprint matched on the sequence (a ``3TB`` line of the CLI)."""

    number: int
    """Motif number within the fingerprint (1-based)."""
    id_score: float
    """Identity score (``IdScore``)."""
    profile_score: int
    """Profile score (``PfScore``)."""
    pvalue: float
    """P-value of the match (``Pvalue``)."""
    sequence: str
    """Matched sequence fragment."""
    length: int
    """Motif length (``Len``)."""
    position: int
    """1-based start of the match in the sequence (``pos``)."""
    low: int
    """Lowest start of the motif in the PRINTS training set (``low``)."""
    high: int
    """Highest start of the motif in the PRINTS training set (``high``)."""


@dataclass(frozen=True)
class Hit:
    """A fingerprint matched on the sequence (a ``2TB`` line of the CLI).

    Hits are ordered as in the CLI tables (by p-value of the best path). The
    CLI's table 1 lists the hits where ``significant`` is true; tables 2 and 3
    show the first ten hits.
    """

    name: str
    """Fingerprint name, e.g. ``JAGGEDFAMILY``."""
    accession: str
    """PRINTS accession, e.g. ``PR02059``."""
    description: str = field(repr=False)
    """Fingerprint description."""
    num_motifs: int
    """Number of motifs in the fingerprint."""
    matched_motifs: int
    """Number of motifs in the best path (``No.Motifs``)."""
    sum_id: float = field(repr=False)
    """Sum of the motif identity scores (``SumId``)."""
    avg_id: float = field(repr=False)
    """Average motif identity score (``AveId``)."""
    profile_score: int = field(repr=False)
    """Sum of the motif profile scores (``ProfScore``)."""
    pvalue: float
    """Product of the motif p-values (``Ppvalue``)."""
    evalue: float
    """E-value (``Evalue``)."""
    significant: bool
    """Whether the E-value is below the ``evalue`` threshold of the scan."""
    graphscan: str = field(repr=False)
    """Motif match summary (``GraphScan``): ``I``/``i`` matched (identity above/below 30), ``.`` missing."""
    truncated: bool = field(repr=False)
    """The path search exceeded the maximum allowed complexity, so the best path may be sub-optimal."""
    motifs: tuple[MotifMatch, ...] = field(repr=False)
    """Matched motifs, in sequence order."""


def _to_hits(raw: list[dict]) -> list[Hit]:
    hits = []
    for h in raw:
        motifs = tuple(MotifMatch(**m) for m in h.pop("motifs"))
        hits.append(Hit(motifs=motifs, **h))
    return hits


class Database:
    """A compact (``.pval``) PRINTS database, loaded once and kept in memory.

    :param path: path to the ``.pval`` database.
    :param threshold: profile score threshold in % (CLI ``-t``, default 15).
    """

    def __init__(self, path: PathLike, threshold: int = 15) -> None:
        self.path = os.fspath(path)
        self.threshold = threshold
        self._db = _core.Database(self.path, threshold)

    def __repr__(self) -> str:
        return f"Database({self.path!r}, threshold={self.threshold})"

    def scan(
        self,
        sequence: str,
        *,
        evalue: float = 0.1,
        distance: int = 10,
        pvalue_threshold: float = 0.1,
        num_sequences: float = 80000,
        num_residues: float = 29610260,
        method_pd: bool = False,
    ) -> list[Hit]:
        """Scan one protein sequence.

        Whitespace and ``*`` are ignored. Residues must be upper-case (as with
        the CLI, lower-case residues are not scored).

        :param evalue: E-value threshold for ``Hit.significant`` (CLI ``-e``).
        :param distance: allowed deviation (%) of the inter-motif distances,
            0 disables distance checking (CLI ``-d``).
        :param pvalue_threshold: motif p-value threshold (CLI ``-x n`` is
            ``10 ** -n``).
        :param num_sequences: number of sequences in the primary database used
            for the E-value calculation (first value of CLI ``-E``).
        :param num_residues: number of residues in the primary database (second
            value of CLI ``-E``).
        :param method_pd: compute E-values as ``p * num_sequences`` instead of
            ``p * num_residues / path_length`` (CLI ``-M``).
        :return: the matched fingerprints, best first.
        """
        raw = self._db.scan(
            sequence, evalue, distance, pvalue_threshold, num_sequences, num_residues, method_pd
        )
        return _to_hits(raw)

    def scan_fasta(
        self,
        path: PathLike,
        *,
        evalue: float = 0.1,
        distance: int = 10,
        pvalue_threshold: float = 0.1,
        num_sequences: float = 80000,
        num_residues: float = 29610260,
        method_pd: bool = False,
    ) -> list[tuple[str, list[Hit]]]:
        """Scan all sequences of a FASTA file, parsed exactly as by the CLI.

        Takes the same keyword arguments as :meth:`scan`.

        :return: ``(header, hits)`` pairs in file order, where ``header`` is the
            FASTA header line without the leading ``>``.
        """
        raw = self._db.scan_fasta(
            os.fspath(path),
            evalue,
            distance,
            pvalue_threshold,
            num_sequences,
            num_residues,
            method_pd,
        )
        return [(name, _to_hits(hits)) for name, hits in raw]
