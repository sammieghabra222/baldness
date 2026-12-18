"""Coordinate conversion between genome builds, from a chain file.

What it does: a chain file lists stretches of the old build that correspond, base for
base, to stretches of the new build. To convert a position we find the stretch it falls
in and apply that stretch's offset.

Why our own implementation: UCSC's tool and chain files are non-commercial. We use
Ensembl's chain file (no restrictions) and about a hundred lines of NumPy, which converts
19 million positions in seconds and is small enough to read. Tests cross-check it against
the independent ``liftover`` package and against variants with known positions.

Assumptions: the chain's stretches do not overlap in the old build (asserted on load).

How it can mislead:
* A position can fall in a gap and have no counterpart. We report these; we never drop
  them silently.
* A stretch can be inverted in the new build. The position then sits on the opposite
  strand and the alleles must be reverse-complemented. We return a ``flipped`` flag.
* Liftover converts coordinates only. It does not check that the reference base is the
  same in both builds (see decisions D012).
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass

import numpy as np

from aga.genome import CHROM_RANK, CHROMS, GenomeConventionError

# Reasons a position did not convert.
MAPPED, UNMAPPED_GAP, UNMAPPED_NO_CHAIN, UNMAPPED_CHROM_CHANGED = 0, 1, 2, 3
STATUS_NAMES = {
    MAPPED: "mapped",
    UNMAPPED_GAP: "unmapped_gap",
    UNMAPPED_NO_CHAIN: "unmapped_no_chain",
    UNMAPPED_CHROM_CHANGED: "unmapped_chrom_changed",
}


@dataclass(frozen=True)
class _ChromBlocks:
    """Aligned stretches for one source chromosome, sorted by source start (0-based)."""

    src_start: np.ndarray  # inclusive
    src_end: np.ndarray  # exclusive
    dst_start: np.ndarray  # 0-based position on the target's *listed* strand
    dst_chrom_rank: np.ndarray
    dst_size: np.ndarray
    dst_minus: np.ndarray  # bool: target stretch is on the reverse strand


class ChainMap:
    """A parsed chain file restricted to canonical chromosomes."""

    def __init__(self, blocks: dict[str, _ChromBlocks], source_build: str, target_build: str):
        self._blocks = blocks
        self.source_build = source_build
        self.target_build = target_build

    @classmethod
    def from_bytes(cls, data: bytes, source_build: str, target_build: str) -> ChainMap:
        text = gzip.decompress(data).decode() if data[:2] == b"\x1f\x8b" else data.decode()
        rows: dict[str, list[tuple[int, int, int, int, int, bool]]] = {}
        keep = False
        for line in text.splitlines():
            if line.startswith("chain"):
                f = line.split()
                # chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
                t_name, t_strand, t_pos = f[2], f[4], int(f[5])
                q_name, q_size, q_strand, q_pos = f[7], int(f[8]), f[9], int(f[10])
                if t_strand != "+":
                    raise GenomeConventionError("chain with source on the reverse strand")
                # Ensembl lists each chain under several source names (1, chr1, patches).
                # We keep only the plain canonical name, and only canonical targets.
                keep = t_name in CHROM_RANK and q_name in CHROM_RANK
                continue
            if not keep or not line.strip():
                continue
            parts = line.split()
            size = int(parts[0])
            rows.setdefault(t_name, []).append(
                (t_pos, t_pos + size, q_pos, CHROM_RANK[q_name], q_size, q_strand == "-")
            )
            if len(parts) == 3:
                t_pos += size + int(parts[1])
                q_pos += size + int(parts[2])
        blocks: dict[str, _ChromBlocks] = {}
        for chrom, items in rows.items():
            arr = sorted(items)
            s = np.array([a[0] for a in arr], dtype=np.int64)
            e = np.array([a[1] for a in arr], dtype=np.int64)
            if np.any(s[1:] < e[:-1]):
                raise GenomeConventionError(
                    f"chain blocks overlap in the source build on chromosome {chrom}; "
                    "a position would have two answers"
                )
            blocks[chrom] = _ChromBlocks(
                src_start=s,
                src_end=e,
                dst_start=np.array([a[2] for a in arr], dtype=np.int64),
                dst_chrom_rank=np.array([a[3] for a in arr], dtype=np.int8),
                dst_size=np.array([a[4] for a in arr], dtype=np.int64),
                dst_minus=np.array([a[5] for a in arr], dtype=bool),
            )
        if not blocks:
            raise GenomeConventionError("chain file has no canonical-chromosome chains")
        return cls(blocks, source_build, target_build)

    def lift(self, chrom: str, pos: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Convert 1-based positions on one chromosome.

        Returns ``(new_pos, flipped, status)``. ``new_pos`` is 1-based, and -1 where
        ``status`` is not ``MAPPED``. A position whose counterpart is on a different
        chromosome is reported as ``UNMAPPED_CHROM_CHANGED`` rather than moved, because
        silently changing a variant's chromosome is never what an association table wants.
        """
        if chrom not in CHROM_RANK:
            raise GenomeConventionError(f"non-canonical chromosome {chrom!r}")
        pos = np.asarray(pos, dtype=np.int64)
        new_pos = np.full(pos.shape, -1, dtype=np.int64)
        flipped = np.zeros(pos.shape, dtype=bool)
        status = np.full(pos.shape, UNMAPPED_NO_CHAIN, dtype=np.int8)
        b = self._blocks.get(chrom)
        if b is None or pos.size == 0:
            return new_pos, flipped, status
        p0 = pos - 1
        idx = np.searchsorted(b.src_start, p0, side="right") - 1
        valid = idx >= 0
        idx_safe = np.where(valid, idx, 0)
        inside = valid & (p0 < b.src_end[idx_safe])
        status[:] = UNMAPPED_GAP
        offset = p0 - b.src_start[idx_safe]
        q0 = b.dst_start[idx_safe] + offset
        minus = b.dst_minus[idx_safe]
        q0 = np.where(minus, b.dst_size[idx_safe] - 1 - q0, q0)
        same_chrom = b.dst_chrom_rank[idx_safe] == CHROM_RANK[chrom]
        ok = inside & same_chrom
        new_pos[ok] = q0[ok] + 1
        flipped[ok] = minus[ok]
        status[ok] = MAPPED
        status[inside & ~same_chrom] = UNMAPPED_CHROM_CHANGED
        return new_pos, flipped, status

    @property
    def chromosomes(self) -> tuple[str, ...]:
        return tuple(c for c in CHROMS if c in self._blocks)
