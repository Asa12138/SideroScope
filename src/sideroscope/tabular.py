"""Checked, deterministic interface for existing abundance and role weight tables."""
from __future__ import annotations
import csv
import gzip
import math
from pathlib import Path
from collections import defaultdict
import numpy as np
from .projection import summarize_batch, paired_delta


def read_rows(path, names):
    opener = gzip.open if Path(path).suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f, delimiter="\t", strict=True)
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not set(names).issubset(header):
            raise ValueError(f"{path} requires unique columns including {', '.join(names)}")
        found = False
        for row in reader:
            if None in row or any(v is None for v in row.values()) or any(not row[k].strip() for k in names):
                raise ValueError(f"{path}:{reader.line_num} missing fields or ragged record")
            found = True
            yield tuple(row[k].strip() for k in names)
        if not found:
            raise ValueError(f"No records in {path}")


def project(abundances, weights, *, pairs=None, min_score=0.08, min_contribution=1e-5, sample_rows=None):
    """No missing weight becomes a zero. Missing taxa contribute to unmatched mass."""
    ref, community, systems = defaultdict(dict), defaultdict(dict), set()
    for sp, sys_id, s, u in read_rows(weights, ("species_id", "system", "synthesis", "uptake")):
        if sys_id in ref[sp]:
            raise ValueError(f"Repeated reference {sp}, {sys_id}")
        if not all(0 <= float(z) <= 1 for z in (s, u)):
            raise ValueError("Role weights must be finite fractions in [0,1]")
        ref[sp][sys_id] = (float(s), float(u))
        systems.add(sys_id)
    systems = sorted(systems)
    if any(len(v) != len(systems) for v in ref.values()):
        raise ValueError("Incomplete species-by-system reference. Omit unmeasured taxa from the reference")
    values = {sid: np.asarray([row[k] for k in systems]) for sid, row in ref.items()}
    for sample, sp, x in read_rows(abundances, ("sample_id", "species_id", "abundance")):
        if sp in community[sample]:
            raise ValueError(f"Repeated species {sp} in sample {sample}")
        z = float(x)
        if not math.isfinite(z) or z < 0:
            raise ValueError("Abundance must be finite and non-negative")
        community[sample][sp] = z
    data = {}
    names = list(community)
    for start in range(0, len(names), 64):
        batch = names[start:start+64]
        matrices, matched = [], []
        for sample in batch:
            taxa = community[sample]
            denominator = math.fsum(taxa.values())
            if not 0 < denominator < math.inf:
                raise ValueError(f"Invalid total for {sample}")
            keep = sorted(k for k in taxa if k in values and taxa[k] > 0)
            a = np.asarray([taxa[k] / denominator for k in keep])
            w = np.asarray([values[k] for k in keep]).reshape(-1, len(systems), 2)
            matched.append(min(1., float(a.sum())))
            matrices.append((a, w[:, :, 0], w[:, :, 1]))
        results = summarize_batch(matrices, min_score=min_score, min_contribution=min_contribution,
                                  unknown=1 - np.asarray(matched))
        for j, sample in enumerate(batch):
            r = {k: v[j] for k, v in results.items()}
            if pairs is None or sample_rows is not None:
                for i, system in enumerate(systems):
                    row = dict(sample_id=sample, system=system, matched=matched[j],
                               **{field: col[i].item() for field, col in r.items()})
                    if pairs is None:
                        yield row
                    else:
                        sample_rows.append(row)
            if pairs is not None:
                data[sample] = (r, matched[j])
    if pairs is not None:
        seen = set()
        for pid, a, b in read_rows(pairs, ("pair_id", "first", "second")):
            if pid in seen or a == b or a not in data or b not in data:
                raise ValueError(f"Duplicate pair ID or invalid samples in {pid}")
            seen.add(pid)
            yield dict(pair_id=pid, first=a, second=b, first_matched=data[a][1],
                       second_matched=data[b][1], **paired_delta(data[a][0], data[b][0]))
