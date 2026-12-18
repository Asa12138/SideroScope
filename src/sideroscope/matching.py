"""Conservative, offline chemical record matching against a SideroDB release.

Index exact identifiers and names once. Preserve all candidate keys, even when
two source records differ only in their treatment of stereochemistry.
"""
from __future__ import annotations

import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

from .catalog import connect, normalize

KINDS = ("auto", "name", "compound_id", "inchikey", "entry_id", "source_key", "connectivity")
TYPES = {
    "compound_id": r"SD2-[A-F0-9]{16}",
    "inchikey": r"[A-Z]{14}-[A-Z]{10}-[A-Z]",
    "entry_id": r"(?:S4|S23|SD)-\d+",
    "connectivity": r"G-[A-F0-9]{16}",
}
FIELDS = {
    "compound": "compound_id preferred_name molecular_formula average_mass inchikey connectivity_id "
                "graph_size unspecified_stereo n_reports n_products",
    "entry": "entry_id compound_id source_id original_id name other_names ligand route report_count_agrees",
    "alias": "compound_id normalized",
    "excluded_chemical": "exclusion_id name source_id",
    "crosswalk": "entry_id family field strength",
    "chemical_source": "source_id source_url terms sha256",
}


def reference(path):
    """Select portable, non-sequence evidence only. The connection is read-only."""
    with connect(path) as db:
        data = {k: [dict(r) for r in db.execute(f"SELECT {','.join(v.split())} FROM {k}")]
                for k, v in FIELDS.items()}
        release = db.execute("SELECT release,built FROM release").fetchall()
        if len(release) != 1:
            raise ValueError("Expected one SideroDB release record")
        data.update(release=dict(release[0]), scope="full SQLite release")
        return data


def queries(path):
    """Read a UTF-8 batch, including optional query kind and chemical source."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    kind_set = set(KINDS)
    delim = "," if path.name.lower().removesuffix(".gz").endswith(".csv") else "\t"
    seen = set()
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter=delim, strict=True)
        names = reader.fieldnames or []
        if (len(set(names)) != len(names) or not {"query_id", "query"} <= set(names)
                or not set(names) <= {"query_id", "query", "kind", "source"}):
            raise ValueError(f"{path} needs query_id and query. Optional columns are kind and source")
        for raw in reader:
            if None in raw or any(v is None for v in raw.values()):
                raise ValueError(f"{path}:{reader.line_num} ragged chemical record")
            row = {k: v.strip() for k, v in raw.items()}
            qid, term = row["query_id"], row["query"]
            source = row.get("source", "").upper()
            kind = row.get("kind", "").lower() or "auto"
            at = f"{path}:{reader.line_num}"
            if not qid or not term or any(re.search(r"[\x00-\x1F]", v) for v in (qid, term)):
                raise ValueError(f"{at} provide nonempty single-line query_id and query")
            if qid in seen:
                raise ValueError(f"{at} repeated query_id {qid!r}")
            seen.add(qid)
            if source and source not in ("S4", "S23", "SD"):
                raise ValueError(f"{at} source must be S4, S23, SD or blank")
            if kind not in kind_set:
                raise ValueError(f"{at} choose a kind from {', '.join(KINDS)}")
            if kind == "source_key" and not source:
                raise ValueError(f"{at} source_key requires a source")
            if kind == "auto":
                kind = next((k for k, pattern in TYPES.items() if re.fullmatch(pattern, term.upper())), "name")
            if kind in TYPES and not re.fullmatch(TYPES[kind], term.upper()):
                raise ValueError(f"{at} invalid {kind} format")
            if kind == "entry_id" and source and term.upper().partition("-")[0] != source:
                raise ValueError(f"{at} entry_id and source disagree")
            yield dict(query_id=qid, query=term, kind=kind, source=source)
    if not seen:
        raise ValueError(f"No chemical queries in {path}")


def join(items):
    return " | ".join(sorted({str(k) for k in items if k}))


class MatchIndex:
    """Exact, many-to-many index. Source-scoped aliases require direct source text."""

    def __init__(self, data):
        self.compounds = {r["compound_id"]: r for r in data["compound"]}
        self.entries = defaultdict(list)
        self.entry_aliases = defaultdict(set)
        self.expected = defaultdict(set)
        self.exclusions = defaultdict(set)
        self.families = defaultdict(set)
        for row in self.compounds.values():
            key = row["compound_id"]
            self.expected["compound_id", key].add(key)
            self.expected["connectivity", row["connectivity_id"]].add(key)
            if row["inchikey"]:
                self.expected["inchikey", row["inchikey"]].add(key)
        for row in data["entry"]:
            key = row["compound_id"]
            self.entries[key].append(row)
            source = row["source_id"]
            self.expected["entry_id", row["entry_id"]].add(key)
            self.expected["source_key", (source, row["original_id"])].add(key)
            name = normalize(row["name"])
            self.expected["name", name].add(key)
            self.expected["name", (source, name)].add(key)
            for alias in re.split(r"[;|\n]", row["other_names"]):
                if alias.strip():
                    self.expected["name", (source, normalize(alias))].add(key)
                    self.entry_aliases[row["entry_id"]].add(normalize(alias))
        for row in data["alias"]:
            self.expected["name", row["normalized"]].add(row["compound_id"])
        for row in data["excluded_chemical"]:
            self.exclusions[normalize(row["name"])].add(row["exclusion_id"])
        for row in data["crosswalk"]:
            self.families[row["entry_id"]].add((row["strength"], row["family"]))

    def match(self, question):
        key, source, raw = question["kind"], question["source"], question["query"]
        if key == "name":
            value = (source, normalize(raw)) if source else normalize(raw)
        elif key == "source_key":
            value = source, raw
        else:
            value = raw.upper()
        found = self.expected.get((key, value), ())
        candidates = []
        for cid in sorted(found):
            entries = [r for r in self.entries[cid] if not source or r["source_id"] == source]
            if not entries:
                continue
            compound = self.compounds[cid]
            record_ids = {r["entry_id"] for r in entries}
            family_links = set().union(*(self.families[k] for k in record_ids))
            features = {k: compound[k] for k in
                        ("compound_id", "preferred_name", "molecular_formula", "average_mass", "inchikey",
                         "graph_size", "unspecified_stereo", "n_reports", "n_products")}
            conflicts = join(r["entry_id"] for r in entries if r["report_count_agrees"] == 0)
            basis = key
            if key == "name":
                name = normalize(raw)
                if any(normalize(r["name"]) == name for r in entries):
                    basis = "primary_name"
                elif any(name in self.entry_aliases[i] for i in record_ids):
                    basis = "alias"
                else:
                    # The full alias table also carries verbatim names from occurrence reports.
                    basis = "report_name"
            candidates.append(dict(
                **features, basis=basis, entry_ids=join(record_ids),
                source_keys=join(f"{r['source_id']}/{r['original_id']}" for r in entries),
                source_names=join(r["name"] for r in entries),
                ligand_labels=join(r["ligand"] for r in entries), route_labels=join(r["route"] for r in entries),
                exact_family_names=join(f for strength, f in family_links if strength == "exact"),
                family_mentions=join(f for strength, f in family_links if strength == "mention"),
                count_conflicts=conflicts,
            ))
        excluded = self.exclusions.get(value, ()) if key == "name" and not source else ()
        n = len(candidates)
        if not candidates:
            state = "excluded" if excluded else "unmatched"
        elif key == "connectivity":
            state = "graph_only"
        elif n > 1 or excluded:
            state = "ambiguous"
        else:
            state = "unique"
        base = dict(**question, status=state, candidates=n, excluded_ids=join(excluded))
        if candidates:
            for candidate in candidates:
                yield {**base, **candidate}
        else:
            yield {**base, **dict.fromkeys(CANDIDATE_FIELDS, None)}


CANDIDATE_FIELDS = (
    "compound_id", "preferred_name", "molecular_formula", "average_mass", "inchikey", "graph_size",
    "unspecified_stereo", "n_reports", "n_products", "basis", "entry_ids", "source_keys", "source_names",
    "ligand_labels", "route_labels", "exact_family_names", "family_mentions", "count_conflicts",
)


def annotate(batch, data):
    index = MatchIndex(data)
    for q in queries(batch):
        yield from index.match(q)
