"""Database configuration, download, verification, and reference sequence lookup for SideroScope.

Database resolution order:
1. Explicit CLI argument (`--db` / `-d`)
2. Environment variable `SIDEROSCOPE_DB`
3. User config file (`$SIDEROSCOPE_HOME/config.json` or `~/.sideroscope/config.json`)
4. Default user database directory (`$SIDEROSCOPE_HOME/db/SideroDB.sqlite` or `~/.sideroscope/db/SideroDB.sqlite`)
"""
from __future__ import annotations

from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory
import urllib.error
import urllib.request
import numpy as np

from .catalog import connect
from .features import extract_kmer_sketch

DB_FILENAME = "SideroDB.sqlite"
DB_GZ_FILENAME = "SideroDB.sqlite.gz"
DMND_FILENAME = "SideroDB.dmnd"
FAA_FILENAME = "SideroDB-proteins.faa"
DEFAULT_DB_URL = "https://github.com/Asa12138/SideroDB/releases/latest/download/SideroDB.sqlite.gz"
FALLBACK_DB_URLS = (
    DEFAULT_DB_URL,
    "https://github.com/Asa12138/SideroScope/releases/latest/download/SideroDB.sqlite.gz",
)


def sideroscope_home() -> Path:
    env_home = os.environ.get("SIDEROSCOPE_HOME", "").strip()
    if env_home:
        return Path(env_home).expanduser()
    return Path.home() / ".sideroscope"


def default_db_dir() -> Path:
    return sideroscope_home() / "db"


def config_file_path() -> Path:
    return sideroscope_home() / "config.json"


def load_user_config() -> dict:
    cfg = config_file_path()
    if not cfg.is_file():
        return {}
    try:
        data = json.loads(cfg.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def save_user_config(updates: dict) -> Path:
    cfg_path = config_file_path()
    cfg_path.parent.mkdir(parents=True, exist_ok=True)
    data = load_user_config()
    data.update(updates)
    cfg_path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return cfg_path


def _normalize_db_candidate(candidate: Path) -> Path:
    p = candidate.expanduser()
    if p.is_dir():
        return p / DB_FILENAME
    return p


def resolve_database(explicit: Path | str | None = None, *, no_db: bool = False, require: bool = False) -> Path | None:
    """Resolve the active SideroDB.sqlite file path according to precedence rules."""
    if no_db:
        return None
    if explicit is not None:
        cand = _normalize_db_candidate(Path(explicit))
        if not cand.is_file():
            raise ValueError(
                f"SideroDB SQLite file not found at {cand}. "
                "Run 'sideroscope download-db' or pass a valid SideroDB.sqlite path."
            )
        return cand.resolve()

    env_db = os.environ.get("SIDEROSCOPE_DB", "").strip()
    if env_db:
        cand = _normalize_db_candidate(Path(env_db))
        if not cand.is_file():
            raise ValueError(f"SIDEROSCOPE_DB points to missing file: {cand}")
        return cand.resolve()

    cfg = load_user_config()
    cfg_db = cfg.get("database_path")
    if cfg_db:
        cand = _normalize_db_candidate(Path(str(cfg_db)))
        if cand.is_file():
            return cand.resolve()

    default_cand = default_db_dir() / DB_FILENAME
    if default_cand.is_file():
        return default_cand.resolve()

    if require:
        raise ValueError(
            "No SideroDB database is configured. "
            "Run 'sideroscope download-db' first, set SIDEROSCOPE_DB, or pass --db /path/to/SideroDB.sqlite."
        )
    return None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def inspect_database(db_path: Path) -> dict:
    """Validate a SideroDB SQLite database and summarize its biological and chemical tables."""
    db_path = _normalize_db_candidate(Path(db_path))
    if not db_path.is_file():
        raise ValueError(f"Database file does not exist: {db_path}")
    with connect(db_path) as db:
        chk = db.execute("PRAGMA quick_check").fetchone()[0]
        if chk != "ok":
            raise ValueError(f"SQLite quick_check failed for {db_path}: {chk}")
        rel_rows = db.execute("SELECT release, built FROM release").fetchall()
        if len(rel_rows) != 1:
            raise ValueError("Expected exactly one release record in SideroDB")
        tables = {
            r[0]
            for r in db.execute("SELECT name FROM sqlite_master WHERE type IN ('table', 'view')").fetchall()
        }
        n_compounds = int(db.execute("SELECT count(*) FROM compound").fetchone()[0])
        n_families = int(db.execute("SELECT count(*) FROM family").fetchone()[0])
        has_protein = "protein" in tables
        n_proteins = int(db.execute("SELECT count(*) FROM protein").fetchone()[0]) if has_protein else 0
        n_screened = (
            int(db.execute("SELECT count(*) FROM protein WHERE screened_retained=1").fetchone()[0])
            if has_protein
            else int(db.execute("SELECT count(*) FROM annotation WHERE benchmark_eligible=1").fetchone()[0])
            if "annotation" in tables
            else 0
        )
        n_bgcs = int(db.execute("SELECT count(*) FROM bgc_locus").fetchone()[0]) if "bgc_locus" in tables else 0
        n_genomes = int(db.execute("SELECT count(*) FROM genome").fetchone()[0]) if "genome" in tables else 0

    dmnd = db_path.with_name(DMND_FILENAME)
    return {
        "path": str(db_path.resolve()),
        "bytes": db_path.stat().st_size,
        "sha256": sha256_file(db_path),
        "release": str(rel_rows[0]["release"]),
        "built": str(rel_rows[0]["built"]),
        "compounds": n_compounds,
        "families": n_families,
        "proteins": n_proteins,
        "screened_proteins": n_screened,
        "bgc_loci": n_bgcs,
        "genomes": n_genomes,
        "has_protein_sequences": has_protein,
        "diamond_index": str(dmnd.resolve()) if dmnd.is_file() else None,
    }


def set_database_path(db_path: Path) -> dict:
    """Validate an existing SideroDB.sqlite file and persist it in the user config."""
    info = inspect_database(db_path)
    cfg_path = save_user_config({
        "database_path": info["path"],
        "database_release": info["release"],
        "database_sha256": info["sha256"],
        "configured_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    })
    return {**info, "config_file": str(cfg_path)}


def _parse_sha256sums_for(sums_path: Path, target_name: str) -> str | None:
    if not sums_path.is_file():
        return None
    for line in sums_path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.strip().split()
        if len(parts) >= 2 and Path(parts[-1].lstrip("*")).name == target_name:
            cand = parts[0].lower()
            if len(cand) == 64 and all(c in "0123456789abcdef" for c in cand):
                return cand
    return None


def _download_stream(url: str, dest: Path, quiet: bool = False) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": "SideroScope/2.0"})
    try:
        with urllib.request.urlopen(req, timeout=120) as resp, dest.open("wb") as out:
            total_hdr = resp.headers.get("Content-Length")
            total = int(total_hdr) if total_hdr and total_hdr.isdigit() else 0
            read_bytes = 0
            while True:
                chunk = resp.read(1 << 19)
                if not chunk:
                    break
                out.write(chunk)
                read_bytes += len(chunk)
                if not quiet and sys.stderr.isatty():
                    if total > 0:
                        pct = 100.0 * read_bytes / total
                        print(
                            f"\rDownloading SideroDB: {read_bytes / (1 << 20):.1f} / {total / (1 << 20):.1f} MB ({pct:.0f}%)",
                            end="",
                            file=sys.stderr,
                            flush=True,
                        )
                    else:
                        print(
                            f"\rDownloading SideroDB: {read_bytes / (1 << 20):.1f} MB",
                            end="",
                            file=sys.stderr,
                            flush=True,
                        )
            if not quiet and sys.stderr.isatty():
                print("", file=sys.stderr)
    except urllib.error.URLError as exc:
        raise ValueError(
            f"Failed to download SideroDB from {url}: {exc}. "
            "Check network access, supply --url <mirror>, or install offline with --from-file /path/to/SideroDB.sqlite.gz"
        ) from exc


def build_diamond_index(db_path: Path) -> Path:
    """Export curated SideroDB proteins and build SideroDB.dmnd using DIAMOND."""
    diamond_bin = shutil.which("diamond")
    if diamond_bin is None:
        raise ValueError("Cannot build DIAMOND index: 'diamond' executable not found on PATH")
    db_path = _normalize_db_candidate(db_path)
    dmnd_out = db_path.with_name(DMND_FILENAME)
    with connect(db_path) as db:
        has_prot = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='protein'").fetchone()
        if not has_prot:
            raise ValueError("This SideroDB SQLite build does not include the 'protein' sequence table")
        rows = db.execute(
            "SELECT protein_id, sequence FROM protein WHERE screened_retained=1 ORDER BY protein_id"
        ).fetchall()
    if not rows:
        raise ValueError("No protein sequences found in SideroDB to index")

    with TemporaryDirectory(prefix=".siderodb-dmnd-", dir=db_path.parent) as tmp:
        faa = Path(tmp) / FAA_FILENAME
        with faa.open("w", encoding="utf-8") as fh:
            for r in rows:
                fh.write(f">{r['protein_id']}\n{r['sequence']}\n")
        prefix = Path(tmp) / "SideroDB"
        proc = subprocess.run(
            [diamond_bin, "makedb", "--in", str(faa), "-d", str(prefix), "--quiet"],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"diamond makedb failed: {proc.stderr.strip()}")
        built = Path(tmp) / DMND_FILENAME
        shutil.move(str(built), str(dmnd_out))
    return dmnd_out


def download_database(
    dest_dir: Path | None = None,
    *,
    url: str | None = None,
    from_file: Path | None = None,
    expected_sha256: str | None = None,
    force: bool = False,
    build_diamond: bool = False,
    register_config: bool = True,
    quiet: bool = False,
) -> dict:
    """Download or import SideroDB into `dest_dir`, verify integrity, and register config."""
    target_dir = Path(dest_dir).expanduser().resolve() if dest_dir is not None else default_db_dir().resolve()
    target_db = target_dir / DB_FILENAME
    if target_db.exists() and not force:
        raise ValueError(
            f"Database already exists at {target_db}. Pass --force to replace it or use 'sideroscope db info'."
        )
    target_dir.mkdir(parents=True, exist_ok=True)

    with TemporaryDirectory(prefix=".siderodb-stage-", dir=target_dir) as tmp:
        tmp_dir = Path(tmp)
        staged_sqlite = tmp_dir / DB_FILENAME
        source_label = ""

        if from_file is not None:
            src = Path(from_file).expanduser()
            if src.is_dir():
                if (src / DB_GZ_FILENAME).is_file():
                    src = src / DB_GZ_FILENAME
                elif (src / DB_FILENAME).is_file():
                    src = src / DB_FILENAME
                else:
                    raise ValueError(f"No {DB_FILENAME} or {DB_GZ_FILENAME} found in directory {src}")
            if not src.is_file():
                raise ValueError(f"Source database file not found: {src}")
            source_label = str(src.resolve())
            auto_sha = expected_sha256 or _parse_sha256sums_for(src.parent / "SHA256SUMS.txt", src.name) or _parse_sha256sums_for(src.parent / "SHA256SUMS", src.name)
            if auto_sha:
                actual_sha = sha256_file(src)
                if actual_sha.lower() != auto_sha.lower():
                    raise ValueError(f"SHA-256 mismatch for {src.name}: expected {auto_sha}, got {actual_sha}")
            if src.name.lower().endswith(".gz"):
                with gzip.open(src, "rb") as fin, staged_sqlite.open("wb") as fout:
                    shutil.copyfileobj(fin, fout, length=1 << 20)
            else:
                shutil.copyfile(src, staged_sqlite)
        else:
            explicit_url = url or os.environ.get("SIDEROSCOPE_DB_URL", "").strip()
            candidate_urls = (explicit_url,) if explicit_url else FALLBACK_DB_URLS
            last_err: ValueError | None = None
            dl_path = tmp_dir / DB_GZ_FILENAME
            for cand_url in candidate_urls:
                dl_name = DB_GZ_FILENAME if cand_url.lower().endswith(".gz") else DB_FILENAME
                dl_path = tmp_dir / dl_name
                try:
                    _download_stream(cand_url, dl_path, quiet=quiet)
                    source_label = cand_url
                    last_err = None
                    break
                except ValueError as err:
                    last_err = err
            if last_err is not None:
                raise last_err
            if expected_sha256:
                actual_sha = sha256_file(dl_path)
                if actual_sha.lower() != expected_sha256.lower():
                    raise ValueError(f"Downloaded file SHA-256 mismatch: expected {expected_sha256}, got {actual_sha}")
            if dl_path.name.endswith(".gz"):
                with gzip.open(dl_path, "rb") as fin, staged_sqlite.open("wb") as fout:
                    shutil.copyfileobj(fin, fout, length=1 << 20)
            else:
                staged_sqlite = dl_path

        staged_sqlite.chmod(0o644)
        # Validate before moving into place
        _ = inspect_database(staged_sqlite)
        shutil.move(str(staged_sqlite), str(target_db))

    dmnd_built = None
    if build_diamond:
        dmnd_built = str(build_diamond_index(target_db))

    info = inspect_database(target_db)
    info["source"] = source_label
    if dmnd_built:
        info["diamond_index"] = dmnd_built

    manifest_path = target_dir / "db_manifest.json"
    manifest_path.write_text(
        json.dumps(
            {
                **info,
                "installed_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            },
            ensure_ascii=False,
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    if register_config:
        cfg_path = save_user_config({
            "database_path": info["path"],
            "database_release": info["release"],
            "database_sha256": info["sha256"],
            "configured_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        })
        info["config_file"] = str(cfg_path)
    return info


def _sequence_identity_fast(q_seq: str, r_seq: str, k: int = 5) -> float:
    """Fast dominant-diagonal + k-mer overlap amino-acid sequence identity approximation in [0, 1]."""
    lq, lr = len(q_seq), len(r_seq)
    if lq == 0 or lr == 0:
        return 0.0
    if q_seq == r_seq:
        return 1.0
    min_len, max_len = min(lq, lr), max(lq, lr)
    if min_len / max_len < 0.45:
        return 0.0
    if min_len < k:
        matches = sum(a == b for a, b in zip(q_seq, r_seq))
        return matches / max_len

    # Index reference k-mer positions (step=2 for speed) and find dominant alignment offset
    ref_pos: dict[str, int] = {}
    for j in range(0, lr - k + 1, 2):
        km = r_seq[j : j + k]
        if km not in ref_pos:
            ref_pos[km] = j

    diag_votes: dict[int, int] = {}
    best_diag = 0
    best_votes = 0
    for i in range(0, lq - k + 1, 2):
        j = ref_pos.get(q_seq[i : i + k])
        if j is not None:
            # Bucket diagonals by 3 residues to tolerate small indels
            d = (j - i) // 3
            v = diag_votes.get(d, 0) + 1
            diag_votes[d] = v
            if v > best_votes:
                best_votes = v
                best_diag = j - i

    if best_votes == 0:
        return 0.0

    # Evaluate ungapped + +-2 indel-tolerant local identity along best diagonal
    best_matches = 0
    for shift in (best_diag - 2, best_diag - 1, best_diag, best_diag + 1, best_diag + 2):
        q_start = max(0, -shift)
        r_start = max(0, shift)
        span = min(lq - q_start, lr - r_start)
        if span <= best_matches:
            continue
        q_sub = q_seq[q_start : q_start + span]
        r_sub = r_seq[r_start : r_start + span]
        m = sum(a == b for a, b in zip(q_sub, r_sub))
        if m > best_matches:
            best_matches = m

    # Combine diagonal alignment identity with shared 4-mer containment for multi-indel homologs
    diag_id = best_matches / min_len
    if diag_id >= 0.35:
        return min(1.0, diag_id)
    q4 = {q_seq[i : i + 4] for i in range(lq - 3)}
    r4 = {r_seq[j : j + 4] for j in range(lr - 3)}
    jacc4 = len(q4 & r4) / max(1, min(len(q4), len(r4)))
    if jacc4 < 0.08:
        return diag_id
    # Convert 4-mer containment into conservative identity estimate
    est_id = min(0.95, jacc4 ** 0.28)
    return max(diag_id, est_id)


class SideroDBReferenceMatcher:
    """Cached reference protein homology matcher backed by SideroDB.sqlite."""

    def __init__(self, db_path: Path) -> None:
        self.db_path = _normalize_db_candidate(db_path)
        self.has_proteins = False
        self._ref_records: list[dict] | None = None
        self._ref_kmers: np.ndarray | None = None
        with connect(self.db_path) as db:
            self.has_proteins = bool(
                db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='protein'").fetchone()
            )
            rel = db.execute("SELECT release FROM release").fetchone()
            self.release = str(rel["release"]) if rel else "2.0"

    def _ensure_index(self) -> None:
        if self._ref_records is not None or not self.has_proteins:
            return
        with connect(self.db_path) as db:
            rows = db.execute(
                """
                SELECT protein_id, accession, gene_symbol, product, role, sub_role,
                       family, COALESCE(named_family, family) AS resolved_family,
                       source_db, source_unit, eco_269, aa_length, sequence
                FROM protein
                WHERE screened_retained = 1 AND role != 'background'
                ORDER BY protein_id
                """
            ).fetchall()
        self._ref_records = [dict(r) for r in rows]
        if self._ref_records:
            self._ref_kmers = np.stack(
                [extract_kmer_sketch(r["sequence"]) for r in self._ref_records],
                axis=0,
            )
        else:
            self._ref_kmers = np.zeros((0, 512), dtype=np.float32)

    def match_genes(self, genes: list, X_kmer: np.ndarray, candidate_mask: np.ndarray | None = None) -> list[dict | None]:
        """Match input GeneRecords against SideroDB reference proteins (exact SHA-256 + homology)."""
        n = len(genes)
        hits: list[dict | None] = [None] * n
        if n == 0 or not self.has_proteins:
            return hits

        # Tier A: Exact sequence SHA-256 lookup across all 22,225 SideroDB proteins
        sha_to_indices: dict[str, list[int]] = {}
        for idx, g in enumerate(genes):
            h = hashlib.sha256(g.sequence.encode("ascii")).hexdigest()
            sha_to_indices.setdefault(h, []).append(idx)

        unique_shas = list(sha_to_indices.keys())
        with connect(self.db_path) as db:
            for start in range(0, len(unique_shas), 500):
                batch = unique_shas[start : start + 500]
                placeholders = ",".join("?" for _ in batch)
                rows = db.execute(
                    f"""
                    SELECT seq_sha256, protein_id, accession, gene_symbol, product, role, sub_role,
                           COALESCE(named_family, family) AS resolved_family,
                           source_db, source_unit, eco_269
                    FROM protein
                    WHERE seq_sha256 IN ({placeholders})
                    """,
                    batch,
                ).fetchall()
                for r in rows:
                    hit_obj = {
                        "protein_id": r["protein_id"],
                        "accession": r["accession"],
                        "gene_symbol": r["gene_symbol"],
                        "product": r["product"],
                        "role": r["role"],
                        "sub_role": r["sub_role"],
                        "family": r["resolved_family"],
                        "source_db": r["source_db"],
                        "source_unit": r["source_unit"],
                        "eco_269": int(r["eco_269"]),
                        "identity": 1.0,
                        "match_mode": "exact_sha256",
                    }
                    for g_idx in sha_to_indices[r["seq_sha256"]]:
                        hits[g_idx] = hit_obj

        # Tier B: Fast vectorized k-mer sketch screening + alignment verification on remaining candidate genes
        rem_indices = [
            i for i in range(n)
            if hits[i] is None and (candidate_mask is None or bool(candidate_mask[i]))
        ]
        if not rem_indices:
            return hits

        self._ensure_index()
        assert self._ref_records is not None and self._ref_kmers is not None
        if len(self._ref_records) == 0:
            return hits

        Q = X_kmer[rem_indices]  # (M, 512)
        sims = Q @ self._ref_kmers.T  # (M, R)
        top_k = min(8, sims.shape[1])
        top_cols = np.argpartition(-sims, kth=top_k - 1, axis=1)[:, :top_k]

        for row_pos, g_idx in enumerate(rem_indices):
            if float(sims[row_pos, top_cols[row_pos]].max()) < 0.24:
                continue
            q_seq = genes[g_idx].sequence
            best_id = 0.0
            best_rec = None
            for col_idx in top_cols[row_pos]:
                rec = self._ref_records[int(col_idx)]
                ident = _sequence_identity_fast(q_seq, rec["sequence"])
                if ident > best_id:
                    best_id = ident
                    best_rec = rec
            if best_rec is not None and best_id >= 0.35:
                hits[g_idx] = {
                    "protein_id": best_rec["protein_id"],
                    "accession": best_rec["accession"],
                    "gene_symbol": best_rec["gene_symbol"],
                    "product": best_rec["product"],
                    "role": best_rec["role"],
                    "sub_role": best_rec["sub_role"],
                    "family": best_rec["resolved_family"],
                    "source_db": best_rec["source_db"],
                    "source_unit": best_rec["source_unit"],
                    "eco_269": int(best_rec["eco_269"]),
                    "identity": round(float(best_id), 4),
                    "match_mode": "siderodb_homology",
                }
        return hits


_MATCHER_CACHE: dict[str, SideroDBReferenceMatcher] = {}


def get_reference_matcher(db_path: Path) -> SideroDBReferenceMatcher:
    key = str(_normalize_db_candidate(db_path).resolve())
    if key not in _MATCHER_CACHE:
        _MATCHER_CACHE[key] = SideroDBReferenceMatcher(Path(key))
    return _MATCHER_CACHE[key]
