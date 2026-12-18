"""Zero-dependency input parsers for assembled nucleotide FASTA, GenBank, and Protein FASTA + GFF3/FeatureTable.

Strictly distinguishes four non-positive operational states:
- VALIDATED_NEGATIVE: valid assembly & CDS evaluated, no siderophore genes
- NO_EVALUABLE_CDS: valid sequence file, 0 CDS found
- CORRUPT_INPUT: malformed FASTA/GenBank/GFF, invalid characters or coordinates
- RUNTIME_ERROR: external ORF caller or tool failure

Requires only the Python standard library and NumPy (no Biopython dependency required).
"""
from __future__ import annotations

import csv
import gzip
import io
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
import numpy as np

from .schema import AssemblyStats, GeneRecord, InputStatus

VALID_NT = set("ACGTRYKMSWBDHVNacgtrykmswbdhvn")
VALID_AA = set("ACDEFGHIKLMNPQRSTVWYBXZJUOacdefghiklmnpqrstvwybxzjuo*")

_COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")

# NCBI Bacterial, Archaeal and Plant Plastid Code (transl_table=11)
_CODON_TABLE_11: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_NT_LUT = np.full(256, -1, dtype=np.int16)
for _ch, _ix in (("A", 0), ("a", 0), ("C", 1), ("c", 1), ("G", 2), ("g", 2), ("T", 3), ("t", 3)):
    _NT_LUT[ord(_ch)] = _ix


def reverse_complement(nt: str) -> str:
    return nt.translate(_COMPLEMENT)[::-1]


def translate_table11(nt: str, cds_first_met: bool = True) -> str:
    s = nt.upper()
    n = (len(s) // 3) * 3
    if n < 3:
        return ""
    aa = [_CODON_TABLE_11.get(s[i : i + 3], "X") for i in range(0, n, 3)]
    if cds_first_met and aa and s[:3] in ("ATG", "GTG", "TTG", "CTG"):
        aa[0] = "M"
    return "".join(aa).rstrip("*")


def score_upstream_fur_box(
    contig_nt: str,
    start: int,
    end: int,
    strand: int,
    fur_pwm_fwd: np.ndarray | None,
) -> float:
    """Scan [-135, +25] bp around CDS 5' start with a (W, 4) Fur-box log-odds PWM (both strands)."""
    if fur_pwm_fwd is None or not contig_nt or len(contig_nt) < fur_pwm_fwd.shape[0]:
        return 0.0
    L = len(contig_nt)
    w = int(fur_pwm_fwd.shape[0])
    if strand >= 0:
        lo = max(0, (start - 1) - 135)
        hi = min(L, (start - 1) + 25 + w)
    else:
        lo = max(0, end - 25 - w)
        hi = min(L, end + 135)
    window = contig_nt[lo:hi]
    if len(window) < w:
        return 0.0
    idx = _NT_LUT[np.frombuffer(window.encode("ascii", errors="ignore"), dtype=np.uint8)]
    if idx.size < w:
        return 0.0
    valid = (idx >= 0).astype(np.float32)
    safe = np.maximum(idx, 0)
    fur_rev = fur_pwm_fwd[::-1, ::-1]
    n_pos = idx.size - w + 1
    best = -1e9
    for p in range(n_pos):
        sl = safe[p : p + w]
        vm = valid[p : p + w]
        if float(vm.sum()) < w * 0.85:
            continue
        rows = np.arange(w)
        s_f = float(np.sum(fur_pwm_fwd[rows, sl] * vm))
        s_r = float(np.sum(fur_rev[rows, sl] * vm))
        if s_f > best:
            best = s_f
        if s_r > best:
            best = s_r
    if best < -1e8:
        return 0.0
    # Normalize log-odds score to a smooth non-negative [0, ~3] scale matching SideroDB fur_box_score
    return round(float(max(0.0, (best + 6.0) / 14.0)), 4)


def _open_text(path: Path) -> io.TextIOBase:
    raw = path.read_bytes()
    if not raw:
        raise ValueError("Empty input file")
    if path.suffix == ".gz" or raw[:2] == b"\x1f\x8b":
        try:
            txt = gzip.decompress(raw).decode("utf-8")
        except Exception as exc:
            raise ValueError(f"Corrupt gzip archive: {exc}") from exc
        return io.StringIO(txt)
    try:
        return io.StringIO(raw.decode("utf-8"))
    except UnicodeDecodeError as exc:
        raise ValueError(f"Invalid UTF-8 text encoding: {exc}") from exc


def compute_n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    s = sorted((L for L in lengths if L > 0), reverse=True)
    if not s:
        return 0
    half = sum(s) / 2.0
    acc = 0
    for L in s:
        acc += L
        if acc >= half:
            return L
    return s[-1]


def build_assembly_stats(
    genome_id: str,
    contig_seqs: dict[str, str],
    genes: list[GeneRecord],
    expected_genome_bp: int = 3_800_000,
    completeness_override: float | None = None,
) -> AssemblyStats:
    lengths = [len(seq) for seq in contig_seqs.values()]
    total_bp = sum(lengths)
    n50 = compute_n50(lengths)
    max_c = max(lengths) if lengths else 0
    if total_bp > 0:
        defined = sum(len(seq) - seq.upper().count("N") for seq in contig_seqs.values())
        gc = (
            sum(seq.upper().count("G") + seq.upper().count("C") for seq in contig_seqs.values()) / max(1, defined)
            if defined > 0 else 0.0
        )
    else:
        gc = 0.0
    if completeness_override is not None:
        comp = float(min(1.0, max(0.01, completeness_override)))
    elif total_bp > 0:
        comp = float(min(1.0, max(0.05, total_bp / float(expected_genome_bp))))
    else:
        comp = 0.0
    status = InputStatus.NO_EVALUABLE_CDS if len(genes) == 0 else InputStatus.VALIDATED_NEGATIVE
    return AssemblyStats(
        genome_id=genome_id,
        status=status,
        n_contigs=len(lengths),
        total_bp=total_bp,
        n50_bp=n50,
        max_contig_bp=max_c,
        n_cds=len(genes),
        gc_fraction=round(gc, 4),
        estimated_completeness=round(comp, 4),
    )


def _iter_fasta_records(text: str) -> list[tuple[str, str, str]]:
    """Pure-Python FASTA reader returning list of (id, full_header, joined_sequence)."""
    records: list[tuple[str, str, str]] = []
    cur_id: str | None = None
    cur_desc = ""
    buf: list[str] = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None:
                records.append((cur_id, cur_desc, "".join(buf)))
            hdr = line[1:].strip()
            parts = hdr.split(None, 1)
            cur_id = parts[0] if parts else ""
            cur_desc = hdr
            buf = []
        else:
            if cur_id is None:
                raise ValueError("FASTA content encountered before '>' header")
            buf.append(re.sub(r"\s+", "", line))
    if cur_id is not None:
        records.append((cur_id, cur_desc, "".join(buf)))
    return records


def parse_nucleotide_fasta(path: Path) -> dict[str, str]:
    with _open_text(path) as handle:
        text = handle.read()
    if not text.lstrip().startswith(">"):
        raise ValueError("Nucleotide FASTA must start with '>' header")
    contigs: dict[str, str] = {}
    for cid, _desc, seq in _iter_fasta_records(text):
        if not cid or not seq:
            raise ValueError(f"Empty contig ID or sequence in {path}")
        bad = set(seq) - VALID_NT
        if bad:
            raise ValueError(f"Invalid nucleotide symbols {sorted(bad)[:5]} in contig {cid}")
        if cid in contigs:
            raise ValueError(f"Duplicate contig identifier {cid}")
        contigs[cid] = seq.upper()
    if not contigs:
        raise ValueError("No contigs parsed from FASTA")
    return contigs


def parse_protein_fasta(path: Path) -> list[tuple[str, str, str]]:
    """Return list of (protein_id, description, clean_aa_sequence)."""
    with _open_text(path) as handle:
        text = handle.read()
    if not text.lstrip().startswith(">"):
        raise ValueError("Protein FASTA must start with '>' header")
    out: list[tuple[str, str, str]] = []
    seen: set[str] = set()
    for pid, desc, raw_seq in _iter_fasta_records(text):
        seq = raw_seq.rstrip("*").upper()
        if not pid or not seq:
            continue
        bad = set(seq) - VALID_AA
        if bad:
            raise ValueError(f"Invalid amino acid symbols {sorted(bad)[:5]} in {pid}")
        if pid in seen:
            raise ValueError(f"Duplicate protein ID {pid}")
        seen.add(pid)
        out.append((pid, desc, seq))
    return out


_RE_RBS = re.compile(r"AGGAG|GGAGG|AGGA|GAGG")


def _builtin_six_frame_orfs(genome_id: str, contigs: dict[str, str], min_aa: int = 60) -> list[GeneRecord]:
    """Deterministic zero-dependency prokaryotic ORF caller (Table 11 + RBS start selection) when prodigal is absent."""
    starts = {"ATG", "GTG", "TTG"}
    stops = {"TAA", "TAG", "TGA"}
    raw_candidates: list[tuple[float, GeneRecord]] = []
    for cid, nt in contigs.items():
        L = len(nt)
        if L < min_aa * 3:
            continue
        for strand, s_nt in ((+1, nt), (-1, reverse_complement(nt))):
            for frame in (0, 1, 2):
                i = frame
                in_frame_starts: list[int] = []
                while i + 3 <= L:
                    codon = s_nt[i : i + 3]
                    if codon in starts:
                        in_frame_starts.append(i)
                    elif codon in stops and in_frame_starts:
                        # Prefer upstream start with RBS or longest valid ORF (with ATG bonus)
                        best_s = in_frame_starts[0]
                        best_score = -1e9
                        for s_pos in in_frame_starts:
                            aa_len = (i - s_pos) // 3
                            if aa_len < min_aa:
                                break
                            up_rbs = s_nt[max(0, s_pos - 18) : max(0, s_pos - 3)]
                            rbs_bonus = 18.0 if _RE_RBS.search(up_rbs) else 0.0
                            atg_bonus = 8.0 if s_nt[s_pos : s_pos + 3] == "ATG" else 0.0
                            sc = float(aa_len) + rbs_bonus + atg_bonus
                            if sc > best_score:
                                best_score = sc
                                best_s = s_pos
                        aa_len = (i - best_s) // 3
                        if aa_len >= min_aa:
                            aa_seq = translate_table11(s_nt[best_s:i], cds_first_met=True)
                            if aa_seq and ("X" not in aa_seq or aa_seq.count("X") / max(1, len(aa_seq)) < 0.05):
                                if strand == +1:
                                    g_start = best_s + 1
                                    g_end = i + 3
                                else:
                                    g_start = L - (i + 3) + 1
                                    g_end = L - best_s
                                raw_candidates.append((
                                    best_score,
                                    GeneRecord(
                                        genome_id=genome_id,
                                        contig_id=cid,
                                        contig_length=L,
                                        gene_id="",
                                        start=g_start,
                                        end=g_end,
                                        strand=strand,
                                        sequence=aa_seq,
                                    ),
                                ))
                        in_frame_starts = []
                    i += 3

    selected: list[GeneRecord] = []
    by_contig: dict[str, list[tuple[float, GeneRecord]]] = {}
    for item in raw_candidates:
        by_contig.setdefault(item[1].contig_id, []).append(item)
    for cid, glist in by_contig.items():
        glist.sort(key=lambda r: (-r[0], -(r[1].end - r[1].start), r[1].start))
        kept: list[GeneRecord] = []
        for _sc, cand in glist:
            if any(min(cand.end, k.end) - max(cand.start, k.start) > 45 for k in kept):
                continue
            kept.append(cand)
        kept.sort(key=lambda r: (r.start, r.end))
        for idx, rec in enumerate(kept):
            selected.append(
                GeneRecord(
                    genome_id=rec.genome_id,
                    contig_id=rec.contig_id,
                    contig_length=rec.contig_length,
                    gene_id=f"{cid}_{idx + 1}",
                    start=rec.start,
                    end=rec.end,
                    strand=rec.strand,
                    sequence=rec.sequence,
                    locus_index=idx,
                )
            )
    return selected


def call_orfs_from_contigs(
    genome_id: str,
    contigs: dict[str, str],
    metagenome_mode: bool = True,
    prodigal_bin: str | None = None,
    orf_caller: str = "auto",
) -> list[GeneRecord]:
    total_bp = sum(len(s) for s in contigs.values())
    if total_bp < 90:
        return []
    if orf_caller not in ("auto", "builtin", "prodigal"):
        raise ValueError(f"Unsupported orf_caller {orf_caller!r}; choose auto, builtin, or prodigal")
    if orf_caller == "builtin":
        return _builtin_six_frame_orfs(genome_id, contigs)
    exe = prodigal_bin or shutil.which("prodigal")
    if exe is None:
        if orf_caller == "prodigal":
            raise ValueError("--orf-caller prodigal requested, but 'prodigal' executable is not on PATH")
        return _builtin_six_frame_orfs(genome_id, contigs)

    mode = "meta" if (metagenome_mode or total_bp < 20_000) else "single"
    with tempfile.TemporaryDirectory(prefix="sideroscope_orf_") as tmp:
        fna = Path(tmp) / "input.fna"
        faa = Path(tmp) / "orfs.faa"
        with fna.open("w", encoding="utf-8") as fh:
            for cid, seq in contigs.items():
                fh.write(f">{cid}\n{seq}\n")
        cmd = [exe, "-i", str(fna), "-a", str(faa), "-p", mode, "-q", "-o", "/dev/null"]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"prodigal failed (rc={proc.returncode}): {proc.stderr.strip()}")
        if not faa.exists() or faa.stat().st_size == 0:
            return []
        prots = parse_protein_fasta(faa)

    genes_by_contig: dict[str, list[GeneRecord]] = {}
    for pid, desc, seq in prots:
        parts = [p.strip() for p in desc.split("#")]
        cid = pid.rsplit("_", 1)[0]
        if len(parts) >= 4 and cid in contigs:
            start = int(parts[1])
            end = int(parts[2])
            strand = -1 if parts[3] == "-1" else +1
        else:
            cid = next(iter(contigs))
            start, end, strand = 1, len(seq) * 3, +1
        genes_by_contig.setdefault(cid, []).append(
            GeneRecord(
                genome_id=genome_id,
                contig_id=cid,
                contig_length=len(contigs[cid]),
                gene_id=pid,
                start=start,
                end=end,
                strand=strand,
                sequence=seq,
            )
        )
    ordered: list[GeneRecord] = []
    for cid, glist in genes_by_contig.items():
        glist.sort(key=lambda g: (g.start, g.end))
        for idx, g in enumerate(glist):
            g.locus_index = idx
            ordered.append(g)
    return ordered


def _parse_gbk_location(loc_str: str) -> tuple[int, int, int, list[tuple[int, int]]]:
    """Parse GenBank CDS location expression into (min_1based, max_1based, strand, segments)."""
    s = re.sub(r"\s+", "", loc_str)
    strand = -1 if "complement(" in s else +1
    segs: list[tuple[int, int]] = []
    for m in re.finditer(r"[<>]?(\d+)\.\.[<>]?(\d+)", s):
        a, b = int(m.group(1)), int(m.group(2))
        segs.append((min(a, b), max(a, b)))
    if not segs:
        single = re.findall(r"[<>]?(\d+)", s)
        if not single:
            raise ValueError(f"Malformed GenBank location: {loc_str}")
        v = int(single[0])
        segs = [(v, v)]
    return min(x[0] for x in segs), max(x[1] for x in segs), strand, segs


def _extract_gbk_cds_nt(nt_seq: str, segs: list[tuple[int, int]], strand: int) -> str:
    pieces = [nt_seq[max(0, a - 1) : min(len(nt_seq), b)] for a, b in segs]
    joined = "".join(pieces)
    return reverse_complement(joined) if strand < 0 else joined


def parse_genbank(genome_id: str, path: Path) -> tuple[dict[str, str], list[GeneRecord]]:
    """Zero-dependency multi-LOCUS GenBank (.gbk/.gbff) parser."""
    with _open_text(path) as handle:
        text = handle.read()
    if "LOCUS" not in text[:800]:
        raise ValueError("GenBank input missing LOCUS header")
    contigs: dict[str, str] = {}
    genes: list[GeneRecord] = []

    raw_records = re.split(r"(?m)^//\s*$", text)
    for block in raw_records:
        lines = block.splitlines()
        locus_line = next((ln for ln in lines if ln.startswith("LOCUS")), None)
        if locus_line is None:
            continue
        toks = locus_line.split()
        if len(toks) < 2:
            continue
        cid = toks[1].strip()
        declared_bp = 0
        for j in range(2, min(len(toks), 5)):
            if toks[j].isdigit():
                declared_bp = int(toks[j])
                break
        for ln in lines:
            if ln.startswith("VERSION") and len(ln.split()) >= 2:
                cid = ln.split()[1].strip()
                break

        # Extract ORIGIN nucleotide sequence if present
        nt_chunks: list[str] = []
        in_origin = False
        feat_lines: list[str] = []
        in_features = False
        for ln in lines:
            if ln.startswith("FEATURES"):
                in_features = True
                in_origin = False
                continue
            if ln.startswith("ORIGIN"):
                in_origin = True
                in_features = False
                continue
            if in_features:
                if ln and not ln[0].isspace():
                    in_features = False
                else:
                    feat_lines.append(ln)
            elif in_origin:
                nt_chunks.append(re.sub(r"[^A-Za-z]", "", ln))
        nt_seq = "".join(nt_chunks).upper()
        defined_nt = len(nt_seq) > 0 and set(nt_seq) <= VALID_NT and set(nt_seq) != {"N"}
        c_len = len(nt_seq) if len(nt_seq) > 0 else max(1, declared_bp)
        contigs[cid] = nt_seq if defined_nt else ("N" * c_len)

        # Parse FEATURES blocks
        features: list[tuple[str, str, list[str]]] = []
        cur_type = ""
        cur_loc = ""
        cur_quals: list[str] = []
        in_loc = False
        for ln in feat_lines:
            if len(ln) > 5 and ln[:5].strip() == "" and not ln[5].isspace():
                if cur_type:
                    features.append((cur_type, cur_loc, cur_quals))
                head = ln[5:].strip().split(None, 1)
                cur_type = head[0]
                cur_loc = head[1] if len(head) > 1 else ""
                cur_quals = []
                in_loc = True
            elif cur_type:
                body = ln[21:].strip() if len(ln) > 21 else ln.strip()
                if body.startswith("/"):
                    in_loc = False
                    cur_quals.append(body[1:])
                elif in_loc:
                    cur_loc += body
                elif cur_quals:
                    cur_quals[-1] += (" " if not cur_quals[-1].startswith("translation=") else "") + body
        if cur_type:
            features.append((cur_type, cur_loc, cur_quals))

        c_genes: list[GeneRecord] = []
        cds_idx = 0
        for ftype, floc, fquals in features:
            if ftype != "CDS":
                continue
            cds_idx += 1
            start, end, strand, segs = _parse_gbk_location(floc)
            qmap: dict[str, list[str]] = {}
            for q in fquals:
                if "=" in q:
                    k, v = q.split("=", 1)
                    v = v.strip()
                    if len(v) >= 2 and v[0] == '"' and v[-1] == '"':
                        v = v[1:-1]
                    qmap.setdefault(k.strip(), []).append(v)
                else:
                    qmap.setdefault(q.strip(), []).append("true")
            aa = ""
            if qmap.get("translation"):
                aa = re.sub(r"\s+", "", qmap["translation"][0]).rstrip("*").upper()
            elif defined_nt:
                aa = translate_table11(_extract_gbk_cds_nt(nt_seq, segs, strand), cds_first_met=True)
            if not aa:
                continue
            gid = (
                qmap.get("locus_tag", [None])[0]
                or qmap.get("protein_id", [None])[0]
                or qmap.get("gene", [None])[0]
                or f"{cid}_CDS{cds_idx}"
            )
            gname = qmap.get("gene", [""])[0]
            prod = qmap.get("product", [""])[0]
            c_genes.append(
                GeneRecord(
                    genome_id=genome_id,
                    contig_id=cid,
                    contig_length=max(c_len, end),
                    gene_id=str(gid),
                    start=start,
                    end=end,
                    strand=strand,
                    sequence=aa,
                    gene_name=str(gname),
                    product=str(prod),
                )
            )
        c_genes.sort(key=lambda g: (g.start, g.end))
        for idx, g in enumerate(c_genes):
            g.locus_index = idx
            genes.append(g)

    if not contigs:
        raise ValueError("No GenBank LOCUS records parsed")
    return contigs, genes


def _parse_gff3_attributes(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.split(";"):
        item = item.strip()
        if not item or "=" not in item:
            continue
        k, v = item.split("=", 1)
        out[k.strip()] = v.strip().strip('"')
    return out


def parse_proteins_with_gff_or_feature_table(
    genome_id: str,
    faa_path: Path,
    coord_path: Path,
    fna_path: Path | None = None,
) -> tuple[dict[str, str], list[GeneRecord]]:
    """Pair protein FASTA (.faa) with either GFF3 (.gff/.gff3) or NCBI RefSeq feature_table.txt."""
    contigs = parse_nucleotide_fasta(fna_path) if fna_path is not None else {}
    prots_list = parse_protein_fasta(faa_path)
    prots: dict[str, tuple[str, str]] = {}
    for pid, desc, seq in prots_list:
        prots[pid] = (desc, seq)
        if "|" in pid:
            for tok in pid.split("|"):
                if tok and tok not in prots:
                    prots[tok] = (desc, seq)

    with _open_text(coord_path) as fh:
        raw_text = fh.read()
    lines = [ln for ln in raw_text.splitlines() if ln.strip()]
    if not lines:
        raise ValueError(f"Empty coordinate file: {coord_path}")

    first_non_comment = next((ln for ln in lines if not ln.startswith("#")), "")
    is_refseq_table = any(ln.startswith("# feature\t") for ln in lines[:5])

    region_lengths: dict[str, int] = {cid: len(seq) for cid, seq in contigs.items()}
    for ln in lines:
        if ln.startswith("##sequence-region"):
            toks = ln.split()
            if len(toks) >= 4 and toks[3].isdigit():
                region_lengths[toks[1]] = max(region_lengths.get(toks[1], 0), int(toks[3]))

    by_contig: dict[str, list[GeneRecord]] = {}
    used_ids: set[str] = set()

    if is_refseq_table:
        reader = csv.DictReader(io.StringIO(raw_text), delimiter="\t")
        for row in reader:
            if row.get("# feature") != "CDS":
                continue
            p_acc = (row.get("product_accession") or "").strip()
            locus_tag = (row.get("locus_tag") or p_acc).strip()
            cid = (row.get("genomic_accession") or "").strip()
            if not cid or (contigs and cid not in contigs):
                continue
            key = p_acc if p_acc in prots else (locus_tag if locus_tag in prots else "")
            if not key:
                continue
            start, end = int(row["start"]), int(row["end"])
            strand = -1 if row.get("strand") == "-" else +1
            region_lengths[cid] = max(region_lengths.get(cid, 0), end)
            gid = locus_tag if locus_tag not in used_ids else f"{locus_tag}_{key}"
            used_ids.add(gid)
            by_contig.setdefault(cid, []).append(
                GeneRecord(
                    genome_id=genome_id,
                    contig_id=cid,
                    contig_length=0,
                    gene_id=gid,
                    start=start,
                    end=end,
                    strand=strand,
                    sequence=prots[key][1],
                    gene_name=(row.get("symbol") or "").strip(),
                    product=(row.get("name") or "").strip(),
                )
            )
    else:
        if "\t" not in first_non_comment:
            raise ValueError(f"Malformed GFF3/feature_table in {coord_path}")
        for ln in lines:
            if ln.startswith("##FASTA"):
                break
            if ln.startswith("#"):
                continue
            cols = ln.split("\t")
            if len(cols) < 9:
                continue
            cid, _src, ftype, s_str, e_str, _sc, st_str, _ph, attr_s = cols[:9]
            if ftype not in ("CDS", "polypeptide", "gene"):
                continue
            if ftype == "gene" and "\tCDS\t" in raw_text:
                continue
            start, end = int(s_str), int(e_str)
            if start <= 0 or end < start:
                raise ValueError(f"Invalid GFF coordinates {start}..{end} in {coord_path}")
            strand = -1 if st_str.strip() == "-" else +1
            attrs = _parse_gff3_attributes(attr_s)
            candidates = [
                attrs.get("protein_id", ""),
                attrs.get("ID", "").removeprefix("cds-").removeprefix("gene-"),
                attrs.get("ID", ""),
                attrs.get("locus_tag", ""),
                attrs.get("Name", ""),
                attrs.get("Parent", "").removeprefix("gene-"),
            ]
            matched_key = next((c for c in candidates if c and c in prots), "")
            if not matched_key:
                continue
            region_lengths[cid] = max(region_lengths.get(cid, 0), end)
            base_gid = attrs.get("locus_tag") or attrs.get("ID") or matched_key
            gid = base_gid if base_gid not in used_ids else f"{base_gid}_{len(used_ids) + 1}"
            used_ids.add(gid)
            by_contig.setdefault(cid, []).append(
                GeneRecord(
                    genome_id=genome_id,
                    contig_id=cid,
                    contig_length=0,
                    gene_id=gid,
                    start=start,
                    end=end,
                    strand=strand,
                    sequence=prots[matched_key][1],
                    gene_name=attrs.get("gene") or attrs.get("Name") or "",
                    product=attrs.get("product") or prots[matched_key][0],
                )
            )

    if not contigs:
        contigs = {cid: "N" * max(1, clen) for cid, clen in region_lengths.items()}
    genes: list[GeneRecord] = []
    for cid, glist in by_contig.items():
        clen = len(contigs.get(cid, "")) or region_lengths.get(cid, 0)
        glist.sort(key=lambda g: (g.start, g.end))
        for idx, g in enumerate(glist):
            g.contig_length = max(clen, g.end)
            g.locus_index = idx
            genes.append(g)
    return contigs, genes


def parse_refseq_proteins_with_feature_table(
    genome_id: str,
    fna_path: Path,
    faa_path: Path,
    feature_table_path: Path,
) -> tuple[dict[str, str], list[GeneRecord]]:
    """Backward-compatible wrapper linking _genomic.fna, _protein.faa, and _feature_table.txt."""
    return parse_proteins_with_gff_or_feature_table(genome_id, faa_path, feature_table_path, fna_path=fna_path)


def load_genome_input(
    genome_id: str,
    input_path: Path,
    gff_or_feature_table: Path | None = None,
    fna_for_proteins: Path | None = None,
    input_format: str = "auto",
    metagenome_mode: bool = True,
    completeness_override: float | None = None,
    fur_pwm_fwd: np.ndarray | None = None,
    orf_caller: str = "auto",
) -> tuple[AssemblyStats, list[GeneRecord]]:
    """Unified entry point returning (AssemblyStats, list[GeneRecord]) with strict error classification."""
    if not input_path.exists():
        return (
            AssemblyStats(genome_id, InputStatus.CORRUPT_INPUT, 0, 0, 0, 0, 0, 0.0, 0.0, notes="File does not exist"),
            [],
        )
    name_low = input_path.name.lower()
    fmt = input_format
    if fmt == "auto":
        if any(ext in name_low for ext in (".gbk", ".gbff", ".gb")):
            fmt = "genbank"
        elif any(ext in name_low for ext in (".faa", ".pep")):
            fmt = "protein"
        else:
            fmt = "nucleotide"

    contigs: dict[str, str] = {}
    try:
        if fmt == "genbank":
            contigs, genes = parse_genbank(genome_id, input_path)
            if fur_pwm_fwd is not None:
                for g in genes:
                    nt = contigs.get(g.contig_id, "")
                    if nt and set(nt) != {"N"}:
                        g.fur_box_score = score_upstream_fur_box(nt, g.start, g.end, g.strand, fur_pwm_fwd)
            stats = build_assembly_stats(genome_id, contigs, genes, completeness_override=completeness_override)
            return stats, genes

        if fmt == "protein":
            if gff_or_feature_table is not None:
                if not gff_or_feature_table.is_file():
                    raise ValueError(f"Coordinate file not found: {gff_or_feature_table}")
                contigs, genes = parse_proteins_with_gff_or_feature_table(
                    genome_id, input_path, gff_or_feature_table, fna_path=fna_for_proteins
                )
                if fur_pwm_fwd is not None and fna_for_proteins is not None:
                    for g in genes:
                        nt = contigs.get(g.contig_id, "")
                        if nt and set(nt) != {"N"}:
                            g.fur_box_score = score_upstream_fur_box(nt, g.start, g.end, g.strand, fur_pwm_fwd)
                stats = build_assembly_stats(genome_id, contigs, genes, completeness_override=completeness_override)
                return stats, genes

            prots = parse_protein_fasta(input_path)
            genes = [
                GeneRecord(
                    genome_id=genome_id,
                    contig_id=f"ISOLATED_{pid}",
                    contig_length=0,
                    gene_id=pid,
                    start=0,
                    end=0,
                    strand=+1,
                    sequence=seq,
                    product=desc,
                    locus_index=idx,
                    has_genomic_context=False,
                )
                for idx, (pid, desc, seq) in enumerate(prots)
            ]
            est_bp = sum(len(g.sequence) * 3 for g in genes)
            comp = (
                float(min(1.0, max(0.01, completeness_override)))
                if completeness_override is not None
                else (min(1.0, max(0.05, est_bp / 3_500_000.0)) if genes else 0.0)
            )
            stats = AssemblyStats(
                genome_id=genome_id,
                status=InputStatus.NO_EVALUABLE_CDS if not genes else InputStatus.VALIDATED_NEGATIVE,
                n_contigs=0,
                total_bp=est_bp,
                n50_bp=0,
                max_contig_bp=0,
                n_cds=len(genes),
                gc_fraction=0.0,
                estimated_completeness=round(comp, 4),
                notes="protein_only_no_genomic_context",
            )
            return stats, genes

        contigs = parse_nucleotide_fasta(input_path)
    except ValueError as exc:
        return (
            AssemblyStats(genome_id, InputStatus.CORRUPT_INPUT, 0, 0, 0, 0, 0, 0.0, 0.0, notes=str(exc)),
            [],
        )

    try:
        genes = call_orfs_from_contigs(
            genome_id, contigs, metagenome_mode=metagenome_mode, orf_caller=orf_caller
        )
        if fur_pwm_fwd is not None:
            for g in genes:
                nt = contigs.get(g.contig_id, "")
                if nt:
                    g.fur_box_score = score_upstream_fur_box(nt, g.start, g.end, g.strand, fur_pwm_fwd)
    except Exception as exc:
        return (
            AssemblyStats(
                genome_id, InputStatus.RUNTIME_ERROR, len(contigs),
                sum(len(s) for s in contigs.values()), 0, 0, 0, 0.0, 0.0, notes=str(exc),
            ),
            [],
        )

    stats = build_assembly_stats(genome_id, contigs, genes, completeness_override=completeness_override)
    return stats, genes
