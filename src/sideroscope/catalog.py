"""Read-only searches of a versioned SideroDB SQLite file. No model imports."""
from contextlib import contextmanager
from pathlib import Path
import sqlite3
import unicodedata


def normalize(value):
    return " ".join(unicodedata.normalize("NFKC", value).casefold().split())


@contextmanager
def connect(path):
    db = sqlite3.connect(Path(path).resolve(strict=True).as_uri() + "?mode=ro", uri=True)
    try:
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA trusted_schema=OFF")
        db.execute("PRAGMA query_only=ON")
        if (db.execute("PRAGMA application_id").fetchone()[0] != 1396986418
                or db.execute("PRAGMA user_version").fetchone()[0] != 200):
            raise ValueError("Expected a SideroDB v2 database")
        yield db
    finally:
        db.close()


def search(db, term="", *, source=None, family=None, exact=False, limit=25):
    """Match an indexed name, word, family, formula, structure ID or InChIKey."""
    if not 1 <= limit <= 5000:
        raise ValueError("limit must be in 1..5000")
    where, params = [], []
    key = normalize(term)
    if key:
        if exact:
            where.append("c.compound_id IN (SELECT compound_id FROM lookup WHERE term=?)")
            params.append(key)
        else:
            where.append("c.compound_id IN (SELECT compound_id FROM lookup WHERE term>=? AND term<?)")
            params.extend([key, key + "\U0010ffff"])
    if source:
        if source not in ("S4", "S23", "SD"):
            raise ValueError("Unknown chemical source")
        where.append("c.compound_id IN (SELECT compound_id FROM entry WHERE source_id=?)")
        params.append(source)
    if family:
        if not db.execute("SELECT 1 FROM family WHERE family=?", (family,)).fetchone():
            raise ValueError("Unknown family. List available names with --families")
        where.append("c.compound_id IN (SELECT compound_id FROM family_match WHERE family=?)")
        params.append(family)
    query = ("SELECT compound_id,preferred_name,preferred_source,molecular_formula,average_mass,"
             "preferred_ligand,preferred_route,graph_size,unspecified_stereo,n_reports,n_products,inchikey "
             "FROM compound c WHERE " + (" AND ".join(where) or "1")
             + " ORDER BY preferred_name COLLATE NOCASE,compound_id LIMIT ?")
    return [dict(r) for r in db.execute(query, [*params, limit])]


def details(db, compound_id):
    """Separate literal report links, product matches and lexical family mentions."""
    row = db.execute("SELECT * FROM compound WHERE compound_id=?", (compound_id,)).fetchone()
    if row is None:
        raise ValueError("No such structure ID")
    queries = {
        "entries": "SELECT entry_id,name,source_id,original_id,row_no,ligand,route,other_names,stated_reports,"
                   "observed_reports,report_count_agrees,same_name_keys FROM entry WHERE compound_id=?",
        "reports": "SELECT report_id,name,species_verbatim,species_taxonomic,taxonomy_id,citation,name_equal "
                   "FROM occurrence_detail WHERE compound_id=?",
        "exact_products": "SELECT product_id,name FROM product_link WHERE compound_id=? AND match_type='exact'",
        "family_mentions": "SELECT DISTINCT family,term,field,strength FROM crosswalk JOIN entry USING(entry_id) "
                           "WHERE compound_id=?",
        "related_graph": "SELECT compound_id,preferred_name FROM compound WHERE connectivity_id="
                         "(SELECT connectivity_id FROM compound WHERE compound_id=?)",
    }
    return {"compound": dict(row), **{
        k: [dict(r) for r in db.execute(q, (compound_id,))] for k, q in queries.items()
    }}
