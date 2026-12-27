"""
rotifer.db.local.ete3 reads the NCBI Taxonomy database that the ETE
toolkit builds. The database here is built by ete3 itself from a small
taxdump, so the tests cover the build as well as the queries.
"""

import functools
import io
import tarfile

import pytest

# No importorskip: it would also skip when ete3 is installed but fails to
# import, which is the bug these tests guard against (#186).
from rotifer.db.local import ete3

# taxid, parent, rank, name: the names and ranks NCBI uses for this lineage
TAXA = [
    (1, 1, "no rank", "root"),
    (131567, 1, "cellular root", "cellular organisms"),
    (2, 131567, "domain", "Bacteria"),
    (1224, 2, "phylum", "Pseudomonadota"),
    (561, 1224, "genus", "Escherichia"),
    (562, 561, "species", "Escherichia coli"),
]
# Old taxid, taxid that replaced it
MERGED = [(99, 562)]


def write_taxdump(path):
    """Write the three tables ete3 reads, in the format of taxdump.tar.gz."""
    tables = {
        "names.dmp": [(taxid, name, "", "scientific name") for taxid, _, _, name in TAXA],
        "nodes.dmp": [(taxid, parent, rank) for taxid, parent, rank, _ in TAXA],
        "merged.dmp": MERGED,
    }
    with tarfile.open(path, "w:gz") as tar:
        for name, rows in tables.items():
            text = "".join("\t|\t".join(map(str, row)) + "\t|\n" for row in rows).encode()
            member = tarfile.TarInfo(name)
            member.size = len(text)
            tar.addfile(member, io.BytesIO(text))


@pytest.fixture
def cursor(tmp_path, monkeypatch):
    """A TaxonomyCursor on a database built in tmp_path."""
    monkeypatch.chdir(tmp_path)  # ete3 writes its temporary tables here
    write_taxdump(tmp_path / "taxdump.tar.gz")
    database = functools.partial(
        ete3.NCBITaxa,
        dbfile=str(tmp_path / "taxa.sqlite"),
        taxdump_file=str(tmp_path / "taxdump.tar.gz"),
    )
    monkeypatch.setattr(ete3, "NCBITaxa", database)
    cursor = ete3.TaxonomyCursor()
    yield cursor
    cursor.ete3.db.close()


def test_fetchall_returns_the_classification_of_a_taxon(cursor):
    table = cursor.fetchall([562])
    assert table.columns.tolist() == cursor.taxcols
    row = table.iloc[0]
    assert (row.taxid, row.organism, row.superkingdom) == ("562", "Escherichia coli", "Bacteria")
    assert row.classification == "Bacteria; Pseudomonadota; Escherichia; Escherichia coli"


def test_a_merged_taxid_is_replaced_by_the_current_one(cursor):
    row = cursor.fetchall([99]).iloc[0]
    assert (row.taxid, row.alternative_taxids) == ("562", "99")


def test_an_unknown_taxid_is_registered_as_missing(cursor):
    assert cursor.fetchall([562, 999999999]).taxid.tolist() == ["562"]
    assert "999999999" in cursor.missing_ids()
