"""Tests for the input validation of fastoma-check-input (check_input.py)."""
import logging

import pytest
from ete3 import Tree

from FastOMA import check_input as C
from conftest import TESTDATA_DIR
from roothog_helpers import rec

PROT = "MKVLAAGIVLLLAAGCSSHE"


def make_files(folder, names):
    folder.mkdir(exist_ok=True)
    for n in names:
        (folder / n).write_text(">p\nMKV\n")
    return str(folder)


class TestCheckProteomeFiles:
    def test_species_names(self, tmp_path):
        res = C.check_proteome_files(make_files(tmp_path / "p", ["A.fa", "B.fa", "Homo.sapiens.fa"]))
        assert sorted(res) == ["A", "B", "Homo.sapiens"]

    def test_needs_three_proteomes(self, tmp_path):
        assert C.check_proteome_files(make_files(tmp_path / "p", ["A.fa", "B.fa"])) is False

    def test_mixed_extensions_rejected(self, tmp_path):
        assert C.check_proteome_files(make_files(tmp_path / "p", ["A.fa", "B.fa", "C.fasta"])) is False

    def test_hidden_files_ignored(self, tmp_path):
        folder = make_files(tmp_path / "p", ["A.fa", "B.fa", "C.fa", "._A.fa", ".DS_Store"])
        assert sorted(C.check_proteome_files(folder)) == ["A", "B", "C"]


def write_fasta(path, recs):
    path.write_text("".join(f">{r.id}\n{r.seq}\n" for r in recs))


class TestCheckProteome:
    @staticmethod
    def check(tmp_path, recs, ext="fa"):
        write_fasta(tmp_path / f"A.{ext}", recs)
        return C.check_proteome(["A"], str(tmp_path))

    def test_ok(self, tmp_path):
        assert self.check(tmp_path, [rec(f"p{i}", PROT) for i in range(3)]) is True

    def test_fasta_extension(self, tmp_path):
        assert self.check(tmp_path, [rec(f"p{i}", PROT) for i in range(3)], ext="fasta") is True

    @pytest.mark.parametrize("recs", [
        pytest.param([rec("p", PROT)] * 3, id="duplicate-ids"),
        pytest.param([rec("x" * 61, PROT), rec("b", PROT), rec("c", PROT)], id="id-longer-than-60"),
        pytest.param([rec(f"p{i}", "ACGTACGTAC") for i in range(3)], id="dna"),
        pytest.param([rec(f"p{i}", "acgtacgtac") for i in range(3)], id="lowercase-dna"),
        pytest.param([rec("a", PROT), rec("b", PROT)], id="two-proteins"),
    ])
    def test_rejected(self, tmp_path, recs):
        assert self.check(tmp_path, recs) is False

    def test_empty_proteome_rejected(self, tmp_path):
        assert self.check(tmp_path, []) is False


class TestScanProteome:
    @staticmethod
    def scan(tmp_path, content):
        path = tmp_path / "A.fa"
        path.write_bytes(content)
        return C.scan_proteome(str(path))

    def test_wrapped_and_lowercase(self, tmp_path):
        # 8 residues each; M, K, V, L, E are amino-acid letters, A, C, G, T, N are not
        ids, n_res, n_aa = self.scan(tmp_path, b">p1 desc\nMKVL\nacgt\n>p2\nmkve\nNNNN\n")
        assert (ids, n_res, n_aa) == (["p1", "p2"], 16, 8)

    def test_crlf_blank_lines_and_spaces(self, tmp_path):
        ids, n_res, n_aa = self.scan(tmp_path, b">p1\r\nMK VL\r\n\r\n>p2\tdesc\r\nMKVL\r\n")
        assert (ids, n_res, n_aa) == (["p1", "p2"], 8, 8)

    def test_empty_header_and_text_before_first_header(self, tmp_path):
        ids, n_res, n_aa = self.scan(tmp_path, b"comment\n>\nMKVL\n")
        assert (ids, n_res, n_aa) == ([""], 4, 4)

    def test_empty_file(self, tmp_path):
        assert self.scan(tmp_path, b"") == ([], 0, 0)

    def test_same_as_seqio(self):
        from Bio import SeqIO
        from Bio.Data.IUPACData import extended_protein_letters
        folder = TESTDATA_DIR / "in_folder" / "proteome"
        for path in sorted(folder.glob("*.fa")):
            recs = list(SeqIO.parse(str(path), "fasta"))
            seq = "".join(str(r.seq).upper() for r in recs)
            aa = set(extended_protein_letters) - set("ACGTUN")
            assert C.scan_proteome(str(path)) == ([r.id for r in recs], len(seq), sum(c in aa for c in seq))


class TestCheckHogmapFiles:
    def test_species_names(self, tmp_path):
        folder = make_files(tmp_path / "h", ["A.fa.hogmap", "B.fasta.hogmap", "notes.txt"])
        assert sorted(C.check_hogmap_files(folder)) == ["A", "B"]

    def test_hidden_files_ignored(self, tmp_path):
        assert C.check_hogmap_files(make_files(tmp_path / "h", ["A.fa.hogmap", "._A.fa.hogmap"])) == ["A"]

    def test_dotted_species_name(self, tmp_path):
        assert C.check_hogmap_files(make_files(tmp_path / "h", ["Homo.sapiens.fa.hogmap"])) == ["Homo.sapiens"]


class TestSpeciesTreeChecks:
    def test_leaves_ok(self):
        assert C.check_speciestree_leaves(Tree("((A,B),C);"), ["A", "B"]) is True

    def test_leaves_missing_species(self):
        assert C.check_speciestree_leaves(Tree("((A,B),C);"), ["A", "D"]) is False

    def test_leaves_duplicated(self):
        assert C.check_speciestree_leaves(Tree("((A,B),A);"), ["A", "B"]) is False

    def test_internalnode_duplicates_reported(self, caplog):
        with caplog.at_level(logging.WARNING, logger="FastOMA"):
            C.check_speciestree_internalnode(Tree("((A,B)x,(C,D)x)r;", format=1))
        assert any("unique" in r.message for r in caplog.records)

    def test_internalnode_single_leaf(self):
        C.check_speciestree_internalnode(Tree("A;"))


class TestAddInternalNodePrune:
    @staticmethod
    def prune(tmp_path, nwk, species):
        out = tmp_path / "tree.nwk"
        C.add_internal_node_prune(Tree(nwk, format=1), species, str(out))
        return out.read_text().strip()

    @pytest.mark.parametrize("nwk, species, expected", [
        ("((A,B),(C,D));", "ABCD", "((A:1,B:1)internal_0:1,(C:1,D:1)internal_1:1)internal_2:0;"),
        ("((A,B)inner,(C,D)inner)root;", "ABCD", "((A:1,B:1)inner:1,(C:1,D:1)internal_0:1)root:0;"),
        ("((A,B)abc,(C,D)'a.bc')root;", "ABCD", "((A:1,B:1)abc:1,(C:1,D:1)abc_0:1)root:0;"),
        # names shorter than 3 characters are replaced
        ("((A,B)ab,(C,D)cd)root;", "ABC", "((A:1,B:1)internal_0:1,C:1)root:0;"),
    ])
    def test_rename_and_prune(self, tmp_path, nwk, species, expected):
        assert self.prune(tmp_path, nwk, list(species)) == expected

    def test_generated_names_do_not_take_existing_labels(self, tmp_path):
        # internal_0 is the supplied name of the (A,B,C) clade, visited after (A,B): the unnamed (A,B)
        # clade must get another name, and (A,B,C) must keep its label
        res = self.prune(tmp_path, "(((A,B),C)internal_0,D)root;", list("ABCD"))
        assert res == "(((A:1,B:1)internal_1:1,C:1)internal_0:1,D:1)root:0;"

    def test_cleaned_names_do_not_take_existing_labels(self, tmp_path):
        # 'a.bc' cleans to abc, which is the supplied name of a clade visited later
        res = self.prune(tmp_path, "((A,B)'a.bc',(C,D)abc)root;", list("ABCD"))
        assert res == "((A:1,B:1)abc_0:1,(C:1,D:1)abc:1)root:0;"

    def test_name_too_short_after_removing_special_chars(self, tmp_path):
        res = self.prune(tmp_path, "((A,B)'a.b',(C,D)cde)root;", list("ABCD"))
        assert res == "((A:1,B:1)internal_0:1,(C:1,D:1)cde:1)root:0;"

    def test_special_char_only_name(self, tmp_path):
        tree = Tree(self.prune(tmp_path, "((A,B)'!!!',(C,D)cde)root;", list("ABCD")), format=1)
        assert all(n.name for n in tree.traverse())

    def test_internal_node_named_like_leaf(self, tmp_path):
        res = self.prune(tmp_path, "((AQUAE,CHLTR)MYCGE,MYCGE)root;", ["AQUAE", "CHLTR", "MYCGE"])
        assert {n.name for n in Tree(res, format=1).get_leaves()} == {"AQUAE", "CHLTR", "MYCGE"}


def test_check_omamer_db(tmp_path):
    small = tmp_path / "small.h5"
    small.write_bytes(b"x" * 10)
    assert C.check_omamer_db(None) is True
    assert C.check_omamer_db(str(tmp_path / "missing.h5")) is False
    assert C.check_omamer_db(str(small)) is False
    assert C.check_omamer_db(str(TESTDATA_DIR / "test.h5")) is True


class TestCheckSplice:
    def test_ok(self):
        assert C.check_splice({"A": [["a1", "a2"], ["b1"]], "B": []}) is None

    def test_no_isoforms_exits(self):
        with pytest.raises(SystemExit):
            C.check_splice({"A": [["a1"], ["b1"]]})

    def test_single_gene_with_isoforms(self):
        assert C.check_splice({"A": [["a1", "a2"]]}) is None


class TestDenovo:
    """--denovo: neither an OMAmer db nor hogmaps are needed, but mmseqs is."""

    @staticmethod
    def run(tmp_path, *extra, path=None):
        import os
        import subprocess
        import sys
        env = dict(os.environ) if path is None else dict(os.environ, PATH=path)
        # check_input.py has no __main__ block, call the entry point
        cmd = [sys.executable, "-c", "from FastOMA.check_input import fastoma_check_input as m; m()", "--proteomes", str(TESTDATA_DIR / "in_folder" / "proteome"),
               "--species-tree", str(TESTDATA_DIR / "in_folder" / "species_tree.nwk"),
               "--out-tree", str(tmp_path / "checked.nwk"), "--omamer_db", str(tmp_path / "missing.h5"), *extra]
        return subprocess.run(cmd, capture_output=True, text=True, env=env)

    def test_missing_omamer_db_fails_without_denovo(self, tmp_path):
        res = self.run(tmp_path)
        assert res.returncode == 1 and "OMAmer db does not exist" in res.stderr + res.stdout

    @pytest.mark.tools("mmseqs")
    def test_missing_omamer_db_ok_with_denovo(self, tmp_path):
        res = self.run(tmp_path, "--denovo")
        assert res.returncode == 0, res.stderr

    @staticmethod
    def no_tools_path(tmp_path):
        """a PATH without any clusterer. The subprocess is started with the absolute path of the python
        interpreter, so it needs nothing on the PATH; the interpreter's own folder can't be used, as
        mmseqs and diamond are installed next to it in a conda env."""
        empty = tmp_path / "empty_bin"
        empty.mkdir()
        return str(empty)

    def test_denovo_needs_mmseqs(self, tmp_path):
        res = self.run(tmp_path, "--denovo", path=self.no_tools_path(tmp_path))
        assert res.returncode == 1 and "needs mmseqs" in res.stderr + res.stdout

    @pytest.mark.tools("diamond")
    def test_denovo_with_diamond(self, tmp_path):
        res = self.run(tmp_path, "--denovo", "--clusterer", "diamond-deepclust")
        assert res.returncode == 0, res.stderr

    def test_denovo_with_diamond_needs_diamond(self, tmp_path):
        res = self.run(tmp_path, "--denovo", "--clusterer", "diamond-cluster", path=self.no_tools_path(tmp_path))
        assert res.returncode == 1 and "needs diamond" in res.stderr + res.stdout

    def test_explicit_clusterer_needed_without_denovo(self, tmp_path):
        # the unmapped proteins and singletons would silently stay unclustered
        res = self.run(tmp_path, "--clusterer", "diamond-deepclust", path=self.no_tools_path(tmp_path))
        assert res.returncode == 1 and "needs diamond" in res.stderr + res.stdout

    def test_default_clusterer_optional_without_denovo(self, tmp_path):
        # without mmseqs the clustering of the unmapped proteins is skipped with a warning, as before;
        # the run fails here only because there is no OMAmer db
        res = self.run(tmp_path, path=self.no_tools_path(tmp_path))
        out = res.stderr + res.stdout
        assert "needs mmseqs" not in out and "OMAmer db does not exist" in out
