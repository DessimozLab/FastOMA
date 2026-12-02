"""Tests for the diamond cluster / deepclust wrapper (FastOMA/zoo/wrappers/clusterers/diamond.py)."""
import os
import stat

import pytest

from FastOMA.zoo.wrappers import WrapperError
from FastOMA.zoo.wrappers.clusterers import cluster_proteins, cluster_sequences_diamond, find_clusterer, find_diamond
from roothog_helpers import rec

SEQ_A = "MKVLAAGIVLLLAAGCSSHEWQRTYPLKDEFGHIKLMNPQRSTVWY"
SEQ_B = "MTTQAPTFLQQAQAAGLSPRVSVLVRRGDTRQALAAAREAGADYII"


def fake_diamond(tmp_path, script):
    """an executable 'diamond' shell script; the arguments of each call are appended to args.txt."""
    exe = tmp_path / "diamond"
    exe.write_text(f'#!/bin/sh\necho "$@" >> {tmp_path}/args.txt\n{script}\n')
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    return str(exe)


@pytest.mark.tools("diamond")
@pytest.mark.parametrize("workflow", ["cluster", "deepclust"])
def test_clusters_records_with_uniprot_ids(tmp_path, workflow):
    recs = [rec("sp|P1|A_HUMAN||HUMAN||1", SEQ_A), rec("sp|P1|A_MOUSE||MOUSE||2", SEQ_A),
            rec("tr|Q9|B_HUMAN||HUMAN||3", SEQ_B)]
    clusters = cluster_sequences_diamond(recs, workflow=workflow, threads=1, memory_limit="1G", tmp_dir=str(tmp_path))
    assert sorted(sorted(r.id for r in c) for c in clusters) == [
        ["sp|P1|A_HUMAN||HUMAN||1", "sp|P1|A_MOUSE||MOUSE||2"], ["tr|Q9|B_HUMAN||HUMAN||3"]]
    assert all(c[0] is r for c in clusters for r in recs if r.id == c[0].id)  # the records themselves
    assert os.listdir(tmp_path) == []  # temporary files removed


def test_representative_comes_first(tmp_path):
    # diamond writes the lines in member order, so a representative can come after its members
    exe = fake_diamond(tmp_path, 'printf "2\\t0\\n2\\t1\\n2\\t2\\n3\\t3\\n" > "$5"')
    recs = [rec(name, SEQ_A) for name in "abcd"]
    clusters = cluster_sequences_diamond(recs, executable=exe, tmp_dir=str(tmp_path))
    assert [[r.id for r in c] for c in clusters] == [["c", "a", "b"], ["d"]]


def test_no_records_does_not_run_diamond(tmp_path):
    assert cluster_sequences_diamond([], executable=fake_diamond(tmp_path, "exit 1")) == []
    assert not (tmp_path / "args.txt").exists()


def test_options_are_passed_only_when_set(tmp_path):
    # $5 is the output file: diamond <workflow> -d <fasta> -o <out> ...
    exe = fake_diamond(tmp_path, 'printf "0\\t0\\n0\\t1\\n" > "$5"')
    clusters = cluster_sequences_diamond([rec("a", SEQ_A), rec("b", SEQ_A)], workflow="deepclust", executable=exe,
                                         threads=3, coverage=0.5, memory_limit="2G", tmp_dir=str(tmp_path))
    assert [[r.id for r in c] for c in clusters] == [["a", "b"]]
    args = (tmp_path / "args.txt").read_text().split()
    assert args[0] == "deepclust" and args[1] == "-d" and args[3] == "-o"
    assert args[5:11] == ["--threads", "3", "--member-cover", "50", "-M", "2G"]
    assert args[11] == "--tmpdir" and len(args) == 13


@pytest.mark.parametrize("options, expected", [
    ({"cov_mode": "member", "coverage": 0.9}, ["--member-cover", "90"]),
    ({"cov_mode": "bidirectional", "coverage": 0.75}, ["--mutual-cover", "75"]),
    ({"cov_mode": "bidirectional"}, ["--mutual-cover", "80"]),   # needs a value: diamond's default coverage
    ({"min_seq_id": 0.255}, ["--id", "25.5"]),
    ({}, []),
])
def test_generic_options_are_translated(tmp_path, options, expected):
    exe = fake_diamond(tmp_path, 'printf "0\t0\n" > "$5"')
    cluster_sequences_diamond([rec("a", SEQ_A)], executable=exe, tmp_dir=str(tmp_path), **options)
    args = (tmp_path / "args.txt").read_text().split()
    assert args[5:-2] == expected and args[-2] == "--tmpdir"


def test_unknown_workflow(tmp_path):
    with pytest.raises(ValueError):
        cluster_sequences_diamond([rec("a", SEQ_A)], workflow="linclust")


@pytest.mark.parametrize("script, exit_code, message", [
    ("echo 'Error: no such file' >&2; exit 1", 1, "diamond cluster exited with code 1: Error: no such file"),
    ("kill -9 $$", 137, "terminated by signal 9"),
])
def test_failure_raises_with_exit_code(tmp_path, script, exit_code, message):
    with pytest.raises(WrapperError, match=message) as e:
        cluster_sequences_diamond([rec("a", SEQ_A)], executable=fake_diamond(tmp_path, script), tmp_dir=str(tmp_path))
    assert e.value.exit_code == exit_code


def test_find_diamond(tmp_path):
    assert find_diamond(str(tmp_path / "missing")) is None
    assert find_diamond(fake_diamond(tmp_path, "exit 1")) is None   # `diamond version` fails
    assert find_diamond(fake_diamond(tmp_path, "exit 0")) == str(tmp_path / "diamond")


def test_find_clusterer_rejects_unknown():
    with pytest.raises(ValueError):
        find_clusterer("blastclust")


def _dnak_and_fragment():
    from pathlib import Path
    seq, take = "", False
    for line in (Path(__file__).parent.parent / "testdata/in_folder/proteome/AQUAE.fa").read_text().splitlines():
        if line.startswith(">"):
            take = "DNAK_AQUAE" in line
        elif take:
            seq += line.strip()
    return [rec("full", seq), rec("frag", seq[:int(len(seq) * 0.6)])]


@pytest.mark.parametrize("clusterer", [
    pytest.param("mmseqs", marks=pytest.mark.tools("mmseqs")),
    pytest.param("diamond-cluster", marks=pytest.mark.tools("diamond")),
    pytest.param("diamond-deepclust", marks=pytest.mark.tools("diamond")),
])
@pytest.mark.parametrize("cov_mode, expected", [
    ("member", [["full", "frag"]]),                 # the 60% fragment is covered, the full protein represents it
    ("bidirectional", [["frag"], ["full"]]),        # the full protein is only covered to 60%
])
def test_cov_mode_means_the_same_for_all_clusterers(tmp_path, clusterer, cov_mode, expected):
    clusters = cluster_proteins(_dnak_and_fragment(), clusterer, threads=1, memory_limit="2G", coverage=0.8,
                                cov_mode=cov_mode, tmp_dir=str(tmp_path))
    assert sorted([r.id for r in c] for c in clusters) == expected


@pytest.mark.tools("diamond")
def test_min_seq_id_replaces_the_approx_id_cutoff_of_cluster(tmp_path):
    # a copy of DNAK_AQUAE with 37% identity: diamond cluster keeps it apart by its default approx-id
    # cutoff of 50%, unless min_seq_id (--id) is set lower; with a higher min_seq_id it stays apart
    import random
    rng = random.Random(1)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    seq = str(_dnak_and_fragment()[0].seq)
    mutated = "".join(c if rng.random() < 0.4 else rng.choice(aa.replace(c, "")) for c in seq)
    recs = [rec("orig", seq), rec("mut", mutated)]

    def n_clusters(**opt):
        return len(cluster_proteins(recs, "diamond-cluster", threads=1, memory_limit="1G", tmp_dir=str(tmp_path), **opt))
    assert n_clusters() == 2
    assert n_clusters(min_seq_id=0.2) == 1
    assert n_clusters(min_seq_id=0.6) == 2
