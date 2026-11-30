"""Tests for the diamond cluster / deepclust wrapper (FastOMA/zoo/wrappers/clusterers/diamond.py)."""
import os
import stat

import pytest

from FastOMA.zoo.wrappers import WrapperError
from FastOMA.zoo.wrappers.clusterers import cluster_sequences_diamond, find_clusterer, find_diamond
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


def test_no_records_does_not_run_diamond(tmp_path):
    assert cluster_sequences_diamond([], executable=fake_diamond(tmp_path, "exit 1")) == []
    assert not (tmp_path / "args.txt").exists()


def test_options_are_passed_only_when_set(tmp_path):
    # $5 is the output file: diamond <workflow> -d <fasta> -o <out> ...
    exe = fake_diamond(tmp_path, 'printf "0\\t0\\n0\\t1\\n" > "$5"')
    clusters = cluster_sequences_diamond([rec("a", SEQ_A), rec("b", SEQ_A)], workflow="deepclust", executable=exe,
                                         threads=3, member_cover=50, memory_limit="2G", tmp_dir=str(tmp_path))
    assert [[r.id for r in c] for c in clusters] == [["a", "b"]]
    args = (tmp_path / "args.txt").read_text().split()
    assert args[0] == "deepclust" and args[1] == "-d" and args[3] == "-o"
    assert args[5:11] == ["--threads", "3", "--member-cover", "50", "-M", "2G"]
    assert args[11] == "--tmpdir" and len(args) == 13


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
