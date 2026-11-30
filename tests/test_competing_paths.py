"""Choosing between confirmed paths at the same depth (issue #91, step 2).

Two confirmed paths that end at the same depth leave a sample `NA`. Since 2.6.0 the candidates
and their support are reported (step 1). `--competing-margin N` chooses the candidate with at
least N more derived canSNPs than every other one; the call is `review`, and the candidates stay
in the result files. The default 0 keeps the sample `NA`, so the option changes no call unless it
is set.

The tree of these tests forks early and each branch is four nodes long, so the candidates end at
the same depth and a branch can lose derived canSNPs to positions without data:

    root -- A.1 -- L.1 -- L.2 -- L.3 -- L.4
                 \\ R.1 -- R.2 -- R.3 -- R.4
                 \\ M.1 -- M.2 -- M.3 -- M.4   (only with three_branches=True)
"""

import json
import os
import sqlite3

import pytest

from test_typing_inputs import project, write, fake_alignment
from CanSNPer2.modules.NewickTree import NewickTree

BRANCHES = (
    ("L.1", "L.2", "L.3", "L.4"),
    ("R.1", "R.2", "R.3", "R.4"),
    ("M.1", "M.2", "M.3", "M.4"),
)


def branches(three_branches=False):
    return BRANCHES if three_branches else BRANCHES[:2]


def node_names(three_branches=False):
    names = ["A.1"]
    for branch in branches(three_branches):
        names.extend(branch)
    return names


def make_fork_db(path, three_branches=False):
    """root -> A.1 -> two or three branches of four canSNPs each"""
    import helpers

    path = str(path)
    if os.path.exists(path):
        os.remove(path)
    conn = sqlite3.connect(path)
    conn.executescript(
        helpers.SNP_ANNOTATION_TABLE
        + helpers.REFERENCES_TABLE
        + """
		CREATE TABLE nodes (id integer PRIMARY KEY, name text NOT NULL);
		CREATE TABLE tree (parent integer, child integer, rank_i integer, unique (parent, child, rank_i));
		INSERT INTO snp_references (id, genome, strain) VALUES (5, 'REF', 'ref strain');
		INSERT INTO nodes (id, name) VALUES (1, 'root');
		INSERT INTO tree (parent, child, rank_i) VALUES (1, 1, 1);
	"""
    )
    ids = {"root": 1}
    for number, name in enumerate(node_names(three_branches), start=2):
        ids[name] = number
        conn.execute("INSERT INTO nodes (id, name) VALUES (?, ?)", (number, name))
        conn.execute(
            "INSERT INTO snp_annotation (node_id, snp_id, sequence, sequence_position, ancestral_base,"
            " derived_base, reference, date, genome_i) VALUES (?, ?, 'chr1', ?, 'C', 'T', 'REF', '06/11/26', 5)",
            (number, name, number * 10),
        )
    edges = [("root", "A.1")]
    for branch in branches(three_branches):
        edges.append(("A.1", branch[0]))
        edges.extend(zip(branch, branch[1:]))
    for parent, child in edges:
        conn.execute("INSERT INTO tree (parent, child, rank_i) VALUES (?, ?, 1)", (ids[parent], ids[child]))
    conn.commit()
    conn.close()
    return path


def states(no_data=(), three_branches=False):
    """every canSNP of the tree derived, except the ones without data"""
    return {name: 1 for name in node_names(three_branches) if name not in set(no_data)}


def walk(tmp_path, no_data=(), three_branches=False, **kwargs):
    """the call of a sample with the given canSNPs lacking data, and the tree object"""
    db = make_fork_db(tmp_path / "fork.db", three_branches)
    tree = NewickTree(db, name="fork", outdir=str(tmp_path), min_required_hits=3, strictness=0.6, **kwargs)
    snps = states(no_data, three_branches)
    result, message, _dlist, _no_data = tree.draw_tree(snps, list(snps), save_tree=False)
    return result, message, tree


# 1. the default leaves the sample NA, as before


def test_without_the_option_competing_paths_leave_the_sample_not_called(tmp_path):
    result, message, tree = walk(tmp_path, no_data=["R.1"])
    assert result[2][0] is False, "no path is chosen"
    assert "compete at the same depth" in message
    assert [path["node"] for path in tree.competing] == ["L.4", "R.4"]
    assert tree.chosen is None


def test_the_margin_is_zero_by_default(tmp_path):
    db = make_fork_db(tmp_path / "fork.db")
    assert NewickTree(db, name="fork", outdir=str(tmp_path)).competing_margin == 0


# 2. a clear margin chooses the path with more derived canSNPs


def test_a_clear_margin_chooses_the_path_with_more_derived_cansnps(tmp_path):
    """R.1 has no data, so the path of R.4 rests on 4 derived canSNPs against the 5 of L.4"""
    result, message, _tree = walk(tmp_path, no_data=["R.1"], competing_margin=1)
    assert result[1] == "L.4"
    assert result[2] == (True, 5), "the support of the chosen path"
    assert result[3] == 5, "the canSNPs on the path"
    assert "L.4" in message and "R.4" in message
    assert "chose" in message.lower()


def test_the_candidates_are_still_reported_when_one_is_chosen(tmp_path):
    _result, _message, tree = walk(tmp_path, no_data=["R.1"], competing_margin=1)
    assert tree.competing == [
        {"node": "L.4", "found": 5, "expected": 5, "no_data": []},
        {"node": "R.4", "found": 4, "expected": 5, "no_data": ["R.1"]},
    ]
    assert tree.chosen == "L.4"


def test_the_chosen_path_keeps_its_own_positions_without_data(tmp_path):
    """L.2 has no data as well, so the chosen path is the one whose gap is reported"""
    result, _message, _tree = walk(tmp_path, no_data=["R.1", "R.2", "L.2"], competing_margin=1)
    assert result[1] == "L.4"
    assert result[2] == (True, 4) and result[3] == 5
    assert list(result[4]) == ["L.2"], "the canSNPs of the chosen path without data"
    assert result[5] == ["A.1", "L.1", "L.2", "L.3", "L.4"], "the chain of the chosen path"


# 3. a margin that is not clear enough leaves the sample NA


def test_a_margin_below_the_setting_leaves_the_sample_not_called(tmp_path):
    result, message, tree = walk(tmp_path, no_data=["R.1"], competing_margin=2)
    assert result[2][0] is False
    assert "compete at the same depth" in message
    assert tree.chosen is None
    assert len(tree.competing) == 2, "both candidates are reported"


def test_paths_with_the_same_support_are_left_not_called(tmp_path):
    """the case of one site that the scheme holds as two canSNPs (CanSNPer2-data #53): no margin
    separates the paths, whatever --competing-margin is set to"""
    result, message, tree = walk(tmp_path, competing_margin=1)
    assert result[2][0] is False
    assert "compete at the same depth" in message
    assert [path["found"] for path in tree.competing] == [5, 5]


def test_the_best_path_must_beat_every_other_candidate(tmp_path):
    """three candidates, with 5, 4 and 3 derived canSNPs: a margin of 1 chooses the best, and a
    margin of 2 does not, although the best beats the third by 2"""
    result, _message, tree = walk(
        tmp_path, no_data=["R.1", "M.1", "M.2"], three_branches=True, competing_margin=1
    )
    assert {path["node"]: path["found"] for path in tree.competing} == {"L.4": 5, "R.4": 4, "M.4": 3}
    assert result[1] == "L.4"
    result, _message, tree = walk(
        tmp_path, no_data=["R.1", "M.1", "M.2"], three_branches=True, competing_margin=2
    )
    assert result[2][0] is False
    assert len(tree.competing) == 3


# 4. the sample is a review, with the candidates in the result files


def typed(tmp_path, no_data=(), **kwargs):
    tmp_path.mkdir(parents=True, exist_ok=True)
    make_fork_db(tmp_path / "t.db")
    q = write(tmp_path / "x.fasta")
    obj, db = project(tmp_path, [q], min_required_hits=3, strictness=0.6, **kwargs)
    snps = states(no_data)
    fake_alignment(obj, list(snps), snps, q)
    obj.run(database=db)
    return obj


def comments(path):
    return [row.rstrip("\n") for row in open(path) if row.startswith("#")]


def test_a_chosen_path_is_a_review_with_the_rejected_candidate_in_the_reason(tmp_path):
    obj = typed(tmp_path, no_data=["R.1"], competing_margin=1)
    report = obj.sample_reports["x"]
    assert report["severity"] == "review"
    assert report["final"] == "L.4"
    reasons = " ".join(report["reasons"])
    assert "R.4" in reasons and "competing" in reasons.lower()
    assert "x" not in obj.not_typed and obj.typed["x"] == "L.4"


def test_the_result_file_of_a_chosen_path_names_the_candidates(tmp_path):
    obj = typed(tmp_path, no_data=["R.1"], competing_margin=1)
    notes = comments(os.path.join(obj.results_dir, "x_snps.txt"))
    assert "# Competing paths: L.4 found/expected: 5/5; R.4 found/expected: 4/5" in notes
    assert any(line.startswith("# Final SNP: L.4 ") for line in notes)
    assert "# SNP path: A.1;L.1;L.2;L.3;L.4" in notes


def test_the_settings_line_records_the_margin_only_when_it_is_set(tmp_path):
    obj = typed(tmp_path / "with", no_data=["R.1"], competing_margin=1)
    notes = comments(os.path.join(obj.results_dir, "x_snps.txt"))
    assert [line for line in notes if "competing_margin=1" in line]
    obj = typed(tmp_path / "without", no_data=["R.1"])
    notes = comments(os.path.join(obj.results_dir, "x_snps.txt"))
    assert not [line for line in notes if "competing_margin" in line]


def test_the_run_records_the_margin_in_the_summary_and_in_run_json(tmp_path):
    """the run header of snps_summary.txt names it when it is set, and run.json always gives it,
    so a result can be told from one made without the option"""
    obj = typed(tmp_path / "with", no_data=["R.1"], competing_margin=1, summary=True)
    header = [line.rstrip("\n") for line in open(os.path.join(obj.outdir, "snps_summary.txt"))]
    assert [line for line in header if "Typing settings:" in line and "competing_margin=1" in line]
    with open(os.path.join(obj.outdir, "run.json")) as handle:
        assert json.load(handle)["settings"]["competing_margin"] == 1
    obj = typed(tmp_path / "without", no_data=["R.1"], summary=True)
    header = [line.rstrip("\n") for line in open(os.path.join(obj.outdir, "snps_summary.txt"))]
    assert not [line for line in header if "competing_margin" in line]
    with open(os.path.join(obj.outdir, "run.json")) as handle:
        assert json.load(handle)["settings"]["competing_margin"] == 0


def test_a_chosen_result_is_not_reused_by_a_run_without_the_option(tmp_path):
    """the chosen call depends on the option, so the settings of the result file differ and the
    reuse check refuses the result instead of reporting a call the run would not make"""
    typed(tmp_path, no_data=["R.1"], competing_margin=1)
    obj = typed(tmp_path, no_data=["R.1"], keep_going=True)
    assert "x" not in obj.reused
    assert "different database or settings" in obj.not_typed["x"]


def test_the_sample_json_gives_the_chosen_call_and_the_candidates(tmp_path):
    obj = typed(tmp_path, no_data=["R.1"], competing_margin=1)
    with open(os.path.join(obj.results_dir, "x.json")) as handle:
        document = json.load(handle)
    assert document["final_snp"] == "L.4"
    assert document["status"] == "review"
    assert document["competing_paths"] == [
        {"node": "L.4", "support": {"found": 5, "expected": 5}, "path_no_data": []},
        {"node": "R.4", "support": {"found": 4, "expected": 5}, "path_no_data": ["R.1"]},
    ]
    assert document["settings"]["competing_margin"] == 1


# 5. the option is checked


@pytest.mark.parametrize("value", ["-1", "x", "1.5"])
def test_the_margin_must_be_a_whole_number_of_at_least_zero(value):
    from CanSNPer2.cli import build_parsers

    parser, _parsers = build_parsers()
    with pytest.raises(SystemExit):
        parser.parse_args(["type", "-d", "x.db", "--competing-margin", value, "q.fasta"])
