"""d4z4call.window on the whole census (941 probe loci, 920 placed ends) from the published inputs, without BLAST
or NUCmer: every compared cell must equal the as-run tables of 2026-11-03b (tests/window_census.py, state
2026-11-03). Needs the project data trees; about one minute (reads d4z4.fa).
Run: python -m pytest tests/test_window_census.py -q"""
import os, subprocess, sys

import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
NEED = ["/home/mchiara/frg2/d4z4/workflow/results/elements/d4z4.fa",
        "/home/mchiara/frg2/d4z4_private/_stage_/labels_rebuild_2026-11-03b/labels_per_end_2026-11-03_impl1.tsv"]


@pytest.mark.skipif(not all(os.path.exists(p) for p in NEED), reason="project data trees not available")
def test_census_2026_11_03(tmp_path):
    out = tmp_path / "report.tsv"
    r = subprocess.run([sys.executable, os.path.join(HERE, "window_census.py"), "--state", "2026-11-03", "--out", str(out)],
                       capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    rep = pd.read_csv(out, sep="\t")
    assert rep.differing.sum() == 0, r.stdout[-3000:]
    assert r.returncode == 0
    for t in ("T1 locus markers", "T2 impl1 labels_per_end", "T3 Data S14"):
        assert (rep.target == t).any()
