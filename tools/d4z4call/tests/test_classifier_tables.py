"""Check that the scoring path for NEW profiles reproduces every frozen reference call exactly.
Each of the 32k frozen unique profiles is scored as if it were new (score_new_profile) and compared
with the frozen two-pass call (two_pass_empirical_classifier/profile_calls.tsv)."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from d4z4call.classify import Classifier
bundle, tag = sys.argv[1], sys.argv[2]
t = time.time(); C = Classifier(bundle, tag); print(tag, "tables ready in", round(time.time() - t, 1), "s")
n = bad = 0; ex = []
for pid, x in C.profile_calls.items():
    ids = [int(v) for v in C.prof_markers_txt[pid].split(",") if v]
    y = C.score_new_profile(ids); n += 1
    keys = ["assigned_lineages", "lineage_assignment_size", "conditional_sublineage_assignments", "total_sublineage_candidates", "unique_hierarchical_call"]
    if any(str(y[k]) != str(x[k]) for k in keys):
        bad += 1
        if len(ex) < 5: ex.append((pid, {k: (x[k], y[k]) for k in keys if str(x[k]) != str(y[k])}))
print(tag, "profiles", n, "mismatching", bad)
for e in ex: print("  ", e)
