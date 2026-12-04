"""Lineage and sub-lineage calls, applying the frozen two-pass naive Bayes classifier as is.

Source scripts (d4z4 tree, workflow/scripts): 27_prepare_core_partition.py (core signature),
72_empirical_ambiguous_lineage_test.py (first pass), 79_classify_sublineages_empirical_nb.py
(second pass), 80_combine_two_pass_calls.py (combination), 115_project_human_phase0_classification.py
(phase-0 fields, presence-only projection outside the core). The scoring functions below are copied
from those scripts; the only addition is that a profile absent from the frozen reference is scored
with the frozen full model and the frozen cross-validated null tails, i.e. exactly as a reference
profile is scored.

An element enters the core classifier when its D4Z4refLast hit spans the core
(ref_start <= 646 and ref_end >= 3303); its signature is the set of retained core markers
(markers.tsv) inside 646-3303. A signature found among the frozen unique profiles takes that
profile's frozen call verbatim; a new signature is scored.
"""
import bisect, csv, gzip, math, os, pickle
from collections import Counter, defaultdict

CORE_START, CORE_END, FOLDS, ALPHA, FLOOR = 646, 3303, 5, 0.05, 0.001


def read(p):
    with open(p) as h:
        return list(csv.DictReader(h, delimiter="\t"))


# ------------------------------------------------------------ copied from script 72
def model_scores(states, weights, labels, classes, features, floor):
    totals = Counter(); counts = {c: Counter() for c in classes}
    for i, c in enumerate(labels):
        if c is not None:
            totals[c] += weights[i]; counts[c].update({m: weights[i] for m in states[i]})
    base = {}; delta = {}
    for c in classes:
        b = 0.; d = {}
        for m in features:
            p = min(1 - floor, max(floor, counts[c][m] / totals[c])); q = math.log1p(-p); b += q; d[m] = math.log(p) - q
        base[c] = b; delta[c] = d
    return [[base[c] + sum(delta[c][m] for m in s) for c in classes] for s in states], base, delta


def holm(pvals, alpha):
    rejected = set(); ordered = sorted(pvals.items(), key=lambda x: (x[1], x[0])); m = len(ordered)
    for i, (candidate, p) in enumerate(ordered):
        if p <= alpha / (m - i): rejected.add(candidate)
        else: break
    return rejected


def _tails(null):
    tails = {}
    for key, values in null.items():
        values.sort(); xs = [v for v, w in values]; suffix = [0] * (len(values) + 1)
        for i in range(len(values) - 1, -1, -1): suffix[i] = suffix[i + 1] + values[i][1]
        tails[key] = (xs, suffix)
    return tails


def _folds(labels, weights, classes):
    folds = [None] * len(labels)
    for c in classes:
        ids = sorted((i for i, x in enumerate(labels) if x == c), key=lambda i: (-weights[i], i)); load = [0] * FOLDS
        for i in ids:
            f = min(range(FOLDS), key=lambda x: (load[x], x)); folds[i] = f; load[f] += weights[i]
    return folds


# ------------------------------------------------------------ copied from script 79
def sub_scores(vectors, weights, labels, classes, nfeatures, floor):
    total = Counter(); count = {c: Counter() for c in classes}
    for v, w, c in zip(vectors, weights, labels):
        if c is not None: total[c] += w; count[c].update({x: w for x in v})
    base = {}; delta = {}
    for c in classes:
        b = 0.; d = {}
        for x in range(nfeatures):
            p = min(1 - floor, max(floor, count[c][x] / total[c])); q = math.log1p(-p); b += q; d[x] = math.log(p) - q
        base[c] = b; delta[c] = d
    return [[base[c] + sum(delta[c][x] for x in v) for c in classes] for v in vectors], base, delta


class Classifier:
    """Frozen reference `ref` (bundle directory lineage_<tag>) over the shared core marker set."""

    def __init__(self, bundle, tag):
        self.root = os.path.join(bundle, f"lineage_{tag}")
        core = os.path.join(bundle, "core_646_3303")
        self.tag = tag
        mk = read(os.path.join(core, "markers.tsv"))
        self.marker_index = {r["marker"]: int(r["marker_index"]) for r in mk}
        self.position = {int(r["marker_index"]): int(r["position"]) for r in mk}
        self.posid = {p: i for i, p in enumerate(sorted(set(self.position.values())))}
        prof = read(os.path.join(core, "unique_profiles.tsv"))
        self.prof_markers_txt = [r["marker_indices"] for r in prof]
        self.weights = [int(r["weight"]) for r in prof]
        self.sig_to_profile = {tuple(sorted(int(x) for x in t.split(",") if x)): i for i, t in enumerate(self.prof_markers_txt)}
        self.macros = [r["macro_lineage"] for r in read(os.path.join(self.root, "macro_reference.tsv"))]
        self.profile_calls = {int(r["profile_id"]): r for r in read(os.path.join(self.root, "two_pass_empirical_classifier", "profile_calls.tsv"))}
        self.nomen = read(os.path.join(self.root, "sublineage_nomenclature.tsv"))
        cache = os.path.join(self.root, "classifier_tables.pkl.gz")
        if os.path.exists(cache):
            with gzip.open(cache, "rb") as fh:
                self.T = pickle.load(fh)
        else:
            self.T = self._build_tables()
            with gzip.open(cache, "wb") as fh:
                pickle.dump(self.T, fh)

    # -------------------------------------------------------------- frozen tables
    def _build_tables(self):
        feats = {int(r["marker_index"]) for r in read(os.path.join(self.root, "lineage_marker_frequencies", "marker_frequencies.tsv")) if r["retained"] == "1"}
        states = [frozenset(int(x) for x in t.split(",") if x and int(x) in feats) for t in self.prof_markers_txt]
        labels = [None] * len(states)
        for r in read(os.path.join(self.root, "profile_reference_labels.tsv")):
            labels[int(r["profile_id"])] = r["macro_lineage"]
        classes = self.macros; ci = {c: i for i, c in enumerate(classes)}
        folds = _folds(labels, self.weights, classes)
        full, base, delta = model_scores(states, self.weights, labels, classes, feats, FLOOR)
        null = defaultdict(list)
        for f in range(FOLDS):
            train = [labels[i] if folds[i] != f else None for i in range(len(states))]
            held, _, _ = model_scores(states, self.weights, train, classes, feats, FLOOR)
            for i, c in enumerate(labels):
                if folds[i] != f: continue
                b = ci[c]
                for x, other in enumerate(classes):
                    if x != b: null[(c, other)].append((held[i][x] - held[i][b], self.weights[i]))
        first = dict(features=feats, classes=classes, base=base, delta=delta, tails=_tails(null), full_ref=full)
        subs = {}
        for L in sorted(os.listdir(os.path.join(self.root, "sublineage_models"))):
            subs[L] = self._build_sub(L)
        return dict(first=first, subs=subs)

    def _sub_features(self, L):
        root = os.path.join(self.root, "sublineage_models", L)
        features = []
        for r in read(os.path.join(root, "markers.tsv")):
            st = () if r["state_marker_indices"] == "REF" else tuple(sorted(int(x) for x in r["state_marker_indices"].split(",")))
            features.append((int(r["marker_id"]), int(r["position_id"]), st))
        return features

    def _vector(self, markers_txt_or_ids, features):
        fid = {(p, s): i for i, (_, p, s) in enumerate(features)}
        d = defaultdict(list)
        for x in markers_txt_or_ids:
            d[self.posid[self.position[int(x)]]].append(int(x))
        st = {p: tuple(sorted(v)) for p, v in d.items()}
        return tuple(fid[(p, s)] for _, p, s in features if st.get(p, ()) == s)

    def _build_sub(self, L):
        root = os.path.join(self.root, "sublineage_models", L)
        name = {(r["lineage"], r["local_group"]): r["sublineage"] for r in self.nomen}
        classes = [r["sublineage"] for r in self.nomen if r["lineage"] == L]
        features = self._sub_features(L)
        vectors = [self._vector([x for x in t.split(",") if x], features) for t in self.prof_markers_txt]
        labels = [None] * len(vectors)
        for r in read(os.path.join(root, "profile_groups.tsv")):
            labels[int(r["profile_id"])] = name[(L, r["group"])]
        folds = _folds(labels, self.weights, classes)
        full, base, delta = sub_scores(vectors, self.weights, labels, classes, len(features), FLOOR)
        null = defaultdict(list)
        for f in range(FOLDS):
            train = [x if folds[i] != f else None for i, x in enumerate(labels)]
            held, _, _ = sub_scores(vectors, self.weights, train, classes, len(features), FLOOR)
            for i, c in enumerate(labels):
                if c is None or folds[i] != f: continue
                k = classes.index(c)
                for j, other in enumerate(classes):
                    if j != k: null[(c, other)].append((held[i][j] - held[i][k], self.weights[i]))
        return dict(classes=classes, features=features, base=base, delta=delta, tails=_tails(null), full_ref=full, nfeatures=len(features))

    # -------------------------------------------------------------- scoring
    def first_pass(self, score):
        F = self.T["first"]; classes = F["classes"]; ci = {c: i for i, c in enumerate(classes)}

        def pvalue(null_lineage, top, observed):
            xs, suffix = F["tails"][(null_lineage, top)]; i = bisect.bisect_left(xs, observed); return (suffix[i] + 1) / (suffix[0] + 1)
        order = sorted(range(len(classes)), key=lambda x: (-score[x], classes[x])); top = classes[order[0]]
        pv = {b: pvalue(b, top, score[ci[top]] - score[ci[b]]) for b in classes if b != top}
        reject = holm(pv, ALPHA)
        return [c for c in classes if c not in reject], top

    def second_pass(self, L, score):
        S = self.T["subs"][L]; classes = S["classes"]; ci = {c: i for i, c in enumerate(classes)}

        def pval(b, top, delta):
            x, s = S["tails"].get((b, top), ([], []))
            if not x: return 1.
            i = bisect.bisect_left(x, delta); return (s[i] + 1) / (s[0] + 1)
        order = sorted(range(len(classes)), key=lambda j: (-score[j], classes[j])); top = classes[order[0]]
        pv = {b: pval(b, top, score[ci[top]] - score[ci[b]]) for b in classes if b != top}
        reject = holm(pv, ALPHA)
        return [c for c in classes if c not in reject]

    def score_new_profile(self, marker_ids):
        """Two-pass call for a signature absent from the frozen reference (scripts 72, 79, 80)."""
        F = self.T["first"]
        s = frozenset(m for m in marker_ids if m in F["features"])
        score = [F["base"][c] + sum(F["delta"][c][m] for m in s) for c in F["classes"]]
        kept, _ = self.first_pass(score)
        pieces, total = [], 0
        for m in kept:
            S = self.T["subs"].get(m)
            if S is None:
                pieces.append(f"{m}:UNRESOLVED"); total += 1; continue
            v = self._vector(marker_ids, S["features"])
            sc = [S["base"][c] + sum(S["delta"][c][x] for x in v) for c in S["classes"]]
            keep = self.second_pass(m, sc)
            pieces.append(f"{m}:{','.join(keep)}"); total += len(keep)
        return dict(assigned_lineages=",".join(kept), lineage_assignment_size=str(len(kept)),
                    conditional_sublineage_assignments=";".join(pieces), total_sublineage_candidates=str(total),
                    unique_hierarchical_call=str(int(len(kept) == 1 and total == 1)))

    # -------------------------------------------------------------- per element
    def core_signature(self, variant_list):
        ids = set()
        for t in filter(None, variant_list.split(",")):
            try:
                pos = int(t.split("_", 1)[0])
            except ValueError:
                continue
            if CORE_START <= pos <= CORE_END and t in self.marker_index:
                ids.add(self.marker_index[t])
        return tuple(sorted(ids))

    def presence_models(self):
        """Weighted marker frequencies for the presence-only projection of script 115."""
        if hasattr(self, "_pm"):
            return self._pm
        feats = {int(r["marker_index"]) for r in read(os.path.join(self.root, "lineage_marker_frequencies", "marker_frequencies.tsv")) if r["retained"] == "1"}
        profile_markers = [frozenset(int(x) for x in t.split(",") if x) for t in self.prof_markers_txt]
        macro_labels = [None] * len(profile_markers)
        for r in read(os.path.join(self.root, "profile_reference_labels.tsv")):
            macro_labels[int(r["profile_id"])] = r["macro_lineage"]

        def wf(profiles, weights, labels, classes, features):
            total = Counter(); counts = {c: Counter() for c in classes}
            for markers, weight, label in zip(profiles, weights, labels):
                if label is None: continue
                total[label] += weight; counts[label].update({x: weight for x in markers if x in features})
            return {c: {x: min(1 - FLOOR, max(FLOOR, counts[c][x] / total[c])) for x in features} for c in classes}
        macro_probs = wf(profile_markers, self.weights, macro_labels, self.macros, feats)
        tw = sum(self.weights)
        background = {x: min(1 - FLOOR, max(FLOOR, sum(w for m, w in zip(profile_markers, self.weights) if x in m) / tw)) for x in feats}
        subs_by_macro = defaultdict(list)
        for r in self.nomen:
            subs_by_macro[r["lineage"]].append(r["sublineage"])
        name = {(r["lineage"], r["local_group"]): r["sublineage"] for r in self.nomen}
        local = {}
        for macro, subs in subs_by_macro.items():
            root = os.path.join(self.root, "sublineage_models", macro)
            lm = {int(r["state_marker_indices"]) for r in read(os.path.join(root, "markers.tsv")) if r["state_marker_indices"] != "REF"}
            labels = [None] * len(profile_markers)
            for r in read(os.path.join(root, "profile_groups.tsv")):
                labels[int(r["profile_id"])] = name[(macro, r["group"])]
            idx = [i for i, l in enumerate(macro_labels) if l == macro]
            pp = [profile_markers[i] for i in idx]; pw = [self.weights[i] for i in idx]; pl = [labels[i] for i in idx]
            probs = wf(pp, pw, pl, subs, lm)
            lw = sum(pw); lc = Counter()
            for mk, w in zip(pp, pw):
                lc.update({x: w for x in mk if x in lm})
            local[macro] = (subs, probs, {x: min(1 - FLOOR, max(FLOOR, lc[x] / lw)) for x in lm})
        self._pm = (macro_probs, background, local)
        return self._pm

    @staticmethod
    def _projection(markers, classes, probabilities, global_frequency):
        observed = sorted(set(markers) & set(global_frequency))
        if not observed:
            return "NA", "NA", 0, "NA"
        score = {c: sum(math.log(probabilities[c][x] / global_frequency[x]) for x in observed) for c in classes}
        ranked = sorted(classes, key=lambda c: (-score[c], c))
        margin = score[ranked[0]] - score[ranked[1]] if len(ranked) > 1 else float("nan")
        return ranked[0], ranked[1] if len(ranked) > 1 else "NA", len(observed), margin

    def classify(self, elements):
        """elements: iterable of dicts with element_id, ref_start, ref_end, variant_list.
        Returns one dict per element with the phase-0 fields of script 115 plus `profile_status`."""
        out = []
        for e in elements:
            core = int(e["ref_start"]) <= CORE_START and int(e["ref_end"]) >= CORE_END
            if core:
                sig = self.core_signature(e["variant_list"])
                pid = self.sig_to_profile.get(sig)
                if pid is not None and pid in self.profile_calls:
                    x = self.profile_calls[pid]; status = f"frozen_profile_{pid}"
                else:
                    x = self.score_new_profile(list(sig)); status = "new_profile_scored"
                a = x["conditional_sublineage_assignments"]; u = str(x["unique_hierarchical_call"])
                sub = a.split(":", 1)[1] if u == "1" and ":" in a else "NA"
                out.append(dict(element_id=e["element_id"], lineage=x["assigned_lineages"], lineage_assignment_size=x["lineage_assignment_size"],
                                conditional_sublineage_assignments=a, sublineage=sub, unique_hierarchical_call=u,
                                classification_basis="frozen_empirical_two_pass_core", profile_status=status))
                continue
            macro_probs, background, local = self.presence_models()
            markers = [self.marker_index[t] for t in e["variant_list"].split(",") if t in self.marker_index]
            macro, second, observed, margin = self._projection(markers, self.macros, macro_probs, background)
            if macro == "NA":
                out.append(dict(element_id=e["element_id"], lineage="NA", lineage_assignment_size="NA", conditional_sublineage_assignments="NA",
                                sublineage="NA", unique_hierarchical_call="0", classification_basis="outside_core_no_informative_marker",
                                profile_status="outside_core"))
                continue
            subs, probs, lbg = local[macro]
            sub, _, _, _ = self._projection(markers, subs, probs, lbg)
            out.append(dict(element_id=e["element_id"], lineage=macro, lineage_assignment_size="1",
                            conditional_sublineage_assignments=f"{macro}:{sub}" if sub != "NA" else f"{macro}:UNRESOLVED",
                            sublineage=sub, unique_hierarchical_call="1" if sub != "NA" else "0",
                            classification_basis="outside_core_presence_only_projection_unvalidated", profile_status="outside_core"))
        return out
