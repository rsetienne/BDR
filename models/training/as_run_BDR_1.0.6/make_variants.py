# Writes the lists of variants for the information analysis:  python make_variants.py <output folder> [maximum number of variants per list]
#   variants_families.tsv : the 10 families of numbers: leave one out, keep only one; three combined drops; three baselines with all 69 numbers (three seeds: how much
#                           the loss varies by chance between trainings)
#   variants_single.tsv   : every one of the 69 numbers: leave it out; size (logS) plus that number; logS alone; three baselines
# Columns (tab separated, with a header): name  kind  seed  cols   (cols = 0-based columns of the 69 numbers that the network gets)
import sys, os
out = sys.argv[1]; mx = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
NAMES = ["logS", "n_h", "n_i", "frac_h", "frac_i", "has_h", "has_i"] + ["sub_q%d" % q for q in (0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95)] + ["ltt%d" % i for i in range(1, 21)] \
      + ["term_q%d" % q for q in (10, 25, 50, 75, 90)] + ["term_mean", "term_sd"] + ["inter_q%d" % q for q in (10, 25, 50, 75, 90)] + ["inter_mean", "inter_sd"] \
      + ["hyb_age_q%d" % q for q in (0, 25, 50, 75, 100)] + ["hyb_age_mean"] + ["int_age_q%d" % q for q in (0, 50, 100)] + ["hpar_q%d" % q for q in (0, 50, 100)] + ["hpar_mean", "hchild_mean", "hchild_max", "hchild_sum"]
assert len(NAMES) == 69
FAM = {"size": list(range(0, 1)), "retcounts": list(range(1, 7)), "branching": list(range(7, 19)), "ltt": list(range(19, 39)), "term": list(range(39, 46)), "inter": list(range(46, 53)),
       "hybage": list(range(53, 59)), "intage": list(range(59, 62)), "hpar": list(range(62, 66)), "hchild": list(range(66, 69))}
assert sorted(sum(FAM.values(), [])) == list(range(69))
ALL = list(range(69))
drop = lambda *fs: [c for c in ALL if c not in sum([FAM[f] for f in fs], [])]
fmt = lambda cols: ",".join(map(str, cols))
fam = [("all_s1", "all", 1, ALL), ("all_s2", "all", 2, ALL), ("all_s3", "all", 3, ALL)]
fam += [("drop_" + f, "drop_family", 1, drop(f)) for f in FAM] + [("only_" + f, "only_family", 1, FAM[f]) for f in FAM]
fam += [("drop_timing", "drop_combo", 1, drop("branching", "ltt")), ("drop_branchlen", "drop_combo", 1, drop("term", "inter")),
        ("drop_allret", "drop_combo", 1, drop("retcounts", "hybage", "intage", "hpar", "hchild"))]
sing = [("all_s1", "all", 1, ALL), ("all_s2", "all", 2, ALL), ("all_s3", "all", 3, ALL), ("only_logS", "only_size", 1, [0])]
sing += [("drop_" + NAMES[j], "drop_number", 1, [c for c in ALL if c != j]) for j in range(69)] + [("size_plus_" + NAMES[j], "size_plus_number", 1, [0, j]) for j in range(1, 69)]
os.makedirs(out, exist_ok=True)
for fn, v in (("variants_families.tsv", fam), ("variants_single.tsv", sing)):
    v = v[:mx]; names = [x[0] for x in v]; assert len(set(names)) == len(names)
    with open(os.path.join(out, fn), "w") as f:
        f.write("name\tkind\tseed\tcols\n")
        for name, kind, seed, cols in v: f.write("%s\t%s\t%d\t%s\n" % (name, kind, seed, fmt(cols)))
    print(fn, len(v), "variants")
