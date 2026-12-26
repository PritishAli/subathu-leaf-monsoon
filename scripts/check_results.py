"""Compare the results with the numbers printed in the paper. Stops with an error if one differs."""
import json
import pandas as pd
from clamp import RESULTS

J = {n: json.loads((RESULTS / f"{n}.json").read_text(encoding="utf8")) for n in ("modern_test", "fossil_floras", "leaf_monsoon_score", "climate_models")}
T1, T3, T4 = (pd.read_csv(RESULTS / f, index_col=0) for f in ("table1_modern_skill.csv", "table3_models.csv", "table4_leaf_monsoon_score.csv"))
m, f, s, c = J.values()
size = s["leaf_size"]
checks = [("Modern test: R2 of temperature", T1.R2.iloc[0], 0.85, 2), ("Modern test: R2 of growing-season rain", T1.R2.iloc[1], .46, 2),
          ("Modern test: R2 of three wettest months", T1.R2.iloc[2], .26, 2), ("Modern test: R2 of three driest months", T1.R2.iloc[3], .28, 2),
          ("Modern test: R2 of the ratio", T1.R2.iloc[4], .04, 2), ("Typical error of the ratio (factor)", T1.typical_error.iloc[4], 2.6, 1),
          ("Fold difference that separates two floras", m["factor_pair"], 14, 0), ("Sites on the correct side of 5 (%)", m["correct_side_of_5_percent"], 58, 0),
          ("Commoner class (%)", m["commoner_class_percent"], 51, 0), ("Pairs 2- to 4-fold apart in the right order (%)", m["pair_order_percent"][1], 55, 0),
          ("R2, ten most similar sites", m["R2_ten_nearest"], .60, 2), ("R2, ten most similar sites, region left out", m["R2_ten_nearest_region_out"], -.43, 2),
          ("R2, humid sites, region left out, CLAMP", m["R2_humid_region_out_clamp"], .34, 2), ("R2, humid sites, region left out, ridge", m["R2_humid_region_out_ridge"], .45, 2)]
for v, x in (("MAT", 22.0), ("WMMT", 27.5), ("CMMT", 16.1), ("ratio", 3.8)):
    checks.append((f"Subathu {v}", f["subathu"][v], x, 1))
for v, x in (("GSP", 204), ("WET3", 91), ("DRY3", 24)):
    checks.append((f"Subathu {v} (cm)", f["subathu"][v], x, 0))
checks += [("Subathu ratio, low", f["subathu_ratio_low"], 3.3, 1), ("Subathu ratio, high", f["subathu_ratio_high"], 4.4, 1)]
checks += [(f"Uniform rerun, {n}", f["ratios_rerun"][n], x, 1) for n, x in (("Liuqu", 5.5), ("Gurha", 8.6), ("Tirap", 11.6))]
checks += [("Geometric mean, India", f["geometric_mean_india"], 6.5, 1), ("Geometric mean, Tibet and South China", f["geometric_mean_other"], 3.9, 1),
           ("Mann-Whitney p above 0.1", f["mann_whitney_p"] > .1, 1, 0),
           ("Humid sites placed correctly, all traits", s["all"]["correct"], 49, 0), ("Humid sites placed correctly, no tip or shape", s["no_tip_shape"]["correct"], 40, 0)]
for n, a, b in (("Kameng", 1.22, 1.15), ("Tirap", 1.03, .97), ("Gurha", .99, .75), ("Liuqu", .94, .67), ("Qiabulin", .72, .32), ("Subathu", .72, .31)):
    checks += [(f"Leaf monsoon score, {n}", T4["all"][n], a, 2), (f"Leaf monsoon score, {n}, no tip or shape", T4.no_tip_shape[n], b, 2)]
checks += [("Subathu, similar sites with ratio above 5", T4.ten_nearest_with_ratio_above_5["Subathu"], 5, 0),
           ("Small leaves at Subathu (%)", size["subathu_small"], 76, 0), ("Small leaves, humid monsoon Asia (%)", size["asia_small_mean"], 31, 0),
           ("Attenuate tips at Subathu (%)", size["subathu_attenuate"], 9, 0), ("Attenuate tips, humid monsoon Asia (%)", size["asia_attenuate_mean"], 69, 0)]
table3 = {"Nangwalbibra": (21.4, 2.7, 93, 106, 5, 42, 72, 28), "Subathu": (6.5, 3.8, 41, 108, 6, 27, 63, 42), "Gurha": (13.8, 2.8, 19, 157, 0, 62, 75, 33),
          "Changchang": (6.9, 12.4, 77, 40, 11, 3, 58, 68), "Youganwo": (7.2, 10.3, 72, 33, 10, 2, 60, 65), "Markam": (8.1, 3.3, 75, 3, 9, 0, 58, 77)}
cols = ["ratio_PI", "ratio_Eocene", "wet_PI", "wet_Eocene", "dry_PI", "dry_Eocene", "jjas_PI", "jjas_Eocene"]
checks += [(f"Table 3, {n}, {k}", T3[k][n], x, 1 if k.startswith("ratio") else 0) for n, row in table3.items() for k, x in zip(cols, row)]
checks += [("Models, rank correlation with today", c["rank_correlation"], .86, 2), ("Changes beyond leaf error", c["beyond_leaf_error"], 9, 0),
           ("Median ratio, Subathu at the equator", c["median_ratio_equator"], 2.6, 1), ("Median ratio, Subathu at 10N", c["median_ratio_10N"], 12.4, 1)]
bad = [k for k in checks if abs(k[1] - k[2]) > .5 * 10 ** -k[3] * 1.02]
for n, got, paper, _ in bad:
    print(f"DIFFERS  {n}: {got:.4g}, paper {paper}")
print(f"{len(checks) - len(bad)} of {len(checks)} numbers match the paper")
raise SystemExit(bool(bad))
