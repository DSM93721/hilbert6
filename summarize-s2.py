"""summarize-s2.py: print the verdict quantities of a qstage2-*.json file."""
import json, sys

for path in sys.argv[1:]:
    d = json.load(open(path, encoding="utf-8"))
    r = d["res"]
    print(f"=== {path} ===")
    print(f"  E0={r['E0']:.6e} g0={r['g0']:+.6e} lam_attr={r['lam_attr']:.6e} "
          f"tau_max={r['tau_max']:.4f}")
    print(f"  peak_E={r['peak_E']:.6e} peak_EG={r['peak_EG']:.6e} "
          f"peak_U={r['peak_U']} tau_half={r['tau_half']}")
    print(f"  tau_cross={r['tau_cross']} L1_cross={r['L1_cross']}")
    print(f"  final_rate={r['final_rate']:.6e} (2*lam_attr="
          f"{2.0*r['lam_attr']:.6e}, ratio {r['rate_vs_2lam']:.4f})")
    print(f"  max_hdrift={r['max_hdrift']:.2e} max_drift={r['max_drift']:.2e} "
          f"gates={r['gates']}")
    rec = d["rec"]
    print(f"  n_rec={len(rec)}")
    print(f"  {'tau':>9} {'E_rel':>9} {'E_G/E0':>9} {'g_fov':>10} {'quad/E0':>9} "
          f"{'Dir/E0':>9} {'R/E0':>9} {'WT/E0':>9} {'L1':>10} {'drift':>8}")
    for x in rec[::max(1, len(rec) // 26)]:
        print(f"  {x['tau']:9.4f} {x['E_rel']:9.4e} {x['E_G']/r['E0']:9.4e} "
              f"{x['g_fov']:+10.4e} {x['quad']/r['E0']:+9.3e} "
              f"{x['Dir']/r['E0']:+9.3e} {x['R']/r['E0']:+9.3e} "
              f"{x['WT']/r['E0']:+9.3e} {x['L1']:10.3e} {x['drift']:8.1e}")
