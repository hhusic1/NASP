"""Crta grafike iz CSV fajlova koje pravi build/benchmark.

Upotreba:  python3 scripts/plot.py results plots
"""
import csv
import os
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# Fiksan redoslijed boja i oznaka (boja prati strukturu u svim graficima).
STYLE = {
    "linear":      dict(color="#257de0", marker="o", ls="-",  label="Linearni probing"),
    "uniform":     dict(color="#f47230", marker="s", ls="-",  label="Uniformno probanje"),
    "funnel":      dict(color="#00b894", marker="^", ls="-",  label="Funnel hashing"),
    "elastic":     dict(color="#f2a600", marker="D", ls="--", label="Elastic (redoslijed φ iz rada)"),
    "elastic_opt": dict(color="#ee7fac", marker="v", ls="-",  label="Elastic (naša pretraga)"),
}
ORDER = list(STYLE)
TEXT, MUTED, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "font.size": 10,
    "axes.edgecolor": MUTED, "axes.labelcolor": TEXT, "axes.titleweight": "bold",
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "lines.linewidth": 2, "lines.markersize": 6,
})


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def mean_by(rows, key_fields, value):
    acc = defaultdict(list)
    for r in rows:
        acc[tuple(r[k] for k in key_fields)].append(float(r[value]))
    return {k: sum(v) / len(v) for k, v in acc.items()}


def finish(ax, fig, out, name, title, xlabel, ylabel, note=None):
    ax.set_title(title, loc="left")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend(loc="upper left")
    if note:
        fig.text(0.01, 0.005, note, fontsize=8, color=MUTED)
    fig.tight_layout(rect=(0, 0.03 if note else 0, 1, 1))
    fig.savefig(os.path.join(out, name))
    plt.close(fig)
    print("  ", name)


def plot_vs_delta(main, out, value, name, title, ylabel, note=None, logy=True, tables=ORDER):
    m = mean_by(main, ["table", "delta"], value)
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    for t in tables:
        pts = sorted((1.0 / float(d), v) for (tt, d), v in m.items() if tt == t)
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], **STYLE[t])
    ax.set_xscale("log")
    if logy:
        ax.set_yscale("log")
    finish(ax, fig, out, name, title, "1/δ  (δ = udio slobodnih mjesta; 10 = 90% puna, 1000 = 99,9% puna)", ylabel, note)


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else "results"
    out = sys.argv[2] if len(sys.argv) > 2 else "plots"
    os.makedirs(out, exist_ok=True)
    main_rows = read(os.path.join(src, "main.csv"))
    seeds = len({r["seed"] for r in main_rows})
    n = main_rows[0]["n"]
    base_note = f"n = {n} pozicija, prosjek preko {seeds} ponavljanja (seed)."

    plot_vs_delta(main_rows, out, "pos_avg", "1_pretraga_prosjek.png",
                  "Prosječan broj probanja pri pretrazi (amortizovano)", "probanja po ključu",
                  base_note + " Linearni probing za δ < 0,001 nije mjeren (predugo traje).")
    plot_vs_delta(main_rows, out, "pos_tail", "2_pretraga_rep.png",
                  "Probanja za ključeve ubačene na samom kraju (najgori slučaj)",
                  "probanja po ključu",
                  base_note + " Rep = posljednjih ⌊δn/4⌋ ubačenih ključeva.")
    plot_vs_delta(main_rows, out, "ins_avg", "3_ubacivanje_prosjek.png",
                  "Prosječan broj probanja pri ubacivanju", "probanja po ubacivanju", base_note,
                  tables=["linear", "uniform", "funnel", "elastic"])
    plot_vs_delta(main_rows, out, "neg_avg", "4_negativni_upiti.png",
                  "Pretraga ključeva koji ne postoje", "probanja po upitu",
                  base_note + " Elastic: rad ne daje garancije; pretraga staje kad φ pređe najveći iskorišteni φ.")
    plot_vs_delta(main_rows, out, "t_pos_ns", "5_vrijeme_pretrage.png",
                  "Stvarno vrijeme pozitivne pretrage", "ns po pretrazi",
                  base_note + " Ključevi traženi nasumičnim redoslijedom.")
    plot_vs_delta(main_rows, out, "t_ins_ns", "6_vrijeme_ubacivanja.png",
                  "Stvarno vrijeme ubacivanja (prosjek preko cijelog punjenja)", "ns po ubacivanju", base_note,
                  tables=["linear", "uniform", "funnel", "elastic"])

    # Krivulja punjenja
    curve = read(os.path.join(src, "curve.csv"))
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    for t in ORDER:
        pts = sorted((float(r["free_frac"]), float(r["pos_avg"])) for r in curve if r["table"] == t)
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], **STYLE[t])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.invert_xaxis()
    finish(ax, fig, out, "7_punjenje.png", "Kako raste cijena dok se tabela puni (cilj δ = 0,001)",
           "udio slobodnih mjesta u trenutku ubacivanja (tabela se puni s lijeva na desno)",
           "prosječna probanja pri pretrazi", f"n = {n}. Za svaki ključ: probanja potrebna da se kasnije pronađe.")

    # Konstanta c
    cs = read(os.path.join(src, "csweep.csv"))
    deltas = sorted({r["delta"] for r in cs}, key=float, reverse=True)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharex=True)
    shades = ["#9dc4f2", "#257de0", "#0d3f7a"]  # jedna nijansa, svjetlije -> tamnije = manji delta
    for metric, ax, ttl in [("pos_avg", axes[0], "Prosjek pri pretrazi"), ("pos_tail", axes[1], "Rep (najgori slučaj)")]:
        m = mean_by(cs, ["c", "delta"], metric)
        for d, col in zip(deltas, shades):
            pts = sorted((float(c), v) for (c, dd), v in m.items() if dd == d)
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=col, marker="o", label=f"δ = {d}")
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_title(ttl, loc="left")
        ax.set_xlabel("konstanta c u f(ε) = c · min(log² 1/ε, log 1/δ)")
        ax.set_ylabel("probanja po ključu")
        ax.legend()
    fig.suptitle("Elastic hashing: uticaj konstante c (rad je ne određuje)", x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "8_konstanta_c.png"))
    plt.close(fig)
    print("   8_konstanta_c.png")

    # Histogram
    hist = read(os.path.join(src, "hist.csv"))
    tabs = [t for t in ORDER if any(r["table"] == t for r in hist)]
    fig, axes = plt.subplots(1, len(tabs), figsize=(3.0 * len(tabs), 3.6), sharey=True)
    for ax, t in zip(axes, tabs):
        pts = sorted((int(r["probes"]), int(r["count"])) for r in hist if r["table"] == t)
        ax.bar([p[0] for p in pts], [p[1] for p in pts], width=0.9, color=STYLE[t]["color"])
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(STYLE[t]["label"], loc="left", fontsize=9)
        ax.set_xlabel("probanja")
    axes[0].set_ylabel("broj ključeva")
    fig.suptitle("Raspodjela broja probanja pri pretrazi (δ = 0,01)", x=0.01, ha="left", fontweight="bold")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "9_histogram.png"))
    plt.close(fig)
    print("   9_histogram.png")


if __name__ == "__main__":
    main()
