"""Build the Beamer figures and formatted TeX numbers from the R export."""
from math import ceil, sqrt
from pathlib import Path

import matplotlib as mpl
mpl.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import numpy as np
import pandas as pd

SLIDES = Path(__file__).resolve().parent
FIGURES = SLIDES / "figures"
WIDTH = 146 / 25.4  # Beamer 16:9 text width, in inches
# 3Blue1Brown (Manim) palettes; the light one uses the darker Manim shades so accents keep contrast on white.
THEMES = {
    "dark": dict(BG="#1C1C1C", TEXT="#ECECEC", MUTED="#A0A0A0", RULE="#6E6E6E", GRID="#2E2E2E",
                 BLUE="#58C4DD", GOLD="#F0AC5F", RED="#FC6255", BAR="#384D54", ACCENT_INK="#1C1C1C"),
    "light": dict(BG="#FFFFFF", TEXT="#1C1C1C", MUTED="#6B6B6B", RULE="#9A9A9A", GRID="#E8E8E8",
                  BLUE="#1C758A", GOLD="#C7782A", RED="#CF5044", BAR="#D6E4E9", ACCENT_INK="#FFFFFF"),
}


def set_theme(name):
    global THEME, BG, TEXT, MUTED, RULE, GRID, BLUE, GOLD, RED, BAR, ACCENT_INK, WEIGHTS
    THEME = name
    BG, TEXT, MUTED, RULE, GRID, BLUE, GOLD, RED, BAR, ACCENT_INK = THEMES[name].values()
    WEIGHTS = {"primary": BLUE, "alternative": GOLD}
    # The project TinyTeX lacks cm-super, required by Matplotlib's usetex.
    mpl.rcParams.update({
        "font.family": "cmr10", "mathtext.fontset": "cm", "pdf.fonttype": 42,
        "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 8,
        "figure.facecolor": BG, "axes.facecolor": BG, "text.color": TEXT,
        "axes.labelcolor": TEXT, "axes.edgecolor": RULE, "axes.linewidth": 0.6,
        "xtick.color": MUTED, "ytick.color": MUTED, "ytick.labelcolor": TEXT,
        "xtick.major.width": 0.6, "xtick.major.size": 2, "xtick.major.pad": 2,
        "axes.spines.right": False, "axes.spines.top": False, "lines.solid_capstyle": "round",
    })


def table(name):
    return pd.read_csv(SLIDES / "data" / f"{name}.csv")


numbers = table("numbers").set_index("name")["value"]
formats = {
    ".0f": "UnmatchedPct PriorLo PriorHi",
    ",.0f": "Respondents Replicates",
    ".2f": "CertifiedHarris PhiTip PriorSD WorstPhi",
}
formats = {name: fmt for fmt, names in formats.items() for name in names.split()}


def fmt(key):
    return format(numbers[key], formats.get(key, ".1f"))


def save(fig, name):
    fig.savefig(FIGURES / THEME / f"{name}.pdf")
    plt.close(fig)


def weight_key(fig, *, diamonds=False, certified=False):
    markers = ("o", "D" if diamonds else "o")
    handles = [Line2D([], [], lw=0, marker=m, color=c, markersize=4) for m, c in zip(markers, WEIGHTS.values())]
    labels = ["Supplied weight", "Alternative (no 2024 vote)"]
    if certified:
        handles.append(Line2D([], [], lw=0, marker="^", color=TEXT, markersize=3.5))
        labels.append(f"Certified {fmt('CertifiedHarris')}%")
    fig.legend(handles, labels, loc="upper center", ncol=len(labels), frameon=False, labelcolor="linecolor",
               fontsize=7.5, handlelength=0.8, handletextpad=0.35, columnspacing=1.2, borderaxespad=0)


def funnel():
    flow = table("flow")
    fig = plt.figure(figsize=(WIDTH, 1.66))
    ax = fig.add_axes([0.005, 0.01, 0.99, 0.98])
    ax.set(xlim=(0, 1.2), ylim=(len(flow) - 0.52, -0.52))
    ax.set_axis_off()
    biggest = flow.kept_pct.idxmin()
    notes = {"Completed pre-election interviews": " (4 opt-in panels)",
             "Matched to an ACS target": " (60 modules of 1,000)"}
    for i, row in flow.iterrows():
        width = row.n / flow.n.max()
        color = RED if i == biggest else BLUE if i == len(flow) - 1 else BAR
        ax.barh(i, width, height=0.72, left=0, color=color)
        ink = ACCENT_INK if color in (BLUE, RED) else TEXT
        ax.text(0.017, i, row.stage + notes.get(row.stage, ""), va="center", fontsize=8, color=ink)
        ax.text(width - 0.017, i, f"{row.n:,}", va="center", ha="right", fontsize=8.5, color=ink)
        if i:
            # Connect the retention labels to the actual transition, not the stage.
            ax.plot([width, 1.02], [i - 0.5] * 2, color=RED if i == biggest else RULE, lw=0.45)
            ax.text(1.035, i - 0.5, f"{row.kept_pct:.0f}% kept", va="center", fontsize=7.5,
                    color=RED if i == biggest else MUTED)
    save(fig, "flow")


def race_forest():
    rows = table("by_race")
    groups = rows.group.drop_duplicates().tolist()
    centers = dict(zip(groups, np.arange(len(groups))[::-1].astype(float)))
    centers[groups[0]] += 0.28
    fig, ax = plt.subplots(figsize=(WIDTH, 1.34))
    fig.subplots_adjust(left=0.13, right=0.99, top=0.84, bottom=0.25)
    weight_key(fig, diamonds=True)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, lw=0.5)
    ax.axhline((centers[groups[0]] + centers[groups[1]]) / 2, color=GRID, lw=0.8)
    ax.axvline(0, color=RULE, lw=0.7, ls="--")
    for key, color in WEIGHTS.items():
        part = rows[rows.key == key]
        y = part.group.map(centers) + (0.17 if key == "primary" else -0.17)
        ax.hlines(y, part.lo, part.hi, color=color, lw=1.35, capstyle="round")
        ax.scatter(part.estimate, y, s=11, marker="o" if key == "primary" else "D", color=color, zorder=3)
    ax.set_yticks(list(centers.values()), groups)
    ax.set_ylim(-0.45, centers[groups[0]] + 0.45)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Trump share, no degree minus degree (percentage points)", labelpad=2)
    save(fig, "by_race")


def diagnostics():
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 1.24), sharey=True)
    fig.subplots_adjust(left=0.125, right=0.985, bottom=0.3, top=0.88, wspace=0.09)
    for ax, data, title, caption in zip(axes, ("br_fit", "br_age"),
            ("(a) Against fitted probability", "(b) Against age (years)"), ("FittedOutside", "AgeOutside")):
        b = table(data).sort_values("x")
        band = 2 * b.se
        outside = abs(b.rbar) > band
        ax.fill_between(b.x, -band, band, color=BLUE, alpha=0.18, linewidth=0)
        for edge in (-band, band):
            ax.plot(b.x, edge, color=BLUE, lw=0.55)
        ax.axhline(0, color=RULE, lw=0.65, ls="--")
        for mask, color, size in ((~outside, TEXT, 3.4), (outside, RED, 7)):
            ax.scatter(b.x[mask], b.rbar[mask], color=color, s=size, linewidths=0, zorder=3)
        ax.set_xlabel(title, fontsize=8.5, labelpad=3)
        ax.text(0.025, 1.03, f"{fmt(caption)}% of bins outside", transform=ax.transAxes,
                va="bottom", color=TEXT, fontsize=7.5)
        ax.grid(axis="y", color=GRID, lw=0.45)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=2, width=0.5, pad=2, labelsize=7)
        ax.margins(x=0.025, y=0.17)
    axes[0].set_ylabel("Average residual", labelpad=2)
    axes[1].tick_params(axis="y", left=False)
    axes[1].spines["left"].set_visible(False)
    save(fig, "residuals")


def sensitivity():
    rows = table("sensitivity").set_index(["statistic", "key"])
    stats = ("topline_harris", "gap_raw", "apc")
    labels = ("Harris two-party\nshare (%)", "Unadjusted education\ndifference (points)", "Adjusted $\\hat\\Delta$\n(points)")
    # Same physical axis width and same data span. Center each window on its
    # two intervals, leaving room for both CI endpoints and regular axis ticks.
    bounds = [rows.loc[stat].loc[list(WEIGHTS)] for stat in stats]
    span = 2 * ceil((max(b.hi.max() - b.lo.min() for b in bounds) + 2) / 2)
    fig = plt.figure(figsize=(WIDTH, 1.27))
    weight_key(fig, certified=True)
    for i, (stat, label, b) in enumerate(zip(stats, labels, bounds)):
        bottom = 0.65 - i * 0.286
        ax = fig.add_axes([0.255, bottom, 0.48, 0.195])
        center = round((b.hi.max() + b.lo.min()) / 2)
        left, right = center - span / 2, center + span / 2
        ax.set(xlim=(left, right), ylim=(0, 1))
        ax.spines["left"].set_visible(False)
        ax.set_yticks([])
        ticks = np.arange(2 * ceil(left / 2), right + 0.01, 2)
        ax.set_xticks(ticks)
        ax.tick_params(axis="x", pad=0, length=2, labelsize=7)
        for (key, color), y in zip(WEIGHTS.items(), (0.29, 0.53)):
            row = b.loc[key]
            ax.plot([row.lo, row.hi], [y, y], color=color, alpha=0.52, lw=4)
            ax.plot(row.estimate, y, marker="o", markersize=4.2, color=color)
        ax.annotate("", xy=(b.loc["alternative", "estimate"], 0.88), xytext=(b.loc["primary", "estimate"], 0.88),
                    arrowprops=dict(arrowstyle="-|>", lw=0.8, color=TEXT, mutation_scale=6, shrinkA=0, shrinkB=0))
        if i == 0:
            ax.plot(numbers["CertifiedHarris"], 0.05, marker="^", markersize=3.7, color=TEXT, clip_on=False)
        change = rows.loc[(stat, "change")]
        fig.text(0.003, bottom + 0.075, label, va="center", fontsize=8.1, linespacing=1.05)
        fig.text(0.775, bottom + 0.12, f"{change.estimate:+.1f} points", fontsize=8.5)
        fig.text(0.775, bottom + 0.028, rf"95% CI $[{change.lo:.1f},\,{change.hi:.1f}]$",
                 color=MUTED, fontsize=7.2)
    save(fig, "sensitivity")


def evidence():
    ev = table("phi_evidence")
    curve = table("phi_curve")
    ticks = (0.5, 0.625, 0.8, 1, 1.25, 1.6)
    tip = numbers["PhiTip"]
    prior = np.exp(1.96 * numbers["PriorSD"] * np.array([-1, 1]))
    # Slide labels: each check's data, then how its line is built. The report keeps the R labels.
    rows = {"Other sources": ("Pew and Catalist", "CES vs. their gaps, 7 elections (range)"),
            "Certified votes": ("ZIP-area votes", "certified vs. CES, by ZIP area (95% CI)"),
            "Late responders": ("Late responders", "reply-lag trend, extended (95% CI)"),
            "Engagement": ("Political engagement", "14 reweightings on engagement (range)"),
            "Weighting variables": ("Weighting variables", r"$\pm$ strongest weighting variable (age)")}
    fig, ax = plt.subplots(figsize=(WIDTH, 1.47))
    fig.subplots_adjust(left=0.3, right=0.97, bottom=0.2, top=0.91)
    ax.set_xscale("log")
    ax.set_xlim(ticks[0], ticks[-1])
    ax.set_xticks(ticks, [str(t) for t in ticks]); ax.xaxis.set_minor_locator(NullLocator())
    ax.axvspan(*prior, color=BLUE, alpha=0.1, ec="none")
    ax.axvspan(ticks[0], tip, color=GOLD, alpha=0.13, ec="none")
    ax.axvline(tip, color=GOLD, lw=0.85)
    ax.axvline(1, color=MUTED, ls="--", lw=0.7)
    y = np.arange(len(ev))[::-1]
    ax.hlines(y, ev.lo, ev.hi, color=BLUE, lw=2.2, capstyle="round")
    ax.scatter(ev.point, y, s=17, color=BLUE, zorder=3)
    ax.set_ylim(-0.6, max(y) + 0.9)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    for yi, short in zip(y, ev.short):
        name, how = rows[short]
        ax.text(-0.02, yi + 0.2, name, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.5)
        ax.text(-0.02, yi - 0.28, how, transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontsize=6, color=MUTED)
    ax.text(sqrt(ticks[0] * tip), 0.45, r"$\hat\Delta<0$", transform=ax.get_xaxis_transform(),
            ha="center", va="center", fontsize=8.5, color=GOLD)
    # Worst case: the lowest phi any check allows, labelled under its marker.
    worst = ev.lo.idxmin()
    ax.plot(ev.lo[worst], y[worst], marker="o", markersize=5, mfc=BG, mec=GOLD, mew=1.1, zorder=4)
    ax.text(ev.lo[worst] * 0.985, y[worst] - 0.2, f"worst case\n$\\hat\\Delta$ = {fmt('WorstDelta')}", ha="left",
            va="top", fontsize=6.5, color=GOLD, linespacing=1.05)
    # Prior band label, level with the top row, in the white space right of the band.
    ax.text(prior[1] * 1.03, max(y), "prior, 95%", ha="left", va="center", fontsize=6.5, color=BLUE)
    # Top axis: the estimate if the phi below held (Framework A's tilt curve).
    top = ax.secondary_xaxis("top")
    # The leftmost tick stays unlabelled: its place holds the axis title.
    top.set_xticks(ticks, [""] + [f"{100 * np.interp(np.log(t), np.log(curve.phi), curve.apc):.1f}".replace("-0.0", "0.0")
                                  for t in ticks[1:]])
    top.xaxis.set_minor_locator(NullLocator())
    top.tick_params(axis="x", length=2, pad=1, labelsize=7, colors=TEXT)
    top.spines["top"].set_color(RULE)
    ax.text(-0.02, 1.0, r"$\hat\Delta$ (points) if this $\varphi$ held", transform=ax.transAxes, ha="right",
            va="bottom", fontsize=7)
    ax.set_xlabel(r"$\varphi$: Trump voter under-representation, no degree / degree (log scale)", labelpad=2)
    save(fig, "phi_evidence")


def tracker():
    """One strip per check slide (6-8): a panel per interval for Delta-hat, each on the same 0-20 axis, left to right
    in slide order. The current slide's panels are in colour, earlier ones grey, later ones not yet drawn."""
    alt = table("sensitivity").set_index(["statistic", "key"]).loc[("apc", "alternative")]
    n = numbers
    checks = [  # slide, label, lo, hi, point estimate (None: not one interval's centre), values text, colour
        (5, "Sampling", n.AdjustedLo, n.AdjustedHi, n.AdjustedGap, f"{fmt('AdjustedLo')} to {fmt('AdjustedHi')}", BLUE),
        (6, "Richer age terms", n.RicherLo, n.RicherHi, None, f"{fmt('RicherLo')} to {fmt('RicherHi')}", BLUE),
        (6, "Whole states", n.StateLo, n.StateHi, n.AdjustedGap, f"{fmt('StateLo')} to {fmt('StateHi')}", BLUE),
        (7, "Alternative weight", alt.lo, alt.hi, alt.estimate, f"{alt.lo:.1f} to {alt.hi:.1f}", GOLD),
        (8, "Selection prior", n.PriorLo, n.PriorHi, None, f"{fmt('PriorLo')} to {fmt('PriorHi')}", BLUE),
    ]
    first, gap = 0.125, 0.03
    width = (0.985 - first - gap * (len(checks) - 1)) / len(checks)
    for slide in (6, 7, 8):
        fig = plt.figure(figsize=(WIDTH, 0.34))
        fig.text(0.003, 0.5, "$\\hat\\Delta$ so far\n(points)", va="center", fontsize=6.5, color=MUTED, linespacing=1.1)
        for k, (at, label, lo, hi, point, values, color) in enumerate(checks):
            if at > slide:
                continue
            left = first + k * (width + gap)
            now = at == slide
            ink, text = (color, TEXT) if now else (RULE, MUTED)
            ax = fig.add_axes([left, 0.36, width, 0.3])
            ax.set(xlim=(0, 20), ylim=(-1, 1), xticks=[], yticks=[])
            for side in ("left", "top", "right"):
                ax.spines[side].set_visible(False)
            ax.axvline(0, color=MUTED, ls="--", lw=0.6)
            ax.plot([lo, hi], [0, 0], color=ink, lw=2.4, alpha=0.6 if now else 0.8, solid_capstyle="round")
            if point is not None:
                ax.plot(point, 0, marker="o", markersize=2.8, color=ink)
            fig.text(left, 0.98, label, va="top", fontsize=6.5, color=text)
            fig.text(left + width / 2, 0.02, values, va="bottom", ha="center", fontsize=6.5, color=text)
            for x, tick in ((left, "0"), (left + width, "20")):
                fig.text(x, 0.02, tick, va="bottom", ha="center", fontsize=5.5, color=MUTED)
        save(fig, f"tracker_{slide}")


if __name__ == "__main__":
    (SLIDES / "numbers.tex").write_text("".join(
        rf"\newcommand{{\{key}}}{{{fmt(key)}}}" + "\n" for key in numbers.index if key.isalpha()), encoding="utf-8")
    for theme in THEMES:
        set_theme(theme)
        (FIGURES / theme).mkdir(parents=True, exist_ok=True)
        for draw in (funnel, race_forest, diagnostics, sensitivity, evidence, tracker):
            draw()
