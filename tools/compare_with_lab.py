#!/usr/bin/env python3
"""
Compare our positions with the MacoskoLab (R) pipeline's positions for the same section.

    python3 tools/compare_with_lab.py OUR_COORDS LAB_COORDS [--lab-coords2 coords2.csv]
            [--lab-whitelist cb_whitelist.txt] [--gem-well LINK] [--out comparison.pdf]

OUR_COORDS   summary/<section>/coords.csv of this pipeline (or <Link>_<sb_index>/<section>/coords.csv)
LAB_COORDS   the lab pipeline's coords.csv (strict: x, y only for nuclei with one cluster)
--lab-coords2  the lab pipeline's coords2.csv (looser positions with a score), optional
--lab-whitelist  needed only if the lab files number the nuclei (cb_index) instead of naming them
Paths can be gs://... (copied with gcloud).

Nuclei are matched by their GEM barcode (first 16 bases of the barcode; the Flex part and "-1" are
ignored), so give --gem-well when the section has nuclei from several GEM wells. Both pipelines
use the coordinates of the same Puck.csv, so distances are in puck units.

Prints the numbers and writes a PDF:
  page 1  who is placed by whom; distance between the two positions; x and y agreement
  page 2  maps: ours, lab, and nuclei placed by only one of the two
  page 3  (with --lab-coords2) our score vs the lab score, our dynamic positions vs lab coords2
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import slidetags_flex as core  # noqa: E402


def local(path, folder):
    return core.download(path, folder)[0] if path.startswith("gs://") else path


def barcode_column(table):
    """The column with the nucleus names: the first one whose values look like barcodes (ACGT...),
    or a number column called cb_index / cb (numbered nuclei)."""
    for column in table.columns:
        values = table[column].dropna().astype(str).head(100)
        if len(values) and values.str.fullmatch(r"[ACGTN]{16,}(-\d+)?").all():
            return column, False
    for column in ("cb_index", "cb", "index"):
        if column in table.columns and pd.api.types.is_numeric_dtype(table[column]):
            return column, True
    raise SystemExit(f"No barcode column found among {list(table.columns)}")


def read_lab(path, whitelist):
    table = pd.read_csv(path)
    column, numbered = barcode_column(table)
    if numbered:
        if not whitelist:
            raise SystemExit(f"{path} numbers the nuclei ({column}): give --lab-whitelist cb_whitelist.txt")
        names = pd.read_csv(whitelist, header=None)[0].astype(str).to_numpy()
        table["barcode"] = names[table[column].astype(int).to_numpy() - 1]  # R numbering starts at 1
    else:
        table["barcode"] = table[column].astype(str)
    table["gem_barcode"] = table["barcode"].str.split("-").str[0].str[:core.CELL_BARCODE_LENGTH]
    print(f"{path}: {len(table):,} rows, nucleus names in column '{column}', columns: {', '.join(table.columns)}")
    return table.drop_duplicates("gem_barcode", keep=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("our_coords")
    parser.add_argument("lab_coords")
    parser.add_argument("--lab-coords2")
    parser.add_argument("--lab-whitelist")
    parser.add_argument("--gem-well", help="only our nuclei of this GEM well (Link)")
    parser.add_argument("--out", default="comparison.pdf")
    parser.add_argument("--workdir", default="compare_work")
    args = parser.parse_args()

    ours = pd.read_csv(local(args.our_coords, args.workdir))
    if args.gem_well:
        ours = ours[ours["gem_well"] == args.gem_well]
    ours["gem_barcode"] = ours["cellranger_barcode"].str[:core.CELL_BARCODE_LENGTH]
    ours = ours.drop_duplicates("gem_barcode", keep=False)
    whitelist = local(args.lab_whitelist, args.workdir) if args.lab_whitelist else None
    lab = read_lab(local(args.lab_coords, args.workdir), whitelist)

    m = ours.merge(lab[["gem_barcode", "x", "y"] + [c for c in ("umi",) if c in lab.columns]],
                   on="gem_barcode", how="outer", suffixes=("", "_lab"), indicator=True)
    both_listed = m["_merge"] == "both"
    ours_placed = m["placed"].fillna(False).astype(bool)
    lab_placed = m["x_lab"].notna()
    both = ours_placed & lab_placed
    distance = np.hypot(m["x"] - m["x_lab"], m["y"] - m["y_lab"])
    d = distance[both]
    eps = ours["eps"].dropna().iloc[0] if "eps" in ours and ours["eps"].notna().any() else np.nan

    rows = [
        ("nuclei in our coords.csv", len(ours)),
        ("nuclei in the lab coords.csv", len(lab)),
        ("nuclei in both files", int(both_listed.sum())),
        ("placed by us", int(ours_placed.sum())),
        ("placed by the lab pipeline", int(lab_placed.sum())),
        ("placed by both", int(both.sum())),
        ("placed only by us", int((ours_placed & ~lab_placed).sum())),
        ("placed only by the lab pipeline", int((~ours_placed & lab_placed).sum())),
        ("distance, median", round(float(d.median()), 2) if len(d) else np.nan),
        ("distance, 90th percentile", round(float(d.quantile(0.9)), 2) if len(d) else np.nan),
        ("% of both-placed within 1 unit", round(100 * float((d < 1).mean()), 1) if len(d) else np.nan),
        (f"% of both-placed within eps ({eps:.1f})", round(100 * float((d < eps).mean()), 1) if len(d) else np.nan),
    ]
    width = max(len(name) for name, _ in rows)
    for name, value in rows:
        print(f"  {name:<{width}}  {value:,}" if isinstance(value, (int, np.integer)) else f"  {name:<{width}}  {value}")

    with PdfPages(args.out) as pdf:
        fig = plt.figure(figsize=(8.5, 11))
        fig.suptitle("Our pipeline vs lab pipeline: positions", fontsize=13)
        ax = fig.add_axes([0.05, 0.62, 0.9, 0.3])
        ax.axis("off")
        table = ax.table(cellText=[[n, f"{v:,}" if isinstance(v, (int, np.integer)) else str(v)] for n, v in rows],
                         loc="upper center", colWidths=[0.6, 0.3])
        table.auto_set_font_size(False)
        table.set_fontsize(8)
        ax = fig.add_axes([0.08, 0.35, 0.38, 0.22])
        if len(d):
            ax.hist(np.log10(d + 0.01), bins=60, color="0.4")
        ax.set(xlabel="log10(distance + 0.01)", ylabel="nuclei", title="Distance ours vs lab (placed by both)")
        for i, axis in enumerate("xy"):
            ax = fig.add_axes([0.56 if i == 0 else 0.08, 0.35 if i == 0 else 0.06, 0.38, 0.22])
            ax.scatter(m.loc[both, f"{axis}_lab"], m.loc[both, axis], s=1, alpha=0.3, rasterized=True)
            ax.set(xlabel=f"lab {axis}", ylabel=f"our {axis}", title=f"{axis} (placed by both)")
        ax = fig.add_axes([0.56, 0.06, 0.38, 0.22])
        if "umi" in m and "umi_lab" in m and m["umi_lab"].notna().any():
            ok = m["umi"].notna() & m["umi_lab"].notna()
            ax.scatter(np.log10(m.loc[ok, "umi_lab"] + 1), np.log10(m.loc[ok, "umi"] + 1), s=1, alpha=0.3, rasterized=True)
            ax.set(xlabel="lab log10 spatial UMIs", ylabel="our log10 spatial UMIs", title="Spatial UMIs per nucleus")
        else:
            ax.axis("off")
        pdf.savefig(fig)
        plt.close(fig)

        fig, axes = plt.subplots(2, 2, figsize=(8.5, 11))
        fig.suptitle("Maps", fontsize=13)
        panels = [(axes[0, 0], m[ours_placed], "x", "y", f"ours ({ours_placed.sum():,})"),
                  (axes[0, 1], m[lab_placed], "x_lab", "y_lab", f"lab ({lab_placed.sum():,})"),
                  (axes[1, 0], m[ours_placed & ~lab_placed], "x", "y", f"only ours ({(ours_placed & ~lab_placed).sum():,})"),
                  (axes[1, 1], m[~ours_placed & lab_placed], "x_lab", "y_lab", f"only lab ({(~ours_placed & lab_placed).sum():,})")]
        for ax, part, x, y, name in panels:
            ax.scatter(part[x], part[y], s=0.5, c="0.2", rasterized=True)
            ax.set(title=name, aspect="equal", xticks=[], yticks=[])
        pdf.savefig(fig)
        plt.close(fig)

        if args.lab_coords2:
            lab2 = read_lab(local(args.lab_coords2, args.workdir), whitelist)
            print(f"  lab coords2 columns: {', '.join(lab2.columns)}")
            score = next((c for c in lab2.columns if "score" in c.lower()), None)
            keep = ["gem_barcode"] + [c for c in ("x", "y") if c in lab2.columns] + ([score] if score else [])
            m2 = ours.merge(lab2[keep], on="gem_barcode", suffixes=("", "_lab2"))
            fig, axes = plt.subplots(2, 1, figsize=(8.5, 11))
            fig.suptitle("Dynamic positions: ours vs lab coords2", fontsize=13)
            if score and "score" in m2:
                axes[0].scatter(m2[f"{score}_lab2" if score == "score" else score], m2["score"], s=1, alpha=0.3, rasterized=True)
                axes[0].set(xlabel=f"lab {score}", ylabel="our score", title="Score")
            if {"x_lab2", "y_lab2", "x_dynamic", "y_dynamic"} <= set(m2.columns):
                d2 = np.hypot(m2["x_dynamic"] - m2["x_lab2"], m2["y_dynamic"] - m2["y_lab2"]).dropna()
                axes[1].hist(np.log10(d2 + 0.01), bins=60, color="0.4")
                axes[1].set(xlabel="log10(distance + 0.01)", title=f"Our dynamic position vs lab coords2 x, y "
                                                                   f"(median {d2.median():.1f}, n = {len(d2):,})")
                print(f"  dynamic vs coords2: median distance {d2.median():.2f} over {len(d2):,} nuclei")
            pdf.savefig(fig)
            plt.close(fig)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
