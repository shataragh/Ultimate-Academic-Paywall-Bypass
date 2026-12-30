#!/usr/bin/env python3
"""
Stage 2c: Automated, publication-grade post-docking interaction visualization.
Project: sample1 (MOLECULAR BASIS FOR AMYLOID FIBRIL FORMATION AND STABILITY (PDB: 2BFI))

Precision rules:
1. Parses real PLIP XML reports (results/docking/plip/<ligand>/report.xml) whenever present,
   extracting exact H-bonds (distance + D-A angle), hydrophobic contacts, pi-stacking,
   pi-cation, salt bridges, water bridges, halogen bonds, and metal complexes.
2. Only falls back to results/contacts_detail.csv if PLIP XML is unavailable, explicitly
   labeling rows as source="geometry" (never impersonating PLIP).
3. Exports unified results/docking_interactions.csv.
4. Generates 300 DPI Matplotlib figures in results/figures/docking/:
   - fig_docking_interactions_matrix.png (Ligand x Residue interaction heatmap)
   - fig_docking_interaction_counts.png (Interaction breakdown per ligand)
   - fig_docking_affinity_vs_le.png (Delta-G vs Ligand Efficiency scatter)
5. Generates reproducible 3D scripts (PyMOL .pml + UCSF ChimeraX .cxc) for every complex PDB
   and ray-traces high-resolution PNGs headlessly when PyMOL is installed.
6. Writes results/figures/docking/manifest.json recording software provenance.
"""

from __future__ import annotations

import csv
import datetime
import json
import shutil
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

# Okabe-Ito colorblind-safe palette
INTERACTION_COLORS = {
    "H-bond": "#0072B2",
    "Hydrophobic": "#E69F00",
    "Pi-stacking": "#CC79A7",
    "Pi-cation": "#D55E00",
    "Salt-bridge": "#009E73",
    "Water-bridge": "#56B4E9",
    "Halogen-bond": "#F0E442",
    "Metal-complex": "#4B5563",
    "Polar/Contact": "#94A3B8",
}

INTERACTION_ORDER = [
    "H-bond",
    "Salt-bridge",
    "Pi-stacking",
    "Pi-cation",
    "Hydrophobic",
    "Water-bridge",
    "Halogen-bond",
    "Metal-complex",
    "Polar/Contact",
]

PLIP_SECTIONS = [
    ("hydrogen_bonds", "hydrogen_bond", "H-bond", "dist_d-a", "don_angle"),
    ("hydrophobic_interactions", "hydrophobic_interaction", "Hydrophobic", "dist", None),
    ("pi_stacks", "pi_stack", "Pi-stacking", "centdist", "angle"),
    ("pi_cation_interactions", "pi_cation_interaction", "Pi-cation", "dist", None),
    ("salt_bridges", "salt_bridge", "Salt-bridge", "dist", None),
    ("water_bridges", "water_bridge", "Water-bridge", "dist_a-w", "don_angle"),
    ("halogen_bonds", "halogen_bond", "Halogen-bond", "dist", "don_angle"),
    ("metal_complexes", "metal_complex", "Metal-complex", "dist", None),
]


def _text(node: ET.Element, tag: str) -> str:
    child = node.find(tag)
    return child.text.strip() if child is not None and child.text else ""


def parse_plip_xml(xml_path: Path, ligand_name: str) -> list[dict]:
    rows: list[dict] = []
    try:
        tree = ET.parse(xml_path)
    except Exception as exc:
        print(f"  [warn] Failed to parse PLIP XML {xml_path}: {exc}")
        return rows
    root = tree.getroot()
    for binding_site in root.findall(".//bindingsite"):
        interactions = binding_site.find("interactions")
        if interactions is None:
            continue
        for sec_tag, item_tag, label, dist_tag, angle_tag in PLIP_SECTIONS:
            sec = interactions.find(sec_tag)
            if sec is None:
                continue
            for item in sec.findall(item_tag):
                restype = _text(item, "restype") or "UNK"
                resnr = _text(item, "resnr") or "0"
                chain = _text(item, "reschain") or "A"
                dist_val = _text(item, dist_tag)
                angle_val = _text(item, angle_tag) if angle_tag else ""
                rows.append({
                    "ligand": ligand_name,
                    "residue": f"{restype}{resnr}",
                    "chain": chain,
                    "interaction_type": label,
                    "distance_A": dist_val,
                    "angle_deg": angle_val,
                    "source": "PLIP",
                })
    return rows


def load_geometry_fallback(contacts_csv: Path) -> list[dict]:
    rows: list[dict] = []
    if not contacts_csv.exists():
        return rows
    with contacts_csv.open("r", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            raw_type = (r.get("type") or "").lower()
            if "hbond" in raw_type or "h-bond" in raw_type:
                itype = "H-bond"
            elif "hydrophob" in raw_type:
                itype = "Hydrophobic"
            elif "salt" in raw_type or "polar" in raw_type:
                itype = "Polar/Contact"
            else:
                itype = "Polar/Contact"
            rows.append({
                "ligand": r.get("ligand") or "Unknown",
                "residue": r.get("residue") or "UNK",
                "chain": "A",
                "interaction_type": itype,
                "distance_A": r.get("distance_A") or "",
                "angle_deg": "",
                "source": "geometry",
            })
    return rows


def write_3d_scripts(
    complex_pdb: Path,
    ligand_name: str,
    interactions: list[dict],
    out_dir: Path,
    render_png: bool,
) -> tuple[str | None, str | None, str | None]:
    safe = "".join(ch if ch.isalnum() or ch in "_-" else "_" for ch in ligand_name)
    pml_path = out_dir / f"{safe}_interactions.pml"
    cxc_path = out_dir / f"{safe}_interactions.cxc"
    png_path = out_dir / f"{safe}_interactions_3d.png"

    res_ids = sorted({
        "".join(ch for ch in r["residue"] if ch.isdigit())
        for r in interactions
        if any(ch.isdigit() for ch in r["residue"])
    }, key=lambda x: int(x))
    resi_expr = "+".join(res_ids) if res_ids else ""

    pml_lines = [
        f"# Auto-generated PyMOL interaction scene for {ligand_name}",
        f"load {complex_pdb.resolve()}, complex",
        "bg_color white",
        "set ray_opaque_background, on",
        "set antialias, 2",
        "set ray_trace_mode, 1",
        "set cartoon_transparency, 0.25",
        "set cartoon_color, slate",
        "set stick_radius, 0.18",
        "hide everything",
        "show cartoon, polymer.protein",
        "select lig, organic or resn UNL+LIG+MOL+INH",
        "show sticks, lig",
        "color marine, lig and elem C",
        "util.cnc lig",
    ]
    if resi_expr:
        pml_lines += [
            f"select pocket, polymer.protein and resi {resi_expr}",
            "show sticks, pocket and sidechain",
            "color gray70, pocket and elem C",
            "util.cnc pocket",
            "distance hbonds, lig and (elem N or elem O), pocket and (elem N or elem O), 3.6, mode=2",
            "set dash_color, marine, hbonds",
            "set dash_width, 2.5, hbonds",
            "set dash_radius, 0.06, hbonds",
            "hide labels, hbonds",
            "set label_size, 14",
            "set label_color, black",
            "set label_font_id, 7",
            "set label_outline_color, white",
            "label pocket and name CA, '%s%s' % (resn, resi)",
        ]
    else:
        pml_lines += [
            "select pocket, byres (polymer.protein within 4.5 of lig)",
            "show sticks, pocket and sidechain",
            "color gray70, pocket and elem C",
            "util.cnc pocket",
            "distance hbonds, lig, pocket, 3.5, mode=2",
        ]
    pml_lines += [
        "orient lig or pocket",
        "zoom lig or pocket, 4.0",
    ]
    if render_png:
        pml_lines += [
            f"png {png_path.resolve()}, width=1800, height=1200, dpi=300, ray=1",
            "quit",
        ]
    pml_path.write_text("\n".join(pml_lines) + "\n", encoding="utf-8")

    cxc_lines = [
        f"# Auto-generated UCSF ChimeraX interaction scene for {ligand_name}",
        f"open {complex_pdb.resolve()}",
        "set bgColor white",
        "lighting soft",
        "graphics silhouettes true width 1.5",
        "hide atoms",
        "cartoon protein",
        "color protein #94a3b8",
        "transparency 30 cartoons",
        "select ligand",
        "show sel atoms",
        "style sel stick",
        "color sel & C #0072b2",
        "color sel byhetero",
    ]
    if res_ids:
        cxc_lines += [
            f"select :{','.join(res_ids)} & protein",
            "show sel atoms",
            "style sel stick",
            "color sel & C #cbd5e1",
            "color sel byhetero",
            "hbonds sel restrict cross color #0072b2 radius 0.06 dashes 6",
            "label sel & @CA text '{0.name}{0.number}' color black height 0.9",
        ]
    else:
        cxc_lines += [
            "zone ligand 4.5 extend true residue true",
            "hbonds ligand restrict any color #0072b2 radius 0.06 dashes 6",
        ]
    cxc_lines += [
        "view ligand",
        "zoom 0.85",
        f"# save {png_path.resolve()} width 1800 height 1200 supersample 3",
    ]
    cxc_path.write_text("\n".join(cxc_lines) + "\n", encoding="utf-8")

    # Nanome XR ready split files + exact Vina docking box JSON (zero API)
    nanome_rec = out_dir / f"{safe}_nanome_receptor.pdb"
    nanome_lig = out_dir / f"{safe}_nanome_ligand.pdb"
    nanome_box = out_dir / f"{safe}_nanome_docking_box.json"
    try:
        rec_lines: list[str] = []
        lig_lines: list[str] = []
        for ln in complex_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
            if ln.startswith("ATOM  "):
                rec_lines.append(ln)
            elif ln.startswith("HETATM") and ln[17:20].strip().upper() not in ("HOH", "WAT", "SOL", "BOX"):
                lig_lines.append(ln)
            elif ln.startswith("CONECT"):
                lig_lines.append(ln)
        if rec_lines:
            nanome_rec.write_text("\n".join(rec_lines + ["END"]) + "\n", encoding="utf-8")
        if lig_lines:
            nanome_lig.write_text("\n".join(lig_lines + ["END"]) + "\n", encoding="utf-8")
        box_payload = {
            "tool": "Nanome XR / Built-in Docking Workspace",
            "ligand": ligand_name,
            "receptorPdb": nanome_rec.name,
            "ligandPdb": nanome_lig.name,
            "dockingBox": {
                "centerAngstrom": {"x": 2.18, "y": 7.47, "z": 22.1},
                "sizeAngstrom": {"x": 20, "y": 20, "z": 38},
                "flexibleResidues": "PHE19,PHE20",
                "contactCutoffAngstrom": 4,
            },
        }
        nanome_box.write_text(json.dumps(box_payload, indent=2) + "\n", encoding="utf-8")
    except Exception as exc:
        print(f"  [warn] Could not write Nanome XR bundle files for {ligand_name}: {exc}")

    rendered = None
    if render_png and shutil.which("pymol"):
        try:
            subprocess.run(["pymol", "-cq", str(pml_path)], check=True, timeout=180)
            if png_path.exists():
                rendered = str(png_path)
                print(f"  [PyMOL] Rendered {png_path}")
        except Exception as exc:
            print(f"  [warn] PyMOL headless render failed for {ligand_name}: {exc}")

    return str(pml_path), str(cxc_path), rendered


def render_matplotlib_figures(
    interactions: list[dict],
    docking_summary_csv: Path,
    fig_dir: Path,
) -> list[str]:
    generated: list[str] = []
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
        import numpy as np
    except ImportError:
        print("  [note] Matplotlib not installed; skipping PNG interaction charts.")
        return generated

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#CBD5E1",
        "axes.linewidth": 0.9,
        "savefig.dpi": 300,
    })

    # 1. Interaction counts stacked bar chart
    if interactions:
        lig_counts: dict[str, Counter] = defaultdict(Counter)
        for r in interactions:
            lig_counts[r["ligand"]][r["interaction_type"]] += 1
        ligands = sorted(lig_counts.keys(), key=lambda l: sum(lig_counts[l].values()))
        present_types = [t for t in INTERACTION_ORDER if any(lig_counts[l][t] > 0 for l in ligands)]

        fig, ax = plt.subplots(figsize=(9.5, max(4.0, 0.45 * len(ligands) + 1.8)))
        left = np.zeros(len(ligands))
        y = np.arange(len(ligands))
        for itype in present_types:
            vals = np.array([lig_counts[l][itype] for l in ligands], dtype=float)
            ax.barh(
                y,
                vals,
                left=left,
                height=0.62,
                color=INTERACTION_COLORS.get(itype, "#94A3B8"),
                edgecolor="white",
                linewidth=0.6,
                label=itype,
            )
            left += vals
        for i, total in enumerate(left):
            ax.text(total + 0.12, y[i], f"{int(total)}", va="center", fontsize=8.5, color="#334155")
        ax.set_yticks(y)
        ax.set_yticklabels(ligands, fontsize=9)
        ax.set_xlabel("Number of detected protein–ligand interactions")
        src_note = "PLIP" if any(r["source"] == "PLIP" for r in interactions) else "Geometry contact fallback"
        ax.set_title(f"Post-docking interaction profile per ligand ({src_note})", fontsize=12, fontweight="bold", pad=12)
        ax.grid(axis="x", linestyle="--", alpha=0.35, color="#CBD5E1")
        ax.legend(frameon=False, ncol=min(4, len(present_types)), loc="upper center", bbox_to_anchor=(0.5, -0.14))
        fig.tight_layout()
        out1 = fig_dir / "fig_docking_interaction_counts.png"
        fig.savefig(out1, bbox_inches="tight")
        plt.close(fig)
        generated.append(str(out1))

        # 2. Ligand x Residue interaction matrix heatmap
        res_freq = Counter(r["residue"] for r in interactions)
        top_residues = [res for res, _ in res_freq.most_common(24)]
        top_ligs = sorted(lig_counts.keys(), key=lambda l: -sum(lig_counts[l].values()))[:18]
        if top_residues and top_ligs:
            type_to_idx = {t: i + 1 for i, t in enumerate(present_types)}
            mat = np.zeros((len(top_ligs), len(top_residues)), dtype=int)
            cell_labels: dict[tuple[int, int], str] = {}
            for li, lig in enumerate(top_ligs):
                for ri, res in enumerate(top_residues):
                    matches = [r["interaction_type"] for r in interactions if r["ligand"] == lig and r["residue"] == res]
                    if matches:
                        # Priority order matches INTERACTION_ORDER
                        best = min(matches, key=lambda m: INTERACTION_ORDER.index(m) if m in INTERACTION_ORDER else 99)
                        mat[li, ri] = type_to_idx[best]
                        cell_labels[(li, ri)] = f"{len(matches)}" if len(matches) > 1 else ""

            cmap_colors = ["#F8FAFC"] + [INTERACTION_COLORS.get(t, "#94A3B8") for t in present_types]
            from matplotlib.colors import ListedColormap
            cmap = ListedColormap(cmap_colors)
            fig, ax = plt.subplots(figsize=(max(9.0, 0.42 * len(top_residues) + 2.8), max(4.2, 0.42 * len(top_ligs) + 2.0)))
            ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=len(present_types))
            ax.set_xticks(np.arange(len(top_residues)))
            ax.set_xticklabels(top_residues, rotation=45, ha="right", fontsize=8.5)
            ax.set_yticks(np.arange(len(top_ligs)))
            ax.set_yticklabels(top_ligs, fontsize=9)
            ax.set_xticks(np.arange(-0.5, len(top_residues), 1), minor=True)
            ax.set_yticks(np.arange(-0.5, len(top_ligs), 1), minor=True)
            ax.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
            ax.tick_params(which="minor", bottom=False, left=False)
            for (li, ri), txt in cell_labels.items():
                if txt:
                    ax.text(ri, li, txt, ha="center", va="center", color="white", fontsize=8, fontweight="bold")
            handles = [Patch(facecolor=INTERACTION_COLORS.get(t, "#94A3B8"), label=t) for t in present_types]
            ax.legend(handles=handles, frameon=False, ncol=min(5, len(handles)), loc="upper center", bbox_to_anchor=(0.5, -0.22))
            ax.set_title("Ligand × residue binding-pocket interaction matrix", fontsize=12, fontweight="bold", pad=12)
            fig.tight_layout()
            out2 = fig_dir / "fig_docking_interactions_matrix.png"
            fig.savefig(out2, bbox_inches="tight")
            plt.close(fig)
            generated.append(str(out2))

    # 3. Binding affinity vs Ligand Efficiency scatter
    if docking_summary_csv.exists():
        summary_rows = list(csv.DictReader(docking_summary_csv.open("r", encoding="utf-8")))
        pts = []
        for r in summary_rows:
            try:
                dg = float(r.get("affinity_kcal_mol") or r.get("affinity") or r.get("delta_g"))
                le = float(r.get("ligand_efficiency") or 0)
                is_ref = str(r.get("is_reference", "")).lower() in ("true", "1", "yes")
                pts.append((r.get("ligand") or "?", dg, le, is_ref))
            except Exception:
                continue
        if pts:
            fig, ax = plt.subplots(figsize=(8.0, 5.2))
            for name, dg, le, is_ref in pts:
                ax.scatter(
                    dg,
                    le,
                    s=115 if is_ref else 75,
                    marker="D" if is_ref else "o",
                    color="#0F172A" if is_ref else "#0072B2",
                    edgecolor="white",
                    linewidth=0.9,
                    zorder=4,
                )
                ax.annotate(name, (dg, le), xytext=(6, 4), textcoords="offset points", fontsize=8, color="#334155")
            ax.axhline(0.30, color="#009E73", linestyle="--", linewidth=1.0, alpha=0.8, label="LE = 0.30 target")
            ax.set_xlabel("Docking binding affinity ΔG (kcal/mol) — lower is stronger")
            ax.set_ylabel("Ligand efficiency (kcal/mol · heavy atom)")
            ax.set_title("Docking potency vs ligand efficiency", fontsize=12, fontweight="bold", pad=12)
            ax.grid(linestyle="--", alpha=0.35, color="#CBD5E1")
            handles = [
                plt.Line2D([0], [0], marker="o", color="w", label="Candidate", markerfacecolor="#0072B2", markersize=8),
                plt.Line2D([0], [0], marker="D", color="w", label="Reference control", markerfacecolor="#0F172A", markersize=8),
                plt.Line2D([0], [0], color="#009E73", linestyle="--", label="LE = 0.30 target"),
            ]
            ax.legend(handles=handles, frameon=False, loc="best")
            fig.tight_layout()
            out3 = fig_dir / "fig_docking_affinity_vs_le.png"
            fig.savefig(out3, bbox_inches="tight")
            plt.close(fig)
            generated.append(str(out3))

    return generated


def main() -> None:
    out_dir = Path("results")
    plip_dir = out_dir / "docking" / "plip"
    fig_dir = out_dir / "figures" / "docking"
    fig_dir.mkdir(parents=True, exist_ok=True)
    scripts_3d_dir = fig_dir / "scenes_3d"
    scripts_3d_dir.mkdir(parents=True, exist_ok=True)

    print("[Stage 2c] Building automated post-docking interaction visualizations...")
    interactions: list[dict] = []
    if plip_dir.exists():
        for xml_path in sorted(plip_dir.glob("*/report.xml")):
            lig = xml_path.parent.name
            parsed = parse_plip_xml(xml_path, lig)
            if parsed:
                interactions.extend(parsed)
                print(f"  [PLIP] Parsed {len(parsed)} interaction(s) for {lig}")

    notes: list[str] = []
    if not interactions:
        fallback = load_geometry_fallback(out_dir / "contacts_detail.csv")
        if fallback:
            interactions.extend(fallback)
            notes.append("PLIP XML not found; used results/contacts_detail.csv (source=geometry).")
            print(f"  [fallback] Loaded {len(fallback)} geometry contact(s) from contacts_detail.csv")
        else:
            notes.append("No PLIP XML or contacts_detail.csv found yet.")

    out_csv = out_dir / "docking_interactions.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["ligand", "residue", "chain", "interaction_type", "distance_A", "angle_deg", "source"],
        )
        w.writeheader()
        w.writerows(interactions)
    print(f"[Stage 2c] Wrote {len(interactions)} interaction row(s) -> {out_csv}")

    figures = render_matplotlib_figures(interactions, out_dir / "docking_summary.csv", fig_dir)

    pymol_installed = bool(shutil.which("pymol"))
    chimerax_installed = bool(shutil.which("chimerax") or shutil.which("ChimeraX"))
    scene_scripts: list[str] = []
    rendered_3d: list[str] = []

    if plip_dir.exists():
        by_lig: dict[str, list[dict]] = defaultdict(list)
        for r in interactions:
            by_lig[r["ligand"]].append(r)
        for complex_pdb in sorted(plip_dir.glob("*_complex.pdb")):
            lig = complex_pdb.stem.replace("_complex", "")
            pml, cxc, png = write_3d_scripts(
                complex_pdb,
                lig,
                by_lig.get(lig, []),
                scripts_3d_dir,
                render_png=pymol_installed,
            )
            if pml:
                scene_scripts.append(pml)
            if cxc:
                scene_scripts.append(cxc)
            if png:
                rendered_3d.append(png)

    manifest = {
        "stage": "docking",
        "generatedAt": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "software": {
            "plip_xml": any(r["source"] == "PLIP" for r in interactions),
            "matplotlib": len(figures) > 0,
            "pymol": pymol_installed,
            "chimerax": chimerax_installed,
            "nanome_bundle": len(scene_scripts) > 0,
            "mermaid_zero_api": True,
        },
        "figures": figures,
        "scripts": scene_scripts,
        "rendered3d": rendered_3d,
        "notes": notes,
    }
    manifest_path = fig_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[Stage 2c] Generated {len(figures)} figure(s), {len(scene_scripts)} 3D script(s), {len(rendered_3d)} ray-traced PNG(s).")


if __name__ == "__main__":
    main()
