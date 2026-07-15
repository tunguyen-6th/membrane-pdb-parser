"""
MRSA Membrane PDB — Ion & Residue Charge Calculator
=====================================================
Reads a standard fixed-width PDB file and reports:

  1. Structure summary
  2. Membrane geometry
  3. Ionic charge per membrane region  (SOD, CLA, CU)
  4. Copper ion report                  (CU state only, +2)
  5. The 5 charged amino acids          (ARG, LYS, HIS, ASP, GLU)
  6. Combined ion + residue charge
  7. Ion spatial distribution (10 Å slabs)

The 5 amino acids with formal charge at physiological pH (7.4)
  ─────────────────────────────────────────────────────────────
  ARG  Arginine    +1   guanidinium group protonated   (pKa ~12.5)
  LYS  Lysine      +1   ε-amino group protonated       (pKa ~10.5)
  HIS  Histidine   +1   imidazole protonated            (pKa ~6.0)
  ASP  Aspartate   −1   β-carboxylate deprotonated      (pKa ~3.9)
  GLU  Glutamate   −1   γ-carboxylate deprotonated      (pKa ~4.1)
  ─────────────────────────────────────────────────────────────
  D-amino acid equivalents (CHARMM/AMBER naming) are also recognised.

Copper:
  Only the generic CU state (+2, cupric Cu²⁺) is tracked.

Usage:
    python pdb_membrane_analysis.py <file.pdb>
    python pdb_membrane_analysis.py mrsa_membrane_no_wat_1.pdb
"""

import sys
import math
from collections import defaultdict

# ─────────────────────────────────────────────────────────────────────────────
# Ion charge table  (resname → charge)
# ─────────────────────────────────────────────────────────────────────────────
ION_CHARGES = {
    "SOD": +1,   "NA":  +1,   "POT": +1,   "K":   +1,
    "CAL": +2,   "CA":  +2,   "MG":  +2,   "MG2": +2,
    "CLA": -1,   "CL":  -1,
    "ZN":  +2,   "ZN2": +2,
    "FE":  +3,   "FE2": +2,
    "MN":  +2,
    "CU":  +2,   # only CU (cupric, +2) — CU1/CU2/CUB excluded
    "PO4": -3,   "SO4": -2,
}

ION_DISPLAY = {
    "SOD": "Na⁺", "CLA": "Cl⁻", "CU": "Cu²⁺ (CU)",
    "NA": "Na⁺",  "POT": "K⁺",  "K":  "K⁺",
    "CAL": "Ca²⁺","CA":  "Ca²⁺","MG": "Mg²⁺","MG2": "Mg²⁺",
    "ZN":  "Zn²⁺","ZN2": "Zn²⁺",
    "FE":  "Fe³⁺","FE2": "Fe²⁺",
    "CL":  "Cl⁻", "PO4": "PO₄³⁻","SO4": "SO₄²⁻",
}

# ─────────────────────────────────────────────────────────────────────────────
# The 5 charged amino acids  (standard + D-amino acid / CHARMM variants)
# ─────────────────────────────────────────────────────────────────────────────
#   Positive (+1): ARG, LYS, HIS
#   Negative (−1): ASP, GLU

CHARGED_AA = {
    # Standard L-forms
    "ARG": +1,
    "LYS": +1,
    "HIS": +1,
    "ASP": -1,
    "GLU": -1,
    # D-amino acid equivalents used in CHARMM/AMBER force fields
    "DARG": +1, "DAR": +1,
    "DLYS": +1, "DLY": +1,
    "DHIS": +1, "DHI": +1,
    "DASP": -1, "DAS": -1,
    "DGLU": -1, "DGL": -1,
}

# Canonical names for display — maps any variant to a clean label
CANONICAL_AA = {
    "ARG":  "ARG", "DARG": "ARG", "DAR": "ARG",
    "LYS":  "LYS", "DLYS": "LYS", "DLY": "LYS",
    "HIS":  "HIS", "DHIS": "HIS", "DHI": "HIS",
    "ASP":  "ASP", "DASP": "ASP", "DAS": "ASP",
    "GLU":  "GLU", "DGLU": "GLU", "DGL": "GLU",
}

AA_FULL = {
    "ARG": "Arginine",
    "LYS": "Lysine",
    "HIS": "Histidine",
    "ASP": "Aspartate",
    "GLU": "Glutamate",
}

AA_PKA = {
    "ARG": "pKa ~12.5  (guanidinium)",
    "LYS": "pKa ~10.5  (ε-amino)",
    "HIS": "pKa ~6.0   (imidazole)",
    "ASP": "pKa ~3.9   (β-carboxylate)",
    "GLU": "pKa ~4.1   (γ-carboxylate)",
}

# ─────────────────────────────────────────────────────────────────────────────
# Membrane geometry  (Å, from MEMB segment Z-density histogram)
# ─────────────────────────────────────────────────────────────────────────────
MEMB_Z_MIN   = -38.0
MEMB_Z_MAX   =  45.0
OUTER_HEAD_Z =  15.0
INNER_HEAD_Z = -15.0

REGION_ORDER = [
    "Extracellular",
    "Outer Leaflet",
    "Hydrophobic Core",
    "Inner Leaflet",
    "Intracellular",
]

W = 68   # print width


# ─────────────────────────────────────────────────────────────────────────────
# PDB parser  (pure fixed-width — no external libraries needed)
# ─────────────────────────────────────────────────────────────────────────────

def parse_pdb(filepath: str) -> list:
    atoms = []
    with open(filepath) as f:
        for line in f:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            try:
                atoms.append({
                    "record":  rec,
                    "serial":  line[6:11].strip(),
                    "name":    line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain":   line[21].strip(),
                    "resid":   line[22:26].strip(),
                    "x":       float(line[30:38]),
                    "y":       float(line[38:46]),
                    "z":       float(line[46:54]),
                    "bfactor": float(line[60:66]) if line[60:66].strip() else 0.0,
                    "segname": line[72:76].strip(),
                    "element": line[76:78].strip() if len(line) > 76 else "",
                })
            except (ValueError, IndexError):
                continue
    return atoms


# ─────────────────────────────────────────────────────────────────────────────
# Region assignment
# ─────────────────────────────────────────────────────────────────────────────

def assign_region(z: float) -> str:
    if z > MEMB_Z_MAX:
        return "Extracellular"
    elif z > OUTER_HEAD_Z:
        return "Outer Leaflet"
    elif z >= INNER_HEAD_Z:
        return "Hydrophobic Core"
    elif z >= MEMB_Z_MIN:
        return "Inner Leaflet"
    else:
        return "Intracellular"


# ─────────────────────────────────────────────────────────────────────────────
# Charge aggregation
# ─────────────────────────────────────────────────────────────────────────────

def tally(items: dict) -> dict:
    """items: {label: {count, charge}} → {positive, negative, net, balance}"""
    pos = neg = 0.0
    for d in items.values():
        c = d["charge"] * d["count"]
        if c >= 0:
            pos += c
        else:
            neg += c
    net   = pos + neg
    total = pos + abs(neg)
    bal   = (1.0 - abs(net) / total) * 100.0 if total else 100.0
    return {"positive": round(pos, 2), "negative": round(neg, 2),
            "net": round(net, 2), "balance": round(bal, 1)}


def status_label(net: float) -> str:
    if abs(net) < 0.01:
        return "Electroneutral"
    arrow = "⊕" if net > 0 else "⊖"
    tag   = "POSITIVE" if net > 0 else "NEGATIVE"
    sign  = "+" if net > 0 else ""
    return f"Net {tag} ({sign}{net:.1f} e)  {arrow}"


# ─────────────────────────────────────────────────────────────────────────────
# Data extraction
# ─────────────────────────────────────────────────────────────────────────────

def extract_ions_by_region(atoms: list) -> dict:
    rd: dict = defaultdict(lambda: defaultdict(lambda: {"count": 0, "charge": 0}))
    for a in atoms:
        q = ION_CHARGES.get(a["resname"])
        if q is None:
            continue
        region = assign_region(a["z"])
        rd[region][a["resname"]]["count"]  += 1
        rd[region][a["resname"]]["charge"]  = q
    return rd


def extract_charged_aa_by_region(atoms: list) -> dict:
    """
    Count unique charged-AA residues per membrane region.
    Uses Cα (atom name CA) as the representative atom per residue.
    Variants (DARG, DAR, …) are merged into canonical names (ARG, …).
    Returns {region: {canonical_AA: {count, charge}}}
    """
    seen: set = set()
    rd: dict  = defaultdict(lambda: defaultdict(lambda: {"count": 0, "charge": 0}))
    for a in atoms:
        q = CHARGED_AA.get(a["resname"])
        if q is None:
            continue
        if a["name"] != "CA":        # representative atom only
            continue
        key = (a["resname"], a["resid"], a["chain"], a["segname"])
        if key in seen:
            continue
        seen.add(key)
        canon  = CANONICAL_AA[a["resname"]]
        region = assign_region(a["z"])
        rd[region][canon]["count"]  += 1
        rd[region][canon]["charge"]  = q
    return rd


# ─────────────────────────────────────────────────────────────────────────────
# Print helpers
# ─────────────────────────────────────────────────────────────────────────────

def rule():
    return "  " + "─" * (W - 4)


def section(title: str):
    print("\n" + "=" * W)
    print(f"  {title}")
    print("=" * W)


def print_region_block(region: str, items: dict,
                       display_map: dict = None) -> dict:
    """Print one region's table and charge totals. Returns tally dict."""
    result = tally(items)
    n      = sum(d["count"] for d in items.values())

    print(rule())
    print(f"  {region}  ({n} entries)")
    print(rule())

    if not items:
        if region == "Hydrophobic Core":
            print("  ✓  None expected (hydrophobic core)\n")
        else:
            print("  —  None in this region\n")
        return result

    total_abs = abs(result["positive"]) + abs(result["negative"])
    print(f"  {'Label':<10} {'Name':<16} {'Count':>6}  "
          f"{'Charge':>7}  {'Subtotal (e)':>13}  {'%':>6}")
    print(f"  {'-'*10} {'-'*16} {'-'*6}  {'-'*7}  {'-'*13}  {'-'*6}")

    for label, d in sorted(items.items(),
                           key=lambda x: -abs(x[1]["charge"] * x[1]["count"])):
        sub  = d["charge"] * d["count"]
        pct  = abs(sub) / total_abs * 100 if total_abs else 0
        sign = "+" if d["charge"] > 0 else ""
        disp = (display_map or {}).get(label, label)
        print(f"  {label:<10} {disp:<16} {d['count']:>6}  "
              f"{sign+str(d['charge']):>7}  {sub:>+13.1f}  {pct:>5.1f}%")

    print(f"\n  Positive : +{result['positive']:.1f} e")
    print(f"  Negative :  {result['negative']:.1f} e")
    print(f"  Net      :  {result['net']:+.1f} e")
    print(f"  Balance  :  {result['balance']:.1f}%")
    print(f"  Status   :  {status_label(result['net'])}\n")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# Report sections
# ─────────────────────────────────────────────────────────────────────────────

def print_structure_summary(atoms: list, filepath: str):
    section("PDB STRUCTURE SUMMARY")
    xs = [a["x"] for a in atoms]
    ys = [a["y"] for a in atoms]
    zs = [a["z"] for a in atoms]

    seg_groups: dict = defaultdict(lambda: {"atoms": 0, "resnames": set()})
    for a in atoms:
        seg = a["segname"]
        key = ("MEMB"       if seg == "MEMB" else
               "ION"        if seg == "ION"  else
               "GLY_chains" if seg[:2] in {"GA","GB","GC","GD","GE","GF",
                                           "GG","GH","GI","GJ","GK","GL"} else
               "PEP_chains" if seg.startswith("P") else
               "GMN_glycan" if seg.startswith("S") else
               "LIP_tails"  if seg.startswith("L") else
               "HET_ligand" if seg.startswith("H") else seg)
        seg_groups[key]["atoms"] += 1
        seg_groups[key]["resnames"].add(a["resname"])

    print(f"  File          : {filepath}")
    print(f"  Total atoms   : {len(atoms):,}")
    print(f"\n  Coordinate ranges (Å):")
    print(f"    X : [{min(xs):8.2f},  {max(xs):8.2f}]")
    print(f"    Y : [{min(ys):8.2f},  {max(ys):8.2f}]")
    print(f"    Z : [{min(zs):8.2f},  {max(zs):8.2f}]")
    print(f"\n  Segment groups:")
    print(f"  {'Group':<16} {'Atoms':>8}   Residue names")
    print(f"  {'-'*16} {'-'*8}   {'-'*36}")
    for grp, info in sorted(seg_groups.items()):
        rns = ", ".join(sorted(info["resnames"])[:8])
        print(f"  {grp:<16} {info['atoms']:>8,}   {rns}")

    sod = sum(1 for a in atoms if a["resname"] == "SOD")
    cla = sum(1 for a in atoms if a["resname"] == "CLA")
    cu  = sum(1 for a in atoms if a["resname"] == "CU")
    print(f"\n  Explicit inorganic ions:")
    print(f"    SOD  (Na⁺)   : {sod:>5}   ({sod:+} e total)")
    print(f"    CLA  (Cl⁻)   : {cla:>5}   ({-cla:+} e total)")
    print(f"    CU   (Cu²⁺)  : {cu:>5}   ({cu*2:+} e total)"
          + ("   ⚠ Not present in this PDB" if cu == 0 else ""))
    print(f"    Net ionic charge (SOD+CLA+CU) : {sod - cla + cu*2:+} e")


def print_membrane_geometry():
    section("MEMBRANE GEOMETRY  (from MEMB Z-density histogram)")
    rows = [
        ("Extracellular",    f"Z > {MEMB_Z_MAX:.0f} Å"),
        ("Outer Leaflet",    f"{OUTER_HEAD_Z:.0f} < Z ≤ {MEMB_Z_MAX:.0f} Å"),
        ("Hydrophobic Core", f"{INNER_HEAD_Z:.0f} ≤ Z ≤ {OUTER_HEAD_Z:.0f} Å"),
        ("Inner Leaflet",    f"{MEMB_Z_MIN:.0f} ≤ Z < {INNER_HEAD_Z:.0f} Å"),
        ("Intracellular",    f"Z < {MEMB_Z_MIN:.0f} Å"),
    ]
    print(f"  {'Region':<22} {'Z range':>26}")
    print(f"  {'-'*22} {'-'*26}")
    for r, zr in rows:
        print(f"  {r:<22} {zr:>26}")


def print_ion_charge_report(atoms: list) -> dict:
    section("IONIC CHARGE BY MEMBRANE REGION  (SOD / CLA / CU)")
    region_ions = extract_ions_by_region(atoms)
    sod = sum(1 for a in atoms if a["resname"] == "SOD")
    cla = sum(1 for a in atoms if a["resname"] == "CLA")
    cu  = sum(1 for a in atoms if a["resname"] == "CU")
    total = sod + cla + cu
    print(f"  Ions assigned : {total}  "
          f"(SOD={sod}, CLA={cla}, CU={cu})\n")

    region_results = {}
    for region in REGION_ORDER:
        region_results[region] = print_region_block(
            region, region_ions.get(region, {}), display_map=ION_DISPLAY)
    return region_results


def print_copper_report(atoms: list):
    section("COPPER ION REPORT  (CU state only, Cu²⁺, charge = +2)")

    cu_atoms = [a for a in atoms if a["resname"] == "CU"]

    # Explicitly state which states are excluded
    excluded = ["CU1 (cuprous, +1)", "CU2 (cupric label variant, +2)",
                "CUB (binuclear site, +2)"]
    print(f"  Tracked state : CU  →  Cu²⁺  (+2)")
    print(f"  Excluded      : {', '.join(excluded)}")
    print()

    if not cu_atoms:
        print("CU not found in this PDB file.")
        return

    # CU is present
    by_region: dict = defaultdict(list)
    for a in cu_atoms:
        by_region[assign_region(a["z"])].append(a)

    total_q = len(cu_atoms) * 2
    print(f"  Total CU atoms found : {len(cu_atoms)}")
    print(f"  Total CU charge      : {total_q:+} e\n")

    print(f"  {'Region':<22} {'Count':>6}  {'Charge/ion':>10}  "
          f"{'Subtotal (e)':>13}")
    print(f"  {'-'*22} {'-'*6}  {'-'*10}  {'-'*13}")
    for region in REGION_ORDER:
        cu_in = by_region.get(region, [])
        if not cu_in:
            continue
        n   = len(cu_in)
        sub = n * 2
        print(f"  {region:<22} {n:>6}  {'+2':>10}  {sub:>+13}")
    print(f"\n  Net CU charge : {total_q:+} e")


def print_charged_aa_report(atoms: list) -> dict:
    section("THE 5 CHARGED AMINO ACIDS  (at physiological pH 7.4)")

    # Legend — always print all 5 whether present or not
    print("  Formal charges at pH 7.4:\n")
    print(f"  {'AA':<6} {'Full name':<14} {'Charge':>7}   "
          f"{'pKa / ionisable group':<32}  Present?")
    print(f"  {'-'*6} {'-'*14} {'-'*7}   {'-'*32}  {'-'*8}")

    # Which canonical AAs actually appear in the PDB?
    aa_in_pdb: dict = defaultdict(int)
    seen_check: set = set()
    for a in atoms:
        canon = CANONICAL_AA.get(a["resname"])
        if canon and a["name"] == "CA":
            key = (a["resname"], a["resid"], a["chain"], a["segname"])
            if key not in seen_check:
                seen_check.add(key)
                aa_in_pdb[canon] += 1

    # Print legend in +/− order: ARG, LYS, HIS then ASP, GLU
    for aa in ("ARG", "LYS", "HIS", "ASP", "GLU"):
        q      = +1 if aa in ("ARG","LYS","HIS") else -1
        sign   = "+" if q > 0 else "−"
        qstr   = f"{sign}{abs(q)}"
        n      = aa_in_pdb.get(aa, 0)
        flag   = f"Yes ({n})" if n else "No"
        print(f"  {aa:<6} {AA_FULL[aa]:<14} {qstr:>7}   "
              f"{AA_PKA[aa]:<32}  {flag}")

    print()

    # Per-region breakdown (only AAs actually present contribute)
    region_aa = extract_charged_aa_by_region(atoms)

    if not any(region_aa.values()):
        print("  None of the 5 charged amino acids (ARG/LYS/HIS/ASP/GLU)")
        print("     are present in this PDB by their standard names.")
        print()
        in_pdb_charged = [a["resname"] for a in atoms
                          if a["resname"] in CHARGED_AA and a["name"]=="CA"]
        if in_pdb_charged:
            from collections import Counter
            print("  D-form equivalents found (mapped to canonical names):")
            for rn, cnt in Counter(in_pdb_charged).items():
                canon = CANONICAL_AA.get(rn, rn)
                print(f"    {rn} → {canon} : {cnt} residues")
            print()
            region_aa = extract_charged_aa_by_region(atoms)

    aa_display = {aa: f"{AA_FULL[aa]}" for aa in ("ARG","LYS","HIS","ASP","GLU")}

    region_results = {}
    for region in REGION_ORDER:
        region_results[region] = print_region_block(
            region, region_aa.get(region, {}), display_map=aa_display)
    return region_results


def print_combined_summary(ion_res: dict, aa_res: dict):
    section("COMBINED ELECTROSTATIC SUMMARY  (ions + charged residues)")

    print(f"  {'Region':<22} {'Ions (e)':>10} {'AA (e)':>10} "
          f"{'Combined (e)':>14}  Status")
    print(f"  {'-'*22} {'-'*10} {'-'*10} {'-'*14}  {'-'*28}")

    grand = 0.0
    for region in REGION_ORDER:
        i_net = ion_res[region]["net"]
        r_net = aa_res[region]["net"]
        comb  = i_net + r_net
        grand += comb
        tag   = ("≈ Neutral" if abs(comb) < 0.5 else
                 "Positive"   if comb > 0 else "Negative")
        print(f"  {region:<22} {i_net:>+10.1f} {r_net:>+10.1f} "
              f"{comb:>+14.1f}  {tag}")

    print(f"\n  {'TOTAL':<22} {'':>10} {'':>10} {grand:>+14.1f}")
    print(f"\n  Overall system charge : {grand:+.1f} e")


def print_spatial_distribution(atoms: list):
    section("ION SPATIAL DISTRIBUTION  (10 Å Z-slabs)")
    sod: dict = defaultdict(int)
    cla: dict = defaultdict(int)
    cu:  dict = defaultdict(int)
    for a in atoms:
        slab = int(a["z"] // 10) * 10
        if a["resname"] == "SOD":
            sod[slab] += 1
        elif a["resname"] == "CLA":
            cla[slab] += 1
        elif a["resname"] == "CU":
            cu[slab]  += 1

    all_slabs = sorted(set(sod) | set(cla) | set(cu))
    print(f"  {'Z slab (Å)':<16} {'Na⁺':>6} {'Cl⁻':>6} {'Cu²⁺':>6} "
          f"{'Net (e)':>8}  Region")
    print(f"  {'-'*16} {'-'*6} {'-'*6} {'-'*6} {'-'*8}  {'-'*22}")
    for slab in all_slabs:
        s = sod[slab]; c = cla[slab]; u = cu[slab]
        net    = s - c + u * 2
        region = assign_region(slab + 5)
        cu_str = str(u) if u else "-"
        print(f"  [{slab:5.0f}, {slab+10:5.0f})    "
              f"{s:>6} {c:>6} {cu_str:>6} {net:>+8}  {region}")


# ─────────────────────────────────────────────────────────────────────────────
# Entry point
# ─────────────────────────────────────────────────────────────────────────────

def main():
    filepath = (sys.argv[1] if len(sys.argv) > 1
                else "mrsa_membrane_no_wat_1.pdb")

    print(f"\nReading: {filepath}")
    atoms = parse_pdb(filepath)
    if not atoms:
        print("ERROR: No ATOM/HETATM records parsed.")
        sys.exit(1)
    print(f"Loaded {len(atoms):,} atom records.\n")

    print_structure_summary(atoms, filepath)
    print_membrane_geometry()
    ion_results = print_ion_charge_report(atoms)
    print_copper_report(atoms)
    aa_results  = print_charged_aa_report(atoms)
    print_combined_summary(ion_results, aa_results)
    print_spatial_distribution(atoms)
    print()


if __name__ == "__main__":
    main()