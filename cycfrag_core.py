# ================= CYCFRAG CORE v0.1.9 =================
# Analysis engine used by CYCFragv0,1,8.py (the GUI entry point). Kept as a
# separate importable module -- with no top-level script side effects --
# so it can be called repeatedly with different settings from the GUI (or
# reused headless/from a notebook) and so PyInstaller has one clean entry
# point (the GUI script) to bundle from.
#
# ✔ Topology-aware fragment model: head-to-tail rings, disulfide rings with
#   N-/C-terminal tails (branches), linear peptides, optional explicit branch
# ✔ End groups a/b/c and x/y/z (with +/-H variants) at cleaved amide bonds,
#   SH / S• / +S / -S only on cysteines released by disulfide cleavage
# ✔ The input sequence is never rotated or reordered
# ✔ Amino acids & PTMs (incl. terminal Acetyl / Amidation / Alcohol) loaded
#   from an editable CSV (CYCFrag_residue_library.csv)
# ✔ D-amino acids (lowercase letters or position list), display only
# ✔ Exact (length-weighted) significance test over fragment sites, decoy
#   check with composition- and topology-preserving shuffles, coverage weight
# ✔ Thermo .raw input with IsoDec deconvolution and an isotope-fit cosine
#   cutoff; replicate spectra with a "found in >= k of n" rule
# ✔ ProSight Lite-style fragment map with PTM / D-amino acid / disulfide
#   highlighting; abundance, ion-type and residue plots with CSVs
# ✔ Theoretical isotope pattern overlays and isotope-fit panels (with
#   elemental compositions); precursor isotope fit against the intact formula
# ✔ Isotope patterns for any element from the NIST isotopic composition
#   table (cycfrag_isotopes.py)
# ✔ FASTA reading / search (read_fasta, search_fasta; not in the GUI)
# ✔ Backbone-atom PTMs (v0.1.9): backbone_N / backbone_C library columns move
#   a modification with its amide N (c/z cuts) or carbonyl C (a/x cuts)
# ✔ Metal adducts (v0.1.10): optional Na+ / K+ search for fragments and the
#   precursor ('adducts', 'max_adduct_ions'); decoys searched the same way
# ✔ Charge-carrier toggles (v0.1.11): any of +H, +Na, +K and a custom cation
#   formula ('charge_carriers', 'custom_adduct'); +H can be switched off

__version__ = '0.1.11'

import pandas as pd
import numpy as np
import math
import os
import itertools
import re
from scipy.stats import binom
from collections import Counter
import plotly.graph_objects as go

# ---------------- FIXED CHEMISTRY (not user-configurable) ----------------
# Ion-type labels. a/b/c and x/y/z (with their +/-H variants) are the end
# groups at a cleaved amide bond; SH / S* / +S / -S are the end groups on a
# cysteine whose disulfide was cleaved. These are also the header names
# used for the per-PTM applicability flags in the residue library CSV.
N_ION_LABELS = ['a', 'a+1', 'b', 'c', 'c-1', 'c+1']
C_ION_LABELS = ['x', 'x+1', 'y', 'y-1', 'y-2', 'z', 'z-1', 'z+1']
SS_END_LABELS = ['SH', 'S•', '+S', '-S']
DISULFIDE_LABELS = ['+S', '-S']
ALL_ION_LABELS = N_ION_LABELS + C_ION_LABELS + SS_END_LABELS

# Linear-ion mass/formula offsets relative to the residue sum (b = residues,
# y = residues + H2O, ...). The fragment engine converts these into end
# groups by removing the original terminal group (see ABC_END / XYZ_END).
N_ION_DELTAS = [
    ('a',   -27.9949,    {'C':-1,'O':-1}),
    ('a+1', -26.987075,  {'C':-1,'O':-1,'H':1}),
    ('b',    0.0,        {}),
    ('c',    17.026549,  {'N':1,'H':3}),
    ('c-1',  16.018549,  {'N':1,'H':2}),
    ('c+1',  18.034549,  {'N':1,'H':4}),
]
C_ION_DELTAS = [
    ('x',    43.989830,  {'C':1,'O':2}),
    ('x+1',  44.997655,  {'C':1,'O':2,'H':1}),
    ('y',    18.010565,  {'H':2,'O':1}),
    ('y-1',  17.00274,   {'H':1,'O':1}),
    ('y-2',  15.994915,  {'O':1}),
    ('z',    1.991841,   {'O':1,'N':-1}),
    ('z-1',  0.983841,   {'O':1,'N':-1,'H':-1}),
    ('z+1',  2.999841,   {'O':1,'N':-1,'H':1}),
]

# Hydrogen-shift families: end groups that differ only by whole H atoms
# (a/a+1, c-1/c/c+1, x/x+1, y-2/y-1/y, z-1/z/z+1, and SH/S* on a released
# cysteine). The selected members of a family define which hydrogen-shifted
# envelopes the isotope fit allows (see hydrogen_shifts_for()).
ION_H_COUNT = {label: f.get('H', 0) for label, _, f in N_ION_DELTAS + C_ION_DELTAS}
ION_H_COUNT.update({'SH': 0, 'S•': -1})

def ion_family(label):
    if label in ('SH', 'S•'):
        return 'S'
    return label.rstrip('+-0123456789') if label in ION_H_COUNT else label

def family_shifts(label, selected):
    """H-count offsets from `label` to every selected ion type in its family
    (always includes 0, the assigned type itself)."""
    if label not in ION_H_COUNT:
        return {0}
    fam = ion_family(label)
    return {0} | {ION_H_COUNT[o] - ION_H_COUNT[label]
                  for o in selected if o in ION_H_COUNT and ion_family(o) == fam}

def hydrogen_shifts_for(ion_labels, selected):
    """Possible whole-H offsets for a fragment with several end groups: the
    sum of one offset per end."""
    shifts = {0}
    for label in ion_labels:
        shifts = {a + b for a in shifts for b in family_shifts(label, selected)}
    return tuple(sorted(shifts))

# Bond chemistries available for an explicit branch attachment.
BOND_TYPES = {
    'amide':     {'mass': -18.010565, 'formula': {'H':-2,'O':-1}},  # isopeptide / standard amide, -H2O
    'ester':     {'mass': -18.010565, 'formula': {'H':-2,'O':-1}},  # -H2O
    'thioether': {'mass': -18.010565, 'formula': {'H':-2,'O':-1}},  # dehydro-residue + thiol addition, net -H2O
    'disulfide': {'mass': -2.015650,  'formula': {'H':-2}},         # 2x Cys-SH -> Cys-S-S-Cys, -2H
}

# 'name' (optional) is the full residue / modification name, for people
# reading the CSV only -- the code ignores it.
RESERVED_LIBRARY_COLUMNS = {'record_type', 'code', 'name', 'mass', 'backbone_N', 'backbone_C'}

# Backbone-atom PTM positions (residue library columns backbone_N /
# backbone_C, 1/0, blank = 0). A PTM flagged backbone_N sits on the residue's
# amide nitrogen (e.g. N-methylation), backbone_C on its carbonyl C(=O).
# Such a PTM goes with whichever piece keeps that atom when the adjacent
# amide bond is cleaved (residue k | residue k+1, bond N(k+1) side):
#   a/x  (Calpha(k)-C(k) cut):    C(k) leaves the a piece, joins the x piece
#   b/y  (C(k)-N(k+1) cut):       nothing moves
#   c/z  (N(k+1)-Calpha(k+1) cut): N(k+1) leaves the z piece, joins the c piece
# Unflagged PTMs (side chain, Calpha, termini) always stay with their residue.
BACKBONE_PTM_RULES = {   # (end role, ion family) -> (flag, residue at the cut, +1 gain / -1 loss)
    ('abc', 'c'): ('backbone_N', 'v', +1),
    ('xyz', 'z'): ('backbone_N', 'v', -1),
    ('abc', 'a'): ('backbone_C', 'u', -1),
    ('xyz', 'x'): ('backbone_C', 'u', +1),
}

# ---------------- PER-RUN STATE ----------------
# Reassigned at the top of each run_analysis() call from that run's
# settings (residue library, coverage weight), so the GUI can run repeated
# analyses with different libraries without reloading the module.
AA_MASSES = {}
AA_FORMULAS = {}
PTM_LIBRARY = {}
coverage_weight_factor = 1.0

# ---------------- RESIDUE / PTM LIBRARY (CSV-driven) ----------------
def load_residue_library(path):
    """Load amino acids and PTMs from an editable CSV. Any column that
    isn't a reserved metadata column (record_type/code/name/mass) or a known
    ion-type label is treated as an element symbol -- so users can add new
    elements (e.g. halogens) just by adding a column, no code changes.
    PTM rows use the ion-type-label columns as 1/0 flags for whether that
    PTM's mass/formula applies when generating that fragment type; a blank
    cell defaults to 1 (applies everywhere). Optional backbone_N /
    backbone_C columns (1/0, blank = 0) mark a PTM that sits on the residue's
    amide N or carbonyl C, so it follows that atom across a/x and c/z cuts
    (see BACKBONE_PTM_RULES); libraries without these columns still load."""
    lib = pd.read_csv(path, dtype=str)
    lib.columns = [str(c).strip() for c in lib.columns]
    element_cols = [c for c in lib.columns if c not in RESERVED_LIBRARY_COLUMNS and c not in ALL_ION_LABELS]

    aa_masses, aa_formulas, ptm_library = {}, {}, {}
    for _, row in lib.iterrows():
        record_type = str(row['record_type']).strip().lower()
        code = str(row['code']).strip()
        mass = float(row['mass'])

        formula = {}
        for el in element_cols:
            val = row.get(el)
            if pd.notna(val) and str(val).strip() != '' and float(val) != 0:
                formula[el] = int(float(val))

        if record_type == 'amino_acid':
            aa_masses[code] = mass
            aa_formulas[code] = formula
        elif record_type == 'ptm':
            applies_to = {}
            for label in ALL_ION_LABELS:
                val = row.get(label)
                if pd.isna(val) or str(val).strip() == '':
                    applies_to[label] = True
                else:
                    applies_to[label] = bool(int(float(val)))
            backbone = {}
            for col in ('backbone_N', 'backbone_C'):
                val = row.get(col)
                backbone[col] = bool(pd.notna(val) and str(val).strip() != '' and int(float(val)))
            if backbone['backbone_N'] and backbone['backbone_C']:
                raise ValueError(f"PTM '{code}' in {path}: set backbone_N or backbone_C, not both")
            ptm_library[code] = {'mass': mass, 'formula': formula, 'applies_to': applies_to, **backbone}
        else:
            print(f"Warning: unrecognized record_type '{row['record_type']}' for code '{code}' in "
                  f"{path} -- row skipped")

    return aa_masses, aa_formulas, ptm_library

# ---------------- ELEMENTAL FORMULA HELPERS ----------------
def add_formula(a, b):
    out = dict(a)
    for el, cnt in b.items():
        out[el] = out.get(el, 0) + cnt
    return out

def format_formula(formula):
    if not formula:
        return ''
    order = ['C', 'H'] + sorted(el for el in formula if el not in ('C', 'H'))
    parts = []
    for el in order:
        cnt = formula.get(el, 0)
        if cnt == 0:
            continue
        if cnt < 0:
            print(f"Warning: negative element count in formula ({el}={cnt}) -- check PTM/bond/ion deltas")
        parts.append(el if cnt == 1 else f"{el}{cnt}")
    return ''.join(parts)

# ---------------- FILE READER ----------------
def file_read(path):
    header_row = None
    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
        for i, line in enumerate(f):
            l = line.lower()
            if ('mass' in l or 'm/z' in l or 'mz' in l) and ('intensity' in l or 'abundance' in l):
                header_row = i
                break

    df = pd.read_csv(path, header=header_row)
    df.columns = [str(c).strip().lower() for c in df.columns]

    mass_col = next((c for c in df.columns if any(x in c for x in ['mass','m/z','mz'])), None)
    int_col = next((c for c in df.columns if any(x in c for x in ['intensity','abundance','height'])), None)

    df['Mass'] = pd.to_numeric(df[mass_col], errors='coerce')
    df['Intensity'] = pd.to_numeric(df[int_col], errors='coerce').fillna(0) if int_col else 1

    df = df.dropna(subset=['Mass'])

    # RelIntensity: linear % of the most intense peak (for the intensity
    # threshold); Intensity: log-normalized, used for everything else
    max_linear = df['Intensity'].max()
    df['RelIntensity'] = 100.0 * df['Intensity'] / max_linear if max_linear > 0 else 100.0
    df['Intensity'] = np.log1p(df['Intensity'])
    df['Intensity'] /= df['Intensity'].max()

    return df[['Mass', 'Intensity', 'RelIntensity']].reset_index(drop=True)

# ---------------- SEQUENCE / PTM PARSING ----------------
def parse_inline_sequence(raw_seq):
    """Split e.g. 'fCFwKTCT(Alcohol)' into the plain (uppercase) letters,
    a list of (1-indexed position, ptm_name) pairs from inline '(Name)' tags,
    and the positions of D-amino acids (written as lowercase letters, e.g.
    f = D-Phe). D configuration is for display only -- same mass."""
    plain, inline_ptms, d_positions = [], [], []
    i = 0
    while i < len(raw_seq):
        ch = raw_seq[i]
        if ch.isalpha():
            plain.append(ch.upper())
            if ch.islower():
                d_positions.append(len(plain))
            i += 1
            if i < len(raw_seq) and raw_seq[i] == '(':
                close = raw_seq.index(')', i)
                inline_ptms.append((len(plain), raw_seq[i+1:close]))
                i = close + 1
        else:
            i += 1
    return ''.join(plain), inline_ptms, d_positions

def build_residue_profile(plain_seq, ptm_list, d_positions=()):
    """Per-residue list of {'aa','mass','formula','ptms','is_d'} dicts.
    'mass' and 'formula' are the PTM-free residue values; 'ptms' holds any
    PTMs attached there (with their own mass/formula/applies_to)."""
    ptm_by_pos = {}
    for pos, name in ptm_list:
        if name not in PTM_LIBRARY:
            raise ValueError(f"Unknown modification '{name}' at position {pos} -- add it to the residue library")
        ptm_by_pos.setdefault(int(pos), []).append(name)
    d_set = {int(p) for p in d_positions}

    profile = []
    for i, aa in enumerate(plain_seq, 1):
        if aa not in AA_MASSES:
            raise ValueError(f"Unknown residue '{aa}' at position {i} -- add it to the residue library")
        ptms_here = []
        for name in ptm_by_pos.get(i, []):
            mod = PTM_LIBRARY[name]
            ptms_here.append({'name': name, 'mass': mod['mass'], 'formula': mod['formula'],
                               'applies_to': mod['applies_to'],
                               'backbone_N': mod.get('backbone_N', False),
                               'backbone_C': mod.get('backbone_C', False)})
        profile.append({'aa': aa, 'mass': AA_MASSES[aa], 'formula': dict(AA_FORMULAS[aa]),
                        'ptms': ptms_here, 'is_d': i in d_set})
    return profile

def display_sequence(profile):
    """Sequence as entered style: D-amino acids lowercase."""
    return ''.join(r['aa'].lower() if r.get('is_d') else r['aa'] for r in profile)

# ---------------- MOLECULE TOPOLOGY ----------------
# A peptide is modeled as a graph: one node per residue, and one edge per
# bond that holds residues together --
#   'pep'  backbone amide bond, from the residue on its CO side (u) to the
#          residue on its NH side (v); cleavable. Main-chain bond k joins
#          residue k and k+1; a head-to-tail closure is bond L (L -> 1).
#   'ss'   disulfide between two cysteines; cleavable (S-S cleavage
#          variants) unless disabled; -2H while intact.
#   'link' non-disulfide cross-link (amide/isopeptide, ester, thioether)
#          between side chains or a side chain and a terminus, within the
#          main chain or to an extra chain; not cleaved; carries the bond
#          chemistry's condensation delta while intact.
# Extra chains (B, C, ...) are linear peptides with their own termini,
# joined to the main chain (or each other) by disulfides and/or links.
# A chain that isn't closed head-to-tail keeps its termini: N-terminal H on
# its first residue and C-terminal OH on its last (terminal modifications
# such as Acetyl, Amidation or Alcohol are PTMs on those residues).
#
# A fragment is a connected piece released by cleaving up to max_cleavages
# bonds (default: one more than the number of rings, at least two).
# Its mass is the residue sum plus: the termini it contains, -2H for each
# intact disulfide (and the link delta for an intact branch link), and one
# end group per cleaved bond at its boundary --
#   a/b/c-type end where the fragment is on the CO side of a cut amide,
#   x/y/z-type end where it is on the NH side,
#   SH / S* / +S / -S on a cysteine whose disulfide was cleaved.
# The a/b/c and x/y/z end groups are the familiar linear-ion offsets with
# the original terminal group taken out (b = -H, y = +H, ...), so a linear b
# ion (N-terminus + b end) = residue sum and a linear y ion (y end +
# C-terminal OH) = residue sum + H2O, exactly as usual, while internal and
# head-to-tail ring fragments get no terminal groups they don't contain.
H_MASS = 1.00782503207
OH_MASS = 17.00273965
S_MASS = 31.97207069
N_TERMINUS = (H_MASS, {'H': 1})
C_TERMINUS = (OH_MASS, {'O': 1, 'H': 1})
SS_INTACT = (-2 * H_MASS, {'H': -2})

ABC_END = {label: (mass - H_MASS, add_formula(f, {'H': -1})) for label, mass, f in N_ION_DELTAS}
XYZ_END = {label: (mass - OH_MASS, add_formula(f, {'O': -1, 'H': -1})) for label, mass, f in C_ION_DELTAS}
# Released cysteine after disulfide cleavage, relative to a free-thiol Cys
# residue: thiol, thiyl radical, persulfide (+S) and sulfur loss (-S).
SS_END = {'SH': (0.0, {}), 'S•': (-H_MASS, {'H': -1}), '+S': (S_MASS, {'S': 1}), '-S': (-S_MASS, {'S': -1})}

TOPOLOGIES = ('auto', 'disulfide', 'head_to_tail', 'linear')

# Chains: A is the main chain; extra chains (attached through disulfides or
# cross-links) are B, C, ... Residues are referenced as '7' or 'A7' (main
# chain residue 7) and 'B2' (residue 2 of chain B).
CHAIN_NAMES = 'ABCDEFGHIJ'

def parse_residue_ref(ref, chain_lengths):
    """'7', 7 or 'A7' -> (0, 7); 'B2' -> (1, 2). 1-based positions."""
    text = str(ref).strip().upper().replace(':', '').replace(' ', '')
    if not text:
        raise ValueError("Empty residue reference")
    if text[0].isalpha():
        ci, num = CHAIN_NAMES.find(text[0]), text[1:]
    else:
        ci, num = 0, text
    if ci < 0 or ci >= len(chain_lengths):
        raise ValueError(f"Residue '{ref}': no chain {text[0]} (chains: {CHAIN_NAMES[:len(chain_lengths)]})")
    try:
        pos = int(num)
    except ValueError:
        raise ValueError(f"Residue '{ref}' is not a position like 7 or B2") from None
    if not 1 <= pos <= chain_lengths[ci]:
        raise ValueError(f"Residue '{ref}' is outside chain {CHAIN_NAMES[ci]} (1-{chain_lengths[ci]})")
    return ci, pos

def residue_ref_text(ref, letter=''):
    """(0, 7) -> '7' (or 'C7' with letter='C'); (1, 2) -> 'B2' / 'B:C2'."""
    ci, pos = ref
    return f"{letter}{pos}" if ci == 0 else (f"{CHAIN_NAMES[ci]}:{letter}{pos}" if letter else f"{CHAIN_NAMES[ci]}{pos}")

def resolve_topology(plain_seq, cyclization='auto', disulfide_pair=None, disulfide_pairs=None, chain_seqs=()):
    """(topology, [disulfides]) for a peptide. The topology is the main
    chain's backbone: 'head_to_tail' (closed ring) or open with termini
    ('disulfide' / 'linear'). Disulfides are ((chain, pos), (chain, pos))
    pairs from disulfide_pairs (residue references, see parse_residue_ref;
    any number, within or between chains) or the single disulfide_pair.
    'auto': the given disulfides, else one between the first and last main
    chain Cys when there are at least two, else a head-to-tail ring.
    'disulfide' without given pairs also uses the first and last Cys.
    'head_to_tail' and 'linear' keep any given disulfides (e.g. a cyclotide:
    head-to-tail backbone plus three disulfides)."""
    seqs = [plain_seq] + list(chain_seqs)
    lengths = [len(s) for s in seqs]
    pairs = [tuple(p) for p in (disulfide_pairs or []) if p and all(str(x).strip() not in ('', '0') for x in p)]
    if not pairs and disulfide_pair and all(int(x or 0) > 0 for x in disulfide_pair):
        pairs = [tuple(disulfide_pair)]
    cys = [i + 1 for i, aa in enumerate(plain_seq) if aa == 'C']
    if cyclization == 'auto':
        cyclization = 'disulfide' if pairs or len(cys) >= 2 else 'head_to_tail'
    if cyclization not in TOPOLOGIES:
        raise ValueError(f"Unknown cyclization '{cyclization}' (use one of {TOPOLOGIES})")
    if cyclization == 'disulfide' and not pairs:
        if len(cys) < 2:
            raise ValueError("Disulfide cyclization needs two cysteines in the sequence")
        pairs = [(cys[0], cys[-1])]
    bonds, used = [], {}
    for a, b in pairs:
        ra, rb = parse_residue_ref(a, lengths), parse_residue_ref(b, lengths)
        for r in (ra, rb):
            if seqs[r[0]][r[1] - 1] != 'C':
                raise ValueError(f"Disulfide residue {residue_ref_text(r)} is not a cysteine "
                                 f"({seqs[r[0]][r[1] - 1]})")
            if r in used:
                raise ValueError(f"Cys {residue_ref_text(r)} is in two disulfides "
                                 f"({used[r]} and {residue_ref_text(ra)}-{residue_ref_text(rb)})")
        if ra == rb:
            raise ValueError("The two disulfide cysteines must be different residues")
        for r in (ra, rb):
            used[r] = f"{residue_ref_text(ra)}-{residue_ref_text(rb)}"
        bonds.append(tuple(sorted((ra, rb))))
    return cyclization, bonds

def resolve_links(links, chain_lengths):
    """Non-disulfide cross-links [{'type', 'a', 'b'}] with residue references
    resolved to (chain, pos)."""
    out = []
    for link in links or []:
        kind = link.get('type', 'amide')
        if kind not in BOND_TYPES or kind == 'disulfide':
            raise ValueError(f"Unknown cross-link type '{kind}' (use {[k for k in BOND_TYPES if k != 'disulfide']}; "
                             f"disulfides go in the disulfide list)")
        ra, rb = parse_residue_ref(link['a'], chain_lengths), parse_residue_ref(link['b'], chain_lengths)
        if ra == rb:
            raise ValueError(f"A {kind} cross-link needs two different residues")
        out.append({'type': kind, 'a': ra, 'b': rb})
    return out

def build_molecule(profiles, topology, ss_bonds, ss_cleavable=True, links=()):
    """Graph for one peptide (see the section comment). profiles: the main
    chain's residue profile, or a list [main, chain B, chain C, ...]; nodes
    are numbered chain by chain. ss_bonds / links use (chain, pos)
    references (plain (i, j) main-chain disulfide pairs are accepted too).
    Extra chains are linear with their own termini."""
    if profiles and isinstance(profiles[0], dict):
        profiles = [profiles]
    offsets, n = [], 0
    for prof in profiles:
        offsets.append(n)
        n += len(prof)
    node_of = lambda ref: offsets[ref[0]] + ref[1] - 1
    L = len(profiles[0])
    nodes, edges, termini = [], [], []
    for ci, prof in enumerate(profiles):
        name = 'main' if ci == 0 else CHAIN_NAMES[ci]
        o = offsets[ci]
        nodes += [dict(r, chain=name, ci=ci, pos=i + 1) for i, r in enumerate(prof)]
        for k in range(1, len(prof)):
            edges.append({'kind': 'pep', 'u': o + k - 1, 'v': o + k, 'cleavable': True,
                          'bond': k if ci == 0 else None, 'chain': name, 'cbond': k})
        if ci == 0 and topology == 'head_to_tail' and L > 1:
            edges.append({'kind': 'pep', 'u': L - 1, 'v': 0, 'cleavable': True, 'bond': L, 'chain': name,
                          'cbond': L})
        else:
            termini += [(o, N_TERMINUS), (o + len(prof) - 1, C_TERMINUS)]
    ss_bonds = [tuple(b if isinstance(b, tuple) else (0, int(b)) for b in pair) for pair in ss_bonds]
    for ra, rb in ss_bonds:
        edges.append({'kind': 'ss', 'u': node_of(ra), 'v': node_of(rb), 'cleavable': bool(ss_cleavable),
                      'bond': None, 'intact': SS_INTACT})
    for link in links:
        bond = BOND_TYPES[link['type']]
        edges.append({'kind': 'link', 'type': link['type'], 'u': node_of(link['a']), 'v': node_of(link['b']),
                      'cleavable': False, 'bond': None, 'intact': (bond['mass'], bond['formula'])})
    for idx, e in enumerate(edges):
        e['id'] = idx
    return {'nodes': nodes, 'edges': edges, 'termini': termini, 'L': L, 'topology': topology,
            'ss_pairs': [(a[1], b[1]) for a, b in ss_bonds if a[0] == 0 and b[0] == 0],
            'ss_bonds': ss_bonds, 'links': list(links), 'chain_lengths': [len(p) for p in profiles]}

def molecule_cycles(mol):
    """Independent rings in the molecule graph (edges - nodes + components)."""
    n = len(mol['nodes'])
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for e in mol['edges']:
        parent[find(e['u'])] = find(e['v'])
    components = len({find(a) for a in range(n)})
    return len(mol['edges']) - n + components, components

def auto_max_cleavages(mol, cap=4):
    """Bonds to cleave per fragment: one more than the number of rings (two
    for a single ring -- enough to release any piece of it), at most cap."""
    cycles, _ = molecule_cycles(mol)
    return int(min(cap, max(2, cycles + 1)))

_FRAGMENT_CACHE = {}

def enumerate_fragments(mol, max_cleavages=2):
    """Every distinct fragment released by cleaving 1..max_cleavages bonds:
    a list of (node frozenset, [(edge, role, display_pos, (chain, chain_pos))],
    [terminus], [intact edge]). display_pos is the main-chain bond/Cys
    position (None on other chains); (chain, chain_pos) is the bond index /
    Cys position within that end's own chain. Pieces with a cleaved bond
    inside them (a ring opened within the fragment) and the whole molecule
    are left out; a fragment is identified by its residue set, which also
    fixes its cut ends. Cached by graph structure (decoys share it)."""
    from itertools import combinations
    n = len(mol['nodes'])
    edges = mol['edges']
    signature = (n, tuple((e['kind'], e.get('type'), e['u'], e['v'], e['cleavable']) for e in edges),
                 tuple((i, round(t[0], 6)) for i, t in mol['termini']), max_cleavages,
                 tuple((nd['chain'], nd['pos']) for nd in mol['nodes']))
    if signature in _FRAGMENT_CACHE:
        return _FRAGMENT_CACHE[signature]
    cleavable = [e for e in edges if e['cleavable']]
    seen, out = set(), []
    for r in range(1, max_cleavages + 1):
        for cut in combinations(cleavable, r):
            cut_ids = {e['id'] for e in cut}
            parent = list(range(n))

            def find(a):
                while parent[a] != a:
                    parent[a] = parent[parent[a]]
                    a = parent[a]
                return a
            for e in edges:
                if e['id'] not in cut_ids:
                    ra, rb = find(e['u']), find(e['v'])
                    if ra != rb:
                        parent[ra] = rb
            comps = {}
            for a in range(n):
                comps.setdefault(find(a), set()).add(a)
            if len(comps) == 1:
                continue
            for comp in comps.values():
                if any(e['u'] in comp and e['v'] in comp for e in cut):
                    continue
                key = frozenset(comp)
                if key in seen:
                    continue
                seen.add(key)
                ends = []
                for e in cut:
                    if (e['u'] in comp) == (e['v'] in comp):
                        continue
                    if e['kind'] == 'pep':
                        role = 'abc' if e['u'] in comp else 'xyz'
                        ends.append((e, role, e['bond'], (e['chain'], e['cbond'])))
                    else:
                        node = mol['nodes'][e['u'] if e['u'] in comp else e['v']]
                        ends.append((e, 'ss', node['pos'] if node['chain'] == 'main' else None,
                                     (node['chain'], node['pos'])))
                termini = [t for node_idx, t in mol['termini'] if node_idx in comp]
                intact = [e for e in edges if 'intact' in e and e['id'] not in cut_ids
                          and e['u'] in comp and e['v'] in comp]
                out.append((key, ends, termini, intact))
    if len(_FRAGMENT_CACHE) > 8:
        _FRAGMENT_CACHE.clear()
    _FRAGMENT_CACHE[signature] = out
    return out

def _segments(positions, L, wrap):
    """Maximal runs of 1-based main-chain positions (wrapping past L for a
    head-to-tail ring), each as (start, end)."""
    pos = set(positions)
    if not pos:
        return []
    if wrap and len(pos) < L:
        starts = [p for p in pos if (p - 1 if p > 1 else L) not in pos]
    else:
        starts = [p for p in pos if p - 1 not in pos]
    runs = []
    for s in sorted(starts):
        e = s
        while True:
            nxt = e + 1 if e < L else (1 if wrap else None)
            if nxt is None or nxt not in pos or nxt == s:
                break
            e = nxt
        runs.append((s, e))
    return runs

def fragment_label(mol, comp):
    """Human-readable residue ranges, e.g. '1-4', '7-2' (wrapping), '1-2+7-8',
    with residues of other chains prefixed by the chain, e.g. 'B1-3'."""
    nodes = mol['nodes']
    main = [nodes[i]['pos'] for i in comp if nodes[i]['chain'] == 'main']
    parts = [f"{s}-{e}" if s != e else f"{s}" for s, e in _segments(main, mol['L'], mol['topology'] == 'head_to_tail')]
    for name in CHAIN_NAMES[1:len(mol.get('chain_lengths', [0, 0]))]:
        chain = [nodes[i]['pos'] for i in comp if nodes[i]['chain'] == name]
        parts += [f"{name}{s}-{e}" if s != e else f"{name}{s}" for s, e in _segments(chain, 10 ** 6, False)]
    return '+'.join(parts)

class FragmentChemistry:
    """Lazy elemental formula of one fragment's residues, termini and intact
    bonds; PTMs are added per end-group combination (their applies_to
    rules), so the formula is only built for the rows that need it."""
    __slots__ = ('nodes', 'comp', 'fixed', '_base', 'end_edges')

    def __init__(self, nodes, comp, fixed, end_edges=()):
        self.nodes, self.comp, self.fixed, self._base = nodes, comp, fixed, None
        self.end_edges = end_edges

    def formula(self, labels):
        if self._base is None:
            self._base = dict(self.fixed)
            for i in self.comp:
                self._base = add_formula(self._base, self.nodes[i]['formula'])
        f = self._base
        for i in self.comp:
            for p in self.nodes[i]['ptms']:
                if all(p['applies_to'].get(lab, True) for lab in labels):
                    f = add_formula(f, p['formula'])
        if self.end_edges:
            f = add_formula(f, backbone_ptm_shift(self.nodes, self.end_edges, labels)[1])
        return f

def backbone_ptm_shift(nodes, end_edges, labels):
    """(mass, formula) correction for backbone-atom PTMs (backbone_N /
    backbone_C, see BACKBONE_PTM_RULES) at one fragment's cut ends.
    end_edges: per end, in the same order as labels, (role, u, v) with u/v
    the residues on the CO / NH side of a cut amide bond (u = v = None for
    disulfide ends). Gains are PTMs on the residue across the cut that the
    fragment keeps the atom of; losses are PTMs on the fragment's own end
    residue whose atom left with the other piece. A PTM's applies_to flags
    are honored here too, exactly as for PTMs inside the fragment."""
    mass, formula = 0.0, {}
    for lab, (role, u, v) in zip(labels, end_edges):
        rule = BACKBONE_PTM_RULES.get((role, ion_family(lab)))
        if rule is None or u is None:
            continue
        flag, side, sign = rule
        for p in nodes[u if side == 'u' else v]['ptms']:
            if p.get(flag) and all(p['applies_to'].get(l, True) for l in labels):
                mass += sign * p['mass']
                formula = add_formula(formula, {el: sign * n for el, n in p['formula'].items()})
    return mass, formula

_LIBRARY_TEMPLATES = {}

def _library_template(mol, abc_labels, xyz_labels, ss_labels, max_cleavages):
    """The residue-independent part of a fragment library (cached per graph
    structure, so decoys only recompute masses): per row the fragment index,
    end-group labels and their summed delta; per fragment its nodes and
    termini/intact-bond delta. End-group combinations are shared by all
    fragments with the same kinds of ends, so rows are assembled by
    indexing rather than one at a time."""
    from itertools import product
    frags = enumerate_fragments(mol, max_cleavages)
    key = (id(frags), tuple(abc_labels), tuple(xyz_labels), tuple(ss_labels))
    if key in _LIBRARY_TEMPLATES and _LIBRARY_TEMPLATES[key]['frags'] is frags:
        return _LIBRARY_TEMPLATES[key]
    nodes = mol['nodes']
    options = {'abc': [(l, ABC_END[l]) for l in abc_labels], 'xyz': [(l, XYZ_END[l]) for l in xyz_labels],
               'ss': [(l, SS_END[l]) for l in ss_labels]}
    role_order = {'abc': 0, 'xyz': 1, 'ss': 2}

    # end-group combinations per role signature, e.g. ('abc', 'xyz', 'ss')
    combo_labels, combo_mass, combo_formula, combo_text, combo_first = [], [], [], [], []
    signatures = {}

    def combos_for(roles):
        if roles not in signatures:
            ids = []
            for combo in product(*(options[r] for r in roles)):
                labels = tuple(lab for lab, _ in combo)
                f = {}
                for _, d in combo:
                    f = add_formula(f, d[1])
                ids.append(len(combo_labels))
                combo_labels.append(labels)
                combo_mass.append(sum(d[0] for _, d in combo))
                combo_formula.append(f)
                combo_text.append('/'.join(labels) if labels else '-')
                combo_first.append(tuple(next((lab for lab, ro in zip(labels, roles) if ro == r), '')
                                         for r in ('abc', 'xyz', 'ss')))
            signatures[roles] = np.array(ids, dtype=int)
        return signatures[roles]

    frag_rows = []          # per fragment: dict of fragment-level values
    row_frag, row_combo = [], []
    for comp, ends, termini, intact in frags:
        if any(not options[role] for _, role, _, _ in ends):
            continue
        ends = sorted(ends, key=lambda t: role_order[t[1]])
        roles = tuple(role for _, role, _, _ in ends)
        ids = combos_for(roles)
        fi = len(frag_rows)
        comp_sorted = tuple(sorted(comp))
        fixed_mass, fixed_formula = 0.0, {}
        for m, f in termini + [e['intact'] for e in intact]:
            fixed_mass += m
            fixed_formula = add_formula(fixed_formula, f)
        first_pos = lambda r: next((pos for _, ro, pos, _ in ends if ro == r and pos is not None), np.nan)
        frag_rows.append({
            'nodes': comp_sorted, 'fixed_mass': fixed_mass, 'fixed_formula': fixed_formula,
            'site': ','.join(str(i) for i in comp_sorted), 'fragment': fragment_label(mol, comp),
            'n_res': len(comp), 'n_combos': len(ids),
            'cut_abc': first_pos('abc'), 'cut_xyz': first_pos('xyz'), 'ss_cys': first_pos('ss'),
            'main_pos': tuple(sorted(nodes[i]['pos'] for i in comp if nodes[i]['chain'] == 'main')),
            'chain_pos': tuple(sorted((nodes[i]['chain'], nodes[i]['pos']) for i in comp
                                      if nodes[i]['chain'] != 'main')),
            'ends': [(role, pos, cp) for _, role, pos, cp in ends],
            'end_edges': tuple((role, e['u'], e['v']) if e['kind'] == 'pep' else (role, None, None)
                               for e, role, _, _ in ends)})
        row_frag.append(np.full(len(ids), fi))
        row_combo.append(ids)
    row_frag = np.concatenate(row_frag) if row_frag else np.zeros(0, dtype=int)
    row_combo = np.concatenate(row_combo) if row_combo else np.zeros(0, dtype=int)

    def frag_col(name, dtype=object):
        arr = np.empty(len(frag_rows), dtype=dtype)
        arr[:] = [fr[name] for fr in frag_rows]
        return arr[row_frag]

    def combo_col(values):
        arr = np.empty(len(values), dtype=object)
        arr[:] = values
        return arr[row_combo]

    ends_of = [fr['ends'] for fr in frag_rows]
    end_list = np.empty(len(row_frag), dtype=object)
    end_list[:] = [[(lab, role, pos) for lab, (role, pos, _) in zip(combo_labels[c], ends_of[f])]
                   for f, c in zip(row_frag, row_combo)]
    chain_ends = np.empty(len(row_frag), dtype=object)
    chain_ends[:] = [[(lab, role, cp[0], cp[1]) for lab, (role, _, cp) in zip(combo_labels[c], ends_of[f])]
                     for f, c in zip(row_frag, row_combo)]
    first = np.array(combo_first, dtype=object).reshape(-1, 3) if combo_first else np.empty((0, 3), dtype=object)
    df = pd.DataFrame({
        'site': frag_col('site'), 'fragment': frag_col('fragment'), 'n_res': frag_col('n_res', int),
        'n_combos': frag_col('n_combos', int), 'ion_combo': combo_col(combo_text),
        'ion_n': first[row_combo, 0] if len(first) else combo_col([]), 'ion_c': first[row_combo, 1] if len(first) else combo_col([]),
        'ion_s': first[row_combo, 2] if len(first) else combo_col([]),
        'cut_abc': frag_col('cut_abc', float), 'cut_xyz': frag_col('cut_xyz', float),
        'ss_cys': frag_col('ss_cys', float), '_ends': end_list, '_main_pos': frag_col('main_pos'),
        '_chain_ends': chain_ends, '_chain_pos': frag_col('chain_pos'), '_end_formula': combo_col(combo_formula)})
    template = {
        'frags': frags, 'df': df, 'frag_nodes': [fr['nodes'] for fr in frag_rows],
        'frag_fixed_mass': np.array([fr['fixed_mass'] for fr in frag_rows]),
        'frag_fixed_formula': [fr['fixed_formula'] for fr in frag_rows], 'combo_labels': combo_labels,
        'frag_end_edges': [fr['end_edges'] for fr in frag_rows],
        'row_frag': row_frag, 'row_combo': row_combo,
        'row_end_mass': np.array(combo_mass, dtype=float)[row_combo] if combo_mass else np.zeros(0),
    }
    if frag_rows:
        template['flat_nodes'] = np.concatenate([np.array(c, dtype=int) for c in template['frag_nodes']])
        template['frag_starts'] = np.cumsum([0] + [len(c) for c in template['frag_nodes'][:-1]])
    if len(_LIBRARY_TEMPLATES) > 8:
        _LIBRARY_TEMPLATES.clear()
    _LIBRARY_TEMPLATES[key] = template
    return template

def build_fragment_library(mol, abc_labels, xyz_labels, ss_labels, max_cleavages=2):
    """One row per (fragment, end-group combination): theoretical neutral
    mass plus everything scoring and plotting need. The structure-only part
    comes from a cached template (shared by decoys with the same topology);
    masses are computed vectorized from this molecule's residues and PTMs.
    Formulas are carried as two parts (_base_formula: a lazy
    FragmentChemistry per fragment, _end_formula per combination) and only
    merged by finalize_formula() for matched rows. _chain_ends / _chain_pos
    describe the ends and residues on every chain (for the fragment map's
    extra-chain rows)."""
    t = _library_template(mol, abc_labels, xyz_labels, ss_labels, max_cleavages)
    df = t['df'].copy(deep=False)
    nodes = mol['nodes']
    if df.empty:
        return df.assign(residues=pd.Series(dtype=object), mass=pd.Series(dtype=float),
                         _base_formula=pd.Series(dtype=object))
    node_mass = np.array([nd['mass'] for nd in nodes])
    frag_mass = np.add.reduceat(node_mass[t['flat_nodes']], t['frag_starts']) + t['frag_fixed_mass']
    row_frag = t['row_frag']
    mass = frag_mass[row_frag] + t['row_end_mass']

    # PTMs: added where every end of the combination allows them
    ptm_kinds = {}
    for i, nd in enumerate(nodes):
        for p in nd['ptms']:
            kind = ptm_kinds.setdefault(p['name'], {'ptm': p, 'nodes': []})
            kind['nodes'].append(i)
    for kind in ptm_kinds.values():
        p = kind['ptm']
        per_node = np.zeros(len(nodes))
        np.add.at(per_node, kind['nodes'], 1.0)
        count = np.add.reduceat(per_node[t['flat_nodes']], t['frag_starts'])
        applies = np.array([all(p['applies_to'].get(lab, True) for lab in labels) for labels in t['combo_labels']])
        mass = mass + count[row_frag] * p['mass'] * applies[t['row_combo']]

    # Backbone-atom PTMs (backbone_N / backbone_C): move them across the
    # cut ends that take their atom with the other piece. Only fragments
    # with a cut end next to such a residue need it; their rows are a
    # contiguous block of the library.
    bb_nodes = {i for i, nd in enumerate(nodes) if any(p.get('backbone_N') or p.get('backbone_C') for p in nd['ptms'])}
    frag_end_edges = t['frag_end_edges']
    if bb_nodes:
        row_combo = t['row_combo']
        starts = np.searchsorted(row_frag, np.arange(len(frag_end_edges)), side='left')
        stops = np.searchsorted(row_frag, np.arange(len(frag_end_edges)), side='right')
        mass = np.array(mass, dtype=float)
        for fi, ee in enumerate(frag_end_edges):
            if not any(u in bb_nodes or v in bb_nodes for _, u, v in ee):
                continue
            for r in range(starts[fi], stops[fi]):
                mass[r] += backbone_ptm_shift(nodes, ee, t['combo_labels'][row_combo[r]])[0]
    else:
        frag_end_edges = [()] * len(frag_end_edges)

    letters = np.array([''.join(nodes[i]['aa'] for i in comp) for comp in t['frag_nodes']], dtype=object)
    chem = np.empty(len(t['frag_nodes']), dtype=object)
    chem[:] = [FragmentChemistry(nodes, comp, fixed, ee)
               for comp, fixed, ee in zip(t['frag_nodes'], t['frag_fixed_formula'], frag_end_edges)]
    df.insert(2, 'residues', letters[row_frag])
    df.insert(df.columns.get_loc('ss_cys') + 1, 'mass', mass)
    df['_base_formula'] = chem[row_frag]
    cols = ['site', 'fragment', 'residues', 'n_res', 'n_combos', 'ion_combo', 'ion_n', 'ion_c', 'ion_s',
            'cut_abc', 'cut_xyz', 'ss_cys', 'mass', '_ends', '_main_pos', '_chain_ends', '_chain_pos',
            '_base_formula', '_end_formula']
    return df[cols]

# ---------------- CHARGE CARRIERS / ADDUCTS (v0.1.10, v0.1.11) ----------------
# Deconvolution reports neutral masses assuming every charge is a proton, so
# a fragment carrying a cation X+ (Na+, K+, NH4+, ...) in place of one
# proton deconvolutes to M + (X - H). Its isotope envelope is that of
# formula + X - H (m/z = (M + X - H + z * proton) / z = [M + (z-1)H + X]^z+).
# Carriers: 'H' (the protonated form), 'Na', 'K', or any custom formula of a
# singly charged cation (e.g. 'NH4', 'Li', 'Cs'), written as its neutral
# atoms.
ADDUCT_IONS = {'Na': {'Na': 1, 'H': -1}, 'K': {'K': 1, 'H': -1}}   # built-in metal carriers (formula - H)
PROTONATED = ('', 0.0, {}, 0)   # (label, mass shift, formula delta, number of non-proton carriers)
_ADDUCT_LABEL_FORMULAS = {'': {}}   # every adduct label made so far -> formula delta (for finalize_formula)

def parse_formula(text):
    """'NH4' / 'C2H3N' / 'Na' -> {'N': 1, 'H': 4}. Elements must be in the
    isotope table; a trailing '+' (as in 'NH4+') is ignored."""
    from cycfrag_isotopes import ISOTOPES
    t = (text or '').strip().rstrip('+').replace(' ', '')
    if not t or not re.fullmatch(r'(?:[A-Z][a-z]?\d*)+', t):
        raise ValueError(f"Can't read the adduct formula {text!r} (write it like NH4, Li or C2H3N)")
    f = {}
    for el, n in re.findall(r'([A-Z][a-z]?)(\d*)', t):
        if el not in ISOTOPES:
            raise ValueError(f"Unknown element {el!r} in adduct formula {text!r}")
        f[el] = f.get(el, 0) + int(n or 1)
    if any(v <= 0 for v in f.values()):
        raise ValueError(f"Adduct formula {text!r} needs positive atom counts")
    return f

def formula_mass(formula):
    """Monoisotopic mass of a formula dict (each element's most abundant
    isotope, as in the isotope patterns)."""
    from cycfrag_isotopes import ISOTOPES
    return sum(n * max(ISOTOPES[el], key=lambda iso: iso[1])[0] for el, n in formula.items())

def adduct_states(carriers=('H',), max_ions=1):
    """Charge-carrier states to search: [(label, mass shift, formula delta,
    number of non-proton carriers)]. 'H' in carriers adds the protonated
    state ('' label, no shift); every other carrier (Na, K or a custom
    formula) combines into 1..max_ions ions, e.g. '+Na', '+K', '+2Na',
    '+Na+NH4'. Raises if nothing is selected."""
    names, protonated = [], False
    for c in carriers or []:
        c = (c or '').strip().rstrip('+')
        if not c:
            continue
        if c == 'H':
            protonated = True
        elif c not in names:
            parse_formula(c)   # validate
            names.append(c)
    states = [PROTONATED] if protonated else []
    delta = {c: add_formula(parse_formula(c), {'H': -1}) for c in names}
    for n in range(1, int(max_ions or 0) + 1):
        for combo in itertools.combinations_with_replacement(names, n):
            counts = Counter(combo)
            label = ''.join(f"+{k if k > 1 else ''}{c}" for c, k in counts.items())
            formula = {}
            for c, k in counts.items():
                formula = add_formula(formula, {el: k * v for el, v in delta[c].items()})
            formula = {el: v for el, v in formula.items() if v}
            _ADDUCT_LABEL_FORMULAS[label] = formula
            states.append((label, formula_mass({el: v for el, v in formula.items() if v > 0})
                           - formula_mass({el: -v for el, v in formula.items() if v < 0}), formula, n))
    if not states:
        raise ValueError("Select at least one charge carrier (+H, +Na, +K or a custom adduct).")
    return states

def adduct_variants(adducts, max_ions=1):
    """Older (v0.1.10) form: the metal-adduct states besides the protonated one."""
    unknown = set(adducts or []) - set(ADDUCT_IONS)
    if unknown:
        raise ValueError(f"Unknown adduct(s): {sorted(unknown)} (choose from {sorted(ADDUCT_IONS)})")
    return [st for st in adduct_states(['H'] + list(adducts or []), max_ions) if st[0]]

def add_adduct_variants(lib, states):
    """One copy of the library per charge-carrier state from
    adduct_states() (mass shifted, ion_combo suffixed with the adduct, e.g.
    'b/y +Na'). n_combos is multiplied by the number of states, so the null
    model counts every extra chance of a random match (targets and decoys
    alike)."""
    states = list(states or [PROTONATED])
    if lib.empty or states == [PROTONATED]:
        return lib.assign(adduct='', n_metal=0)
    parts = [lib.assign(mass=lib['mass'] + shift,
                        ion_combo=(lib['ion_combo'] + ' ' + label) if label else lib['ion_combo'],
                        adduct=label, n_metal=n) for label, shift, _, n in states]
    out = pd.concat(parts, ignore_index=True)
    out['n_combos'] = out['n_combos'] * len(parts)
    return out

def adduct_formula(label):
    """Formula delta of an adduct label from adduct_states() ('' = none)."""
    return _ADDUCT_LABEL_FORMULAS.get(label or '', {})

def finalize_formula(df):
    """Merge the formula parts into a real 'formula' column (call on the
    small matched/exported subset only)."""
    if df.empty:
        return df.assign(formula=pd.Series(dtype=object)).drop(columns=['_base_formula', '_end_formula'],
                                                               errors='ignore')
    if 'formula' in df.columns:
        return df
    out = df.copy()
    adducts = out['adduct'] if 'adduct' in out.columns else [''] * len(out)
    out['formula'] = [add_formula(add_formula(b.formula([lab for lab, _, _ in ends])
                                              if isinstance(b, FragmentChemistry) else b, e), adduct_formula(a))
                      for b, e, ends, a in zip(out['_base_formula'], out['_end_formula'], out['_ends'], adducts)]
    return out.drop(columns=['_base_formula', '_end_formula'])

def molecule_mass(mol):
    """Neutral monoisotopic mass of the intact molecule (all PTMs)."""
    m = sum(n['mass'] + sum(p['mass'] for p in n['ptms']) for n in mol['nodes'])
    m += sum(t[0] for _, t in mol['termini'])
    m += sum(e['intact'][0] for e in mol['edges'] if 'intact' in e)
    return m

def molecule_formula(mol):
    """Elemental formula of the intact molecule (all PTMs, termini and
    intact bonds), matching molecule_mass()."""
    f = {}
    for n in mol['nodes']:
        f = add_formula(f, n['formula'])
        for p in n['ptms']:
            f = add_formula(f, p['formula'])
    for _, t in mol['termini']:
        f = add_formula(f, t[1])
    for e in mol['edges']:
        if 'intact' in e:
            f = add_formula(f, e['intact'][1])
    return f

def precursor_isotope_text(fit):
    """Short description of one replicate's precursor isotope fit (from
    run_analysis' summary['precursor_isotope_fit'])."""
    if not fit:
        return 'isotope fit n/a'
    text = f"{fit['charge']}+{(' ' + fit['adduct']) if fit.get('adduct') else ''} isotope cosine {fit['cosine']:.2f}"
    if fit['window']:
        if fit['cosine_window'] is not None:
            text += f" ({fit['cosine_window']:.2f} within isolation window)"
        else:
            text += f" (only M+0 inside isolation window {fit['window'][0]:.2f}–{fit['window'][1]:.2f})"
    return text

def site_info(library):
    """{site: (fragment length, ion-type combinations)} for every site."""
    if library.empty:
        return {}
    first = library.drop_duplicates('site')
    return dict(zip(first['site'], zip(first['n_res'], first['n_combos'])))

def compute_coverage(main_positions, seq_len):
    """Fraction of residues inside at least one matched fragment (given each
    fragment's residues and the residue count)."""
    covered = set()
    for pos in main_positions:
        covered.update(pos)
    return len(covered) / seq_len if seq_len > 0 else 0.0

# ---------------- MATCHING (sorted binary search) ----------------
def match_arcs_to_observed(arcs, observed, ppm_error, site_key_cols):
    """Match every arc's theoretical mass against the observed spectrum.

    Uses a sort + np.searchsorted per observed peak rather than a dense
    N_theo x N_obs comparison: with a composite (ring+branch) arc space
    running to hundreds of thousands of rows, the dense approach became the
    actual runtime bottleneck (a few seconds per rotation, dominated by
    allocating/scanning the full matrix regardless of chunking). The search
    window uses the observed mass in the denominator (a standard, numerically
    negligible approximation at ppm-level tolerances -- the two denominators
    agree to within 1e-11 relative error here) with a small safety margin, then
    every candidate is re-checked against the exact ppm formula before being
    kept, so results are identical to the dense approach, just far faster.

    Returns:
        matched   -- every arc column plus Observed_mass/Intensity/ppm for
                     each hit (ion flavors intact).
        hit_sites -- set of unique tuples over site_key_cols that have at
                     least one matching ion flavor. Used for the significance
                     test so redundant ion flavors at the same physical
                     cleavage (or cleavage pair, for composite arcs) don't
                     inflate the hit count.
    """
    empty_matched = arcs.assign(Observed_mass=pd.Series(dtype=float),
                                 Intensity=pd.Series(dtype=float),
                                 ppm=pd.Series(dtype=float)).iloc[0:0]
    if arcs.empty or observed.empty:
        return empty_matched, set()

    theo = arcs['mass'].to_numpy()
    obs_mass = observed['Mass'].to_numpy(); obs_int = observed['Intensity'].to_numpy()

    order = np.argsort(theo)
    theo_sorted = theo[order]
    tol = ppm_error * 1e-6 * 1.0001  # small safety margin around the search window

    theo_idx_parts, obs_idx_parts = [], []
    for j, om in enumerate(obs_mass):
        lo = np.searchsorted(theo_sorted, om * (1 - tol), side='left')
        hi = np.searchsorted(theo_sorted, om * (1 + tol), side='right')
        if hi > lo:
            theo_idx_parts.append(order[lo:hi])
            obs_idx_parts.append(np.full(hi - lo, j))

    if not theo_idx_parts:
        return empty_matched, set()

    theo_idx = np.concatenate(theo_idx_parts)
    obs_idx = np.concatenate(obs_idx_parts)
    ppm = np.abs(obs_mass[obs_idx] - theo[theo_idx]) / theo[theo_idx] * 1e6
    keep = ppm <= ppm_error
    theo_idx, obs_idx, ppm = theo_idx[keep], obs_idx[keep], ppm[keep]

    if len(theo_idx) == 0:
        return empty_matched, set()

    matched = arcs.iloc[theo_idx].reset_index(drop=True).copy()
    matched['Observed_mass'] = obs_mass[obs_idx]
    matched['Intensity'] = obs_int[obs_idx]
    matched['ppm'] = ppm
    hit_sites = set(matched[site_key_cols].itertuples(index=False, name=None))
    return matched, hit_sites

# ---------------- NULL-MODEL CALIBRATION ----------------
def window_probability(observed_list, ppm_error, min_reps=1):
    """p_window: chance that a random theoretical mass falls within the ppm
    tolerance of an observed peak (theoretical masses at random over the
    observed mass range; the peak lists are fixed data).

    Single spectrum: (number of peaks x tolerance window) / mass range.
    Replicates (k of n): the exact fraction of the mass range covered by the
    merged tolerance windows of at least k replicates (interval sweep), so
    peaks shared by all replicates count once and no assumption is needed
    about how the replicates relate to each other."""
    if len(observed_list) == 1:
        observed = observed_list[0]
        if observed.empty:
            return 1.0
        window = 2 * ppm_error * 1e-6 * float(np.median(observed['Mass']))
        mass_range = max(float(observed['Mass'].max() - observed['Mass'].min()), window, 1e-9)
        return min(1.0, len(observed) * window / mass_range)

    masses = [np.sort(o['Mass'].to_numpy(dtype=float)) for o in observed_list if not o.empty]
    if len(masses) < min_reps:
        return 1.0
    all_mass = np.concatenate(masses)
    window = 2 * ppm_error * 1e-6 * float(np.median(all_mass))
    mass_range = max(float(all_mass.max() - all_mass.min()), window, 1e-9)
    events = []
    for m in masses:
        start, end = m[0] - window / 2, m[0] + window / 2
        for x in m[1:]:
            if x - window / 2 <= end:
                end = x + window / 2
            else:
                events += [(start, 1), (end, -1)]
                start, end = x - window / 2, x + window / 2
        events += [(start, 1), (end, -1)]
    events.sort()
    covered, depth, prev = 0.0, 0, None
    for x, step in events:
        if prev is not None and depth >= min_reps:
            covered += x - prev
        depth += step
        prev = x
    return min(1.0, covered / mass_range)

def site_probability(p_window, n_combos):
    """Chance a site (fragment) is matched by chance: any of its n_combos
    end-group combinations falling within tolerance of a peak."""
    return min(1.0, max(1 - (1 - p_window) ** n_combos, 0.0))

# ---------------- SIGNIFICANCE SCORE ----------------
def grouped_weighted_pvalue(observed_weight, groups):
    """P(S >= observed_weight) for S = sum over sites of w_s * Bernoulli(p_s),
    sites independent; groups: {(w, p): number of sites}. Computed exactly
    by convolving w * Binomial(n, p) over the groups. With every w = 1 this
    is the (Poisson-)binomial test on the number of matched sites; with
    w = fragment length, long matched fragments count for more and short,
    low-specificity ones for less, under the same null model."""
    if observed_weight <= 0:
        return 1.0
    dist = np.array([1.0])
    for (w, p), n in sorted(groups.items()):
        pmf = binom.pmf(np.arange(n + 1), n, p)
        vec = np.zeros(n * w + 1)
        vec[::w] = pmf
        if len(dist) * len(vec) < 5e7:
            dist = np.convolve(dist, vec)
        else:  # very large site spaces: FFT (tail accurate to ~1e-15)
            from scipy.signal import fftconvolve
            dist = np.clip(fftconvolve(dist, vec), 0.0, None)
    tail = float(dist[int(observed_weight):].sum()) if observed_weight < len(dist) else 0.0
    return min(1.0, max(tail, 1e-300))

def score_sites(hit_sites, info, p_window, length_weighted, coverage):
    """(PCS, p-value) for a set of matched sites. info: {site: (length,
    end-group combinations)} for every site searched. Each site's chance of
    a random match depends on how many end-group combinations it has, so
    sites are grouped by (weight, p) for the exact test."""
    groups = Counter()
    for length, n_combos in info.values():
        w = int(length) if length_weighted else 1
        groups[(w, site_probability(p_window, n_combos))] += 1
    observed = sum((int(info[s][0]) if length_weighted else 1) for s in hit_sites)
    p = grouped_weighted_pvalue(observed, groups)
    pcs = -math.log10(p) * (1 + coverage_weight_factor * coverage)
    return pcs, p

# ---------------- DECOYS ----------------
# Decoys are shuffled sequences with the same composition and topology.
# Each decoy is a distinct *mass pattern* -- the order of residue masses
# (with side-chain PTMs) along every chain -- since two orderings with the
# same masses at every position (D-Phe/L-Phe, Leu/Ile, ...) give identical
# fragment masses and identical scores. Patterns equal to the target's are
# never used as decoys (they can only tie it). num_decoys is a maximum: when
# a sequence has fewer distinct patterns than that, every one is used.
DECOY_ENUMERATION_LIMIT = 20000

class _ChainShuffler:
    """Shuffles one chain: residues at fixed_positions (1-based; disulfide
    cysteines, cross-link points) stay in place, everything else is
    permuted. Side-chain PTMs move with their residue; modifications on the
    first and last residue (terminal groups such as Acetyl, Amidation,
    Alcohol) stay at the termini. D flags move with their residue (display
    only). A head-to-tail ring with nothing fixed has no start, so its
    rotations give the same fragments and count as one pattern."""

    def __init__(self, profile, fixed_positions=(), keep_terminal_ptms=True, rotation_invariant=False):
        L = len(profile)
        self.profile = profile
        fixed = {p - 1 for p in fixed_positions}
        self.terminal = {0, L - 1} if keep_terminal_ptms else set()
        self.movable = [i for i in range(L) if i not in fixed]
        self.rotation_invariant = rotation_invariant and not fixed
        self.keys = {i: self._key(i) for i in self.movable}
        # orderings of the movable masses (an upper bound for a ring, where
        # rotations are merged)
        self.n_orderings = math.factorial(len(self.movable))
        for c in Counter(self.keys.values()).values():
            self.n_orderings //= math.factorial(c)
        self.target = self.canonical(tuple(self.keys[i] for i in self.movable))

    def _key(self, i):
        res = self.profile[i]
        ptms = [] if i in self.terminal else res['ptms']
        return (round(res['mass'], 6),
                tuple(sorted((round(p['mass'], 6), str(p['applies_to']),
                              bool(p.get('backbone_N')), bool(p.get('backbone_C'))) for p in ptms)))

    def canonical(self, pattern):
        if not self.rotation_invariant or not pattern:
            return pattern
        return min(pattern[k:] + pattern[:k] for k in range(len(pattern)))

    def random_pattern(self):
        return tuple(self.keys[i] for i in np.random.permutation(self.movable))

    def all_patterns(self):
        counts = Counter(self.keys.values())
        keys = sorted(counts)
        n = len(self.movable)
        found, prefix = set(), []

        def walk():
            if len(prefix) == n:
                found.add(self.canonical(tuple(prefix)))
                return
            for k in keys:
                if counts[k]:
                    counts[k] -= 1
                    prefix.append(k)
                    walk()
                    prefix.pop()
                    counts[k] += 1
        walk()
        return sorted(found)

    def build(self, pattern):
        pools = {}
        for i in self.movable:
            pools.setdefault(self.keys[i], []).append(i)
        source = {dst: pools[k].pop(0) for dst, k in zip(self.movable, pattern)}
        decoy = []
        for i in range(len(self.profile)):
            src = source.get(i, i)
            res = dict(self.profile[src])
            ptms = [] if src in self.terminal else list(self.profile[src]['ptms'])
            if i in self.terminal:
                ptms += list(self.profile[i]['ptms'])
            res['ptms'] = ptms
            decoy.append(res)
        return decoy

def generate_decoys(profiles, max_decoys, fixed_positions, keep_terminal_ptms, rotation_invariant):
    """Up to max_decoys decoys, each a list of shuffled chain profiles (one
    per entry of profiles; the per-chain settings are lists of the same
    length), all with distinct mass patterns that differ from the target's.
    Returns (decoys, n_available): n_available is the number of distinct
    non-target patterns when they could be enumerated, else None (more than
    DECOY_ENUMERATION_LIMIT orderings, far more than any practical maximum)."""
    shufflers = [_ChainShuffler(p, f, k, r) for p, f, k, r in
                 zip(profiles, fixed_positions, keep_terminal_ptms, rotation_invariant)]
    target = tuple(s.target for s in shufflers)
    bound = 1
    for s in shufflers:
        bound *= s.n_orderings
    if bound <= DECOY_ENUMERATION_LIMIT:
        combos = [c for c in itertools.product(*(s.all_patterns() for s in shufflers)) if c != target]
        n_available = len(combos)
        order = (np.random.choice(n_available, max_decoys, replace=False) if n_available > max_decoys
                 else np.random.permutation(n_available))
        combos = [combos[i] for i in order]
    else:
        n_available = None
        seen, combos, attempts = {target}, [], 0
        while len(combos) < max_decoys and attempts < 100 * max_decoys + 1000:
            attempts += 1
            raw = tuple(s.random_pattern() for s in shufflers)
            key = tuple(s.canonical(p) for s, p in zip(shufflers, raw))
            if key not in seen:
                seen.add(key)
                combos.append(raw)
    return [[s.build(p) for s, p in zip(shufflers, c)] for c in combos], n_available

# ---------------- PLOT STYLE ----------------
# Font families offered in the GUI. Plot images are rendered by a local
# Chrome/Edge (kaleido), so these must be fonts installed on the machine;
# None keeps plotly's default font stack.
PLOT_FONTS = [None, 'Arial', 'Calibri', 'Cambria', 'Times New Roman', 'Georgia', 'Verdana',
              'Segoe UI', 'Courier New']
DEFAULT_FONT_SIZE = 12   # plotly's own default, so the default look is unchanged

EXPORT_WIDTH = 1400        # px; every plot image is written this wide
CHAR_WIDTH_EM = 0.56       # average glyph width / font size (Arial-like)
DEFAULT_LEGEND_SCALE = 1.25 # legend text size relative to the base text size
LINE_HEIGHT_EM = 1.7       # Plotly's multi-line text spacing / font size

def wrap_title(title, title_size, width_px):
    """Wrap each <br>-separated line of a Plotly HTML title so it fits
    width_px at its font size: lines break at '  |  ' separators first,
    then at spaces. A <span style='font-size:Npx'> sets the size of the
    lines it covers (it may span several lines). Returns (text, line_sizes)
    with the font size of every output line, for sizing the top margin."""
    out, sizes = [], []
    size = title_size
    for line in title.split('<br>'):
        m = re.search(r"font-size:\s*([\d.]+)px", line)
        line_size = float(m.group(1)) if m else size
        if m and '</span>' not in line:
            size = line_size              # the span continues on later lines
        elif '</span>' in line:
            size = title_size
        max_chars = max(20, int(width_px / (CHAR_WIDTH_EM * line_size)))

        def visible(s):
            return len(re.sub(r'<[^>]+>', '', s))

        pieces = line.split('  |  ')
        words = []
        for k, piece in enumerate(pieces):
            if visible(piece) > max_chars:
                parts = piece.split(' ')
                words += [(p, ' ') for p in parts[:-1]] + [(parts[-1], '  |  ')]
            else:
                words.append((piece, '  |  '))
        words[-1] = (words[-1][0], '')
        current = ''
        for word, sep in words:
            if current and visible(current + word) > max_chars:
                out.append(current.rstrip(' |'))
                sizes.append(line_size)
                current = ''
            current += word + sep
        out.append(current)
        sizes.append(line_size)
    return '<br>'.join(out), sizes

def apply_plot_style(fig, title, font_family=None, font_size=DEFAULT_FONT_SIZE, legend_scale=DEFAULT_LEGEND_SCALE,
                     subplot_title_scale=1.0):
    """Set the title and the base font (axis titles, ticks, bar labels) of a
    figure. Titles are 1.4x, legends legend_scale x and the fragment map's
    sequence letters ~1.8x the base size; other annotations (subplot titles)
    subplot_title_scale x. Long title and subplot-title lines
    wrap to the image width, and the margins grow to fit the wrapped titles
    and a horizontal legend."""
    font_size = float(font_size or DEFAULT_FONT_SIZE)
    font = {'size': font_size}
    if font_family:
        font['family'] = font_family
    title_size = round(font_size * 1.4, 1)
    legend_size = round(font_size * float(legend_scale or DEFAULT_LEGEND_SCALE), 1)
    margin = fig.layout.margin
    width = ((fig.layout.width or EXPORT_WIDTH) - (margin.l if margin.l is not None else 80)
             - (margin.r if margin.r is not None else 80) - 20)
    title, line_sizes = wrap_title(title, title_size, width)

    # subplot titles: wrap each to its panel's width (panels side by side
    # share the row); the top row's extra lines also need top margin
    anns = [a for a in fig.layout.annotations or [] if a.yanchor == 'bottom' and a.text]
    rows = Counter(round(a.y, 3) for a in anns)
    top_extra = 0.0
    ann_size = round(font_size * subplot_title_scale, 1)
    for ann in fig.layout.annotations or []:
        ann.font.size = ann_size
    for ann in anns:
        text, sizes = wrap_title(ann.text, ann_size, width / rows[round(ann.y, 3)] - 10)
        ann.text = text
        if round(ann.y, 3) == max(rows):
            top_extra = max(top_extra, LINE_HEIGHT_EM * ann_size * len(sizes))
    needed_top = int(sum(LINE_HEIGHT_EM * s for s in line_sizes) + top_extra + 25)
    top = max(margin.t if margin.t is not None else 100, needed_top)

    # a horizontal legend under the plot wraps into rows; leave room for them
    # below the axis title
    bottom = margin.b if margin.b is not None else 80
    if fig.layout.legend.orientation == 'h':
        names = [t.name for t in fig.data if t.showlegend is not False and t.name]
        legend_w = sum(CHAR_WIDTH_EM * legend_size * len(n) + 2.5 * legend_size + 20 for n in names)
        legend_rows = max(1, math.ceil(legend_w / (width + 20)))
        bottom = max(bottom, int(3 * font_size + 20 + legend_rows * 1.7 * legend_size))

    # The title is drawn as an annotation anchored at its bottom, just above
    # the plot area (and the top row of subplot titles), so a wrapped title
    # grows upward into the enlarged top margin. (Plotly's own title
    # mispositions multi-line titles whose lines differ in font size.)
    fig.add_annotation(text=title, xref='paper', x=0, xanchor='left', yref='paper', y=1,
                       yanchor='bottom', yshift=int(top_extra) + 12, align='left', showarrow=False,
                       font=dict(size=title_size), name='plot_title')
    fig.update_layout(font=font, margin=dict(t=top, b=bottom), title_text='',
                      legend=dict(font=dict(size=legend_size), title_font=dict(size=legend_size),
                                  grouptitlefont=dict(size=legend_size)))
    fig.update_traces(textfont_size=round(font_size * 22 / DEFAULT_FONT_SIZE, 1),
                      selector=dict(mode='text', name='sequence'))
    return fig

def legend_height(fig):
    """Rough pixel height of a figure's vertical legend (entries plus group
    and legend titles), for sizing an export so the legend isn't cut off."""
    size = (fig.layout.legend.font.size or DEFAULT_FONT_SIZE * DEFAULT_LEGEND_SCALE)
    entries = sum(1 for t in fig.data if t.showlegend is not False and t.name)
    groups = len({t.legendgrouptitle.text for t in fig.data if t.legendgrouptitle and t.legendgrouptitle.text})
    titled = 1 if fig.layout.legend.title.text else 0
    return int(1.75 * size * entries + 2.0 * size * (groups + titled) + 20)

# ---------------- PLOTS ----------------
ION_FAMILY_COLORS = {
    'a': '#2ca02c', 'a+1': '#2ca02c',
    'b': '#1f77b4',
    'c': '#d62728', 'c-1': '#d62728', 'c+1': '#d62728',
    'x': '#2ca02c', 'x+1': '#2ca02c',
    'y': '#1f77b4', 'y-1': '#1f77b4', 'y-2': '#1f77b4',
    'z': '#d62728', 'z-1': '#d62728', 'z+1': '#d62728',
    'SH': '#9467bd', 'S•': '#9467bd', '+S': '#9467bd', '-S': '#9467bd', 'S–S': '#9467bd',
}

# Residue highlighting on plots: background (fragment map) and text color
# (axis tick labels) for modified residues, D-amino acids, the
# disulfide-bonded cysteines and cross-linked (branch-point) residues.
MOD_STYLES = {
    'ptm': {'name': 'Modified residue (PTM)', 'bg': '#DCC6F2', 'text': '#6A2C9E'},
    'd':   {'name': 'D-amino acid', 'bg': '#BFE6CC', 'text': '#1E7A45'},
    'ss':  {'name': 'Disulfide-bonded Cys', 'bg': '#FAD7A0', 'text': '#B35C00'},
    'link': {'name': 'Cross-linked residue', 'bg': '#C9DDF2', 'text': '#1F4E79'},
}

# Direction the horizontal hook of a fragment-map flag points, for flags on
# the a/b/c-side of a cleavage: -1 = toward the N-terminus (left), i.e. over
# the residues an a/b/c-type fragment retains; x/y/z flags point the other
# way (ProSight Lite orientation). Set to +1 to reverse both.
FLAG_HOOK_DIRECTION = -1

def _chain_display(mol, ci, label_d):
    """Plot info for one chain of mol: letters, D flags, PTM names, the
    disulfide-bonded Cys and cross-linked residues (1-based positions)."""
    nodes = [nd for nd in mol['nodes'] if nd['ci'] == ci]
    ss_cys = {r[1] for pair in mol['ss_bonds'] for r in pair if r[0] == ci}
    link_pos = {r[1] for link in mol['links'] for r in (link['a'], link['b']) if r[0] == ci}
    return {'name': 'main' if ci == 0 else CHAIN_NAMES[ci], 'letters': [nd['aa'] for nd in nodes],
            'is_d': [bool(nd.get('is_d')) for nd in nodes], 'ptms': [[p['name'] for p in nd['ptms']] for nd in nodes],
            'ss_cys': ss_cys, 'link_pos': link_pos, 'label_d': bool(label_d), 'L': len(nodes),
            'head_to_tail': ci == 0 and mol['topology'] == 'head_to_tail'}

def make_display(profile, mol, label_d=False):
    """What the plots need to know: the main chain (top-level keys), the
    extra chains ('chains') and every disulfide / cross-link ('bonds', each
    {'kind', 'label', 'a': (chain index, pos), 'b': ...})."""
    display = _chain_display(mol, 0, label_d)
    display['ss_pairs'] = list(mol['ss_pairs'])
    display['chains'] = [_chain_display(mol, ci, label_d) for ci in range(1, len(mol['chain_lengths']))]
    display['bonds'] = ([{'kind': 'ss', 'label': 'S–S', 'a': a, 'b': b} for a, b in mol['ss_bonds']]
                        + [{'kind': 'link', 'label': link['type'], 'a': link['a'], 'b': link['b']}
                           for link in mol['links']])
    return display

def _all_chain_displays(display):
    return [display] + list(display.get('chains', []))

def add_residue_legend(fig, display, use_text_color=True):
    """Legend entries explaining the residue color coding (only for the
    categories present in this peptide), grouped under 'Residue colors'."""
    present = [cat for cat in MOD_STYLES
               if any(cat in residue_categories(c, p) for c in _all_chain_displays(display)
                      for p in range(1, c['L'] + 1))]
    for cat in present:
        style = MOD_STYLES[cat]
        fig.add_trace(go.Scatter(x=[None], y=[None], mode='markers', name=style['name'],
                                 marker=dict(size=12, symbol='square',
                                             color=style['text'] if use_text_color else style['bg']),
                                 legendgroup='residue-colors', legendgrouptitle_text='Residue colors',
                                 hoverinfo='skip'))
    return fig

def residue_categories(display, pos):
    cats = []
    if display['ptms'][pos - 1]:
        cats.append('ptm')
    if display['is_d'][pos - 1]:
        cats.append('d')
    if pos in display['ss_cys']:
        cats.append('ss')
    if pos in display.get('link_pos', ()):
        cats.append('link')
    return cats

def residue_tick(display, pos):
    """Axis label for residue pos (e.g. 'F1', 'D-W4'), colored by category."""
    cats = residue_categories(display, pos)
    prefix = 'D-' if display['is_d'][pos - 1] and display['label_d'] else ''
    text = f"{prefix}{display['letters'][pos - 1]}{pos}"
    if cats:
        return f"<span style='color:{MOD_STYLES[cats[0]]['text']}'><b>{text}</b></span>"
    return text

def _end_rows(matched):
    """One row per end group of each match: label, role, display position,
    plus the match's observed mass/intensity/ppm."""
    rows = []
    if matched is None or matched.empty:
        return pd.DataFrame(columns=['ion', 'role', 'pos', 'Observed_mass', 'Intensity', 'ppm', '_main_pos'])
    for ends, mass, inten, ppm, main_pos in zip(matched['_ends'], matched['Observed_mass'], matched['Intensity'],
                                                matched['ppm'], matched['_main_pos']):
        for label, role, pos in ends:
            rows.append({'ion': label, 'role': role, 'pos': pos, 'Observed_mass': mass,
                         'Intensity': inten, 'ppm': ppm, '_main_pos': main_pos})
    return pd.DataFrame(rows)

def _chain_end_rows(matched):
    """Like _end_rows, on every chain: ion, role, chain ('main', 'B', ...),
    pos (bond index or Cys position within that chain), ppm, and 'rest' --
    the fragment's residue positions on that chain."""
    cols = ['ion', 'role', 'chain', 'pos', 'ppm', 'rest']
    if matched is None or matched.empty or '_chain_ends' not in matched.columns:
        return pd.DataFrame(columns=cols)
    rows = []
    for ends, ppm, main_pos, chain_pos in zip(matched['_chain_ends'], matched['ppm'], matched['_main_pos'],
                                              matched['_chain_pos']):
        for label, role, chain, pos in ends:
            rest = main_pos if chain == 'main' else tuple(p for c, p in chain_pos if c == chain)
            rows.append({'ion': label, 'role': role, 'chain': chain, 'pos': pos, 'ppm': ppm, 'rest': rest})
    return pd.DataFrame(rows, columns=cols)

def flag_bond_x(bond, role, display):
    """x position of a cleavage flag / position bar: bond k sits between
    residue k and k+1 (x = k + 0.5). The head-to-tail closure bond (L) is
    drawn on the side its fragment lies: a/b/c-end at the C terminus, x/y/z
    end at the N terminus."""
    L = display['L']
    if bond == L and display['head_to_tail'] and role == 'xyz':
        return 0.5
    return bond + 0.5

def _bracket_levels(spans):
    """Stack brackets so overlapping spans get different levels (shorter
    spans lower). spans: list of (lo, hi); returns a level per span."""
    order = sorted(range(len(spans)), key=lambda k: (spans[k][1] - spans[k][0], spans[k][0]))
    placed, levels = [], [0] * len(spans)
    for k in order:
        lo, hi = spans[k]
        level = 0
        while any(l == level and not (hi < plo or lo > phi) for l, plo, phi in placed):
            level += 1
        levels[k] = level
        placed.append((level, lo, hi))
    return levels

FRAGMENT_MAP_BASE_HEIGHT = 700

def fragment_map_height(fig):
    """Pixel height for exporting a fragment map: the default 700 px, taller
    when brackets and extra-chain rows need more room."""
    lo, hi = fig.layout.yaxis.range
    # a title wrapped by a large font gets a taller top margin (base 150 px)
    top = fig.layout.margin.t or 150
    plot_h = max(FRAGMENT_MAP_BASE_HEIGHT, 110 * (hi - lo) + 260) + max(0, top - 150)
    # and tall enough for the whole legend (it starts at the plot's top)
    return int(max(plot_h, top + legend_height(fig) + (fig.layout.margin.b or 80)))

def build_fragment_map(display, matched):
    """ProSight Lite-style fragment map in the input sequence order.

    Flags: a/b/c ends above the sequence and x/y/z ends below, at the
    cleaved bond, one flag per ion family (hydrogen-shift variants merged;
    hover lists them). Cysteines released by disulfide cleavage get an 'S-S'
    flag below that cysteine, hooked toward the rest of the fragment.
    Residues are highlighted: PTMs (purple), D-amino acids (green; optional
    'D-' label), disulfide-bonded cysteines (amber), cross-linked residues
    (blue). Disulfides / cross-links within a chain are drawn as stacked
    brackets above it, a head-to-tail closure as a bracket below. Extra
    chains (B, C, ...) get their own rows, with their own flags, below the
    main chain, aligned on and connected to their attachment residue by a
    labeled line (S–S or the cross-link type)."""
    fig = go.Figure()
    chains = _all_chain_displays(display)
    names = [c['name'] for c in chains]
    stem_start, level_step, hook_len, bracket_step = 0.22, 0.2, 0.42, 0.3

    family_order = []
    for label in ALL_ION_LABELS:
        fam = 'S–S' if label in SS_END_LABELS else ion_family(label)
        if fam not in family_order:
            family_order.append(fam)
    order = {fam: i for i, fam in enumerate(family_order)}
    variant_order = {label: i for i, label in enumerate(ALL_ION_LABELS)}

    # ---- flags per chain (positions local to the chain) ----
    ends = _chain_end_rows(matched)
    flags = {name: [] for name in names}
    if not ends.empty:
        ends = ends[ends['chain'].isin(names)].copy()
    if not ends.empty:
        by_name = {c['name']: c for c in chains}
        ends['family'] = [('S–S' if r == 'ss' else ion_family(i)) for i, r in zip(ends['ion'], ends['role'])]
        ends['x'] = [float(p) if r == 'ss' else flag_bond_x(int(p), r, by_name[ch])
                     for p, r, ch in zip(ends['pos'], ends['role'], ends['chain'])]
        ends['side'] = ['above' if r == 'abc' else 'below' for r in ends['role']]
        for (chain, side, x_val), at_x in ends.groupby(['chain', 'side', 'x']):
            families = sorted(at_x['family'].unique(), key=lambda f: order.get(f, len(order)))
            for level, fam in enumerate(families, 1):
                flags[chain].append({'side': side, 'x': x_val, 'level': level, 'family': fam,
                                     'rows': at_x[at_x['family'] == fam]})

    # ---- bonds: within one chain (brackets) or between chains (connectors) ----
    intra = {name: [] for name in names}
    inter = []
    for b in display.get('bonds', []):
        if b['a'][0] == b['b'][0]:
            intra[names[b['a'][0]]].append(b)
        else:
            inter.append(b)

    # ---- vertical layout: rows stacked downward ----
    row_y, row_top, row_bottom = {}, {}, {}
    y_cursor = 0.0
    for ci, c in enumerate(chains):
        name = c['name']
        n_above = max([f['level'] for f in flags[name] if f['side'] == 'above'], default=0)
        n_below = max([f['level'] for f in flags[name] if f['side'] == 'below'], default=0)
        spans = [tuple(sorted((b['a'][1], b['b'][1]))) for b in intra[name]]
        for b, lvl in zip(intra[name], _bracket_levels(spans)):
            b['level'] = lvl
        n_brackets = max([b['level'] + 1 for b in intra[name]], default=0)
        above = stem_start + level_step * n_above + 0.3 + bracket_step * max(0, n_brackets - 1)
        below = stem_start + level_step * n_below + 0.3 + (0.35 if c['head_to_tail'] else 0.0)
        if ci > 0:
            y_cursor -= above + 0.55
        row_y[name] = y_cursor
        row_top[name] = y_cursor + above
        row_bottom[name] = y_cursor - below
        y_cursor = row_bottom[name]

    # ---- horizontal offsets: align each chain's attachment residue ----
    x_off = {names[0]: 0.0}
    for _ in range(len(chains)):
        for b in inter:
            for p, q in ((b['a'], b['b']), (b['b'], b['a'])):
                pn, qn = names[p[0]], names[q[0]]
                if pn in x_off and qn not in x_off:
                    x_off[qn] = x_off[pn] + p[1] - q[1]
    for name in names:
        x_off.setdefault(name, 0.0)

    seen_legend = set()
    for c in chains:
        name, y0, xo, L = c['name'], row_y[c['name']], x_off[c['name']], c['L']
        # residue highlighting (behind the letters)
        for cat in ('link', 'ss', 'd', 'ptm'):
            xs = [p for p in range(1, L + 1) if cat in residue_categories(c, p)]
            if xs:
                style = MOD_STYLES[cat]
                # cross-links as a ring, so a PTM / D fill on the same residue still shows
                marker = (dict(size=38, color=style['text'], symbol='circle-open', line=dict(width=3))
                          if cat == 'link' else dict(size=34, color=style['bg'], symbol='circle'))
                fig.add_trace(go.Scatter(x=[xo + p for p in xs], y=[y0] * len(xs), mode='markers',
                                         name=style['name'], showlegend=cat not in seen_legend, marker=marker,
                                         hoverinfo='skip', legendgroup='residue-colors',
                                         legendgrouptitle_text='Residue colors'))
                seen_legend.add(cat)
        letters = []
        for p in range(1, L + 1):
            prefix = '<sup>D</sup>' if c['is_d'][p - 1] and c['label_d'] else ''
            letters.append(f"{prefix}<b>{c['letters'][p - 1]}</b>")
        fig.add_trace(go.Scatter(x=[xo + p for p in range(1, L + 1)], y=[y0] * L, mode='text', text=letters,
                                 name='sequence', textfont=dict(size=22), hoverinfo='skip', showlegend=False))
        if name != 'main':
            fig.add_annotation(x=xo + 0.35, y=y0, text=f"<b>{name}</b>", showarrow=False, xanchor='right',
                               font=dict(color='#555555', size=12))
        ptm_x = [p for p in range(1, L + 1) if c['ptms'][p - 1]]
        if ptm_x:
            fig.add_trace(go.Scatter(x=[xo + p for p in ptm_x], y=[y0 - 0.27] * len(ptm_x), mode='text',
                                     showlegend=False, text=[', '.join(c['ptms'][p - 1]) for p in ptm_x],
                                     textfont=dict(size=10, color=MOD_STYLES['ptm']['text']), hoverinfo='skip'))

        # cleavage flags
        prefix = '' if name == 'main' else name
        for f in flags[name]:
            sign = 1 if f['side'] == 'above' else -1
            rows, fam, x_val = f['rows'], f['family'], f['x']
            role = rows['role'].iloc[0]
            y_top = y0 + sign * (stem_start + level_step * f['level'])
            if role == 'ss':
                # hook toward the rest of the fragment on this chain
                rest = [p for mp in rows['rest'] for p in mp if p != int(x_val)]
                hook_dir = 1 if any(p > x_val for p in rest) or not rest else -1
                where = f"disulfide cleaved at {prefix}C{int(x_val)}"
            else:
                hook_dir = FLAG_HOOK_DIRECTION if role == 'abc' else -FLAG_HOOK_DIRECTION
                bond = int(x_val - 0.5) if x_val >= 1 else L
                where = (f"at the head-to-tail bond ({c['letters'][-1]}{L}-{c['letters'][0]}1)"
                         if c['head_to_tail'] and bond in (0, L) else f"after residue {prefix}{bond}")
            variants = sorted(rows['ion'].unique(), key=lambda v: variant_order.get(v, len(variant_order)))
            color = ION_FAMILY_COLORS.get(fam, '#7f7f7f')
            fig.add_trace(go.Scatter(
                x=[xo + x_val, xo + x_val, xo + x_val + hook_dir * hook_len],
                y=[y0 + sign * stem_start * 0.6, y_top, y_top],
                mode='lines', line=dict(color=color, width=3),
                name=fam, legendgroup=fam, showlegend=fam not in seen_legend,
                legendrank=order.get(fam, len(order)),
                hovertemplate=(f"Ion type: {fam}<br>Matched: {', '.join(variants)}<br>Cleavage {where}"
                               f"<br>best ppm: {rows['ppm'].min():.2f}<extra></extra>")))
            seen_legend.add(fam)

        # brackets for disulfides / cross-links within this chain
        n_above = max([f['level'] for f in flags[name] if f['side'] == 'above'], default=0)
        base_top = y0 + stem_start + level_step * n_above + 0.3
        for b in intra[name]:
            i, j = sorted((b['a'][1], b['b'][1]))
            top = base_top + bracket_step * b['level']
            color = MOD_STYLES['ss' if b['kind'] == 'ss' else 'link']['text']
            fig.add_trace(go.Scatter(x=[xo + i, xo + i, xo + j, xo + j], y=[y0 + 0.3, top, top, y0 + 0.3],
                                     mode='lines', hoverinfo='skip', line=dict(color=color, width=2),
                                     showlegend=False))
            fig.add_annotation(x=xo + (i + j) / 2, y=top, text=b['label'], showarrow=False, yanchor='bottom',
                               font=dict(color=color, size=12))
        if c['head_to_tail']:
            n_below = max([f['level'] for f in flags[name] if f['side'] == 'below'], default=0)
            bottom = y0 - (stem_start + level_step * n_below + 0.3)
            fig.add_trace(go.Scatter(x=[xo + 1, xo + 1, xo + L, xo + L], y=[y0 - 0.3, bottom, bottom, y0 - 0.3],
                                     mode='lines', hoverinfo='skip', showlegend=False,
                                     line=dict(color='#555555', width=2, dash='dot')))
            fig.add_annotation(x=xo + (1 + L) / 2, y=bottom, text='head-to-tail', showarrow=False, yanchor='top',
                               font=dict(color='#555555', size=12))

    # connectors between chains (upper row's residue down to the lower row's)
    for b in inter:
        (ua, upos), (la, lpos) = sorted((b['a'], b['b']))
        un, ln = names[ua], names[la]
        x1, y1 = x_off[un] + upos, row_y[un] - 0.3
        x2, y2 = x_off[ln] + lpos, row_y[ln] + 0.3
        color = MOD_STYLES['ss' if b['kind'] == 'ss' else 'link']['text']
        fig.add_trace(go.Scatter(x=[x1, x2], y=[y1, y2], mode='lines', hoverinfo='skip', showlegend=False,
                                 line=dict(color=color, width=2, dash='dash')))
        fig.add_annotation(x=(x1 + x2) / 2, y=(y1 + y2) / 2, text=b['label'], showarrow=False,
                           xanchor='left', xshift=4, font=dict(color=color, size=12))

    x_lo = min(x_off[n] for n in names)
    x_hi = max(x_off[c['name']] + c['L'] for c in chains)
    top = max(row_top.values())
    bottom = min(row_bottom.values())
    y_hi, y_lo = max(2.0, top + 0.4), min(-2.0, bottom - 0.4)
    if len(chains) == 1:   # single chain: keep the sequence centered
        y_hi = max(y_hi, -y_lo)
        y_lo = -y_hi
    fig.update_layout(template='simple_white', legend_title_text='Ion type')
    fig.update_xaxes(visible=False, range=[x_lo - (0.6 if len(chains) > 1 else 0.0), x_hi + 1])
    fig.update_yaxes(visible=False, range=[y_lo, y_hi])
    return fig

def fragment_abundance_table(display, matched):
    """(ion, position, Intensity) rows for the abundance-by-position CSV:
    every a/b/c and x/y/z end of the matched fragments at its bond, the
    strongest peak per (ion, bond)."""
    ends = _end_rows(matched)
    if not ends.empty:
        ends = ends[(ends['role'] != 'ss') & ends['pos'].notna()]
    if ends.empty:
        return pd.DataFrame(columns=['ion', 'position', 'bond_label', 'Intensity'])
    ends = ends.assign(position=[flag_bond_x(int(p), r, display) - 0.5 for p, r in zip(ends['pos'], ends['role'])])
    table = (ends.groupby(['ion', 'position'], as_index=False)['Intensity'].max()
                 .sort_values(['position', 'ion']).reset_index(drop=True))
    L, letters = display['L'], display['letters']

    def bond_label(k):
        k = int(k)
        left = letters[k - 1] + str(k) if 1 <= k <= L else letters[-1] + str(L)
        right = letters[k] + str(k + 1) if 0 <= k < L else letters[0] + '1'
        return f"{left}|{right}"
    table['bond_label'] = table['position'].map(bond_label)
    return table[['ion', 'position', 'bond_label', 'Intensity']]

# ---- abundance summaries ----
# The summaries below sum intensity over *distinct observed peaks* per
# category, so several candidate assignments of one peak only count that
# peak once within a category. A peak with assignments in several
# categories still counts toward each of them, so category totals can add up
# to more than the total matched intensity.
def _peak_abundance(rows, key_cols):
    """rows: one row per (match, category) with key_cols + Observed_mass +
    Intensity. Returns key_cols + n_matches, n_peaks, summed_intensity."""
    if rows.empty:
        return pd.DataFrame(columns=key_cols + ['n_matches', 'n_peaks', 'summed_intensity'])
    n_matches = rows.groupby(key_cols).size().rename('n_matches')
    peaks = rows.drop_duplicates(subset=key_cols + ['Observed_mass'])
    agg = peaks.groupby(key_cols).agg(n_peaks=('Observed_mass', 'size'), summed_intensity=('Intensity', 'sum'))
    return agg.join(n_matches).reset_index()[key_cols + ['n_matches', 'n_peaks', 'summed_intensity']]

def _total_matched_intensity(matched):
    if matched is None or matched.empty:
        return 0.0
    return float(matched.drop_duplicates(subset='Observed_mass')['Intensity'].sum())

def _bar_layout(fig, x_title, y_title='Summed intensity'):
    fig.update_xaxes(showline=True, linewidth=2, linecolor='black', mirror=True, title_text=x_title)
    fig.update_yaxes(showline=True, linewidth=2, linecolor='black', mirror=True, title_text=y_title)
    fig.update_layout(template='seaborn', plot_bgcolor='white')
    return fig

def build_ion_type_abundance(matched):
    """Summed matched intensity per end-group type (a, a+1, b, ..., SH, +S,
    ...). Each match contributes to every one of its end groups."""
    ends = _end_rows(matched).rename(columns={'ion': 'ion_type'})
    table = _peak_abundance(ends[['ion_type', 'Observed_mass', 'Intensity']] if not ends.empty else pd.DataFrame(),
                            ['ion_type'])
    order = {label: i for i, label in enumerate(ALL_ION_LABELS)}
    table = table.sort_values('ion_type', key=lambda s: s.map(lambda v: order.get(v, len(order)))).reset_index(drop=True)
    total = _total_matched_intensity(matched)
    table['fraction_of_matched_intensity'] = table['summed_intensity'] / total if total else 0.0
    fig = go.Figure(go.Bar(
        x=table['ion_type'], y=table['summed_intensity'],
        marker_color=[ION_FAMILY_COLORS.get(i, '#7f7f7f') for i in table['ion_type']],
        customdata=table['n_peaks'],
        hovertemplate='%{x}<br>Summed intensity: %{y:.3g}<br>%{customdata} peaks<extra></extra>'))
    _bar_layout(fig, 'Ion type')
    fig.update_xaxes(type='category')
    return fig, table

def build_ion_pair_abundance(matched):
    """Summed matched intensity per end-group combination of a fragment
    (e.g. 'b/y', 'c/SH', or 'y' for a linear y ion), most abundant first."""
    if matched is None or matched.empty:
        table = _peak_abundance(pd.DataFrame(), ['ion_combo'])
    else:
        table = _peak_abundance(matched[['ion_combo', 'Observed_mass', 'Intensity']], ['ion_combo'])
    table = table.sort_values('summed_intensity', ascending=False).reset_index(drop=True)
    total = _total_matched_intensity(matched)
    table['fraction_of_matched_intensity'] = table['summed_intensity'] / total if total else 0.0
    fig = go.Figure(go.Bar(
        x=table['ion_combo'], y=table['summed_intensity'], marker_color='#1f77b4',
        customdata=table['n_peaks'],
        hovertemplate='%{x}<br>Summed intensity: %{y:.3g}<br>%{customdata} peaks<extra></extra>'))
    _bar_layout(fig, 'Ion-type combination (fragment end groups)')
    fig.update_xaxes(type='category', tickangle=-45)
    return fig, table

def build_residue_cleavage_abundance(display, matched):
    """Summed matched intensity of cleavages next to each residue: the
    amide bond on its N-terminal side, the one on its C-terminal side, and
    -- for the disulfide-bonded cysteines -- disulfide cleavage."""
    L = display['L']
    ends = _end_rows(matched)
    if not ends.empty:
        ends = ends[ends['pos'].notna()].copy()
    if ends.empty:
        bonds = _peak_abundance(pd.DataFrame(), ['key'])
    else:
        ends['key'] = [f"ss:{int(p)}" if r == 'ss' else f"bond:{int(p)}" for p, r in zip(ends['pos'], ends['role'])]
        bonds = _peak_abundance(ends[['key', 'Observed_mass', 'Intensity']], ['key'])
    by_key = bonds.set_index('key') if not bonds.empty else bonds

    def val(key, col):
        return float(by_key.loc[key, col]) if key is not None and key in by_key.index else 0.0

    records = []
    for pos in range(1, L + 1):
        before = f"bond:{pos - 1}" if pos > 1 else (f"bond:{L}" if display['head_to_tail'] else None)
        after = f"bond:{pos}" if pos < L else (f"bond:{L}" if display['head_to_tail'] else None)
        ss = f"ss:{pos}" if pos in display['ss_cys'] else None
        records.append({
            'position': pos, 'residue': display['letters'][pos - 1],
            'label': f"{'D-' if display['is_d'][pos - 1] and display['label_d'] else ''}{display['letters'][pos - 1]}{pos}",
            'intensity_cleavage_N_side': val(before, 'summed_intensity'),
            'intensity_cleavage_C_side': val(after, 'summed_intensity'),
            'intensity_disulfide_cleavage': val(ss, 'summed_intensity'),
            'n_peaks_N_side': int(val(before, 'n_peaks')), 'n_peaks_C_side': int(val(after, 'n_peaks')),
            'n_peaks_disulfide': int(val(ss, 'n_peaks')),
        })
    table = pd.DataFrame(records)
    table['intensity_total'] = table[['intensity_cleavage_N_side', 'intensity_cleavage_C_side',
                                      'intensity_disulfide_cleavage']].sum(axis=1)
    ticks = [residue_tick(display, p) for p in range(1, L + 1)]
    fig = go.Figure([
        go.Bar(x=ticks, y=table['intensity_cleavage_N_side'], name='Amide cleavage N-terminal to residue',
               marker_color='#1f77b4'),
        go.Bar(x=ticks, y=table['intensity_cleavage_C_side'], name='Amide cleavage C-terminal to residue',
               marker_color='#ff7f0e'),
    ])
    if display['ss_cys']:
        fig.add_trace(go.Bar(x=ticks, y=table['intensity_disulfide_cleavage'], name='Disulfide cleavage',
                             marker_color='#9467bd'))
    add_residue_legend(fig, display)
    _bar_layout(fig, 'Residue')
    fig.update_xaxes(type='category')
    fig.update_layout(barmode='stack', legend_title_text='Cleavage site', legend_traceorder='grouped')
    return fig, table

def assignment_text(row):
    return f"{row.ion_combo} [{row.fragment}]"

def deconvoluted_peak_table(observed, matched, all_matched=None, charge_by_mass=None):
    """Every deconvoluted (neutral monoisotopic) peak with its charge, its
    assignments, best ppm, and any assignments rejected by the isotope
    cosine cutoff."""
    charge_by_mass = charge_by_mass or {}

    def assignment_strings(df):
        out = {}
        if df is None or df.empty:
            return out
        for m, grp in df.groupby('Observed_mass'):
            out[m] = '; '.join(assignment_text(r) for r in grp.sort_values('ppm').itertuples())
        return out

    passing = assignment_strings(matched)
    rejected = {}
    if all_matched is not None and not all_matched.empty and 'passes_cosine_cutoff' in all_matched.columns:
        rejected = assignment_strings(all_matched[~all_matched['passes_cosine_cutoff'].astype(bool)])
    best_ppm = ({} if matched is None or matched.empty
                else matched.groupby('Observed_mass')['ppm'].min().to_dict())

    cols = ['Mass', 'Intensity'] + (['RelIntensity'] if 'RelIntensity' in observed.columns else [])
    table = observed[cols].copy().sort_values('Mass').reset_index(drop=True)
    table = table.rename(columns={'RelIntensity': 'relative_intensity_pct'})
    table['charge'] = [charge_by_mass.get(m) for m in table['Mass']]
    table['matched'] = table['Mass'].isin(passing.keys())
    table['assignments'] = table['Mass'].map(passing).fillna('')
    table['best_ppm'] = table['Mass'].map(best_ppm)
    table['rejected_by_cosine_cutoff'] = table['Mass'].map(rejected).fillna('')
    return table

# ---------------- ANALYSIS ENTRY POINT ----------------
# Libraries up to this many rows are written in full (one row per end-group
# combination, with formulas); larger ones as one row per fragment.
LIBRARY_FORMULA_ROWS = 100_000

DEFAULT_SETTINGS = {
    'file': '',
    'inputseq': '',
    # Sequence topology (see resolve_topology()): 'auto' = the given
    # disulfides, else one between the first and last Cys if there are two
    # or more, else head-to-tail; 'disulfide' = open backbone with
    # disulfides -- residues outside the rings are N-/C-terminal tails
    # (branches); 'head_to_tail' = backbone ring (plus any disulfides, e.g.
    # cyclotides); 'linear' = open backbone (plus any disulfides).
    'cyclization': 'auto',
    # Disulfides: [(A, B), ...] residue references -- '7' / 7 for main-chain
    # residue 7, 'B2' for residue 2 of extra chain B. disulfide_pair is the
    # older single-pair form (main-chain positions).
    'disulfide_pairs': [],
    'disulfide_pair': None,
    # Extra peptide chains B, C, ...: [{'sequence', 'ptms', 'd_positions'}]
    # (sequence takes inline (Mod) tags and lowercase D residues), joined
    # through disulfides and/or crosslinks.
    'chains': [],
    # Non-disulfide cross-links (not cleaved): [{'type': 'amide' | 'ester' |
    # 'thioether', 'a': ref, 'b': ref}], e.g. a side-chain lactam within the
    # main chain ('4' to '10') or a branch chain's C-terminus to a Lys ('B5'
    # to '3').
    'crosslinks': [],
    # Bonds cleaved per fragment; 0 = auto (one more than the number of
    # rings, 2-4).
    'max_cleavages': 0,
    # Allow disulfide cleavage (released Cys as SH, S*, +S or -S).
    'ss_cleavage': True,
    'PPM_error': 10,
    'num_decoys': 200,
    'coverage_weight_factor': 1.0,
    'residue_library_file': 'CYCFrag_residue_library.csv',
    'ptms': [],                 # [(position, ptm_name), ...]
    'd_positions': [],          # extra D-amino acid positions (lowercase letters also mark D)
    'label_d_amino_acids': False,
    # Older single-branch form, converted to chains/crosslinks.
    'branch_seq': '',
    'branch_ptms': [],
    'ring_attachment_pos': None,
    'branch_attachment_pos': None,
    'bond_type': 'amide',
    'output_dir': '.',
    # 'csv' reads a deconvoluted Mass/Intensity peak list (file_read());
    # 'thermo_raw' reads a Thermo .raw scan and deconvolutes it (cycfrag_raw),
    # which also enables the isotope-fit cutoff and labeled spectra.
    'input_kind': 'csv',
    'scan_id': None,
    'deconv_algorithm': 'isodec',
    'centroided': True,   # False = read/deconvolute from profile-mode data instead
    # Isotope-fit cosine cutoff (raw-file input only): a match only counts if
    # its observed isotope cluster fits the assigned formula with cosine >=
    # this value. Applied identically to targets and decoys; 0 disables.
    'isotope_cosine_cutoff': 0.8,
    # Which cosine the cutoff applies to: 'cosine_fit' (hydrogen-shift
    # mixture fit) or 'cosine' (single-envelope cosine).
    'isotope_score_metric': 'cosine_fit',
    # Charge carriers to search: 'H' (protonated, [M+zH]), 'Na', 'K' and/or
    # custom cation formulas (e.g. 'NH4'); each non-proton carrier replaces
    # one proton, with up to max_adduct_ions of them per fragment (never
    # more than its charge). custom_adduct adds one more formula (GUI
    # field). 'adducts' is the older v0.1.10 form (Na/K plus protonated).
    'charge_carriers': ['H'],
    'custom_adduct': '',
    'max_adduct_ions': 1,
    'adducts': [],
    # Amide end-group types to search (any of N_ION_LABELS + C_ION_LABELS).
    'ion_types': N_ION_LABELS + C_ION_LABELS,
    # Replicate spectra: a list of {'file', 'scan_id'} dicts (same input
    # type); empty = the single 'file'/'scan_id'. A fragment counts only if
    # found in >= min_replicates of them.
    'replicates': [],
    'min_replicates': 1,
    # Ignore deconvoluted peaks below this % of the most intense peak.
    'min_relative_intensity': 0.0,
    # IsoDec settings. IsoDec's own defaults (3 peaks, M+1/M >= 0.1, data
    # threshold 0.05) drop small fragments below ~450 Da; these relaxed
    # values recover them (octreotide: 21 more low-mass matches, all < 2 ppm).
    'isodec_min_peaks': 2,
    'isodec_min_plusone_ratio': 0.0,
    'isodec_data_threshold': 0.0,
    # Weight matched sites by fragment length in the significance test.
    'length_weighted': True,
    # Plot appearance.
    'peptide_name': '',
    'font_family': None,
    'font_size': DEFAULT_FONT_SIZE,
    'legend_scale': DEFAULT_LEGEND_SCALE,   # legend text size, x font_size
    # False = score only (no files/figures), used by the FASTA search.
    'write_outputs': True,
}

# Deconvoluted spectra keyed by file/scan/settings, so repeated analyses of
# the same spectrum (e.g. a FASTA search) read and deconvolute it once.
_SPECTRUM_CACHE = {}

def _read_spectrum(cfg, spec, report, tag):
    import cycfrag_raw as craw
    input_kind = cfg['input_kind']
    if input_kind == 'csv':
        path = os.path.abspath(spec['file'])
        key = ('csv', path, os.path.getmtime(path))
    else:
        isodec = {'minpeaks': int(cfg['isodec_min_peaks']),
                  'plusoneintwindowlb': float(cfg['isodec_min_plusone_ratio']),
                  'datathreshold': float(cfg['isodec_data_threshold'])}
        key = (input_kind, os.path.abspath(spec['file']), spec.get('scan_id'), bool(cfg['centroided']),
               cfg['deconv_algorithm'], tuple(sorted(isodec.items())))
    if key in _SPECTRUM_CACHE:
        return _SPECTRUM_CACHE[key]

    data = {'raw_mz': None, 'raw_intensity': None, 'charge_by_mass': {}, 'fit_spectrum': None,
            'fit_is_profile': False, 'scan_info': None}
    if input_kind == 'csv':
        report(f"{tag}Reading deconvoluted peak list {spec['file']}...")
        data['peaks'] = file_read(spec['file'])
    else:
        centroided = bool(cfg['centroided'])
        report(f"{tag}Reading scan {spec['scan_id']} from {spec['file']} "
               f"({'centroided' if centroided else 'profile'} mode)...")
        raw_mz, raw_intensity, data['scan_info'] = craw.get_scan(input_kind, spec['file'], spec['scan_id'],
                                                                 centroided=centroided)
        report(f"{tag}Deconvoluting with {cfg['deconv_algorithm']}...")
        deconv_df = craw.deconvolute(raw_mz, raw_intensity, algorithm=cfg['deconv_algorithm'],
                                     centroided=centroided, settings=dict(key[-1]))
        data['peaks'] = deconv_df[['Mass', 'Intensity', 'RelIntensity']].reset_index(drop=True)
        data['charge_by_mass'] = dict(zip(deconv_df['Mass'], deconv_df['charge']))
        data['raw_mz'], data['raw_intensity'] = raw_mz, raw_intensity
        # The isotope-fit cosine uses profile data when the file has it:
        # centroiding thresholds away weak M+2..M+4 peaks and can shift or
        # merge centroids. Falls back to centroids for centroid-only data.
        fit_mz, fit_intensity = raw_mz, raw_intensity
        data['fit_is_profile'] = not centroided
        if centroided:
            try:
                report(f"{tag}Reading profile-mode spectrum for isotope fitting...")
                p_mz, p_int = craw.get_scan_peaks(input_kind, spec['file'], spec['scan_id'], centroided=False)
                if p_mz is not None and len(p_mz) > 0:
                    fit_mz, fit_intensity = p_mz, p_int
                    data['fit_is_profile'] = True
            except Exception as e:
                report(f"Profile data unavailable ({e}); isotope fit will use centroids.")
        data['fit_spectrum'] = craw.prepare_fit_spectrum(fit_mz, fit_intensity)
    if len(_SPECTRUM_CACHE) > 12:
        _SPECTRUM_CACHE.clear()
    _SPECTRUM_CACHE[key] = data
    return data

def run_analysis(settings, progress_callback=None):
    """Run the full CYCFrag pipeline for one set of settings (as produced by
    the GUI, or DEFAULT_SETTINGS with overrides). Writes CSV/JPG/HTML
    outputs (unless write_outputs is False) and returns a dict with the
    summary numbers, dataframes, figures and output file paths."""
    global AA_MASSES, AA_FORMULAS, PTM_LIBRARY, coverage_weight_factor

    cfg = {**DEFAULT_SETTINGS, **settings}
    if 'disulfide' in settings and 'ss_cleavage' not in settings:   # pre-1.0.5 setting name
        cfg['ss_cleavage'] = bool(settings['disulfide'])
    write_outputs = bool(cfg['write_outputs'])

    def report(msg):
        if progress_callback:
            progress_callback(msg)

    coverage_weight_factor = float(cfg['coverage_weight_factor'])
    report("Loading residue/PTM library...")
    AA_MASSES, AA_FORMULAS, PTM_LIBRARY = load_residue_library(cfg['residue_library_file'])

    selected_ions = set(cfg['ion_types'])
    unknown = selected_ions - set(N_ION_LABELS + C_ION_LABELS)
    if unknown:
        raise ValueError(f"Unknown ion type(s): {sorted(unknown)}")
    abc_labels = [l for l in N_ION_LABELS if l in selected_ions]
    xyz_labels = [l for l in C_ION_LABELS if l in selected_ions]
    if not abc_labels or not xyz_labels:
        raise ValueError("Select at least one a/b/c-type and one x/y/z-type ion type.")
    ss_labels = list(SS_END_LABELS) if cfg['ss_cleavage'] else []
    ion_selection = abc_labels + xyz_labels + ss_labels
    shift_selection = set(ion_selection)

    PPM_error = float(cfg['PPM_error'])
    max_decoys = int(cfg['num_decoys'])  # a maximum; see generate_decoys
    output_dir = cfg['output_dir'] or '.'

    # ---- sequence and topology (the sequence is never rotated) ----
    plain, inline_ptms, inline_d = parse_inline_sequence(cfg['inputseq'])
    if not plain:
        raise ValueError("Enter a sequence first.")
    profile = build_residue_profile(plain, inline_ptms + list(cfg['ptms']),
                                    list(inline_d) + list(cfg['d_positions'] or []))
    chain_specs = [dict(c) for c in (cfg['chains'] or []) if (c.get('sequence') or '').strip()]
    crosslinks = list(cfg['crosslinks'] or [])
    ss_given = list(cfg['disulfide_pairs'] or [])
    if cfg['branch_seq']:   # older single-branch settings
        chain_specs.append({'sequence': cfg['branch_seq'], 'ptms': list(cfg['branch_ptms'] or [])})
        ref_a = str(cfg['ring_attachment_pos'])
        ref_b = f"{CHAIN_NAMES[len(chain_specs)]}{cfg['branch_attachment_pos']}"
        if cfg['bond_type'] == 'disulfide':
            ss_given.append((ref_a, ref_b))
        else:
            crosslinks.append({'type': cfg['bond_type'], 'a': ref_a, 'b': ref_b})
    if len(chain_specs) >= len(CHAIN_NAMES):
        raise ValueError(f"At most {len(CHAIN_NAMES) - 1} extra chains")
    chain_profiles = []
    for ci, c in enumerate(chain_specs, 1):
        c_plain, c_ptms, c_d = parse_inline_sequence(c['sequence'])
        if not c_plain:
            raise ValueError(f"Chain {CHAIN_NAMES[ci]} has no residues")
        try:
            chain_profiles.append(build_residue_profile(c_plain, c_ptms + list(c.get('ptms') or []),
                                                        list(c_d) + list(c.get('d_positions') or [])))
        except ValueError as e:
            raise ValueError(f"Chain {CHAIN_NAMES[ci]}: {e}") from None
    chain_plain = [''.join(r['aa'] for r in prof) for prof in chain_profiles]
    topology, ss_bonds = resolve_topology(plain, cfg['cyclization'], cfg['disulfide_pair'], ss_given, chain_plain)
    links = resolve_links(crosslinks, [len(plain)] + [len(c) for c in chain_plain])
    ss_pairs = [(a[1], b[1]) for a, b in ss_bonds if a[0] == 0 and b[0] == 0]

    def molecule_for(prof, chain_profs=None):
        return build_molecule([prof] + list(chain_profiles if chain_profs is None else chain_profs), topology,
                              ss_bonds, ss_cleavable=cfg['ss_cleavage'], links=links)

    mol = molecule_for(profile)
    cycles, components = molecule_cycles(mol)
    if components > 1:
        raise ValueError("Every extra chain must be joined to the main chain by a disulfide or cross-link")
    max_cleavages = int(cfg['max_cleavages'] or 0) or auto_max_cleavages(mol)
    report(f"Topology: {len(mol['nodes'])} residues, {cycles} ring(s); cleaving up to {max_cleavages} bonds "
           f"per fragment...")
    # Charge carriers: charge_carriers (+ the older 'adducts' list, which
    # implies the protonated form too)
    carriers = list(cfg['charge_carriers'] or [])
    if cfg['adducts']:
        carriers = (carriers or ['H']) + list(cfg['adducts'])
    if (cfg.get('custom_adduct') or '').strip():
        carriers.append(cfg['custom_adduct'])
    states = adduct_states(carriers or ['H'], cfg['max_adduct_ions'])
    variants = [st for st in states if st[0]]           # the non-proton adduct states
    if states != [PROTONATED]:
        report(f"Charge carriers searched: {', '.join(st[0] or '+H' for st in states)}")
    library = add_adduct_variants(build_fragment_library(mol, abc_labels, xyz_labels, ss_labels, max_cleavages),
                                  states)
    info = site_info(library)
    precursor_mass = molecule_mass(mol)

    # ---- replicate spectra ----
    replicate_specs = list(cfg['replicates'] or []) or [{'file': cfg['file'], 'scan_id': cfg['scan_id']}]
    n_reps = len(replicate_specs)
    min_reps = int(cfg['min_replicates'] or 1)
    if not 1 <= min_reps <= n_reps:
        raise ValueError(f"min_replicates must be between 1 and {n_reps} (the number of replicate spectra)")
    input_kind = cfg['input_kind']
    for i, spec in enumerate(replicate_specs, 1):
        if not spec.get('file'):
            raise ValueError(f"Replicate {i} has no spectrum file")
        if input_kind != 'csv' and spec.get('scan_id') is None:
            raise ValueError(f"Replicate {i} has no scan selected")
    custom_name = os.path.splitext(os.path.basename(replicate_specs[0]['file']))[0]
    if n_reps > 1:
        custom_name += f"_x{n_reps}_min{min_reps}of{n_reps}"
    if input_kind != 'csv':
        import cycfrag_raw as craw

    min_rel = float(cfg['min_relative_intensity'] or 0.0)
    reps = []
    for i, spec in enumerate(replicate_specs, 1):
        tag = f"replicate {i}/{n_reps}: " if n_reps > 1 else ""
        data = _read_spectrum(cfg, spec, report, tag)
        peaks = data['peaks']
        rep = dict(data, index=i, file=spec['file'], scan_id=spec.get('scan_id'), iso_cache={},
                   observed_all=peaks, observed=peaks[peaks['RelIntensity'] >= min_rel].reset_index(drop=True))
        if min_rel > 0:
            report(f"{tag}Intensity threshold {min_rel:g}%: kept {len(rep['observed'])} of {len(peaks)} peaks")
        reps.append(rep)

    p_window = window_probability([r['observed'] for r in reps], PPM_error, min_reps)
    length_weighted = bool(cfg['length_weighted'])

    # ---- isotope-fit cosine cutoff (raw-file input only) ----
    # Filters only remove matches and p_site is not reduced to compensate,
    # so the test stays valid (conservative). Matches whose cluster can't be
    # scored (no charge from deconvolution, single-peak envelope) are kept.
    iso_cutoff = float(cfg['isotope_cosine_cutoff'] or 0.0)
    iso_metric = cfg['isotope_score_metric']
    iso_value_key = 'cosine_fit' if iso_metric == 'cosine_fit' else 'cosine'
    has_fit_spectrum = any(r['fit_spectrum'] is not None for r in reps)
    use_cutoff = has_fit_spectrum and iso_cutoff > 0

    def match_shifts(matched):
        return [hydrogen_shifts_for([lab for lab, _, _ in ends], shift_selection) for ends in matched['_ends']]

    def iso_eval(rep, obs_mass, formula, shifts):
        key = (obs_mass, tuple(sorted(formula.items())), shifts)
        cache = rep['iso_cache']
        if key not in cache:
            charge = rep['charge_by_mass'].get(obs_mass)
            result = None
            if charge and rep['fit_spectrum'] is not None:
                fit = craw.hshift_isotope_fit(formula, charge, obs_mass, rep['fit_spectrum'], shifts=shifts)
                cos = craw.cosine_isotope_score(formula, charge, obs_mass, None, None, spectrum=rep['fit_spectrum'])
                if fit is not None and cos is not None:
                    result = {'cosine': cos, **fit}
            cache[key] = result
        return cache[key]

    def cosine_keep(rep, matched):
        if not use_cutoff or matched.empty:
            return np.ones(len(matched), dtype=bool)
        evals = (iso_eval(rep, m, f, sh) for m, f, sh in
                 zip(matched['Observed_mass'], matched['formula'], match_shifts(matched)))
        return np.array([r is None or r[iso_value_key] >= iso_cutoff for r in evals], dtype=bool)

    frag_cols = ['site', 'ion_combo']

    def match_replicates(lib, need_formula=True):
        """Match a fragment library against every replicate and apply the
        replicate rule. Returns (long, consensus, hit_sites): every match in
        every replicate (with passes_cosine_cutoff / fragment_kept), one row
        per kept fragment, and the set of sites with a kept fragment."""
        parts = []
        for rep in reps:
            m, _ = match_arcs_to_observed(lib, rep['observed'], PPM_error, ['site'])
            if variants and not m.empty:
                # an ion can't carry more metal ions than charges
                z = m['Observed_mass'].map(rep['charge_by_mass']).fillna(0).astype(int)
                m = m[(m['n_metal'] == 0) | (z <= 0) | (m['n_metal'] <= z)].reset_index(drop=True)
            if need_formula or use_cutoff:
                m = finalize_formula(m)
            parts.append(m.assign(replicate=rep['index'], passes_cosine_cutoff=cosine_keep(rep, m)))
        long = pd.concat(parts, ignore_index=True)
        if long.empty:
            return long.assign(fragment_kept=pd.Series(dtype=bool), n_rep_found=pd.Series(dtype=int)), long, set()
        passing = long[long['passes_cosine_cutoff']]
        counts = passing.groupby(frag_cols)['replicate'].nunique()
        found = [counts.get(k, 0) for k in long[frag_cols].itertuples(index=False, name=None)]
        long['n_rep_found'] = np.array(found, dtype=int)
        if n_reps == 1:
            long['fragment_kept'] = long['passes_cosine_cutoff']
            consensus = long[long['fragment_kept']].reset_index(drop=True)
        else:
            long['fragment_kept'] = long['passes_cosine_cutoff'] & (long['n_rep_found'] >= min_reps)
            kept = long[long['fragment_kept']]
            best = kept.sort_values('ppm').drop_duplicates(frag_cols + ['replicate'])
            stats = best.groupby(frag_cols, sort=False).agg(
                Observed_mass=('Observed_mass', 'mean'), Intensity=('Intensity', 'mean'),
                ppm=('ppm', 'mean'), n_replicates=('replicate', 'nunique'),
                replicates=('replicate', lambda s: ';'.join(str(v) for v in sorted(set(s))))).reset_index()
            fixed = best.drop_duplicates(frag_cols).drop(
                columns=['Observed_mass', 'Intensity', 'ppm', 'replicate', 'passes_cosine_cutoff',
                         'fragment_kept', 'n_rep_found'])
            consensus = fixed.merge(stats, on=frag_cols, how='inner')
        hit_sites = set(consensus['site']) if not consensus.empty else set()
        return long, consensus, hit_sites

    def evaluate(lib, need_formula=True):
        long, consensus, hits = match_replicates(lib, need_formula)
        covered = [s.split(',') for s in consensus['site'].unique()] if not consensus.empty else []
        cov = compute_coverage(covered, len(mol['nodes']))
        pcs, p = score_sites(hits, info, p_window, length_weighted, cov)
        return long, consensus, hits, pcs, p, cov

    report("Scoring target sequence...")
    target_long, target_matches, target_hits, target_pcs, target_p, target_cov = evaluate(library)
    results = [{'type': 'target', 'sequence': '/'.join(display_sequence(d) for d in [profile] + chain_profiles),
                'pcs': target_pcs, 'p_value': target_p,
                'coverage': target_cov,
                'sites_hit': len(target_hits)}]

    # Decoys shuffle every chain separately; bonded residues (disulfide Cys,
    # cross-link points) stay in place so the topology is unchanged.
    bonded = {r for pair in ss_bonds for r in pair} | {r for l in links for r in (l['a'], l['b'])}
    all_profiles = [profile] + chain_profiles
    decoy_list, decoy_patterns_available = generate_decoys(
        all_profiles, max_decoys,
        fixed_positions=[[p for c, p in bonded if c == ci] for ci in range(len(all_profiles))],
        keep_terminal_ptms=[ci > 0 or topology != 'head_to_tail' for ci in range(len(all_profiles))],
        rotation_invariant=[ci == 0 and topology == 'head_to_tail' for ci in range(len(all_profiles))])
    num_decoys = len(decoy_list)
    if num_decoys < max_decoys:
        report(f"Only {num_decoys} distinct decoy mass patterns exist (maximum {max_decoys}); using all of them.")
    for i, dprofiles in enumerate(decoy_list, 1):
        dprofile = dprofiles[0]
        if i == 1 or i % max(1, num_decoys // 10) == 0 or i == num_decoys:
            report(f"Scoring decoy {i}/{num_decoys}...")
        dlib = add_adduct_variants(build_fragment_library(molecule_for(dprofile, dprofiles[1:]), abc_labels,
                                                          xyz_labels, ss_labels, max_cleavages), states)
        _, _, dhits, dpcs, dp, dcov = evaluate(dlib, need_formula=False)
        results.append({'type': 'decoy', 'sequence': '/'.join(display_sequence(d) for d in dprofiles),
                        'pcs': dpcs, 'p_value': dp,
                        'coverage': dcov,
                        'sites_hit': len(dhits)})

    report("Finalizing results...")
    df = pd.DataFrame(results)
    decoys_df = df[df.type == 'decoy']
    frac_decoys_beat_target = float((decoys_df['pcs'] >= target_pcs).mean()) if len(decoys_df) else float('nan')

    best_target_matches_all, best_target_matches = target_long, target_matches
    # Per-match isotope-fit annotation, in that match's own replicate spectrum.
    if has_fit_spectrum and not best_target_matches_all.empty:
        rep_by_index = {r['index']: r for r in reps}
        cols = {'cosine_score': [], 'cosine_fit': [], 'frac_assigned': [], 'dominant_shift': [],
                'h_shifts_fitted': []}
        for ri, m, f, sh in zip(best_target_matches_all['replicate'], best_target_matches_all['Observed_mass'],
                                best_target_matches_all['formula'], match_shifts(best_target_matches_all)):
            r = iso_eval(rep_by_index[ri], m, f, sh)
            cols['h_shifts_fitted'].append(' '.join(f'{k:+d}' for k in sh))
            cols['cosine_score'].append(r['cosine'] if r else None)
            cols['cosine_fit'].append(r['cosine_fit'] if r else None)
            cols['frac_assigned'].append(r['frac_assigned'] if r else None)
            cols['dominant_shift'].append(r['dominant_shift'] if r else None)
        best_target_matches_all = best_target_matches_all.assign(**cols)

    n_rejected = int((~best_target_matches_all['passes_cosine_cutoff'].astype(bool)).sum()) \
        if not best_target_matches_all.empty else 0
    if not has_fit_spectrum:
        iso_note = "isotope cosine cutoff not applied (needs raw-file input)"
    elif not use_cutoff:
        iso_note = "isotope cosine cutoff disabled (0)"
    else:
        iso_note = None

    # Fragments explained: of ALL deconvoluted masses in each replicate, how
    # many have at least one counted fragment assignment.
    explained = []
    for r in reps:
        kept = (best_target_matches_all[(best_target_matches_all['replicate'] == r['index'])
                                        & best_target_matches_all['fragment_kept']]
                if not best_target_matches_all.empty else None)
        peaks = set(kept['Observed_mass']) if kept is not None else set()
        n_total = len(r['observed_all'])
        explained.append({'peaks_explained': len(peaks), 'peaks_total': n_total,
                          'explained_pct': 100.0 * len(peaks) / n_total if n_total else 0.0})

    # Observed precursor: the deconvoluted mass closest to the calculated
    # one, if within max(ppm tolerance, 20 ppm).
    # With adducts searched, the precursor's adduct states count too
    # (closest of all; 'adduct' says which).
    precursor_states = states
    closest, precursor_observed = [], []
    for r in reps:
        obs = r['observed_all']['Mass'].to_numpy()
        if not len(obs):
            closest.append(float('nan')); precursor_observed.append(None)
            continue
        best = None
        for label, shift, _, _ in precursor_states:
            ppm_all = (obs - (precursor_mass + shift)) / (precursor_mass + shift) * 1e6
            k = int(np.argmin(np.abs(ppm_all)))
            if best is None or abs(ppm_all[k]) < abs(best[1]):
                best = (k, float(ppm_all[k]), label)
        k, ppm_k, label = best
        closest.append(abs(ppm_k))
        precursor_observed.append({'mass': float(obs[k]), 'ppm': ppm_k, 'adduct': label,
                                   'charge': r['charge_by_mass'].get(obs[k])}
                                  if abs(ppm_k) <= max(PPM_error, 20.0) else None)
    # Precursor isotope fit (raw-file input): the scan's selected precursor
    # cluster against the intact formula's theoretical isotope envelope.
    precursor_formula = molecule_formula(mol)
    precursor_fits = []
    for r in reps:
        fit = None
        if r['fit_spectrum'] is not None:
            # adduct state of the scan's selected precursor (closest m/z)
            label0, shift0, f0, _ = states[0]
            state = (label0, precursor_mass + shift0, add_formula(precursor_formula, f0))
            si = r.get('scan_info')
            if len(states) > 1 and si and si.get('precursor_mz'):
                cands = []
                for label, shift, f, n in precursor_states:
                    zc = craw.selected_precursor_charge(precursor_mass + shift, si)
                    if zc and n <= zc:
                        cands.append((abs((precursor_mass + shift) / zc + craw.PROTON_MASS - si['precursor_mz']),
                                      label, precursor_mass + shift, add_formula(precursor_formula, f)))
                if cands:
                    state = min(cands, key=lambda c: c[0])[1:]
            label, pmass, pformula = state
            z = craw.best_precursor_charge(pformula, pmass, r['fit_spectrum'], si)
            fit = craw.precursor_isotope_fit(pformula, pmass, z, r['fit_spectrum'], si)
            if fit:
                fit.update(adduct=label, neutral_mass=pmass, formula=pformula)
        precursor_fits.append(fit)
    precursor_iso_summary = [None if f is None else
                             {'charge': f['charge'], 'adduct': f['adduct'], 'cosine': f['cosine'],
                              'cosine_window': f['cosine_window'],
                              'n_in_window': f['n_in_window'], 'n_isotopes': len(f['mz']),
                              'mono_ppm': f['mono_ppm'], 'window': f['window']} for f in precursor_fits]
    ss_text = [f"{residue_ref_text(a, 'C')}–{residue_ref_text(b, 'C')}" for a, b in ss_bonds]
    link_text = [f"{l['type']} {residue_ref_text(l['a'])}–{residue_ref_text(l['b'])}" for l in links]
    topology_text = ', '.join(([] if topology == 'disulfide' else [topology.replace('_', '-')])
                              + (['disulfide' + ('s ' if len(ss_text) > 1 else ' ') + ', '.join(ss_text)]
                                 if ss_text else [])
                              + link_text) or topology
    chain_text = [f"chain {CHAIN_NAMES[ci]}: {display_sequence(prof)}" for ci, prof in enumerate(chain_profiles, 1)]
    if chain_text:
        topology_text += '; ' + '; '.join(chain_text)

    summary = {
        'custom_name': custom_name,
        'branch_enabled': bool(chain_profiles),
        'chains': [display_sequence(prof) for prof in chain_profiles],
        'disulfide_bonds': ss_text,
        'crosslinks': link_text,
        'max_cleavages': max_cleavages,
        'rings': cycles,
        'best_target_pcs': float(target_pcs),
        'best_target_p_value': float(target_p),
        'sites_hit': len(target_hits),
        'sites_searched': len(info),
        'coverage': float(target_cov),
        'num_decoys': num_decoys,
        'num_decoys_max': max_decoys,
        'decoy_patterns_available': decoy_patterns_available,
        'decoy_median_p_value': float(decoys_df['p_value'].median()) if len(decoys_df) else float('nan'),
        'frac_decoys_beat_target': frac_decoys_beat_target,
        'best_target_seq': display_sequence(profile),
        'topology': topology,
        'topology_text': topology_text,
        'disulfide_pairs': ss_pairs,
        'precursor_mass': precursor_mass,
        'precursor_closest_ppm': closest,
        'precursor_observed': precursor_observed,
        'precursor_formula': format_formula(precursor_formula),
        'precursor_isotope_fit': precursor_iso_summary,
        'isotope_cutoff_applied': use_cutoff,
        'isotope_cosine_cutoff': iso_cutoff,
        'isotope_score_metric': iso_metric,
        'isotope_note': iso_note,
        'ion_types': ion_selection,
        'adducts': [v[0] for v in variants],
        'charge_carriers': [st[0] or '+H' for st in states],
        'matches_rejected_by_cutoff': n_rejected,
        'matches_total': len(best_target_matches_all),
        'peptide_name': (cfg['peptide_name'] or '').strip(),
        'n_replicates': n_reps,
        'min_replicates': min_reps,
        'replicate_files': [f"{r['file']}" + (f" (scan {r['scan_id']})" if r['scan_id'] is not None else '')
                            for r in reps],
        'fragments_kept': len(best_target_matches),
        'min_relative_intensity': min_rel,
        'length_weighted': length_weighted,
        'peaks_used': [len(r['observed']) for r in reps],
        'peaks_total': [len(r['observed_all']) for r in reps],
        'fragments_explained': explained,
    }
    if not write_outputs:
        report("Done.")
        return {'summary': summary, 'results_df': df, 'matches_df': best_target_matches,
                'all_matches_df': best_target_matches_all, 'library_df': None, 'output_files': {}}

    report("Writing outputs...")
    os.makedirs(output_dir, exist_ok=True)
    out_csv = os.path.join(output_dir, f"CYCFrag_results_{custom_name}.csv")
    df.to_csv(out_csv, index=False)

    def export(frame):
        out = finalize_formula(frame).copy()
        out['formula'] = out['formula'].apply(format_formula)
        out['ends'] = ['; '.join(f"{lab}@{'' if ch == 'main' else ch}{'C' + str(pos) if role == 'ss' else pos}"
                                 for lab, role, ch, pos in e) for e in out['_chain_ends']]
        return out.drop(columns=['_ends', '_main_pos', '_chain_ends', '_chain_pos'], errors='ignore')

    matches_csv = None
    if not best_target_matches_all.empty:
        matches_csv = os.path.join(output_dir, f"CYCFrag_matches_{custom_name}.csv")
        export(best_target_matches_all).to_csv(matches_csv, index=False)
    consensus_csv = None
    if n_reps > 1 and not best_target_matches.empty:
        consensus_csv = os.path.join(output_dir, f"CYCFrag_consensus_{custom_name}.csv")
        export(best_target_matches).to_csv(consensus_csv, index=False)
    library_csv = os.path.join(output_dir, f"CYCFrag_library_{custom_name}.csv")
    if len(library) <= LIBRARY_FORMULA_ROWS:
        export(library).to_csv(library_csv, index=False)
    else:
        # Very large libraries (several bonds, all ion types) run to hundreds
        # of thousands of rows / gigabytes: write one row per fragment with
        # its end-group count and mass range instead.
        report(f"Library has {len(library):,} rows; writing one row per fragment...")
        (library.groupby(['site', 'fragment', 'residues', 'n_res', 'n_combos'], sort=False)['mass']
                .agg(mass_min='min', mass_max='max').reset_index().drop(columns='site')
                .to_csv(library_csv, index=False))

    plot_name = summary['peptide_name'] or custom_name
    style = {'font_family': cfg['font_family'] or None, 'font_size': cfg['font_size'] or DEFAULT_FONT_SIZE,
             'legend_scale': cfg['legend_scale'] or DEFAULT_LEGEND_SCALE}
    display = make_display(profile, mol, cfg['label_d_amino_acids'])
    replicate_note = f"  |  kept if in >= {min_reps} of {n_reps} replicates" if n_reps > 1 else ""
    explained_text = ' / '.join(f"{e['peaks_explained']}/{e['peaks_total']} ({e['explained_pct']:.0f}%)"
                                for e in explained)
    precursor_text = ' / '.join(f"observed {o['mass']:.4f} Da{(' ' + o['adduct']) if o.get('adduct') else ''} "
                                f"({o['ppm']:+.1f} ppm)" if o else 'not observed'
                                for o in precursor_observed)
    # (the precursor isotope fit has its own plot and summary line)

    fragment_map_fig = build_fragment_map(display, best_target_matches)
    decoy_text = (f"{100 * frac_decoys_beat_target:.1f}% of {num_decoys}" if num_decoys
                  else "none (no distinct shuffled mass pattern)")
    stats_size = round(float(style['font_size']) * 1.1, 1)
    fragment_map_fig.update_layout(margin=dict(t=150, r=200))
    apply_plot_style(fragment_map_fig,
                     (f"{plot_name}  ({display_sequence(profile)}, {topology_text})<br>"
                      f"<span style='font-size:{stats_size}px'>"
                      f"PCS: {target_pcs:.2f}  |  p-value: {target_p:.2e}  |  "
                      f"Decoys ≥ target: {decoy_text}{replicate_note}<br>"
                      f"Sequence coverage: {100 * target_cov:.0f}%  |  "
                      f"Fragments explained: {explained_text}<br>"
                      f"Precursor: calc. {precursor_mass:.4f} Da  |  {precursor_text}</span>"), **style)
    fragmentmap_jpg = os.path.join(output_dir, f"CYCFrag_fragmentmap_{custom_name}.jpg")
    fragment_map_fig.write_image(fragmentmap_jpg, width=1400, height=fragment_map_height(fragment_map_fig),
                                 scale=2)

    # abundance by position: CSV only (the figure was removed in v1.0.5b)
    abundance_csv = os.path.join(output_dir, f"CYCFrag_abundance_{custom_name}.csv")
    fragment_abundance_table(display, best_target_matches).to_csv(abundance_csv, index=False)

    summary_plots = {
        'iontypes': (build_ion_type_abundance(best_target_matches), 'Abundance by Ion Type'),
        'ionpairs': (build_ion_pair_abundance(best_target_matches), 'Abundance by Ion-Type Combination'),
        'residues': (build_residue_cleavage_abundance(display, best_target_matches),
                     'Cleavage Abundance by Residue'),
    }
    summary_figs, summary_files = {}, {}
    for key, ((fig, table), title) in summary_plots.items():
        apply_plot_style(fig, f"{plot_name} -- {title}", **style)
        jpg = os.path.join(output_dir, f"CYCFrag_{key}_{custom_name}.jpg")
        csv = os.path.join(output_dir, f"CYCFrag_{key}_{custom_name}.csv")
        fig.write_image(jpg, width=1400, height=700, scale=2)
        table.to_csv(csv, index=False)
        summary_figs[f'{key}_fig'] = fig
        summary_files[f'{key}_jpg'] = jpg
        summary_files[f'{key}_csv'] = csv

    def replicate_rows(frame, rep, kept_only):
        if frame is None or frame.empty:
            return frame
        sel = frame['replicate'] == rep['index']
        if kept_only:
            sel &= frame['fragment_kept']
        return frame[sel]

    deconv_tables = []
    for rep in reps:
        table = deconvoluted_peak_table(rep['observed_all'], replicate_rows(best_target_matches_all, rep, True),
                                        replicate_rows(best_target_matches_all, rep, False), rep['charge_by_mass'])
        table.insert(0, 'replicate', rep['index'])
        if 'relative_intensity_pct' in table.columns:
            table.insert(4, 'above_threshold', table['relative_intensity_pct'] >= min_rel)
        deconv_tables.append(table)
    deconv_csv = os.path.join(output_dir, f"CYCFrag_deconv_{custom_name}.csv")
    # rounded for the CSV only (the threshold above uses the full values):
    # intensity to 4 significant figures, percentages and ppm to 2 decimals
    deconv_out = pd.concat(deconv_tables, ignore_index=True)
    if 'Intensity' in deconv_out.columns:
        deconv_out['Intensity'] = deconv_out['Intensity'].map(
            lambda v: float(f"{v:.4g}") if pd.notna(v) else v)
    for col in ('relative_intensity_pct', 'best_ppm'):
        if col in deconv_out.columns:
            deconv_out[col] = pd.to_numeric(deconv_out[col], errors='coerce').round(2)
    deconv_out.to_csv(deconv_csv, index=False)
    summary_files['deconv_csv'] = deconv_csv

    def isotope_entries(rep, frame=None):
        """One entry per matched peak in this replicate: the best-ppm
        assignment's formula and charge, labeled with its end groups and
        residues (+n for further candidate assignments at the same peak)."""
        kept = replicate_rows(best_target_matches_all, rep, True) if frame is None else frame
        entries = []
        if kept is None or kept.empty:
            return entries
        for mass, grp in kept.sort_values('ppm').groupby('Observed_mass', sort=True):
            best = grp.iloc[0]
            charge = rep['charge_by_mass'].get(mass)
            if not charge:
                continue
            more = len(grp) - 1
            label = f"{best['ion_combo']} [{best['fragment']}]" + (f" (+{more})" if more else "")
            cos = best['cosine_score'] if 'cosine_score' in grp.columns else None
            entries.append({'label': label, 'formula': best['formula'], 'formula_str': format_formula(best['formula']),
                            'charge': int(charge), 'neutral_mass': float(mass), 'ppm': float(best['ppm']),
                            'cosine': None if cos is None or pd.isna(cos) else float(cos)})
        return entries

    # Precursor isotope pattern: one panel per replicate
    if any(precursor_fits):
        panels = []
        for r, fit, fs in zip(reps, precursor_fits, precursor_iso_summary):
            if fit:
                rep_tag = f"Replicate {r['index']}: " if n_reps > 1 else ""
                panels.append((f"{rep_tag}{fit['charge']}+{(' ' + fit['adduct']) if fit.get('adduct') else ''} (scan {r['scan_id']}), M+0 {fit['mono_ppm']:+.1f} ppm<br>"
                               f"{'isotope ' + precursor_isotope_text(fs).split('isotope ', 1)[1]}", fit, r['fit_spectrum']))
        fig = craw.build_precursor_isotope_plot(panels, profile=all(r['fit_is_profile'] for r in reps
                                                                    if r['fit_spectrum'] is not None))
        apply_plot_style(fig, f"{plot_name} -- Precursor Isotope Pattern vs intact "
                              f"{craw.formula_html(format_formula(precursor_formula))} ({precursor_mass:.4f} Da)",
                         subplot_title_scale=0.9, **style)
        pre_jpg = os.path.join(output_dir, f"CYCFrag_precursor_isotopes_{custom_name}.jpg")
        pre_csv = os.path.join(output_dir, f"CYCFrag_precursor_isotopes_{custom_name}.csv")
        fig.write_image(pre_jpg, width=1400, height=700, scale=2)   # GUI previews need 1400x700
        craw.precursor_isotope_table([(r['index'], f) for r, f in zip(reps, precursor_fits)]).to_csv(pre_csv,
                                                                                                    index=False)
        summary_figs['precursor_isotopes_fig'] = fig
        summary_files['precursor_isotopes_jpg'] = pre_jpg
        summary_files['precursor_isotopes_csv'] = pre_csv

    raw_reps = [r for r in reps if r['raw_mz'] is not None and r['fit_spectrum'] is not None]
    # isotope grids get taller with larger text so their panel titles fit
    text_scale = max(1.0, float(style['font_size']) / DEFAULT_FONT_SIZE)
    if raw_reps:
        rep0 = raw_reps[0]
        grid_fig, grid_table, n_shown, n_total = craw.build_isotope_fit_grid(
            isotope_entries(rep0), rep0['fit_spectrum'], profile=rep0['fit_is_profile'], text_scale=text_scale)
        which = f" (replicate {rep0['index']})" if n_reps > 1 else ""
        more = f" -- {n_shown} most intense of {n_total} shown" if n_total > n_shown else ""
        apply_plot_style(grid_fig, f"{plot_name} -- Isotope Patterns, observed vs theoretical{which}{more}",
                         subplot_title_scale=0.85, **style)
        isotopes_jpg = os.path.join(output_dir, f"CYCFrag_isotopes_{custom_name}.jpg")
        isotopes_csv = os.path.join(output_dir, f"CYCFrag_isotopes_{custom_name}.csv")
        grid_fig.write_image(isotopes_jpg, width=1400, height=craw.isotope_grid_height(
            n_shown, text_scale=text_scale, max_panels=20), scale=2)
        grid_table.to_csv(isotopes_csv, index=False)
        summary_figs['isotopes_fig'] = grid_fig
        summary_files['isotopes_jpg'] = isotopes_jpg
        summary_files['isotopes_csv'] = isotopes_csv
        all_jpgs = []
        for r in raw_reps:
            all_fig, _, n_all, _ = craw.build_isotope_fit_grid(
                isotope_entries(r), r['fit_spectrum'], profile=r['fit_is_profile'], max_panels=None, text_scale=text_scale)
            if not n_all:
                continue
            rep_tag = f" (replicate {r['index']})" if n_reps > 1 else ""
            apply_plot_style(all_fig, f"{plot_name} -- All Matched Isotope Patterns{rep_tag}: "
                                      f"observed vs theoretical ({n_all} peaks)", subplot_title_scale=0.85, **style)
            suffix = f"_rep{r['index']}" if n_reps > 1 else ""
            path = os.path.join(output_dir, f"CYCFrag_isotopes_all_{custom_name}{suffix}.jpg")
            all_fig.write_image(path, width=1400, height=craw.isotope_grid_height(n_all, text_scale=text_scale),
                                scale=2)
            all_jpgs.append(path)
        summary_files['isotopes_all_jpg'] = all_jpgs[0] if all_jpgs else None
        summary_files['isotopes_all_jpgs'] = all_jpgs

    # Labeled spectra, one per replicate. With replicates, every fragment
    # that passed the cosine cutoff in that spectrum is labeled -- including
    # ones the "k of n" rule filtered out -- colored by how many replicates
    # it was found in.
    spectrum_fig, spectrum_htmls = None, []
    for rep in reps:
        if rep['raw_mz'] is None:
            continue
        if n_reps > 1:
            shown = best_target_matches_all[(best_target_matches_all['replicate'] == rep['index'])
                                            & best_target_matches_all['passes_cosine_cutoff']]
        else:
            shown = replicate_rows(best_target_matches_all, rep, True)
        display_spectrum = craw.prepare_fit_spectrum(rep['raw_mz'], rep['raw_intensity'])
        overlays = []
        for e in isotope_entries(rep, shown):
            res = craw.scaled_isotope_pattern(e['formula'], e['charge'], e['neutral_mass'], display_spectrum)
            if res is not None:
                overlays.append({'label': e['label'], 'mz': res[0], 'theo': res[1], 'nominal': res[4]})
        pfit = next(f for r, f in zip(reps, precursor_fits) if r is rep)
        if pfit:
            pres = craw.precursor_isotope_fit(pfit['formula'], pfit['neutral_mass'], pfit['charge'], display_spectrum,
                                              rep.get('scan_info'))
            if pres:
                overlays.append({'label': f"Precursor {pres['charge']}+{(' ' + pfit['adduct']) if pfit['adduct'] else ''}", 'mz': pres['mz'], 'theo': pres['theo'],
                                 'nominal': pres['nominal']})
        fig = craw.build_labeled_spectrum_plot(rep['raw_mz'], rep['raw_intensity'], shown, rep['charge_by_mass'],
                                               centroided=bool(cfg['centroided']), isotope_overlays=overlays,
                                               n_replicates=n_reps, precursor_mass=precursor_mass,
                                               scan_info=rep.get('scan_info'))
        suffix = f"_rep{rep['index']}" if n_reps > 1 else ""
        apply_plot_style(fig, f"{plot_name}{suffix} -- Labeled Spectrum (scan {rep['scan_id']})", **style)
        html = os.path.join(output_dir, f"CYCFrag_spectrum_{custom_name}{suffix}.html")
        fig.write_html(html, config={
            'toImageButtonOptions': {'format': 'jpeg', 'filename': f'CYCFrag_spectrum_{custom_name}{suffix}',
                                     'scale': 2},
        }, post_script=craw.TEXT_SIZE_POST_SCRIPT)
        spectrum_fig = spectrum_fig or fig
        spectrum_htmls.append(html)

    report("Done.")
    return {
        'summary': summary,
        'results_df': df,
        'matches_df': best_target_matches,
        'all_matches_df': best_target_matches_all,
        'library_df': library,
        'fragment_map_fig': fragment_map_fig,
        'spectrum_fig': spectrum_fig,
        **summary_figs,
        'output_files': {
            'results_csv': out_csv,
            'matches_csv': matches_csv,
            'consensus_csv': consensus_csv,
            'library_csv': library_csv,
            'fragmentmap_jpg': fragmentmap_jpg,
            'abundance_csv': abundance_csv,
            'spectrum_html': spectrum_htmls[0] if spectrum_htmls else None,
            'spectrum_htmls': spectrum_htmls,
            **summary_files,
        },
    }

# ---------------- FASTA ----------------
def read_fasta(path):
    """[{'name', 'sequence'}] from a FASTA file. Sequence lines are joined;
    letters keep their case (lowercase = D-amino acid) and inline '(Mod)'
    tags are kept."""
    entries, name, seq = [], None, []
    with open(path, encoding='utf-8', errors='ignore') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    entries.append({'name': name, 'sequence': ''.join(seq)})
                name, seq = line[1:].strip(), []
            elif name is not None:
                seq.append(''.join(ch for ch in line if ch.isalpha() or ch in '()'))
    if name is not None:
        entries.append({'name': name, 'sequence': ''.join(seq)})
    return [e for e in entries if e['sequence']]

def search_fasta(entries, settings, num_decoys=50, progress_callback=None):
    """Score every FASTA entry against the spectrum (same settings, topology
    'auto' per entry, fewer decoys, no output files). Returns a DataFrame
    ranked by p-value. The spectrum is read and deconvoluted once."""
    rows = []
    for k, entry in enumerate(entries, 1):
        if progress_callback:
            progress_callback(f"FASTA search {k}/{len(entries)}: {entry['name']}")
        s = {**settings, 'inputseq': entry['sequence'], 'cyclization': 'auto', 'disulfide_pair': None,
             'disulfide_pairs': [], 'chains': [], 'crosslinks': [], 'branch_seq': '', 'max_cleavages': 0,
             'ptms': [], 'd_positions': [], 'num_decoys': num_decoys, 'write_outputs': False,
             'peptide_name': entry['name']}
        try:
            res = run_analysis(s)
            sm = res['summary']
            rows.append({'name': entry['name'], 'sequence': entry['sequence'], 'topology': sm['topology_text'],
                         'precursor_mass': round(sm['precursor_mass'], 4),
                         'precursor_closest_ppm': round(min(sm['precursor_closest_ppm']), 1),
                         'PCS': sm['best_target_pcs'], 'p_value': sm['best_target_p_value'],
                         'sites_hit': sm['sites_hit'], 'coverage': sm['coverage'],
                         'frac_decoys_beat_target': sm['frac_decoys_beat_target'], 'note': ''})
        except Exception as e:
            rows.append({'name': entry['name'], 'sequence': entry['sequence'], 'note': f"skipped: {e}"})
    table = pd.DataFrame(rows)
    if 'p_value' in table.columns:
        table = table.sort_values(['p_value', 'frac_decoys_beat_target'], na_position='last').reset_index(drop=True)
    table.insert(0, 'rank', range(1, len(table) + 1))
    return table
