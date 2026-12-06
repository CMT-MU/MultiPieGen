# SPDX-License-Identifier: MPL-2.0
# Copyright (C) 2021- The MultiPieGen developers
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

"""
Create LaTeX and PDF of each group (based on MultiPie Ver.2 others/tools/create_PDF/create_pdf_character.py,
create_pdf_symmetry_operation.py, create_pdf_wyckoff.py), from group.pkl.

    - multipiegen/pdf/PG/{no}-{tag}/{character_table,symmetry_operation,wyckoff_site,wyckoff_bond,
      representation_matrix,multipolar_harmonics_s{1,2,3}_{q,g}}.{tex,pdf}
      (multipolar harmonics from multipolar_harmonics.pkl, split by internal rank s and internal type q/g)
    - multipiegen/pdf/PG/{no}-{tag}/atomic_multipole_{jml,lgs,lg}.{tex,pdf} (from atomic_multipole_group.pkl)
    - multipiegen/pdf/SG/{no}-{tag}/{symmetry_operation,wyckoff_site,wyckoff_bond}.{tex,pdf} ("^" in tag -> "_")
    - multipiegen/pdf/MPG/{id}/{symmetry_operation,wyckoff_site,response_tensor_X}.{tex,pdf}
      (X = Q, G, and T, M except for type II, from response_tensor.pkl)
    - multipiegen/pdf/MSG/{id}/{symmetry_operation,wyckoff_site}.{tex,pdf}

Differences from MultiPie Ver.2:

    - complex PG ("-c") also has wyckoff_site and wyckoff_bond (same as the real PG).
    - the caption of a Wyckoff bond shows the bond symmetry.
    - complex PG ("-c") also has atomic_multipole_{jml,lgs,lg}.

Run:  python -m multipiegen.create_pdf.create_pdf_group [--group PG,SG,MPG,MSG] [--kind ...] [--only PG:15,SG:221] [--pdfdir DIR] [--serial]
"""

import argparse
import os
import time
from multiprocessing import Pool

import numpy as np
import sympy as sp
from multipie.util.util import to_latex
from multipie.util.util_tag import TagIrrep, TagSymmetryOperation

from multipiegen import __top_dir__
from multipiegen.util.util_group import load_group
from multipiegen.util.util_info import load_info
from multipiegen.util.util_representation_matrix import representation_matrix
from multipiegen.util.util_response_tensor import load_response_tensor
from multipiegen.util.util_harmonics_multipole import load_multipolar_harmonics, max_rank as mh_max_rank
from multipie.util.util_tag import TagBasis, TagMultipole

from multipiegen.data.data_basis import atomic_jm_basis, atomic_latex_name, atomic_lgs_basis, atomic_orbital_basis
from multipiegen.util.util_atomic_multipole import load_atomic_multipole_group
from multipiegen.util.util_harmonics import harmonics_expression
from multipiegen.create_pdf.pdf_style import DOCS_URL, GroupPDF

# output directory; MULTIPIEGEN_PDFDIR (set by --pdfdir) is also seen by the worker processes.
pdfdir = os.environ.get("MULTIPIEGEN_PDFDIR") or os.path.join(__top_dir__, "multipiegen", "pdf")
kinds = {
    "PG": ["character_table", "symmetry_operation", "wyckoff_site", "wyckoff_bond", "representation_matrix"]
    + [f"multipolar_harmonics_s{s}_{x}" for s in (1, 2, 3) for x in ("q", "g")]
    + [f"atomic_multipole_{b}" for b in ("lg", "lgs", "jml")],
    "SG": ["symmetry_operation", "wyckoff_site", "wyckoff_bond"],
    "MPG": [
        "symmetry_operation",
        "wyckoff_site",
        "response_tensor_Q",
        "response_tensor_G",
        "response_tensor_T",
        "response_tensor_M",
    ],
    "MSG": ["symmetry_operation", "wyckoff_site"],
}

_shared = {}


# ==================================================
def _data():
    """info and group (loaded once per process)."""
    if "info" not in _shared:
        _shared["info"] = load_info()
        _shared["group"] = load_group()
    return _shared["info"], _shared["group"]


def _response_tensor():
    """response tensors (loaded once per process)."""
    if "response_tensor" not in _shared:
        _shared["response_tensor"] = load_response_tensor()
    return _shared["response_tensor"]


def _multipolar_harmonics():
    """multipolar harmonics (loaded once per process)."""
    if "multipolar_harmonics" not in _shared:
        _shared["multipolar_harmonics"] = load_multipolar_harmonics()
    return _shared["multipolar_harmonics"]


def _atomic_multipole_group():
    """atomic multipole SAMB of point groups (loaded once per process)."""
    if "atomic_multipole_group" not in _shared:
        _shared["atomic_multipole_group"] = load_atomic_multipole_group()
    return _shared["atomic_multipole_group"]


# ==================================================
def has_pdf(kind, gid):
    """Is the PDF of kind created for the group ? (magnetic tensors T, M are not for type II MPG, as MultiPie Ver.2)."""
    if kind in ["response_tensor_T", "response_tensor_M"]:
        return _data()[1][gid]["info"].type != "II"
    return True


# ==================================================
def group_dir(gid, tag):
    """
    Output directory of a group.

    Args:
        gid (str): group id, e.g. "PG:32".
        tag (str): group tag.

    Returns:
        - (str) -- directory, e.g. multipiegen/pdf/PG/032-Oh, multipiegen/pdf/SG/221-Oh_1, multipiegen/pdf/MSG/1.1.
    """
    tp, no = gid.split(":")
    if tp in ["PG", "SG"]:
        return os.path.join(pdfdir, tp, f"{int(no):03d}-{tag.replace('^', '_')}")
    return os.path.join(pdfdir, tp, no)


# ==================================================
def group_latex(gid, g_info):
    """Title of a group in LaTeX (as MultiPie Ver.2 Group.latex(True))."""
    tp, ID = gid.split(":")
    sp_ = r"\quad"
    if tp in ["PG", "SG"]:
        r = f"{tp} No. {ID}{sp_}${g_info.schoenflies}${sp_}${g_info.international}$"
    elif tp == "MPG":
        r = f"{tp} No. {ID}{sp_}${g_info.international}$"
    else:
        r = f"{tp} No. {ID}{sp_}${g_info.BNS}$"
    if g_info.setting != "":
        r += f"{sp_}({g_info.setting} setting)"
    if tp in ["PG", "SG"]:
        r += f"{sp_}[ {g_info.crystal} ]"
    else:
        r += f"{sp_}[ Type {g_info.type}, {g_info.crystal} ]"
    return r


# ==================================================
_PAGE = {"PG": "pg_pdf.html", "SG": "sg_pdf.html", "MPG": "mpg_pdf.html", "MSG": "msg_pdf.html"}

_TITLE = {
    "character_table": "Character table",
    "symmetry_operation": "Symmetry operations",
    "wyckoff_site": "Wyckoff sites",
    "wyckoff_bond": "Wyckoff bonds",
    "representation_matrix": "Representation matrices",
    "multipolar_harmonics": "Multipolar harmonics",
    "atomic_multipole": "Atomic multipoles",
    "response_tensor": "Response tensors",
}

_DESCRIPTION = {
    "character_table": r"Characters of the irreducible representations (rows) for the conjugacy classes (columns: a "
    r"representative operation and, in parentheses, the number of operations in the class). Below the table: the pairs of "
    r"polar and axial irreps (axial = polar $\times$ the irrep of an axial scalar), and the decompositions of the symmetric "
    r"and antisymmetric products of two irreps.",
    "symmetry_operation": r"Symmetry operations of the group. The tag gives the rotation (order $n$, $+/-$ for the sense, "
    r"and the axis in brackets); $-$ in front means the product with the inversion, and $'$ the product with the time "
    r"reversal. The matrix acts on a polar vector in fractional coordinates (for a space group, $[R\,|\,t]$); det $=+1$ "
    r"for a proper and $-1$ for an improper operation.",
    "wyckoff_site": r"Wyckoff sites. For each Wyckoff position (multiplicity and letter) with its site symmetry: the "
    r"equivalent positions, and the numbers of the symmetry operations (in the order of the symmetry operations of this "
    r"group) that map the first position to each of them.",
    "wyckoff_bond": r"Wyckoff bonds. For each Wyckoff site and each bond class from it (bond symmetry): the bond vector "
    r"(tail $\to$ head; $X, Y, Z$ are its free parameters), the bond center, and the mapping as for the Wyckoff sites.",
    "representation_matrix": r"Representation matrices of each irrep for all the symmetry operations, in the basis of the "
    r"point-group harmonics of the irrep (see the harmonics of this group).",
    "multipolar_harmonics": r"Multipolar harmonics of rank $l$ made of an internal degree of freedom of rank $s$ (polar $q$ "
    r"or axial $g$) and the orbital part: for each multipole $\vec{\mathbb{X}}^{(s,k)}_{l}[x]$, the symmetry (the "
    r"point-group harmonics that transforms in the same way) and the expression in terms of the internal basis.",
    "atomic_multipole": r"Atomic multipoles (atomic SAMB) as matrices in each bra-ket block of the s, p, d, f orbitals: "
    r"for each multipole $\mathbb{X}^{(a)}_{l}$, the symmetry (the point-group harmonics of the same irrep) and the matrix "
    r"(rows: bra, columns: ket).",
    "response_tensor": r"Response tensors of the type given in the title allowed by the magnetic point group, up to rank "
    r"4: the tensor, and the relations among its components.",
}


# ==================================================
def _header(gid, g_info, kind, extra=""):
    """Left and right parts of the header band, and the subtitle."""
    tp, ID = gid.split(":")
    sp_ = r"\quad "
    if tp in ["PG", "SG"]:
        left = f"{tp} No. {ID}{sp_}${g_info.schoenflies}${sp_}${g_info.international}$"
        right = g_info.crystal
    elif tp == "MPG":
        left = f"{tp} No. {ID}{sp_}${g_info.international}$"
        right = f"Type {g_info.type}, {g_info.crystal}"
    else:
        left = f"{tp} No. {ID}{sp_}${g_info.BNS}$"
        right = f"Type {g_info.type}, {g_info.crystal}"
    if g_info.setting != "":
        st = g_info.setting if g_info.setting.endswith("axis") else f"${g_info.setting}$"
        right = f"{st} setting, " + right
    return left, right, _TITLE[kind] + extra


def _pdf(name, gid, tag, kind=None, landscape=False, extra="", description=None):
    _, group = _data()
    h_dir = group_dir(gid, tag)
    os.makedirs(h_dir, exist_ok=True)
    kind = name if kind is None else kind
    pdf = GroupPDF(name, h_dir, landscape=landscape)
    pdf.header(*_header(gid, group[gid]["info"], kind, extra))
    tp = gid.split(":")[0]
    text = _DESCRIPTION[kind] if description is None else description
    pdf.description(text, (f"{DOCS_URL}/{_PAGE[tp]}", "list of the PDFs"))
    return pdf


# ==================================================
def _plus_set(so):
    return r"$+$ " + r",\quad ".join(["$" + to_latex(i, "vector") + "$" for i in so["plus_set"]])


def _m(s):
    return "$" + s + "$"


def _irrep_rules(irreps):
    """Rows after which a rule separates the blocks of irreps (g/u, '/'')."""

    def block(ir):
        if ir.endswith(("g", "ga", "gb")):
            return "g"
        if ir.endswith(("u", "ua", "ub")):
            return "u"
        return "''" if "''" in ir else ("'" if "'" in ir else "")

    return [i for i in range(len(irreps) - 1) if block(irreps[i]) != block(irreps[i + 1])]


# ==================================================
def create_character_table(gid, tag):
    _, group = _data()
    character = group[gid]["character"]
    irreps = list(character["table"].keys())
    ir_latex = [_m(TagIrrep.latex(i)) for i in irreps]
    n_cc = len(character["conjugacy"])
    pdf = _pdf("character_table", gid, tag, landscape=n_cc > 10)

    col = [_m(TagSymmetryOperation.latex(i[0])) + f"\\,({len(i)})" for i in character["conjugacy"]]
    wp, wm = sp.symbols(r"\omega \omega^*")
    sub = {sp.Symbol("wp"): wp, sp.Symbol("wm"): wm}
    has_w = any(c.has(sp.Symbol("wp"), sp.Symbol("wm")) for v in character["table"].values() for c in v)
    rows = [[ir] + [_m(sp.latex(sp.S(c).subs(sub))) for c in v] for ir, v in zip(ir_latex, character["table"].values())]
    rules = _irrep_rules(irreps)

    pdf.heading("Character table")
    if has_w:
        pdf.note(r"$\omega=e^{2\pi i/3}$, $\omega^*=e^{-2\pi i/3}$.")
    rc = _m(group[gid]["info"].schoenflies)
    pdf.table(rows, [rc] + col, "c" + "r" * n_cc, rule_after=rules, long=False)

    pdf.heading(r"Polar $\leftrightarrow$ axial irreps")
    conv = character["polar_axial_conversion"]
    rows = [
        [r"{\bfseries polar}"] + [_m(TagIrrep.latex(i)) for i in conv],
        [r"{\bfseries axial}"] + [_m(TagIrrep.latex(j)) for j in conv.values()],
    ]
    pdf.table(rows, None, "l|" + "c" * len(conv), zebra=False, long=False)

    def decomp(lst):
        return _m(sp.latex(sum([c * sp.Symbol(TagIrrep.latex(e)) for c, e in lst])))

    pdf.heading(r"Symmetric products $[\Gamma_1\times\Gamma_2]$")
    rows = [
        [ir_latex[i]] + [decomp(character["symmetric_product"][(ir1, ir2)]) if j >= i else "" for j, ir2 in enumerate(irreps)]
        for i, ir1 in enumerate(irreps)
    ]
    pdf.table(rows, [""] + ir_latex, "c" + "c" * len(irreps), rule_after=rules, long=False, stretch=1.35)

    pdf.heading(r"Antisymmetric products $\{\Gamma\times\Gamma\}$")
    tbl = [decomp(character["anti_symmetric_product"][ir]) for ir in irreps]
    tbl = [r"--" if v == "$0$" else v for v in tbl]
    pdf.table(
        [[r"{\bfseries $\Gamma$}"] + ir_latex, [r"{\bfseries $\{\Gamma\times\Gamma\}$}"] + tbl],
        None,
        "l|" + "c" * len(irreps),
        zebra=False,
        long=False,
    )

    pdf.build()


# ==================================================
def create_symmetry_operation(gid, tag):
    _, group = _data()
    tp = gid.split(":")[0]
    so = group[gid]["symmetry_operation"]
    pdf = _pdf("symmetry_operation", gid, tag)

    if tp in ["PG", "SG"]:
        pdf.heading("Generators")
        pdf.text(r"$" + r",\quad ".join(TagSymmetryOperation.latex(i) for i in so["generator"]) + r"$\par")

    if tp == "PG":
        pdf.heading("Conjugacy classes")
        cc = [[TagSymmetryOperation.latex(i) for i in j] for j in group[gid]["character"]["conjugacy"]]
        rows = [[str(i + 1), _m(j[0]), str(len(j)), _m(r",\ \ ".join(j))] for i, j in enumerate(cc)]
        pdf.table(rows, ["No.", "class", "size", "operations"], "rcrl", long=False)

    pdf.heading("Symmetry operations")
    pdf.note(
        "matrix: action on a polar vector (fractional coordinates); det: determinant"
        + ("; TR: $-1$ with the time reversal." if tp in ["MPG", "MSG"] else ".")
    )
    if tp == "SG":
        pdf.note("plus set: " + _plus_set(so))

    ops = [TagSymmetryOperation.latex(i) for i in so["tag"]]
    if tp in ["PG", "MPG"]:
        mat = [to_latex(i, "matrix") for i in so["fractional"]]
    else:
        mat = [to_latex(i[0:3, :], "matrix") for i in so["fractional"]]
    det = [str(i) for i in so["det"]]
    cells = [[str(i + 1), _m(o), _m(m), _m(d)] for i, (o, m, d) in enumerate(zip(ops, mat, det))]
    head, spec = ["No.", "tag", "matrix", "det"], "rccr"
    if tp in ["MPG", "MSG"]:
        cells = [c + [_m(str(t))] for c, t in zip(cells, so["tr_sign"])]
        head, spec = head + ["TR"], spec + "r"
    n_per_row = 3 if tp in ["PG", "MPG"] else 2
    rows = [sum(cells[i : i + n_per_row], []) for i in range(0, len(cells), n_per_row)]
    k = len(head)
    rows = [r + [""] * (k * n_per_row - len(r)) for r in rows]
    spec = "@{\\hspace{14pt}}".join([spec] * n_per_row)
    pdf.table(rows, head * n_per_row, spec, zebra=False, stretch=1.15, row_sep="4pt", dotted=True)
    pdf.build()


# ==================================================
def create_representation_matrix(gid, tag):
    """Representation matrices from the harmonics (util_representation_matrix), as MultiPie Ver.2."""
    rm = representation_matrix(tag)
    pdf = _pdf("representation_matrix", gid, tag, landscape=True)
    ncol = 6
    rows, group_row = [], {}
    for irrep, mat in rm["matrix"].items():
        group_row[len(rows)] = r"{\bfseries $" + TagIrrep.latex(irrep) + r"$}"
        cells = [_m(TagSymmetryOperation.latex(t) + r":\ " + to_latex(m, "matrix")) for t, m in zip(rm["tag"], mat)]
        rows += [cells[i : i + ncol] for i in range(0, len(cells), ncol)]
    pdf.table(
        rows, None, r"p{0.155\linewidth}" * ncol, group=group_row, zebra=False, stretch=1.3, row_sep="3pt"
    )  # fixed widths: aligned in one run.
    pdf.build()


# ==================================================
def _chunk(lst, n=24):
    return [lst[i : i + n] for i in range(0, len(lst), n)] if len(lst) > n else [lst]


def _mapping(m):
    """Mapping in a cell (split into lines if long)."""
    lines = [",".join(str(i) for i in c) for c in _chunk(m)]
    if len(lines) == 1:
        return r"{\ttfamily " + lines[0] + "}"
    return r"\begin{tabular}[t]{@{}l@{}}" + r",\\".join(r"{\ttfamily " + l + "}" for l in lines) + r"\end{tabular}"


# ==================================================
def create_wyckoff_site(gid, tag):
    _, group = _data()
    tp = gid.split(":")[0]
    g = group[gid]
    pdf = _pdf("wyckoff_site", gid, tag)
    if tp == "SG":
        pdf.note("plus set: " + _plus_set(g["symmetry_operation"]))

    rows, group_row = [], {}
    for w, val in g["wyckoff"]["site"].items():
        group_row[len(rows)] = r"{\bfseries\ttfamily " + str(w) + r"}\quad site symmetry: {\ttfamily " + val["symmetry"] + "}"
        for no, (pos, m) in enumerate(zip(val["conventional"], val["mapping"])):
            rows.append([str(no + 1), _m(to_latex(pos, "vector")), _mapping(m)])
    pdf.table(rows, ["No.", "position", "mapping (symmetry operations)"], "rcl", group=group_row, zebra=False, dotted=True)
    pdf.build()


# ==================================================
def create_wyckoff_bond(gid, tag):
    _, group = _data()
    tp = gid.split(":")[0]
    g = group[gid]
    wp = g["wyckoff"]
    pdf = _pdf("wyckoff_bond", gid, tag)
    if tp == "SG":
        pdf.note("plus set: " + _plus_set(g["symmetry_operation"]))

    for s_wp, val in wp["site"].items():
        if s_wp == "1o":  # bonds at the origin of point group (as MultiPie Ver.2).
            continue
        pdf.heading(
            r"Wyckoff site {\ttfamily "
            + str(s_wp)
            + r"}\quad {\mdseries\normalsize site symmetry: {\ttfamily "
            + val["symmetry"]
            + "}}"
        )
        rows, group_row = [], {}
        for b_wp in val["bond"]:
            bond = wp["bond"][b_wp]
            group_row[len(rows)] = (
                r"{\bfseries\ttfamily " + str(b_wp) + r"}\quad bond symmetry: {\ttfamily " + bond["symmetry"] + "}"
            )
            for no, (b, m) in enumerate(zip(bond["conventional"], bond["mapping"])):
                rows.append([str(no + 1), _m(to_latex(b[0:3], "vector")), _m(to_latex(b[3:6], "vector")), _mapping(m)])
        pdf.table(
            rows, ["No.", "vector", "center", "mapping (symmetry operations)"], "rccl", group=group_row, zebra=False, dotted=True
        )

    pdf.build()


def create_response_tensor(gid, tag, X):
    """Response tensors of type X up to rank 4 (response_tensor.pkl), as MultiPie Ver.2."""
    d = _response_tensor()[gid]
    pdf = _pdf(f"response_tensor_{X}", gid, tag, kind="response_tensor", landscape=True, extra=f" ({X} tensor)")

    empty = True
    for (Xt, rank, opt), (m, ex) in d.items():
        if Xt != X:
            continue
        pdf.heading(f"Rank {rank}" if opt == "" else f"Rank {rank} ({opt})")
        if np.all(m == sp.S(0)):
            pdf.note("none (all the components vanish).")
        else:
            empty = False
            pdf.equation(to_latex(m, "matrix"))
            pdf.equation([sp.latex(sp.Eq(i, j)) for i, j in ex.items()])
    if empty:
        pdf.text()
    pdf.build()


def create_multipolar_harmonics(gid, tag, s, x):
    """Multipolar harmonics of internal rank s and internal type x (multipolar_harmonics.pkl), as MultiPie Ver.2."""
    mrank = {1: "dipole", 2: "quadrupole", 3: "octupole"}
    itype = {"q": "polar", "g": "axial"}
    d = _multipolar_harmonics()[gid]
    extra = f" (internal {itype[x]} {mrank[s]}, $s={s}$, $[{x}]$)"
    pdf = _pdf(f"multipolar_harmonics_s{s}_{x}", gid, tag, kind="multipolar_harmonics", extra=extra)

    for rank in range(mh_max_rank + 1):
        rows, rule = [], []
        for key, (_, m_ex) in d.items():
            if key.s != s or key.x != x or key.l != rank:
                continue
            ex = harmonics_expression(gid, key)
            dim = len(ex)
            for i in range(dim):
                t = TagMultipole.latex(key, "point_group", -1 if dim == 1 else i + 1, "", True, True)
                rows.append([_m(t), _m(sp.latex(ex[i])), r"$\displaystyle " + sp.latex(m_ex[i]) + "$"])
            rule.append(len(rows) - 1)
        if not rows:
            continue
        pdf.heading(f"Rank $l={rank}$")
        pdf.table(
            rows,
            ["multipole", "symmetry", "expression"],
            r">{\centering}p{0.2\linewidth}>{\centering}p{0.2\linewidth}>{\raggedright\arraybackslash}p{0.52\linewidth}",
            rule_after=rule[:-1],
            zebra=False,
            stretch=1.6,
            row_sep="5pt",
            dotted=True,
            dot_sep="3pt",
        )

    pdf.build()


def _atomic_basis_latex(b_type, rank, ket):
    """LaTeX of the atomic basis of rank (data_basis.atomic_orbital_basis, atomic_lgs_basis, atomic_jm_basis)."""
    if b_type == "jml":
        return ", ".join(TagBasis.latex(b, rank, ket) for b in atomic_jm_basis[rank])
    if b_type == "lg":
        lst = [atomic_latex_name[b] for b in atomic_orbital_basis[rank]]
    else:
        lst = [",".join(atomic_latex_name[i] for i in b.strip("()").split(",")) for b in atomic_lgs_basis[rank]]
    return ", ".join((r"\ket{" if ket else r"\bra{") + b + "}" for b in lst)


def create_atomic_multipole(gid, tag, b_type):
    """Atomic multipole SAMB in b_type basis (atomic_multipole_group.pkl), as MultiPie Ver.2."""
    rank = {0: "s", 1: "p", 2: "d", 3: "f"}
    basis = {"lg": r"$(l,\gamma)$", "lgs": r"$(l,\gamma,\sigma)$", "jml": r"$(j,m;l)$"}
    pdf = _pdf(
        f"atomic_multipole_{b_type}",
        gid,
        tag,
        kind="atomic_multipole",
        landscape=b_type != "lg",  # the f-f blocks of (l,gamma,s) and (j,m;l) are 14 x 14.
        extra=f" in the {basis[b_type]} basis",
    )

    cnt = 1
    for (bra, ket), samb in _atomic_multipole_group()[gid][b_type].items():
        rows = []
        for key, mat in samb.items():
            ex = harmonics_expression(gid, key)
            dim = len(mat)
            for i, (e, m) in enumerate(zip(ex, mat)):
                t = TagMultipole.latex(key, "point_group", -1 if dim == 1 else i + 1, tag="a", vector=False)
                rows.append([str(cnt), _m(t), _m(to_latex(e, "scalar")), _m(to_latex(m, "matrix"))])
                cnt += 1
        pdf.heading(f"({rank[bra]}, {rank[ket]}) block")
        pdf.note(
            r"bra: $" + _atomic_basis_latex(b_type, bra, False) + r"$\qquad ket: $" + _atomic_basis_latex(b_type, ket, True) + "$"
        )
        pdf.table(rows, ["No.", "multipole", "symmetry", "matrix"], "rccc", stretch=1.5, zebra=False, row_sep="6pt")

    pdf.build()


_creator = {
    "character_table": create_character_table,
    "symmetry_operation": create_symmetry_operation,
    "wyckoff_site": create_wyckoff_site,
    "wyckoff_bond": create_wyckoff_bond,
    "representation_matrix": create_representation_matrix,
    "response_tensor_Q": lambda gid, tag: create_response_tensor(gid, tag, "Q"),
    "response_tensor_G": lambda gid, tag: create_response_tensor(gid, tag, "G"),
    "response_tensor_T": lambda gid, tag: create_response_tensor(gid, tag, "T"),
    "response_tensor_M": lambda gid, tag: create_response_tensor(gid, tag, "M"),
    "multipolar_harmonics_s1_q": lambda gid, tag: create_multipolar_harmonics(gid, tag, 1, "q"),
    "multipolar_harmonics_s1_g": lambda gid, tag: create_multipolar_harmonics(gid, tag, 1, "g"),
    "multipolar_harmonics_s2_q": lambda gid, tag: create_multipolar_harmonics(gid, tag, 2, "q"),
    "multipolar_harmonics_s2_g": lambda gid, tag: create_multipolar_harmonics(gid, tag, 2, "g"),
    "multipolar_harmonics_s3_q": lambda gid, tag: create_multipolar_harmonics(gid, tag, 3, "q"),
    "multipolar_harmonics_s3_g": lambda gid, tag: create_multipolar_harmonics(gid, tag, 3, "g"),
    "atomic_multipole_lg": lambda gid, tag: create_atomic_multipole(gid, tag, "lg"),
    "atomic_multipole_lgs": lambda gid, tag: create_atomic_multipole(gid, tag, "lgs"),
    "atomic_multipole_jml": lambda gid, tag: create_atomic_multipole(gid, tag, "jml"),
}


def _worker(arg):
    kind, gid, tag = arg
    _creator[kind](gid, tag)
    return arg


# ==================================================
def create_pdf_group(group_types=("PG", "SG", "MPG", "MSG"), kind=None, serial=False, only=None):
    """
    Create PDFs of each group.

    Args:
        group_types (tuple, optional): group types, subset of ("PG", "SG", "MPG", "MSG").
        kind (list, optional): kinds of PDF (all kinds of each group type if None).
        serial (bool, optional): run in a single process ?
        only (list, optional): group ids to create (all if None).
    """
    info, _ = _data()
    tasks = []
    for tp in group_types:
        ids = info["id_set"][tp]["all"] + (info["id_set"]["PG"]["complex"] if tp == "PG" else [])
        for k in kinds[tp]:
            if kind is None or k in kind:
                tasks += [(k, gid, info["tag"][gid]) for gid in ids if has_pdf(k, gid) and (only is None or gid in only)]

    t0 = time.time()
    if serial:
        for t in tasks:
            _worker(t)
    else:
        with Pool(os.cpu_count()) as pool:
            for _ in pool.imap_unordered(_worker, tasks, chunksize=2):
                pass
    print(f"created {len(tasks)} PDFs in {time.time() - t0:.0f} s.")


# ==================================================
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="create PDFs of each group")
    parser.add_argument("--group", default="PG,SG,MPG,MSG", help="group types, e.g. PG,SG")
    parser.add_argument("--kind", default=None, help="kinds, e.g. character_table,wyckoff_site")
    parser.add_argument("--serial", action="store_true", help="run in a single process")
    parser.add_argument("--only", default=None, help="group ids, e.g. PG:15,SG:221")
    parser.add_argument("--pdfdir", default=None, help="output directory (default: multipiegen/pdf)")
    args = parser.parse_args()
    if args.pdfdir is not None:
        os.environ["MULTIPIEGEN_PDFDIR"] = os.path.abspath(args.pdfdir)
        pdfdir = os.environ["MULTIPIEGEN_PDFDIR"]
    kind = None if args.kind is None else args.kind.split(",")
    only = None if args.only is None else args.only.split(",")
    create_pdf_group(args.group.split(","), kind, args.serial, only)
