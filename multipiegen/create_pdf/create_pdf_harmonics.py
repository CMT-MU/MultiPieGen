# SPDX-License-Identifier: MPL-2.0
# Copyright (C) 2021- The MultiPieGen developers
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

"""
Create LaTeX and PDF of harmonics with polar and axial symbols side by side, for all 47 point groups.
    - multipiegen/pdf/PG/{no}-{tag}/harmonics.{tex,pdf}

The expression is that of the polar harmonics. The axial symbol is obtained from the polar one
by changing irrep, interchanging components, and adding a sign (data_harmonics_mapping).

Run:  python -m multipiegen.create_pdf.create_pdf_harmonics
"""

import os
from multipiegen.create_pdf.create_pdf_group import _header, group_dir
from multipiegen.create_pdf.pdf_style import DOCS_URL, GroupPDF
from multipiegen.data.data_group_pg import pg_info
from multipiegen.util.util_group_data import pg_id, pg_id_set, pg_tag
from multipiegen.util.util_harmonics_symbol import harmonics_symbol_table

max_rank = 11

_DESCRIPTION = (
    r"Point-group harmonics up to rank 11: the polar and axial symbols of each harmonics, and its expression in $x, y, z$ "
    r"(that of the polar harmonics). The axial symbol is obtained from the polar one by changing the irrep, interchanging "
    r"the components, and adding a sign."
)


# ==================================================
def create_pdf_harmonics(tag):
    """
    Create harmonics.tex and harmonics.pdf of a point group.

    Args:
        tag (str): point group tag.
    """
    gid = pg_id[tag]
    h_dir = group_dir(gid, tag)
    os.makedirs(h_dir, exist_ok=True)

    pdf = GroupPDF("harmonics", h_dir, landscape=True, pt=8)
    left, right, _ = _header(gid, pg_info[gid], "character_table")
    pdf.header(left, right, "Harmonics")
    pdf.description(_DESCRIPTION, (f"{DOCS_URL}/pg_pdf.html", "list of the PDFs"))

    rows = harmonics_symbol_table(tag)
    col = ["No.", "polar", "axial", "expression"]
    no = 1
    for l in range(max_rank + 1):
        tbl = []
        for key, p_sym, a_sym, expr in rows:
            if key[0] != l:
                continue
            tbl.append([str(no), "$" + p_sym + "$", "$" + a_sym + "$", r"$\displaystyle " + expr + "$"])
            no += 1
        pdf.heading(f"Rank $l={l}$")
        pdf.table(tbl, col, "rccl", stretch=1.9, row_sep="6pt")

    pdf.build()
    print(f"created {os.path.join(h_dir, 'harmonics.pdf')}")


# ==================================================
def create_pdf_harmonics_all():
    """
    Create harmonics PDF of all 47 point groups (32 crystallographic + 5 settings + 10 complex).
    """
    for id_s in pg_id_set["all"] + pg_id_set["complex"]:
        create_pdf_harmonics(pg_tag[id_s])


# ==================================================
if __name__ == "__main__":
    create_pdf_harmonics_all()
