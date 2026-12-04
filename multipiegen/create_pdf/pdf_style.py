# SPDX-License-Identifier: MPL-2.0
# Copyright (C) 2021- The MultiPieGen developers
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

"""
Common style of the group PDFs: a header band, a short description, headings with PDF bookmarks, and tables with
booktabs rules and shaded rows, on top of PDFviaLaTeX of MultiPie (whose defaults are not changed).
"""

import os

from multipie.util.util_pdf_latex import PDFviaLaTeX

DOCS_URL = "https://cmt-mu.github.io/MultiPieGen/src"

# packages added to those of PDFviaLaTeX (color, amsmath, booktabs, longtable, caption, ...).
PACKAGES = [
    ("fontenc", "T1"),
    ("lmodern", ""),
    ("xcolor", "table"),
    ("array", ""),
    ("needspace", ""),
    ("hyperref", "dvipdfmx,bookmarks=true,bookmarksopen=true,colorlinks=true,pdfborder={0 0 0}"),
]

# style set at the beginning of the document (macros that may be defined after \begin{document}).
STYLE = r"""
%%% MultiPieGen style
\definecolor{mpmain}{HTML}{1F4E79}
\definecolor{mpsub}{HTML}{2E75B6}
\definecolor{mplight}{HTML}{EAF1F8}
\definecolor{mprow}{HTML}{F4F6F9}
\definecolor{mpgroup}{HTML}{DCE6F1}
\definecolor{mpgray}{HTML}{666666}
\hypersetup{linkcolor=mpsub,urlcolor=mpsub}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0pt}
\setlength{\LTpre}{0pt}
\setlength{\LTleft}{0pt}
\setlength{\LTpost}{6pt}
\setlength{\tabcolsep}{5pt}
\captionsetup{font=small,labelformat=empty}
\setcounter{LTchunksize}{4}
\newcounter{mpbm}
\newsavebox{\mphead}
% dotted line between rows (\mpdash{number of columns}, or \mpdashsep{space above and below}{number of columns}): a zero-height row filled with pieces
% of 20bp, each drawn as one dashed stroke (dashes drawn one by one, as by arydshln, make the PDFs several times
% larger). The dots are in @{...}, since the cell itself is boxed to its natural width.
\makeatletter
\newcommand{\mpdots}{\@arstrut\xleaders\hbox to 20bp{\raise\ht\@arstrutbox\hbox{%
\special{pdf:content 0.46 G 0.4 w [1 1.5] 0 d 0 0 m 20 0 l S}}\hss}\hskip\z@\@plus1filll}
\newcommand{\mpdash}[1]{\mpdashsep{0pt}{#1}}
\newcommand{\mpdashsep}[2]{\noalign{\vskip#1}\multicolumn{#2}{@{}l@{\mpdots}}{}\\
\noalign{\nobreak\vskip\dimexpr#1-\ht\@arstrutbox-\dp\@arstrutbox\relax}}
\makeatother
"""


# ==================================================
def tex_plain(s):
    """Plain text for a PDF bookmark (no math)."""
    for a, b in [("$", ""), ("\\", ""), ("{", ""), ("}", ""), ("_", ""), ("^", "")]:
        s = s.replace(a, b)
    return s


# ==================================================
class GroupPDF:
    """
    PDF of a group with the common style.

    Args:
        name (str): file name (without extension).
        directory (str): output directory.
        landscape (bool, optional): landscape ?
        pt (int, optional): font size.
    """

    def __init__(self, name, directory, landscape=False, pt=9):
        self.name, self.directory = name, directory
        self.pdf = PDFviaLaTeX(name, dir=directory, pt=pt, style="narrow", landscape=landscape, english=True, package=PACKAGES)
        self.pdf.text(STYLE)
        self._pending = []

    # ==================================================
    def header(self, left, right, subtitle):
        """
        Header band.

        Args:
            left (str): group (LaTeX), e.g. "PG No. 15 $D_{\\rm 4h}$ $4/mmm$".
            right (str): crystal system, type, ...
            subtitle (str): kind of the document.
        """
        self.pdf.text(
            [
                r"\pdfbookmark[0]{" + tex_plain(subtitle) + "}{top}",
                r"\noindent\colorbox{mpmain}{\parbox{\dimexpr\linewidth-2\fboxsep}{\vspace{3pt}%",
                r"{\color{white}\Large\bfseries " + left + r"}\hfill{\color{white}\large " + right + r"}\\[3pt]",
                r"{\color{mplight}\large " + subtitle + r"}\vspace{3pt}}}",
                r"\par\vspace{6pt}",
            ]
        )

    # ==================================================
    def description(self, text, link=None):
        """
        Short description of the content.

        Args:
            text (str): description (LaTeX).
            link (tuple, optional): (url, label) of the detailed explanation.
        """
        more = ""
        if link is not None:
            more = r"\hfill\href{" + link[0] + "}{" + link[1] + r"\,$\rightarrow$}"
        self.pdf.text(
            [
                r"\noindent\fcolorbox{mpsub!60}{mplight}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule}{\small",
                r"\vspace{2pt}" + text + more + r"\vspace{2pt}}}",
                r"\par\vspace{4pt}",
            ]
        )

    # ==================================================
    def heading(self, text, level=1):
        """
        Heading with a PDF bookmark (kept until the next content: a longtable takes it into its first head, since a
        page break between a heading and a longtable puts the head of the table before the heading).
        """
        self._flush()
        self._pending = [(level, text)]

    # ==================================================
    def note(self, text):
        """Note in gray (after a heading, kept with it)."""
        self._pending.append((0, text))

    # ==================================================
    def _heading_tex(self):
        """LaTeX of the pending heading and notes (in a box of the line width)."""
        txt = []
        for level, text in self._pending:
            if level == 0:
                txt.append(r"{\small\color{mpgray}" + text + r"}\par\vspace{2pt}")
            elif level == 1:
                txt.append(r"\stepcounter{mpbm}\pdfbookmark[1]{" + tex_plain(text) + r"}{mpbm\arabic{mpbm}}")
                txt.append(r"{\color{mpmain}\large\bfseries " + text + r"}\par\vspace{1pt}")
                txt.append(r"{\color{mpsub}\hrule height 0.6pt}\vspace{4pt}")
            else:
                txt.append(r"\stepcounter{mpbm}\pdfbookmark[2]{" + tex_plain(text) + r"}{mpbm\arabic{mpbm}}")
                txt.append(r"{\color{mpmain}\bfseries " + text + r"}\par\vspace{2pt}")
        return "".join(txt)

    # ==================================================
    def _flush(self):
        """Write the pending heading as a paragraph."""
        if self._pending:
            self.pdf.text(
                r"\par\needspace{6\baselineskip}\addvspace{8pt}\noindent\parbox{\linewidth}{"
                + self._heading_tex()
                + r"}\par\nobreak\vspace{2pt}"
            )
            self._pending = []

    # ==================================================
    def text(self, text=""):
        self._flush()
        self.pdf.text(text)

    # ==================================================
    def equation(self, eqs, long=False):
        self._flush()
        self.pdf.equation(eqs, long=long)

    # ==================================================
    def table(
        self,
        rows,
        header=None,
        colspec=None,
        rule_after=(),
        group=None,
        zebra=True,
        stretch=1.25,
        long=True,
        row_sep=None,
        dotted=False,
        dot_sep=None,
    ):
        """
        Table with booktabs rules and shaded rows (aligned to the left, under the heading).

        Args:
            rows (list): rows [[str]] (LaTeX cells).
            header (list, optional): header cells.
            colspec (str, optional): column spec (default: all "c").
            rule_after (list, optional): indices of the rows followed by a thin rule.
            group (dict, optional): {row index: LaTeX title} of the group rows inserted before the row.
            zebra (bool, optional): shade every other row (restarts after a group row) ?
            stretch (float, optional): array stretch.
            long (bool, optional): longtable (page breaks) ?
            row_sep (str, optional): extra space after each row, e.g. "4pt" (for matrices and fractions).
            dotted (bool, optional): light dotted line between the rows ?
            dot_sep (str, optional): extra space above and below the dotted line, e.g. "3pt".
        """
        n = max(len(r) for r in rows) if rows else len(header)
        if colspec is None:
            colspec = "c" * n
        group = {} if group is None else group
        sep = "" if row_sep is None else "[" + row_sep + "]"
        head = None
        if header is not None:
            head = r"\rowcolor{white}" + " & ".join(r"{\bfseries " + h + "}" if h else "" for h in header) + r" \\ \midrule"

        txt = [r"{\renewcommand{\arraystretch}{" + str(stretch) + "}"]
        if long:
            heading = self._heading_tex()
            self._pending = []
            txt.append(r"\par\addvspace{12pt}")  # no \needspace here (its penalty breaks the longtable).
            if heading:  # in a box (\par is not allowed in \multicolumn).
                txt.append(r"\sbox{\mphead}{\parbox[b]{\linewidth}{" + heading + "}}")
            txt.append(r"\begin{longtable}[l]{" + colspec + "}")
            if heading:
                txt.append(r"\multicolumn{" + str(n) + r"}{@{}l}{\rlap{\usebox{\mphead}}} \\")
            txt.append(r"\toprule" + ("" if head is None else "\n" + head) + r" \endfirsthead")
            cont = r"\multicolumn{" + str(n) + r"}{l}{\footnotesize\color{mpgray}(continued)} \\ \toprule"
            txt.append(cont + ("" if head is None else "\n" + head) + r" \endhead")
            txt.append(
                r"\midrule \multicolumn{" + str(n) + r"}{r}{\footnotesize\color{mpgray}continued on next page} \\ \endfoot"
            )
            txt.append(r"\bottomrule \endlastfoot")
        else:
            self._flush()
            txt.append(r"\par\noindent\begin{tabular}{" + colspec + r"}\toprule")
            if head is not None:
                txt.append(head)
        k = 0
        for i, r in enumerate(rows):
            if i in group:
                if i > 0:
                    txt.append(r"\midrule")
                txt.append(r"\rowcolor{mpgroup}\multicolumn{" + str(n) + r"}{l}{" + group[i] + r"} \\")
                k = 0
            color = r"\rowcolor{mprow}" if zebra and k % 2 == 1 else ""
            line = r" \midrule" if i in rule_after else ""
            if dotted and not line and i < len(rows) - 1 and i + 1 not in group:
                line = (r" \mpdash{" if dot_sep is None else r" \mpdashsep{" + dot_sep + "}{") + str(n) + "}"
            txt.append(color + " & ".join(r + [""] * (n - len(r))) + r" \\" + sep + line)
            k += 1
        if long:
            txt.append(r"\end{longtable}}")
        else:
            txt.append(r"\bottomrule\end{tabular}\par\vspace{4pt}}")
        self.pdf.text(txt)
        if long:  # longtable needs two runs to align the column widths of its chunks.
            self.pdf._PDFviaLaTeX__twice = True

    # ==================================================
    def build(self):
        self._flush()
        self.pdf.build()
        out = os.path.join(self.directory, self.name + ".out")  # bookmarks of hyperref.
        if os.path.exists(out):
            os.remove(out)
