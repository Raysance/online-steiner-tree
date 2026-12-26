"""Generate the lecture's statistical figures as native, monochrome TikZ."""
from pathlib import Path
import csv


def macros(stats, curve, overlap):
    bands = []
    components = []
    for i, row in enumerate(stats):
        y = len(stats)-i
        bands.append('/'.join([str(row['k']), str(y)] +
                              [f"{row[col]:.5f}" for col in ("p10_pct","p50_pct","p90_pct")]))
        components.append((i,row["k"],row["mean_gap_pct"],row["vertex_pp"],row["edge_pp"]))

    def points(col):
        return ' '.join(f"({row[0]},{row[col]:.5f})" for row in components)
    series = ["(%d,%.5f)" % (int(row['request']),float(row['cumulative_pct'])) for row in curve]
    trace = '\n     '.join(' '.join(series[i:i+6]) for i in range(0,len(series),6))
    pairs, local = [], []
    # Values in the two panels have different denominators. The first two
    # are shares of the whole optimum, the others are within-group coverage.
    within = ("marked_coverage_pct", "other_coverage_pct")
    for j, row in enumerate(overlap):
        vals = [row["k"], str(3-j)]
        vals.extend(f"{float(row[name]):.2f}" for name in
                    ("shared_pct", "opt_only_pct", "greedy_only_pct", "premium_pct", "excess_pct"))
        pairs.append("/".join(vals))
        local.append("/".join([str(j), row["k"]] +
                     [f"{float(row[c]):.2f}" for c in ("marked_opt_pct", "forced_opt_pct", *within)]))

    def coverage_path(key):
        return " -- ".join(f"({j},{float(a[key]):.2f})" for j, a in enumerate(overlap))

    code = r"""% BEGIN GENERATED TIKZ
\newcommand{\CostBands}{%
\begin{tikzpicture}[x=.837cm,y=.74cm,font=\small]
  \foreach \x in {0,2,4,6,8,10,12,14} {
    \draw[black!17] (\x,.6)--(\x,4.44);
    \node[below] at (\x,.53) {\(\x\%\)};
  }
  \draw[densely dashed,black!65] (10,.55)--(10,4.55);
  \node[above] at (10,4.55) {\footnotesize tolerance};
  \foreach \k/\y/\lo/\md/\hi in {BANDS} {
    \node[anchor=east] at (-.18,\y) {\(k=\k\)};
    \draw[line width=.85pt] (\lo,\y)--(\hi,\y);
    \foreach \a in {\lo,\hi} \draw (\a,\y) ++(0,-.12)--++(0,.24);
    \fill (\md,\y) circle (2pt);
    \node[above,inner sep=3pt] at (\md,\y)
      {\footnotesize\(\pgfmathprintnumber[fixed,precision=2,fixed zerofill]{\md}\%\)};
  }
\end{tikzpicture}}
\newcommand{\GapLines}{%
\begin{tikzpicture}[x=3.24cm,y=.505cm,font=\small]
  \foreach \y in {0,2,4,6,8} {
     \draw[black!17] (0,\y)--(3,\y);
     \node[left] at (-.04,\y) {\(\y\%\)};
  }
  \foreach \x/\k in {0/18,1/36,2/72,3/144} \node[below] at (\x,-.08) {\(k=\k\)};
  \draw[line width=1.1pt] plot coordinates {TOTALS};
  \draw[dashed,line width=.8pt] plot coordinates {VERTICES};
  \draw[densely dotted,line width=1.1pt] plot coordinates {EDGES};
  \foreach \p in {TPOINTS} \fill \p circle (1.9pt);
  \foreach \p in {VPOINTS} \draw[fill=white] \p circle (2.1pt);
  \foreach \p in {EPOINTS} \draw[fill=white] \p ++(-2pt,-2pt) rectangle ++(4pt,4pt);
  \node[right] at (3.04,5.78) {Total};
  \node[right] at (3.04,4.58) {Edge choice};
  \node[right] at (3.04,.93) {Vertex set};
\end{tikzpicture}}
\newcommand{\SharedCosts}{%
\begin{tikzpicture}[x=.085cm,y=1.23cm,font=\small]
  \node at (-23,3.64) {\(k\)};
  \node at (52,3.64) {Cost per 100 units of OPT};
  \node at (121,3.64) {Premium};
  \node at (141,3.64) {Excess};
  \draw[thin] (-29,3.42)--(151,3.42);
  \foreach \k/\y/\shared/\off/\on/\price/\gap in {PAIRDATA} {
    \node at (-23,\y) {\(\k\)};
    \node[anchor=east] at (-1,\y+.17) {\footnotesize OPT};
    \node[anchor=east] at (-1,\y-.17) {\footnotesize Greedy};
    \fill[black!13] (0,\y-.34) rectangle (\shared,\y+.34);
    \draw (0,\y-.34) -- (0,\y+.34) -- (100,\y+.34) -- (100,\y)
       -- ({100+\gap},\y) -- ({100+\gap},\y-.34) -- cycle;
    \draw (\shared,\y-.34)--(\shared,\y+.34) (\shared,\y)--(100,\y);
    \node at ({\shared/2},\y) {\(\shared\) shared};
    \node at ({(100+\shared)/2},\y+.17) {\footnotesize\(\off\)};
    \node at ({(100+\gap+\shared)/2},\y-.17) {\footnotesize\(\on\)};
    \node at (121,\y) {\(\price\%\)};
    \node at (141,\y) {\(\gap\%\)};
  }
  \draw[thin] (-29,-.49)--(151,-.49);
\end{tikzpicture}}
\newcommand{\LocalEdges}{%
\begin{tikzpicture}[font=\small]
  \def\localdata{LOCALDATA}
  \begin{scope}[x=1.53cm,y=.050cm]
    \node[font=\small\bfseries] at (1.50,74) {Share of OPT spent on marked edges};
    \foreach \v in {0,20,40,60}{
      \draw[black!21] (-.47,\v)--(3.47,\v);
      \node[left,font=\footnotesize] at (-.51,\v) {\(\v\%\)};
    }
    \foreach \x/\k/\share/\both/\inside/\other in \localdata {
      \fill[black!17] (\x-.375,0) rectangle (\x+.375,\share);
      \fill[black!73] (\x-.375,0) rectangle (\x+.375,\both);
      \draw[black!68,thin] (\x-.375,0) rectangle (\x+.375,\share);
      \node[above,font=\footnotesize,fill=white,inner sep=1.6pt] at (\x,\share+1.8) {\(\share\%\)};
      \ifnum\x=3
        \node[font=\footnotesize,text=white,inner sep=0pt] at (\x,\both/2) {\(\both\%\)};
      \fi
      \node[below] at (\x,-1.4) {\(\k\)};
    }
    \draw[black!65] (-.47,0)--(3.47,0);
    \node[below] at (-.47,-1.4) {\(k\)};
    \fill[black!73] (-.25,-17.1) rectangle ++(.19,5.8);
    \node[anchor=west,font=\footnotesize] at (-.01,-14.2) {Both endpoints required};
  \end{scope}
  \begin{scope}[shift={(8.14cm,0cm)},x=1.53cm,y=.075cm]
    \begin{scope}[shift={(0,-60)}]
      \node[font=\small\bfseries] at (1.5,109.333) {Coverage within each group};
      \foreach \v in {60,80,100}{
        \draw[black!21] (-.47,\v)--(3.47,\v);
        \node[left,font=\footnotesize] at (-.51,\v) {\(\v\%\)};
      }
      \draw[line width=.95pt] MARKEDPATH;
      \draw[black!80,densely dashed,line width=.8pt] OTHERPATH;
      \foreach \x/\k/\share/\both/\inside/\other in \localdata {
        \fill (\x,\inside) circle[radius=1.95pt];
        \draw[fill=white,line width=.75pt] (\x,\other) circle[radius=1.95pt];
        \node[below] at (\x,59.07) {\(\k\)};
        \ifnum\x=0
          \node[above,font=\footnotesize,inner sep=3pt] at (\x,\inside+1.0) {\(\inside\%\)};
          \node[below,font=\footnotesize,inner sep=3pt] at (\x,\other-1.2) {\(\other\%\)};
        \fi
        \ifnum\x=3
          \node[above,font=\footnotesize,inner sep=3pt,fill=white] at (\x,\inside+1.0) {\(\inside\%\)};
          \node[below,font=\footnotesize,inner sep=3pt] at (\x,\other-1.2) {\(\other\%\)};
        \fi
      }
      \node[font=\footnotesize] at (1.67,85.0) {Marked edges};
      \node[font=\footnotesize] at (1.57,66.2) {Other edges};
      \draw[black!65] (-.47,60)--(3.47,60);
      \node[below] at (-.47,59.07) {\(k\)};
      \node[font=\footnotesize] at (1.5,50.53) {Requests per graph};
    \end{scope}
  \end{scope}
\end{tikzpicture}}
\newcommand{\ViolationCurve}{%
\begin{tikzpicture}[x=.084cm,y=.037cm,font=\small]
  \foreach \y in {0,25,50,75,100} {
    \draw[black!18] (0,\y)--(144,\y);
    \node[left] at (0,\y) {\(\y\%\)};
  }
  \foreach \x in {0,20,36,72,108,144} \node[below] at (\x,-1.5) {\(\x\)};
  \draw[black!55,dashed] (20,0)--(20,52.07856);
  \draw[line width=1.05pt] plot coordinates {
     CURVE};
  \fill (20,52.07856) circle (2pt);
  \path (20,52.07856) edge[thin] (27,42);
  \node[right,fill=white,inner sep=2pt] at (27,42) {Request 20\quad \(52.08\%\)};
  \node[below] at (72,-12) {Requests served};
\end{tikzpicture}}
% END GENERATED TIKZ"""
    for name, value in (("BANDS",",\n    ".join(bands)),("TOTALS",points(2)),
                        ("VERTICES",points(3)),("EDGES",points(4)),
                        ("TPOINTS",points(2).replace(' ',',')),
                        ("VPOINTS",points(3).replace(' ',',')),
                        ("EPOINTS",points(4).replace(' ',',')),("CURVE",trace),
                        ("PAIRDATA",",\n    ".join(pairs)), ("LOCALDATA",",\n    ".join(local)),
                        ("MARKEDPATH",coverage_path(within[0])), ("OTHERPATH",coverage_path(within[1]))):
        code = code.replace(name, value)
    return code


def draw(stats, out):
    with (Path(out).parent/"first_violation.csv").open(encoding="utf-8") as f:
        curve = list(csv.DictReader(f))
    with (Path(out).parent/"overlap.csv").open(encoding="utf-8") as f:
        overlap = list(csv.DictReader(f))
    header = r"""% Generated from cost, overlap and trajectory records. Compile with pdflatex.
\documentclass[a4paper,11pt]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,tikz}
\usepackage[margin=24mm]{geometry}
\pagestyle{empty}
"""
    body = r"""
\begin{document}
\begin{center}
{\Large\bfseries Online Steiner Tree}\\[18pt]
{\large Relative cost above the offline optimum}\\[4pt]
\CostBands\par
Endpoints mark the 10th and 90th percentiles. The dot is the median.
\par\vspace{20pt}
{\large Mean relative excess cost by component}\\[8pt]
\GapLines\par
The vertex-set and edge-choice terms add to the total in every run.
\par\vspace{20pt}
\newpage
{\large Which edges do both trees buy?}\\[10pt]
\SharedCosts\par
Shading gives the cost of common edges. White areas give the two remaining costs.\\
The premium divides the difference by the white part of the OPT bar.\\
The excess divides the same difference by the entire OPT bar.
\par\vspace{24pt}
{\large Locally cheapest edges and shared cost}\\[6pt]
\LocalEdges\par
An edge is marked if it is uniquely cheapest at either endpoint.\\
Coverage is the fraction of optimal spending in each group that Greedy shares.
\par\vspace{18pt}
{\large Fraction of trajectories with a strict cycle violation}\\[8pt]
\ViolationCurve\par
Each of 2,500,000 trajectories follows one fixed order for 144 requests.
\end{center}
\end{document}
"""
    out.write_text(header+macros(stats, curve, overlap)+body, encoding="utf-8")
