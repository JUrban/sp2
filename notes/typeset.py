"""Write the selected proofs as one LaTeX source. Run from the repository root."""
from pathlib import Path
import re, subprocess, sys
docs=[
    'REPORT.md','weighted/README.md','weighted/tail.md','notes/jacobi-local.md',
    'geometry/simple7.md','geometry/root-cells.md','geometry/second-shell.md','geometry/crystallization.md',
    'geometry/stability.md','geometry/incomplete.md']
header=r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=22mm,top=23mm,bottom=22mm,headheight=15pt]{geometry}
\usepackage{amsmath,amssymb,xcolor,graphicx,booktabs,longtable,array,calc,fancyhdr}
\usepackage[unicode,colorlinks,bookmarksopen=false]{hyperref}
\definecolor{ink}{HTML}{143544}
\definecolor{leaf}{HTML}{096858}
\hypersetup{pdftitle={Sphere packing in open dimensions},urlcolor=leaf,linkcolor=leaf}
\setcounter{secnumdepth}{-1}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\footnotesize\sffamily\color{leaf}SPHERE PACKING\quad / \quad RESEARCH NOTES}
\fancyhead[R]{\footnotesize\sffamily\color{ink}25 DECEMBER 2026}
\fancyfoot[L]{\footnotesize\sffamily\color{ink}Working proofs\quad / \quad Independent review invited}
\fancyfoot[R]{\sffamily\color{ink}\thepage}
\renewcommand{\headrulewidth}{0.3pt}
\setlength{\parskip}{5pt}\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{3em}
\newcommand{\tightlist}{\setlength{\itemsep}{1pt}\setlength{\parskip}{1pt}}
\renewcommand{\labelitemi}{\(\bullet\)}
\newcommand{\localref}[1]{#1}
\makeatletter
\renewcommand{\section}{\@startsection{section}{1}{0pt}{-2ex}{.85ex}{\color{ink}\sffamily\LARGE\bfseries}}
\renewcommand{\subsection}{\@startsection{subsection}{2}{0pt}{-1.6ex}{.55ex}{\color{leaf}\sffamily\large\bfseries}}
\renewcommand{\subsubsection}{\@startsection{subsubsection}{3}{0pt}{-1.6ex}{.4ex}{\color{ink}\sffamily\bfseries}}
\makeatother
\setlength{\tabcolsep}{4pt}
\renewcommand{\arraystretch}{1.13}
\raggedbottom
\begin{document}
"""
def render(file):
    s=Path(file).read_text().replace('<!-- page -->',r'\clearpage')
    s=re.sub(r'^!\[.*?\]\((.+?)\)$',lambda m:'\\begin{center}\n\\includegraphics[width=\\linewidth]{'+m[1]+'}\n\\end{center}',s,flags=re.M)
    tex=subprocess.check_output(['pandoc','-f','markdown','-t','latex','--wrap=none'],input=s,text=True)
    tex=re.sub(r'\\href\{(?!https?://)[^{}]*\}',r'\\localref',tex)
    tex=tex.replace(r'\begin{longtable}',r'\begingroup\small\begin{longtable}').replace(r'\end{longtable}',r'\end{longtable}\endgroup')
    tex=tex.replace('§§','Sections ').replace('§','Section ')
    tex=tex.replace(r'\hypertarget{',r'\hypertarget{d'+str(docs.index(file))+'-')
    tex=tex.replace(r'\label{',r'\label{d'+str(docs.index(file))+'-')
    if file=='REPORT.md':
        tex+=r"""
\subsection{Selected proofs in this report}
\begin{tabular}{@{}ll@{}}
\hyperlink{proof1}{Logarithmic averaging, the uniform bound and the Jacobi estimates} & pp.\ \pageref{proof1}--\pageref{end3}\\
\hyperlink{proof4}{The 7D counterexample, cell minima and neighboring configurations} & pp.\ \pageref{proof4}--\pageref{end6}\\
\hyperlink{proof7}{Crystallization and sharp saturated counterexamples} & pp.\ \pageref{proof7}--\pageref{end7}\\
\hyperlink{proof8}{Stability under perturbations and incomplete configurations} & pp.\ \pageref{proof8}--\pageref{end9}
\end{tabular}

The companion archive contains the full set of proofs, including the low-dimensional density calculations, all numerical witnesses and checks, and detailed citations. Start with \texttt{README.md} for the proof index and \texttt{REPRODUCE.md} for dependencies.
"""
    if file=='geometry/incomplete.md':
        tex=tex.replace(r'\hypertarget{d9-uniform-perturbation}',r'\clearpage\hypertarget{d9-uniform-perturbation}')
        tex+=r"""
\subsection{Checking the selected proofs}
From the archive root, use Python with assertions enabled. The first two commands use python-flint. The geometry checks also use SymPy and pplpy.
\begin{verbatim}
python weighted/verify.py
python weighted/tail.py
python geometry/check_cells.py
python geometry/check_second_shell.py
python geometry/check_boundary.py
python geometry/check_local_rank.py
python geometry/check_incomplete.py
\end{verbatim}

The weighted verifier checks every dimension from 97 to 4096. To check a single case, append the dimension to the first command. The tail calculation verifies the constant estimates for the infinite family. The graph boundary check accepts \texttt{--unreduced} to repeat all 341,764 cases without reducing the second root by symmetry.
"""
    key=str(docs.index(file))
    return r'\hypertarget{proof'+key+r'}{}\label{proof'+key+'}\n'+tex+r'\label{end'+key+'}'
if __name__=='__main__':
    Path(sys.argv[1]).write_text(header+'\n\\clearpage\n'.join(map(render,docs))+'\n\\end{document}\n')
