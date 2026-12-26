"""Write the print report as LaTeX. Run from the repository root."""
from pathlib import Path
import re
import runpy
import subprocess
import sys
DOCS=[
    ('REPORT.md','Results and scope'),
    ('rates.md','Thresholds and lookup'),
    ('lead/continuation/README.md','Uniform correction and interval table'),
    ('lead/adaptive/README.md','Packing exponent of 0.60440288'),
    ('a52/adaptive/README.md','Review of the new contour'),
    ('a35/beyond/sharp.md','A sharp matrix entropy inequality'),
    ('a17/rotation/blocks.md','Four-dimensional rotation blocks in 14D'),
    ('a17/rotation/fifteen/general.md','Perturbations of half-grid shifts in 15D'),
    ('a32/FINAL.md','Two additional pair charges in 5D'),
    ('lead/adaptive/threshold.md','Earlier onset of the improved exponent'),
    ('lead/adaptive/near.md','Packing exponent of 0.604402888'),
    ('lead/line/rank.md','Rotations and grid intersections in 14D–16D'),
]
ROOT=Path(__file__).resolve().parent
head=runpy.run_path(str(ROOT.parent/"notes/typeset.py"))['header']
head=head.replace("25 DECEMBER","26 DECEMBER").replace("RESEARCH NOTES","SECOND SPRINT")
head=head.replace('11pt,a4paper','10pt,a4paper')
head=head.replace(r'\begin{document}',r'''
\newcommand{\proofpath}[1]{{\footnotesize\sffamily\color{leaf}SOURCE\qquad\texttt{#1}}\par\smallskip}
\newcommand{\tr}{\operatorname{tr}}
\setlength{\parskip}{5.3pt}
\linespread{1.07}
\widowpenalty=9500
\clubpenalty=9500
\begin{document}
''')
def contents():
    s=r'''\clearpage
\normalsize\hypertarget{directory}{}\section{Selected proofs and calculations}
The complete source archive is the reference edition. Each section below starts with the path to its Markdown source. Follow the links in that source for the underlying theorems, code and exact data. Page references are internal links within this document.

\medskip
\begin{tabular*}{\linewidth}{@{}l@{\extracolsep{\fill}}r@{}}
\toprule
\sffamily\bfseries Subject & \sffamily\bfseries Pages\\
\midrule
'''
    for i,(_,title) in enumerate(DOCS):
        s+=r'\hyperlink{proof%d}{%s} & \pageref{proof%d}--\pageref{end%d}\\[5pt]'%(i,title,i,i)+'\n'
    s=s.replace(r'\pageref{proof1}--\pageref{end1}',r'\pageref{proof1}')
    return s+r'''\bottomrule\end{tabular*}

\subsection{How to read the bounds}
The finite table reports the occupied fraction, without restrictions on the centers. Each row has a selected witness. A strict upper bound applies to the supremum. The root and layer theorems use number or center density with explicit geometric hypotheses. They cannot be combined with the unrestricted lower bounds to prove global optimality.

\subsection{Verification}
The calculations use exact rational identities, sign certificates, directed enclosures and finite counting. The archive's \texttt{sprint/REPRODUCE.md} distinguishes the checks from the underlying analytical inputs and explains how to repeat each group separately. No proof assistant is required.

\subsection{Reading order for the contour argument}
Read \texttt{sprint/lead/adaptive/README.md} for the tilt and \texttt{sprint/lead/secant/README.md} for transfer and the two-scale crossing. The frequency estimate is in \texttt{sprint/a37/ratio/secant/README.md}. The earlier strip and contour arguments are linked at the point of use. The calculations in the review use separate formulas for the geometry and an independent bank comparison.
'''
def render(i,file):
    s=(ROOT/file).read_text().replace('<!-- page -->',r'\clearpage')
    s=re.sub(r'^!\[.*?\]\((.+?)\)$',lambda m:'\\begin{center}\n\\includegraphics[width=\\linewidth]{sprint/'+m[1].replace('.png','.pdf')+'}\n\\end{center}',s,flags=re.M)
    tex=subprocess.check_output(['pandoc','-f','markdown','-t','latex','--wrap=none','--no-highlight'],input=s,text=True)
    tex=re.sub(r'\\href\{(?!https?://)[^{}]*\}',r'\\localref',tex)
    tex=tex.replace(r'\begin{longtable}',r'\begingroup\small\begin{longtable}').replace(r'\end{longtable}',r'\end{longtable}\endgroup')
    tex=tex.replace('§§','Sections ').replace('§','Section ').replace('−','-')
    tex=tex.replace(r'\hypertarget{',r'\hypertarget{d'+str(i)+'-')
    tex=tex.replace(r'\label{',r'\label{d'+str(i)+'-')
    tex=tex.replace(r'\begin{verbatim}',r'\begingroup\footnotesize\begin{verbatim}').replace(r'\end{verbatim}','\\end{verbatim}\n\\endgroup')
    tag=r'\hypertarget{proof%d}{}\label{proof%d}'%(i,i)+'\n'
    if i==0: tag+=r'\fontsize{11pt}{13.5pt}\selectfont'+'\n'
    if i==1: tag+=r'\normalsize'+'\n'
    if i==7: tex=tex.replace(r'\textbf{A live graph is disconnected.}',r'\clearpage\textbf{A live graph is disconnected.}')
    if i==9:
        needle=r'\subsection{The other boundaries and the integral}'
        tex=tex.replace(needle,r'\clearpage'+needle)
    tex=tex.replace(r'{p\choose 2}',r'\binom{p}{2}').replace(r'{h_7\choose 2}',r'\binom{h_7}{2}')
    if i: tag+=r'\proofpath{sprint/'+file.replace('_',r'\_')+'}\n'
    return tag+tex+r'\label{end'+str(i)+'}'+(contents() if i==0 else '')
if __name__=='__main__':
    Path(sys.argv[1]).write_text(head+'\n\\clearpage\n'.join(render(i,f) for i,(f,_) in enumerate(DOCS))+'\n\\end{document}\n')
