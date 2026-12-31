from lift import add as insert
from pathlib import Path

src = Path(__file__).resolve().parents[3] / "edge" / "sample.py"
s = (
    src.read_text()
    .replace(
        "    if beta == -1:", "    Vop,Uop=insert(X,Y,U,triangles,quads,C)\n    if beta == -1:"
    )
    .replace(
        "    if pr:\n",
        '    print("operator",Vop.value/X.value[0],Uop.value/Vop.value)\n    if pr:\n',
    )
)
assert s.count("Vop") == 3
exec(compile(s, str(src), "exec"), dict(__name__="__main__", __file__=str(src), insert=insert))
