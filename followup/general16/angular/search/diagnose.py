from pathlib import Path

src = Path("kr/upper_bounds/triple.cpp").read_text()
ix = src.index("  if (depth == 90)")
up = src.index("  // Axis 0", ix)
src = (
    src[:ix]
    + """  // Diagnostics only, skips checks on all surviving cells at depth D.
  if(depth==39){
    static std::mutex out;
    std::lock_guard<std::mutex> g(out);
    fprintf(stderr,"%lld %lld %lld\\n",(long long)(box[0].a+box[0].b),(long long)(box[1].a+box[1].b),(long long)(box[2].a+box[2].b));
    return true;
  }
"""
    + src[up:]
)
src = src.replace('"PASS"', '"DEBUG"')
Path("debug.cpp").write_text(src)
