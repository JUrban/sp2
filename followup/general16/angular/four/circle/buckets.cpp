// Form J diag(x) J^T. Most columns see entries in just three groups
// of rows. A group corresponds to a pair of distance labels, over many
// harmonic degrees.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>
using namespace std;
struct group {
  int width = 0;
  vector<int> row;
};
struct segment {
  int g;
  int off;
};
extern "C" int buckets(int m, int n, const int *group_id, const int *indptr,
                       const int *index, const double *data, const double *x,
                       double *K, int ld) {
  int k = *max_element(group_id, group_id + m) + 1;
  vector<group> G(k);
  vector<int> local(m);
  for (int i = 0; i < m; i++) {
    int g = group_id[i];
    if (g < 0)
      continue;
    local[i] = G[g].width++;
    G[g].row.push_back(i);
  }
  int w = 0;
  for (auto &g : G) {
    g.width = 8 * ((g.width + 7) / 8);
    w = max(w, g.width);
  }
  vector<vector<double>> Y(k * k);
  for (int i = 0; i < k; i++)
    for (int j = 0; j <= i; j++)
      Y[i * k + j].resize(G[i].width * G[j].width);
  vector<int> where(k, -1);
  vector<segment> seg;
  vector<double> buf(k * w);
  for (int l = 0; l < n; l++) {
    seg.clear();
    for (int q = indptr[l]; q < indptr[l + 1]; q++) {
      int h = index[q], i = group_id[h];
      if (i < 0)
        continue;
      if (where[i] < 0) {
        int off = i * w;
        seg.push_back({i, off});
        where[i] = off;
        fill(buf.begin() + off, buf.begin() + off + G[i].width, 0.);
      }
      buf[where[i] + local[h]] = data[q];
    }
    for (auto a : seg) {
      int i = a.g;
      for (auto b : seg) {
        int j = b.g;
        if (i < j)
          continue;
        auto d = Y[i * k + j].data();
        const double *__restrict__ u = buf.data() + a.off;
        const double *__restrict__ v = buf.data() + b.off;
        int s = G[j].width;
        for (int e = 0; e < G[i].width; e++) {
          double f = u[e] * x[l];
          for (int z = 0; z < s; z++)
            d[z] += v[z] * f;
          d += s;
        }
      }
      where[i] = -1;
    }
  }
  for (int i = 0; i < k; i++)
    for (int j = 0; j <= i; j++) {
      auto d = Y[i * k + j].data();
      for (int a : G[i].row) {
        int z = 0;
        for (int b : G[j].row) {
          K[ld * a + b] = -d[z];
          if (i != j)
            K[ld * b + a] = -d[z];
          z++;
        }
        d += G[j].width;
      }
    }
  return 0;
}
