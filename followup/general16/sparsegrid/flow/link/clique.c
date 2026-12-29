/* Audit. Read adjacency matrices on at most 512 vertices.
   At each step cover part of the candidate set by k-1 independent sets.
   Any k-clique has to meet the uncovered set. */
#include <stdio.h>
#include <stdint.h>
#include <inttypes.h>
#include <stdlib.h>

#define N 8
typedef struct { uint64_t v[N]; } set;
static set edge[64*N];
static uint64_t nodes;
static int lanes;

static int first(const set *s, int start) {
    for (int w = start; w < lanes; ++w)
        if (s->v[w]) return 64*w + __builtin_ctzll(s->v[w]);
    return -1;
}
static void erase(set *s, int x) {
    s->v[x/64] &= ~(UINT64_C(1) << (x%64));
}
static int search(set candidates, int k) {
    ++nodes;
    set left = candidates;
    for (int c = 1; c < k; ++c) {
        set available = left;
        int i = first(&available, 0);
        if (i < 0) return 0;
        do {
            erase(&left, i);
            erase(&available, i);
            for (int j = i/64; j < lanes; ++j)
                available.v[j] &= ~edge[i].v[j];
            i = first(&available, i/64);
        } while (i >= 0);
    }
    for (int i = first(&left, 0); i >= 0; i = first(&left, i/64)) {
        if (k == 1) return 1;
        set sub = {0};
        erase(&candidates, i);
        erase(&left, i);
        for (int j = 0; j < lanes; ++j)
            sub.v[j] = candidates.v[j] & edge[i].v[j];
        if (search(sub, k-1)) return 1;
    }
    return 0;
}

int main(void) {
    int m;
    while (scanf("%d", &m) == 1) {
        if (m < 1 || m > 64*N) return 1;
        lanes = (m+63)/64;
        nodes = 0;
        set universe = {0};
        for (int i = 0; i < m; ++i) {
            universe.v[i/64] |= UINT64_C(1) << (i%64);
            for (int j = 0; j < m; ++j) {
                int a;
                if (scanf("%1d", &a) != 1 || (a != 0 && a != 1) || (a && i==j))
                    return 2;
                if (a) edge[i].v[j/64] |= UINT64_C(1) << (j%64);
                else erase(edge+i,j);
            }
            for (int j = m; j < 64*lanes; ++j) erase(edge+i,j);
        }
        int yes = search(universe,15);
        printf("%d %d %" PRIu64 "\n",m,yes,nodes);
        fflush(stdout);
    }
    return 0;
}
