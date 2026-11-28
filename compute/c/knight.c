/* Count directed open knight's tours on an n x n board from all start squares.
   Usage: knight n */
#include <stdio.h>
#include <stdlib.h>
static int n, nn; static long long cnt;
static int adj[64][8], deg[64];
static void go(int v, unsigned long long used, int k) {
    if (k == nn) { cnt++; return; }
    for (int i = 0; i < deg[v]; i++) {
        int w = adj[v][i];
        if (!(used >> w & 1)) go(w, used | (1ULL << w), k + 1);
    }
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); nn = n * n;
    int mv[8][2] = {{1,2},{2,1},{-1,2},{-2,1},{1,-2},{2,-1},{-1,-2},{-2,-1}};
    for (int r = 0; r < n; r++) for (int c = 0; c < n; c++) {
        int v = r * n + c; deg[v] = 0;
        for (int i = 0; i < 8; i++) {
            int rr = r + mv[i][0], cc = c + mv[i][1];
            if (rr >= 0 && rr < n && cc >= 0 && cc < n) adj[v][deg[v]++] = rr * n + cc;
        }
    }
    for (int s = 0; s < nn; s++) go(s, 1ULL << s, 1);
    printf("%lld\n", cnt); return 0;
}
