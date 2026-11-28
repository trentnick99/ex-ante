/* Count self-avoiding walks of N steps on Z^2 from the origin. Usage: saw N */
#include <stdio.h>
#include <stdlib.h>
#define W 64
static unsigned char vis[W][W];
static long long cnt; static int N;
static const int dx[4] = {1,-1,0,0}, dy[4] = {0,0,1,-1};
static void go(int x, int y, int d) {
    if (d == N) { cnt++; return; }
    for (int k = 0; k < 4; k++) {
        int nx = x + dx[k], ny = y + dy[k];
        if (!vis[nx][ny]) { vis[nx][ny] = 1; go(nx, ny, d + 1); vis[nx][ny] = 0; }
    }
}
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    vis[W/2][W/2] = 1; go(W/2, W/2, 0);
    printf("%lld\n", cnt); return 0;
}
