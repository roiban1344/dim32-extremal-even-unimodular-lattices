/* Enumerate one sign of a short shell, optionally in one specified class mod 2.
   Floating bounds find candidates. The caller checks the witnesses over Z. */
#include <stdint.h>
#include <math.h>

enum { N = 32, LIMIT = 4096 };

int shell(int n, const int64_t *g, uint32_t parity, int64_t *out) {
    if (!((n == N && parity) || ((n == 19 || n == 20) && !parity))) return -1;
    double q[N][N], sums[N][N+1] = {{0}}, left[N];
    int x[N] = {0}, last[N], begin[N], zero[N], count = 0;
    const int step = parity ? 2 : 1;
    for (int i = 0; i < n; i++) {
        begin[i] = n-1;
        for (int j = i; j < n; j++) {
            double t = g[i*n+j];
            for (int h = 0; h < i; h++) t -= q[h][i]*q[h][j]*q[h][h];
            if (i == j && !(t > 1e-7)) return -1;
            q[i][j] = i == j ? t : t/q[i][i];
        }
    }
    int i = n-1;
    left[i] = (parity ? 8 : 4) + 1e-6;
    zero[i] = 1;
    int nodes = 0;
    for (;;) {
        double c = sums[i][i+1], r = sqrt(fmax(0, left[i])/q[i][i]);
        if (!(fabs(c)+r < 1024)) return -1;
        int lo = (int)ceil(c-r);
        last[i] = (int)floor(c+r);
        if (zero[i] && lo < 0) lo = 0;
        if (parity) lo += ((unsigned)lo ^ (parity >> i)) & 1u;
        x[i] = lo;
        for (;;) {
            if (++nodes > 10000000) return -1;
            if (x[i] > last[i]) {
                if (++i == n) return count;
            } else if (i == 0) {
                if (!zero[i] || x[i]) {
                    if (count == (parity ? 32 : LIMIT)) return -1;
                    for (int j = 0; j < n; j++) out[count*n+j] = x[j];
                    count++;
                }
            } else {
                int k = i-1;
                double a = x[i] - sums[i][i+1];
                left[k] = left[i] - q[i][i]*a*a;
                zero[k] = zero[i] && !x[i];
                /* Recompute only the changed suffix of the projection. */
                for (int j = begin[i]; j >= i; j--)
                    sums[k][j] = sums[k][j+1] - q[k][j]*x[j];
                if (begin[i] > begin[k]) begin[k] = begin[i];
                begin[i] = i;
                i = k;
                break;
            }
            x[i] += step;
        }
    }
}
