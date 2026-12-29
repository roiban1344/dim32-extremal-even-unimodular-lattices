/* The (deg1, deg2, triangles) signature of frames.comp_inv, in C (12-27: numpy's matmuls took 0.04-0.5 s a sample).
   V: n vectors (one of each +- pair of the complement's norm-4 vectors, qfminim), dim coordinates; g: dim x dim Gram.
   Over the 2n vectors +-V, with A = <x,y>: out[3i..3i+2] = (#{y: A=1}, #{y: A=2}, #{(y,z): A(x,y)=A(y,z)=A(z,x)=2})
   for x = V[i] (i < n) and x = -V[i-n] (i >= n), exactly as comp_inv's d1, d2 and tri. Returns 0, or -1 on overflow
   (then the caller falls back to frames.comp_inv).
   Build: gcc -O3 -march=native -shared -fPIC compinv.c -o compinv.so */
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

int sig(int n, int dim, const int64_t *V, const int64_t *g, int64_t *out){
    if(n <= 0 || n > 4096 || dim <= 0 || dim > 32) return -1;
    int N = 2 * n;
    int32_t *W = malloc(sizeof(int32_t) * n * dim), *Vi = malloc(sizeof(int32_t) * n * dim);
    int8_t *F = malloc((size_t)N * N);                        /* Gram on +-V: |.| <= 4 */
    int *deg2 = calloc(N, sizeof(int)), *adj = malloc(sizeof(int) * (size_t)N * N);
    int rc = -1;
    if(!W || !Vi || !F || !deg2 || !adj) goto done;
    for(int i = 0; i < n * dim; i++){ if(V[i] < -1000 || V[i] > 1000) goto done; Vi[i] = (int32_t)V[i]; }
    for(int i = 0; i < n; i++) for(int b = 0; b < dim; b++){        /* W = V g, |entries| small (checked) */
        int64_t s = 0; for(int a = 0; a < dim; a++) s += V[i * dim + a] * g[a * dim + b];
        if(s < -(1 << 20) || s > (1 << 20)) goto done;
        W[i * dim + b] = (int32_t)s; }
    for(int i = 0; i < n; i++) for(int j = i; j < n; j++){
        int32_t s = 0; const int32_t *w = W + i * dim, *v = Vi + j * dim;
        for(int b = 0; b < dim; b++) s += w[b] * v[b];
        if(s < -4 || s > 4) goto done;
        int8_t a = (int8_t)s;                                     /* x=V_i, y=V_j; -V_i is row i+n */
        F[(size_t)i * N + j] = F[(size_t)j * N + i] = a;
        F[(size_t)(i + n) * N + (j + n)] = F[(size_t)(j + n) * N + (i + n)] = a;
        F[(size_t)i * N + (j + n)] = F[(size_t)(j + n) * N + i] = -a;
        F[(size_t)(i + n) * N + j] = F[(size_t)j * N + (i + n)] = -a;
    }
    for(int x = 0; x < N; x++){
        int d1 = 0; const int8_t *row = F + (size_t)x * N;
        for(int y = 0; y < N; y++){ int a = row[y]; if(a == 1) d1++; else if(a == 2){ adj[(size_t)x * N + deg2[x]++] = y; } }
        out[3 * x] = d1; out[3 * x + 1] = deg2[x];
    }
    for(int x = 0; x < N; x++){
        int64_t t = 0; const int *L = adj + (size_t)x * N;
        for(int p = 0; p < deg2[x]; p++){ const int8_t *row = F + (size_t)L[p] * N; for(int q = 0; q < deg2[x]; q++) t += row[L[q]] == 2; }
        out[3 * x + 2] = t;
    }
    rc = 0;
done:
    free(W); free(Vi); free(F); free(deg2); free(adj);
    return rc;
}
