/*
 * attack_qcsd.c  --  HQC風暗号 (s = x + h*y, u = r1 + h*r2, v = mG + s*r2 + e) への
 *                    準巡回シンドローム復号(QCSD)攻撃のデモ (Prange ISD)
 *
 * 環: F2[X]/(X^n-1)。x,y,r1,r2 は重み w、e は重み we。
 * 攻撃の流れ:
 *   1) 公開 (h,u) から (r1,r2) を ISD で復元      ... 安全性の本体(コストは約 2^(2w) / DOOM短縮)
 *   2) v + s*r2 = mG + e になる                    ... 密な項が消える
 *   3) 公開符号Gで e(重み we)を復号して m を得る
 *  (別経路: (h,s) から (x,y) を復元して秘密鍵そのものを得る。--key オプション)
 *
 * デモの公開符号 G は反復符号 [n,1](多数決で復号)。本物のGRS/Goppa復号器でも
 * 手順3はそのまま差し替え可能(誤り重み we は小さいので復号は自明)。
 *
 * build: gcc -O2 -o attack_qcsd attack_qcsd.c csprng.c -lm
 * usage: ./attack_qcsd [n=211] [w=5] [we=5] [maxiter=2000000] [--key]
 *        ./attack_qcsd [n] [w] [we] --theory   (theory only; no attack run)
 */
#include "csprng.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>

typedef uint64_t u64;
#define MAXN 1024
#define MAX_THEORY_N 20000
#define MAXW (((2 * MAXN + 1) + 63) / 64)

static int n;

static void cmul(const uint8_t *a, const uint8_t *b, uint8_t *c)
{
    memset(c, 0, n);
    for (int i = 0; i < n; i++)
        if (a[i])
            for (int j = 0; j < n; j++)
                if (b[j]) c[(i + j) % n] ^= 1;
}

static void randvec(uint8_t *v, int wt)
{
    memset(v, 0, n);
    int c = 0;
    while (c < wt) {
        int i = (int)csprng_bounded_or_die((uint32_t)n);
        if (!v[i]) { v[i] = 1; c++; }
    }
}

static int wt(const uint8_t *v)
{
    int c = 0;
    for (int i = 0; i < n; i++) c += v[i];
    return c;
}

static int ord2(int m)
{
    int x = 2 % m, k = 1;
    while (x != 1) { x = (2 * x) % m; k++; }
    return k;
}

/* H = (I | circ(h)) , H*(a,b)^T = a + h*b = s を重み<=2w で解く (Prange) */
static long qcsd_prange(const uint8_t *h, const uint8_t *s, int w, long maxiter,
                        uint8_t *a, uint8_t *b)
{
    int N2 = 2 * n, W = (N2 + 1 + 63) / 64;
    static u64 base[MAXN][MAXW], R[MAXN][MAXW];
    static int perm[2 * MAXN], pivcol[MAXN];

    memset(base, 0, sizeof(base));
    for (int i = 0; i < n; i++) {
        base[i][i >> 6] |= 1ULL << (i & 63);                 /* 単位行列部 */
        for (int j = 0; j < n; j++)
            if (h[(i - j + n) % n]) {                         /* circ(h)[i][j] = h[i-j] */
                int c = n + j;
                base[i][c >> 6] |= 1ULL << (c & 63);
            }
        if (s[i]) base[i][N2 >> 6] |= 1ULL << (N2 & 63);      /* 拡大列 = s */
    }
    for (int i = 0; i < N2; i++) perm[i] = i;

    for (long it = 1; it <= maxiter; it++) {
        for (int i = N2 - 1; i > 0; i--) {                    /* Fisher-Yates */
            int j = (int)csprng_bounded_or_die((uint32_t)(i + 1));
            int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
        }
        memcpy(R, base, sizeof(u64) * MAXW * n);
        int rank = 0;
        for (int idx = 0; idx < N2 && rank < n; idx++) {
            int c = perm[idx], cw = c >> 6; u64 cm = 1ULL << (c & 63);
            int r = rank;
            while (r < n && !(R[r][cw] & cm)) r++;
            if (r == n) continue;
            if (r != rank)
                for (int k = 0; k < W; k++) { u64 t = R[r][k]; R[r][k] = R[rank][k]; R[rank][k] = t; }
            for (int r2 = 0; r2 < n; r2++)
                if (r2 != rank && (R[r2][cw] & cm))
                    for (int k = 0; k < W; k++) R[r2][k] ^= R[rank][k];
            pivcol[rank++] = c;
        }
        if (rank < n) continue;
        int cnt = 0;
        for (int i = 0; i < n; i++) cnt += (int)((R[i][N2 >> 6] >> (N2 & 63)) & 1);
        if (cnt > 2 * w) continue;                            /* 全誤りが情報集合外でない */
        memset(a, 0, n); memset(b, 0, n);
        for (int i = 0; i < n; i++)
            if ((R[i][N2 >> 6] >> (N2 & 63)) & 1) {
                int c = pivcol[i];
                if (c < n) a[c] = 1; else b[c - n] = 1;
            }
        return it;
    }
    return -1;
}

static int check_rel(const uint8_t *h, const uint8_t *a, const uint8_t *b, const uint8_t *s)
{
    uint8_t t[MAXN];
    cmul(h, b, t);
    for (int i = 0; i < n; i++)
        if ((t[i] ^ a[i]) != s[i]) return 0;
    return 1;
}

static int majority(const uint8_t *v)         /* 反復符号の復号 */
{
    return wt(v) * 2 > n;
}

/*
 * Classical Prange baseline:
 *   N = 2n columns, target total weight t = 2w,
 *   choose n pivot columns and require all t error positions to lie there.
 *
 * P = C(n,t) / C(2n,t)
 *
 * This is an idealized combinatorial baseline, not an exact success
 * probability for this QC structured, greedy-rank implementation.
 */
static void print_theory(int n, int w)
{
    int N = 2 * n;
    int t = 2 * w;

    printf("[theory: classical Prange baseline]\n");
    printf("  unknown vector length N = 2n = %d\n", N);
    printf("  target total weight t = 2w = %d\n", t);

    if (t < 0 || t > n) {
        printf("  not applicable: need 0 <= 2w <= n for C(n,2w)\n");
        return;
    }

    long double log2p = 0.0L;
    for (int i = 0; i < t; i++) {
        log2p += log2l((long double)(n - i))
               - log2l((long double)(N - i));
    }

    printf("  P_ideal = C(n,2w)/C(2n,2w)\n");
    printf("  log2(P_ideal) = %.8Lf\n", log2p);
    printf("  log2(expected iterations) = %.8Lf\n", -log2p);

    if (-log2p < 1020.0L) {
        printf("  expected iterations (idealized) = %.6Le\n",
               exp2l(-log2p));
    } else {
        printf("  expected iterations (idealized) = approximately 2^(%.4Lf)\n",
               -log2p);
    }

    printf("  caveat: this ignores pivot-rank failures and QC structure;\n");
    printf("          it is a classical baseline, not an exact prediction\n");
    printf("          for qcsd_prange() as implemented.\n");
}

int main(int argc, char **argv)
{
    int w = 5, we = 5, key = 0, theory = 0;
    long maxiter = 2000000;
    n = 211;
    int pos = 0;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--key")) {
            key = 1;
        } else if (!strcmp(argv[i], "--theory")) {
            theory = 1;
        } else if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
            printf("usage: %s [n=211] [w=5] [we=5] [maxiter=2000000] [--key]\n", argv[0]);
            printf("       %s [n] [w] [we] --theory\n", argv[0]);
            printf("  --theory  print theory only, then exit without running the attack\n");
            return 0;
        } else if (argv[i][0] == '-') {
            fprintf(stderr, "unknown option: %s\n", argv[i]);
            return 1;
        } else {
            char *end = NULL;
            long v = strtol(argv[i], &end, 10);
            if (!end || *end != '\0') {
                fprintf(stderr, "invalid numeric argument: %s\n", argv[i]);
                return 1;
            }
            if (pos == 0) n = (int)v;
            else if (pos == 1) w = (int)v;
            else if (pos == 2) we = (int)v;
            else if (pos == 3) maxiter = v;
            else {
                fprintf(stderr, "too many positional arguments\n");
                return 1;
            }
            pos++;
        }
    }

    if (n < 2 || n > (theory ? MAX_THEORY_N : MAXN)) {
        fprintf(stderr, "n must be 2..%d%s\n",
                theory ? MAX_THEORY_N : MAXN,
                theory ? " in --theory mode" : " for attack mode");
        return 1;
    }
    if (w < 0 || w > n || we < 0 || we > n || maxiter < 1) {
        fprintf(stderr, "invalid w, we, or maxiter\n");
        return 1;
    }
    if (theory) {
        print_theory(n, w);
        return 0; /* 理論値だけを求める場合は乱数初期化・攻撃実測を行わない */
    }
    if (csprng_init() != 0) { perror("csprng_init"); return 1; }

    printf("n=%d w=%d we=%d  ord_n(2)=%d (n-1=%d)\n", n, w, we, ord2(n), n - 1);
    if (ord2(n) != n - 1)
        printf("  note: 2 is not primitive mod n -> X^n-1 has extra factors (ring splits)\n");
    printf("legit decoding needs  2w^2+we = %d  <= %d (rep-code radius)\n", 2 * w * w + we, (n - 1) / 2);

    uint8_t h[MAXN], x[MAXN], y[MAXN], s[MAXN], r1[MAXN], r2[MAXN], e[MAXN];
    uint8_t u[MAXN], v[MAXN], t[MAXN], t2[MAXN];
    for (int i = 0; i < n; i++) h[i] = (uint8_t)(csprng_u32_or_die() & 1);   /* 密な公開 h */
    randvec(x, w); randvec(y, w);
    cmul(h, y, t);
    for (int i = 0; i < n; i++) s[i] = x[i] ^ t[i];                          /* s = x + h*y */

    int m = (int)(csprng_u32_or_die() & 1);
    randvec(r1, w); randvec(r2, w); randvec(e, we);
    cmul(h, r2, t);
    for (int i = 0; i < n; i++) u[i] = r1[i] ^ t[i];                         /* u = r1 + h*r2 */
    cmul(s, r2, t);
    for (int i = 0; i < n; i++) v[i] = (uint8_t)m ^ t[i] ^ e[i];             /* v = mG + s*r2 + e */

    /* 正当な受信者 */
    cmul(u, y, t);
    for (int i = 0; i < n; i++) t2[i] = v[i] ^ t[i];
    printf("[legit]   residual weight=%d  m'=%d (m=%d) %s\n", wt(t2), majority(t2), m,
           majority(t2) == m ? "OK" : "FAIL");

    /* 攻撃 */
    uint8_t a[MAXN], b[MAXN];
    clock_t c0 = clock();
    long it = qcsd_prange(h, u, w, maxiter, a, b);
    double sec = (double)(clock() - c0) / CLOCKS_PER_SEC;
    if (it < 0) { printf("[attack]  no solution in %ld iterations\n", maxiter); return 2; }
    printf("[attack]  (r1,r2) found after %ld iterations, %.2fs, relation ok=%d, wt=(%d,%d)\n",
           it, sec, check_rel(h, a, b, u), wt(a), wt(b));
    printf("          expected iterations ~ 2^(2w)/0.29 = %.0f\n", (double)(1ULL << (2 * w)) / 0.29);

    cmul(s, b, t);                                  /* v + s*r2' = mG + e */
    for (int i = 0; i < n; i++) t2[i] = v[i] ^ t[i];
    int mm = majority(t2);
    for (int i = 0; i < n; i++) t2[i] ^= (uint8_t)mm;                        /* mG を引く -> e */
    printf("[attack]  recovered e: weight=%d (we=%d) equals true e=%d ; m=%d (m=%d) %s\n",
           wt(t2), we, !memcmp(t2, e, n), mm, m, mm == m ? "** BROKEN **" : "failed");

    if (key) {
        uint8_t xa[MAXN], ya[MAXN];
        c0 = clock();
        it = qcsd_prange(h, s, w, maxiter, xa, ya);
        sec = (double)(clock() - c0) / CLOCKS_PER_SEC;
        if (it < 0) printf("[key]     not found\n");
        else printf("[key]     (x,y) found after %ld iterations, %.2fs, relation ok=%d, equals secret=%d\n",
                    it, sec, check_rel(h, xa, ya, s),
                    !memcmp(xa, x, n) && !memcmp(ya, y, n));
    }
    csprng_close();
    return 0;
}
