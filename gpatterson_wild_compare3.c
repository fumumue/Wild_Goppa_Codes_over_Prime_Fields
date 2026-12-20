// Generalized Patterson と Wild Goppa の同一入力比較 (標数 3)
//
// 比較条件: 同じ g、同じ locator set L、同じ F_3 誤りベクトル e。
// g は既定で無平方 gcd(g,g')=1。既約性は要求しない。
// Wild は --wild-power 2 (s mod g^2 から g^3 へ持ち上げ) または
// --wild-power 3 (s mod g^3 を直接 EEA) を選択できる。
//
// Build: cc -O2 -std=gnu11 -Wall -Wextra gpatterson_wild_compare.c -lm -o gpatterson_wild_compare
// Usage: ./gpatterson_wild_compare [m t w trials mode] [--n N] [--wild-power 2|3]
//        [--gtype 0|1] [--sign -1|1] [--show N]
// mode=0: 全誤り値 1; mode=1: 全誤り値同一 (1 または 2);
// mode=2: 各誤り値を独立に 1 または 2 から選択。
// 最大設定: t=5000, w=5000, n<=20000。大きな t の実行時間・メモリは別途要測定。

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define PR 3
#define MAXM 10
#define MAXQ 59049 // 3^10 (m <= 10)
#define MAXT 5000  // t <= 5000
#define MAXD 15032 // 3*MAXT+32 (wild で g^3 の次数 3t=15000 を扱う)
#define MAXN 20000 // 必要な長さだけ F_q から台 L を選ぶ
#define MAXC 8

// ---------- F_q (q = 3^m), 元は 3 進 m 桁の整数 (多項式基底) ----------
static int Mm, Q, Q1;
static int pw3[MAXM + 2];
static int EXPT[2 * MAXQ], LOGT[MAXQ];
// 加算は「3進の下位 LM 桁」と「上位桁」に分けた小さな表 2 枚で行う。
// (Q x Q の全加算表は m=9 で約 775MB になってしまうため)
static int LM, LOWQ;
static unsigned short ADDLO[243][243], ADDHI[243][243], LOP[MAXQ], HIP[MAXQ];
static inline int ADDF(int a, int b) { return ADDLO[LOP[a]][LOP[b]] + ADDHI[HIP[a]][HIP[b]]; }
static int NEG[MAXQ], CUBE[MAXQ], CROOT[MAXQ];

static int dadd(int a, int b)
{
    int r = 0;
    for (int i = 0; i < Mm; i++)
        r += (((a / pw3[i]) % 3 + (b / pw3[i]) % 3) % 3) * pw3[i];
    return r;
}
static int dneg(int a)
{
    int r = 0;
    for (int i = 0; i < Mm; i++)
        r += ((3 - (a / pw3[i]) % 3) % 3) * pw3[i];
    return r;
}
static int dscale(int v, int c) { return c == 0 ? 0 : (c == 1 ? v : dadd(v, v)); }

static inline int mul(int a, int b) { return (a && b) ? EXPT[LOGT[a] + LOGT[b]] : 0; }
static inline int inv(int a) { return EXPT[Q1 - LOGT[a]]; }

static void init_field(int m)
{
    Mm = m;
    pw3[0] = 1;
    for (int i = 1; i < MAXM + 2; i++)
        pw3[i] = pw3[i - 1] * 3;
    Q = pw3[m];
    Q1 = Q - 1;
    // 原始多項式 x^m + Σ pc_i x^i を探す (x の位数が q-1)
    for (int pc = 1; pc < Q; pc++)
    {
        int negpc = dneg(pc), a = 1, ord = 0;
        do
        {
            int top = a / pw3[m - 1], sh = (a % pw3[m - 1]) * 3;
            a = dadd(sh, dscale(negpc, top));
            ord++;
        } while (a != 1 && ord < Q);
        if (a == 1 && ord == Q1)
        {
            a = 1;
            for (int k = 0; k < Q1; k++)
            {
                EXPT[k] = EXPT[k + Q1] = a;
                LOGT[a] = k;
                int top = a / pw3[m - 1], sh = (a % pw3[m - 1]) * 3;
                a = dadd(sh, dscale(negpc, top));
            }
            break;
        }
    }
    LM = (m + 1) / 2;
    LOWQ = pw3[LM];
    int HIQ = pw3[m - LM];
    for (int a = 0; a < LOWQ; a++)
        for (int b = 0; b < LOWQ; b++)
            ADDLO[a][b] = (unsigned short)dadd(a, b);
    for (int a = 0; a < HIQ; a++)
        for (int b = 0; b < HIQ; b++)
            ADDHI[a][b] = (unsigned short)dadd(a * LOWQ, b * LOWQ);
    for (int a = 0; a < Q; a++)
    {
        LOP[a] = (unsigned short)(a % LOWQ);
        HIP[a] = (unsigned short)(a / LOWQ);
        NEG[a] = dneg(a);
    }
    for (int a = 0; a < Q; a++)
    {
        CUBE[a] = mul(a, mul(a, a));
        CROOT[CUBE[a]] = a;
    }
}

// ---------- F_q[x] の多項式 (d = 次数, 零多項式は d = -1) ----------
typedef struct
{
    int d;
    unsigned short c[MAXD];
} poly;

static void ptrim(poly *a)
{
    while (a->d >= 0 && a->c[a->d] == 0)
        a->d--;
}
static poly pzero(void)
{
    poly r;
    memset(&r, 0, sizeof r);
    r.d = -1;
    return r;
}
static poly pconst(int v)
{
    poly r = pzero();
    if (v)
    {
        r.c[0] = v;
        r.d = 0;
    }
    return r;
}
static poly padd(poly a, poly b)
{
    poly r = pzero();
    int m = a.d > b.d ? a.d : b.d;
    for (int i = 0; i <= m; i++)
        r.c[i] = ADDF(i <= a.d ? a.c[i] : 0, i <= b.d ? b.c[i] : 0);
    r.d = m;
    ptrim(&r);
    return r;
}
static poly psub(poly a, poly b)
{
    poly r = pzero();
    int m = a.d > b.d ? a.d : b.d;
    for (int i = 0; i <= m; i++)
        r.c[i] = ADDF(i <= a.d ? a.c[i] : 0, NEG[i <= b.d ? b.c[i] : 0]);
    r.d = m;
    ptrim(&r);
    return r;
}
static poly pscale(poly a, int s)
{
    poly r = pzero();
    if (s == 0 || a.d < 0)
        return r;
    for (int i = 0; i <= a.d; i++)
        r.c[i] = mul(a.c[i], s);
    r.d = a.d;
    ptrim(&r);
    return r;
}
static poly pshift(poly a, int n)
{
    if (a.d < 0)
        return a;
    if (a.d + n >= MAXD)
    {
        fprintf(stderr, "pshift overflow\n");
        exit(1);
    }
    poly r = pzero();
    for (int i = 0; i <= a.d; i++)
        r.c[i + n] = a.c[i];
    r.d = a.d + n;
    return r;
}
static poly pmul(poly a, poly b)
{
    poly r = pzero();
    if (a.d < 0 || b.d < 0)
        return r;
    if (a.d + b.d >= MAXD)
    {
        fprintf(stderr, "pmul overflow\n");
        exit(1);
    }
    for (int i = 0; i <= a.d; i++)
    {
        if (!a.c[i])
            continue;
        for (int j = 0; j <= b.d; j++)
            r.c[i + j] = ADDF(r.c[i + j], mul(a.c[i], b.c[j]));
    }
    r.d = a.d + b.d;
    ptrim(&r);
    return r;
}
static void pdivmod(poly a, poly b, poly *q, poly *r)
{
    poly Q_ = pzero(), R = a;
    int ib = inv(b.c[b.d]);
    while (R.d >= b.d)
    {
        int c = mul(R.c[R.d], ib);
        int sh = R.d - b.d;
        Q_.c[sh] = c;
        if (Q_.d < sh)
            Q_.d = sh;
        for (int i = 0; i <= b.d; i++)
            R.c[i + sh] = ADDF(R.c[i + sh], NEG[mul(c, b.c[i])]);
        ptrim(&R);
    }
    ptrim(&Q_);
    *q = Q_;
    *r = R;
}
static poly pmod(poly a, poly g)
{
    poly q, r;
    pdivmod(a, g, &q, &r);
    return r;
}
static poly pmulmod(poly a, poly b, poly g) { return pmod(pmul(a, b), g); }
static int peval(poly a, int x)
{
    int r = 0;
    for (int i = a.d; i >= 0; i--)
        r = ADDF(mul(r, x), a.c[i]);
    return r;
}
static poly pgcd(poly a, poly b)
{
    while (b.d >= 0)
    {
        poly t = pmod(a, b);
        a = b;
        b = t;
    }
    return a;
}
// a の g を法とする逆元。gcd != 1 なら 0 を返す
static int pinvmod(poly a, poly g, poly *out)
{
    poly r0 = g, r1 = pmod(a, g), t0 = pzero(), t1 = pconst(1);
    while (r1.d >= 0)
    {
        poly q, r;
        pdivmod(r0, r1, &q, &r);
        poly t2 = psub(t0, pmul(q, t1));
        r0 = r1;
        r1 = r;
        t0 = t1;
        t1 = t2;
    }
    if (r0.d != 0)
        return 0;
    *out = pmod(pscale(t0, inv(r0.c[0])), g);
    return 1;
}

// ---------- f -> f^3 mod g (F_q 係数) ----------
// f = Σ c_i x^i なら f^3 = Σ c_i^3 x^(3i)。XP3[i] = x^(3i) mod g を表にしておけば O(t^2) で済む。
static unsigned short XP3[MAXT][MAXT];
static unsigned short XP3D[MAXT];
static void setup_xp3(poly g)
{
    int t = g.d;
    poly cur = pmod(pconst(1), g);
    for (int e = 0; e <= 3 * (t - 1); e++)
    {
        if (e % 3 == 0)
        {
            int ix = e / 3;
            XP3D[ix] = (unsigned short)(cur.d + 1);
            for (int j = 0; j <= cur.d; j++) XP3[ix][j] = cur.c[j];
        }
        cur = pmod(pshift(cur, 1), g);
    }
}
static poly cube_mod(poly f)
{
    poly r = pzero();
    for (int i = 0; i <= f.d; i++)
    {
        int cb = CUBE[f.c[i]];
        if (!cb)
            continue;
        int xd = (int)XP3D[i] - 1;
        for (int j = 0; j <= xd; j++)
            r.c[j] = ADDF(r.c[j], mul(XP3[i][j], cb));
        if (xd > r.d)
            r.d = xd;
    }
    ptrim(&r);
    return r;
}
static poly frob_q(poly h) // h -> h^q = h^(3^m)
{
    for (int k = 0; k < Mm; k++)
        h = cube_mod(h);
    return h;
}

// Ben-Or の既約性判定: 1 <= i <= t/2 で gcd(g, x^(q^i) - x) = 1
static int is_irreducible(poly g)
{
    int t = g.d;
    setup_xp3(g);
    poly x = pmod(pshift(pconst(1), 1), g), h = x;
    for (int i = 1; i <= t / 2; i++)
    {
        h = frob_q(h);
        poly gg = pgcd(g, psub(h, x));
        if (gg.d > 0)
            return 0;
    }
    return 1;
}

// ---------- 3 乗根 mod g (g は無平方でよい) ----------
// r = x^(1/3) mod g を求める。r = Σ r_i x^i とすると r^3 = Σ r_i^3 x^(3i) = Σ u_i XP3[i] (u_i = r_i^3)。
// u_i に関しては F_q 線形なので、 Σ u_i XP3[i] = x を t x t の連立方程式として解き、r_i = u_i^(1/3) とする。
// 解けること (行列が正則) は f -> f^3 が全単射、つまり g が無平方であることと同値。
// (既約 g 専用の「x^(3^(mt-1))」を求める方法は、g が既約でないと Frobenius の位数が分からず使えない)
static poly rp[3];
static poly G;
static int tdeg;
static unsigned short GM[MAXT][MAXT + 1];

static int solve_cuberoot_x(poly g, poly *out)
{
    int t = g.d;
    for (int j = 0; j < t; j++)
    {
        for (int i = 0; i < t; i++)
            GM[j][i] = (j < XP3D[i]) ? XP3[i][j] : 0;
        GM[j][t] = (j == 1) ? 1 : 0;
    }
    for (int col = 0; col < t; col++)
    {
        int p = -1;
        for (int j = col; j < t; j++)
            if (GM[j][col])
            {
                p = j;
                break;
            }
        if (p < 0)
            return 0;
        if (p != col)
            for (int k = 0; k <= t; k++)
            {
                unsigned short tmp = GM[p][k];
                GM[p][k] = GM[col][k];
                GM[col][k] = tmp;
            }
        int iv = inv(GM[col][col]);
        for (int k = col; k <= t; k++)
            GM[col][k] = (unsigned short)mul(GM[col][k], iv);
        for (int j = 0; j < t; j++)
        {
            if (j == col || !GM[j][col])
                continue;
            int f = NEG[GM[j][col]];
            for (int k = col; k <= t; k++)
                GM[j][k] = (unsigned short)ADDF(GM[j][k], mul(f, GM[col][k]));
        }
    }
    poly r = pzero();
    for (int i = 0; i < t; i++)
        r.c[i] = CROOT[GM[i][t]];
    r.d = t - 1;
    ptrim(&r);
    *out = r;
    return 1;
}

static void setup_root(poly g)
{
    G = g;
    tdeg = g.d;
    setup_xp3(g);
    poly r;
    if (!solve_cuberoot_x(g, &r))
    {
        fprintf(stderr, "x の 3 乗根が存在しない: g が無平方ではありません\n");
        exit(1);
    }
    poly chk = psub(cube_mod(r), pmod(pshift(pconst(1), 1), g)); // r^3 = x の検算
    if (chk.d >= 0)
    {
        fprintf(stderr, "3 乗根の検算に失敗\n");
        exit(1);
    }
    rp[0] = pconst(1);
    rp[1] = r;
    rp[2] = pmulmod(r, r, g);
}
// z (次数 < t) = Σ_k x^k z_k(x)^3 と分解し、z^(1/3) = Σ r^k z_k mod g
static poly proot(poly z)
{
    poly res = pzero();
    for (int k = 0; k < PR; k++)
    {
        poly zk = pzero();
        for (int i = 0; 3 * i + k <= z.d; i++)
        {
            zk.c[i] = CROOT[z.c[3 * i + k]];
            zk.d = i;
        }
        ptrim(&zk);
        res = padd(res, pmulmod(rp[k], zk, G));
    }
    return res;
}

// ---------- 符号 ----------
static int n;
static int NREQ = -1; // 実際に使う台の長さ。-1 なら min(q, MAXN)
static int Ls[MAXN];
static poly SYN; // シンドロームの法 (通常: g, wild: g^2)

static void setup_code(poly g)
{
    n = 0;
    int limit = (NREQ > 0 && NREQ < Q) ? NREQ : (Q < MAXN ? Q : MAXN);
    for (int a = 0; a < Q && n < limit; a++)
        if (peval(g, a) != 0) // g(L_i) != 0 の点だけを台に採用
            Ls[n++] = a;
}
// 1/(x-a) mod SYN = -(SYN(x)-SYN(a))/(x-a) / SYN(a)
static poly inv_lin(int a)
{
    int T = SYN.d;
    poly q = pzero();
    q.c[T - 1] = SYN.c[T];
    for (int j = T - 1; j >= 1; j--)
        q.c[j - 1] = ADDF(SYN.c[j], mul(a, q.c[j]));
    q.d = T - 1;
    ptrim(&q);
    return pscale(q, NEG[inv(peval(SYN, a))]);
}
// s_e(x) = Σ e_i/(x-L_i) mod SYN   (e_i は F_3 = {0,1,2} の元)。これが Niederreiter の暗号文 H e に当たる
static poly syndrome(const int *e)
{
    poly s = pzero();
    for (int i = 0; i < n; i++)
        if (e[i])
            s = padd(s, pscale(inv_lin(Ls[i]), e[i]));
    return s;
}


// GF(3) 上に展開した検査行列 H の正確なランクを計算する。
// 各列 i は 1/(x-L_i) mod modulus の係数 (GF(3^m)) を
// 3進基底へ展開する。Γ(L,g) では modulus=g、wild では modulus=g^2。
static int check_code_rate_qary(poly modulus, const char *label)
{
    const int rows = modulus.d;
    const int cols = n;
    if (rows <= 0 || cols <= 0) {
        printf("RATE %s: invalid matrix dimensions (%d x %d)\n", label, rows, cols);
        return 0;
    }
    if ((uint64_t)rows * (uint64_t)cols > 180000000ULL) {
        printf("RATE %s: skipped (matrix too large: %d x %d)\n", label, rows, cols);
        return 0;
    }
    int *A = (int *)calloc((size_t)rows * cols, sizeof(int));
    if (!A) {
        printf("RATE %s: skipped (allocation failed for %d x %d)\n", label, rows, cols);
        return 0;
    }
    SYN = modulus;
    for (int col = 0; col < cols; col++) {
        poly v = inv_lin(Ls[col]);
        for (int j = 0; j <= v.d; j++)
            A[(size_t)j * cols + col] = v.c[j];
    }
    int rank = 0;
    for (int col = 0; col < cols && rank < rows; col++) {
        int pivot = rank;
        while (pivot < rows && A[(size_t)pivot * cols + col] == 0) pivot++;
        if (pivot == rows) continue;
        if (pivot != rank) {
            int *ra = A + (size_t)rank * cols;
            int *rb = A + (size_t)pivot * cols;
            for (int j = col; j < cols; j++) { int z=ra[j]; ra[j]=rb[j]; rb[j]=z; }
        }
        int *pr = A + (size_t)rank * cols;
        int pinv = inv(pr[col]);
        for (int j = col; j < cols; j++) pr[j] = mul(pr[j], pinv);
        for (int r = rank + 1; r < rows; r++) {
            int *rr = A + (size_t)r * cols;
            int f = rr[col];
            if (!f) continue;
            for (int j = col + 1; j < cols; j++)
                rr[j] = ADDF(rr[j], NEG[mul(f, pr[j])]);
            rr[col] = 0;
        }
        rank++;
    }
    int k = cols - rank;
    printf("RATE %-10s H=%d x %d rank_GF(%d^%d)=%d  k=%d  R=%.9f (%.6f%%)\n",
           label, rows, cols, PR, Mm, rank, k, (double)k / cols, 100.0 * (double)k / cols);
    free(A);
    return 1;
}

static int check_code_rate(poly modulus, const char *label)
{
    const int rows = Mm * modulus.d;
    const int cols = n;
    if (rows <= 0 || cols <= 0) {
        printf("RATE %s: invalid matrix dimensions (%d x %d)\n", label, rows, cols);
        return 0;
    }
    if ((uint64_t)rows * (uint64_t)cols > 180000000ULL) {
        printf("RATE %s: skipped (matrix too large: %d x %d)\n", label, rows, cols);
        return 0;
    }
    uint8_t *A = (uint8_t *)calloc((size_t)rows * cols, 1);
    if (!A) {
        printf("RATE %s: skipped (allocation failed for %d x %d)\n", label, rows, cols);
        return 0;
    }
    SYN = modulus;
    for (int col = 0; col < cols; col++) {
        poly v = inv_lin(Ls[col]);
        for (int j = 0; j <= v.d; j++) {
            int a = v.c[j];
            for (int b = 0; b < Mm; b++) {
                A[(size_t)(j * Mm + b) * cols + col] = (uint8_t)(a % 3);
                a /= 3;
            }
        }
    }
    int rank = 0;
    for (int col = 0; col < cols && rank < rows; col++) {
        int pivot = rank;
        while (pivot < rows && A[(size_t)pivot * cols + col] == 0) pivot++;
        if (pivot == rows) continue;
        if (pivot != rank) {
            uint8_t *ra = A + (size_t)rank * cols;
            uint8_t *rb = A + (size_t)pivot * cols;
            for (int j = col; j < cols; j++) { uint8_t z=ra[j]; ra[j]=rb[j]; rb[j]=z; }
        }
        uint8_t *pr = A + (size_t)rank * cols;
        if (pr[col] == 2)
            for (int j = col; j < cols; j++) pr[j] = (uint8_t)((2 * pr[j]) % 3);
        for (int r = rank + 1; r < rows; r++) {
            uint8_t *rr = A + (size_t)r * cols;
            int f = rr[col];
            if (!f) continue;
            if (f == 1) {
                for (int j = col + 1; j < cols; j++) {
                    int z = rr[j] - pr[j];
                    rr[j] = (uint8_t)(z < 0 ? z + 3 : z);
                }
            } else {
                for (int j = col + 1; j < cols; j++) {
                    int z = rr[j] + pr[j];
                    rr[j] = (uint8_t)(z >= 3 ? z - 3 : z);
                }
            }
            rr[col] = 0;
        }
        rank++;
    }
    int k = cols - rank;
    printf("RATE %-10s H=%d x %d rank_GF(3)=%d  k=%d  R=%.9f (%.6f%%)\n",
           label, rows, cols, rank, k, (double)k / cols, 100.0 * (double)k / cols);
    free(A);
    return 1;
}

// ---------- 弱 Popov 形式 (Mulders-Storjohann, 列ごとの重み付き次数) ----------
#define KMAX 3
static poly M[KMAX][KMAX];

static void pivot(poly *row, int C, const int *w, int *I, int *D)
{
    *I = -1;
    *D = -1000000;
    for (int j = 0; j < C; j++)
        if (row[j].d >= 0)
        {
            int dd = row[j].d + w[j];
            if (dd >= *D)
            {
                *D = dd;
                *I = j;
            }
        }
}
static void weak_popov(int R, int C, const int *w, int *I, int *D)
{
    for (;;)
    {
        for (int r = 0; r < R; r++)
            pivot(M[r], C, w, &I[r], &D[r]);
        int found = 0;
        for (int k = 0; k < R && !found; k++)
        {
            if (I[k] < 0)
                continue;
            for (int l = 0; l < R; l++)
            {
                if (l == k || I[l] != I[k] || D[l] < D[k])
                    continue;
                int c = mul(M[l][I[l]].c[M[l][I[l]].d], inv(M[k][I[k]].c[M[k][I[k]].d]));
                int e = D[l] - D[k];
                for (int j = 0; j < C; j++)
                    M[l][j] = psub(M[l][j], pscale(pshift(M[k][j], e), c));
                found = 1;
                break;
            }
        }
        if (!found)
            break;
    }
}

// ---------- 復号 (Algorithm 1) ----------
// 格子の行 r から σ(x) = Σ_j x^j a_j(x)^3 を作る。a_j の係数も 3 乗する (F_q 上の Frobenius)
static poly build_sigma(int r, int C, int t)
{
    poly sg = pzero();
    for (int j = 0; j < C; j++)
        for (int i = 0; i <= M[r][j].d; i++)
        {
            int idx = i * PR + j;
            if (idx >= MAXD)
                return pzero();
            sg.c[idx] = ADDF(sg.c[idx], CUBE[M[r][j].c[i]]);
        }
    sg.d = MAXD - 1;
    ptrim(&sg);
    (void)t;
    return sg;
}

// σ の根と重複度から e_i = φ μ_i を作り、シンドロームが一致すれば候補に加える
static void try_sigma(poly sg, int phi, poly s, int cand[][MAXN], int maxc, int *found)
{
    if (sg.d < 0)
        return;
    int e[MAXN], total = 0;
    for (int i = 0; i < n; i++)
    {
        e[i] = 0;
        if (peval(sg, Ls[i]) != 0)
            continue;
        poly cur = sg;
        int mu = 0;
        while (cur.d > 0 && peval(cur, Ls[i]) == 0)
        {
            poly q = pzero();
            q.c[cur.d - 1] = cur.c[cur.d];
            for (int j = cur.d - 1; j >= 1; j--)
                q.c[j - 1] = ADDF(cur.c[j], mul(Ls[i], q.c[j]));
            q.d = cur.d - 1;
            cur = q;
            mu++;
        }
        if (mu >= PR || mu == 0)
            return;
        e[i] = (phi * mu) % PR;
        total += mu;
    }
    if (total != sg.d)
        return; // 根がすべて台の中にあるわけではない
    poly df = psub(syndrome(e), s);
    if (df.d >= 0)
        return;
    for (int c = 0; c < *found; c++)
        if (memcmp(cand[c], e, sizeof(int) * n) == 0)
            return;
    if (*found < maxc)
    {
        memcpy(cand[*found], e, sizeof(int) * n);
        (*found)++;
    }
}

// σ0 + c σ1 (c in F_q^*) の候補を、必要条件で絞ってから try_sigma に渡す。
// σ_c が L 内に根を持つ点 i は σ0(L_i) = -c σ1(L_i)、すなわち c = -σ0(L_i)/σ1(L_i) の点。
// 重複度は高々 2 なので、正しい σ_c は異なる根を ceil(deg/2) 個以上 L 内に持たねばならない。
// (全 c を総当たりすると m=9 で約 2 万通り x n 点の評価になり重すぎる)
static int VOTE[MAXQ];
static void try_combinations(poly s0, poly s1, int phi, poly s, int cand[][MAXN], int maxc, int *found)
{
    if (s0.d < 0 || s1.d < 0)
        return;
    memset(VOTE, 0, sizeof(int) * Q);
    int common = 0;
    for (int i = 0; i < n; i++)
    {
        int v0 = peval(s0, Ls[i]), v1 = peval(s1, Ls[i]);
        if (!v0 && !v1)
            common++;
        else if (v0 && v1)
            VOTE[NEG[mul(v0, inv(v1))]]++;
    }
    for (int c = 1; c < Q; c++)
    {
        if (VOTE[c] == 0 && common == 0)
            continue;
        poly sc = padd(s0, pscale(s1, c));
        if (sc.d < 0 || VOTE[c] + common < (sc.d + 1) / 2)
            continue;
        try_sigma(sc, phi, s, cand, maxc, found);
    }
}

static int SIGN = -1; // v_k^3 = x^k + SIGN*φ k x^(k-1)/s  (導出では -1)

// 戻り値: 候補数 (>=0)、s が可逆でなければ -1
static int decode(poly g, poly s, int phimin, int phimax, int cand[][MAXN], int maxc)
{
    int t = g.d, found = 0;
    poly sinv;
    if (!pinvmod(s, g, &sinv))
        return -1;

    int K = (PR - 1 < t) ? PR - 1 : t;
    int R = K + 1, C = K + 1;
    int b[KMAX], w[KMAX], I[KMAX], D[KMAX];
    for (int j = 0; j < C; j++)
        b[j] = (t - j) / PR;
    int B = b[0];
    for (int j = 0; j < C; j++)
        w[j] = B - b[j];

    for (int phi = phimin; phi <= phimax; phi++)
    {
        for (int r = 0; r < R; r++)
            for (int j = 0; j < C; j++)
                M[r][j] = pzero();
        M[0][0] = g;
        for (int k = 1; k <= K; k++)
        {
            poly xk = pmod(pshift(pconst(1), k), g);
            poly xk1 = pmod(pshift(pconst(1), k - 1), g);
            poly term = pscale(pmulmod(xk1, sinv, g), (phi * k) % PR);
            poly u = (SIGN < 0) ? psub(xk, term) : padd(xk, term);
            M[k][0] = psub(pzero(), proot(u));
            M[k][k] = pconst(1);
        }
        weak_popov(R, C, w, I, D);

        int rows[KMAX], nr = 0;
        for (int r = 0; r < R; r++)
            if (I[r] >= 0 && D[r] <= B)
                rows[nr++] = r;
        poly sigs[KMAX];
        for (int q = 0; q < nr; q++)
        {
            sigs[q] = build_sigma(rows[q], C, t);
            try_sigma(sigs[q], phi, s, cand, maxc, &found);
        }
        if (nr == 2) // 正解が 2 行の一次結合のことがあるので、F_q 倍の組み合わせも試す
            try_combinations(sigs[0], sigs[1], phi, s, cand, maxc, &found);
    }
    return found;
}

// ---------- wild Goppa  Γ(L,g^2) = Γ(L,g^3)  (p = 3) ----------
// 符号は Γ(L,g^2) だが、g^3 を Goppa 多項式とみなした alternant 復号で ⌊3t/2⌋ 個まで (誤りの値は任意) 訂正できる。
// 最小距離は 3t+1 以上なので、w <= ⌊3t/2⌋ なら一意に復号できる。
// ただし Niederreiter 型では暗号文は g^2 を法とするシンドローム s2 しか持たない。
// s2 から g^3 を法とするシンドローム s3 を作る式:
//   R(x) = Σ e_i/(x-L_i) (e_i ∈ F_3) は R'' = -R^3 を満たす (標数 3 で (x-a)^(-1) の 2 階微分は 2(x-a)^(-3)、R^3 = Σ e_i (x-a_i)^(-3))。
//   F_q[x]/g^3 では d/dx が定義できる ((g^3 h)' = g^3 h') ので、R3 = s2 + g^2 u と置いて mod g で比べると
//   g'^2 u = s2^3 + s2''  (mod g)   =>   u = (s2^3 + s2'') / g'^2 mod g,   s3 = s2 + g^2 u。 (g が無平方なら g' は g を法として可逆)
static poly pderiv(poly a)
{
    poly r = pzero();
    for (int i = 1; i <= a.d; i++)
        r.c[i - 1] = mul(a.c[i], i % PR);
    if (a.d >= 1)
        r.d = a.d - 1;
    ptrim(&r);
    return r;
}
// 戻り値 0: g' が g を法として可逆でない (g が無平方でない)
static int wild_lift(poly g, poly s2, poly *s3)
{
    poly gd = pderiv(g), ginv;
    if (!pinvmod(pmulmod(gd, gd, g), g, &ginv))
        return 0;
    poly cu = cube_mod(pmod(s2, g)); // XP3 は g 用に setup_xp3 済みであること
    poly d2 = pderiv(pderiv(s2));
    poly u = pmulmod(padd(cu, pmod(d2, g)), ginv, g);
    *s3 = padd(s2, pmul(pmul(g, g), u));
    return 1;
}
// 戻り値: 候補数 (0 または 1)、g が無平方でなければ -1
static int decode_wild(poly g, poly s2, int cand[][MAXN], int maxc)
{
    poly s3;
    if (!wild_lift(g, s2, &s3))
        return -1;
    int e[MAXN];
    memset(e, 0, sizeof(int) * n);
    if (s3.d < 0) // シンドローム 0 => 誤りなし
    {
        memcpy(cand[0], e, sizeof(int) * n);
        return maxc > 0 ? 1 : 0;
    }
    poly G3 = pmul(pmul(g, g), g);
    int D3 = G3.d;
    // 鍵方程式 σ s3 = ω (mod g^3), deg ω < D3/2: 拡張ユークリッド
    poly r0 = G3, r1 = s3, t0 = pzero(), t1 = pconst(1);
    while (r1.d >= 0 && 2 * r1.d >= D3)
    {
        poly q, r;
        pdivmod(r0, r1, &q, &r);
        poly t2 = psub(t0, pmul(q, t1));
        r0 = r1;
        r1 = r;
        t0 = t1;
        t1 = t2;
    }
    if (t1.d < 1 || 2 * t1.d > D3)
        return 0;
    int lci = inv(t1.c[t1.d]);
    poly sh = pscale(t1, lci), oh = pscale(r1, lci), sd = pderiv(sh);
    int nroot = 0;
    for (int i = 0; i < n; i++)
    {
        if (peval(sh, Ls[i]) != 0)
            continue;
        int dv = peval(sd, Ls[i]);
        if (!dv)
            return 0;
        int ev = mul(peval(oh, Ls[i]), inv(dv)); // Forney: e_i = ω(L_i)/σ'(L_i)
        if (ev != 1 && ev != 2)
            return 0;
        e[i] = ev;
        nroot++;
    }
    if (nroot != sh.d)
        return 0; // 根がすべて台の中の単根というわけではない
    if (psub(syndrome(e), s2).d >= 0)
        return 0;
    if (maxc > 0)
    {
        memcpy(cand[0], e, sizeof(int) * n);
        return 1;
    }
    return 0;
}

// g^3 を最初から法として受け取る Wild 復号。
// --wild-power 3 の場合に使用し、s3 = sum e_i/(x-L_i) mod g^3 を直接 EEA に入れる。
static int decode_wild_g3(poly g, poly s3, int cand[][MAXN], int maxc)
{
    poly g2 = pmul(g, g), g3 = pmul(g2, g);
    int D3 = g3.d;
    int e[MAXN];
    memset(e, 0, sizeof(int) * n);
    if (s3.d < 0) {
        if (maxc > 0) { memcpy(cand[0], e, sizeof(int) * n); return 1; }
        return 0;
    }
    poly r0 = g3, r1 = s3, t0 = pzero(), t1 = pconst(1);
    while (r1.d >= 0 && 2 * r1.d >= D3) {
        poly q, r;
        pdivmod(r0, r1, &q, &r);
        poly t2 = psub(t0, pmul(q, t1));
        r0 = r1; r1 = r; t0 = t1; t1 = t2;
    }
    if (t1.d < 1 || 2 * t1.d > D3) return 0;
    int lci = inv(t1.c[t1.d]);
    poly sigma = pscale(t1, lci), omega = pscale(r1, lci);
    poly dsigma = pderiv(sigma);
    int nroot = 0;
    for (int i = 0; i < n; i++) {
        if (peval(sigma, Ls[i]) != 0) continue;
        int dv = peval(dsigma, Ls[i]);
        if (!dv) return 0;
        int ev = mul(peval(omega, Ls[i]), inv(dv));
        if (ev != 1 && ev != 2) return 0;
        e[i] = ev; nroot++;
    }
    if (nroot != sigma.d) return 0;
    if (psub(syndrome(e), s3).d >= 0) return 0;
    if (maxc > 0) { memcpy(cand[0], e, sizeof(int) * n); return 1; }
    return 0;
}

// ---------- 表示 ----------
static void print_errvec(const int *e, const char *title)
{
    int wt = 0;
    for (int i = 0; i < n; i++)
        if (e[i])
            wt++;
    printf("  %s (重み %d / 長さ %d)  形式: 位置i(L_iのコード)=値\n", title, wt, n);
    int c = 0;
    for (int i = 0; i < n; i++)
        if (e[i])
        {
            if (c % 6 == 0)
                printf("   ");
            printf(" %d(%d)=%d", i, Ls[i], e[i]);
            if (++c % 6 == 0)
                putchar('\n');
        }
    if (c % 6)
        putchar('\n');
}

// ---------- テスト ----------
// gtype 0: 無平方 (gcd(g, g') = 1)  1: 既約 (Ben-Or)
static poly random_g(int t, int gtype)
{
    for (;;)
    {
        poly g = pzero();
        for (int i = 0; i < t; i++)
            g.c[i] = rand() % Q;
        g.c[t] = 1;
        g.d = t;
        if (g.c[0] == 0)
            continue;
        if (gtype == 1)
        {
            if (is_irreducible(g))
                return g;
            continue;
        }
        poly dg = pzero(); // 形式微分 g' (標数 3 なので 3 の倍数次の項は消える)
        for (int i = 1; i <= t; i++)
            dg.c[i - 1] = mul(g.c[i], i % PR);
        dg.d = t - 1;
        ptrim(&dg);
        if (dg.d >= 0 && pgcd(g, dg).d == 0)
            return g;
    }
}

int main(int argc, char **argv)
{
    int m = 3, t = 8, w = 6, trials = 1, mode = 1;
    int nreq = -1, wild_power = 2, gtype = 0, show = 0, rate_check = 0;
    int expand_qary = 0;
    int have_m=0, have_t=0, have_w=0, have_trials=0, have_mode=0;
    for (int i=1; i<argc; i++) {
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
            printf("usage: %s [m t w trials mode] [--n N] [--wild-power 2|3] [--gtype 0|1] [--sign -1|1] [--show N] [--rate-check] [--expand qary|ternary]\n", argv[0]);
            printf("  m=1..%d, t=3..%d, w=0..min(5000,n)\n", MAXM, MAXT);
            printf("  mode 0: all error values 1; 1: one common unknown value in F3; 2: independent values 1 or 2\n");
            printf("  --n N          locator count (default min(3^m,%d))\n", MAXN);
            printf("  --wild-power 2 use s mod g^2 then lift to g^3; 3 use direct syndrome mod g^3\n");
            printf("  --gtype 0      random squarefree g (default); 1 irreducible g (slow)\n");
            printf("  --sign +/-1   Patterson sign convention (default -1)\n");
            printf("  --show N       print details for first N trials\n");
            printf("  --rate-check   compute exact parity-check rank and code rate (first trial)\n");
            printf("  --expand qary  rank H over GF(3^m), with t or 2t rows\n");
            printf("  --expand ternary (default) expand each GF(3^m) row into m GF(3) rows\n");
            return 0;
        } else if (!strcmp(argv[i], "--n") && i+1<argc) nreq=atoi(argv[++i]);
        else if (!strcmp(argv[i], "--wild-power") && i+1<argc) wild_power=atoi(argv[++i]);
        else if (!strcmp(argv[i], "--gtype") && i+1<argc) gtype=atoi(argv[++i]);
        else if (!strcmp(argv[i], "--sign") && i+1<argc) SIGN=atoi(argv[++i]);
        else if (!strcmp(argv[i], "--show") && i+1<argc) show=atoi(argv[++i]);
        else if (!strcmp(argv[i], "--rate-check")) rate_check=1;
        else if (!strcmp(argv[i], "--expand") && i+1<argc) {
            const char *v=argv[++i];
            if (!strcmp(v,"qary")) expand_qary=1;
            else if (!strcmp(v,"ternary")) expand_qary=0;
            else {fprintf(stderr,"--expand must be qary or ternary\n");return 1;}
        }
        else if (argv[i][0]=='-') { fprintf(stderr,"unknown option: %s\n",argv[i]); return 1; }
        else {
            int v=atoi(argv[i]);
            if (!have_m) {m=v;have_m=1;}
            else if (!have_t) {t=v;have_t=1;}
            else if (!have_w) {w=v;have_w=1;}
            else if (!have_trials) {trials=v;have_trials=1;}
            else if (!have_mode) {mode=v;have_mode=1;}
            else {fprintf(stderr,"too many positional arguments: %s\n",argv[i]);return 1;}
        }
    }
    if (m<1 || m>MAXM || t<3 || t>MAXT || w<0 || w>5000 || trials<1 || mode<0 || mode>2 ||
        (wild_power!=2 && wild_power!=3) || (gtype!=0 && gtype!=1) || (SIGN!=-1 && SIGN!=1)) {
        fprintf(stderr,"invalid parameters; use --help\n"); return 1;
    }
    if (nreq==0 || nreq==1 || nreq>MAXN) {fprintf(stderr,"--n must be 2..%d\n",MAXN);return 1;}
    clock_t t0=clock();
    init_field(m);
    NREQ=(nreq<0)?(Q<MAXN?Q:MAXN):nreq;
    if (NREQ>Q) {fprintf(stderr,"n=%d exceeds q=%d\n",NREQ,Q);return 1;}
    srand(12345);
    static int candP[MAXC][MAXN], candW[MAXC][MAXN], e[MAXN];
    int p_ok=0,p_fail=0,p_noninv=0,w_ok=0,w_fail=0,w_noninv=0;
    printf("COMPARE: GF(3^%d), q=%d, n=%d, deg(g)=%d, w=%d, mode=%d, wild-power=%d\n",m,Q,NREQ,t,w,mode,wild_power);
    printf("g: %s; same g, same locator set L, same ternary error vector e\n",gtype?"irreducible":"squarefree (gcd(g,g')=1)");
    printf("ordinary: generalized Patterson over Gamma(L,g); wild: Gamma(L,g^2)=Gamma(L,g^3), %s\n",wild_power==2?"s mod g^2 lifted to g^3":"direct syndrome modulo g^3");
    for (int tr=0; tr<trials; tr++) {
        poly g=random_g(t,gtype);
        setup_code(g);
        if (rate_check && tr == 0) {
            poly g2 = pmul(g, g);
            if (expand_qary) {
                printf("EXPANSION: Q-ary (rank over GF(3^%d)); syndrome itself is computed directly, no matrix needed\n", m);
                check_code_rate_qary(g, "Patterson");
                check_code_rate_qary(g2, "Wild-g^2");
            } else {
                printf("EXPANSION: ternary (rank over GF(3)); syndrome itself is computed directly, no matrix needed\n");
                check_code_rate(g, "Patterson");
                check_code_rate(g2, "Wild-g^2");
            }
        }
        if (w>n) {fprintf(stderr,"w=%d exceeds n=%d\n",w,n);return 1;}
        memset(e,0,sizeof(int)*n);
        int cnt=0, common=1+rand()%(PR-1);
        if (mode==0) common=1;
        while (cnt<w) {
            int ix=rand()%n; if(e[ix]) continue;
            e[ix]=(mode==2)?1+rand()%(PR-1):common; cnt++;
        }
        // Ordinary generalized Patterson: syndrome modulo g.
        SYN=g;
        setup_root(g);
        poly sP=syndrome(e);
        int fp=decode(g,sP,1,(mode==0)?1:PR-1,candP,MAXC);
        int phit=0;
        if(fp>=0) for(int c=0;c<fp;c++) if(!memcmp(candP[c],e,sizeof(int)*n)) phit=1;
        if(fp<0) p_noninv++; else if(phit) p_ok++; else p_fail++;

        // Wild: identical e and L, only syndrome modulus differs.
        setup_xp3(g);
        if(wild_power==2) SYN=pmul(g,g);
        else SYN=pmul(pmul(g,g),g);
        poly sW=syndrome(e);
        int fw=(wild_power==2)?decode_wild(g,sW,candW,MAXC):decode_wild_g3(g,sW,candW,MAXC);
        int whit=0;
        if(fw>=0) for(int c=0;c<fw;c++) if(!memcmp(candW[c],e,sizeof(int)*n)) whit=1;
        if(fw<0) w_noninv++; else if(whit) w_ok++; else w_fail++;

        if(tr<show) {
            printf("trial %d/%d: Patterson=%s (candidates=%d), Wild-g^%d=%s (candidates=%d)\n",
                tr+1,trials,fp<0?"non-invertible":(phit?"PASS":"FAIL"),fp,wild_power,fw<0?"non-invertible":(whit?"PASS":"FAIL"),fw);
            print_errvec(e,"shared error vector e");
        } else {
            printf("trial %d/%d: Patterson=%s, Wild-g^%d=%s\n",tr+1,trials,
                fp<0?"non-invertible":(phit?"PASS":"FAIL"),wild_power,fw<0?"non-invertible":(whit?"PASS":"FAIL"));
        }
    }
    double sec=(double)(clock()-t0)/CLOCKS_PER_SEC;
    printf("\nRESULT (%d trials)\n",trials);
    printf("Generalized Patterson: recovered=%d failed=%d non-invertible=%d\n",p_ok,p_fail,p_noninv);
    printf("Wild (g^%d path):       recovered=%d failed=%d non-invertible=%d\n",wild_power,w_ok,w_fail,w_noninv);
    printf("Wild algebraic radius candidate: floor(3t/2)=%d (actual success is measured, not assumed)\n",3*t/2);
    printf("elapsed: %.2f sec\n",sec);
    return 0;
}
