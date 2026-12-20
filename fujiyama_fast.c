// 一般化 Patterson 復号 (Barreto-Misoczki-Lindner, arXiv:1103.3296)
// 任意の素数 p の拡大体 F_{p^m} (q=p^m <= 60000) 上の Goppa 符号 Γ(L,g) (部分体
// F_p 上の符号) 自己完結版: gcc -O2 -o gpatterson gpatterson_pm.c
//
// 使い方: ./gpatterson m t w trials mode [sign [gtype [code [show]]]] [--p P]
// [--n N] [--rate R]
//   --p P (既定 3): 標数。素数なら何でもよい (p^m <= 60000, 台 L の長さ n <=
//   60000) t <= 1000。--rate は wild (code=1) の次元下界 n-(p-1)mt から t
//   を自動設定 code 0: Γ(L,g) を一般化 Patterson で復号 (既定)   1: wild
//   Γ(L,g^(p-1))=Γ(L,g^p) を g^p の alternant 復号で ⌊pt/2⌋ 個まで 巡回畳み込み
//   F_p[x]/(x^N-1) の次数 N は「符号長 n
//   より小さい最大の素数」を自動で選んで表示する show: 最初の show
//   回の試行について、シンドローム s (暗号文)・誤りベクトル
//   e・復号できた誤りベクトルを表示 (Niederreiter 風) gtype 0: g
//   は無平方な乱択多項式 (既定。生成が速い)   1: g は既約 (Ben-Or の判定。遅い)
//   mode 0: 誤りの大きさは全部 1 (φ=1 だけ試す)
//   mode 1: 誤りの大きさは全部同じ値 a ∈ {1,2} (a は未知。φ=1,2 を試す)
//   mode 2: 誤りの大きさはばらばら (φ=1,2 を試す)
//
// 符号: Γ(L,g) = { c in F_3^n | Σ c_i/(x-L_i) = 0 mod g }, L = F_q (g
// は既約なので n = q) 鍵方程式: φ σ' = σ s_e (mod g),  σ_φ = Π (x-L_i)^(e_i/φ)
//
// 大きなパラメータ (m=9, t=256 まで) のための変更点:
//  (A) ADD[q][q] 表をやめ、下位/上位桁に分けた小さな表 2 枚で加算 (q=19683
//  でも数百 KB)。 (B) f^3 mod g を表 XP3[i]=x^(3i) mod g で O(t^2) に
//  (既約性判定・3 乗根の事前計算に使用)。 (D) g は無平方でよいことにし
//  (gcd(g,g')=1 の判定)、x の 3 乗根は連立方程式で求める。 (P) 標数を 3
//  から任意の素数 p に一般化: 3 乗→p 乗、x の 3 乗根→p 乗根、格子は (K+1)x(K+1)
//  (K=min(p-1,t)) で動的確保、
//      wild のリフトは R^(p-1) = -R^p (Wilson の定理) から g'^(p-1) u = s^p +
//      s^(p-1 階微分) (mod g)。
//  (E) Niederreiter 風の表示 (show) と wild Goppa (code=1)。シンドロームは qL
//  表ではなく必要な点だけ都度計算。 (C) σ0 + c σ1 の c
//  総当たりを、根の票数による必要条件で絞り込み。
//
// (3乗版) m=1 版からの変更点:
//  (1) 3 乗根 mod g: F_q 係数では (Σ y_i x^i)^3 = Σ y_i^3 x^(3i)
//  なので、Frobenius 行列は
//      F_q 線形でなく使えない。代わりに r = x^(1/3) mod g を事前計算し、
//      z = Σ x^k z_k^3 と分解して z^(1/3) = Σ r^k z_k とする (z_k の係数は F_q
//      の 3 乗根)。
//  (2) σ = Σ x^j a_j(x)^3 を組み立てるとき、a_j の係数も 3 乗する。
//  (3) F_q の演算 (対数表) と、既約 g の生成 (Ben-Or の既約性判定)。

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "csprng.h"

static int PR = 3; // 標数 p (--p で指定。素数)
#define MAXM 16    // 2^15 = 32768 まで (m <= 15)
#define MAXQ 60000 // q = p^m <= 60000
#define MAXT 1000  // t <= 1000
#ifndef MAXD
#define MAXD                                                                   \
  8200 // wild では g^p の次数 p*t + 余裕 を扱う。足りなければ -DMAXD=...
       // で再コンパイル
#endif
#define MAXN 60000 // 台 L の長さ (<= q <= 60000)
#define MAXC 8

// ---------- F_q (q = p^m), 元は p 進 m 桁の整数 (多項式基底) ----------
// F_p の元は 0..p-1 の整数 (最下位桁だけ)。
static int Mm, Q, Q1;
static int PW[MAXM + 2];
static int EXPT[2 * MAXQ], LOGT[MAXQ];
// 加算は「p 進の下位 LM 桁」と「上位桁」に分けた小さな表 2 枚で行う (m >= 2)。
// m = 1 (素体) は剰余で直接足す。(Q x Q の全加算表は大きすぎる)
static int LM, LOWQ, HIQ, FP1;
static unsigned short *ADDLO, *ADDHI, LOP[MAXQ], HIP[MAXQ];
static int LOPM[MAXQ], HIPM[MAXQ];
static inline int ADDF(int a, int b) {
  if (FP1) {
    int s = a + b;
    return s >= PR ? s - PR : s;
  }
  return ADDLO[LOPM[a] + LOP[b]] + ADDHI[HIPM[a] + HIP[b]];
}
static int NEG[MAXQ], PWP[MAXQ], PROOT[MAXQ]; // PWP[a] = a^p,  PROOT[a^p] = a

static int dadd(int a, int b) {
  int r = 0;
  for (int i = 0; i < Mm; i++)
    r += (((a / PW[i]) % PR + (b / PW[i]) % PR) % PR) * PW[i];
  return r;
}
static int dneg(int a) {
  int r = 0;
  for (int i = 0; i < Mm; i++)
    r += ((PR - (a / PW[i]) % PR) % PR) * PW[i];
  return r;
}
static int dscale(int v,
                  int c) // c in 0..p-1 を F_p のスカラーとして各桁に掛ける
{
  int r = 0;
  for (int i = 0; i < Mm; i++)
    r += (int)((((long long)((v / PW[i]) % PR)) * c) % PR) * PW[i];
  return r;
}

static inline int mul(int a, int b) {
  return (a && b) ? EXPT[LOGT[a] + LOGT[b]] : 0;
}
static inline int inv(int a) { return EXPT[Q1 - LOGT[a]]; }

static void init_field(int m) {
  Mm = m;
  PW[0] = 1;
  for (int i = 1; i <= m; i++)
    PW[i] = PW[i - 1] * PR;
  Q = PW[m];
  Q1 = Q - 1;
  FP1 = (m == 1);
  // 原始多項式 x^m + Σ pc_i x^i を探す (x の位数が q-1)
  for (int pc = 1; pc < Q; pc++) {
    int negpc = dneg(pc), a = 1, ord = 0;
    do {
      int top = a / PW[m - 1], sh = (a % PW[m - 1]) * PR;
      a = dadd(sh, dscale(negpc, top));
      ord++;
    } while (a != 1 && ord < Q);
    if (a == 1 && ord == Q1) {
      a = 1;
      for (int k = 0; k < Q1; k++) {
        EXPT[k] = EXPT[k + Q1] = a;
        LOGT[a] = k;
        int top = a / PW[m - 1], sh = (a % PW[m - 1]) * PR;
        a = dadd(sh, dscale(negpc, top));
      }
      break;
    }
  }
  if (!FP1) {
    LM = (m + 1) / 2;
    LOWQ = PW[LM];
    HIQ = PW[m - LM];
    ADDLO =
        (unsigned short *)malloc(sizeof(unsigned short) * (size_t)LOWQ * LOWQ);
    ADDHI =
        (unsigned short *)malloc(sizeof(unsigned short) * (size_t)HIQ * HIQ);
    if (!ADDLO || !ADDHI) {
      fprintf(stderr, "加算表のメモリ確保に失敗\n");
      exit(1);
    }
    for (int a = 0; a < LOWQ; a++)
      for (int b = 0; b < LOWQ; b++)
        ADDLO[(size_t)a * LOWQ + b] = (unsigned short)dadd(a, b);
    for (int a = 0; a < HIQ; a++)
      for (int b = 0; b < HIQ; b++)
        ADDHI[(size_t)a * HIQ + b] = (unsigned short)dadd(a * LOWQ, b * LOWQ);
    for (int a = 0; a < Q; a++) {
      LOP[a] = (unsigned short)(a % LOWQ);
      HIP[a] = (unsigned short)(a / LOWQ);
      LOPM[a] = (a % LOWQ) * LOWQ;
      HIPM[a] = (a / LOWQ) * HIQ;
    }
  }
  for (int a = 0; a < Q; a++)
    NEG[a] = dneg(a);
  for (int a = 0; a < Q; a++) {
    PWP[a] = a ? EXPT[(int)(((long long)LOGT[a] * PR) % Q1)] : 0;
    PROOT[PWP[a]] = a;
  }
}

// ---------- F_q[x] の多項式 (d = 次数, 零多項式は d = -1) ----------
typedef struct {
  int d;
  unsigned short c[MAXD];
} poly;

static void ptrim(poly *a) {
  while (a->d >= 0 && a->c[a->d] == 0)
    a->d--;
}
static poly pzero(void) {
  poly r;
  memset(&r, 0, sizeof r);
  r.d = -1;
  return r;
}
static poly pconst(int v) {
  poly r = pzero();
  if (v) {
    r.c[0] = v;
    r.d = 0;
  }
  return r;
}
static poly padd(poly a, poly b) {
  poly r = pzero();
  int m = a.d > b.d ? a.d : b.d;
  for (int i = 0; i <= m; i++)
    r.c[i] = ADDF(i <= a.d ? a.c[i] : 0, i <= b.d ? b.c[i] : 0);
  r.d = m;
  ptrim(&r);
  return r;
}
static poly psub(poly a, poly b) {
  poly r = pzero();
  int m = a.d > b.d ? a.d : b.d;
  for (int i = 0; i <= m; i++)
    r.c[i] = ADDF(i <= a.d ? a.c[i] : 0, NEG[i <= b.d ? b.c[i] : 0]);
  r.d = m;
  ptrim(&r);
  return r;
}
static poly pscale(poly a, int s) {
  poly r = pzero();
  if (s == 0 || a.d < 0)
    return r;
  for (int i = 0; i <= a.d; i++)
    r.c[i] = mul(a.c[i], s);
  r.d = a.d;
  ptrim(&r);
  return r;
}
static poly pshift(poly a, int n) {
  if (a.d < 0)
    return a;
  if (a.d + n >= MAXD) {
    fprintf(stderr, "pshift overflow\n");
    exit(1);
  }
  poly r = pzero();
  for (int i = 0; i <= a.d; i++)
    r.c[i + n] = a.c[i];
  r.d = a.d + n;
  return r;
}
static poly pmul(poly a, poly b) {
  poly r = pzero();
  if (a.d < 0 || b.d < 0)
    return r;
  if (a.d + b.d >= MAXD) {
    fprintf(stderr, "pmul overflow\n");
    exit(1);
  }
  for (int i = 0; i <= a.d; i++) {
    if (!a.c[i])
      continue;
    for (int j = 0; j <= b.d; j++)
      r.c[i + j] = ADDF(r.c[i + j], mul(a.c[i], b.c[j]));
  }
  r.d = a.d + b.d;
  ptrim(&r);
  return r;
}
static void pdivmod(poly a, poly b, poly *q, poly *r) {
  poly Q_ = pzero(), R = a;
  int ib = inv(b.c[b.d]);
  while (R.d >= b.d) {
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
static poly pmod(poly a, poly g) {
  poly q, r;
  pdivmod(a, g, &q, &r);
  return r;
}
static poly pmulmod(poly a, poly b, poly g) { return pmod(pmul(a, b), g); }
static int peval_p(const poly *a, int x) {
  int r = 0;
  if (x == 0)
    return a->d >= 0 ? a->c[0] : 0;
  const int lx = LOGT[x];
  for (int i = a->d; i >= 0; i--)
    r = ADDF(r ? EXPT[LOGT[r] + lx] : 0, a->c[i]);
  return r;
}
#define peval(a, x) peval_p(&(a), (x))
// 全点評価: 8 点ずつ Horner を同時に回し、表引きの依存遅延を隠す
#define PB 8
static void peval_batch(const poly *a, const int *pts, int cnt, int *out) {
  int i = 0;
  for (; i + PB <= cnt; i += PB) {
    int r[PB], lx[PB], z[PB];
    for (int k = 0; k < PB; k++) {
      r[k] = 0;
      z[k] = (pts[i + k] == 0);
      lx[k] = z[k] ? 0 : LOGT[pts[i + k]];
    }
    for (int d = a->d; d >= 0; d--) {
      const int c = a->c[d];
      for (int k = 0; k < PB; k++) {
        int m = (r[k] && !z[k]) ? EXPT[LOGT[r[k]] + lx[k]] : 0;
        r[k] = ADDF(m, c);
      }
    }
    for (int k = 0; k < PB; k++)
      out[i + k] = r[k];
  }
  for (; i < cnt; i++)
    out[i] = peval_p(a, pts[i]);
}
static poly pgcd(poly a, poly b) {
  while (b.d >= 0) {
    poly t = pmod(a, b);
    a = b;
    b = t;
  }
  return a;
}
// a の g を法とする逆元。gcd != 1 なら 0 を返す
static int pinvmod(poly a, poly g, poly *out) {
  poly r0 = g, r1 = pmod(a, g), t0 = pzero(), t1 = pconst(1);
  while (r1.d >= 0) {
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

// ---------- f -> f^p mod g (F_q 係数) ----------
// f = Σ c_i x^i なら f^p = Σ c_i^p x^(p i)。XPP[i] = x^(p i) mod g
// を表にしておけば O(t^2) で済む。
static poly XPP[MAXT];
// a <- a * x mod g  (a は g より低次、O(t))
static void mulx_mod(poly *a, const poly *g) {
  int t = g->d;
  if (a->d < 0)
    return;
  int top = (a->d == t - 1) ? a->c[t - 1] : 0;
  for (int i = a->d; i >= 0; i--)
    a->c[i + 1] = a->c[i];
  a->c[0] = 0;
  a->d++;
  if (top) {
    int f = NEG[mul(top, inv(g->c[t]))];
    for (int i = 0; i <= t; i++)
      a->c[i] = (unsigned short)ADDF(a->c[i], mul(f, g->c[i]));
    a->d = t - 1;
    ptrim(a);
  }
}
static void setup_xpp(poly g) {
  int t = g.d;
  poly cur = pmod(pconst(1), g);
  for (long e = 0; e <= (long)PR * (t - 1); e++) {
    if (e % PR == 0)
      XPP[e / PR] = cur;
    mulx_mod(&cur, &g);
  }
}
static poly ppow_mod(poly f) {
  poly r = pzero();
  for (int i = 0; i <= f.d; i++) {
    int cb = PWP[f.c[i]];
    if (!cb)
      continue;
    const poly *xp = &XPP[i];
    const int lc = LOGT[cb];
    for (int j = 0; j <= xp->d; j++) {
      const int xv = xp->c[j];
      r.c[j] = ADDF(r.c[j], xv ? EXPT[LOGT[xv] + lc] : 0);
    }
    if (xp->d > r.d)
      r.d = xp->d;
  }
  ptrim(&r);
  return r;
}
static poly frob_q(poly h) // h -> h^q = h^(p^m)
{
  for (int k = 0; k < Mm; k++)
    h = ppow_mod(h);
  return h;
}

// Ben-Or の既約性判定: 1 <= i <= t/2 で gcd(g, x^(q^i) - x) = 1
static int is_irreducible(poly g) {
  int t = g.d;
  setup_xpp(g);
  poly x = pmod(pshift(pconst(1), 1), g), h = x;
  for (int i = 1; i <= t / 2; i++) {
    h = frob_q(h);
    poly gg = pgcd(g, psub(h, x));
    if (gg.d > 0)
      return 0;
  }
  return 1;
}

// ---------- p 乗根 mod g (g は無平方でよい) ----------
// r = x^(1/p) mod g を求める。r = Σ r_i x^i とすると r^p = Σ r_i^p x^(p i) = Σ
// u_i XPP[i] (u_i = r_i^p)。 u_i に関しては F_q 線形なので、 Σ u_i XPP[i] = x
// を t x t の連立方程式として解き、r_i = u_i^(1/p) とする。 解けること
// (行列が正則) は f -> f^p が全単射、つまり g が無平方であることと同値。
static poly *rp; // rp[k] = r^k  (k < NRP = min(p, t))
static int NRP;
static poly G;
static int tdeg;
static unsigned short GM[MAXT][MAXT + 1];

static int solve_proot_x(poly g, poly *out) {
  int t = g.d;
  for (int j = 0; j < t; j++) {
    for (int i = 0; i < t; i++)
      GM[j][i] = (j <= XPP[i].d) ? XPP[i].c[j] : 0;
    GM[j][t] = (j == 1) ? 1 : 0;
  }
  for (int col = 0; col < t; col++) {
    int p = -1;
    for (int j = col; j < t; j++)
      if (GM[j][col]) {
        p = j;
        break;
      }
    if (p < 0)
      return 0;
    if (p != col)
      for (int k = 0; k <= t; k++) {
        unsigned short tmp = GM[p][k];
        GM[p][k] = GM[col][k];
        GM[col][k] = tmp;
      }
    int iv = inv(GM[col][col]);
    for (int k = col; k <= t; k++)
      GM[col][k] = (unsigned short)mul(GM[col][k], iv);
    for (int j = 0; j < t; j++) {
      if (j == col || !GM[j][col])
        continue;
      int f = NEG[GM[j][col]];
      for (int k = col; k <= t; k++)
        GM[j][k] = (unsigned short)ADDF(GM[j][k], mul(f, GM[col][k]));
    }
  }
  poly r = pzero();
  for (int i = 0; i < t; i++)
    r.c[i] = PROOT[GM[i][t]];
  r.d = t - 1;
  ptrim(&r);
  *out = r;
  return 1;
}

static void setup_root(poly g) {
  G = g;
  tdeg = g.d;
  setup_xpp(g);
  poly r;
  if (!solve_proot_x(g, &r)) {
    fprintf(stderr, "x の %d 乗根が存在しない: g が無平方ではありません\n", PR);
    exit(1);
  }
  poly chk = psub(ppow_mod(r), pmod(pshift(pconst(1), 1), g)); // r^p = x の検算
  if (chk.d >= 0) {
    fprintf(stderr, "%d 乗根の検算に失敗\n", PR);
    exit(1);
  }
  NRP = PR < g.d ? PR : g.d;
  free(rp);
  rp = (poly *)malloc(sizeof(poly) * (size_t)NRP);
  if (!rp) {
    fprintf(stderr, "メモリ確保に失敗 (rp)\n");
    exit(1);
  }
  rp[0] = pconst(1);
  if (NRP > 1)
    rp[1] = r;
  for (int k = 2; k < NRP; k++)
    rp[k] = pmulmod(rp[k - 1], r, g);
}
// z (次数 < t) = Σ_k x^k z_k(x)^p と分解し、z^(1/p) = Σ r^k z_k mod g
static poly proot(poly z) {
  poly res = pzero();
  for (int k = 0; k < NRP; k++) {
    poly zk = pzero();
    for (int i = 0; PR * i + k <= z.d; i++) {
      zk.c[i] = PROOT[z.c[PR * i + k]];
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

static void setup_code(poly g) {
  n = 0;
  int limit = (NREQ > 0 && NREQ < Q) ? NREQ : (Q < MAXN ? Q : MAXN);
  for (int a = 0; a < Q && n < limit; a++)
    if (peval(g, a) != 0) // g(L_i) != 0 の点だけを台に採用
      Ls[n++] = a;
}
// 1/(x-a) mod SYN = -(SYN(x)-SYN(a))/(x-a) / SYN(a)
static poly inv_lin(int a) {
  int T = SYN.d;
  poly q = pzero();
  q.c[T - 1] = SYN.c[T];
  for (int j = T - 1; j >= 1; j--)
    q.c[j - 1] = ADDF(SYN.c[j], mul(a, q.c[j]));
  q.d = T - 1;
  ptrim(&q);
  return pscale(q, NEG[inv(peval(SYN, a))]);
}
// s_e(x) = Σ e_i/(x-L_i) mod SYN   (e_i は F_3 = {0,1,2} の元)。これが
// Niederreiter の暗号文 H e に当たる
static poly syndrome(const int *e) {
  poly s = pzero();
  for (int i = 0; i < n; i++)
    if (e[i])
      s = padd(s, pscale(inv_lin(Ls[i]), e[i]));
  return s;
}

// ---------- 弱 Popov 形式 (Mulders-Storjohann, 列ごとの重み付き次数)
// ---------- 格子の大きさは (min(p,t+1))^2 で p に依存するので動的に確保する
static poly *M;
static int MC;
#define MM(r, j) M[(size_t)(r) * MC + (j)]

static void pivot(poly *row, int C, const int *w, int *I, int *D) {
  *I = -1;
  *D = -1000000;
  for (int j = 0; j < C; j++)
    if (row[j].d >= 0) {
      int dd = row[j].d + w[j];
      if (dd >= *D) {
        *D = dd;
        *I = j;
      }
    }
}
static void weak_popov(int R, int C, const int *w, int *I, int *D) {
  for (;;) {
    for (int r = 0; r < R; r++)
      pivot(&MM(r, 0), C, w, &I[r], &D[r]);
    int found = 0;
    for (int k = 0; k < R && !found; k++) {
      if (I[k] < 0)
        continue;
      for (int l = 0; l < R; l++) {
        if (l == k || I[l] != I[k] || D[l] < D[k])
          continue;
        int c = mul(MM(l, I[l]).c[MM(l, I[l]).d],
                    inv(MM(k, I[k]).c[MM(k, I[k]).d]));
        int e = D[l] - D[k];
        for (int j = 0; j < C; j++)
          MM(l, j) = psub(MM(l, j), pscale(pshift(MM(k, j), e), c));
        found = 1;
        break;
      }
    }
    if (!found)
      break;
  }
}

// ---------- 復号 (Algorithm 1) ----------
// 格子の行 r から σ(x) = Σ_j x^j a_j(x)^p を作る。a_j の係数も p 乗する (F_q
// 上の Frobenius)
static poly build_sigma(int r, int C, int t) {
  poly sg = pzero();
  for (int j = 0; j < C; j++)
    for (int i = 0; i <= MM(r, j).d; i++) {
      int idx = i * PR + j;
      if (idx >= MAXD)
        return pzero();
      sg.c[idx] = ADDF(sg.c[idx], PWP[MM(r, j).c[i]]);
    }
  sg.d = MAXD - 1;
  ptrim(&sg);
  (void)t;
  return sg;
}

// σ の根と重複度から e_i = φ μ_i を作り、シンドロームが一致すれば候補に加える
static void try_sigma(poly sg, int phi, poly s, int cand[][MAXN], int maxc,
                      int *found) {
  if (sg.d < 0)
    return;
  static int ev[MAXN];
  peval_batch(&sg, Ls, n, ev);
  int e[MAXN], total = 0;
  for (int i = 0; i < n; i++) {
    e[i] = 0;
    if (ev[i] != 0)
      continue;
    poly cur = sg;
    int mu = 0;
    while (cur.d > 0 && peval(cur, Ls[i]) == 0) {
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
  if (*found < maxc) {
    memcpy(cand[*found], e, sizeof(int) * n);
    (*found)++;
  }
}

// σ0 + c σ1 (c in F_q^*) の候補を、必要条件で絞ってから try_sigma に渡す。
// σ_c が L 内に根を持つ点 i は σ0(L_i) = -c σ1(L_i)、すなわち c =
// -σ0(L_i)/σ1(L_i) の点。 重複度は高々 2 なので、正しい σ_c は異なる根を
// ceil(deg/2) 個以上 L 内に持たねばならない。 (全 c を総当たりすると m=9 で約 2
// 万通り x n 点の評価になり重すぎる)
static int VOTE[MAXQ];
static void try_combinations(poly s0, poly s1, int phi, poly s,
                             int cand[][MAXN], int maxc, int *found) {
  if (s0.d < 0 || s1.d < 0)
    return;
  memset(VOTE, 0, sizeof(int) * Q);
  int common = 0;
  static int ev0[MAXN], ev1[MAXN];
  peval_batch(&s0, Ls, n, ev0);
  peval_batch(&s1, Ls, n, ev1);
  for (int i = 0; i < n; i++) {
    int v0 = ev0[i], v1 = ev1[i];
    if (!v0 && !v1)
      common++;
    else if (v0 && v1)
      VOTE[NEG[mul(v0, inv(v1))]]++;
  }
  for (int c = 1; c < Q; c++) {
    if (VOTE[c] == 0 && common == 0)
      continue;
    poly sc = padd(s0, pscale(s1, c));
    if (sc.d < 0 || VOTE[c] + common < (sc.d + 1) / 2)
      continue;
    try_sigma(sc, phi, s, cand, maxc, found);
  }
}

static int SIGN = -1; // v_k^p = x^k + SIGN*φ k x^(k-1)/s  (導出では -1)

// 戻り値: 候補数 (>=0)、s が可逆でなければ -1
static int decode(poly g, poly s, int phimin, int phimax, int cand[][MAXN],
                  int maxc) {
  int t = g.d, found = 0;
  poly sinv;
  if (!pinvmod(s, g, &sinv))
    return -1;

  int K = (PR - 1 < t) ? PR - 1 : t;
  int R = K + 1, C = K + 1;
  if ((double)R * C * sizeof(poly) > 3.0e9) {
    fprintf(stderr,
            "格子 (%d x %d, 1 要素 %zu バイト) が大きすぎます。p "
            "を小さくするか t を下げてください\n",
            R, C, sizeof(poly));
    exit(1);
  }
  MC = C;
  free(M);
  M = (poly *)malloc(sizeof(poly) * (size_t)R * C);
  int *b = (int *)malloc(sizeof(int) * C), *w = (int *)malloc(sizeof(int) * C);
  int *I = (int *)malloc(sizeof(int) * R), *D = (int *)malloc(sizeof(int) * R);
  int *rows = (int *)malloc(sizeof(int) * R);
  poly *sigs = (poly *)malloc(sizeof(poly) * (size_t)R);
  if (!M || !b || !w || !I || !D || !rows || !sigs) {
    fprintf(stderr, "メモリ確保に失敗 (decode)\n");
    exit(1);
  }
  for (int j = 0; j < C; j++)
    b[j] = (t - j) / PR;
  int B = b[0];
  for (int j = 0; j < C; j++)
    w[j] = B - b[j];

  for (int phi = phimin; phi <= phimax; phi++) {
    for (int r = 0; r < R; r++)
      for (int j = 0; j < C; j++)
        MM(r, j) = pzero();
    MM(0, 0) = g;
    for (int k = 1; k <= K; k++) {
      poly xk = pmod(pshift(pconst(1), k), g);
      poly xk1 = pmod(pshift(pconst(1), k - 1), g);
      poly term =
          pscale(pmulmod(xk1, sinv, g), (int)(((long long)phi * k) % PR));
      poly u = (SIGN < 0) ? psub(xk, term) : padd(xk, term);
      MM(k, 0) = psub(pzero(), proot(u));
      MM(k, k) = pconst(1);
    }
    weak_popov(R, C, w, I, D);

    int nr = 0;
    for (int r = 0; r < R; r++)
      if (I[r] >= 0 && D[r] <= B)
        rows[nr++] = r;
    for (int q = 0; q < nr; q++) {
      sigs[q] = build_sigma(rows[q], C, t);
      try_sigma(sigs[q], phi, s, cand, maxc, &found);
    }
    // 正解が複数行の一次結合のことがあるので、2 行ずつ F_q 倍の組み合わせも試す
    for (int a = 0; a < nr; a++)
      for (int c = a + 1; c < nr; c++)
        try_combinations(sigs[a], sigs[c], phi, s, cand, maxc, &found);
  }
  free(b);
  free(w);
  free(I);
  free(D);
  free(rows);
  free(sigs);
  return found;
}

// ---------- wild Goppa  Γ(L,g^(p-1)) = Γ(L,g^p) ----------
// 符号は Γ(L,g^(p-1)) だが、g^p を Goppa 多項式とみなした alternant 復号で
// ⌊pt/2⌋ 個まで (誤りの値は任意) 訂正できる。 最小距離は pt+1 以上なので、w <=
// ⌊pt/2⌋ なら一意に復号できる。 ただし Niederreiter 型では暗号文は g^(p-1)
// を法とするシンドローム s しか持たない。 s から g^p を法とするシンドローム sp
// を作る式:
//   R(x) = Σ e_i/(x-L_i) (e_i ∈ F_p) は R^(p-1) = -R^p を満たす
//   ((x-a)^(-1) の (p-1) 階微分は (p-1)! (x-a)^(-p) = -(x-a)^(-p) (Wilson
//   の定理、p 奇素数。p=2 でも成立)、R^p = Σ e_i (x-a_i)^(-p))。 F_q[x]/g^p
//   では d/dx が定義できる ((g^p h)' = g^p h' なので g^p h の微分はすべて g^p
//   の倍数)。 Rp = s + g^(p-1) u と置いて mod g で比べると、(g^(p-1) u)^(p-1) ≡
//   (p-1)! g'^(p-1) u = -g'^(p-1) u なので g'^(p-1) u = s^p + s^(p-1 階微分)
//   (mod g)   =>   u = (s^p + s^((p-1))) / g'^(p-1) mod g,   sp = s + g^(p-1)
//   u。 (g が無平方なら g' は g を法として可逆)  p=3 では u = (s^3 + s'') /
//   g'^2 となり従来式と一致する。
static poly pderiv(poly a) {
  poly r = pzero();
  for (int i = 1; i <= a.d; i++)
    r.c[i - 1] = mul(a.c[i], i % PR);
  if (a.d >= 1)
    r.d = a.d - 1;
  ptrim(&r);
  return r;
}
static poly ppow_poly(poly a, int e) // a^e (次数が上がる。e 回の積)
{
  poly r = pconst(1);
  for (int i = 0; i < e; i++)
    r = pmul(r, a);
  return r;
}
static poly ppow_modg(poly a, int e, poly g) // a^e mod g (二乗法)
{
  poly r = pmod(pconst(1), g), base = pmod(a, g);
  while (e > 0) {
    if (e & 1)
      r = pmulmod(r, base, g);
    base = pmulmod(base, base, g);
    e >>= 1;
  }
  return r;
}
// 戻り値 0: g' が g を法として可逆でない (g が無平方でない)
static int wild_lift(poly g, poly s, poly *sp) {
  poly gd = pderiv(g), ginv;
  if (!pinvmod(ppow_modg(gd, PR - 1, g), g, &ginv))
    return 0;
  poly cu = ppow_mod(pmod(s, g)); // XPP は g 用に setup_xpp 済みであること
  poly dd = s;
  for (int k = 0; k < PR - 1 && dd.d >= 0; k++)
    dd = pderiv(dd);
  poly u = pmulmod(padd(cu, pmod(dd, g)), ginv, g);
  *sp = padd(s, pmul(ppow_poly(g, PR - 1), u));
  return 1;
}
// 戻り値: 候補数 (0 または 1)、g が無平方でなければ -1
static int decode_wild(poly g, poly s2, int cand[][MAXN], int maxc) {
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
  poly G3 = ppow_poly(g, PR); // g^p
  int D3 = G3.d;
  // 鍵方程式 σ sp = ω (mod g^p), deg ω < D3/2: 拡張ユークリッド
  poly r0 = G3, r1 = s3, t0 = pzero(), t1 = pconst(1);
  while (r1.d >= 0 && 2 * r1.d >= D3) {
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
  for (int i = 0; i < n; i++) {
    if (peval(sh, Ls[i]) != 0)
      continue;
    int dv = peval(sd, Ls[i]);
    if (!dv)
      return 0;
    int ev = mul(peval(oh, Ls[i]), inv(dv)); // Forney: e_i = ω(L_i)/σ'(L_i)
    if (ev < 1 || ev >= PR) // F_p^* = {1..p-1} の元でなければ失敗
      return 0;
    e[i] = ev;
    nroot++;
  }
  if (nroot != sh.d)
    return 0; // 根がすべて台の中の単根というわけではない
  if (psub(syndrome(e), s2).d >= 0)
    return 0;
  if (maxc > 0) {
    memcpy(cand[0], e, sizeof(int) * n);
    return 1;
  }
  return 0;
}

// ---------- 表示 ----------
static void
print_trits(int a) // a を p 進 m 桁で表示 (p>10 のときは桁を '.' で区切る)
{
  for (int i = Mm - 1; i >= 0; i--) {
    int d = (a / PW[i]) % PR;
    if (PR <= 10)
      putchar('0' + d);
    else
      printf(i == Mm - 1 ? "%d" : ".%d", d);
  }
}
static void print_syndrome(poly s, int T) {
  printf("  暗号文 = シンドローム s = H e  (F_q 係数 %d 個 x %d 桁(F_%d の元) "
         "= %d シンボル。係数 s_0..s_%d を %d 進で表示):\n",
         T, Mm, PR, T * Mm, T - 1, PR);
  for (int i = 0; i < T; i++) {
    if (i % 8 == 0)
      printf("   [%3d]", i);
    putchar(' ');
    print_trits(i <= s.d ? s.c[i] : 0);
    if (i % 8 == 7 || i == T - 1)
      putchar('\n');
  }
}
static void print_errvec(const int *e, const char *title) {
  int wt = 0;
  for (int i = 0; i < n; i++)
    if (e[i])
      wt++;
  printf("  %s (重み %d / 長さ %d)  形式: 位置i(L_iのコード)=値\n", title, wt,
         n);
  int c = 0;
  for (int i = 0; i < n; i++)
    if (e[i]) {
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
static poly random_g(int t, int gtype) {
  for (;;) {
    poly g = pzero();
    for (int i = 0; i < t; i++)
      g.c[i] = (int)csprng_bounded_or_die((uint32_t)Q);
    g.c[t] = 1;
    g.d = t;
    if (g.c[0] == 0)
      continue;
    if (gtype == 1) {
      if (is_irreducible(g))
        return g;
      continue;
    }
    poly dg = pzero(); // 形式微分 g' (標数 p なので p の倍数次の項は消える)
    for (int i = 1; i <= t; i++)
      dg.c[i - 1] = mul(g.c[i], i % PR);
    dg.d = t - 1;
    ptrim(&dg);
    if (dg.d >= 0 && pgcd(g, dg).d == 0)
      return g;
  }
}

static int is_prime_int(long x) {
  if (x < 2)
    return 0;
  for (long d = 2; d * d <= x; d++)
    if (x % d == 0)
      return 0;
  return 1;
}
// 巡回畳み込み F_p[x]/(x^N-1) の次数 N: 符号長 n より小さい素数で最大のもの
// (なければ 0)
static int largest_prime_below(int nn) {
  for (int x = nn - 1; x >= 2; x--)
    if (is_prime_int(x))
      return x;
  return 0;
}

typedef struct {
  int m;
  int t;
  int w;
  int trials;
  int mode;

  int SIGN;
  int gtype;
  int code;
  int show;

  int P;
  int NREQ;

  double rate;
  int use_rate;
} GPConfig;

void gp_help(const char *prog) {
  printf("Usage:\n");
  printf("  %s [m t w trials mode]"
         " [sign [gtype [code [show]]]]"
         " [options]\n\n",
         prog);

  printf("Arguments:\n");
  printf("  m       Extension degree: GF(p^m)\n");
  printf("  t       Degree of Goppa polynomial g(x)\n");
  printf("  w       Number of nonzero error positions\n");
  printf("  trials  Number of decoding trials\n");
  printf("  mode    Error-value distribution:\n");
  printf("            0 = all values are 1\n");
  printf("            1 = one common random nonzero value\n");
  printf("            2 = independent random nonzero values\n");
  printf("  sign    Patterson sign convention (+1 or -1)\n");
  printf("  gtype   0 = squarefree, 1 = irreducible\n");
  printf("  code    0 = ordinary Goppa, 1 = Wild Goppa\n");
  printf("  show    Number of detailed trials to display\n\n");

  printf("Options:\n");
  printf("  --p P       Prime characteristic (default 3)\n");
  printf("  --n N       Number of locator elements\n");
  printf("  --rate R    Automatically select t from target rate\n");
  printf("  -h, --help  Show this help\n\n");

  printf("Code modes:\n");
  printf("  Ordinary (--code 0): Gamma(L,g), syndrome modulo g(x),\n");
  printf("            generalized Patterson decoder,\n");
  printf("            designed radius floor(t/2).\n");
  printf("  Wild (--code 1):     Gamma(L,g^(p-1)), decoder using g(x)^p,\n");
  printf("            claimed radius floor(p*t/2).\n\n");

  printf("Examples:\n");
  printf("  %s 4 9 5 100 2\n", prog);
  printf("  %s 4 9 5 100 2 -1 0 0 10\n", prog);
  printf("  %s 4 9 5 100 2 -1 0 1 10 --p 3\n", prog);
  printf("  %s 4 9 5 100 2 --n 500 --rate 0.5\n", prog);
}

int gp_parse_args(int argc, char **argv, GPConfig *cfg) {
  int pos = 0;

  /* defaults */
  cfg->m = 3;
  cfg->t = 3;
  cfg->w = 1;
  cfg->trials = 100;
  cfg->mode = 0;

  cfg->SIGN = -1;
  cfg->gtype = 0;
  cfg->code = 0;
  cfg->show = 0;

  cfg->P = 3;
  cfg->NREQ = -1;

  cfg->rate = 0.0;
  cfg->use_rate = 0;

  for (int i = 1; i < argc; i++) {

    if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) {
      gp_help(argv[0]);
      return 1;
    }

    if (!strcmp(argv[i], "--p") && i + 1 < argc) {
      cfg->P = atoi(argv[++i]);
      continue;
    }

    if (!strcmp(argv[i], "--n") && i + 1 < argc) {
      cfg->NREQ = atoi(argv[++i]);
      continue;
    }

    if (!strcmp(argv[i], "--rate") && i + 1 < argc) {
      cfg->rate = atof(argv[++i]);
      cfg->use_rate = 1;
      continue;
    }

    char *end = NULL;
    long v = strtol(argv[i], &end, 10);

    if (end == argv[i] || *end != '\0') {
      fprintf(stderr, "Invalid argument: %s\n", argv[i]);
      return -1;
    }

    switch (pos++) {
    case 0:
      cfg->m = (int)v;
      break;
    case 1:
      cfg->t = (int)v;
      break;
    case 2:
      cfg->w = (int)v;
      break;
    case 3:
      cfg->trials = (int)v;
      break;
    case 4:
      cfg->mode = (int)v;
      break;
    case 5:
      cfg->SIGN = (int)v;
      break;
    case 6:
      cfg->gtype = (int)v;
      break;
    case 7:
      cfg->code = (int)v;
      break;
    case 8:
      cfg->show = (int)v;
      break;

    default:
      fprintf(stderr, "Too many positional arguments\n");
      return -1;
    }
  }

  if (cfg->P < 2 || cfg->m < 1 || cfg->t < 1 || cfg->w < 0 || cfg->trials < 1 ||
      cfg->mode < 0 || cfg->mode > 2 || (cfg->SIGN != -1 && cfg->SIGN != 1) ||
      (cfg->gtype != 0 && cfg->gtype != 1) ||
      (cfg->code != 0 && cfg->code != 1) || cfg->show < 0 ||
      (cfg->use_rate && (cfg->rate <= 0.0 || cfg->rate >= 1.0))) {
    fprintf(stderr, "Invalid parameter value\n");
    return -1;
  }

  return 0;
}


int main(int argc, char **argv) {
  int m = 3, t = 8, w = 6, trials = 100, mode = 1;
  int gtype = 0, code = 0, show = 0;
  int have_t = 0, nreq = -1, p = 3;
  int wild_power = 2, rate_check = 0;
  double target_rate = -1.0;
  int pos = 0;
  int prime_below_n=0;
  

  int expand_qary = 0;
  int have_m = 0, have_w = 0, have_trials = 0, have_mode = 0;
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
      printf("usage: %s [m t w trials mode] [--code 0|1] [--n N] [--wild-power 2|3] "
             "[--gtype 0|1] [--sign -1|1] [--show N] [--rate-check] [--expand "
             "qary|ternary]\n",
             argv[0]);
      printf("  m=1..%d, t=3..%d, w=0..min(5000,n)\n", MAXM, MAXT);
      printf("  mode 0: all error values 1; 1: one common unknown value in F3; "
             "2: independent values 1 or 2\n");
      printf("  --p P          prime characteristic (default 3)\n");
      printf("  --code 0|1     code family: 0=ordinary Goppa, 1=Wild Goppa (default 0)\n");
      printf("  --n N          locator count (default min(p^m,%d))\n", MAXN);
      printf("  --wild-power 2 use s mod g^2 then lift to g^3; 3 use direct "
             "syndrome mod g^3\n");
      printf("  --gtype 0      random squarefree g (default); 1 irreducible g "
             "(slow)\n");
      printf("  --sign +/-1   Patterson sign convention (default -1)\n");
      printf("  --show N       print details for first N trials\n");
      printf("  --rate-check   compute exact parity-check rank and code rate "
             "(first trial)\n");
      printf("  --expand qary  rank H over GF(3^m), with t or 2t rows\n");
      printf("  --expand ternary (default) expand each GF(3^m) row into m "
             "GF(3) rows\n");

      printf("Code and decoding information:\n");
      printf("  Ordinary Goppa: --code 0\n");
      printf("      Syndrome is computed modulo g(x).\n");
      printf("      Generalized Patterson decoding is used.\n");
      printf("      Designed correction capability: floor(t/2).\n\n");

      printf("  Wild Goppa: --code 1\n");
      printf("      Uses Gamma(L,g(x)^(p-1)).\n");
      printf(
          "      The decoder works with the corresponding g(x)^p modulus.\n");
      printf("      Claimed correction capability: floor(p*t/2).\n\n");
      return 0;
    } else if (!strcmp(argv[i], "--p") && i + 1 < argc) {
      char *end = NULL;
      long value = strtol(argv[++i], &end, 10);
      if (end == argv[i] || *end != '\0' || value < 2 || value > 60000) {
        fprintf(stderr, "--p requires an integer prime >= 2\n");
        return 1;
      }
      p = (int)value;
    } else if (!strcmp(argv[i], "--code") && i + 1 < argc) {
      char *end = NULL;
      long value = strtol(argv[++i], &end, 10);
      if (end == argv[i] || *end != '\0' || (value != 0 && value != 1)) {
        fprintf(stderr, "--code must be 0 (ordinary) or 1 (Wild)\n");
        return 1;
      }
      code = (int)value;
    } else if (!strcmp(argv[i], "--n") && i + 1 < argc)
      nreq = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--wild-power") && i + 1 < argc)
      wild_power = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--gtype") && i + 1 < argc)
      gtype = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--sign") && i + 1 < argc)
      SIGN = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--show") && i + 1 < argc)
      show = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--rate-check"))
      rate_check = 1;
    else if (!strcmp(argv[i], "--expand") && i + 1 < argc) {
      const char *v = argv[++i];
      if (!strcmp(v, "qary"))
        expand_qary = 1;
      else if (!strcmp(v, "ternary"))
        expand_qary = 0;
     else if (!strcmp(argv[i], "--prime-below-n")) {
     prime_below_n = 1;
    continue;
}
        else {
        fprintf(stderr, "--expand must be qary or ternary\n");
        return 1;
      }
    } else if (argv[i][0] == '-') {
      fprintf(stderr, "unknown option: %s\n", argv[i]);
      return 1;
    } else {
      int v = atoi(argv[i]);
      if (!have_m) {
        m = v;
        have_m = 1;
      } else if (!have_t) {
        t = v;
        have_t = 1;
      } else if (!have_w) {
        w = v;
        have_w = 1;
      } else if (!have_trials) {
        trials = v;
        have_trials = 1;
      } else if (!have_mode) {
        mode = v;
        have_mode = 1;
      } else {
        fprintf(stderr, "too many positional arguments: %s\n", argv[i]);
        return 1;
      }
    }
  }


  /* ここから既存の gpatterson_pm.c の処理 */

  printf("Field and polynomial limits:\n");
  printf("  m = 1..%d\n", MAXM);
  printf("  p^m <= %d\n", MAXQ);
  printf("  t = 1..%d\n", MAXT);
  printf("  w = 0..n\n\n", MAXT);

  printf("Examples:\n");
  printf("  %s 4 9 5 100 2\n", argv[0]);
  printf("  %s 4 9 5 100 2 --p 5\n", argv[0]);
  printf("  %s 4 9 5 100 2 --n 500\n", argv[0]);
  printf("  %s 4 9 5 100 2 --rate 0.5\n", argv[0]);
  printf("  %s 4 9 5 100 2 -1 1 1 10\n", argv[0]);

  if (!is_prime_int(p)) {
    fprintf(stderr, "--p は素数を指定してください (指定値 %d)\n", p);
    return 1;
  }
  long long qq = 1;
  for (int i = 0; i < m && qq <= MAXQ; i++)
    qq *= p;
  if (m < 1 || m > MAXM || qq > MAXQ) {
    fprintf(stderr, "m>=1 かつ q=p^m <= %d にしてください (p=%d, m=%d)\n", MAXQ,
            p, m);
    return 1;
  }
  int Qv = (int)qq;
  PR = p;
  if (nreq > MAXN || nreq == 1 || nreq == 0) {
    fprintf(stderr, "--n must be 2..%d\n", MAXN);
    return 1;
  }
  if (target_rate > 0.0) {
    if (target_rate >= 1.0 || code != 1) {
      fprintf(stderr,
              "--rate は 0<R<1 かつ wild (code=1) で指定してください\n");
      return 1;
    }
    int nbase = (nreq > 0) ? nreq : MAXN;
    if (nbase > Qv)
      nbase = Qv;
    t = (int)(((1.0 - target_rate) * nbase) / ((double)(PR - 1) * m));
    have_t = 1;
  } else if (!have_t) {
    t = 8;
  }
  if (t < 3 || t > MAXT || w < 0 || trials < 1 || (code != 0 && code != 1)) {
    fprintf(stderr, "t must be 3..%d; w>=0; trials>=1; code=0 or 1\n", MAXT);
    return 1;
  }
  if (code == 1 && (long long)w > ((long long)PR * t) / 2) {
    fprintf(stderr,
            "wild の理論保証は w <= floor(pt/2)=%lld。t "
            "または符号化率を調整してください\n",
            ((long long)PR * t) / 2);
    return 1;
  }
  long needD = code ? (long)PR * t + 40 : 2L * t + 64;
  if (needD > MAXD) {
    fprintf(stderr,
            "多項式の次数が MAXD=%d を超えます (必要 %ld)。-DMAXD=%ld "
            "を付けて再コンパイルしてください\n",
            MAXD, needD, needD + 64);
    return 1;
  }
  if (csprng_init() != 0) {
    perror("CSPRNG initialization");
    return 1;
  }
  clock_t t0 = clock();
  init_field(m);
  NREQ = nreq;
  if (NREQ < 0)
    NREQ = (Q < MAXN ? Q : MAXN);
  if (NREQ > Q)
    NREQ = Q;

  static int cand[MAXC][MAXN];
  static int e[MAXN];
  int okc = 0, amb = 0, fail = 0, nonin = 0, hist[4] = {0, 0, 0, 0};
  int theory_printed = 0;
  for (int tr = 0; tr < trials; tr++) {
    poly g = random_g(t, gtype);
    setup_code(g);
    if (!theory_printed) {
      long long klb = (long long)n - (long long)(PR - 1) * m * t;
      int Ncyc = largest_prime_below(n);
      printf("[理論パラメータ] p=%d q=%d n=%d m=%d g次数 t=%d code=%s\n", PR, Q,
             n, m, t, code ? "wild Γ(L,g^(p-1))" : "Γ(L,g)");
      if (Ncyc > 0)
        printf("  巡回畳み込みの次数 N = %d (符号長 n=%d "
               "より小さい最大の素数。F_%d[x]/(x^N-1))\n",
               Ncyc, n, PR);
      else
        printf("  巡回畳み込みの次数: n=%d より小さい素数がありません\n", n);
      if (code) {
        printf("  次元下界 k >= n-(p-1)*m*t = %lld\n", klb);
        printf("  符号化率下界 R >= %.6f\n", klb > 0 ? (double)klb / n : 0.0);
        printf("  一意訂正保証 w <= floor(pt/2) = %d\n", PR * t / 2);
      }
      theory_printed = 1;
    }
    if (w < 0 || w > n) {
      fprintf(stderr, "誤り数 w は 0..n(=%d) で指定してください\n", n);
      return 1;
    }
    if (code) {
      SYN = ppow_poly(g, PR - 1); // g^(p-1)
      setup_xpp(g);
    } else {
      SYN = g;
      setup_root(g);
    }
    memset(e, 0, sizeof(int) * n);
    int cnt = 0, a = 1 + (int)csprng_bounded_or_die((uint32_t)(PR - 1));
    if (mode == 0)
      a = 1;
    while (cnt < w) {
      int i = (int)csprng_bounded_or_die((uint32_t)n);
      if (e[i])
        continue;
      e[i] = (mode == 2)
                 ? 1 + (int)csprng_bounded_or_die((uint32_t)(PR - 1))
                 : a;
      cnt++;
    }
    poly s = syndrome(e); // Niederreiter: 暗号文 s = H e
    int f;
    if (code)
      f = decode_wild(g, s, cand, MAXC);
    else
      f = decode(g, s, 1, (mode == 0) ? 1 : PR - 1, cand, MAXC);

    if (tr < show) {
      printf("=== 試行 %d: g の次数 %d, 台の長さ n=%d, 符号 %s ===\n", tr + 1,
             t, n, code ? "wild Γ(L,g^(p-1))" : "Γ(L,g)");
      print_syndrome(s, SYN.d);
      print_errvec(e, "元の誤りベクトル e");
      if (code) {
        poly s3, keep = SYN;
        SYN = pmul(keep, g); // g^p を法とする直接計算と、s からの持ち上げを照合
        poly s3d = syndrome(e);
        SYN = keep;
        if (wild_lift(g, s, &s3))
          printf(
              "  g^p を法とするシンドロームの検算 (持ち上げ vs 直接計算): %s\n",
              psub(s3, s3d).d < 0 ? "一致" : "不一致");
      }
      if (f < 0)
        printf("  復号: シンドロームが不可逆 (g が既約でない/無平方でない)\n");
      else {
        printf("  このシンドロームから復号できた誤りベクトルの数: %d\n", f);
        for (int c = 0; c < f; c++) {
          if (memcmp(cand[c], e, sizeof(int) * n) == 0)
            printf("  候補 %d: 元の誤りベクトル e と一致\n", c + 1);
          else {
            char ttl[64];
            snprintf(ttl, sizeof ttl, "候補 %d (e と不一致)", c + 1);
            print_errvec(cand[c], ttl);
          }
        }
      }
    }
    if (f < 0) {
      nonin++;
      continue;
    }
    hist[f > 3 ? 3 : f]++;
    int hit = 0;
    for (int c = 0; c < f; c++)
      if (memcmp(cand[c], e, sizeof(int) * n) == 0)
        hit = 1;
    if (hit && f == 1)
      okc++;
    else if (hit)
      amb++;
    else
      fail++;
  }
  double sec = (double)(clock() - t0) / CLOCKS_PER_SEC;
  char note[200];
  if (code)
    snprintf(note, sizeof note,
             "wild: w <= floor(pt/2) = %d なら一意復号が保証される (符号の次元 "
             ">= n-%d*%d)",
             PR * t / 2, (PR - 1) * m, t);
  else {
    double pred = 1.0;
    for (int i = 0; i < t + 1 - w; i++)
      pred /= Q;
    snprintf(note, sizeof note, "論文の予測成功率 1-1/q^(t+1-w)=%.6f",
             1.0 - pred);
  }
  printf("q=%d^%d t=%d w=%d mode=%d sign=%d g=%s code=%s: 成功=%d "
         "曖昧(候補複数)=%d 失敗=%d s不可逆=%d (試行 %d)  %s\n",
         PR, m, t, w, mode, SIGN, gtype == 1 ? "既約" : "無平方",
         code ? "wild" : "通常", okc, amb, fail, nonin, trials, note);
  printf("復号できた誤りベクトルの数の分布: 0個=%d 1個=%d 2個=%d 3個以上=%d\n",
         hist[0], hist[1], hist[2], hist[3]);
  printf("経過時間 %.2f 秒 (n=%d)\n", sec, n);
  csprng_close();
  return 0;
}
