// 素体 F_P 上の無平方Goppa符号 Gamma(L,g) (m=1) の
// 通常のユークリッドの互除法(鍵方程式)+Forneyの公式による復号。
// gpatterson_p.c の phi トリックと違い、誤りの値は各位置でバラバラでよい。
// その代わり訂正半径は t=deg(g) ではなく floor(t/2) に戻る(標準BCH/RS並み)。
//
// 使い方: ./goppa_fp_euclid P t w trials
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXD 20000
#define MAXN 9000

static int P;
static inline int md(long a) {
  a %= P;
  if (a < 0)
    a += P;
  return (int)a;
}
static int ipow(int a, long e) {
  long r = 1, b = md(a);
  while (e) {
    if (e & 1)
      r = r * b % P;
    b = b * b % P;
    e >>= 1;
  }
  return (int)r;
}
static int inv(int a) { return ipow(a, P - 2); }

typedef struct {
  int d;
  int c[MAXD];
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
  v = md(v);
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
    r.c[i] = md((long)(i <= a.d ? a.c[i] : 0) + (i <= b.d ? b.c[i] : 0));
  r.d = m;
  ptrim(&r);
  return r;
}
static poly psub(poly a, poly b) {
  poly r = pzero();
  int m = a.d > b.d ? a.d : b.d;
  for (int i = 0; i <= m; i++)
    r.c[i] = md((long)(i <= a.d ? a.c[i] : 0) - (i <= b.d ? b.c[i] : 0));
  r.d = m;
  ptrim(&r);
  return r;
}
static poly pscale(poly a, int s) {
  poly r = pzero();
  s = md(s);
  if (s == 0 || a.d < 0)
    return r;
  for (int i = 0; i <= a.d; i++)
    r.c[i] = md((long)a.c[i] * s);
  r.d = a.d;
  ptrim(&r);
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
  for (int i = 0; i <= a.d; i++)
    for (int j = 0; j <= b.d; j++)
      r.c[i + j] = (int)((r.c[i + j] + (long)a.c[i] * b.c[j]) % P);
  r.d = a.d + b.d;
  ptrim(&r);
  return r;
}
static void pdivmod(poly a, poly b, poly *q, poly *r) {
  poly Q = pzero(), R = a;
  int ib = inv(b.c[b.d]);
  while (R.d >= b.d) {
    int c = md((long)R.c[R.d] * ib);
    int sh = R.d - b.d;
    Q.c[sh] = c;
    if (Q.d < sh)
      Q.d = sh;
    for (int i = 0; i <= b.d; i++)
      R.c[i + sh] = md(R.c[i + sh] - (long)c * b.c[i]);
    ptrim(&R);
  }
  ptrim(&Q);
  *q = Q;
  *r = R;
}
static poly pmod(poly a, poly g) {
  poly q, r;
  pdivmod(a, g, &q, &r);
  return r;
}
static int peval(poly a, int x) {
  long r = 0;
  for (int i = a.d; i >= 0; i--)
    r = (r * x + a.c[i]) % P;
  return (int)r;
}
static poly pderiv(poly a) {
  poly r = pzero();
  for (int i = 1; i <= a.d; i++)
    r.c[i - 1] = md((long)a.c[i] * i);
  r.d = a.d - 1;
  ptrim(&r);
  return r;
}
static poly pgcd(poly a, poly b) {
  while (b.d >= 0) {
    poly t = pmod(a, b);
    a = b;
    b = t;
  }
  return a;
}

static int n;
static int Ls[MAXN], gL[MAXN];
static poly qL[MAXN];
static void setup_code(poly g) {
  int t = g.d;
  n = 0;
  for (int a = 0; a < P; a++) {
    int gv = peval(g, a);
    if (gv == 0)
      continue;
    Ls[n] = a;
    gL[n] = gv;
    poly q = pzero();
    q.c[t - 1] = g.c[t];
    for (int j = t - 1; j >= 1; j--)
      q.c[j - 1] = md(g.c[j] + (long)a * q.c[j]);
    q.d = t - 1;
    ptrim(&q);
    qL[n] = q;
    n++;
  }
}
static poly syndrome(const int *e) {
  poly s = pzero();
  for (int i = 0; i < n; i++)
    if (e[i]) {
      int f = md(-(long)e[i] * inv(gL[i]));
      s = padd(s, pscale(qL[i], f));
    }
  return s;
}

/* 鍵方程式 sigma*S = omega (mod g) をユークリッドの互除法で解く。
   deg(sigma)<=floor(t/2), deg(omega)<deg(sigma) となる最初の時点で止める。 */
static int key_equation(poly g, poly S, int t, poly *sigma, poly *omega) {
  if (S.d < 0) {
    *sigma = pconst(1);
    *omega = pzero();
    return 1;
  }
  poly r0 = g, r1 = S;
  poly v0 = pzero(), v1 = pconst(1);
  int limit = (t - 1) / 2;
  while (r1.d > limit) {
    poly q, r;
    pdivmod(r0, r1, &q, &r);
    poly v2 = psub(v0, pmul(q, v1));
    r0 = r1;
    r1 = r;
    v0 = v1;
    v1 = v2;
  }
  *sigma = v1;
  *omega = r1;
  return (sigma->d >= 0);
}

static void pick(int *dst, int cnt, int n_) {
  int *tmp = malloc(sizeof(int) * n_);
  for (int i = 0; i < n_; i++)
    tmp[i] = i;
  for (int i = 0; i < cnt; i++) {
    int j = i + rand() % (n_ - i);
    int t = tmp[i];
    tmp[i] = tmp[j];
    tmp[j] = t;
    dst[i] = tmp[i];
  }
  free(tmp);
}
static poly random_squarefree_g(int t) {
  for (;;) {
    poly g = pzero();
    for (int i = 0; i < t; i++)
      g.c[i] = rand() % P;
    g.c[t] = 1;
    g.d = t;
    poly gd = pderiv(g);
    poly h = pgcd(g, gd);
    if (h.d == 0)
      return g;
  }
}

int main(int argc, char **argv) {
  P = argc > 1 ? atoi(argv[1]) : 8191;
  int t = argc > 2 ? atoi(argv[2]) : 100;
  int w = argc > 3 ? atoi(argv[3]) : t / 2;
  int trials = argc > 4 ? atoi(argv[4]) : 50;
  srand(argc > 5 ? atoi(argv[5]) : 12345);

  int okc = 0, amb = 0, fail = 0;
  for (int tr = 0; tr < trials; tr++) {
    poly g = random_squarefree_g(t);
    setup_code(g);
    int e[MAXN] = {0};
    int pos[MAXN];
    pick(pos, w, n);
    for (int i = 0; i < w; i++)
      e[pos[i]] = 1 + rand() % (P - 1); /* バラバラな値 */
    poly S = syndrome(e);
    poly sigma, omega;
    if (!key_equation(g, S, t, &sigma, &omega)) {
      fail++;
      continue;
    }
    int erec[MAXN] = {0};
    poly sigd = pderiv(sigma);
    int ok = 1, cnt = 0;
    for (int i = 0; i < n; i++) {
      if (peval(sigma, Ls[i]) == 0) {
        int sd = peval(sigd, Ls[i]);
        if (sd == 0) {
          ok = 0;
          break;
        }
        int val = md((long)peval(omega, Ls[i]) * inv(sd));
        erec[i] = val;
        cnt++;
      }
    }
    if (!ok || cnt != sigma.d) {
      fail++;
      continue;
    }
    if (memcmp(e, erec, sizeof(int) * n) == 0)
      okc++;
    else
      amb++;
  }
  printf("P=%d t=%d w=%d (保証半径=floor(t/2)=%d): 成功=%d 不一致=%d "
         "復号失敗=%d (試行%d)\n",
         P, t, w, t / 2, okc, amb, fail, trials);
  return 0;
}
