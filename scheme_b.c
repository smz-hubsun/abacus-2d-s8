// ABACUS scheme B. Single spin, real AO, integer occupancy. All matrices in Ry.
#define _GNU_SOURCE
#include <complex.h>
#include <errno.h>
#include <limits.h>
#include <ctype.h>
#include <fftw3.h>
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#define check(x)                                                               \
  do {                                                                         \
    if (!(x)) {                                                                \
      fprintf(stderr, "failed %s line %d\n", #x, __LINE__);                    \
      exit(2);                                                                 \
    }                                                                          \
  } while (0)
typedef double complex Z;
typedef struct {
  int r[3];
  double *a;
} Block;
typedef struct {
  int count;
  Block b[32768];
} Real;
typedef struct {
  double k[3];
} K;
static Real H, S, V, W, S2;
static int n, o, nn, na, offset[512], atom[4096], mesh[3], dim, ng;
static double A[3][3], pos[512][3], shift;
static char elem[512][12];
static const double ry = 13.605698;
static FILE *file(const char *p, const char *m) {
  FILE *f = fopen(p, m);
  if (!f)
    perror(p);
  check(f);
  return f;
}
static void *mem(size_t m, size_t s) {
  void *p = calloc(m, s);
  check(p);
  return p;
}
static double *block(Real *d, int x, int y, int z, int make) {
  for (int i = 0; i < d->count; i++) {
    Block *b = d->b + i;
    if (b->r[0] == x && b->r[1] == y && b->r[2] == z)
      return b->a;
  }
  if (!make)
    return NULL;
  check(d->count < 32768);
  Block *b = d->b + d->count++;
  *b = (Block){{x, y, z}, mem(nn, sizeof(double))};
  return b->a;
}
static int at_end(const char *end) {
  while (isspace((unsigned char)*end))
    ++end;
  return *end == 0;
}
static int integer_arg(const char *text) {
  char *end;
  errno = 0;
  long value = strtol(text, &end, 10);
  check(!errno && end != text && at_end(end) && value >= INT_MIN && value <= INT_MAX);
  return (int)value;
}
static double positive_arg(const char *text) {
  char *end;
  errno = 0;
  double value = strtod(text, &end);
  check(!errno && end != text && at_end(end) && isfinite(value) && value > 0);
  return value;
}
static char *line(FILE *f) {
  static char buf[4096];
  while (fgets(buf, sizeof buf, f)) {
    buf[strcspn(buf, "#\n")] = 0;
    char *p = buf + strspn(buf, " \t\r");
    if (*p)
      return p;
  }
  check(0);
  return NULL;
}
static void skip(FILE *f) {
  int c;
  while ((c = fgetc(f)) != EOF) {
    if (c == 35) {
      while ((c = fgetc(f)) != EOF && c != 10)
        ;
      continue;
    }
    if (c > 32) {
      ungetc(c, f);
      break;
    }
  }
}
static void readcsr(Real *d, const char *path, const char *sizes) {
  FILE *f = file(path, "r");
  line(f);
  check(integer_arg(line(f)) == 1);
  check(integer_arg(line(f)) == 1);
  int N = integer_arg(line(f)), nr = integer_arg(line(f));
  check(nr > 0 && nr <= 32768);
  check(N > 0 && N < 4096 && (!n || N == n));
  n = N;
  nn = n * n;
  check(strstr(line(f), "user_defined_lattice"));
  double scale = positive_arg(line(f));
  for (int i = 0; i < 3; i++) {
    double v[3];
    check(sscanf(line(f), "%lf%lf%lf", v, v + 1, v + 2) == 3);
    for (int j = 0; j < 3; j++) {
      check(isfinite(v[j]));
      if (na)
        check(fabs(A[i][j] - v[j] * scale) < 1e-8);
      A[i][j] = v[j] * scale;
    }
  }
  char species[1024], counts[1024], width[1024], *s, *t, *u;
  snprintf(species, sizeof species, "%s", line(f));
  snprintf(counts, sizeof counts, "%s", line(f));
  snprintf(width, sizeof width, "%s", sizes);
  char *x = strtok_r(species, " \t", &s), *y = strtok_r(counts, " \t", &t),
       *z = strtok_r(width, ",", &u);
  int a = 0;
  while (x) {
    check(y && z);
    int count = integer_arg(y);
    int width_ao = integer_arg(z);
    check(count > 0 && count <= 510 && width_ao > 0 && width_ao <= n);
    for (int i = 0; i < count; i++) {
      check(a < 510 && strlen(x) < 12);
      if (na)
        check(!strcmp(elem[a], x));
      strcpy(elem[a], x);
      offset[a + 1] = offset[a] + width_ao;
      check(offset[a + 1] <= n);
      for (int j = offset[a]; j < offset[a + 1]; j++)
        atom[j] = a;
      a++;
    }
    x = strtok_r(NULL, " \t", &s);
    y = strtok_r(NULL, " \t", &t);
    z = strtok_r(NULL, ",", &u);
  }
  check(!y && !z && offset[a] == n && (!na || na == a));
  check(strstr(line(f), "Direct"));
  for (int i = 0; i < a; i++) {
    double v[3];
    check(sscanf(line(f), "%lf%lf%lf", v, v + 1, v + 2) == 3);
    for (int j = 0; j < 3; j++) {
      check(isfinite(v[j]));
      if (na)
        check(fabs(pos[i][j] - v[j]) < 1e-8);
      pos[i][j] = v[j];
    }
  }
  na = a;
  int r[3], m;
  check(sscanf(line(f), "%d%d%d%d", r, r + 1, r + 2, &m) == 4);
  for (int l = 0; l < nr; l++) {
    if (l)
      check(fscanf(f, "%d%d%d%d", r, r + 1, r + 2, &m) == 4);
    check(m >= 0 && m <= nn && (dim == 3 || !r[2]));
    skip(f);
    double *b = block(d, *r, r[1], r[2], 1), *v = mem(m + 1, sizeof(double));
    int *col = mem(m + 1, sizeof(int));
    for (int j = 0; j < m; j++)
      check(fscanf(f, "%lf", v + j) == 1 && isfinite(v[j]));
    skip(f);
    for (int j = 0; j < m; j++)
      check(fscanf(f, "%d", col + j) == 1 && col[j] >= 0 && col[j] < n);
    skip(f);
    int start, end;
    check(fscanf(f, "%d", &start) == 1 && !start);
    for (int i = 0; i < n; i++) {
      check(fscanf(f, "%d", &end) == 1 && end >= start && end <= m);
      while (start < end) {
        b[i + n * col[start]] = v[start];
        start++;
      }
    }
    check(start == m);
    free(col);
    free(v);
  }
  char token[2];
  check(fscanf(f, "%1s", token) == EOF);
  check(!ferror(f) && !fclose(f));
}
static void dv(const char *path) {
  FILE *f = file(path, "rb");
  int h[7];
  size_t m;
  while ((m = fread(h, 1, sizeof h, f))) {
    check(m == sizeof h && (dim == 3 || h[4] == 0));
    int i = h[0], j = h[1];
    check(i >= 0 && i < na && j >= 0 && j < na &&
          offset[i + 1] - offset[i] == h[5] &&
          offset[j + 1] - offset[j] == h[6]);
    double *b = block(&V, h[2], h[3], h[4], 1);
    for (int a = offset[i]; a < offset[i + 1]; a++)
      for (int c = offset[j]; c < offset[j + 1]; c++)
        check(fread(b + a + n * c, 8, 1, f) == 1 && isfinite(b[a + n * c]));
  }
  check(V.count && feof(f) && !ferror(f));
  check(!ferror(f) && !fclose(f));
}
static Z *matrix(size_t m) { return mem(m, sizeof(Z)); }
static void herm(Z *h, int m) {
  for (int i = 0; i < m; i++)
    for (int j = 0; j <= i; j++) {
      Z v = .5 * (h[i + j * m] + conj(h[j + i * m]));
      h[i + j * m] = v;
      h[j + i * m] = conj(v);
    }
}
static Z *bloch(Real *d, K k) {
  Z *h = matrix(nn);
  for (int i = 0; i < d->count; i++) {
    Block b = d->b[i];
    double a = 0;
    for (int j = 0; j < 3; j++)
      a += b.r[j] * k.k[j];
    Z w = cexp(I * 2 * M_PI * a);
    for (int j = 0; j < nn; j++)
      h[j] += w * b.a[j];
  }
  herm(h, n);
  return h;
}
extern void zhegv_(int *, char *, char *, int *, Z *, int *, Z *, int *,
                   double *, Z *, int *, double *, int *);
extern void zheev_(char *, char *, int *, Z *, int *, double *, Z *, int *,
                   double *, int *);
static void diag(int m, Z *h, Z *s, double *e, int vec) {
  int l = 70 * m, err, it = 1;
  char job = vec ? 'V' : 'N';
  Z *w = matrix(l);
  double *r = mem(3 * m, 8);
  if (s) {
    Z *b = matrix(m * m);
    memcpy(b, s, m * m * sizeof(Z));
    zhegv_(&it, &job, "L", &m, h, &m, b, &m, e, w, &l, r, &err);
    free(b);
  } else
    zheev_(&job, "L", &m, h, &m, e, w, &l, r, &err);
  check(!err && isfinite(e[0]) && isfinite(e[m - 1]));
  free(w);
  free(r);
}
static Z *mul(int m, int l, int p, Z *a, int t, Z *b, int u) {
  Z *c = matrix(m * l), one = 1, zero = 0;
  extern void zgemm_(char *, char *, int *, int *, int *, Z *, Z *, int *, Z *,
                     int *, Z *, Z *, int *);
  int lda = t ? p : m, ldb = u ? l : p;
  zgemm_(t ? "C" : "N", u ? "C" : "N", &m, &l, &p, &one, a, &lda, b, &ldb,
         &zero, c, &m);
  return c;
}
// U=S Cocc. Return full covariant B in original nonorthogonal basis.
static Z *solve(K k, double *edge, double *bands) {
  Z *h = bloch(&H, k), *s = bloch(&S, k), *w = bloch(&W, k), *c = matrix(nn);
  memcpy(c, h, nn * sizeof(Z));
  double e[n];
  diag(n, c, s, e, 1);
  check(e[o] > e[o - 1]);
  Z *wc = mul(n, o, n, w, 0, c, 0), *d = mul(o, o, n, c, 1, wc, 0);
  free(w);
  free(wc);
  if (edge) {
    double ew[o];
    diag(o, d, NULL, ew, 0);
    edge[0] = e[o - 1];
    edge[1] = e[o];
    edge[2] = ew[o - 1];
    free(h);
    h = NULL;
  } else {
    Z *v = bloch(&V, k), *u = mul(n, o, n, s, 0, c, 0),
      *vc = mul(n, o, n, v, 0, c, 0), *t = mul(o, o, n, c, 1, vc, 0);
    for (int i = 0; i < o * o; i++)
      d[i] += t[i];
    for (int i = 0; i < o; i++)
      d[i + i * o] += shift - e[i];
    Z *ud = mul(n, o, o, u, 0, d, 0);
    for (int i = 0; i < n * o; i++)
      ud[i] = .5 * ud[i] - vc[i];
    Z *y = mul(n, n, o, ud, 0, u, 1);
    for (int i = 0; i < nn; i++)
      h[i] += v[i] + 2 * y[i];
    herm(h, n);
    free(t);
    free(u);
    free(v);
    free(vc);
    free(ud);
    free(y);
    if (bands) {
      memcpy(c, h, nn * sizeof(Z));
      diag(n, c, s, bands, 0);
    }
  }
  free(s);
  free(c);
  free(d);
  return h;
}

static K grid(int i, int m, int l) {
  return (K){
      {(double)(i / l / m) / m, (double)(i / l % m) / m, (double)(i % l) / l}};
}
static double dist(int i, int j, int x, int y, int z) {
  double r[3] = {x, y, z}, sum = 0;
  for (int a = 0; a < 3; a++) {
    double v = 0;
    for (int b = 0; b < 3; b++)
      v += (r[b] + pos[j][b] - pos[i][b]) * A[b][a];
    sum += v * v;
  }
  return sqrt(sum);
}
static void save(Real *d, char op, const char *folder) {
  char name[1024];
  snprintf(name, sizeof name, "%s/OUT.ABACUS/data-%cR-sparse_SPIN0.csr", folder,
           op);
  FILE *f = file(name, "w");
  fprintf(
      f, "STEP: 0\nMatrix Dimension of %c(R): %d\nMatrix number of %c(R): %d\n",
      op, n, op, d->count);
  double err = 0;
  for (int l = 0; l < d->count; l++) {
    Block b = d->b[l];
    int x = *b.r, y = b.r[1], z = b.r[2];
    double *a = b.a, *rev = block(d, -x, -y, -z, 0);
    check(rev);
    int count = 0, p[n + 1];
    p[0] = 0;
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        err = fmax(err, fabs(a[i + j * n] - rev[j + i * n]));
        if (fabs(a[i + j * n]) > 1e-14)
          count++;
      }
      p[i + 1] = count;
    }
    fprintf(f, "%d %d %d %d\n", x, y, z, count);
    if (!count)
      continue;
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        if (fabs(a[i + j * n]) > 1e-14)
          fprintf(f, "%.15g ", a[i + j * n]);
    fputc('\n', f);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        if (fabs(a[i + j * n]) > 1e-14)
          fprintf(f, "%d ", j);
    fputc('\n', f);
    for (int i = 0; i <= n; i++)
      fprintf(f, "%d ", p[i]);
    fputc('\n', f);
  }
  check(!ferror(f) && !fclose(f));
  printf("%c antisym %.4g\n", op, err);
  check(err < 1e-8);
}
static void xyz(const char *folder) {
  char name[1024];
  snprintf(name, sizeof name, "%s/model.xyz", folder);
  FILE *f = file(name, "w");
  fprintf(f, "%d\nLattice=\"", na);
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      fprintf(f, "%.14g ", A[i][j]);
  fprintf(f, "\" Properties=species:S:1:pos:R:3 pbc=\"T T T\"\n");
  for (int i = 0; i < na; i++) {
    fprintf(f, "%s", elem[i]);
    for (int a = 0; a < 3; a++) {
      double v = 0;
      for (int b = 0; b < 3; b++)
        v += pos[i][b] * A[b][a];
      fprintf(f, " %.14g", v);
    }
    fputc('\n', f);
  }
  check(!ferror(f) && !fclose(f));
}
static void spec(const char *path, K *k, int m, double *e) {
  FILE *f = file(path, "w");
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < 3; j++)
      fprintf(f, "%.13g ", k[i].k[j]);
    for (int j = 0; j < n; j++)
      fprintf(f, "%.14g ", e[i * n + j] * ry);
    fputc('\n', f);
  }
  check(!ferror(f) && !fclose(f));
}
#ifdef ABACUS_SCHEME_B
#define main abacus_scheme_b
#endif
int main(int argc, char **argv) {
  const char *ranks = getenv("OMPI_COMM_WORLD_SIZE");
  check(!ranks || integer_arg(ranks) == 1);
  const char *pmi = getenv("PMI_SIZE");
  check(!pmi || integer_arg(pmi) == 1);
  if (argc < 13) {
    fprintf(stderr,
            "usage: abacus --scheme-b G_H G_S weak_H weak_S dv.bin AOcounts nocc dimension "
            "SCFgrid FFTgrid path.txt radii... (last saved)\n");
    return 1;
  }
  setbuf(stdout, NULL);
  double start = omp_get_wtime();
  dim = integer_arg(argv[8]);
  o = integer_arg(argv[7]);
  char *sep = strchr(argv[9], 'x'); if (sep) *sep=0;
  int g = integer_arg(argv[9]), gy=sep ? integer_arg(sep+1) : g, m = integer_arg(argv[10]), l = dim == 2 ? 1 : m,
      gl = dim == 2 ? 1 : g;
  check((dim == 2 || dim == 3) && gy > 0 && gy < 100 && (dim==2 || gy==g) && g > 0 && g < 100 && m >= 2 && m <= 128);
  for (int arg = 12; arg < argc; ++arg)
    positive_arg(argv[arg]);
  mesh[0] = mesh[1] = m;
  mesh[2] = l;
  ng = m * m * l;
  readcsr(&H, argv[1], argv[6]);
  readcsr(&S, argv[2], argv[6]);
  readcsr(&W, argv[3], argv[6]);
  readcsr(&S2, argv[4], argv[6]);
  dv(argv[5]);
  check(o > 0 && o < n);
  double ds = 0;
  for (int side = 0; side < 2; side++) {
    Real *a = side ? &S : &S2, *b = side ? &S2 : &S;
    for (int i = 0; i < a->count; i++) {
      Block t = a->b[i];
      double *y = block(b, t.r[0], t.r[1], t.r[2], 0);
      for (int j = 0; j < nn; j++)
        ds = fmax(ds, fabs(t.a[j] - (y ? y[j] : 0)));
    }
  }
  printf("AO %d overlap mismatch %.3g\n", n, ds);
  check(ds < 1e-7);
  FILE *f = file(argv[11], "r");
  K *k = mem(20005 + g * gy * gl, sizeof(K));
  int np = 0;
  char row[4096];
  while (fgets(row, sizeof row, f)) {
    check(strchr(row, '\n') || feof(f));
    if (at_end(row))
      continue;
    check(np < 20000);
    double *q = k[np].k;
    char extra;
    check(sscanf(row, "%lf%lf%lf %c", q, q+1, q+2, &extra) == 3);
    check(isfinite(q[0]) && isfinite(q[1]) && isfinite(q[2]));
    check(dim == 3 || fabs(q[2]) < 1.e-12);
    ++np;
  }
  check(!ferror(f) && feof(f) && np);
  check(!ferror(f) && !fclose(f));
  int nk = np + g * gy * gl;
  for (int i = np; i < nk; i++)
    k[i] = dim == 2 ? (K){{(double)((i-np)/gy)/g,(double)((i-np)%gy)/gy,0.}} : grid(i - np, g, gl);
  double ev = -1e6, ec = 1e6, ew = -1e6;
#pragma omp parallel for reduction(max : ev, ew) reduction(min : ec)           \
    schedule(dynamic)
  for (int i = np; i < nk; i++) {
    double a[3];
    solve(k[i], a, NULL);
    ev = fmax(ev, a[0]);
    ec = fmin(ec, a[1]);
    ew = fmax(ew, a[2]);
  }
  check(ec > ev);
  shift = ev - ew;
  printf("KS gap %.9g shift %.9g eV in %.3fs\n", (ec - ev) * ry, shift * ry,
         omp_get_wtime() - start);
  if (dim == 3) {
    double *grid_e = mem((nk - np) * n, 8);
#pragma omp parallel for schedule(dynamic)
    for (int i = np; i < nk; i++)
      free(solve(k[i], NULL, grid_e + (i - np) * n));
    spec("grid_B.dat", k + np, nk - np, grid_e);
    free(grid_e);
  }
  int nq = np + 5;
  for (int i = np; i < nq; i++)
    k[i] =
        (K){{.117 + i * .063 - floor(.117 + i * .063), .077 + (i - np) * .1253,
             dim == 3 ? .097 + (i - np) * .081 : 0}};
  double *e = mem((size_t)nq * n, 8);
#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < nq; i++)
    free(solve(k[i], NULL, e + i * n));
  spec("direct.dat", k, nq, e);
  printf("direct %.3fs\n", omp_get_wtime() - start);
  Z *fft = matrix(ng * (size_t)nn);
#pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < ng; i++) {
    int j =
        (((m - i / l / m) % m) * m + (m - i / l % m) % m) * l + (l - i % l) % l;
    if (i > j)
      continue;
    Z *h = solve(grid(i, m, l), NULL, NULL);
    for (int p = 0; p < nn; p++) {
      fft[(size_t)i * nn + p] = h[p] / ng;
      if (i != j)
        fft[(size_t)j * nn + p] = conj(h[p]) / ng;
    }
    free(h);
  }
  fftw_plan plan = fftw_plan_many_dft(3, mesh, nn, fft, NULL, nn, 1, fft, NULL,
                                      nn, 1, FFTW_FORWARD, FFTW_ESTIMATE);
  check(plan);
  fftw_execute(plan);
  fftw_destroy_plan(plan);
  double norm = 0, im = 0;
  for (size_t j = 0; j < (size_t)ng * nn; j++) {
    double a = creal(fft[j]);
    norm += a * a;
    im = fmax(im, fabs(cimag(fft[j])));
  }
  printf("FFT %.3fs imaginary %.3g\n", omp_get_wtime() - start, im);
  check(im < 1e-9);
  double shortest = 1e6;
  for (int i = -3; i <= 3; i++)
    for (int j = -3; j <= 3; j++)
      for (int z = -3; z <= 3; z++)
        if ((i || j || z) && (dim == 3 || !z))
          shortest = fmin(shortest, dist(0, 0, i * m, j * m, z * l));
  FILE *scan = file("scan.csv", "w");
  fprintf(scan, "radius_A,norm_fraction,edge_meV,near_meV,max20_meV,points\n");
  for (int arg = 12; arg < argc; arg++) {
    double cut = positive_arg(argv[arg]);
    check(cut > 0 && 2 * cut < shortest);
    Real out = {0};
    double mass = 0;
    int iz = dim == 3 ? l + 1 : 0;
    for (int x = -m - 1; x <= m + 1; x++)
      for (int y = -m - 1; y <= m + 1; y++)
        for (int z = -iz; z <= iz; z++) {
          Z *a = fft + (size_t)((((x + 2 * m) % m) * m + (y + 2 * m) % m) * l +
                                (z + 2 * l) % l) *
                           nn;
          double *b = NULL;
          for (int i = 0; i < na; i++)
            for (int j = 0; j < na; j++)
              if (dist(i, j, x, y, z) <= cut + 1e-9) {
                if (!b)
                  b = block(&out, x, y, z, 1);
                for (int p = offset[i]; p < offset[i + 1]; p++)
                  for (int q = offset[j]; q < offset[j + 1]; q++) {
                    double v = creal(a[p + q * n]);
                    b[p + q * n] = v;
                    mass += v * v;
                  }
              }
        }
    check(mass <= norm * 1.00000001);
    double *res = mem((size_t)nq * n, 8);
    double edge = 0, near = 0, wide = 0;
    int count = 0;
#pragma omp parallel for reduction(max : edge, near, wide)                     \
    reduction(+ : count) schedule(dynamic)
    for (int i = 0; i < nq; i++) {
      if (arg < argc - 1 && i < np && n > 200 && i % 12)
        continue;
      Z *h = bloch(&out, k[i]), *s = bloch(&S, k[i]);
      diag(n, h, s, res + i * n, 0);
      free(h);
      free(s);
      count++;
      for (int j = 0; j < n; j++) {
        int b = j >= o ? j - o : o - 1 - j;
        double err = fabs(res[i * n + j] - e[i * n + j]) * ry * 1000;
        if (!b)
          edge = fmax(edge, err);
        if (b < 3)
          near = fmax(near, err);
        if (b < 10)
          wide = fmax(wide, err);
      }
    }
    printf(
        "cut %.2f edge %.5g 6 bands %.5g 20 bands %.5g meV %d points %.3fs\n",
        cut, edge, near, wide, count, omp_get_wtime() - start);
    fprintf(scan, "%.6g,%.15g,%.9g,%.9g,%.9g,%d\n", cut, mass / norm, edge,
            near, wide, count);
    check(fflush(scan) == 0);
    if (arg == argc - 1) {
      mkdir("OUT.ABACUS", 0755);
      xyz(".");
      save(&out, 'H', ".");
      save(&S, 'S', ".");
      spec("reload_target.dat", k, nq, res);
    }
    free(res);
    for (int i = 0; i < out.count; i++)
      free(out.b[i].a);
  }
  check(!ferror(scan) && !fclose(scan));
  printf("total %.3fs\n", omp_get_wtime() - start);
  return 0;
}
