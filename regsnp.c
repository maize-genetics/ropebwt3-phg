/* regsnp.c -- per-region variant calls of assembled haplotypes against the reference, located by the panel lift.
 *
 * For every (haplotype, region) pair:
 *  1. Locate: lift points of contig <hap>_<chrom> that map to the reference chromosome within --flank of the region,
 *     chained (DP, look-back 50; steps need dr > 0, d(o*c) > 0, d(o*c) <= 3 dr + 30 kb; score +1 per anchor minus
 *     min(1, |d(o*c) - dr| / 20 kb)) for both orientations; the longer chain sets the orientation. >= --min-run chain
 *     anchors are needed left and right of the region; the haplotype interval runs from the nearest chain anchor left
 *     of the region to the nearest right of it (+ the k-mer). Interval longer than -m (1 Mb) -> missing.
 *  2. Align: chain anchors between those two are fixed points (an exact k-mer in both sequences, checked); each gap
 *     between consecutive anchors is aligned globally with ksw2 two-piece affine and AnchorWave scoring as in asmqc.c
 *     (match 2, mismatch 4, gaps 4+2l and 80+l in AnchorWave units; band |lr - la| + 200). When the AnchorWave penalty
 *     of the alignment exceeds deleting the reference piece and inserting the haplotype piece, the gap becomes that
 *     replacement (a deletion and an insertion). When (lr + la) x band exceeds -c, exact 21-mers unique in both pieces
 *     are chained (longest increasing) as extra fixed points and the pieces between them aligned the same way; a piece
 *     still too big is a replacement if one side is < 50 bp, else not aligned (missing).
 *  3. Call: SNPs (mismatch runs split), indels left-aligned only through the matching bases before them in this
 *     alignment (keeps a matched anchor base), >= 50 bp symbolic <DEL>/<INS> (length; FNV-1a hash of the inserted
 *     sequence). Positions where either base is N are not aligned. Calls and aligned intervals clipped to the region.
 * Outputs PREFIX.calls.tsv, PREFIX.intervals.tsv, PREFIX.cells.tsv (status, orientation, window, alignment blocks
 * clipped to the region), PREFIX.timing.tsv. All cut-offs are first choices.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <unistd.h>
#include <fcntl.h>
#include <time.h>
#include <pthread.h>
#include "lift.h"
#include "kthread.h"
#include "ketopt.h"
#define HAVE_KALLOC
#include "kalloc.h"
#include "ksw2.h"

#define RS_K 50          // lift anchor length (panel lift k)
#define RS_LARGE 50
#define RS_A 2
#define RS_MIS 4
#define RS_GO1 4
#define RS_GE1 2
#define RS_GO2 80
#define RS_GE2 1
#define RS_W 200

static double rs_now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9; }

/* ---------------- FASTA by .fai, random access with pread ---------------- */
typedef struct { char *name; int64_t len, off; int lb, lw; } rs_faie_t;
typedef struct { int fd; int n; rs_faie_t *e; } rs_fai_t;
static int rs_cmp_faie(const void *a, const void *b) { return strcmp(((const rs_faie_t*)a)->name, ((const rs_faie_t*)b)->name); }
static rs_fai_t *rs_fai_open(const char *fa, const char *name, const char *fai_dir)
{
	char buf[4096], line[8192]; FILE *fp; rs_fai_t *f; int m = 0;
	snprintf(buf, sizeof(buf), "%s.fai", fa);
	if (access(buf, R_OK) != 0 && fai_dir) snprintf(buf, sizeof(buf), "%s/%s.fai", fai_dir, name);
	if ((fp = fopen(buf, "r")) == 0) { fprintf(stderr, "[E::regsnp] no .fai for %s (%s)\n", fa, buf); return 0; }
	f = (rs_fai_t*)calloc(1, sizeof(rs_fai_t));
	while (fgets(line, sizeof(line), fp)) {
		char nm[1024]; long long ln, off; int lb, lw;
		if (sscanf(line, "%1023s %lld %lld %d %d", nm, &ln, &off, &lb, &lw) != 5) continue;
		if (f->n == m) { m = m? m * 2 : 64; f->e = (rs_faie_t*)realloc(f->e, m * sizeof(rs_faie_t)); }
		f->e[f->n].name = strdup(nm), f->e[f->n].len = ln, f->e[f->n].off = off, f->e[f->n].lb = lb, f->e[f->n].lw = lw, f->n++;
	}
	fclose(fp);
	qsort(f->e, f->n, sizeof(rs_faie_t), rs_cmp_faie);
	if ((f->fd = open(fa, O_RDONLY)) < 0) { fprintf(stderr, "[E::regsnp] cannot open %s\n", fa); return 0; }
	return f;
}
static const rs_faie_t *rs_fai_get(const rs_fai_t *f, const char *name)
{
	rs_faie_t k; k.name = (char*)name;
	return (const rs_faie_t*)bsearch(&k, f->e, f->n, sizeof(rs_faie_t), rs_cmp_faie);
}
static int64_t rs_fai_fetch(const rs_fai_t *f, const rs_faie_t *e, int64_t s, int64_t t, char **out) // upper case, [s,t)
{
	int64_t b0, b1, i, j; char *raw;
	if (s < 0) s = 0;
	if (t > e->len) t = e->len;
	if (t <= s) { *out = (char*)calloc(1, 1); return 0; }
	b0 = e->off + (s / e->lb) * e->lw + s % e->lb, b1 = e->off + ((t - 1) / e->lb) * e->lw + (t - 1) % e->lb + 1;
	raw = (char*)malloc(b1 - b0 + 1);
	if (pread(f->fd, raw, b1 - b0, b0) != b1 - b0) { free(raw); *out = 0; return -1; }
	for (i = j = 0; i < b1 - b0; ++i) {
		char c = raw[i];
		if (c == '\n' || c == '\r') continue;
		raw[j++] = c >= 'a' && c <= 'z'? c - 32 : c;
	}
	raw[j] = 0; *out = raw;
	return j;
}
static void rs_revcomp(char *s, int64_t l)
{
	int64_t i;
	for (i = 0; i < l / 2; ++i) { char c = s[i]; s[i] = s[l - 1 - i]; s[l - 1 - i] = c; }
	for (i = 0; i < l; ++i) {
		char c = s[i];
		s[i] = c == 'A'? 'T' : c == 'C'? 'G' : c == 'G'? 'C' : c == 'T'? 'A' : 'N';
	}
}

/* ---------------- inputs ---------------- */
typedef struct { char *chrom, *name; int64_t s, e; } rs_reg_t;
typedef struct { int64_t r, c; } rs_pt_t;
typedef struct { int64_t n; rs_pt_t *p; } rs_pts_t;   // one (haplotype, chromosome): same-chromosome points sorted by r
typedef struct {
	int n_hap, n_reg, n_chr, ref_idx;
	char **hap, **chr;
	rs_fai_t **fa;
	rs_reg_t *reg;
	int *reg_chr;
	rs_pts_t *pts;          // [hap * n_chr + chr]
	int64_t flank, cells, max_ivl; int min_run, uniq, one_sided; int64_t wide; double win_id, gap_id; int64_t n_masked_bp; int64_t *n_drop_c, *n_drop_r, *n_kept;
	// per task results
	char **out_calls, **out_ivl, **out_cell;
	uint8_t *done; long next_out, n_task; FILE *fc, *fi, *fs; pthread_mutex_t out_lock;
	double *t_loc, *t_fetch, *t_aln, *t_call; // per thread
} rs_ctx_t;

static int rs_cmp_pt(const void *a, const void *b)
{
	const rs_pt_t *x = (const rs_pt_t*)a, *y = (const rs_pt_t*)b;
	return x->r < y->r? -1 : x->r > y->r? 1 : x->c < y->c? -1 : x->c > y->c;
}

/* ---------------- string buffer ---------------- */
typedef struct { size_t l, m; char *s; } rs_str_t;
static void rs_puts(rs_str_t *b, const char *s, size_t n)
{
	if (b->l + n + 1 > b->m) { b->m = (b->l + n + 1) * 2; b->s = (char*)realloc(b->s, b->m); }
	memcpy(b->s + b->l, s, n); b->l += n; b->s[b->l] = 0;
}
static void rs_printf(rs_str_t *b, const char *fmt, ...) __attribute__((format(printf, 2, 3)));
#include <stdarg.h>
static void rs_printf(rs_str_t *b, const char *fmt, ...)
{
	va_list ap; int n; char tmp[1024];
	va_start(ap, fmt); n = vsnprintf(tmp, sizeof(tmp), fmt, ap); va_end(ap);
	if (n < (int)sizeof(tmp)) { rs_puts(b, tmp, n); return; }
	{ char *x = (char*)malloc(n + 1); va_start(ap, fmt); vsnprintf(x, n + 1, fmt, ap); va_end(ap); rs_puts(b, x, n); free(x); }
}

/* ---------------- alignment ops ---------------- */
typedef struct { int64_t len; char op; } rs_op_t;   // '=', 'X', 'I', 'D', 'U' (unaligned: ref and hap advance, missing)
typedef struct { int64_t n, m; rs_op_t *a; } rs_ops_t;
static void rs_op_push(rs_ops_t *o, char op, int64_t len)
{
	if (len <= 0) return;
	if (o->n && o->a[o->n - 1].op == op) { o->a[o->n - 1].len += len; return; }
	if (o->n == o->m) { o->m = o->m? o->m * 2 : 64; o->a = (rs_op_t*)realloc(o->a, o->m * sizeof(rs_op_t)); }
	o->a[o->n].op = op, o->a[o->n].len = len, o->n++;
}
static inline uint8_t rs_nt4(char c) { return c == 'A'? 0 : c == 'C'? 1 : c == 'G'? 2 : c == 'T'? 3 : 4; }
static inline int64_t rs_gapcost(int64_t l) { int64_t c1 = RS_GO1 + RS_GE1 * l, c2 = RS_GO2 + RS_GE2 * l; return l <= 0? 0 : c1 < c2? c1 : c2; }

// align R[0,lr) with A[0,la) into ops; returns 1 aligned, 2 replacement, 0 too big (caller decides)
static int rs_align_gap(const char *R, int64_t lr, const char *A, int64_t la, int64_t cells, rs_ops_t *o)
{
	static const int8_t mat[25] = { RS_A,-(RS_MIS-RS_A),-(RS_MIS-RS_A),-(RS_MIS-RS_A),-1, -(RS_MIS-RS_A),RS_A,-(RS_MIS-RS_A),-(RS_MIS-RS_A),-1,
		-(RS_MIS-RS_A),-(RS_MIS-RS_A),RS_A,-(RS_MIS-RS_A),-1, -(RS_MIS-RS_A),-(RS_MIS-RS_A),-(RS_MIS-RS_A),RS_A,-1, -1,-1,-1,-1,-1 };
	int64_t w = (lr > la? lr - la : la - lr) + RS_W, i, j, k;
	uint8_t *t, *q; ksw_extz_t ez;
	if (lr == 0) { rs_op_push(o, 'I', la); return 1; }
	if (la == 0) { rs_op_push(o, 'D', lr); return 1; }
	if (lr > INT32_MAX / 4 || la > INT32_MAX / 4 || (lr + la) * (2 * w + 1) > cells) return 0;
	t = (uint8_t*)malloc(lr + la + 2), q = t + lr + 1;
	for (i = 0; i < lr; ++i) t[i] = rs_nt4(R[i]);
	for (i = 0; i < la; ++i) q[i] = rs_nt4(A[i]);
	memset(&ez, 0, sizeof(ez));
	ksw_extd2_sse(0, (int)la, q, (int)lr, t, 5, mat, RS_GO1, RS_GE1 - RS_A / 2, RS_GO2, RS_GE2 - RS_A / 2, (int)w, -1, 0, 0, &ez);
	if (ez.score <= KSW_NEG_INF / 2 || ez.n_cigar == 0 || (RS_A / 2) * (lr + la) - ez.score > rs_gapcost(lr) + rs_gapcost(la)) {
		kfree(0, ez.cigar); free(t);
		rs_op_push(o, 'D', lr); rs_op_push(o, 'I', la);
		return 2;
	}
	for (k = 0, i = j = 0; k < ez.n_cigar; ++k) {
		int op = ez.cigar[k] & 0xf, len = ez.cigar[k] >> 4, z;
		if (op == 0) { for (z = 0; z < len; ++z, ++i, ++j) rs_op_push(o, R[i] == A[j] ? '=' : 'X', 1); }
		else if (op == 1) { rs_op_push(o, 'I', len); j += len; }
		else if (op == 2) { rs_op_push(o, 'D', len); i += len; }
	}
	kfree(0, ez.cigar); free(t);
	return 1;
}


/* ---------------- second-level seeding inside a gap too big for one banded alignment ----------------
 * exact k-mers (k = RS_SK) unique in both pieces, longest increasing chain; pieces between consecutive seeds are aligned
 * with rs_align_gap; a piece still too big becomes a replacement when one side < RS_LARGE, else not aligned (U/V). */
#define RS_SK 21
typedef struct { uint64_t x; int64_t p; } rs_km_t;
static int rs_cmp_km(const void *a, const void *b) { const rs_km_t *u = (const rs_km_t*)a, *v = (const rs_km_t*)b; return u->x < v->x? -1 : u->x > v->x? 1 : u->p < v->p? -1 : u->p > v->p; }
static int64_t rs_kmers(const char *s, int64_t l, rs_km_t **out)
{
	int64_t i, n = 0, k = 0; uint64_t x = 0, mask = (1ULL << (2 * RS_SK)) - 1; rs_km_t *a = (rs_km_t*)malloc((l + 1) * sizeof(rs_km_t));
	for (i = 0; i < l; ++i) {
		uint8_t c = rs_nt4(s[i]);
		if (c > 3) { k = 0; x = 0; continue; }
		x = (x << 2 | c) & mask;
		if (++k >= RS_SK) a[n].x = x, a[n].p = i - RS_SK + 1, ++n;
	}
	qsort(a, n, sizeof(rs_km_t), rs_cmp_km);
	{ // keep unique
		int64_t m = 0, j;
		for (i = 0; i < n; i = j) { for (j = i + 1; j < n && a[j].x == a[i].x; ++j); if (j - i == 1) a[m++] = a[i]; }
		n = m;
	}
	*out = a; return n;
}
static int rs_cmp_pt2(const void *a, const void *b);
static void rs_gap(const char *R, int64_t lr, const char *A, int64_t la, int64_t cells, rs_ops_t *o, int depth, int64_t *n_rep, int64_t *n_big, int64_t *big_lr, int64_t *big_la)
{
	int ret = rs_align_gap(R, lr, A, la, cells, o);
	rs_km_t *kr, *ka; int64_t nr_, na_, i, j, n = 0, *tails, *tid, *prv, m = 0, best;
	rs_pt_t *pr;
	if (ret == 2) { ++*n_rep; return; }
	if (ret == 1) return;
	if (depth == 0) {
		nr_ = rs_kmers(R, lr, &kr); na_ = rs_kmers(A, la, &ka);
		pr = (rs_pt_t*)malloc((nr_ < na_? nr_ : na_) * sizeof(rs_pt_t) + 16);
		for (i = j = 0; i < nr_ && j < na_;) {
			if (kr[i].x < ka[j].x) ++i; else if (kr[i].x > ka[j].x) ++j;
			else { pr[n].r = kr[i].p, pr[n].c = ka[j].p, ++n; ++i, ++j; }
		}
		free(kr); free(ka);
		qsort(pr, n, sizeof(rs_pt_t), rs_cmp_pt2);
		tails = (int64_t*)malloc((n + 1) * 8 * 3), tid = tails + n + 1, prv = tid + n + 1;
		for (i = 0; i < n; ++i) { // LIS on c (strictly increasing), r already increasing
			int64_t lo = 0, hi = m;
			while (lo < hi) { int64_t mid = (lo + hi) / 2; if (pr[tid[mid]].c < pr[i].c) lo = mid + 1; else hi = mid; }
			tid[lo] = i; prv[i] = lo > 0? tid[lo - 1] : -1; if (lo == m) ++m;
		}
		if (m >= 2) {
			int64_t *ch = (int64_t*)malloc(m * 8), k = m - 1, pr_r = 0, pr_h = 0;
			for (best = tid[m - 1]; best >= 0; best = prv[best]) ch[k--] = best;
			for (k = 0; k < m; ++k) {
				int64_t ar = pr[ch[k]].r, ah = pr[ch[k]].c;
				if (ar < pr_r || ah < pr_h) continue; // overlapping seed
				rs_gap(R + pr_r, ar - pr_r, A + pr_h, ah - pr_h, cells, o, 1, n_rep, n_big, big_lr, big_la);
				rs_op_push(o, '=', RS_SK); pr_r = ar + RS_SK, pr_h = ah + RS_SK;
			}
			rs_gap(R + pr_r, lr - pr_r, A + pr_h, la - pr_h, cells, o, 1, n_rep, n_big, big_lr, big_la);
			free(ch); free(tails); free(pr);
			return;
		}
		free(tails); free(pr);
	}
	++*n_big; if (lr + la > *big_lr + *big_la) *big_lr = lr, *big_la = la;
	if (lr < RS_LARGE || la < RS_LARGE) { rs_op_push(o, 'D', lr); rs_op_push(o, 'I', la); ++*n_rep; }
	else { rs_op_push(o, 'U', lr); rs_op_push(o, 'V', la); }
}
static int rs_cmp_pt2(const void *a, const void *b)
{
	const rs_pt_t *x = (const rs_pt_t*)a, *y = (const rs_pt_t*)b;
	return x->r < y->r? -1 : x->r > y->r? 1 : x->c < y->c? -1 : x->c > y->c;
}

/* ---------------- chain ---------------- */
static int64_t rs_chain(const rs_pt_t *p, int64_t n, int o, int64_t *idx, double *f, int64_t *pr)
{
	int64_t i, j, best = -1, m = 0;
	for (i = 0; i < n; ++i) {
		f[i] = 1.0, pr[i] = -1;
		for (j = i - 50 > 0? i - 50 : 0; j < i; ++j) {
			int64_t dr = p[i].r - p[j].r, dc = o * (p[i].c - p[j].c), d; double s;
			if (dr <= 0 || dc <= 0 || dc > 3 * dr + 30000) continue;
			d = dc > dr? dc - dr : dr - dc;
			s = f[j] + 1.0 - (d / 20000.0 < 1.0? d / 20000.0 : 1.0);
			if (s > f[i]) f[i] = s, pr[i] = j;
		}
		if (best < 0 || f[i] > f[best]) best = i;
	}
	for (i = best; i >= 0; i = pr[i]) idx[m++] = i;
	for (i = 0; i < m / 2; ++i) { int64_t x = idx[i]; idx[i] = idx[m - 1 - i]; idx[m - 1 - i] = x; }
	return m;
}

static int rs_cmp_i64(const void *a, const void *b) { int64_t x = *(const int64_t*)a, y = *(const int64_t*)b; return x < y? -1 : x > y; }
static uint64_t rs_fnv(const char *s, int64_t l) { uint64_t h = 1469598103934665603ULL; int64_t i; for (i = 0; i < l; ++i) h ^= (uint8_t)s[i], h *= 1099511628211ULL; return h; }

typedef struct { int64_t pos, opos; int64_t len; char type; char *ref, *alt, *ins; } rs_var_t; // opos: anchor before the left shift // pos: chrom 0-based anchor/SNP

static void rs_task(void *data, long jid, int tid)
{
	rs_ctx_t *c = (rs_ctx_t*)data;
	int h = jid % c->n_hap, ri = jid / c->n_hap, ci = c->reg_chr[ri];
	const rs_reg_t *g = &c->reg[ri];
	int64_t R0 = g->s, R1 = g->e, RL = R1 - R0, i, j, k;
	rs_str_t sc = {0,0,0}, si = {0,0,0}, sv = {0,0,0};
	double t0 = rs_now(), t1;
	const char *status = "aligned"; char ori = '.';
	int64_t I0 = -1, I1 = -1, n_anchor = 0, n_seg = 0, n_rep = 0, n_big = 0, nl = 0, nr = 0, big_lr = 0, big_la = 0, n_masked_div = 0;
	char *R = 0, *H = 0, ctg[1024];
	rs_ops_t ops = {0,0,0};
	int64_t (*sg)[2] = 0; int nsg = 0, msg = 0; // between-anchor gaps (reference, relative to the alignment start)
	int64_t rL = 0, hL = 0; // alignment start in reference (chrom) and in H
	snprintf(ctg, sizeof(ctg), "%s_%s", c->hap[h], g->chrom);
	if (h == c->ref_idx) {  // the reference against itself: identity
		const rs_faie_t *e = rs_fai_get(c->fa[h], ctg);
		if (e == 0) e = rs_fai_get(c->fa[h], g->chrom);
		t1 = rs_now(); c->t_loc[tid] += t1 - t0; t0 = t1;
		rs_fai_fetch(c->fa[h], e, R0, R1, &H);
		rL = R0, hL = 0; I0 = R0, I1 = R1; ori = '+'; status = "ref";
		rs_op_push(&ops, '=', RL);
		R = strdup(H);
		t1 = rs_now(); c->t_fetch[tid] += t1 - t0; t0 = t1;
		snprintf(ctg, sizeof(ctg), "%s", e->name);
	} else {
		const rs_pts_t *P = &c->pts[h * c->n_chr + ci];
		int64_t a0, a1, n, m1, m2, *ix1, *ix2, *pr, *idx, L = -1, Rr = -1;
		double *f;
		rs_pt_t *w;
		{ int pass; int64_t fl = c->flank;
		ix1 = 0; f = 0;
		for (pass = 0; pass < 2; ++pass) { // second pass (-X): wider flank window when the first finds no run on a side
			if (pass == 1) { if (!c->wide || (nl >= c->min_run && nr >= c->min_run)) break; fl = c->wide; free(ix1); free(f); nl = nr = 0; L = Rr = -1; }
			for (a0 = 0, a1 = P->n; a0 < a1;) { int64_t mid = (a0 + a1) / 2; if (P->p[mid].r < R0 - fl) a0 = mid + 1; else a1 = mid; }
			for (a1 = a0; a1 < P->n && P->p[a1].r < R1 + fl; ++a1);
			n = a1 - a0; w = P->p + a0;
			ix1 = (int64_t*)malloc((n + 1) * 8 * 3), ix2 = ix1 + n + 1, pr = ix2 + n + 1; f = (double*)malloc((n + 1) * sizeof(double));
			m1 = n? rs_chain(w, n, 1, ix1, f, pr) : 0;
			m2 = n? rs_chain(w, n, -1, ix2, f, pr) : 0;
			idx = m2 > m1? ix2 : ix1; m1 = m2 > m1? m2 : m1; ori = n? (idx == ix2? '-' : '+') : '.';
			for (k = 0; k < m1; ++k) {
				if (w[idx[k]].r < R0) ++nl, L = k;
				else if (w[idx[k]].r >= R1) { if (Rr < 0) Rr = k; ++nr; }
			}
		} }
		t1 = rs_now(); c->t_loc[tid] += t1 - t0; t0 = t1;
		if (!((nl >= c->min_run && nr >= c->min_run) || (c->one_sided && ((nl >= c->one_sided && nr >= 1) || (nr >= c->one_sided && nl >= 1))))) status = "no_run";
		else {
			int64_t cL = w[idx[L]].c, cR = w[idx[Rr]].c;
			const rs_faie_t *e = rs_fai_get(c->fa[h], ctg), *er;
			if (e == 0) e = rs_fai_get(c->fa[h], g->chrom);
			I0 = ori == '+'? cL : cR; I1 = ori == '+'? cR + RS_K : cL + RS_K;
			if (e == 0) status = "no_contig";
			else if (I1 <= I0) status = "bad_interval";
			else if (I1 - I0 > c->max_ivl) status = "too_long";
			else {
				int64_t rS = w[idx[L]].r, rE = w[idx[Rr]].r + RS_K, lh, pr_r = -1, pr_h = -1;
				er = rs_fai_get(c->fa[c->ref_idx], g->chrom);
				if (er == 0) { char t2[1024]; snprintf(t2, sizeof(t2), "%s_%s", c->hap[c->ref_idx], g->chrom); er = rs_fai_get(c->fa[c->ref_idx], t2); }
				rs_fai_fetch(c->fa[c->ref_idx], er, rS, rE, &R);
				lh = rs_fai_fetch(c->fa[h], e, I0, I1, &H);
				if (ori == '-') rs_revcomp(H, lh);
				snprintf(ctg, sizeof(ctg), "%s", e->name);
				t1 = rs_now(); c->t_fetch[tid] += t1 - t0; t0 = t1;
				rL = rS, hL = 0;
				// fixed points: chain anchors L..Rr, exact and non-overlapping
				for (k = L; k <= Rr; ++k) {
					int64_t ar = w[idx[k]].r - rS, ah = ori == '+'? w[idx[k]].c - I0 : I1 - (w[idx[k]].c + RS_K);
					if (ar < 0 || ah < 0 || ar + RS_K > rE - rS || ah + RS_K > lh) continue;
					if (pr_r >= 0 && (ar < pr_r + RS_K || ah < pr_h + RS_K)) continue;
					if (memcmp(R + ar, H + ah, RS_K) != 0) { if (k == L || k == Rr) break; continue; }
					if (pr_r >= 0) {
						int64_t lr = ar - (pr_r + RS_K), la = ah - (pr_h + RS_K); int ret;
						++n_seg;
						int64_t nb0 = n_big; (void)ret;
						rs_gap(R + pr_r + RS_K, lr, H + pr_h + RS_K, la, c->cells, &ops, 0, &n_rep, &n_big, &big_lr, &big_la);
						if (n_big > nb0) { int64_t z; for (z = 0; z < ops.n; ++z) if (ops.a[z].op == 'U') { status = "partial"; break; } }
					} else if (k != L) break;
					if (pr_r >= 0) { if (nsg == msg) { msg = msg? msg * 2 : 64; sg = (int64_t(*)[2])realloc(sg, msg * sizeof(*sg)); } sg[nsg][0] = pr_r + RS_K, sg[nsg][1] = ar, ++nsg; }
					rs_op_push(&ops, '=', RS_K); ++n_anchor;
					pr_r = ar, pr_h = ah;
				}
				if (n_anchor < 2 || pr_r + RS_K != rE - rS) { status = "bad_anchor"; ops.n = 0; }
				t1 = rs_now(); c->t_aln[tid] += t1 - t0; t0 = t1;
			}
		}
		free(ix1); free(f);
	}
	// ---- calls ----
	if (ops.n) { // an insertion holding N (assembly gap) next to a deletion: both not aligned (the haplotype sequence there is unknown)
		int64_t qq = 0;
		for (k = 0; k < ops.n; ++k) {
			if (ops.a[k].op == 'I' && memchr(H + qq, 'N', ops.a[k].len)) {
				if (k + 1 < ops.n && ops.a[k + 1].op == 'D') ops.a[k].op = 'V', ops.a[k + 1].op = 'U';
				else if (k > 0 && ops.a[k - 1].op == 'D') ops.a[k].op = 'V', ops.a[k - 1].op = 'U';
			}
			if (ops.a[k].op != 'D' && ops.a[k].op != 'U') qq += ops.a[k].len;
		}
	}
	if (ops.n) {
		int64_t r = 0, q = 0, prev_eq = 0, bstart = 0, nv = 0, mv = 0, *mask = 0, nm = 0, mm = 0;
		if (c->win_id > 0) { // diverged-block mask: 100-bp windows with identity < win_id, gaps with identity < gap_id
			int64_t LR = 0, x, y, *pe, *pd; int32_t *eq, *den; uint8_t *mk; int64_t rr = 0, run = 0;
			for (k = 0; k < ops.n; ++k) if (ops.a[k].op != 'I' && ops.a[k].op != 'V') LR += ops.a[k].len;
			eq = (int32_t*)calloc(LR + 1, 4); den = (int32_t*)calloc(LR + 1, 4); mk = (uint8_t*)calloc(LR + 1, 1);
			for (k = 0; k < ops.n; ++k) {
				char op = ops.a[k].op; int64_t len = ops.a[k].len;
				if (op == '=') { for (x = 0; x < len; ++x) eq[rr + x] = den[rr + x] = 1; rr += len; }
				else if (op == 'X') { for (x = 0; x < len; ++x) den[rr + x] = 1; rr += len; }
				else if (op == 'D') { if (len < RS_LARGE) for (x = 0; x < len; ++x) den[rr + x] = 1; rr += len; }
				else if (op == 'U') rr += len;
				else if (op == 'I' && len < RS_LARGE) den[rr > 0? rr - 1 : 0] += (int32_t)len;
			}
			pe = (int64_t*)calloc(LR + 1, 8); pd = (int64_t*)calloc(LR + 1, 8);
			for (x = 0; x < LR; ++x) pe[x + 1] = pe[x] + eq[x], pd[x + 1] = pd[x] + den[x];
			for (x = 0; x + 100 <= LR; ++x) {
				int64_t E = pe[x + 100] - pe[x], Dn = pd[x + 100] - pd[x];
				if (Dn >= 50 && E < c->win_id * Dn) { for (y = x; y < x + 100; ++y) mk[y] = 1; }
			}
			for (k = 0; k < nsg; ++k) {
				int64_t E = pe[sg[k][1]] - pe[sg[k][0]], Dn = pd[sg[k][1]] - pd[sg[k][0]];
				if (Dn >= 20 && E < c->gap_id * Dn) for (y = sg[k][0]; y < sg[k][1]; ++y) mk[y] = 1;
			}
			for (x = 0; x < LR; ++x) if (mk[x]) {
				if (nm == mm) { mm = mm? mm * 2 : 1024; mask = (int64_t*)realloc(mask, mm * 8); }
				mask[nm++] = rL + x; ++run;
			}
			n_masked_div += run;
			free(eq); free(den); free(mk); free(pe); free(pd);
		}
		int64_t ivs[4096][2]; int niv = 0, in_blk = 0;  // aligned blocks (reference, chrom coords), before region clipping
		rs_var_t *v = 0;
		rs_str_t blk = {0,0,0};
		for (k = 0; k < ops.n; ++k) {
			char op = ops.a[k].op; int64_t len = ops.a[k].len;
			if (op == 'U' || op == 'V') { // not aligned
				if (op == 'U') { if (in_blk && niv < 4096) ivs[niv - 1][1] = rL + r; in_blk = 0; r += len; }
				else q += len;
				prev_eq = 0; continue;
			}
			if (!in_blk && niv < 4096) { ivs[niv][0] = rL + r; ivs[niv][1] = rL + r; ++niv; in_blk = 1; bstart = r; }
			if (op == '=' || op == 'X') {
				for (i = 0; i < len; ++i) {
					char a = R[r + i], b = H[q + i];
					if (a == 'N' || b == 'N') { if (nm == mm) { mm = mm? mm * 2 : 64; mask = (int64_t*)realloc(mask, mm * 8); } mask[nm++] = rL + r + i; }
					else if (op == 'X') {
						if (nv == mv) { mv = mv? mv * 2 : 64; v = (rs_var_t*)realloc(v, mv * sizeof(rs_var_t)); }
						v[nv].pos = v[nv].opos = rL + r + i, v[nv].len = 1, v[nv].type = 'S';
						v[nv].ref = (char*)malloc(2), v[nv].alt = (char*)malloc(2), v[nv].ins = 0;
						v[nv].ref[0] = a, v[nv].ref[1] = 0, v[nv].alt[0] = b, v[nv].alt[1] = 0; ++nv;
					}
				}
				r += len, q += len; prev_eq = op == '='? len : 0;
			} else if (op == 'D' || op == 'I') {
				int64_t lim = prev_eq - 1, p = r, sh = 0;
				char *S = 0;
				if (op == 'D') {
					while (sh < lim && p - 1 > bstart && R[p - 1] == R[p + len - 1]) --p, ++sh;
					if (p - 1 < bstart) p = r;
				} else {
					S = (char*)malloc(len + 1); memcpy(S, H + q, len); S[len] = 0;
					if (memchr(S, 'N', len)) { int z; for (z = 0; z < 2; ++z) { if (nm == mm) { mm = mm? mm * 2 : 64; mask = (int64_t*)realloc(mask, mm * 8); } mask[nm++] = rL + r - 1 + z; } }
					while (sh < lim && p - 1 > bstart && R[p - 1] == S[len - 1]) { memmove(S + 1, S, len - 1); S[0] = R[p - 1]; --p; ++sh; }
				}
				if (p - 1 >= 0) {
					if (nv == mv) { mv = mv? mv * 2 : 64; v = (rs_var_t*)realloc(v, mv * sizeof(rs_var_t)); }
					v[nv].pos = rL + p - 1, v[nv].opos = rL + r - 1, v[nv].len = len, v[nv].ins = 0;
					if (op == 'D') {
						v[nv].type = len >= RS_LARGE? 'D' : 'd';
						if (len >= RS_LARGE) { v[nv].ref = (char*)malloc(2); v[nv].ref[0] = R[p - 1]; v[nv].ref[1] = 0; v[nv].alt = strdup("<DEL>"); }
						else { v[nv].ref = (char*)malloc(len + 2); memcpy(v[nv].ref, R + p - 1, len + 1); v[nv].ref[len + 1] = 0; v[nv].alt = (char*)malloc(2); v[nv].alt[0] = R[p - 1]; v[nv].alt[1] = 0; }
					} else {
						v[nv].type = len >= RS_LARGE? 'I' : 'i';
						v[nv].ref = (char*)malloc(2); v[nv].ref[0] = R[p - 1]; v[nv].ref[1] = 0;
						if (len >= RS_LARGE) { v[nv].alt = strdup("<INS>"); v[nv].ins = S; S = 0; }
						else { v[nv].alt = (char*)malloc(len + 2); v[nv].alt[0] = R[p - 1]; memcpy(v[nv].alt + 1, S, len); v[nv].alt[len + 1] = 0; }
					}
					++nv;
				}
				free(S);
				if (op == 'D') r += len; else q += len;
				prev_eq = 0;
			}
		}
		if (in_blk) ivs[niv - 1][1] = rL + r;
		if (nm > 1) qsort(mask, nm, sizeof(int64_t), rs_cmp_i64);
		// drop calls that touch a masked / N position or straddle the region ends, and mask their whole span, so the
		// aligned intervals never hold part of a dropped call (repeat until stable); then clip intervals and write
		{
			int64_t cl[8192][2]; int ncl = 0, u, iter; uint8_t *drop = (uint8_t*)calloc(nv + 1, 1);
			#define RS_NEED(i, ns, ne) do { if (v[i].type == 'S') ns = v[i].pos, ne = v[i].pos + 1; \
				else if (v[i].type == 'd' || v[i].type == 'D') ns = v[i].pos, ne = v[i].pos + 1 + v[i].len; else ns = v[i].pos, ne = v[i].pos + 2; } while (0)
			for (iter = 0; iter < 4; ++iter) {
				int changed = 0;
				if (nm > 1) qsort(mask, nm, sizeof(int64_t), rs_cmp_i64);
				for (i = 0; i < nv; ++i) {
					int64_t ns, ne, x; int bad = 0;
					if (drop[i]) continue;
					RS_NEED(i, ns, ne);
					if (ne <= R0 || ns >= R1) continue;                         // outside the region: not written anyway
					if ((ns < R0 && ne > R0) || (ns < R1 && ne > R1)) bad = 1;   // straddles a region end
					{ int64_t ms = ns < v[i].opos? ns : v[i].opos, me = ne + (v[i].opos - v[i].pos); if (me < ne) me = ne; // shifted and original span
					  if (!bad && (ms < R0 || me > R1) && !(me <= R0 || ms >= R1)) bad = 1;
					  if (!bad && nm) { int64_t lo = 0, hi = nm; while (lo < hi) { int64_t md = (lo + hi) / 2; if (mask[md] < ms) lo = md + 1; else hi = md; } if (lo < nm && mask[lo] < me) bad = 1; } }
					if (!bad && v[i].ins && strchr(v[i].ins, 'N')) bad = 1;
					if (!bad && (strchr(v[i].ref, 'N') || (v[i].alt[0] != '<' && strchr(v[i].alt, 'N')))) bad = 1; // <INS> contains an N
					if (bad) {
						drop[i] = 1; changed = 1;
						int64_t ms = ns < v[i].opos? ns : v[i].opos, me = ne + (v[i].opos - v[i].pos); // shifted and original span
						if (me < ne) me = ne;
						for (x = ms > R0? ms : R0; x < (me < R1? me : R1); ++x) { if (nm == mm) { mm = mm? mm * 2 : 1024; mask = (int64_t*)realloc(mask, mm * 8); } mask[nm++] = x; }
					}
				}
				if (!changed) break;
			}
			if (nm > 1) qsort(mask, nm, sizeof(int64_t), rs_cmp_i64);
			for (u = 0; u < niv; ++u) {
				int64_t s = ivs[u][0] > R0? ivs[u][0] : R0, e = ivs[u][1] < R1? ivs[u][1] : R1, x;
				if (s >= e) continue;
				for (x = 0; x < nm; ++x) {
					if (mask[x] < s || mask[x] >= e) continue;
					if (mask[x] > s && ncl < 8192) cl[ncl][0] = s, cl[ncl][1] = mask[x], ++ncl;
					s = mask[x] + 1;
				}
				if (s < e && ncl < 8192) cl[ncl][0] = s, cl[ncl][1] = e, ++ncl;
			}
			for (u = 0; u < ncl; ++u) rs_printf(&si, "%s\t%s\t%s\t%ld\t%ld\n", g->name, c->hap[h], g->chrom, (long)cl[u][0] + 1, (long)cl[u][1]);
			for (i = 0; i < nv; ++i) {
				int64_t ns, ne; int ok = 0;
				RS_NEED(i, ns, ne);
				if (!drop[i]) for (u = 0; u < ncl; ++u) if (cl[u][0] <= ns && ne <= cl[u][1]) { ok = 1; break; }
				if (ok) {
					const char *ty = v[i].type == 'S'? "SNP" : v[i].type == 'd'? "del" : v[i].type == 'i'? "ins" : v[i].type == 'D'? "DEL" : "INS";
					rs_printf(&sv, "%s\t%s\t%s\t%ld\t%s\t%s\t%s\t%ld\t", g->name, c->hap[h], g->chrom, (long)v[i].pos + 1, v[i].ref, v[i].alt, ty, (long)v[i].len);
					if (v[i].type == 'I') { rs_printf(&sv, "%012llx\t", (unsigned long long)(rs_fnv(v[i].ins, v[i].len) & 0xffffffffffffULL)); rs_puts(&sv, v[i].ins, strlen(v[i].ins)); rs_puts(&sv, "\n", 1); }
					else rs_puts(&sv, "\t\n", 2);
				}
				free(v[i].ref); free(v[i].alt); free(v[i].ins);
			}
			free(drop);
			#undef RS_NEED
		}
		// blocks clipped to the region (region-relative reference start, H-relative start, cigar)
		{
			int64_t rr = 0, qq = 0, bs_r = -1, bs_q = -1; char tmp[64]; rs_str_t cg = {0,0,0};
			for (k = 0; k <= ops.n; ++k) {
				char op = k < ops.n? ops.a[k].op : 'U'; int64_t len = k < ops.n? ops.a[k].len : 0, a0 = rL + rr, a1;
				if (op == 'U' || op == 'V') {
					if (bs_r >= 0 && cg.l) { rs_printf(&blk, "%s%ld:%ld:%s", blk.l? ";" : "", (long)(bs_r - R0), (long)bs_q, cg.s); }
					bs_r = -1; cg.l = 0; if (cg.s) cg.s[0] = 0;
					if (op == 'U') rr += len; else qq += len;
					continue;
				}
				if (op == 'I') {
					if (a0 > R0 && a0 < R1 && bs_r >= 0) { snprintf(tmp, sizeof(tmp), "%ldI", (long)len); rs_puts(&cg, tmp, strlen(tmp)); }
					qq += len; continue;
				}
				a1 = a0 + len;
				{
					int64_t s = a0 > R0? a0 : R0, e = a1 < R1? a1 : R1;
					if (s < e) {
						if (bs_r < 0) { bs_r = s; bs_q = qq + (op == 'D'? 0 : s - a0); }
						snprintf(tmp, sizeof(tmp), "%ld%c", (long)(e - s), op); rs_puts(&cg, tmp, strlen(tmp));
					}
				}
				rr += len; if (op != 'D') qq += len;
			}
			free(cg.s);
		}
		rs_printf(&sc, "%s\t%s\t%s\t%c\t%s\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld:%ld:%ld\t%ld\t%s\n", g->name, c->hap[h], status, ori, ctg, (long)I0, (long)I1,
				  (long)nl, (long)nr, (long)n_anchor, (long)n_seg, (long)n_rep, (long)n_big, (long)big_lr, (long)big_la, (long)nv, blk.s? blk.s : "");
		free(blk.s); free(v); free(mask);
	} else rs_printf(&sc, "%s\t%s\t%s\t%c\t%s\t%ld\t%ld\t%ld\t%ld\t0\t0\t0\t0\t0\t\n", g->name, c->hap[h], status, ori, ctg, (long)I0, (long)I1, (long)nl, (long)nr);
	(void)j; (void)hL;
	free(ops.a); free(R); free(H); free(sg);
	__atomic_add_fetch(&c->n_masked_bp, n_masked_div, __ATOMIC_RELAXED);
	c->out_calls[jid] = sv.s; c->out_ivl[jid] = si.s; c->out_cell[jid] = sc.s;
	pthread_mutex_lock(&c->out_lock);   // stream: write every finished task once all earlier ones are written
	c->done[jid] = 1;
	while (c->next_out < c->n_task && c->done[c->next_out]) {
		long x = c->next_out++;
		if (c->out_calls[x]) fputs(c->out_calls[x], c->fc);
		if (c->out_ivl[x]) fputs(c->out_ivl[x], c->fi);
		if (c->out_cell[x]) fputs(c->out_cell[x], c->fs);
		free(c->out_calls[x]); free(c->out_ivl[x]); free(c->out_cell[x]);
		c->out_calls[x] = c->out_ivl[x] = c->out_cell[x] = 0;
	}
	pthread_mutex_unlock(&c->out_lock);
	c->t_call[tid] += rs_now() - t0;
}

typedef struct { rs_ctx_t *c; const rb3_lift_t *lf; char **lnames; int64_t n_lnames; int ref_rsid_base; } rs_load_t;
static int64_t rs_name_idx(char **names, int64_t n, const char *s) { int64_t i; for (i = 0; i < n; ++i) if (strcmp(names[i], s) == 0) return i; return -1; }
static int rs_cmp_u64(const void *a, const void *b) { uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b; return x < y? -1 : x > y; }
static int rs_in_sorted(const uint64_t *a, int64_t n, uint64_t x) { int64_t lo = 0, hi = n; while (lo < hi) { int64_t m = (lo + hi) / 2; if (a[m] < x) lo = m + 1; else hi = m; } return lo < n && a[lo] == x; }
/* one job per haplotype: same-chromosome points per chromosome, sorted by reference position. With c->uniq, drop anchors
 * whose (reference sequence, position) occurs more than once in this carrier (any of its contigs) and anchors whose
 * carrier position carries more than one reference position. */
static void rs_load_pts(void *data, long h, int tid)
{
	rs_load_t *L = (rs_load_t*)data; rs_ctx_t *c = L->c;
	char nm[1024]; int64_t i, ci, n_dup = 0, m_dup = 0, nk = 0; uint64_t *keys = 0, *dup = 0;
	size_t pl;
	(void)tid;
	if (h == c->ref_idx) return;
	snprintf(nm, sizeof(nm), "%s_", c->hap[h]); pl = strlen(nm);
	if (c->uniq) { // duplicate reference positions within the carrier
		int64_t s, n, tot = 0;
		for (s = 0; s < L->n_lnames; ++s) if (strncmp(L->lnames[s], nm, pl) == 0) { rb3_lift_seq_points(L->lf, s, &n); tot += n; }
		keys = (uint64_t*)malloc((tot + 1) * 8);
		for (s = 0; s < L->n_lnames; ++s) if (strncmp(L->lnames[s], nm, pl) == 0) {
			const rb3_liftpt_t *p = rb3_lift_seq_points(L->lf, s, &n);
			for (i = 0; i < n; ++i) keys[nk++] = (uint64_t)p[i].rsid << 40 | (uint64_t)p[i].rpos;
		}
		qsort(keys, nk, 8, rs_cmp_u64);
		for (i = 1; i < nk; ++i)
			if (keys[i] == keys[i - 1] && (n_dup == 0 || dup[n_dup - 1] != keys[i])) {
				if (n_dup == m_dup) { m_dup = m_dup? m_dup * 2 : 1024; dup = (uint64_t*)realloc(dup, m_dup * 8); }
				dup[n_dup++] = keys[i];
			}
		free(keys);
	}
	for (ci = 0; ci < c->n_chr; ++ci) {
		int64_t cs, rs, n, m = 0; const rb3_liftpt_t *p; rs_pts_t *P = &c->pts[h * c->n_chr + ci];
		snprintf(nm, sizeof(nm), "%s_%s", c->hap[h], c->chr[ci]); cs = rs_name_idx(L->lnames, L->n_lnames, nm);
		snprintf(nm, sizeof(nm), "%s_%s", c->hap[c->ref_idx], c->chr[ci]); rs = rs_name_idx(L->lnames, L->n_lnames, nm);
		P->n = 0, P->p = 0;
		if (cs < 0 || rs < 0) continue;
		p = rb3_lift_seq_points(L->lf, cs, &n);   // sorted by carrier position
		P->p = (rs_pt_t*)malloc((n + 1) * sizeof(rs_pt_t));
		for (i = 0; i < n; ++i) {
			if (p[i].rsid != rs) continue;
			if (c->uniq) {
				if ((i > 0 && p[i - 1].cpos == p[i].cpos) || (i + 1 < n && p[i + 1].cpos == p[i].cpos)) { c->n_drop_c[h] += 1; continue; }
				if (n_dup && rs_in_sorted(dup, n_dup, (uint64_t)p[i].rsid << 40 | (uint64_t)p[i].rpos)) { c->n_drop_r[h] += 1; continue; }
			}
			P->p[m].r = p[i].rpos, P->p[m].c = p[i].cpos, ++m;
		}
		P->n = m; c->n_kept[h] += m;
		qsort(P->p, m, sizeof(rs_pt_t), rs_cmp_pt);
	}
	free(dup);
}

int main_regsnp(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT; int ch, n_threads = 4, i, j;
	const char *asm_tsv = 0, *lift_fn = 0, *lens_fn = 0, *bed_fn = 0, *prefix = "regsnp", *fai_dir = 0, *only = 0;
	rs_ctx_t c; rb3_lift_t *lf; rs_load_t L; double T0, Tload, Trun; char line[8192];
	FILE *fp;
	memset(&c, 0, sizeof(c)); c.flank = 50000, c.cells = 400000000LL, c.min_run = 3, c.max_ivl = 1000000, c.uniq = 1, c.win_id = 0.85, c.gap_id = 0.80;
	while ((ch = ketopt(&o, argc, argv, 1, "a:L:l:b:o:t:F:w:c:r:H:m:US:X:i:g:", 0)) >= 0) {
		if (ch == 'a') asm_tsv = o.arg; else if (ch == 'L') lift_fn = o.arg; else if (ch == 'l') lens_fn = o.arg;
		else if (ch == 'b') bed_fn = o.arg; else if (ch == 'o') prefix = o.arg; else if (ch == 't') n_threads = atoi(o.arg);
		else if (ch == 'F') fai_dir = o.arg; else if (ch == 'w') c.flank = atol(o.arg); else if (ch == 'c') c.cells = atoll(o.arg);
		else if (ch == 'r') c.min_run = atoi(o.arg); else if (ch == 'm') c.max_ivl = atol(o.arg); else if (ch == 'U') c.uniq = 0; else if (ch == 'S') c.one_sided = atoi(o.arg); else if (ch == 'X') c.wide = atol(o.arg); else if (ch == 'i') c.win_id = atof(o.arg); else if (ch == 'g') c.gap_id = atof(o.arg); else if (ch == 'H') only = o.arg;
	}
	if (!asm_tsv || !lift_fn || !lens_fn || !bed_fn) {
		fprintf(stderr, "Usage: ropebwt3 regsnp [options] -a asm.tsv -L panel.lift -l panel.len.txt -b regions.bed\n");
		fprintf(stderr, "  -a FILE  TSV name<TAB>fasta; the first line is the reference (lift --ref-prefix name)\n");
		fprintf(stderr, "  -L FILE  ropebwt3 lift file    -l FILE  sequence names in lift order (first column)\n");
		fprintf(stderr, "  -b FILE  regions on the reference: chrom start(0-based) end name\n");
		fprintf(stderr, "  -F DIR   directory with NAME.fai for FASTAs without a .fai beside them\n");
		fprintf(stderr, "  -o STR   output prefix [regsnp]    -t INT threads [4]    -w INT flank for anchors [50000]\n");
		fprintf(stderr, "  -r INT   chain anchors needed on each side [3]    -c INT ksw2 cell cap [4e8]    -H STR only these haplotypes (comma list)\n");
		fprintf(stderr, "  -m INT   longest haplotype interval [1000000]\n");
		fprintf(stderr, "  -U       keep lift anchors that are not unique in the carrier (default: drop them)\n");
		fprintf(stderr, "  -S INT   also accept >= INT chain anchors on one side with >= 1 on the other [0 = off]\n");
		fprintf(stderr, "  -i FLOAT diverged-block mask: 100-bp windows below this identity are not aligned [0.85; 0 = off]\n");
		fprintf(stderr, "  -g FLOAT ... and between-anchor gaps below this identity [0.80]\n");
		fprintf(stderr, "  -X INT   retry cells without a run on a side with this flank window [0 = off]\n");
		return 1;
	}
	T0 = rs_now();
	// assemblies
	{
		int m = 0; fp = fopen(asm_tsv, "r");
		if (!fp) { fprintf(stderr, "[E::regsnp] cannot open %s\n", asm_tsv); return 1; }
		while (fgets(line, sizeof(line), fp)) {
			char nm[1024], fa[4096];
			if (sscanf(line, "%1023s %4095s", nm, fa) != 2) continue;
			if (c.n_hap > 0 && only) { char pat[1100]; snprintf(pat, sizeof(pat), ",%s,", nm); { char *ol = (char*)malloc(strlen(only) + 3); sprintf(ol, ",%s,", only); if (!strstr(ol, pat)) { free(ol); continue; } free(ol); } }
			if (c.n_hap == m) { m = m? m * 2 : 32; c.hap = (char**)realloc(c.hap, m * sizeof(char*)); c.fa = (rs_fai_t**)realloc(c.fa, m * sizeof(rs_fai_t*)); }
			c.hap[c.n_hap] = strdup(nm);
			if ((c.fa[c.n_hap] = rs_fai_open(fa, nm, fai_dir)) == 0) return 1;
			++c.n_hap;
		}
		fclose(fp); c.ref_idx = 0;
	}
	// regions
	{
		int m = 0, mc = 0; fp = fopen(bed_fn, "r");
		if (!fp) { fprintf(stderr, "[E::regsnp] cannot open %s\n", bed_fn); return 1; }
		while (fgets(line, sizeof(line), fp)) {
			char chr[1024], nm[1024]; long long s, e;
			if (sscanf(line, "%1023s %lld %lld %1023s", chr, &s, &e, nm) != 4) continue;
			if (c.n_reg == m) { m = m? m * 2 : 1024; c.reg = (rs_reg_t*)realloc(c.reg, m * sizeof(rs_reg_t)); c.reg_chr = (int*)realloc(c.reg_chr, m * sizeof(int)); }
			c.reg[c.n_reg].chrom = strdup(chr), c.reg[c.n_reg].name = strdup(nm), c.reg[c.n_reg].s = s, c.reg[c.n_reg].e = e;
			for (j = 0; j < c.n_chr; ++j) if (strcmp(c.chr[j], chr) == 0) break;
			if (j == c.n_chr) { if (c.n_chr == mc) { mc = mc? mc * 2 : 32; c.chr = (char**)realloc(c.chr, mc * sizeof(char*)); } c.chr[c.n_chr++] = strdup(chr); }
			c.reg_chr[c.n_reg++] = j;
		}
		fclose(fp);
	}
	// lift and its sequence names
	if ((lf = rb3_lift_restore(lift_fn)) == 0) { fprintf(stderr, "[E::regsnp] cannot read lift %s\n", lift_fn); return 1; }
	{
		int64_t m = 0; memset(&L, 0, sizeof(L)); fp = fopen(lens_fn, "r");
		if (!fp) { fprintf(stderr, "[E::regsnp] cannot open %s\n", lens_fn); return 1; }
		while (fgets(line, sizeof(line), fp)) {
			char nm[1024]; if (sscanf(line, "%1023s", nm) != 1) continue;
			if (L.n_lnames == m) { m = m? m * 2 : 1024; L.lnames = (char**)realloc(L.lnames, m * sizeof(char*)); }
			L.lnames[L.n_lnames++] = strdup(nm);
		}
		fclose(fp);
		if (L.n_lnames != rb3_lift_n_seq(lf)) fprintf(stderr, "[W::regsnp] %ld names in %s but %ld sequences in the lift\n", (long)L.n_lnames, lens_fn, (long)rb3_lift_n_seq(lf));
	}
	L.c = &c, L.lf = lf;
	c.pts = (rs_pts_t*)calloc(c.n_hap * c.n_chr, sizeof(rs_pts_t));
	c.n_drop_c = (int64_t*)calloc(c.n_hap, 8); c.n_drop_r = (int64_t*)calloc(c.n_hap, 8); c.n_kept = (int64_t*)calloc(c.n_hap, 8);
	kt_for(n_threads, rs_load_pts, &L, (long)c.n_hap);
	{ int64_t a1 = 0, a2 = 0, a3 = 0; for (i = 0; i < c.n_hap; ++i) a1 += c.n_kept[i], a2 += c.n_drop_c[i], a3 += c.n_drop_r[i];
	  fprintf(stderr, "[M::regsnp] same-chromosome lift anchors kept %ld; dropped: carrier position with > 1 reference position %ld, reference position > 1x in the carrier %ld\n", (long)a1, (long)a2, (long)a3); }
	Tload = rs_now() - T0;
	fprintf(stderr, "[M::regsnp] %d haplotypes, %d regions, %d chromosomes; load %.2f s\n", c.n_hap, c.n_reg, c.n_chr, Tload);
	// run
	{
		long n = (long)c.n_hap * c.n_reg;
		c.out_calls = (char**)calloc(n, sizeof(char*)); c.out_ivl = (char**)calloc(n, sizeof(char*)); c.out_cell = (char**)calloc(n, sizeof(char*));
		c.t_loc = (double*)calloc(n_threads, sizeof(double)); c.t_fetch = (double*)calloc(n_threads, sizeof(double));
		c.t_aln = (double*)calloc(n_threads, sizeof(double)); c.t_call = (double*)calloc(n_threads, sizeof(double));
		{
			char fn[4096];
			snprintf(fn, sizeof(fn), "%s.calls.tsv", prefix); c.fc = fopen(fn, "w");
			snprintf(fn, sizeof(fn), "%s.intervals.tsv", prefix); c.fi = fopen(fn, "w");
			snprintf(fn, sizeof(fn), "%s.cells.tsv", prefix); c.fs = fopen(fn, "w");
			fprintf(c.fc, "region\tassembly\tchrom\tpos\tref\talt\ttype\tlength\thash\tinserted\n");
			fprintf(c.fi, "region\tassembly\tchrom\tstart\tend\n");
			fprintf(c.fs, "region\tassembly\tstatus\torientation\tcontig\tinterval_start\tinterval_end\tleft_run\tright_run\tanchors\tsegments\treplaced\ttoo_big\tcalls_before_clip\tblocks\n");
			c.done = (uint8_t*)calloc(n, 1); c.n_task = n; c.next_out = 0; pthread_mutex_init(&c.out_lock, 0);
		}
		T0 = rs_now();
		kt_for(n_threads, rs_task, &c, n);
		Trun = rs_now() - T0;
		fclose(c.fc); fclose(c.fi); fclose(c.fs);
		{
			char fn[4096]; FILE *fs; double tl = 0, tf = 0, ta = 0, tc = 0; int64_t bp = 0;
			for (i = 0; i < n_threads; ++i) tl += c.t_loc[i], tf += c.t_fetch[i], ta += c.t_aln[i], tc += c.t_call[i];
			for (i = 0; i < c.n_reg; ++i) bp += c.reg[i].e - c.reg[i].s;
			snprintf(fn, sizeof(fn), "%s.timing.tsv", prefix); fs = fopen(fn, "w");
			fprintf(fs, "threads\tregions\thaplotypes\tref_bp\tload_wall_s\trun_wall_s\tlocate_thread_s\tfetch_thread_s\talign_thread_s\tcall_thread_s\n");
			fprintf(fs, "%d\t%d\t%d\t%ld\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n", n_threads, c.n_reg, c.n_hap, (long)bp, Tload, Trun, tl, tf, ta, tc);
			fclose(fs);
			fprintf(stderr, "[M::regsnp] run %.2f s wall; thread-seconds locate %.2f fetch %.2f align %.2f call %.2f; diverged-block mask %ld bp\n", Trun, tl, tf, ta, tc, (long)c.n_masked_bp);
		}
	}
	rb3_lift_destroy(lf);
	return 0;
}
