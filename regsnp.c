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
	// round 6: prefetch (locate all, then read each assembly in file order), reference in memory, alignment reuse
	int phase;                 // 0: single pass; 1: locate only; 3: align+call with prefetched sequence
	int64_t *loc_I0, *loc_I1; const rs_faie_t **loc_e; char **preH; int64_t *preL;
	char **rseq; int64_t *rlen; // reference chromosomes in memory (index = chromosome of c->chr)
	int skip_ident, direct_snp, verify_snp, reuse, memo, fallback, mask_mode; double mask_rate, mask_gap_rate; int64_t n_fb; int64_t n_ident, n_direct, n_verify, n_verify_same, n_reuse, n_cells_aligned;
	FILE *fv, *fj, *fg, *fd; char **out_div; int div; double div_frac; int64_t div_split, n_div_cut; int64_t n_site; char **out_sites; int8_t **out_geno; int64_t *out_nrow; double *t_joint;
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

static int rs_g_seed_depth = 1; static int rs_g_skip_ident = 0, rs_g_direct = 0, rs_g_verify = 0, rs_g_narrow = 0; static int64_t rs_g_n_narrow = 0, rs_g_n_wide = 0, rs_g_n_swap = 0; static int rs_g_swap = 0;
static int64_t rs_g_n_ident = 0, rs_g_n_direct = 0, rs_g_n_ver = 0, rs_g_n_ver_same = 0;
static FILE *rs_g_vfp = 0; static pthread_mutex_t rs_g_vlock = PTHREAD_MUTEX_INITIALIZER;
// equal-length segments with at most 3 substitutions, no two within 10 bp (first choice, uncalibrated): 1 and the
// positions, else 0
static int rs_sparse_subs(const char *R, const char *A, int64_t l, int64_t *pos, int *n)
{
	int64_t i; *n = 0;
	for (i = 0; i < l; ++i)
		if (R[i] != A[i]) {
			if (*n == 3 || (*n > 0 && i - pos[*n - 1] < 10)) return 0;
			pos[(*n)++] = i;
		}
	return 1;
}
// align R[0,lr) with A[0,la) into ops; returns 1 aligned, 2 replacement, 0 too big (caller decides)
static int rs_align_gap_ksw(const char *R, int64_t lr, const char *A, int64_t la, int64_t cells, rs_ops_t *o);
static int rs_align_gap(const char *R, int64_t lr, const char *A, int64_t la, int64_t cells, rs_ops_t *o)
{
	if (lr == la && lr > 0 && (rs_g_skip_ident || rs_g_direct || rs_g_verify)) {
		int64_t pos[3]; int n = 0, i;
		// identical segments without N (ksw2 scores N:N as -1, so N runs are left to it)
		if (rs_g_skip_ident && memcmp(R, A, lr) == 0 && !memchr(R, 'N', lr)) { rs_op_push(o, '=', lr); __atomic_add_fetch(&rs_g_n_ident, 1, __ATOMIC_RELAXED); return 1; }
		if ((rs_g_direct || rs_g_verify) && rs_sparse_subs(R, A, lr, pos, &n) && n > 0) {
			rs_ops_t d = {0,0,0}; int64_t p = 0;
			for (i = 0; i < n; ++i) { rs_op_push(&d, '=', pos[i] - p); rs_op_push(&d, 'X', 1); p = pos[i] + 1; }
			rs_op_push(&d, '=', lr - p);
			if (rs_g_verify) { // run ksw2 as well and compare; the ksw2 result is used
				int same, ret;
				ret = rs_align_gap_ksw(R, lr, A, la, cells, o);
				{ // exact check: reconstruct both alignments' columns for this segment
					int64_t ka = 0; char *ca = (char*)malloc(2 * (lr + la) + 2), *cb = (char*)malloc(2 * (lr + la) + 2); int64_t na = 0, nb = 0, z;
					rs_ops_t tmp = {0,0,0}; rs_align_gap_ksw(R, lr, A, la, cells, &tmp);
					for (ka = 0; ka < tmp.n; ++ka) for (z = 0; z < tmp.a[ka].len; ++z) ca[na++] = tmp.a[ka].op;
					for (ka = 0; ka < d.n; ++ka) for (z = 0; z < d.a[ka].len; ++z) cb[nb++] = d.a[ka].op;
					same = na == nb && memcmp(ca, cb, na) == 0;
					__atomic_add_fetch(&rs_g_n_ver, 1, __ATOMIC_RELAXED);
					if (same) __atomic_add_fetch(&rs_g_n_ver_same, 1, __ATOMIC_RELAXED);
					else if (rs_g_vfp) {
						pthread_mutex_lock(&rs_g_vlock);
						fprintf(rs_g_vfp, "len=%ld subs=%d\tR=%.*s\tA=%.*s\tksw=", (long)lr, n, (int)(lr < 300? lr : 300), R, (int)(la < 300? la : 300), A);
						for (ka = 0; ka < tmp.n; ++ka) fprintf(rs_g_vfp, "%ld%c", (long)tmp.a[ka].len, tmp.a[ka].op);
						fprintf(rs_g_vfp, "\n");
						pthread_mutex_unlock(&rs_g_vlock);
					}
					free(ca); free(cb); free(tmp.a);
				}
				free(d.a); (void)ret;
				return 1;
			}
			for (i = 0; i < d.n; ++i) rs_op_push(o, d.a[i].op, d.a[i].len);
			free(d.a); __atomic_add_fetch(&rs_g_n_direct, 1, __ATOMIC_RELAXED);
			return 1;
		}
	}
	return rs_align_gap_ksw(R, lr, A, la, cells, o);
}
static double rs_g_ksw_t[8]; static int64_t rs_g_ksw_n[8]; static pthread_mutex_t rs_g_klock = PTHREAD_MUTEX_INITIALIZER;
static int rs_align_gap_ksw0(const char *R, int64_t lr, const char *A, int64_t la, int64_t cells, rs_ops_t *o);
static int rs_align_gap_ksw(const char *R, int64_t lr, const char *A, int64_t la, int64_t cells, rs_ops_t *o)
{ // timing by size class (lr + la): <200, <500, <1k, <2k, <5k, <10k, <50k, more
	double t0 = rs_now(); int ret = rs_align_gap_ksw0(R, lr, A, la, cells, o), b; int64_t L = lr + la;
	b = L < 200? 0 : L < 500? 1 : L < 1000? 2 : L < 2000? 3 : L < 5000? 4 : L < 10000? 5 : L < 50000? 6 : 7;
	pthread_mutex_lock(&rs_g_klock); rs_g_ksw_t[b] += rs_now() - t0; rs_g_ksw_n[b]++; pthread_mutex_unlock(&rs_g_klock);
	return ret;
}
static int rs_align_gap_ksw0(const char *R, int64_t lr, const char *A, int64_t la, int64_t cells, rs_ops_t *o)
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
	if (rs_g_narrow > 0 && rs_g_narrow < RS_W) { // first pass in a narrower band; kept only when its path stays >= 8 bp from the band
		int64_t w1 = (lr > la? lr - la : la - lr) + rs_g_narrow, ii = 0, jj = 0, mx = 0, dv; int ok;  // edge and is not a replacement
		ksw_extd2_sse(0, (int)la, q, (int)lr, t, 5, mat, RS_GO1, RS_GE1 - RS_A / 2, RS_GO2, RS_GE2 - RS_A / 2, (int)w1, -1, 0, 0, &ez);
		ok = !(ez.score <= KSW_NEG_INF / 2 || ez.n_cigar == 0 || (RS_A / 2) * (lr + la) - ez.score > rs_gapcost(lr) + rs_gapcost(la));
		for (k = 0; ok && k < ez.n_cigar; ++k) {
			int op = ez.cigar[k] & 0xf, len = ez.cigar[k] >> 4;
			if (op == 0) ii += len, jj += len; else if (op == 1) jj += len; else if (op == 2) ii += len;
			dv = jj - ii; if (dv < 0) dv = -dv; if (dv > mx) mx = dv;
			if (op == 1 || op == 2) { int64_t d0 = (op == 1? jj - len : jj) - (op == 2? ii - len : ii); if (d0 < 0) d0 = -d0; if (d0 > mx) mx = d0; }
		}
		if (ok && mx < w1 - 8) __atomic_add_fetch(&rs_g_n_narrow, 1, __ATOMIC_RELAXED);
		else { kfree(0, ez.cigar); memset(&ez, 0, sizeof(ez)); __atomic_add_fetch(&rs_g_n_wide, 1, __ATOMIC_RELAXED);
			ksw_extd2_sse(0, (int)la, q, (int)lr, t, 5, mat, RS_GO1, RS_GE1 - RS_A / 2, RS_GO2, RS_GE2 - RS_A / 2, (int)w, -1, 0, 0, &ez); }
	} else if (rs_g_swap && lr > la) { // shorter sequence as the target (ksw2 cost ~ target length x band); I/D swapped back
		ksw_extd2_sse(0, (int)lr, t, (int)la, q, 5, mat, RS_GO1, RS_GE1 - RS_A / 2, RS_GO2, RS_GE2 - RS_A / 2, (int)w, -1, 0, 0, &ez);
		for (k = 0; k < ez.n_cigar; ++k) { int op = ez.cigar[k] & 0xf; if (op == 1) ez.cigar[k] = (ez.cigar[k] & ~0xfU) | 2; else if (op == 2) ez.cigar[k] = (ez.cigar[k] & ~0xfU) | 1; }
		__atomic_add_fetch(&rs_g_n_swap, 1, __ATOMIC_RELAXED);
	} else ksw_extd2_sse(0, (int)la, q, (int)lr, t, 5, mat, RS_GO1, RS_GE1 - RS_A / 2, RS_GO2, RS_GE2 - RS_A / 2, (int)w, -1, 0, 0, &ez);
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


typedef struct { char *H; int64_t lh, rS, rE; int nan; int64_t (*an)[2]; rs_ops_t ops; int64_t (*sg)[2]; int nsg; int64_t n_seg, n_rep, n_big, big_lr, big_la; int partial; } rs_cent_t;
typedef struct { uint64_t h; int64_t lr, la; char *R, *A; rs_ops_t ops; int64_t d_rep, d_big, blr, bla; } rs_sment_t;
typedef struct { int n, m; rs_cent_t *e; int64_t sn, sm, hcap; rs_sment_t *se; int64_t *hidx; } rs_cache_t;

/* ---------------- second-level seeding inside a gap too big for one banded alignment ----------------
 * exact k-mers (k = RS_SK) unique in both pieces, longest increasing chain; pieces between consecutive seeds are aligned
 * with rs_align_gap; a piece still too big becomes a replacement when one side < RS_LARGE, else not aligned (U/V). */
#define RS_SK 21
typedef struct { uint64_t x; int64_t p; } rs_km_t;
static int rs_cmp_km(const void *a, const void *b) { const rs_km_t *u = (const rs_km_t*)a, *v = (const rs_km_t*)b; return u->x < v->x? -1 : u->x > v->x? 1 : u->p < v->p? -1 : u->p > v->p; }
static int64_t rs_kmers_k(const char *s, int64_t l, rs_km_t **out, int K_);
static int64_t rs_kmers(const char *s, int64_t l, rs_km_t **out) { return rs_kmers_k(s, l, out, RS_SK); }
static int64_t rs_kmers_k(const char *s, int64_t l, rs_km_t **out, int K_)
{
	int64_t i, n = 0, k = 0; uint64_t x = 0, mask = (1ULL << (2 * K_)) - 1; rs_km_t *a = (rs_km_t*)malloc((l + 1) * sizeof(rs_km_t));
	for (i = 0; i < l; ++i) {
		uint8_t c = rs_nt4(s[i]);
		if (c > 3) { k = 0; x = 0; continue; }
		x = (x << 2 | c) & mask;
		if (++k >= K_) a[n].x = x, a[n].p = i - K_ + 1, ++n;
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
	if (depth < rs_g_seed_depth) {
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
				rs_gap(R + pr_r, ar - pr_r, A + pr_h, ah - pr_h, cells, o, depth + 1, n_rep, n_big, big_lr, big_la);
				rs_op_push(o, '=', RS_SK); pr_r = ar + RS_SK, pr_h = ah + RS_SK;
			}
			rs_gap(R + pr_r, lr - pr_r, A + pr_h, la - pr_h, cells, o, depth + 1, n_rep, n_big, big_lr, big_la);
			free(ch); free(tails); free(pr);
			return;
		}
		free(tails); free(pr);
	}
	++*n_big; if (lr + la > *big_lr + *big_la) *big_lr = lr, *big_la = la;
	if (lr < RS_LARGE || la < RS_LARGE) { rs_op_push(o, 'D', lr); rs_op_push(o, 'I', la); ++*n_rep; }
	else { rs_op_push(o, 'U', lr); rs_op_push(o, 'V', la); }
}

static uint64_t rs_fnv2(const char *a, int64_t la, const char *b, int64_t lb) { uint64_t h = 1469598103934665603ULL; int64_t i; for (i = 0; i < la; ++i) h ^= (uint8_t)a[i], h *= 1099511628211ULL; h ^= 0xff, h *= 1099511628211ULL; for (i = 0; i < lb; ++i) h ^= (uint8_t)b[i], h *= 1099511628211ULL; return h; }
static int64_t rs_g_n_memo = 0;
/* per-region memo of between-anchor gaps: the same reference and haplotype segments give the same result (deterministic) */
static void rs_gap_memo(rs_cache_t *m, const char *R, int64_t lr, const char *A, int64_t la, int64_t cells, rs_ops_t *o, int64_t *n_rep, int64_t *n_big, int64_t *big_lr, int64_t *big_la)
{
	uint64_t h; int64_t slot, k, n0 = o->n, r0 = *n_rep, b0 = *n_big; rs_sment_t *x;
	if (m == 0 || lr + la < 200) { rs_gap(R, lr, A, la, cells, o, 0, n_rep, n_big, big_lr, big_la); return; }
	h = rs_fnv2(R, lr, A, la);
	if (m->hcap == 0) { m->hcap = 1024; m->hidx = (int64_t*)malloc(m->hcap * 8); for (k = 0; k < m->hcap; ++k) m->hidx[k] = -1; }
	for (slot = h & (m->hcap - 1); m->hidx[slot] >= 0; slot = (slot + 1) & (m->hcap - 1)) {
		x = &m->se[m->hidx[slot]];
		if (x->h == h && x->lr == lr && x->la == la && memcmp(x->R, R, lr) == 0 && memcmp(x->A, A, la) == 0) {
			for (k = 0; k < x->ops.n; ++k) rs_op_push(o, x->ops.a[k].op, x->ops.a[k].len);
			*n_rep += x->d_rep, *n_big += x->d_big;
			if (x->d_big && x->blr + x->bla > *big_lr + *big_la) *big_lr = x->blr, *big_la = x->bla;
			__atomic_add_fetch(&rs_g_n_memo, 1, __ATOMIC_RELAXED);
			return;
		}
	}
	{ int64_t blr0 = 0, bla0 = 0; // compute; record the gap's own ops and counters
	  rs_ops_t t = {0,0,0};
	  rs_gap(R, lr, A, la, cells, &t, 0, n_rep, n_big, &blr0, &bla0);
	  for (k = 0; k < t.n; ++k) rs_op_push(o, t.a[k].op, t.a[k].len);
	  if (*n_big > b0 && blr0 + bla0 > *big_lr + *big_la) *big_lr = blr0, *big_la = bla0;
	  if (m->sn == m->sm) { m->sm = m->sm? m->sm * 2 : 256; m->se = (rs_sment_t*)realloc(m->se, m->sm * sizeof(rs_sment_t)); }
	  x = &m->se[m->sn]; x->h = h, x->lr = lr, x->la = la; x->R = (char*)malloc(lr + 1); memcpy(x->R, R, lr); x->A = (char*)malloc(la + 1); memcpy(x->A, A, la);
	  x->ops = t; x->d_rep = *n_rep - r0, x->d_big = *n_big - b0, x->blr = blr0, x->bla = bla0;
	  m->hidx[slot] = m->sn++;
	  if (m->sn * 2 > m->hcap) { // grow and rehash
		int64_t nc = m->hcap * 2, i2, sl; int64_t *ni = (int64_t*)malloc(nc * 8);
		for (k = 0; k < nc; ++k) ni[k] = -1;
		for (i2 = 0; i2 < m->sn; ++i2) { for (sl = m->se[i2].h & (nc - 1); ni[sl] >= 0; sl = (sl + 1) & (nc - 1)); ni[sl] = i2; }
		free(m->hidx); m->hidx = ni; m->hcap = nc;
	  }
	}
	(void)n0;
}

static int rs_cmp_pt2(const void *a, const void *b)
{
	const rs_pt_t *x = (const rs_pt_t*)a, *y = (const rs_pt_t*)b;
	return x->r < y->r? -1 : x->r > y->r? 1 : x->c < y->c? -1 : x->c > y->c;
}


/* ---------------- fallback locating for cells without a lift run (-f) ----------------
 * window: from the nearest chain anchor left of the region to the nearest right of it; a side without one is
 * extrapolated from the outermost in-region chain anchor + RS_FB_PAD (first choice 20 kb); window <= RS_FB_MAX (500 kb).
 * Anchors: exact RS_FK-mers (31) unique in both the reference span (region +- RS_FB_FL, 1 kb) and the window, longest
 * chain increasing in both; end anchors need >= 2 chain anchors within 300 bp on a diagonal within 20 bp; >= 3 anchors. */
#define RS_FK 31
#define RS_FB_PAD 20000
#define RS_FB_MAX 500000
#define RS_FB_FL 1000
static int rs_fb_window(const rs_pt_t *w, const int64_t *idx, int64_t m, char ori, int64_t R0, int64_t R1, int64_t *I0, int64_t *I1)
{
	int64_t k, L = -1, Rr = -1, f_in = -1, l_in = -1, a, b;
	if (m < 1 || ori == '.') return 0;
	for (k = 0; k < m; ++k) {
		int64_t r = w[idx[k]].r;
		if (r < R0) L = k; else if (r >= R1) { if (Rr < 0) Rr = k; } else { if (f_in < 0) f_in = k; l_in = k; }
	}
	if (ori == '+') {
		a = L >= 0? w[idx[L]].c : f_in >= 0? w[idx[f_in]].c - (w[idx[f_in]].r - R0) - RS_FB_PAD : -1;
		b = Rr >= 0? w[idx[Rr]].c + RS_K : l_in >= 0? w[idx[l_in]].c + (R1 - w[idx[l_in]].r) + RS_FB_PAD : -1;
	} else {
		a = Rr >= 0? w[idx[Rr]].c : l_in >= 0? w[idx[l_in]].c - (R1 - w[idx[l_in]].r) - RS_FB_PAD : -1;
		b = L >= 0? w[idx[L]].c + RS_K : f_in >= 0? w[idx[f_in]].c + (w[idx[f_in]].r - R0) + RS_FB_PAD : -1;
	}
	if ((L < 0 && f_in < 0 && Rr >= 0 && l_in < 0) || (Rr < 0 && l_in < 0)) { // no anchor in the region and none on one side
		if (L < 0 && f_in < 0) return 0;
		if (Rr < 0 && l_in < 0) return 0;
	}
	if (a < 0) a = 0;
	if (b <= a || b - a > RS_FB_MAX) return 0;
	*I0 = a, *I1 = b;
	return 1;
}
static int rs_fb_anchors(const char *R, int64_t lr, const char *H, int64_t lh, int64_t (**an_)[2])
{
	rs_km_t *kr, *ka; int64_t nr_, na_, i, j, n = 0, m = 0, *tid, *prv, best, k;
	rs_pt_t *pr; int64_t (*an)[2]; int nan = 0;
	nr_ = rs_kmers_k(R, lr, &kr, RS_FK); na_ = rs_kmers_k(H, lh, &ka, RS_FK);
	pr = (rs_pt_t*)malloc(((nr_ < na_? nr_ : na_) + 1) * sizeof(rs_pt_t));
	for (i = j = 0; i < nr_ && j < na_;) {
		if (kr[i].x < ka[j].x) ++i; else if (kr[i].x > ka[j].x) ++j;
		else { pr[n].r = kr[i].p, pr[n].c = ka[j].p, ++n; ++i, ++j; }
	}
	free(kr); free(ka);
	qsort(pr, n, sizeof(rs_pt_t), rs_cmp_pt2);
	tid = (int64_t*)malloc((n + 1) * 8 * 2), prv = tid + n + 1;
	for (i = 0; i < n; ++i) {
		int64_t lo = 0, hi = m;
		while (lo < hi) { int64_t md = (lo + hi) / 2; if (pr[tid[md]].c < pr[i].c) lo = md + 1; else hi = md; }
		tid[lo] = i; prv[i] = lo > 0? tid[lo - 1] : -1; if (lo == m) ++m;
	}
	an = (int64_t(*)[2])malloc((m + 1) * sizeof(*an));
	if (m >= 3) {
		int64_t *ch = (int64_t*)malloc(m * 8), i0 = -1, i1 = -1, pr_r = -1, pr_h = -1;
		for (k = m - 1, best = tid[m - 1]; best >= 0; best = prv[best]) ch[k--] = best;
		for (k = 0; k < m && i0 < 0; ++k) { // supported end anchors
			int64_t z, sup = 0;
			for (z = k + 1; z < m && pr[ch[z]].r - pr[ch[k]].r <= 300; ++z) if (llabs((pr[ch[z]].c - pr[ch[z]].r) - (pr[ch[k]].c - pr[ch[k]].r)) <= 20) ++sup;
			if (sup >= 2) i0 = k;
		}
		for (k = m - 1; k >= 0 && i1 < 0; --k) {
			int64_t z, sup = 0;
			for (z = k - 1; z >= 0 && pr[ch[k]].r - pr[ch[z]].r <= 300; --z) if (llabs((pr[ch[z]].c - pr[ch[z]].r) - (pr[ch[k]].c - pr[ch[k]].r)) <= 20) ++sup;
			if (sup >= 2) i1 = k;
		}
		if (i0 >= 0 && i1 > i0)
			for (k = i0; k <= i1; ++k) { // non-overlapping fixed points
				int64_t ar = pr[ch[k]].r, ah = pr[ch[k]].c;
				if (pr_r >= 0 && (ar < pr_r + RS_FK || ah < pr_h + RS_FK) && k != i1) continue;
				if (pr_r >= 0 && (ar < pr_r + RS_FK || ah < pr_h + RS_FK)) { --nan; } // keep the end anchor instead of the last one
				an[nan][0] = ar, an[nan][1] = ah, ++nan; pr_r = ar, pr_h = ah;
			}
		free(ch);
	}
	free(tid); free(pr);
	if (nan < 3) { free(an); return 0; }
	*an_ = an; return nan;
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

typedef struct { int64_t pos, opos; int64_t len; char type; char *ref, *alt, *ins; } rs_var_t;
typedef struct { int64_t pos, len; uint64_t hash; char type; char *ref, *alt, *ins; } rs_call_t;   // a kept call (pos: chrom 0-based anchor/SNP)
typedef struct { char *sv, *si, *sc; rs_call_t *cv; int64_t ncv, mcv; int64_t (*iv)[2]; int niv; int64_t (*ms)[2]; int nms; char *R, *H; int64_t rL, lR, lH; rs_ops_t ops; } rs_res_t;  // ms: diverged-mask spans (chrom) for <DIV>

static void rs_hap(rs_ctx_t *c, int ri, int h, int tid, rs_cache_t *cache, rs_res_t *res)
{
	long jid = (long)ri * c->n_hap + h;
	int ci = c->reg_chr[ri];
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
	int fb_try = 0;
	snprintf(ctg, sizeof(ctg), "%s_%s", c->hap[h], g->chrom);
	if (h == c->ref_idx) {  // the reference against itself: identity
		const rs_faie_t *e = rs_fai_get(c->fa[h], ctg);
		if (e == 0) e = rs_fai_get(c->fa[h], g->chrom);
		if (c->phase == 1) return;
		t1 = rs_now(); c->t_loc[tid] += t1 - t0; t0 = t1;
		if (c->rseq) { H = (char*)malloc(RL + 1); memcpy(H, c->rseq[ci] + R0, RL); H[RL] = 0; }
		else rs_fai_fetch(c->fa[h], e, R0, R1, &H);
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
		if (!((nl >= c->min_run && nr >= c->min_run) || (c->one_sided && ((nl >= c->one_sided && nr >= 1) || (nr >= c->one_sided && nl >= 1))))) { status = "no_run"; fb_try = 1; }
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
				if (c->phase == 1) { c->loc_I0[jid] = I0, c->loc_I1[jid] = I1, c->loc_e[jid] = e; free(ix1); free(f); return; }
				if (c->rseq) { R = (char*)malloc(rE - rS + 1); memcpy(R, c->rseq[ci] + rS, rE - rS); R[rE - rS] = 0; }
				else {
					er = rs_fai_get(c->fa[c->ref_idx], g->chrom);
					if (er == 0) { char t2[1024]; snprintf(t2, sizeof(t2), "%s_%s", c->hap[c->ref_idx], g->chrom); er = rs_fai_get(c->fa[c->ref_idx], t2); }
					rs_fai_fetch(c->fa[c->ref_idx], er, rS, rE, &R);
				}
				if (c->phase == 3) { H = c->preH[jid], lh = c->preL[jid], c->preH[jid] = 0; }
				else lh = rs_fai_fetch(c->fa[h], e, I0, I1, &H);
				if (ori == '-') rs_revcomp(H, lh);
				snprintf(ctg, sizeof(ctg), "%s", e->name);
				t1 = rs_now(); c->t_fetch[tid] += t1 - t0; t0 = t1;
				rL = rS, hL = 0;
				// fixed points: chain anchors L..Rr, exact and non-overlapping (selection does not depend on the alignment)
				{
					int64_t (*an)[2] = (int64_t(*)[2])malloc((Rr - L + 2) * sizeof(*an)); int nan = 0, ci_, hit = -1;
					for (k = L; k <= Rr; ++k) {
						int64_t ar = w[idx[k]].r - rS, ah = ori == '+'? w[idx[k]].c - I0 : I1 - (w[idx[k]].c + RS_K);
						if (ar < 0 || ah < 0 || ar + RS_K > rE - rS || ah + RS_K > lh) continue;
						if (pr_r >= 0 && (ar < pr_r + RS_K || ah < pr_h + RS_K)) continue;
						if (memcmp(R + ar, H + ah, RS_K) != 0) { if (k == L || k == Rr) break; continue; }
						if (pr_r < 0 && k != L) break;
						an[nan][0] = ar, an[nan][1] = ah, ++nan; pr_r = ar, pr_h = ah;
					}
					if (c->reuse && cache && 0) {} 
					if (c->reuse && cache) // an identical haplotype sequence with the same reference span and fixed points was aligned already
						for (ci_ = 0; ci_ < cache->n; ++ci_) {
							rs_cent_t *x = &cache->e[ci_];
							if (x->lh == lh && x->rS == rS && x->rE == rE && x->nan == nan && memcmp(x->an, an, nan * sizeof(*an)) == 0 && memcmp(x->H, H, lh) == 0) { hit = ci_; break; }
						}
					if (hit >= 0) {
						rs_cent_t *x = &cache->e[hit];
						ops.n = 0; for (k = 0; k < x->ops.n; ++k) rs_op_push(&ops, x->ops.a[k].op, x->ops.a[k].len);
						if (x->nsg) { sg = (int64_t(*)[2])malloc(x->nsg * sizeof(*sg)); memcpy(sg, x->sg, x->nsg * sizeof(*sg)); nsg = msg = x->nsg; }
						n_seg = x->n_seg, n_rep = x->n_rep, n_big = x->n_big, big_lr = x->big_lr, big_la = x->big_la; n_anchor = nan;
						if (x->partial) status = "partial";
						__atomic_add_fetch(&c->n_reuse, 1, __ATOMIC_RELAXED);
					} else {
						for (k = 0; k < nan; ++k) {
							int64_t ar = an[k][0], ah = an[k][1];
							if (k > 0) {
								int64_t qr = an[k - 1][0], qh = an[k - 1][1], lr = ar - (qr + RS_K), la = ah - (qh + RS_K), nb0 = n_big;
								++n_seg;
								rs_gap_memo(c->memo? cache : 0, R + qr + RS_K, lr, H + qh + RS_K, la, c->cells, &ops, &n_rep, &n_big, &big_lr, &big_la);
								if (n_big > nb0) { int64_t z; for (z = 0; z < ops.n; ++z) if (ops.a[z].op == 'U') { status = "partial"; break; } }
								if (nsg == msg) { msg = msg? msg * 2 : 64; sg = (int64_t(*)[2])realloc(sg, msg * sizeof(*sg)); }
								sg[nsg][0] = qr + RS_K, sg[nsg][1] = ar, ++nsg;
							}
							rs_op_push(&ops, '=', RS_K); ++n_anchor;
						}
						if (c->reuse && cache) {
							rs_cent_t *x;
							if (cache->n == cache->m) { cache->m = cache->m? cache->m * 2 : 8; cache->e = (rs_cent_t*)realloc(cache->e, cache->m * sizeof(rs_cent_t)); }
							x = &cache->e[cache->n++]; memset(x, 0, sizeof(*x));
							x->H = (char*)malloc(lh + 1); memcpy(x->H, H, lh); x->lh = lh, x->rS = rS, x->rE = rE, x->nan = nan;
							x->an = (int64_t(*)[2])malloc((nan + 1) * sizeof(*an)); memcpy(x->an, an, nan * sizeof(*an));
							for (k = 0; k < ops.n; ++k) rs_op_push(&x->ops, ops.a[k].op, ops.a[k].len);
							if (nsg) { x->sg = (int64_t(*)[2])malloc(nsg * sizeof(*sg)); memcpy(x->sg, sg, nsg * sizeof(*sg)); x->nsg = nsg; }
							x->n_seg = n_seg, x->n_rep = n_rep, x->n_big = n_big, x->big_lr = big_lr, x->big_la = big_la; x->partial = strcmp(status, "partial") == 0;
						}
					}
					free(an);
				}
				if (n_anchor < 2 || pr_r + RS_K != rE - rS) { status = "bad_anchor"; ops.n = 0; fb_try = 1; }
				t1 = rs_now(); c->t_aln[tid] += t1 - t0; t0 = t1;
			}
		}
		if (fb_try && c->fallback && ori != '.') { // fallback: pairwise-unique exact anchors in a window from the nearest lift anchors
			int64_t fI0, fI1;
			const rs_faie_t *e = rs_fai_get(c->fa[h], ctg);
			if (e == 0) e = rs_fai_get(c->fa[h], g->chrom);
			if (e && rs_fb_window(w, idx, m1, ori, R0, R1, &fI0, &fI1)) {
				if (fI1 > e->len) fI1 = e->len;
				if (c->phase == 1) { if (strcmp(status, "no_run") == 0) c->loc_I0[jid] = fI0, c->loc_I1[jid] = fI1, c->loc_e[jid] = e; }
				else {
					int64_t lh, rS = R0 - RS_FB_FL > 0? R0 - RS_FB_FL : 0, rE = R1 + RS_FB_FL, nan, k2, a0r, a0h, aer, aeh;
					int64_t (*an)[2] = 0;
					free(R); free(H); R = H = 0; ops.n = 0; nsg = 0; n_anchor = n_seg = n_rep = n_big = big_lr = big_la = 0;
					if (c->phase == 3 && c->preH[jid]) { H = c->preH[jid], lh = c->preL[jid], c->preH[jid] = 0; }
					else lh = rs_fai_fetch(c->fa[h], e, fI0, fI1, &H);
					if (ori == '-') rs_revcomp(H, lh);
					if (c->rseq) { if (rE > c->rlen[ci]) rE = c->rlen[ci]; R = (char*)malloc(rE - rS + 1); memcpy(R, c->rseq[ci] + rS, rE - rS); R[rE - rS] = 0; }
					else { const rs_faie_t *er = rs_fai_get(c->fa[c->ref_idx], g->chrom); char t2[1024];
						if (er == 0) { snprintf(t2, sizeof(t2), "%s_%s", c->hap[c->ref_idx], g->chrom); er = rs_fai_get(c->fa[c->ref_idx], t2); }
						rE = rs_fai_fetch(c->fa[c->ref_idx], er, rS, rE, &R) + rS; }
					nan = rs_fb_anchors(R, rE - rS, H, lh, &an);
					if (nan >= 3) {
						a0r = an[0][0], a0h = an[0][1], aer = an[nan - 1][0] + RS_FK, aeh = an[nan - 1][1] + RS_FK;
						memmove(R, R + a0r, aer - a0r); R[aer - a0r] = 0; memmove(H, H + a0h, aeh - a0h); H[aeh - a0h] = 0;
						rL = rS + a0r;
						if (ori == '+') I0 = fI0 + a0h, I1 = fI0 + aeh; else I0 = fI1 - aeh, I1 = fI1 - a0h;
						for (k2 = 0; k2 < nan; ++k2) {
							int64_t ar = an[k2][0] - a0r, ah = an[k2][1] - a0h;
							if (k2 > 0) {
								int64_t qr = an[k2 - 1][0] - a0r, qh = an[k2 - 1][1] - a0h, lr = ar - (qr + RS_FK), la = ah - (qh + RS_FK);
								++n_seg;
								rs_gap_memo(c->memo? cache : 0, R + qr + RS_FK, lr, H + qh + RS_FK, la, c->cells, &ops, &n_rep, &n_big, &big_lr, &big_la);
								if (nsg == msg) { msg = msg? msg * 2 : 64; sg = (int64_t(*)[2])realloc(sg, msg * sizeof(*sg)); }
								sg[nsg][0] = qr + RS_FK, sg[nsg][1] = ar, ++nsg;
							}
							rs_op_push(&ops, '=', RS_FK); ++n_anchor;
						}
						status = "aligned_fb";
						{ int64_t z; for (z = 0; z < ops.n; ++z) if (ops.a[z].op == 'U') { status = "partial_fb"; break; } }
						snprintf(ctg, sizeof(ctg), "%s", e->name);
						__atomic_add_fetch(&c->n_fb, 1, __ATOMIC_RELAXED);
					}
					free(an);
				}
			}
		}
		free(ix1); free(f);
		if (c->phase == 1) { free(ops.a); return; }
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
			if (c->mask_mode == 2) { // -y 2: events per aligned column; an event = a mismatch or one gap opening (any length)
				int32_t *al = (int32_t*)calloc(LR + 1, 4), *evn = (int32_t*)calloc(LR + 1, 4); int64_t *pa = (int64_t*)calloc(LR + 1, 8), *pv = (int64_t*)calloc(LR + 1, 8), r2 = 0, q2 = 0;
				for (k = 0; k < ops.n; ++k) { // N in the reference or the haplotype: neither an aligned column nor an event
					char op = ops.a[k].op; int64_t len = ops.a[k].len;
					if (op == '=' || op == 'X') {
						for (x = 0; x < len; ++x) { if (R[r2 + x] == 'N' || H[q2 + x] == 'N') continue; al[r2 + x] = 1; if (op == 'X') evn[r2 + x] = 1; }
						r2 += len, q2 += len;
					}
					else if (op == 'D') { evn[r2] += 1; r2 += len; }
					else if (op == 'U') r2 += len;
					else if (op == 'I') { if (!memchr(H + q2, 'N', len)) evn[r2 > 0? r2 - 1 : 0] += 1; q2 += len; }
					else if (op == 'V') q2 += len;
				}
				for (x = 0; x < LR; ++x) pa[x + 1] = pa[x] + al[x], pv[x + 1] = pv[x] + evn[x];
				for (x = 0; x + 100 <= LR; ++x) {
					int64_t A_ = pa[x + 100] - pa[x], V_ = pv[x + 100] - pv[x];
					if (A_ >= 50 && V_ >= c->mask_rate * A_) { for (y = x; y < x + 100; ++y) mk[y] = 1; }
				}
				for (k = 0; k < nsg; ++k) {
					int64_t A_ = pa[sg[k][1]] - pa[sg[k][0]], V_ = pv[sg[k][1]] - pv[sg[k][0]];
					if (A_ >= 20 && V_ >= c->mask_gap_rate * A_) for (y = sg[k][0]; y < sg[k][1]; ++y) mk[y] = 1;
				}
				free(al); free(evn); free(pa); free(pv);
			} else {
			for (x = 0; x + 100 <= LR; ++x) {
				int64_t E = pe[x + 100] - pe[x], Dn = pd[x + 100] - pd[x];
				if (Dn >= 50 && E < c->win_id * Dn) { for (y = x; y < x + 100; ++y) mk[y] = 1; }
			}
			for (k = 0; k < nsg; ++k) {
				int64_t E = pe[sg[k][1]] - pe[sg[k][0]], Dn = pd[sg[k][1]] - pd[sg[k][0]];
				if (Dn >= 20 && E < c->gap_id * Dn) for (y = sg[k][0]; y < sg[k][1]; ++y) mk[y] = 1;
			}
			}
			for (x = 0; x < LR; ++x) if (mk[x]) {
				if (nm == mm) { mm = mm? mm * 2 : 1024; mask = (int64_t*)realloc(mask, mm * 8); }
				mask[nm++] = rL + x; ++run;
			}
			n_masked_div += run;
			if (c->div) { // diverged-mask spans clipped to the region, for <DIV> rows
				int64_t st_ = -1;
				for (x = 0; x <= LR; ++x) {
					int on = x < LR && mk[x] && rL + x >= R0 && rL + x < R1;
					if (on && st_ < 0) st_ = x;
					if (!on && st_ >= 0) { res->ms = (int64_t(*)[2])realloc(res->ms, (res->nms + 1) * sizeof(*res->ms)); res->ms[res->nms][0] = rL + st_, res->ms[res->nms][1] = rL + x, res->nms++; st_ = -1; }
				}
			}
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
					{ int64_t ms0 = ns < v[i].opos? ns : v[i].opos, me0 = ne + (v[i].opos - v[i].pos); if (me0 < ne) me0 = ne;
					  if (me0 <= R0 || ms0 >= R1) continue; }                  // shifted and original span outside the region: not written anyway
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
			if (getenv("RS_DEBUG")) for (i = 0; i < nv; ++i) fprintf(stderr, "DBG %s %s pos=%ld opos=%ld type=%c len=%ld drop=%d\n", g->name, c->hap[h], (long)v[i].pos, (long)v[i].opos, v[i].type, (long)v[i].len, drop[i]);
			if (getenv("RS_DEBUG")) for (u = 0; u < niv; ++u) fprintf(stderr, "DBG block %ld-%ld\n", (long)ivs[u][0], (long)ivs[u][1]);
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
			if (ncl) { res->iv = (int64_t(*)[2])malloc(ncl * sizeof(*res->iv)); memcpy(res->iv, cl, ncl * sizeof(*res->iv)); res->niv = ncl; }
			for (i = 0; i < nv; ++i) {
				int64_t ns, ne; int ok = 0;
				RS_NEED(i, ns, ne);
				if (!drop[i]) for (u = 0; u < ncl; ++u) if (cl[u][0] <= ns && ne <= cl[u][1]) { ok = 1; break; }
				if (ok) {
					const char *ty = v[i].type == 'S'? "SNP" : v[i].type == 'd'? "del" : v[i].type == 'i'? "ins" : v[i].type == 'D'? "DEL" : "INS";
					rs_printf(&sv, "%s\t%s\t%s\t%ld\t%s\t%s\t%s\t%ld\t", g->name, c->hap[h], g->chrom, (long)v[i].pos + 1, v[i].ref, v[i].alt, ty, (long)v[i].len);
					uint64_t hv = v[i].type == 'I'? rs_fnv(v[i].ins, v[i].len) & 0xffffffffffffULL : 0;
					if (v[i].type == 'I') { rs_printf(&sv, "%012llx\t", (unsigned long long)hv); rs_puts(&sv, v[i].ins, strlen(v[i].ins)); rs_puts(&sv, "\n", 1); }
					else rs_puts(&sv, "\t\n", 2);
					if (res->ncv == res->mcv) { res->mcv = res->mcv? res->mcv * 2 : 64; res->cv = (rs_call_t*)realloc(res->cv, res->mcv * sizeof(rs_call_t)); }
					{ rs_call_t *y = &res->cv[res->ncv++]; y->pos = v[i].pos, y->len = v[i].len, y->hash = hv, y->type = v[i].type, y->ref = v[i].ref, y->alt = v[i].alt, y->ins = v[i].ins; }
				} else { free(v[i].ref); free(v[i].alt); free(v[i].ins); }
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
	if (c->div && ops.n && R && H) { res->R = R, res->H = H, res->rL = rL, res->lR = (int64_t)strlen(R), res->lH = (int64_t)strlen(H), res->ops = ops; R = H = 0; ops.a = 0; ops.n = ops.m = 0; }
	free(ops.a); free(R); free(H); free(sg);
	__atomic_add_fetch(&c->n_masked_bp, n_masked_div, __ATOMIC_RELAXED);
	res->sv = sv.s; res->si = si.s; res->sc = sc.s;
	c->t_call[tid] += rs_now() - t0;
}


/* ---------------- joint table of one region over all haplotypes (same rules as merge.py / common.joint_table) ---------------- */
typedef struct { int64_t pos, len, ns, ne; char type; int h, aid; uint64_t hash; const rs_call_t *c; } rs_jc_t;  // one call of one haplotype
static int rs_tyord(char t) { return t == 'D'? 0 : t == 'I'? 1 : t == 'S'? 2 : t == 'd'? 3 : 4; }       // "DEL" < "INS" < "SNP" < "del" < "ins"
static int rs_cmp_key(const rs_jc_t *a, const rs_jc_t *b)   // allele identity order (INS: same position, lengths sorted)
{
	int c;
	if (a->pos != b->pos) return a->pos < b->pos? -1 : 1;
	if (a->type != b->type) return rs_tyord(a->type) - rs_tyord(b->type);
	if (a->type == 'I' || a->type == 'D') return a->len < b->len? -1 : a->len > b->len;
	if ((c = strcmp(a->c->ref, b->c->ref)) != 0) return c;
	return strcmp(a->c->alt, b->c->alt);
}
static int rs_cmp_jc(const void *x, const void *y) { return rs_cmp_key((const rs_jc_t*)x, (const rs_jc_t*)y); }
static void rs_need(char t, int64_t p, int64_t L, int64_t *ns, int64_t *ne) { if (t == 'S') *ns = p, *ne = p + 1; else if (t == 'd' || t == 'D') *ns = p, *ne = p + 1 + L; else *ns = p, *ne = p + 2; }
static void rs_span(char t, int64_t p, int64_t L, char *k, int64_t *s, int64_t *e) { if (t == 'S') *k = 'S', *s = p, *e = p + 1; else if (t == 'd' || t == 'D') *k = 'D', *s = p + 1, *e = p + 1 + L; else *k = 'I', *s = *e = p + 1; }
static int rs_overlaps(const rs_jc_t *x, const rs_jc_t *v)
{
	char kx, kv; int64_t sx, ex, sv, ev;
	rs_span(x->type, x->pos, x->len, &kx, &sx, &ex); rs_span(v->type, v->pos, v->len, &kv, &sv, &ev);
	if (kx != 'I') { if (kv != 'I') return sv < ex && sx < ev; return sx < sv && sv < ex; }
	if (kv == 'I') return sv == sx;
	if (kv == 'D') return sv <= sx - 1 && sx < ev;
	return 0;
}
static int rs_cmp_ns(const void *x, const void *y) { const rs_jc_t *a = *(rs_jc_t* const*)x, *b = *(rs_jc_t* const*)y; return a->ns < b->ns? -1 : a->ns > b->ns; }
static int64_t rs_joint(const rs_ctx_t *c, int ri, rs_res_t *res, rs_str_t *ss, int8_t **G_)
{
	const rs_reg_t *g = &c->reg[ri];
	int64_t n = 0, i, j, k, na = 0;
	rs_jc_t *a; int h;
	int8_t *G;
	for (h = 0; h < c->n_hap; ++h) n += res[h].ncv;
	*G_ = 0;
	if (n == 0) return 0;
	a = (rs_jc_t*)malloc(n * sizeof(rs_jc_t));
	for (h = 0, n = 0; h < c->n_hap; ++h)
		for (i = 0; i < res[h].ncv; ++i) {
			const rs_call_t *y = &res[h].cv[i]; rs_jc_t *z = &a[n++];
			z->pos = y->pos, z->len = y->len, z->type = y->type, z->h = h, z->hash = y->hash, z->c = y; rs_need(y->type, y->pos, y->len, &z->ns, &z->ne);
		}
	qsort(a, n, sizeof(rs_jc_t), rs_cmp_jc);
	// allele ids: equal keys; large INS at one position chained by single linkage on lengths within 10%
	for (i = 0; i < n; ++i) {
		if (i == 0) { a[i].aid = 0; continue; }
		if (a[i].type == 'I' && a[i - 1].type == 'I' && a[i].pos == a[i - 1].pos) a[i].aid = a[i].len > a[i - 1].len * 1.10? a[i - 1].aid + 1 : a[i - 1].aid;
		else a[i].aid = rs_cmp_key(&a[i], &a[i - 1]) == 0? a[i - 1].aid : a[i - 1].aid + 1;
	}
	na = a[n - 1].aid + 1;
	G = (int8_t*)calloc(na * c->n_hap, 1);
	{
		// per haplotype: its calls sorted by need start, with prefix max of need end (overlap search)
		rs_jc_t ***byh = (rs_jc_t***)calloc(c->n_hap, sizeof(rs_jc_t**)); int64_t *nh = (int64_t*)calloc(c->n_hap, 8), **pmax = (int64_t**)calloc(c->n_hap, sizeof(int64_t*));
		int W = (c->n_hap + 63) / 64; uint64_t *car = (uint64_t*)calloc((size_t)na * W, 8); int64_t *first = (int64_t*)malloc(na * 8);  // carrier bit sets, any number of haplotypes
		for (i = 0; i < n; ++i) nh[a[i].h]++;
		for (h = 0; h < c->n_hap; ++h) byh[h] = (rs_jc_t**)malloc((nh[h] + 1) * sizeof(rs_jc_t*)), pmax[h] = (int64_t*)malloc((nh[h] + 1) * 8), nh[h] = 0;
		for (i = 0; i < n; ++i) byh[a[i].h][nh[a[i].h]++] = &a[i], car[(size_t)a[i].aid * W + a[i].h / 64] |= 1ULL << (a[i].h % 64);
		for (h = 0; h < c->n_hap; ++h) {
			qsort(byh[h], nh[h], sizeof(rs_jc_t*), rs_cmp_ns);
			for (k = 0; k < nh[h]; ++k) pmax[h][k] = k? (pmax[h][k - 1] > byh[h][k]->ne? pmax[h][k - 1] : byh[h][k]->ne) : byh[h][k]->ne;
		}
		for (i = 0; i < na; ++i) first[i] = -1;
		for (i = 0; i < n; ++i) if (first[a[i].aid] < 0) first[a[i].aid] = i;
		for (k = 0; k < na; ++k) {
			const rs_jc_t *x = &a[first[k]];
			int64_t ns = x->ns, ne = x->ne, nalt = 0, nref = 0, nmis = 0, noth = 0, nl = 0, *lens = (int64_t*)malloc((c->n_hap + 1) * 8);
			char (*hs)[16] = (char(*)[16])malloc((c->n_hap + 1) * 16); int nhs = 0;
			for (h = 0; h < c->n_hap; ++h) {
				int8_t gt; int u, inside = 0;
				for (u = 0; u < res[h].niv; ++u) if (res[h].iv[u][0] <= ns && ne <= res[h].iv[u][1]) { inside = 1; break; }
				if (!inside) gt = -1;
				else if (car[(size_t)k * W + h / 64] >> (h % 64) & 1) gt = 1;
				else {
					int64_t lo = 0, hi = nh[h], q; int oth = 0;
					while (lo < hi) { int64_t md = (lo + hi) / 2; if (byh[h][md]->ns < ne) lo = md + 1; else hi = md; }  // calls with need start < ne
					for (q = lo - 1; q >= 0 && pmax[h][q] > ns; --q)   // need intervals intersecting this row's; exact test as common.overlaps
						if (byh[h][q]->ne > ns && byh[h][q]->aid != k && rs_overlaps(x, byh[h][q])) { oth = 1; break; }
					gt = oth? 2 : 0;
				}
				G[k * c->n_hap + h] = gt;
				if (gt == 1) ++nalt; else if (gt == 0) ++nref; else if (gt == -1) ++nmis; else ++noth;
			}
			if (x->type == 'I') { // median carrier length, distinct hashes
				for (i = first[k]; i < n && a[i].aid == k; ++i) {
					int z, dup = 0; char hb[16];
					if (nl < c->n_hap) lens[nl++] = a[i].len;
					snprintf(hb, sizeof(hb), "%012llx", (unsigned long long)a[i].hash);
					for (z = 0; z < nhs; ++z) if (strcmp(hs[z], hb) == 0) dup = 1;
					if (!dup && nhs < c->n_hap) strcpy(hs[nhs++], hb);
				}
				qsort(lens, nl, 8, rs_cmp_i64);
			}
			{
				const char *ty = x->type == 'S'? "SNP" : x->type == 'd'? "del" : x->type == 'i'? "ins" : x->type == 'D'? "DEL" : "INS";
				rs_printf(ss, "%s\t%ld\t%s\t%s\t%s\t%ld\t", g->chrom, (long)x->pos + 1, x->c->ref, x->type == 'I'? "<INS>" : x->c->alt, ty, (long)(x->type == 'I'? lens[nl / 2] : x->len));
				if (x->type == 'I') {   // sorted hash list
					int z, z2; for (z = 0; z < nhs; ++z) for (z2 = z + 1; z2 < nhs; ++z2) if (strcmp(hs[z], hs[z2]) > 0) { char t[16]; strcpy(t, hs[z]); strcpy(hs[z], hs[z2]); strcpy(hs[z2], t); }
					for (z = 0; z < nhs; ++z) rs_printf(ss, "%s%s", z? "," : "", hs[z]);
				}
				rs_printf(ss, "\t%s\t%ld\t%ld\t%ld\t%ld\n", g->name, (long)nalt, (long)nref, (long)nmis, (long)noth);
			}
			free(lens); free(hs);
		}
		for (h = 0; h < c->n_hap; ++h) free(byh[h]), free(pmax[h]);
		free(byh); free(nh); free(pmax); free(car); free(first);
	}
	free(a);
	*G_ = G;
	return na;
}


/* <DIV> rows (-D): masked diverged blocks typed as alleles. Cluster = union of overlapping masked spans of all haplotypes in
 * the region; a haplotype's allele = its sequence between the haplotype bases aligned (=/X) to span start - 1 and span end;
 * equal to the reference -> 0; one row per distinct non-reference sequence (1 this allele, 2 another); -1 when an edge
 * base is not aligned. Hash (FNV-1a, 48 bit) and sequence of each allele in PREFIX.div_alleles.tsv. */
static int64_t rs_hpos(const rs_res_t *r, int64_t pos) // haplotype index of the base aligned by =/X to reference pos, or -1
{
	int64_t k, rr = r->rL, q = 0;
	for (k = 0; k < r->ops.n; ++k) {
		char op = r->ops.a[k].op; int64_t len = r->ops.a[k].len;
		if (op == '=' || op == 'X') { if (pos >= rr && pos < rr + len) return q + (pos - rr); rr += len, q += len; }
		else if (op == 'D' || op == 'U') { if (pos >= rr && pos < rr + len) return -1; rr += len; }
		else q += len;   // I, V
		if (rr > pos) return -1;
	}
	return -1;
}
static int rs_cmp_span(const void *a, const void *b) { const int64_t *x = (const int64_t*)a, *y = (const int64_t*)b; return x[0] < y[0]? -1 : x[0] > y[0]; }
static int rs_edit_le(const char *a, int64_t la, const char *b, int64_t lb, int64_t k) // banded Levenshtein: distance <= k ?
{
	int64_t i, j, *prev, *cur, INF = k + 1; int ok;
	if ((la > lb? la - lb : lb - la) > k) return 0;
	prev = (int64_t*)malloc((lb + 1) * 8); cur = (int64_t*)malloc((lb + 1) * 8);
	for (j = 0; j <= lb; ++j) prev[j] = j <= k? j : INF;
	for (i = 1; i <= la; ++i) {
		int64_t lo = i - k > 1? i - k : 1, hi = i + k < lb? i + k : lb, mn = INF;
		cur[0] = i <= k? i : INF;
		for (j = 1; j < lo; ++j) cur[j] = INF;
		for (j = lo; j <= hi; ++j) {
			int64_t v = prev[j - 1] + (a[i - 1] != b[j - 1]);
			if (prev[j] + 1 < v) v = prev[j] + 1;
			if (cur[j - 1] + 1 < v) v = cur[j - 1] + 1;
			cur[j] = v > INF? INF : v; if (v < mn) mn = v;
		}
		for (j = hi + 1; j <= lb; ++j) cur[j] = INF;
		if (mn > k) { free(prev); free(cur); return 0; }
		{ int64_t *t = prev; prev = cur; cur = t; }
	}
	ok = prev[lb] <= k; free(prev); free(cur);
	return ok;
}
static int64_t rs_div_one(const rs_ctx_t *c, int ri, rs_res_t *res, int64_t s0, int64_t e0, rs_str_t *ss, rs_str_t *sd, int8_t **G_, int64_t nrow)
{
	const rs_reg_t *g = &c->reg[ri]; int64_t i, j; int h, na = 0, ng = 0, NH = c->n_hap + 1;
	int *code = (int*)malloc(NH * sizeof(int)), *ac = (int*)malloc(NH * sizeof(int)), *grp = (int*)malloc(NH * sizeof(int)), *gid = (int*)malloc(NH * sizeof(int)), *rep = (int*)malloc(NH * sizeof(int));
	char **aseq = (char**)malloc(NH * sizeof(char*)); int64_t *alen = (int64_t*)malloc(NH * 8); const char *ref = 0; int8_t *G = *G_;
	for (h = 0; h < c->n_hap; ++h) { // allele per haplotype: -1 edges not aligned, 0 reference, >= 1 allele index + 1
		const rs_res_t *r = &res[h]; int64_t qa, qb, L; const char *hs;
		code[h] = -1;
		if (h == c->ref_idx) { code[h] = 0; continue; }   // the reference carries the reference sequence by definition
		if (!r->H || s0 - 1 < r->rL || e0 >= r->rL + r->lR) continue;
		if (!ref) ref = r->R + (s0 - r->rL);
		qa = rs_hpos(r, s0 - 1); qb = rs_hpos(r, e0);
		if (qa < 0 || qb < 0 || qb <= qa) continue;
		hs = r->H + qa + 1; L = qb - qa - 1;
		if (L == e0 - s0 && memcmp(hs, r->R + (s0 - r->rL), L) == 0) { code[h] = 0; continue; }
		for (i = 0; i < na; ++i) if (alen[i] == L && memcmp(aseq[i], hs, L) == 0) break;
		if (i == na) aseq[na] = (char*)hs, alen[na] = L, ac[na] = 0, ++na;
		code[h] = (int)i + 1, ac[i]++;
	}
	// groups: single linkage at edit distance <= max(2, frac x longer length) (-E); off: one group per sequence
	for (i = 0; i < na; ++i) grp[i] = (int)i;
	if (c->div_frac > 0)
		for (i = 0; i < na; ++i) for (j = i + 1; j < na; ++j) {
			int64_t mx = alen[i] > alen[j]? alen[i] : alen[j], k = (int64_t)(c->div_frac * mx); if (k < 2) k = 2;
			if (grp[i] != grp[j] && rs_edit_le(aseq[i], alen[i], aseq[j], alen[j], k)) { int gi = grp[i], gj = grp[j], z; for (z = 0; z < na; ++z) if (grp[z] == gj) grp[z] = gi; }
		}
	for (i = 0; i < na; ++i) { int z; for (z = 0; z < ng; ++z) if (gid[z] == grp[i]) break; if (z == ng) gid[ng] = grp[i], rep[ng] = (int)i, ++ng; else if (ac[i] > ac[rep[z]]) rep[z] = (int)i; }
	for (j = 0; j < ng; ++j) { // one row per group, represented by its most frequent member
		int64_t nalt = 0, nref = 0, nmis = 0, noth = 0; int r_ = rep[j], nm = 0; uint64_t hv = rs_fnv(aseq[r_], alen[r_]) & 0xffffffffffffULL;
		for (i = 0; i < na; ++i) if (grp[i] == gid[j]) ++nm;
		G = (int8_t*)realloc(G, (nrow + 1) * c->n_hap);
		for (h = 0; h < c->n_hap; ++h) {
			int8_t gt = code[h] < 0? -1 : code[h] == 0? 0 : grp[code[h] - 1] == gid[j]? 1 : 2;
			G[nrow * c->n_hap + h] = gt;
			if (gt == 1) ++nalt; else if (gt == 0) ++nref; else if (gt == -1) ++nmis; else ++noth;
		}
		rs_printf(ss, "%s\t%ld\t%c\t<DIV>\tDIV\t%ld\t%012llx:%ld:%d\t%s\t%ld\t%ld\t%ld\t%ld\n", g->chrom, (long)s0 + 1, ref? ref[0] : 'N', (long)(e0 - s0),
				  (unsigned long long)hv, (long)alen[r_], nm, g->name, (long)nalt, (long)nref, (long)nmis, (long)noth);
		for (i = 0; i < na; ++i) if (grp[i] == gid[j]) {
			rs_printf(sd, "%s\t%s\t%ld\t%ld\t%012llx\t%ld\t%d\t%012llx\t", g->name, g->chrom, (long)s0 + 1, (long)e0, (unsigned long long)(rs_fnv(aseq[i], alen[i]) & 0xffffffffffffULL), (long)alen[i], ac[i], (unsigned long long)hv);
			rs_puts(sd, aseq[i], alen[i]); rs_puts(sd, "\n", 1);
		}
		++nrow;
	}
	*G_ = G;
	free(code); free(ac); free(grp); free(gid); free(rep); free(aseq); free(alen);
	return nrow;
}
static int64_t rs_div(const rs_ctx_t *c, int ri, rs_res_t *res, rs_str_t *ss, rs_str_t *sd, int8_t **G_, int64_t nrow0)
{
	int64_t n = 0, i, k, ncl = 0, nrow = nrow0; int h;
	int64_t (*sp)[2], (*cl)[2];
	for (h = 0; h < c->n_hap; ++h) n += res[h].nms;
	if (n == 0) return nrow;
	sp = (int64_t(*)[2])malloc(n * sizeof(*sp)); cl = (int64_t(*)[2])malloc(n * sizeof(*cl));
	for (h = 0, n = 0; h < c->n_hap; ++h) for (i = 0; i < res[h].nms; ++i) sp[n][0] = res[h].ms[i][0], sp[n][1] = res[h].ms[i][1], ++n;
	qsort(sp, n, sizeof(*sp), rs_cmp_span);
	for (i = 0; i < n; ++i) {
		if (ncl && sp[i][0] <= cl[ncl - 1][1]) { if (sp[i][1] > cl[ncl - 1][1]) cl[ncl - 1][1] = sp[i][1]; }
		else cl[ncl][0] = sp[i][0], cl[ncl][1] = sp[i][1], ++ncl;
	}
	for (k = 0; k < ncl; ++k) {
		int64_t s0 = cl[k][0], e0 = cl[k][1], L = e0 - s0, x, cur;
		if (c->div_split > 0 && L > 2 * c->div_split) {
			// cut where every haplotype with an alignment here has =/X columns for >= div_split bp (run midpoints)
			uint8_t *all = (uint8_t*)malloc(L), *msk = (uint8_t*)calloc(L, 1); int nal = 0;
			memset(all, 1, L);
			for (h = 0; h < c->n_hap; ++h) {
				const rs_res_t *r = &res[h]; int64_t rr, q;
				if (!r->H || h == c->ref_idx) continue;
				{ uint8_t *on = (uint8_t*)calloc(L, 1); int64_t kk;
				  for (kk = 0, rr = r->rL, q = 0; kk < r->ops.n; ++kk) {
					char op = r->ops.a[kk].op; int64_t len = r->ops.a[kk].len, z;
					if (op == '=' || op == 'X') { for (z = 0; z < len; ++z) if (rr + z >= s0 && rr + z < e0) on[rr + z - s0] = 1; rr += len; }
					else if (op == 'D' || op == 'U') rr += len;
					if (rr >= e0) break;
				  }
				  for (x = 0; x < L; ++x) all[x] &= on[x];
				  free(on); ++nal; }
				for (i = 0; i < r->nms; ++i) for (x = r->ms[i][0] > s0? r->ms[i][0] : s0; x < (r->ms[i][1] < e0? r->ms[i][1] : e0); ++x) msk[x - s0] = 1;
			}
			cur = s0;
			for (x = 0; x < L;) {
				int64_t y = x;
				if (!all[x]) { ++x; continue; }
				while (y < L && all[y]) ++y;
				if (y - x >= c->div_split && x > 0 && y < L) { // cut at the middle of the shared aligned run
					int64_t cut = s0 + (x + y) / 2, z, any = 0;
					for (z = cur - s0; z < cut - s0; ++z) if (msk[z]) { any = 1; break; }
					if (any) nrow = rs_div_one(c, ri, res, cur, cut, ss, sd, G_, nrow);
					cur = cut; __atomic_add_fetch((int64_t*)&c->n_div_cut, 1, __ATOMIC_RELAXED);
				}
				x = y;
			}
			{ int64_t z, any = 0; for (z = cur - s0; z < L; ++z) if (msk[z]) { any = 1; break; } if (any) nrow = rs_div_one(c, ri, res, cur, e0, ss, sd, G_, nrow); }
			free(all); free(msk); (void)nal;
		} else nrow = rs_div_one(c, ri, res, s0, e0, ss, sd, G_, nrow);
	}
	free(sp); free(cl);
	return nrow;
}
static void rs_res_free(rs_res_t *r)
{
	int64_t i;
	for (i = 0; i < r->ncv; ++i) free(r->cv[i].ref), free(r->cv[i].alt), free(r->cv[i].ins);
	free(r->cv); free(r->iv); free(r->sv); free(r->si); free(r->sc); free(r->ms); free(r->R); free(r->H); free(r->ops.a);
	memset(r, 0, sizeof(*r));
}

static void rs_region(void *data, long ri, int tid)
{
	rs_ctx_t *c = (rs_ctx_t*)data;
	rs_res_t *res = (rs_res_t*)calloc(c->n_hap, sizeof(rs_res_t));
	rs_cache_t cache = {0,0,0};
	int h, k; double t0;
	rs_str_t a1 = {0,0,0}, a2 = {0,0,0}, a3 = {0,0,0}, ss = {0,0,0}, sdv = {0,0,0};
	int8_t *G = 0; int64_t nrow = 0;
	for (h = 0; h < c->n_hap; ++h) rs_hap(c, (int)ri, h, tid, (c->reuse || c->memo)? &cache : 0, &res[h]);
	for (k = 0; k < cache.n; ++k) { free(cache.e[k].H); free(cache.e[k].an); free(cache.e[k].ops.a); free(cache.e[k].sg); }
	free(cache.e);
	{ int64_t z; for (z = 0; z < cache.sn; ++z) free(cache.se[z].R), free(cache.se[z].A), free(cache.se[z].ops.a); free(cache.se); free(cache.hidx); }
	if (c->phase == 1) { for (h = 0; h < c->n_hap; ++h) rs_res_free(&res[h]); free(res); return; }
	t0 = rs_now();
	if (c->fj) nrow = rs_joint(c, (int)ri, res, &ss, &G);
	if (c->fj && c->div) nrow = rs_div(c, (int)ri, res, &ss, &sdv, &G, nrow);
	for (h = 0; h < c->n_hap; ++h) {
		if (res[h].sv) rs_puts(&a1, res[h].sv, strlen(res[h].sv));
		if (res[h].si) rs_puts(&a2, res[h].si, strlen(res[h].si));
		if (res[h].sc) rs_puts(&a3, res[h].sc, strlen(res[h].sc));
		rs_res_free(&res[h]);
	}
	free(res);
	c->t_joint[tid] += rs_now() - t0;
	c->out_calls[ri] = a1.s; c->out_ivl[ri] = a2.s; c->out_cell[ri] = a3.s; c->out_sites[ri] = ss.s; c->out_geno[ri] = G; c->out_nrow[ri] = nrow; c->out_div[ri] = sdv.s;
	pthread_mutex_lock(&c->out_lock);   // stream: write every finished region once all earlier ones are written
	c->done[ri] = 1;
	while (c->next_out < c->n_task && c->done[c->next_out]) {
		long x = c->next_out++;
		if (c->fc && c->out_calls[x]) fputs(c->out_calls[x], c->fc);
		if (c->fi && c->out_ivl[x]) fputs(c->out_ivl[x], c->fi);
		if (c->fs && c->out_cell[x]) fputs(c->out_cell[x], c->fs);
		if (c->fd && c->out_div[x]) fputs(c->out_div[x], c->fd);
		free(c->out_div[x]); c->out_div[x] = 0;
		if (c->fj && c->out_sites[x]) {
			const char *p = c->out_sites[x], *q;
			while (*p) { q = strchr(p, '\n'); fprintf(c->fj, "%ld\t", (long)c->n_site++); fwrite(p, 1, q - p + 1, c->fj); p = q + 1; }
			if (c->out_nrow[x]) fwrite(c->out_geno[x], 1, c->out_nrow[x] * c->n_hap, c->fg);
		}
		free(c->out_calls[x]); free(c->out_ivl[x]); free(c->out_cell[x]); free(c->out_sites[x]); free(c->out_geno[x]);
		c->out_calls[x] = c->out_ivl[x] = c->out_cell[x] = c->out_sites[x] = 0; c->out_geno[x] = 0;
	}
	pthread_mutex_unlock(&c->out_lock);
}

/* prefetch: one job per haplotype reads all its located intervals in file order */
typedef struct { int64_t off, jid; } rs_fo_t;
static int rs_cmp_fo(const void *x, const void *y) { const rs_fo_t *a = (const rs_fo_t*)x, *b = (const rs_fo_t*)y; return a->off < b->off? -1 : a->off > b->off; }
static void rs_prefetch(void *data, long h, int tid)
{
	rs_ctx_t *c = (rs_ctx_t*)data; long ri, n = 0, i; rs_fo_t *o = (rs_fo_t*)malloc(c->n_reg * sizeof(rs_fo_t));
	double t0 = rs_now();
	for (ri = 0; ri < c->n_reg; ++ri) {
		long jid = ri * c->n_hap + h;
		if (c->loc_e[jid]) o[n].off = c->loc_e[jid]->off + c->loc_I0[jid] / c->loc_e[jid]->lb * c->loc_e[jid]->lw, o[n].jid = jid, ++n;
	}
	qsort(o, n, sizeof(rs_fo_t), rs_cmp_fo);
	for (i = 0; i < n; ++i) { long jid = o[i].jid; c->preL[jid] = rs_fai_fetch(c->fa[h], c->loc_e[jid], c->loc_I0[jid], c->loc_I1[jid], &c->preH[jid]); }
	free(o);
	c->t_fetch[tid] += rs_now() - t0;
}
typedef struct { rs_ctx_t *c; } rs_rl_t;
static void rs_load_ref(void *data, long ci, int tid)
{
	rs_ctx_t *c = (rs_ctx_t*)data; const rs_faie_t *e; char t2[1024];
	e = rs_fai_get(c->fa[c->ref_idx], c->chr[ci]);
	if (e == 0) { snprintf(t2, sizeof(t2), "%s_%s", c->hap[c->ref_idx], c->chr[ci]); e = rs_fai_get(c->fa[c->ref_idx], t2); }
	c->rlen[ci] = e? rs_fai_fetch(c->fa[c->ref_idx], e, 0, e->len, &c->rseq[ci]) : 0;
	(void)tid;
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
	ketopt_t o = KETOPT_INIT; int ch, n_threads = 4, i, j, prefetch = 0, joint_out = 0, no_hap_out = 0;
	const char *asm_tsv = 0, *lift_fn = 0, *lens_fn = 0, *bed_fn = 0, *prefix = "regsnp", *fai_dir = 0, *only = 0;
	rs_ctx_t c; rb3_lift_t *lf; rs_load_t L; double T0, Tload, Trun; char line[8192];
	FILE *fp;
	memset(&c, 0, sizeof(c)); c.flank = 50000, c.cells = 400000000LL, c.min_run = 3, c.max_ivl = 1000000, c.uniq = 1, c.win_id = 0.85, c.gap_id = 0.80, c.mask_mode = 2, c.mask_rate = 0.10, c.mask_gap_rate = 0.20;
	while ((ch = ketopt(&o, argc, argv, 1, "a:L:l:b:o:t:F:w:c:r:H:m:US:X:i:g:pKQYRJNB:MWfDE:Z:G:y:T:", 0)) >= 0) {
		if (ch == 'a') asm_tsv = o.arg; else if (ch == 'L') lift_fn = o.arg; else if (ch == 'l') lens_fn = o.arg;
		else if (ch == 'b') bed_fn = o.arg; else if (ch == 'o') prefix = o.arg; else if (ch == 't') n_threads = atoi(o.arg);
		else if (ch == 'F') fai_dir = o.arg; else if (ch == 'w') c.flank = atol(o.arg); else if (ch == 'c') c.cells = atoll(o.arg);
		else if (ch == 'r') c.min_run = atoi(o.arg); else if (ch == 'm') c.max_ivl = atol(o.arg); else if (ch == 'U') c.uniq = 0; else if (ch == 'S') c.one_sided = atoi(o.arg); else if (ch == 'X') c.wide = atol(o.arg); else if (ch == 'i') c.win_id = atof(o.arg); else if (ch == 'g') c.gap_id = atof(o.arg);
		else if (ch == 'p') prefetch = 1; else if (ch == 'K') c.skip_ident = 1; else if (ch == 'Q') c.direct_snp = 1; else if (ch == 'Y') c.verify_snp = 1;
		else if (ch == 'R') c.reuse = 1; else if (ch == 'J') joint_out = 1; else if (ch == 'N') no_hap_out = 1; else if (ch == 'B') rs_g_narrow = atoi(o.arg); else if (ch == 'M') c.memo = 1; else if (ch == 'W') rs_g_swap = 1; else if (ch == 'f') c.fallback = 1; else if (ch == 'D') c.div = 1; else if (ch == 'E') c.div_frac = atof(o.arg); else if (ch == 'Z') c.div_split = atol(o.arg); else if (ch == 'G') rs_g_seed_depth = atoi(o.arg); else if (ch == 'y') c.mask_mode = atoi(o.arg); else if (ch == 'T') c.mask_rate = atof(o.arg); else if (ch == 'H') only = o.arg;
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
		fprintf(stderr, "  -i FLOAT diverged-block mask (-y 1): 100-bp windows below this identity are not aligned [0.85]; 0 switches the mask off in both rules\n");
		fprintf(stderr, "  -g FLOAT (-y 1) ... and between-anchor gaps below this identity [0.80]\n");
		fprintf(stderr, "  -p       locate all, then read each assembly in file order (and the reference into memory) before aligning\n");
		fprintf(stderr, "  -K       skip ksw2 for byte-identical segments   -Q emit equal-length segments with <= 3 isolated substitutions directly\n");
		fprintf(stderr, "  -Y       verify -Q against ksw2 (ksw2 result used; PREFIX.snp_verify.tsv)   -R reuse alignments of identical haplotypes in a region\n");
		fprintf(stderr, "  -J       write the joint table PREFIX.sites.tsv and PREFIX.geno.npy (int8 rows x haplotypes)   -N no per-haplotype outputs\n");
		fprintf(stderr, "  -E FLOAT with -D: group <DIV> alleles by single linkage at edit distance <= max(2, FLOAT x length) [0 = off]\n");
		fprintf(stderr, "  -y INT   diverged-block mask rule: 1 identity of all columns (indel bases counted; until v2); 2 events per aligned column [2],\n           an event = a mismatch or one gap opening of any length\n");
		fprintf(stderr, "  -T FLOAT with -y 2: mask 100-bp windows with >= FLOAT events per aligned column [0.10]; between-anchor gaps at >= 0.20\n");
		fprintf(stderr, "  -G INT   levels of unique 21-mer seeding inside gaps too big for one alignment [1]\n");
		fprintf(stderr, "  -Z INT   with -D: cut block clusters at runs of >= INT bp aligned (=/X) in every haplotype [0 = off]\n");
		fprintf(stderr, "  -D with -J: masked diverged blocks as <DIV> allele rows (one per distinct sequence per block cluster; PREFIX.div_alleles.tsv)\n");
		fprintf(stderr, "  -f fallback for cells without a lift run: pairwise-unique 31-mers in a window from the nearest lift anchors\n");
		fprintf(stderr, "  -M reuse between-anchor gap alignments of identical segments within a region\n");
		fprintf(stderr, "  -B INT   first ksw2 pass with band |lr-la| + INT, redone with the full band (+200) when the path comes within 8 bp of its edge [0 = off]\n");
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
	for (i = 1; i < c.n_hap; ++i) // lift --ref-prefix=REF_ matches sequence names by prefix: another assembly named REF... would be taken as reference
		if (strncmp(c.hap[i], c.hap[0], strlen(c.hap[0])) == 0) {
			fprintf(stderr, "[E::regsnp] assembly '%s' begins with the reference name '%s': ropebwt3 lift --ref-prefix matches names by prefix, so its "
					"sequences may have been taken as reference when the lift was built; rename it (no assembly name may begin with the reference name)\n", c.hap[i], c.hap[0]);
			return 1;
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
	// run: one job per region (all haplotypes, then the joint table); with -p first locate all, then read each assembly in file order
	{
		long n = c.n_reg; double Tloc = 0, Tpre = 0, Tref = 0, Tw;
		c.out_calls = (char**)calloc(n, sizeof(char*)); c.out_ivl = (char**)calloc(n, sizeof(char*)); c.out_cell = (char**)calloc(n, sizeof(char*));
		c.out_div = (char**)calloc(n, sizeof(char*));
		c.out_sites = (char**)calloc(n, sizeof(char*)); c.out_geno = (int8_t**)calloc(n, sizeof(int8_t*)); c.out_nrow = (int64_t*)calloc(n, 8);
		c.t_loc = (double*)calloc(n_threads, sizeof(double)); c.t_fetch = (double*)calloc(n_threads, sizeof(double));
		c.t_aln = (double*)calloc(n_threads, sizeof(double)); c.t_call = (double*)calloc(n_threads, sizeof(double)); c.t_joint = (double*)calloc(n_threads, sizeof(double));
		rs_g_skip_ident = c.skip_ident, rs_g_direct = c.direct_snp, rs_g_verify = c.verify_snp;
		if (c.verify_snp) { char fn[4096]; snprintf(fn, sizeof(fn), "%s.snp_verify.tsv", prefix); rs_g_vfp = fopen(fn, "w"); }
		{
			char fn[4096];
			if (!no_hap_out) {
				snprintf(fn, sizeof(fn), "%s.calls.tsv", prefix); c.fc = fopen(fn, "w");
				snprintf(fn, sizeof(fn), "%s.intervals.tsv", prefix); c.fi = fopen(fn, "w");
				snprintf(fn, sizeof(fn), "%s.cells.tsv", prefix); c.fs = fopen(fn, "w");
				fprintf(c.fc, "region\tassembly\tchrom\tpos\tref\talt\ttype\tlength\thash\tinserted\n");
				fprintf(c.fi, "region\tassembly\tchrom\tstart\tend\n");
				fprintf(c.fs, "region\tassembly\tstatus\torientation\tcontig\tinterval_start\tinterval_end\tleft_run\tright_run\tanchors\tsegments\treplaced\ttoo_big\tcalls_before_clip\tblocks\n");
			}
			if (joint_out) {
				char hdr[128]; FILE *fn2;
				snprintf(fn, sizeof(fn), "%s.sites.tsv", prefix); c.fj = fopen(fn, "w");
				fprintf(c.fj, "site\tchrom\tpos\tref\talt\ttype\tlength\tins_hashes\tregion\tn_alt\tn_ref\tn_missing\tn_other\n");
				snprintf(fn, sizeof(fn), "%s.geno.npy", prefix); c.fg = fopen(fn, "wb");
				memset(hdr, ' ', 128); fwrite(hdr, 1, 128, c.fg);   // header written at the end, when the row count is known
				if (c.div) { snprintf(fn, sizeof(fn), "%s.div_alleles.tsv", prefix); c.fd = fopen(fn, "w"); fprintf(c.fd, "region\tchrom\tstart\tend\thash\tallele_len\tcarriers\tgroup\tsequence\n"); }
				snprintf(fn, sizeof(fn), "%s.geno.names", prefix); fn2 = fopen(fn, "w");
				for (i = 0; i < c.n_hap; ++i) fprintf(fn2, "%s\n", c.hap[i]);
				fclose(fn2);
			}
			c.done = (uint8_t*)calloc(n, 1); c.n_task = n; c.next_out = 0; pthread_mutex_init(&c.out_lock, 0);
		}
		T0 = rs_now();
		if (prefetch) {
			long nt = (long)c.n_hap * c.n_reg;
			c.rseq = (char**)calloc(c.n_chr, sizeof(char*)); c.rlen = (int64_t*)calloc(c.n_chr, 8);
			Tw = rs_now(); kt_for(n_threads < c.n_chr? n_threads : c.n_chr, rs_load_ref, &c, c.n_chr); Tref = rs_now() - Tw;
			c.loc_I0 = (int64_t*)calloc(nt, 8); c.loc_I1 = (int64_t*)calloc(nt, 8); c.loc_e = (const rs_faie_t**)calloc(nt, sizeof(rs_faie_t*));
			c.preH = (char**)calloc(nt, sizeof(char*)); c.preL = (int64_t*)calloc(nt, 8);
			c.phase = 1; Tw = rs_now(); kt_for(n_threads, rs_region, &c, n); Tloc = rs_now() - Tw;
			Tw = rs_now(); kt_for(n_threads, rs_prefetch, &c, c.n_hap); Tpre = rs_now() - Tw;
			c.phase = 3;
		}
		kt_for(n_threads, rs_region, &c, n);
		Trun = rs_now() - T0;
		if (c.fc) fclose(c.fc), fclose(c.fi), fclose(c.fs);
		if (c.fd) fclose(c.fd);
		if (c.fj) {
			char hdr[129]; int l;
			fclose(c.fj);
			memcpy(hdr, "\x93NUMPY", 6); hdr[6] = 1, hdr[7] = 0, hdr[8] = 118, hdr[9] = 0;   // .npy v1.0, header length 118 (total 128)
			l = 10 + snprintf(hdr + 10, sizeof(hdr) - 10, "{'descr': '|i1', 'fortran_order': False, 'shape': (%ld, %d), }", (long)c.n_site, c.n_hap);
			memset(hdr + l, ' ', 127 - l); hdr[127] = '\n';
			fseek(c.fg, 0, SEEK_SET); fwrite(hdr, 1, 128, c.fg); fclose(c.fg);
		}
		if (rs_g_vfp) fclose(rs_g_vfp);
		{
			char fn[4096]; FILE *fs; double tl = 0, tf = 0, ta = 0, tc = 0, tj = 0; int64_t bp = 0;
			for (i = 0; i < n_threads; ++i) tl += c.t_loc[i], tf += c.t_fetch[i], ta += c.t_aln[i], tc += c.t_call[i], tj += c.t_joint[i];
			for (i = 0; i < c.n_reg; ++i) bp += c.reg[i].e - c.reg[i].s;
			snprintf(fn, sizeof(fn), "%s.timing.tsv", prefix); fs = fopen(fn, "w");
			fprintf(fs, "threads\tregions\thaplotypes\tref_bp\tload_wall_s\trun_wall_s\tlocate_thread_s\tfetch_thread_s\talign_thread_s\tcall_thread_s\tjoint_thread_s\tref_load_wall_s\tlocate_wall_s\tprefetch_wall_s\n");
			fprintf(fs, "%d\t%d\t%d\t%ld\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n", n_threads, c.n_reg, c.n_hap, (long)bp, Tload, Trun, tl, tf, ta, tc, tj, Tref, Tloc, Tpre);
			fclose(fs);
			fprintf(stderr, "[M::regsnp] run %.2f s wall (reference load %.2f, locate %.2f, prefetch %.2f); thread-seconds locate %.2f fetch %.2f align %.2f call %.2f joint %.2f; diverged-block mask %ld bp\n",
					Trun, Tref, Tloc, Tpre, tl, tf, ta, tc, tj, (long)c.n_masked_bp);
			{ int b; fprintf(stderr, "[M::regsnp] ksw2 calls/thread-s by lr+la: "); for (b = 0; b < 8; ++b) fprintf(stderr, "%s:%ld/%.1f ", (const char*[]){"<200","<500","<1k","<2k","<5k","<10k","<50k",">=50k"}[b], (long)rs_g_ksw_n[b], rs_g_ksw_t[b]); fprintf(stderr, "\n"); }
			fprintf(stderr, "[M::regsnp] identical segments skipped %ld; direct-SNP segments %ld; verified %ld (same as ksw2 %ld); alignments reused %ld; joint sites %ld; narrow band kept %ld, redone in the full band %ld; gaps reused from the region memo %ld; swapped %ld; fallback-located cells %ld; <DIV> cluster cuts %ld\n",
					(long)rs_g_n_ident, (long)rs_g_n_direct, (long)rs_g_n_ver, (long)rs_g_n_ver_same, (long)c.n_reuse, (long)c.n_site, (long)rs_g_n_narrow, (long)rs_g_n_wide, (long)rs_g_n_memo, (long)rs_g_n_swap, (long)c.n_fb, (long)c.n_div_cut);
		}
	}
	rb3_lift_destroy(lf);
	return 0;
}
