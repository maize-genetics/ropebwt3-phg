/* var.c -- `ropebwt3 var` and `ropebwt3 hapshare`:
 *
 *   var:      on-demand region & whole-genome multi-sample variant calling directly
 *             from a ropebwt3 index (no FASTAs, no intermediate per-sample gVCFs),
 *             streaming VCFv4.2, TASSEL HapMap, or numeric dosage directly to stdout
 *             (or gzip) for direct piping into GWAS tools (PLINK2, TASSEL, GEMMA, rMVP).
 *
 *   hapshare: direct read-free assembly haplotype-sharing windows from the index,
 *             emitting compact cluster groups, wide TSV matrices, or .npy arrays.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <errno.h>
#include <zlib.h>
#include "rb3priv.h"
#include "fm-index.h"
#include "io.h"
#include "ketopt.h"
#include "kalloc.h"
#include "kthread.h"
#include "lift.h"
#include "ps4g.h"
#include "isa.h"
#include "snap.h"
#include "asmvar.h"

/* ---------------- small streaming writer (plain FILE* or gzFile) ---------------- */

typedef struct {
	FILE *fp;
	gzFile gz;
	int is_gz, close_on_free;
} vh_out_t;

static int vh_out_open(vh_out_t *o, const char *fn, int force_gz)
{
	size_t l = fn? strlen(fn) : 0;
	memset(o, 0, sizeof(*o));
	o->is_gz = force_gz || (fn && l >= 3 && strcmp(fn + l - 3, ".gz") == 0);
	if (fn == 0 || strcmp(fn, "-") == 0) {
		if (o->is_gz) { o->gz = gzdopen(fileno(stdout), "wb"); o->close_on_free = 1; }
		else { o->fp = stdout; o->close_on_free = 0; }
	} else {
		if (o->is_gz) { o->gz = gzopen(fn, "wb"); o->close_on_free = 1; }
		else { o->fp = fopen(fn, "w"); o->close_on_free = 1; }
	}
	return (o->gz || o->fp)? 0 : -1;
}

static void vh_out_printf(vh_out_t *o, const char *fmt, ...)
{
	va_list ap;
	va_start(ap, fmt);
	if (o->is_gz) {
		char buf[4096], *p = buf;
		int n;
		va_list ap2;
		va_copy(ap2, ap);
		n = vsnprintf(buf, sizeof(buf), fmt, ap);
		if (n >= (int)sizeof(buf)) {
			p = (char*)malloc((size_t)n + 1);
			vsnprintf(p, (size_t)n + 1, fmt, ap2);
			gzwrite(o->gz, p, (unsigned)n);
			free(p);
		} else if (n > 0) {
			gzwrite(o->gz, buf, (unsigned)n);
		}
		va_end(ap2);
	} else {
		vfprintf(o->fp, fmt, ap);
	}
	va_end(ap);
}

static void vh_out_close(vh_out_t *o)
{
	if (o->is_gz && o->gz) { gzclose(o->gz); o->gz = 0; }
	else if (o->fp) {
		if (o->close_on_free) fclose(o->fp);
		else fflush(o->fp);
		o->fp = 0;
	}
}

/* ---------------- shared helpers: contig/region/sample parsing ---------------- */

static const char *vh_bare_contig(const char *nm)
{
	const char *us = strchr(nm, '_');
	return us? us + 1 : nm;
}

typedef struct {
	int64_t rsid, st, en;
} vh_reg_t;

static int64_t vh_find_ref_contig(const rb3_sid_t *sid, const uint8_t *is_ref, const char *name)
{
	int64_t i;
	for (i = 0; i < sid->n_seq; ++i)
		if (is_ref[i] && strcmp(sid->name[i], name) == 0) return i;
	for (i = 0; i < sid->n_seq; ++i)
		if (is_ref[i] && strcmp(vh_bare_contig(sid->name[i]), name) == 0) return i;
	return -1;
}

static int vh_parse_region(const rb3_sid_t *sid, const uint8_t *is_ref, const char *s, vh_reg_t *r)
{
	const char *col = strrchr(s, ':'), *dash;
	char *cname, *end;
	int64_t rsid, st, en, L;
	if (col == 0) {
		rsid = vh_find_ref_contig(sid, is_ref, s);
		if (rsid < 0) return -1;
		r->rsid = rsid, r->st = 0, r->en = sid->len[rsid];
		return 0;
	}
	cname = (char*)malloc((size_t)(col - s) + 1);
	memcpy(cname, s, (size_t)(col - s));
	cname[col - s] = 0;
	rsid = vh_find_ref_contig(sid, is_ref, cname);
	free(cname);
	if (rsid < 0) return -1;
	L = sid->len[rsid];
	dash = strchr(col + 1, '-');
	if (dash == 0) return -1;
	errno = 0;
	st = strtoll(col + 1, &end, 10);
	if (errno || end != dash || st < 0) return -1;
	en = strtoll(dash + 1, &end, 10);
	if (errno || *end != 0 || en <= st) return -1;
	if (st >= L) return -1;
	if (en > L) en = L;
	r->rsid = rsid, r->st = st, r->en = en;
	return 0;
}

static int vh_load_bed(const char *fn, const rb3_sid_t *sid, const uint8_t *is_ref, vh_reg_t **out, int64_t *n_out)
{
	FILE *fp = strcmp(fn, "-") == 0? stdin : fopen(fn, "r");
	char *line = 0;
	size_t cap = 0;
	ssize_t l;
	int64_t n = 0, m = 0;
	vh_reg_t *arr = 0;
	if (fp == 0) return -1;
	while ((l = getline(&line, &cap, fp)) >= 0) {
		char *c0, *c1, *c2;
		int64_t rsid, st, en, L;
		if (l == 0 || line[0] == '#' || line[0] == '\n') continue;
		c0 = strtok(line, "\t\r\n");
		c1 = strtok(0, "\t\r\n");
		c2 = strtok(0, "\t\r\n");
		if (!c0 || !c1 || !c2) continue;
		rsid = vh_find_ref_contig(sid, is_ref, c0);
		if (rsid < 0) continue;
		L = sid->len[rsid];
		st = atoll(c1), en = atoll(c2);
		if (st < 0) st = 0;
		if (en > L) en = L;
		if (en <= st) continue;
		if (n == m) { m = m? m << 1 : 64; arr = (vh_reg_t*)realloc(arr, (size_t)m * sizeof(vh_reg_t)); }
		arr[n].rsid = rsid, arr[n].st = st, arr[n].en = en;
		++n;
	}
	free(line);
	if (fp != stdin) fclose(fp);
	*out = arr, *n_out = n;
	return 0;
}

static int vh_select_samples(const rb3_gtab_t *gtab, int32_t ref_g, const char *lines_fn, const char *samples_csv,
							 int include_ref, int32_t **out_g, int32_t *out_n)
{
	int32_t *gs = 0, n = 0, m = 0, g;
	if (lines_fn || samples_csv) {
		if (lines_fn) {
			FILE *fp = fopen(lines_fn, "r");
			char line[4096];
			if (fp == 0) { fprintf(stderr, "ERROR: cannot open '%s'\n", lines_fn); return -1; }
			while (fgets(line, sizeof(line), fp)) {
				char *p = line + strcspn(line, " \t\r\n");
				*p = 0;
				if (line[0] == 0 || line[0] == '#') continue;
				g = rb3_gtab_find(gtab, line);
				if (g < 0) { fprintf(stderr, "ERROR: sample '%s' not found in index\n", line); free(gs); fclose(fp); return -1; }
				if (n == m) { m = m? m << 1 : 32; gs = (int32_t*)realloc(gs, (size_t)m * sizeof(int32_t)); }
				gs[n++] = g;
			}
			fclose(fp);
		}
		if (samples_csv) {
			char *dup = rb3_strdup(samples_csv), *tok = strtok(dup, ",");
			while (tok) {
				g = rb3_gtab_find(gtab, tok);
				if (g < 0) { fprintf(stderr, "ERROR: sample '%s' not found in index\n", tok); free(dup); free(gs); return -1; }
				if (n == m) { m = m? m << 1 : 32; gs = (int32_t*)realloc(gs, (size_t)m * sizeof(int32_t)); }
				gs[n++] = g;
				tok = strtok(0, ",");
			}
			free(dup);
		}
	} else {
		if (include_ref && ref_g >= 0) {
			m = gtab->n_gamete;
			gs = (int32_t*)malloc((size_t)m * sizeof(int32_t));
			gs[n++] = ref_g;
		} else {
			m = gtab->n_gamete;
			gs = (int32_t*)malloc((size_t)(m > 0? m : 1) * sizeof(int32_t));
		}
		for (g = 0; g < gtab->n_gamete; ++g)
			if (g != ref_g) gs[n++] = g;
	}
	*out_g = gs, *out_n = n;
	return 0;
}

/* Shared index context for var and hapshare */
typedef struct {
	rb3_fmi_t f;
	rb3_sid_t *sid;
	rb3_isa_t *isa;
	rb3_lift_t *lift;
	rb3_gtab_t *gtab;
	rb3_lift_ridx_t *ridx;
	uint8_t *is_ref;
	int32_t ref_g;
	int32_t lift_k;
	int64_t lift_win, lift_mad;
	int32_t min_support;
	int snap;
	rb3_snap_opt_t sopt;
} vh_idx_t;

static void vh_idx_free(vh_idx_t *x)
{
	free(x->is_ref);
	rb3_lift_ridx_destroy(x->ridx);
	rb3_lift_destroy(x->lift);
	rb3_gtab_destroy(x->gtab);
	rb3_isa_destroy(x->isa);
	if (x->f.e || x->f.r) rb3_fmi_free(&x->f);
	rb3_sid_destroy(x->sid);
}

static int vh_idx_load(vh_idx_t *x, const char *idx_fn, const char *lift_fn, const char *isa_fn,
					   const char *ref_prefix, int use_mmap, int lift_k, int lift_k_set, int n_threads)
{
	char *buf = RB3_CALLOC(char, strlen(idx_fn) + 16);
	int64_t i, n_ref = 0;
	size_t plen = strlen(ref_prefix);
	memset(x, 0, sizeof(*x));
	x->lift_win = 500000, x->lift_mad = 200000, x->min_support = 4, x->lift_k = lift_k > 0? lift_k : 100;
	x->snap = 1;
	rb3_snap_opt_init(&x->sopt);

	x->sid = rb3_sid_read(strcat(strcpy(buf, idx_fn), ".len.gz"));
	if (x->sid == 0 || x->sid->n_seq == 0) {
		fprintf(stderr, "ERROR: failed to read sequence lengths '%s'\n", buf);
		free(buf); return -1;
	}
	rb3_fmi_restore(&x->f, idx_fn, use_mmap);
	if (x->f.e == 0 && x->f.r == 0) {
		fprintf(stderr, "ERROR: failed to load FM-index '%s'\n", idx_fn);
		free(buf); vh_idx_free(x); return -1;
	}
	if (x->f.acc[1] != x->sid->n_seq * 2) {
		fprintf(stderr, "ERROR: index has %ld strings but .len.gz has %ld sequences\n", (long)x->f.acc[1], (long)x->sid->n_seq);
		free(buf); vh_idx_free(x); return -1;
	}
	if (isa_fn) x->isa = rb3_isa_restore(isa_fn);
	else {
		FILE *fp;
		strcat(strcpy(buf, idx_fn), ".isa");
		if ((fp = fopen(buf, "rb")) != 0) { fclose(fp); x->isa = rb3_isa_restore(buf); }
		else x->isa = rb3_isa_from_ssa_file(strcat(strcpy(buf, idx_fn), ".ssa"), x->sid->n_seq, x->sid->len, 12, RB3_ISA_FWD);
	}
	free(buf);
	if (x->isa == 0 || rb3_isa_check_fmi(x->isa, &x->f) < 0) {
		fprintf(stderr, "ERROR: no usable entry points (.isa or .ssa) for '%s'\n", idx_fn);
		vh_idx_free(x); return -1;
	}
	x->is_ref = RB3_CALLOC(uint8_t, x->sid->n_seq);
	x->gtab = rb3_gtab_build(x->sid);
	x->ref_g = -1;
	for (i = 0; i < x->sid->n_seq; ++i) {
		if (strncmp(x->sid->name[i], ref_prefix, plen) == 0 &&
			(x->sid->name[i][plen] == '_' || x->sid->name[i][plen] == 0)) {
			x->is_ref[i] = 1, ++n_ref;
			if (x->ref_g < 0) x->ref_g = x->gtab->sid2g[i];
		}
	}
	if (n_ref == 0) {
		fprintf(stderr, "ERROR: no reference sequence matches --ref-prefix '%s'\n", ref_prefix);
		vh_idx_free(x); return -1;
	}
	x->lift = rb3_lift_restore_mmap(lift_fn, use_mmap);
	if (x->lift == 0) {
		fprintf(stderr, "ERROR: failed to load liftover '%s'\n", lift_fn);
		vh_idx_free(x); return -1;
	}
	if (rb3_lift_n_seq(x->lift) != x->sid->n_seq) {
		fprintf(stderr, "ERROR: liftover covers %ld sequences but .len.gz has %ld\n", (long)rb3_lift_n_seq(x->lift), (long)x->sid->n_seq);
		vh_idx_free(x); return -1;
	}
	if (rb3_lift_seq_hash(x->lift) != 0 && rb3_lift_seq_hash(x->lift) != rb3_sid_hash(x->sid))
		fprintf(stderr, "[W::%s] liftover sequence checksum does not match .len.gz\n", __func__);
	if (rb3_lift_k(x->lift) > 0) {
		if (!lift_k_set) x->lift_k = rb3_lift_k(x->lift);
		else if (x->lift_k != rb3_lift_k(x->lift))
			fprintf(stderr, "[W::%s] --lift-k=%d differs from lift metadata k=%d\n", __func__, x->lift_k, rb3_lift_k(x->lift));
	}
	rb3_lift_set_local(20000, 1000);
	x->ridx = rb3_lift_ridx_build_mt(x->lift, x->gtab->sid2g, x->gtab->n_gamete, n_threads);
	return 0;
}

/* Project reference interval [rst, ren) on rsid into gamete g and extract oriented nt6 sequence.
 * Uses snap refinement on 64-bp flanks when x->snap is enabled. Returns malloc'd buffer or NULL. */
static uint8_t *vh_extract_asm(const vh_idx_t *x, void *km, int32_t g, int64_t rsid, int64_t rst, int64_t ren,
							   const uint8_t *ref_seq, int64_t *out_len)
{
	int64_t rlen = ren - rst, Lr = x->sid->len[rsid], Lc;
	int64_t csid0 = -1, csid1 = -1, cp0 = -1, cp1 = -1, st, en;
	int sg0 = 0, sg1 = 0, ok0, ok1, sign;
	uint8_t *buf;
	*out_len = 0;
	if (g == x->ref_g) {
		buf = (uint8_t*)malloc((size_t)rlen);
		memcpy(buf, ref_seq, (size_t)rlen);
		*out_len = rlen;
		return buf;
	}
	ok0 = rb3_lift_project_inv(x->ridx, km, g, rsid, rst, x->lift_win, x->lift_mad, x->min_support, x->lift_k, &csid0, &cp0, &sg0, 0);
	ok1 = rb3_lift_project_inv(x->ridx, km, g, rsid, ren - 1, x->lift_win, x->lift_mad, x->min_support, x->lift_k, &csid1, &cp1, &sg1, 0);
	if (!ok0 || !ok1 || csid0 != csid1 || sg0 != sg1) return 0;
	sign = sg0;
	Lc = x->sid->len[csid0];
	if (sign > 0) { st = cp0, en = cp1 + 1; }
	else { st = cp1, en = cp0 + 1; }
	if (st > en) { int64_t t = st; st = en, en = t; }
	if (x->snap && rlen >= 32) {
		int32_t F = rlen < 64? (int32_t)(rlen / 2) : 64;
		int64_t r1 = 200, wlo, whi, flo, fhi, wlen;
		uint8_t *win;
		rb3_snap_res_t sr;
		if (F >= x->sopt.min_aligned) {
			/* snap left boundary */
			int64_t p0 = sign > 0? st : Lc - en;
			wlo = p0 - r1, whi = p0 + F + r1;
			if (wlo < 0) wlo = 0;
			if (whi > Lc) whi = Lc;
			wlen = whi - wlo;
			if (wlen >= F) {
				win = (uint8_t*)malloc((size_t)wlen);
				flo = sign > 0? wlo : Lc - whi, fhi = sign > 0? whi : Lc - wlo;
				if (rb3_isa_extract(&x->f, x->isa, csid0 * 2, flo, fhi, win) >= 0) {
					if (sign < 0) rb3_revcomp6(wlen, win);
					if (rb3_snap_align(ref_seq, F, win, (int32_t)wlen, &x->sopt, &sr) == RB3_SNAP_OK && sr.q_first == 0) {
						int64_t np0 = wlo + sr.t_first;
						if (sign > 0) st = np0;
						else en = Lc - np0;
					}
				}
				free(win);
			}
			/* snap right boundary */
			int64_t p1 = sign > 0? en : Lc - st;
			wlo = p1 - F - r1, whi = p1 + r1;
			if (wlo < 0) wlo = 0;
			if (whi > Lc) whi = Lc;
			wlen = whi - wlo;
			if (wlen >= F) {
				win = (uint8_t*)malloc((size_t)wlen);
				flo = sign > 0? wlo : Lc - whi, fhi = sign > 0? whi : Lc - wlo;
				if (rb3_isa_extract(&x->f, x->isa, csid0 * 2, flo, fhi, win) >= 0) {
					if (sign < 0) rb3_revcomp6(wlen, win);
					if (rb3_snap_align(ref_seq + rlen - F, F, win, (int32_t)wlen, &x->sopt, &sr) == RB3_SNAP_OK && sr.q_last == F - 1) {
						int64_t np1 = wlo + sr.t_last + 1;
						if (sign > 0) en = np1;
						else st = Lc - np1;
					}
				}
				free(win);
			}
		}
	}
	(void)Lr;
	if (st < 0) st = 0;
	if (en > Lc) en = Lc;
	if (en <= st) return 0;
	if (en - st > rlen * 3 + 50000) return 0;
	buf = (uint8_t*)malloc((size_t)(en - st));
	if (rb3_isa_extract(&x->f, x->isa, csid0 * 2, st, en, buf) < 0) { free(buf); return 0; }
	if (sign < 0) rb3_revcomp6(en - st, buf);
	*out_len = en - st;
	return buf;
}

/* ---------------- `ropebwt3 var` ---------------- */

typedef struct {
	const vh_idx_t *idx;
	const int32_t *samples;
	int32_t n_samp;
	int64_t rsid, st, en;
	const uint8_t *ref_seq;
	uint8_t **gst;           /* [n_samp][en - st] */
	rb3_var_ins_t **ins;     /* [n_samp] */
	int64_t *n_ins;          /* [n_samp] */
	void **km;
} var_work_t;

static void var_worker(void *data, long si, int tid)
{
	var_work_t *w = (var_work_t*)data;
	int64_t rlen = w->en - w->st, alen = 0;
	int32_t g = w->samples[si];
	uint8_t *aseq;
	if (g == w->idx->ref_g) {
		int64_t i;
		w->gst[si] = (uint8_t*)malloc((size_t)rlen);
		for (i = 0; i < rlen; ++i)
			w->gst[si][i] = (w->ref_seq[i] >= 1 && w->ref_seq[i] <= 4)? RB3_VAR_MATCH : RB3_VAR_UNK;
		return;
	}
	aseq = vh_extract_asm(w->idx, w->km[tid], g, w->rsid, w->st, w->en, w->ref_seq, &alen);
	if (aseq == 0 || alen == 0) { free(aseq); return; }
	w->gst[si] = (uint8_t*)malloc((size_t)rlen);
	rb3_asm_align_segment(w->ref_seq, rlen, aseq, alen, w->idx->lift_k, w->gst[si],
						  w->ins? &w->ins[si] : 0, w->n_ins? &w->n_ins[si] : 0);
	free(aseq);
}

enum { VAR_FMT_VCF = 0, VAR_FMT_HAPMAP = 1, VAR_FMT_DOSAGE = 2 };

static const char vh_nt[] = "NACGTN";

static void var_emit_region(vh_out_t *out, const vh_idx_t *idx, const int32_t *samples, int32_t n_samp,
							int64_t rsid, int64_t st, int64_t en, int fmt, int snps_only,
							int biallelic_only, int diploid, double min_maf, double max_miss,
							int n_threads, void **km)
{
	int64_t rlen = en - st, i;
	int32_t s;
	uint8_t *ref_seq = (uint8_t*)malloc((size_t)rlen);
	const char *chrom = vh_bare_contig(idx->sid->name[rsid]);
	var_work_t w;
	int32_t *gt;
	if (rb3_isa_extract(&idx->f, idx->isa, rsid * 2, st, en, ref_seq) < 0) { free(ref_seq); return; }
	memset(&w, 0, sizeof(w));
	w.idx = idx, w.samples = samples, w.n_samp = n_samp;
	w.rsid = rsid, w.st = st, w.en = en, w.ref_seq = ref_seq, w.km = km;
	w.gst = (uint8_t**)calloc((size_t)n_samp, sizeof(uint8_t*));
	if (fmt == VAR_FMT_VCF && !snps_only) {
		w.ins = (rb3_var_ins_t**)calloc((size_t)n_samp, sizeof(rb3_var_ins_t*));
		w.n_ins = (int64_t*)calloc((size_t)n_samp, sizeof(int64_t));
	}
	kt_for(n_threads, var_worker, &w, n_samp);

	gt = (int32_t*)malloc((size_t)n_samp * sizeof(int32_t));
	for (i = 0; i < rlen; ++i) {
		uint8_t rb = ref_seq[i];
		int32_t cnt[6] = {0,0,0,0,0,0}, alt_ord[4], n_alt = 0, called = 0, a, b;
		int64_t max_ac = 0;
		double maf, fmiss;
		int32_t alt_map[6] = {-1,-1,-1,-1,-1,-1};
		if (rb < 1 || rb > 4) continue;
		for (s = 0; s < n_samp; ++s) {
			uint8_t g = w.gst[s]? w.gst[s][i] : RB3_VAR_NONE;
			if (g == RB3_VAR_MATCH) { ++cnt[rb]; ++called; }
			else if (g >= RB3_VAR_SNP_A && g <= RB3_VAR_SNP_T) { ++cnt[g - 1]; ++called; }
		}
		if (called == 0) continue;
		/* collect alt alleles sorted by descending frequency */
		for (a = 1; a <= 4; ++a) if (a != rb && cnt[a] > 0) alt_ord[n_alt++] = a;
		if (n_alt == 0) continue;
		for (a = 0; a < n_alt; ++a)
			for (b = a + 1; b < n_alt; ++b)
				if (cnt[alt_ord[b]] > cnt[alt_ord[a]]) { int32_t t = alt_ord[a]; alt_ord[a] = alt_ord[b]; alt_ord[b] = t; }
		if (biallelic_only && n_alt > 1) continue;
		if (fmt == VAR_FMT_DOSAGE && n_alt != 1) continue;
		alt_map[rb] = 0;
		for (a = 0; a < n_alt; ++a) alt_map[alt_ord[a]] = a + 1;
		max_ac = cnt[rb];
		for (a = 0; a < n_alt; ++a) if (cnt[alt_ord[a]] > max_ac) max_ac = cnt[alt_ord[a]];
		maf = (double)(called - max_ac) / (double)called;
		fmiss = (double)(n_samp - called) / (double)n_samp;
		if (maf < min_maf || fmiss > max_miss) continue;
		for (s = 0; s < n_samp; ++s) {
			uint8_t g = w.gst[s]? w.gst[s][i] : RB3_VAR_NONE;
			if (g == RB3_VAR_MATCH) gt[s] = 0;
			else if (g >= RB3_VAR_SNP_A && g <= RB3_VAR_SNP_T) gt[s] = alt_map[g - 1];
			else gt[s] = -1;
		}
		if (fmt == VAR_FMT_VCF) {
			int64_t pos1 = st + i + 1;
			int32_t pl = diploid? 2 : 1, an = called * pl;
			vh_out_printf(out, "%s\t%ld\t.\t%c\t", chrom, (long)pos1, vh_nt[rb]);
			for (a = 0; a < n_alt; ++a) vh_out_printf(out, "%s%c", a? "," : "", vh_nt[alt_ord[a]]);
			vh_out_printf(out, "\t.\tPASS\tAC=");
			for (a = 0; a < n_alt; ++a) vh_out_printf(out, "%s%d", a? "," : "", cnt[alt_ord[a]] * pl);
			vh_out_printf(out, ";AN=%d;AF=", an);
			for (a = 0; a < n_alt; ++a) vh_out_printf(out, "%s%.4f", a? "," : "", (double)cnt[alt_ord[a]] / called);
			vh_out_printf(out, ";NS=%d\tGT", called);
			for (s = 0; s < n_samp; ++s) {
				if (gt[s] < 0) vh_out_printf(out, diploid? "\t./." : "\t.");
				else if (diploid) vh_out_printf(out, "\t%d/%d", gt[s], gt[s]);
				else vh_out_printf(out, "\t%d", gt[s]);
			}
			vh_out_printf(out, "\n");
		} else if (fmt == VAR_FMT_HAPMAP) {
			int64_t pos1 = st + i + 1;
			vh_out_printf(out, "%s_%ld\t%c", chrom, (long)pos1, vh_nt[rb]);
			for (a = 0; a < n_alt; ++a) vh_out_printf(out, "/%c", vh_nt[alt_ord[a]]);
			vh_out_printf(out, "\t%s\t%ld\t+\tNA\tNA\tNA\tNA\tNA\tNA", chrom, (long)pos1);
			for (s = 0; s < n_samp; ++s) {
				uint8_t g = w.gst[s]? w.gst[s][i] : RB3_VAR_NONE;
				char ch = (g == RB3_VAR_MATCH)? vh_nt[rb] : (g >= RB3_VAR_SNP_A && g <= RB3_VAR_SNP_T)? vh_nt[g - 1] : 'N';
				if (diploid) vh_out_printf(out, "\t%c%c", ch, ch);
				else vh_out_printf(out, "\t%c", ch);
			}
			vh_out_printf(out, "\n");
		} else { /* dosage */
			int64_t pos1 = st + i + 1;
			vh_out_printf(out, "%s\t%ld\t%c\t%c\t%.4f\t%.4f", chrom, (long)pos1, vh_nt[rb], vh_nt[alt_ord[0]], maf, fmiss);
			for (s = 0; s < n_samp; ++s) {
				if (gt[s] < 0) vh_out_printf(out, "\tNA");
				else vh_out_printf(out, "\t%d", diploid? gt[s] * 2 : gt[s]);
			}
			vh_out_printf(out, "\n");
		}
	}
	/* Emit deletion events in VCF mode when !snps_only */
	if (fmt == VAR_FMT_VCF && !snps_only) {
		for (i = 1; i < rlen; ++i) {
			int64_t max_del = 0, d;
			int32_t has_del = 0, called = 0, ac = 0;
			int32_t pl = diploid? 2 : 1;
			double maf, fmiss;
			for (s = 0; s < n_samp; ++s) {
				if (!w.gst[s]) continue;
				if (w.gst[s][i] == RB3_VAR_DEL && w.gst[s][i - 1] != RB3_VAR_DEL && w.gst[s][i - 1] >= RB3_VAR_MATCH && w.gst[s][i - 1] <= RB3_VAR_SNP_T) {
					int64_t e = i;
					while (e < rlen && w.gst[s][e] == RB3_VAR_DEL) ++e;
					if (e - i > max_del) max_del = e - i;
					has_del = 1;
				}
			}
			if (!has_del || max_del == 0) continue;
			for (s = 0; s < n_samp; ++s) {
				if (!w.gst[s]) { gt[s] = -1; continue; }
				if (w.gst[s][i] == RB3_VAR_DEL && w.gst[s][i - 1] != RB3_VAR_DEL && w.gst[s][i - 1] >= RB3_VAR_MATCH && w.gst[s][i - 1] <= RB3_VAR_SNP_T) {
					int64_t e = i;
					while (e < rlen && w.gst[s][e] == RB3_VAR_DEL) ++e;
					if (e - i == max_del) { gt[s] = 1; ++ac; ++called; }
					else gt[s] = -1;
				} else if (w.gst[s][i] >= RB3_VAR_MATCH && w.gst[s][i] <= RB3_VAR_SNP_T) {
					gt[s] = 0; ++called;
				} else gt[s] = -1;
			}
			if (called == 0 || ac == 0) continue;
			maf = (double)(ac < called - ac? ac : called - ac) / (double)called;
			fmiss = (double)(n_samp - called) / (double)n_samp;
			if (maf < min_maf || fmiss > max_miss) continue;
			vh_out_printf(out, "%s\t%ld\t.\t", chrom, (long)(st + i));
			for (d = -1; d < max_del; ++d) vh_out_printf(out, "%c", vh_nt[ref_seq[i + d] < 6? ref_seq[i + d] : 5]);
			vh_out_printf(out, "\t%c\t.\tPASS\tAC=%d;AN=%d;AF=%.4f;NS=%d;SVTYPE=DEL\tGT",
						  vh_nt[ref_seq[i - 1] < 6? ref_seq[i - 1] : 5],
						  ac * pl, called * pl, (double)ac / called, called);
			for (s = 0; s < n_samp; ++s) {
				if (gt[s] < 0) vh_out_printf(out, diploid? "\t./." : "\t.");
				else if (diploid) vh_out_printf(out, "\t%d/%d", gt[s], gt[s]);
				else vh_out_printf(out, "\t%d", gt[s]);
			}
			vh_out_printf(out, "\n");
		}
	}
	free(gt);
	for (s = 0; s < n_samp; ++s) {
		free(w.gst[s]);
		if (w.ins && w.ins[s]) {
			int64_t j;
			for (j = 0; j < w.n_ins[s]; ++j) free(w.ins[s][j].seq);
			free(w.ins[s]);
		}
	}
	free(w.gst); free(w.ins); free(w.n_ins);
	free(ref_seq);
}

static int usage_var(FILE *fp)
{
	fprintf(fp, "Usage: ropebwt3 var --ref-prefix=STR --lift=FILE [options] <idx.fmd> [region ...]\n");
	fprintf(fp, "On-demand multi-sample variant calling directly from a ropebwt3 index.\n");
	fprintf(fp, "Streams VCFv4.2, TASSEL HapMap, or numeric dosage directly to stdout for GWAS piping.\n");
	fprintf(fp, "Regions use 0-based half-open CHR:START-END (full or bare contig name); omit to tile whole genome.\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  --ref-prefix=STR   reference assembly prefix (e.g. B73) [required]\n");
	fprintf(fp, "  --lift=FILE        liftover map (LIFT\\2 stores k; else pass --lift-k) [required]\n");
	fprintf(fp, "  --lift-k=INT       anchor k for legacy LIFT\\1 [100]\n");
	fprintf(fp, "  --isa=FILE         entry points [<idx.fmd>.isa, else derived from .ssa]\n");
	fprintf(fp, "  --lines=FILE       sample names to include, one per line [all non-ref]\n");
	fprintf(fp, "  --samples=A,B,C    comma-separated sample names to include\n");
	fprintf(fp, "  --include-ref      include the reference taxon as an all-ref sample column\n");
	fprintf(fp, "  -r, --region STR   reference region CHR:START-END (repeatable)\n");
	fprintf(fp, "  -f, --bed FILE     BED file of reference regions\n");
	fprintf(fp, "  --window=NUM       tile size when scanning whole genome [2000000]\n");
	fprintf(fp, "  --fmt=STR          output format: vcf | hapmap | dosage [vcf]\n");
	fprintf(fp, "  --snps-only        emit SNPs only (always on for hapmap/dosage)\n");
	fprintf(fp, "  --biallelic-only   keep only biallelic sites\n");
	fprintf(fp, "  --diploid-inbred   emit 0/0, 1/1, ./. (VCF) or 0, 2, NA (dosage) or AA/CC (HapMap)\n");
	fprintf(fp, "  --min-maf=FLOAT    minimum minor allele frequency [0.0]\n");
	fprintf(fp, "  --max-missing=FLT  maximum missingness fraction [1.0]\n");
	fprintf(fp, "  --no-snap          skip flank snapping on projected boundaries\n");
	fprintf(fp, "  -o FILE            output file ('-' = stdout; '.gz' compresses) [-]\n");
	fprintf(fp, "  -z                 gzip-compress output (even to stdout)\n");
	fprintf(fp, "  -M                 mmap .fmd and .lift\n");
	fprintf(fp, "  -t INT             threads [4]\n");
	return fp == stdout? 0 : 1;
}

int main_var(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c, fmt = VAR_FMT_VCF, snps_only = 0, biallelic_only = 0, diploid = 0;
	int include_ref = 0, use_mmap = 0, n_threads = 4, force_gz = 0, no_snap = 0;
	int lift_k = 100, lift_k_set = 0;
	int64_t window = 2000000, n_reg = 0, m_reg = 0, i;
	double min_maf = 0.0, max_miss = 1.0;
	char *ref_prefix = 0, *lift_fn = 0, *isa_fn = 0, *lines_fn = 0, *samples_csv = 0, *bed_fn = 0, *out_fn = "-";
	char **reg_args = 0;
	int32_t n_rarg = 0, m_rarg = 0, *samples = 0, n_samp = 0, s;
	vh_reg_t *regs = 0;
	vh_idx_t idx;
	vh_out_t out;
	void **km = 0;
	static ko_longopt_t lo[] = {
		{ "ref-prefix",    ko_required_argument, 501 },
		{ "lift",          ko_required_argument, 502 },
		{ "lift-k",        ko_required_argument, 503 },
		{ "isa",           ko_required_argument, 504 },
		{ "lines",         ko_required_argument, 505 },
		{ "samples",       ko_required_argument, 506 },
		{ "include-ref",   ko_no_argument,       507 },
		{ "region",        ko_required_argument, 'r' },
		{ "bed",           ko_required_argument, 'f' },
		{ "window",        ko_required_argument, 508 },
		{ "fmt",           ko_required_argument, 509 },
		{ "snps-only",     ko_no_argument,       510 },
		{ "biallelic-only",ko_no_argument,       511 },
		{ "diploid-inbred",ko_no_argument,       512 },
		{ "min-maf",       ko_required_argument, 513 },
		{ "max-missing",   ko_required_argument, 514 },
		{ "no-snap",       ko_no_argument,       515 },
		{ 0, 0, 0 }
	};
	while ((c = ketopt(&o, argc, argv, 1, "r:f:o:zMt:", lo)) >= 0) {
		if (c == 501) ref_prefix = o.arg;
		else if (c == 502) lift_fn = o.arg;
		else if (c == 503) lift_k = atoi(o.arg), lift_k_set = 1;
		else if (c == 504) isa_fn = o.arg;
		else if (c == 505) lines_fn = o.arg;
		else if (c == 506) samples_csv = o.arg;
		else if (c == 507) include_ref = 1;
		else if (c == 'r') {
			if (n_rarg == m_rarg) { m_rarg = m_rarg? m_rarg << 1 : 8; reg_args = (char**)realloc(reg_args, (size_t)m_rarg * sizeof(char*)); }
			reg_args[n_rarg++] = o.arg;
		} else if (c == 'f') bed_fn = o.arg;
		else if (c == 508) window = rb3_parse_num(o.arg);
		else if (c == 509) {
			if (strcmp(o.arg, "vcf") == 0) fmt = VAR_FMT_VCF;
			else if (strcmp(o.arg, "hapmap") == 0) fmt = VAR_FMT_HAPMAP;
			else if (strcmp(o.arg, "dosage") == 0) fmt = VAR_FMT_DOSAGE;
			else { fprintf(stderr, "ERROR: unknown --fmt '%s' (want vcf|hapmap|dosage)\n", o.arg); free(reg_args); return 1; }
		} else if (c == 510) snps_only = 1;
		else if (c == 511) biallelic_only = 1;
		else if (c == 512) diploid = 1;
		else if (c == 513) min_maf = atof(o.arg);
		else if (c == 514) max_miss = atof(o.arg);
		else if (c == 515) no_snap = 1;
		else if (c == 'o') out_fn = o.arg;
		else if (c == 'z') force_gz = 1;
		else if (c == 'M') use_mmap = 1;
		else if (c == 't') n_threads = atoi(o.arg);
		else if (c == '?' || c == ':') { fprintf(stderr, "ERROR: unknown or incomplete option '%s'\n", argv[o.i - 1]); free(reg_args); return 1; }
	}
	if (argc - o.ind < 1 || ref_prefix == 0 || lift_fn == 0) { free(reg_args); return usage_var(stderr); }
	if (n_threads < 1) n_threads = 1;
	if (window < 1000) window = 1000;
	if (fmt != VAR_FMT_VCF) snps_only = 1;

	if (vh_idx_load(&idx, argv[o.ind], lift_fn, isa_fn, ref_prefix, use_mmap, lift_k, lift_k_set, n_threads) < 0) {
		free(reg_args); return 1;
	}
	if (no_snap) idx.snap = 0;
	if (vh_select_samples(idx.gtab, idx.ref_g, lines_fn, samples_csv, include_ref, &samples, &n_samp) < 0 || n_samp == 0) {
		fprintf(stderr, "ERROR: no samples selected\n");
		free(samples); free(reg_args); vh_idx_free(&idx); return 1;
	}
	for (i = 0; i < n_rarg; ++i) {
		vh_reg_t r;
		if (vh_parse_region(idx.sid, idx.is_ref, reg_args[i], &r) < 0) {
			fprintf(stderr, "ERROR: invalid region '%s'\n", reg_args[i]);
			free(regs); free(samples); free(reg_args); vh_idx_free(&idx); return 1;
		}
		if (n_reg == m_reg) { m_reg = m_reg? m_reg << 1 : 16; regs = (vh_reg_t*)realloc(regs, (size_t)m_reg * sizeof(vh_reg_t)); }
		regs[n_reg++] = r;
	}
	free(reg_args);
	for (i = o.ind + 1; i < argc; ++i) {
		vh_reg_t r;
		if (vh_parse_region(idx.sid, idx.is_ref, argv[i], &r) < 0) {
			fprintf(stderr, "ERROR: invalid region '%s'\n", argv[i]);
			free(regs); free(samples); vh_idx_free(&idx); return 1;
		}
		if (n_reg == m_reg) { m_reg = m_reg? m_reg << 1 : 16; regs = (vh_reg_t*)realloc(regs, (size_t)m_reg * sizeof(vh_reg_t)); }
		regs[n_reg++] = r;
	}
	if (bed_fn) {
		vh_reg_t *br = 0; int64_t nb = 0;
		if (vh_load_bed(bed_fn, idx.sid, idx.is_ref, &br, &nb) < 0) {
			fprintf(stderr, "ERROR: cannot open BED '%s'\n", bed_fn);
			free(regs); free(samples); vh_idx_free(&idx); return 1;
		}
		if (nb > 0) {
			regs = (vh_reg_t*)realloc(regs, (size_t)(n_reg + nb) * sizeof(vh_reg_t));
			memcpy(regs + n_reg, br, (size_t)nb * sizeof(vh_reg_t));
			n_reg += nb;
		}
		free(br);
	}
	if (n_reg == 0) { /* whole genome tiled */
		for (i = 0; i < idx.sid->n_seq; ++i) {
			int64_t p, L = idx.sid->len[i];
			if (!idx.is_ref[i]) continue;
			for (p = 0; p < L; p += window) {
				if (n_reg == m_reg) { m_reg = m_reg? m_reg << 1 : 64; regs = (vh_reg_t*)realloc(regs, (size_t)m_reg * sizeof(vh_reg_t)); }
				regs[n_reg].rsid = i, regs[n_reg].st = p, regs[n_reg].en = p + window < L? p + window : L;
				++n_reg;
			}
		}
	}
	if (vh_out_open(&out, out_fn, force_gz) < 0) {
		fprintf(stderr, "ERROR: cannot write output '%s'\n", out_fn);
		free(regs); free(samples); vh_idx_free(&idx); return 1;
	}

	/* Print header */
	if (fmt == VAR_FMT_VCF) {
		vh_out_printf(&out, "##fileformat=VCFv4.2\n");
		vh_out_printf(&out, "##source=ropebwt3 var\n");
		for (i = 0; i < idx.sid->n_seq; ++i)
			if (idx.is_ref[i])
				vh_out_printf(&out, "##contig=<ID=%s,length=%d>\n", vh_bare_contig(idx.sid->name[i]), idx.sid->len[i]);
		vh_out_printf(&out, "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">\n");
		vh_out_printf(&out, "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n");
		vh_out_printf(&out, "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n");
		vh_out_printf(&out, "##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with data\">\n");
		vh_out_printf(&out, "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n");
		vh_out_printf(&out, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
		vh_out_printf(&out, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
		for (s = 0; s < n_samp; ++s) vh_out_printf(&out, "\t%s", idx.gtab->name[samples[s]]);
		vh_out_printf(&out, "\n");
	} else if (fmt == VAR_FMT_HAPMAP) {
		vh_out_printf(&out, "rs#\talleles\tchrom\tpos\tstrand\tassembly#\tcenter\tprotLSID\tassayLSID\tpanelLSID\tQCcode");
		for (s = 0; s < n_samp; ++s) vh_out_printf(&out, "\t%s", idx.gtab->name[samples[s]]);
		vh_out_printf(&out, "\n");
	} else {
		vh_out_printf(&out, "CHROM\tPOS\tREF\tALT\tMAF\tF_MISS");
		for (s = 0; s < n_samp; ++s) vh_out_printf(&out, "\t%s", idx.gtab->name[samples[s]]);
		vh_out_printf(&out, "\n");
	}

	km = RB3_CALLOC(void*, n_threads);
	for (s = 0; s < n_threads; ++s) km[s] = km_init();
	for (i = 0; i < n_reg; ++i)
		var_emit_region(&out, &idx, samples, n_samp, regs[i].rsid, regs[i].st, regs[i].en,
						fmt, snps_only, biallelic_only, diploid, min_maf, max_miss, n_threads, km);
	for (s = 0; s < n_threads; ++s) km_destroy(km[s]);
	free(km);
	vh_out_close(&out);
	free(regs); free(samples);
	vh_idx_free(&idx);
	return 0;
}

/* ---------------- `ropebwt3 hapshare` ---------------- */

typedef struct {
	const vh_idx_t *idx;
	const int32_t *samples;
	int32_t n_samp;
	int64_t rsid, st, en;
	const uint8_t *ref_seq;
	uint8_t **seq;
	int64_t *len;
	void **km;
} hs_work_t;

static void hs_worker(void *data, long si, int tid)
{
	hs_work_t *w = (hs_work_t*)data;
	w->seq[si] = vh_extract_asm(w->idx, w->km[tid], w->samples[si], w->rsid, w->st, w->en, w->ref_seq, &w->len[si]);
}

static void hs_write_npy_header(FILE *fp, int64_t rows, int64_t cols)
{
	char dict[256];
	int dict_len, pad, i;
	int64_t base_len, header_len;
	uint8_t ver[2] = {1, 0}, hlen[2];
	dict_len = snprintf(dict, sizeof(dict), "{'descr': '<i4', 'fortran_order': False, 'shape': (%ld, %ld), }", (long)rows, (long)cols);
	base_len = 10 + dict_len;
	pad = (int)((64 - ((base_len + 1) % 64)) % 64);
	header_len = dict_len + pad + 1;
	hlen[0] = (uint8_t)(header_len & 0xff);
	hlen[1] = (uint8_t)((header_len >> 8) & 0xff);
	fwrite("\x93NUMPY", 1, 6, fp);
	fwrite(ver, 1, 2, fp);
	fwrite(hlen, 1, 2, fp);
	fwrite(dict, 1, (size_t)dict_len, fp);
	for (i = 0; i < pad; ++i) fputc(' ', fp);
	fputc('\n', fp);
}

static int usage_hapshare(FILE *fp)
{
	fprintf(fp, "Usage: ropebwt3 hapshare --ref-prefix=STR --lift=FILE [options] <idx.fmd> [region ...]\n");
	fprintf(fp, "Read-free assembly haplotype sharing directly from a ropebwt3 index.\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  --ref-prefix=STR   reference assembly prefix (e.g. B73) [required]\n");
	fprintf(fp, "  --lift=FILE        liftover map [required]\n");
	fprintf(fp, "  --lift-k=INT       anchor k for legacy LIFT\\1 [100]\n");
	fprintf(fp, "  --isa=FILE         entry points [<idx.fmd>.isa, else derived from .ssa]\n");
	fprintf(fp, "  --lines=FILE       sample names, one per line [all incl. reference]\n");
	fprintf(fp, "  --samples=A,B,C    comma-separated sample names\n");
	fprintf(fp, "  -w, --win=NUM      window size in bp [10000]\n");
	fprintf(fp, "  -s, --step=NUM     window step in bp [same as --win]\n");
	fprintf(fp, "  -d, --max-diff=INT max mismatches to merge equal-length haplotypes [0 = exact]\n");
	fprintf(fp, "  --matrix           output wide matrix TSV (cluster ID per sample, -1 = missing)\n");
	fprintf(fp, "  --npy=FILE         also write int32 .npy cluster matrix + .windows.tsv/.samples.tsv\n");
	fprintf(fp, "  --no-snap          skip flank snapping on projected boundaries\n");
	fprintf(fp, "  -o FILE            output TSV ('-' = stdout) [-]\n");
	fprintf(fp, "  -M                 mmap .fmd and .lift\n");
	fprintf(fp, "  -t INT             threads [4]\n");
	return fp == stdout? 0 : 1;
}

int main_hapshare(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c, n_threads = 4, use_mmap = 0, matrix = 0, no_snap = 0, max_diff = 0;
	int lift_k = 100, lift_k_set = 0;
	int64_t win = 10000, step = 0, i, n_reg = 0, m_reg = 0, n_win = 0, m_win = 0;
	char *ref_prefix = 0, *lift_fn = 0, *isa_fn = 0, *lines_fn = 0, *samples_csv = 0, *out_fn = "-", *npy_fn = 0;
	vh_idx_t idx;
	vh_reg_t *regs = 0;
	int32_t *samples = 0, n_samp = 0, s, *npy_data = 0;
	int64_t n_npy = 0, m_npy = 0;
	FILE *fp_out, *fp_win = 0;
	void **km;
	static ko_longopt_t lo[] = {
		{ "ref-prefix", ko_required_argument, 601 },
		{ "lift",       ko_required_argument, 602 },
		{ "lift-k",     ko_required_argument, 603 },
		{ "isa",        ko_required_argument, 604 },
		{ "lines",      ko_required_argument, 605 },
		{ "samples",    ko_required_argument, 606 },
		{ "win",        ko_required_argument, 'w' },
		{ "step",       ko_required_argument, 's' },
		{ "max-diff",   ko_required_argument, 'd' },
		{ "matrix",     ko_no_argument,       607 },
		{ "npy",        ko_required_argument, 608 },
		{ "no-snap",    ko_no_argument,       609 },
		{ 0, 0, 0 }
	};
	while ((c = ketopt(&o, argc, argv, 1, "w:s:d:o:Mt:", lo)) >= 0) {
		if (c == 601) ref_prefix = o.arg;
		else if (c == 602) lift_fn = o.arg;
		else if (c == 603) lift_k = atoi(o.arg), lift_k_set = 1;
		else if (c == 604) isa_fn = o.arg;
		else if (c == 605) lines_fn = o.arg;
		else if (c == 606) samples_csv = o.arg;
		else if (c == 'w') win = rb3_parse_num(o.arg);
		else if (c == 's') step = rb3_parse_num(o.arg);
		else if (c == 'd') max_diff = atoi(o.arg);
		else if (c == 607) matrix = 1;
		else if (c == 608) npy_fn = o.arg;
		else if (c == 609) no_snap = 1;
		else if (c == 'o') out_fn = o.arg;
		else if (c == 'M') use_mmap = 1;
		else if (c == 't') n_threads = atoi(o.arg);
		else if (c == '?' || c == ':') { fprintf(stderr, "ERROR: unknown or incomplete option '%s'\n", argv[o.i - 1]); return 1; }
	}
	if (argc - o.ind < 1 || ref_prefix == 0 || lift_fn == 0) return usage_hapshare(stderr);
	if (n_threads < 1) n_threads = 1;
	if (win < 1) win = 10000;
	if (step <= 0) step = win;

	if (vh_idx_load(&idx, argv[o.ind], lift_fn, isa_fn, ref_prefix, use_mmap, lift_k, lift_k_set, n_threads) < 0) return 1;
	if (no_snap) idx.snap = 0;
	if (vh_select_samples(idx.gtab, idx.ref_g, lines_fn, samples_csv, 1, &samples, &n_samp) < 0 || n_samp == 0) {
		free(samples); vh_idx_free(&idx); return 1;
	}
	for (i = o.ind + 1; i < argc; ++i) {
		vh_reg_t r;
		if (vh_parse_region(idx.sid, idx.is_ref, argv[i], &r) < 0) {
			fprintf(stderr, "ERROR: invalid region '%s'\n", argv[i]);
			free(regs); free(samples); vh_idx_free(&idx); return 1;
		}
		if (n_reg == m_reg) { m_reg = m_reg? m_reg << 1 : 16; regs = (vh_reg_t*)realloc(regs, (size_t)m_reg * sizeof(vh_reg_t)); }
		regs[n_reg++] = r;
	}
	if (n_reg == 0) {
		for (i = 0; i < idx.sid->n_seq; ++i) {
			if (!idx.is_ref[i]) continue;
			if (n_reg == m_reg) { m_reg = m_reg? m_reg << 1 : 16; regs = (vh_reg_t*)realloc(regs, (size_t)m_reg * sizeof(vh_reg_t)); }
			regs[n_reg].rsid = i, regs[n_reg].st = 0, regs[n_reg].en = idx.sid->len[i];
			++n_reg;
		}
	}
	fp_out = strcmp(out_fn, "-") == 0? stdout : fopen(out_fn, "w");
	if (fp_out == 0) { fprintf(stderr, "ERROR: cannot write '%s'\n", out_fn); free(regs); free(samples); vh_idx_free(&idx); return 1; }
	if (npy_fn) {
		char *fnw = RB3_MALLOC(char, strlen(npy_fn) + 16);
		sprintf(fnw, "%s.windows.tsv", npy_fn);
		fp_win = fopen(fnw, "w");
		if (fp_win) fprintf(fp_win, "row\tchrom\tstart\tend\tn_present\tn_hap\n");
		sprintf(fnw, "%s.samples.tsv", npy_fn);
		{
			FILE *fps = fopen(fnw, "w");
			if (fps) {
				fprintf(fps, "col\tsample\n");
				for (s = 0; s < n_samp; ++s) fprintf(fps, "%d\t%s\n", s, idx.gtab->name[samples[s]]);
				fclose(fps);
			}
		}
		free(fnw);
	}

	if (matrix) {
		fprintf(fp_out, "chrom\tstart\tend\tn_present\tn_hap");
		for (s = 0; s < n_samp; ++s) fprintf(fp_out, "\t%s", idx.gtab->name[samples[s]]);
		fputc('\n', fp_out);
	} else {
		fprintf(fp_out, "chrom\tstart\tend\tn_present\tn_hap\tclusters\n");
	}

	km = RB3_CALLOC(void*, n_threads);
	for (s = 0; s < n_threads; ++s) km[s] = km_init();

	for (i = 0; i < n_reg; ++i) {
		int64_t p, rlen_tot = regs[i].en - regs[i].st;
		const char *chrom = vh_bare_contig(idx.sid->name[regs[i].rsid]);
		(void)rlen_tot;
		for (p = regs[i].st; p < regs[i].en; p += step) {
			int64_t we = p + win < regs[i].en? p + win : regs[i].en;
			int64_t wlen = we - p;
			uint8_t *ref_seq = (uint8_t*)malloc((size_t)wlen);
			hs_work_t w;
			int32_t *cid = (int32_t*)malloc((size_t)n_samp * sizeof(int32_t));
			int32_t *rep = (int32_t*)malloc((size_t)n_samp * sizeof(int32_t));
			int32_t n_hap = 0, n_pres = 0, h;
			if (rb3_isa_extract(&idx.f, idx.isa, regs[i].rsid * 2, p, we, ref_seq) < 0) {
				free(ref_seq); free(cid); free(rep); continue;
			}
			memset(&w, 0, sizeof(w));
			w.idx = &idx, w.samples = samples, w.n_samp = n_samp;
			w.rsid = regs[i].rsid, w.st = p, w.en = we, w.ref_seq = ref_seq, w.km = km;
			w.seq = (uint8_t**)calloc((size_t)n_samp, sizeof(uint8_t*));
			w.len = (int64_t*)calloc((size_t)n_samp, sizeof(int64_t));
			kt_for(n_threads, hs_worker, &w, n_samp);

			for (s = 0; s < n_samp; ++s) {
				int32_t matched = -1;
				cid[s] = -1;
				if (w.seq[s] == 0) continue;
				++n_pres;
				for (h = 0; h < n_hap; ++h) {
					int32_t rs = rep[h];
					if (w.len[s] != w.len[rs]) continue;
					if (max_diff == 0) {
						if (memcmp(w.seq[s], w.seq[rs], (size_t)w.len[s]) == 0) { matched = h; break; }
					} else {
						int64_t k, diff = 0;
						for (k = 0; k < w.len[s]; ++k)
							if (w.seq[s][k] != w.seq[rs][k] && ++diff > max_diff) break;
						if (diff <= max_diff) { matched = h; break; }
					}
				}
				if (matched >= 0) cid[s] = matched;
				else { rep[n_hap] = s; cid[s] = n_hap++; }
			}
			if (matrix) {
				fprintf(fp_out, "%s\t%ld\t%ld\t%d\t%d", chrom, (long)p, (long)we, n_pres, n_hap);
				for (s = 0; s < n_samp; ++s) fprintf(fp_out, "\t%d", cid[s]);
				fputc('\n', fp_out);
			} else {
				fprintf(fp_out, "%s\t%ld\t%ld\t%d\t%d\t", chrom, (long)p, (long)we, n_pres, n_hap);
				if (n_hap == 0) fputc('.', fp_out);
				for (h = 0; h < n_hap; ++h) {
					int first = 1;
					if (h > 0) fputc(';', fp_out);
					fprintf(fp_out, "%d:", h);
					for (s = 0; s < n_samp; ++s)
						if (cid[s] == h) { fprintf(fp_out, "%s%s", first? "" : ",", idx.gtab->name[samples[s]]); first = 0; }
				}
				fputc('\n', fp_out);
			}
			if (npy_fn) {
				if (n_npy + n_samp > m_npy) {
					m_npy = m_npy? m_npy << 1 : (int64_t)n_samp * 256;
					if (m_npy < n_npy + n_samp) m_npy = n_npy + n_samp;
					npy_data = (int32_t*)realloc(npy_data, (size_t)m_npy * sizeof(int32_t));
				}
				memcpy(npy_data + n_npy, cid, (size_t)n_samp * sizeof(int32_t));
				n_npy += n_samp;
				if (fp_win) fprintf(fp_win, "%ld\t%s\t%ld\t%ld\t%d\t%d\n", (long)n_win, chrom, (long)p, (long)we, n_pres, n_hap);
				++n_win;
				++m_win;
			}
			for (s = 0; s < n_samp; ++s) free(w.seq[s]);
			free(w.seq); free(w.len); free(cid); free(rep); free(ref_seq);
			if (we == regs[i].en) break;
		}
	}
	if (npy_fn) {
		FILE *fpn = fopen(npy_fn, "wb");
		if (fpn) {
			hs_write_npy_header(fpn, n_win, n_samp);
			if (n_npy > 0) fwrite(npy_data, sizeof(int32_t), (size_t)n_npy, fpn);
			fclose(fpn);
		} else fprintf(stderr, "ERROR: failed to write '%s'\n", npy_fn);
		if (fp_win) fclose(fp_win);
		free(npy_data);
	}
	(void)m_win;
	for (s = 0; s < n_threads; ++s) km_destroy(km[s]);
	free(km);
	if (fp_out != stdout) fclose(fp_out);
	else fflush(fp_out);
	free(regs); free(samples);
	vh_idx_free(&idx);
	return 0;
}
