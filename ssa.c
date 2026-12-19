#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "rb3priv.h"
#include "fm-index.h"
#include "kalloc.h"
#include "kthread.h"
#include "ketopt.h"
#include "ksort.h"

/********************
 * ssa construction *
 ********************/

typedef struct { size_t n, m; uint64_t *a; } uint64_v;

static void ssa_gen1(void *km, const rb3_fmi_t *f, rb3_ssa_t *sa, int64_t k, uint64_v *buf)
{
	int32_t c, mask = (1<<sa->ss) - 1;
	int64_t ok[RB3_ASIZE], k0 = k, l = 0;
	size_t i;
	buf->n = 0;
	do {
		++l;
		c = rb3_fmi_rank1a(f, k, ok);
		k = f->acc[c] + ok[c];
		if (c) {
			if (((k - f->acc[1]) & mask) == 0) {
				int64_t x = (k - f->acc[1]) >> sa->ss;
				assert(x < sa->n_ssa);
				sa->ssa[x] = l;
				Kgrow(km, uint64_t, buf->a, buf->n, buf->m);
				buf->a[buf->n++] = x;
			}
		} else sa->r2i[k] = k0;
	} while (c);
	for (i = 0; i < buf->n; ++i)
		sa->ssa[buf->a[i]] = (l - 1 - sa->ssa[buf->a[i]]) << sa->ms | k0;
}

typedef struct {
	void **km;
	const rb3_fmi_t *f;
	rb3_ssa_t *sa;
	uint64_v *buf;
} worker_t;

static void worker(void *data, long i, int tid)
{
	worker_t *w = (worker_t*)data;
	ssa_gen1(w->km[tid], w->f, w->sa, i, &w->buf[tid]);
}

rb3_ssa_t *rb3_ssa_gen(const rb3_fmi_t *f, int ssa_shift, int n_threads)
{
	rb3_ssa_t *sa;
	worker_t *w;
	int i;

	sa = RB3_CALLOC(rb3_ssa_t, 1);
	sa->ss = ssa_shift;
	sa->m = f->acc[1];
	for (sa->ms = 1; 1LL<<sa->ms < sa->m; ++sa->ms) {}
	sa->n_ssa = (f->acc[RB3_ASIZE] - f->acc[1] + (1LL<<sa->ss) - 1LL) >> sa->ss;
	sa->r2i = RB3_CALLOC(uint64_t, sa->m);
	sa->ssa = RB3_CALLOC(uint64_t, sa->n_ssa);

	w = RB3_CALLOC(worker_t, 1);
	w->km = RB3_CALLOC(void*, n_threads);
	for (i = 0; i < n_threads; ++i)
		w->km[i] = km_init();
	w->buf = RB3_CALLOC(uint64_v, n_threads);
	w->sa = sa, w->f = f;

	kt_for(n_threads, worker, w, sa->m);

	for (i = 0; i < n_threads; ++i)
		km_destroy(w->km[i]);
	free(w->km); free(w->buf); free(w);
	return sa;
}

void rb3_ssa_destroy(rb3_ssa_t *sa)
{
	if (sa == 0) return;
	free(sa->r2i); free(sa->ssa); free(sa);
}

/**************
 * Compute SA *
 **************/

int64_t rb3_ssa(const rb3_fmi_t *f, const rb3_ssa_t *sa, int64_t k, int64_t *si)
{
	int32_t c, mask = (1<<sa->ss) - 1;
	int64_t x = 0;
	int64_t ok[RB3_ASIZE];
	*si = -1;
	if (k >= f->acc[6]) return -1;
	while (k < f->acc[1] || ((k - f->acc[1]) & mask)) {
		++x;
		c = rb3_fmi_rank1a(f, k, ok);
		k = f->acc[c] + ok[c];
		if (c == 0) {
			*si = sa->r2i[k];
			return x - 1;
		}
	}
	k = (k - f->acc[1]) >> sa->ss;
	*si = sa->ssa[k] & ((1ULL<<sa->ms) - 1);
	return x + (sa->ssa[k] >> sa->ms);
}

typedef struct {
	int64_t off;
	int64_t lo, hi;
} ssa_intv_t;

#define intv_lt(x, y) ((x).hi - (x).lo < (y).hi - (y).lo)
KSORT_INIT(ssa_intv, ssa_intv_t, intv_lt)

typedef struct {
	int64_t n_sa, max_sa, n0;
	int32_t n_a, m_a;
	ssa_intv_t *a;
	rb3_pos_t *sa;
	void *km;
	const uint8_t *is_ref; // if non-NULL, only keep hits in sequences with is_ref[sid>>1]
	int64_t scan_left;     // budget on the number of SA entries examined (for the *_ref variant)
} ssa_aux_t;

static inline void ssa_add_intv1(ssa_aux_t *aux, int64_t lo, int64_t hi, int64_t off)
{
	Kgrow(aux->km, ssa_intv_t, aux->a, aux->n_a, aux->m_a);
	aux->a[aux->n_a].off = off, aux->a[aux->n_a].lo = lo, aux->a[aux->n_a].hi = hi;
	aux->n_a++;
	ks_heapup_ssa_intv(aux->n_a, aux->a);
}

static int32_t ssa_add_intv(const rb3_ssa_t *ssa, ssa_aux_t *aux, int64_t lo, int64_t hi, int64_t off)
{
	int64_t m = aux->n0;
	int64_t k = ((lo - m) >> ssa->ss << ssa->ss) + m;
	if (aux->n_sa == aux->max_sa) return -1;
	for (; k < hi; k += 1LL << ssa->ss) {
		int64_t l = (k - m) >> ssa->ss;
		if (k < lo) continue;
		assert(l < ssa->n_ssa && aux->n_sa < aux->max_sa);
		aux->sa[aux->n_sa].sid = ssa->ssa[l] & ((1LL << ssa->ms) - 1);
		aux->sa[aux->n_sa].pos = off + (ssa->ssa[l] >> ssa->ms);
		aux->n_sa++;
		if (aux->n_sa == aux->max_sa) return -1;
		if (lo < k) ssa_add_intv1(aux, lo, k, off);
		lo = k + 1;
	}
	ssa_add_intv1(aux, lo, hi, off);
	return 0;
}

int64_t rb3_ssa_multi(void *km, const rb3_fmi_t *f, const rb3_ssa_t *ssa, int64_t lo, int64_t hi, int64_t max_sa, rb3_pos_t *sa)
{
	ssa_aux_t aux;
	int64_t ok[RB3_ASIZE], ol[RB3_ASIZE];
	if (max_sa == 0 || lo >= hi) return 0;
	memset(&aux, 0, sizeof(aux));
	aux.max_sa = max_sa < hi - lo? max_sa : hi - lo;
	aux.m_a = 256, aux.n_a = 0;
	aux.a = Kmalloc(km, ssa_intv_t, aux.m_a);
	aux.km = km, aux.sa = sa, aux.n0 = f->acc[1];
	ssa_add_intv(ssa, &aux, lo, hi, 0);
	while (aux.n_a > 0 && aux.n_sa < aux.max_sa) {
		int64_t l;
		int32_t c;
		ssa_intv_t x = aux.a[0];
		--aux.n_a;
		if (aux.n_a > 0) { // maintain heap
			aux.a[0] = aux.a[aux.n_a];
			ks_heapdown_ssa_intv(0, aux.n_a, aux.a);
		}
		rb3_fmi_rank2a(f, x.lo, x.hi, ok, ol);
		for (l = ok[0]; l < ol[0]; ++l) { // reaching sentinels
			aux.sa[aux.n_sa].sid = ssa->r2i[l];
			aux.sa[aux.n_sa].pos = x.off;
			aux.n_sa++;
			if (aux.n_sa == aux.max_sa) goto end_ssa_multi;
		}
		for (c = 1; c < 6; ++c)
			if (ok[c] < ol[c])
				ssa_add_intv(ssa, &aux, f->acc[c] + ok[c], f->acc[c] + ol[c], x.off + 1);
	}
end_ssa_multi:
	kfree(km, aux.a);
	return aux.n_sa;
}

/*
 * rb3_ssa_multi_set(): every occurrence of an SA interval, sorted by (sid, pos).
 *
 * rb3_ssa_multi() cuts the interval at each sampled row it meets, so after a few hits the rows
 * walk the BWT one at a time: about n * 2^ss / 2 rank calls for n occurrences. Here the rows of
 * the interval stay together. One rank2a moves the whole group one base back; rows that share
 * the preceding base keep their order, so a per-row "done" flag follows them, and a located row
 * simply stays in the group until all of them are located. The group is split only where the
 * preceding bases differ (the genomes diverge); the BWT characters of its rows say which row
 * goes where. That is about 2^ss * ln(n) rank calls, so the cost grows with log n, not n.
 *
 * The set of hits is the one rb3_ssa_multi() returns for an interval of at most max_sa rows. The
 * order of rb3_ssa_multi() depends on the SA sampling rate; here it is fixed by the sort, so the
 * result is the same for any `ssa -s`. Larger intervals fall back to rb3_ssa_multi() (which
 * samples max_sa of the rows) and are sorted as well.
 */
#define SSA_SET_MAX 256

typedef struct {
	int64_t lo, hi, off;
	int32_t n_left, own; // own: which interval of the batch the group belongs to
	int8_t stg; // 0: frame entry prefetched; 1: block prefetched, ready for the rank
	uint8_t done[SSA_SET_MAX];
} ssa_grp_t;

static inline void ssa_grp_pf_frame(const rld_t *e, const ssa_grp_t *g)
{
	rld_prefetch_frame(e, g->hi - g->lo == 1? g->lo : g->lo - 1);
	if (g->hi - g->lo > 1) rld_prefetch_frame(e, g->hi);
}

static inline void ssa_grp_pf_blk(const rld_t *e, const ssa_grp_t *g)
{
	rld_prefetch_blk(e, g->hi - g->lo == 1? g->lo : g->lo - 1);
	if (g->hi - g->lo > 1) rld_prefetch_blk(e, g->hi);
}

#define pos_lt(a, b) ((a).sid < (b).sid || ((a).sid == (b).sid && (a).pos < (b).pos))
static void ssa_pos_sort(int64_t n, rb3_pos_t *a) // insertion sort: n is at most SSA_SET_MAX and usually a few tens
{
	int64_t i, j;
	for (i = 1; i < n; ++i) {
		rb3_pos_t t = a[i];
		for (j = i; j > 0 && pos_lt(t, a[j-1]); --j) a[j] = a[j-1];
		a[j] = t;
	}
}

// collect the sampled rows of g that are not located yet; trim located rows off both ends
static inline void ssa_grp_sample(const rb3_ssa_t *ssa, int64_t m, ssa_grp_t *g, rb3_pos_t *sa, int64_t *n_sa)
{
	int64_t k = ((g->lo - m) >> ssa->ss << ssa->ss) + m;
	int32_t a, b, n = (int32_t)(g->hi - g->lo);
	for (; k < g->hi; k += 1LL << ssa->ss) {
		int64_t l = (k - m) >> ssa->ss;
		if (k < g->lo || g->done[k - g->lo]) continue;
		sa[*n_sa].sid = ssa->ssa[l] & ((1LL << ssa->ms) - 1);
		sa[*n_sa].pos = g->off + (ssa->ssa[l] >> ssa->ms);
		++*n_sa, g->done[k - g->lo] = 1, --g->n_left;
	}
	if (g->n_left == 0) return;
	for (a = 0; g->done[a]; ++a) {}
	for (b = n; g->done[b-1]; --b) {}
	if (a > 0 || b < n) {
		if (a > 0) memmove(g->done, g->done + a, b - a);
		g->lo += a, g->hi = g->lo + (b - a);
	}
}

// n intervals at once: the groups of all of them take turns, so there is always other work to do
// while a prefetch is on its way (one interval alone runs out of groups towards the end of its walk).
void rb3_ssa_multi_set_batch(void *km, const rb3_fmi_t *f, const rb3_ssa_t *ssa, int32_t n_intv, const int64_t *lo_, const int64_t *hi_, int64_t max_sa, rb3_pos_t **sa_, int64_t *n_sa_)
{
	int64_t m = f->acc[1], ok[RB3_ASIZE], ol[RB3_ASIZE], tmp[RB3_ASIZE];
	ssa_grp_t *st;
	int32_t n_st = 0, m_st = n_intv + 16, i, q;
	const rld_t *e = f->is_fmd? f->e : 0;
	st = Kmalloc(km, ssa_grp_t, m_st);
	for (q = 0; q < n_intv; ++q) {
		int64_t lo = lo_[q], hi = hi_[q];
		ssa_grp_t *g;
		n_sa_[q] = 0;
		if (max_sa == 0 || lo >= hi) continue;
		if (hi - lo > max_sa || hi - lo > SSA_SET_MAX || lo < m) { // capped, too wide, or sentinel rows: the sampling walk
			n_sa_[q] = rb3_ssa_multi(km, f, ssa, lo, hi, max_sa, sa_[q]);
			continue;
		}
		g = &st[n_st];
		g->lo = lo, g->hi = hi, g->off = 0, g->n_left = (int32_t)(hi - lo), g->stg = 0, g->own = q;
		memset(g->done, 0, hi - lo);
		ssa_grp_sample(ssa, m, g, sa_[q], &n_sa_[q]);
		if (g->n_left > 0) {
			if (e) ssa_grp_pf_frame(e, g);
			++n_st;
		}
	}
	// The groups are independent, and a rank is two cache misses (frame entry, then block). So the
	// groups advance in turn, one base per round, and each visit prepares the next: after a step the
	// frame entry of the next rank is prefetched; on the next visit, the block it points to; on the
	// visit after that, the rank itself.
	while (n_st > 0) {
		for (i = 0; i < n_st; ++i) {
			ssa_grp_t *g = &st[i];
			if (e && g->stg == 0) { ssa_grp_pf_blk(e, g); g->stg = 1; continue; }
			{
			int32_t c, nc = 0, c1 = -1, n = (int32_t)(g->hi - g->lo), j, fin = 0;
			rb3_pos_t *sa = sa_[g->own];
			int64_t n_sa = n_sa_[g->own];
			const int32_t own = g->own;
			if (n == 1) { // one row: a single rank gives its character and the next row
				c = rb3_fmi_rank1a(f, g->lo, ok);
				if (c == 0) sa[n_sa].sid = ssa->r2i[ok[0]], sa[n_sa++].pos = g->off, fin = 1;
				else {
					int64_t k = f->acc[c] + ok[c];
					++g->off;
					if (((k - m) & ((1LL << ssa->ss) - 1)) == 0) {
						int64_t l = (k - m) >> ssa->ss;
						sa[n_sa].sid = ssa->ssa[l] & ((1LL << ssa->ms) - 1), sa[n_sa++].pos = g->off + (ssa->ssa[l] >> ssa->ms);
						fin = 1;
					} else g->lo = k, g->hi = k + 1;
				}
			} else {
				rb3_fmi_rank2a(f, g->lo, g->hi, ok, ol);
				for (c = 0; c < 6; ++c)
					if (ok[c] < ol[c]) ++nc, c1 = c;
				if (nc == 1 && c1 > 0) { // all rows preceded by the same base: same rows, same order
					g->lo = f->acc[c1] + ok[c1], g->hi = f->acc[c1] + ol[c1], ++g->off;
					ssa_grp_sample(ssa, m, g, sa, &n_sa);
					fin = (g->n_left == 0);
				} else if (nc == 1) { // all rows at the start of a sequence
					for (j = 0; j < n; ++j)
						if (!g->done[j]) sa[n_sa].sid = ssa->r2i[ok[0] + j], sa[n_sa++].pos = g->off;
					fin = 1;
				} else { // the rows diverge: split by the BWT character of each row
					ssa_grp_t g0 = *g, *h;
					int32_t cnt[6], base[6];
					uint8_t ch[SSA_SET_MAX];
					for (j = 0; j < n; ++j) ch[j] = (uint8_t)rb3_fmi_rank1a(f, g0.lo + j, tmp);
					if (n_st + 6 > m_st) {
						m_st = n_st + 6 + (m_st>>1);
						st = Krealloc(km, ssa_grp_t, st, m_st);
					}
					for (c = 0; c < 6; ++c) cnt[c] = 0, base[c] = -1;
					for (c = 1; c < 6; ++c) { // the new groups go to the end of the list; slot i is refilled below
						if (ok[c] >= ol[c]) continue;
						h = &st[n_st], base[c] = n_st++;
						h->lo = f->acc[c] + ok[c], h->hi = f->acc[c] + ol[c], h->off = g0.off + 1, h->n_left = 0, h->stg = 0, h->own = own;
					}
					for (j = 0; j < n; ++j) {
						c = ch[j];
						if (c == 0) {
							if (!g0.done[j]) sa[n_sa].sid = ssa->r2i[ok[0] + cnt[0]], sa[n_sa++].pos = g0.off;
						} else {
							h = &st[base[c]];
							h->done[cnt[c]] = g0.done[j];
							if (!g0.done[j]) ++h->n_left;
						}
						++cnt[c];
					}
					for (c = 5; c >= 1; --c) { // sample the new groups, drop the finished ones (from the end of the list)
						if (base[c] < 0) continue;
						h = &st[base[c]];
						if (h->n_left > 0) ssa_grp_sample(ssa, m, h, sa, &n_sa);
						if (h->n_left == 0) { if (base[c] != n_st - 1) *h = st[n_st - 1]; --n_st; }
						else if (e) ssa_grp_pf_frame(e, h);
					}
					fin = 1; // the parent itself is gone
				}
			}
			n_sa_[own] = n_sa;
			if (fin) { st[i] = st[--n_st]; --i; }
			else if (e) ssa_grp_pf_frame(e, &st[i]), st[i].stg = 0;
			}
		}
	}
	kfree(km, st);
	for (q = 0; q < n_intv; ++q) ssa_pos_sort(n_sa_[q], sa_[q]);
}

int64_t rb3_ssa_multi_set(void *km, const rb3_fmi_t *f, const rb3_ssa_t *ssa, int64_t lo, int64_t hi, int64_t max_sa, rb3_pos_t *sa)
{
	int64_t n_sa = 0;
	rb3_ssa_multi_set_batch(km, f, ssa, 1, &lo, &hi, max_sa, &sa, &n_sa);
	return n_sa;
}

// Like ssa_add_intv() but only stores hits in reference sequences (aux->is_ref) and
// charges every examined SA entry against aux->scan_left.
static int32_t ssa_add_intv_ref(const rb3_ssa_t *ssa, ssa_aux_t *aux, int64_t lo, int64_t hi, int64_t off)
{
	int64_t m = aux->n0;
	int64_t k = ((lo - m) >> ssa->ss << ssa->ss) + m;
	if (aux->n_sa == aux->max_sa) return -1;
	for (; k < hi; k += 1LL << ssa->ss) {
		int64_t l = (k - m) >> ssa->ss;
		int64_t sid, pos;
		if (k < lo) continue;
		if (--aux->scan_left < 0) return -1;
		assert(l < ssa->n_ssa);
		sid = ssa->ssa[l] & ((1LL << ssa->ms) - 1);
		pos = off + (ssa->ssa[l] >> ssa->ms);
		if (aux->is_ref == 0 || aux->is_ref[sid>>1]) {
			aux->sa[aux->n_sa].sid = sid;
			aux->sa[aux->n_sa].pos = pos;
			aux->n_sa++;
			if (aux->n_sa == aux->max_sa) return -1;
		}
		if (lo < k) ssa_add_intv1(aux, lo, k, off);
		lo = k + 1;
	}
	ssa_add_intv1(aux, lo, hi, off);
	return 0;
}

// Same BWT walk as rb3_ssa_multi() but only returns up to max_sa hits located in
// reference sequences (is_ref[sid>>1] != 0). max_scan bounds the number of SA
// entries inspected so that confirming a rare/absent reference hit stays cheap.
int64_t rb3_ssa_multi_ref(void *km, const rb3_fmi_t *f, const rb3_ssa_t *ssa, int64_t lo, int64_t hi, const uint8_t *is_ref, int64_t max_sa, int64_t max_scan, rb3_pos_t *sa)
{
	ssa_aux_t aux;
	int64_t ok[RB3_ASIZE], ol[RB3_ASIZE];
	if (max_sa == 0 || lo >= hi) return 0;
	memset(&aux, 0, sizeof(aux));
	aux.max_sa = max_sa;
	aux.scan_left = max_scan > 0? max_scan : INT64_MAX;
	aux.is_ref = is_ref;
	aux.m_a = 256, aux.n_a = 0;
	aux.a = Kmalloc(km, ssa_intv_t, aux.m_a);
	aux.km = km, aux.sa = sa, aux.n0 = f->acc[1];
	ssa_add_intv_ref(ssa, &aux, lo, hi, 0);
	while (aux.n_a > 0 && aux.n_sa < aux.max_sa && aux.scan_left > 0) {
		int64_t l;
		int32_t c;
		ssa_intv_t x = aux.a[0];
		--aux.n_a;
		if (aux.n_a > 0) { // maintain heap
			aux.a[0] = aux.a[aux.n_a];
			ks_heapdown_ssa_intv(0, aux.n_a, aux.a);
		}
		rb3_fmi_rank2a(f, x.lo, x.hi, ok, ol);
		for (l = ok[0]; l < ol[0]; ++l) { // reaching sentinels
			int64_t sid = ssa->r2i[l];
			if (--aux.scan_left < 0) goto end_ssa_multi_ref;
			if (aux.is_ref == 0 || aux.is_ref[sid>>1]) {
				aux.sa[aux.n_sa].sid = sid;
				aux.sa[aux.n_sa].pos = x.off;
				aux.n_sa++;
				if (aux.n_sa == aux.max_sa) goto end_ssa_multi_ref;
			}
		}
		for (c = 1; c < 6; ++c)
			if (ok[c] < ol[c])
				ssa_add_intv_ref(ssa, &aux, f->acc[c] + ok[c], f->acc[c] + ol[c], x.off + 1);
	}
end_ssa_multi_ref:
	kfree(km, aux.a);
	return aux.n_sa;
}

/***********
 * ssa I/O *
 ***********/

int rb3_ssa_dump(const rb3_ssa_t *sa, const char *fn)
{
	uint32_t y;
	FILE *fp;
	fp = fn && strcmp(fn, "-")? fopen(fn, "wb") : fdopen(1, "wb");
	if (fp == 0) return -1;
	fwrite("SSA\1", 1, 4, fp);
	y = sa->ss; fwrite(&y, 4, 1, fp);
	y = sa->ms; fwrite(&y, 4, 1, fp);
	fwrite(&sa->m, 8, 1, fp);
	fwrite(&sa->n_ssa, 8, 1, fp);
	fwrite(sa->r2i, 8, sa->m, fp);
	fwrite(sa->ssa, 8, sa->n_ssa, fp);
	fclose(fp);
	return 0;
}

rb3_ssa_t *rb3_ssa_restore(const char *fn)
{
	FILE *fp;
	uint32_t y;
	char magic[4];
	rb3_ssa_t *sa;

	fp = fn && strcmp(fn, "-")? fopen(fn, "rb") : fdopen(0, "rb");
	if (fp == 0) return 0;
	fread(magic, 1, 4, fp);
	if (strncmp(magic, "SSA\1", 4) != 0) return 0; // wrong magic
	sa = RB3_CALLOC(rb3_ssa_t, 1);
	fread(&y, 4, 1, fp); sa->ss = y;
	fread(&y, 4, 1, fp); sa->ms = y;
	fread(&sa->m, 8, 1, fp);
	fread(&sa->n_ssa, 8, 1, fp);
	sa->r2i = RB3_CALLOC(uint64_t, sa->m);
	sa->ssa = RB3_CALLOC(uint64_t, sa->n_ssa);
	if (sa->ssa == 0 || sa->r2i == 0) {
		free(sa->r2i); free(sa->ssa); free(sa);
		return 0;
	}
	fread(sa->r2i, 8, sa->m, fp);
	fread(sa->ssa, 8, sa->n_ssa, fp);
	fclose(fp);
	return sa;
}

/*******************
 * main() function *
 *******************/

int main_ssa(int argc, char *argv[])
{
	int c, n_threads = 4, ssa_shift = 8;
	rb3_ssa_t *sa;
	rb3_fmi_t f;
	char *fn = 0;
	ketopt_t o = KETOPT_INIT;

	while ((c = ketopt(&o, argc, argv, 1, "t:s:o:", 0)) >= 0) {
		if (c == 't') n_threads = atoi(o.arg);
		else if (c == 's') ssa_shift = atoi(o.arg);
		else if (c == 'o') fn = o.arg;
	}
	if (argc == o.ind) {
		fprintf(stderr, "Usage: ropebwt3 ssa [options] <in.fmd>\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -t INT     number of threads [%d]\n", n_threads);
		fprintf(stderr, "  -s INT     sample rate one SA per 2**INT bases [%d]\n", ssa_shift);
		fprintf(stderr, "  -o FILE    output to file [stdout]\n");
		return 1;
	}
	rb3_fmi_restore(&f, argv[o.ind], 0);
	if (f.e == 0 && f.r == 0) {
		fprintf(stderr, "[E::%s] failed to load the FM-index\n", __func__);
		return 1;
	}
	sa = rb3_ssa_gen(&f, ssa_shift, n_threads);

	rb3_ssa_dump(sa, fn);
	rb3_fmi_free(&f);
	rb3_ssa_destroy(sa);
	return 0;
}
