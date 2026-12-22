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
 * rb3_ssa_multi_batch(): rb3_ssa_multi() for n intervals at once, with the same hits in the same order
 * for every interval. Each interval runs exactly the walk of rb3_ssa_multi() (same heap, same pops,
 * same stop at max_sa); only the timing changes. The walks take turns: a pop prefetches the frame
 * entries of its rank, the next visit the blocks they point to, the visit after that does the rank,
 * so the two cache misses of every rank overlap with the work of the other walks. A sampled row's SSA
 * entry is a random read into a large array; it does not steer the walk, so it is read at the end.
 */
typedef struct {
	ssa_aux_t aux;
	ssa_intv_t x;   // popped, waiting for its rank
	int8_t stg;     // 0: pop the next interval; 1: frame entries prefetched; 2: blocks prefetched
} ssa_walk_t;

typedef struct { int64_t l; int32_t own, idx; } ssa_dpend_t; // hit idx of walk own: SSA row l, offset in .pos

typedef struct { void *km; ssa_dpend_t *a; int32_t n, m; } ssa_dpend_v;

// ssa_add_intv() with the SSA reads deferred (sa[].pos holds the offset until then)
static int32_t ssa_add_intv_def(const rb3_ssa_t *ssa, ssa_aux_t *aux, int64_t lo, int64_t hi, int64_t off, ssa_dpend_v *pv, int32_t own)
{
	int64_t m = aux->n0;
	int64_t k = ((lo - m) >> ssa->ss << ssa->ss) + m;
	if (aux->n_sa == aux->max_sa) return -1;
	for (; k < hi; k += 1LL << ssa->ss) {
		int64_t l = (k - m) >> ssa->ss;
		if (k < lo) continue;
		assert(l < ssa->n_ssa && aux->n_sa < aux->max_sa);
		Kgrow(pv->km, ssa_dpend_t, pv->a, pv->n, pv->m);
		pv->a[pv->n].l = l, pv->a[pv->n].own = own, pv->a[pv->n++].idx = (int32_t)aux->n_sa;
		aux->sa[aux->n_sa].sid = -1, aux->sa[aux->n_sa].pos = off;
		aux->n_sa++;
		if (aux->n_sa == aux->max_sa) return -1;
		if (lo < k) ssa_add_intv1(aux, lo, k, off);
		lo = k + 1;
	}
	ssa_add_intv1(aux, lo, hi, off);
	return 0;
}

static inline void ssa_walk_pf(const rld_t *e, const ssa_intv_t *x, int blk)
{
	uint64_t a = x->lo > 0? x->lo - 1 : x->hi; // rld_rank2a(): the block of lo-1, then (if needed) the one of hi
	if (blk) rld_prefetch_blk(e, a), rld_prefetch_blk(e, x->hi);
	else rld_prefetch_frame(e, a), rld_prefetch_frame(e, x->hi);
}

void rb3_ssa_multi_batch(void *km, const rb3_fmi_t *f, const rb3_ssa_t *ssa, int32_t n_intv, const int64_t *lo_, const int64_t *hi_, int64_t max_sa, rb3_pos_t **sa_, int64_t *n_sa_)
{
	int64_t ok[RB3_ASIZE], ol[RB3_ASIZE];
	int32_t q, k, n_act = 0, *act;
	const rld_t *e = f->is_fmd? f->e : 0;
	ssa_walk_t *w;
	ssa_dpend_v pv = {km, 0, 0, 0};
	if (n_intv <= 0) return;
	w = Kcalloc(km, ssa_walk_t, n_intv);
	act = Kmalloc(km, int32_t, n_intv);
	for (q = 0; q < n_intv; ++q) {
		ssa_aux_t *aux = &w[q].aux;
		n_sa_[q] = 0;
		if (max_sa == 0 || lo_[q] >= hi_[q]) continue;
		aux->max_sa = max_sa < hi_[q] - lo_[q]? max_sa : hi_[q] - lo_[q];
		aux->m_a = 16, aux->n_a = 0;
		aux->a = Kmalloc(km, ssa_intv_t, aux->m_a);
		aux->km = km, aux->sa = sa_[q], aux->n0 = f->acc[1];
		ssa_add_intv_def(ssa, aux, lo_[q], hi_[q], 0, &pv, q);
		act[n_act++] = q;
	}
	while (n_act > 0) {
		for (k = 0; k < n_act; ++k) {
			ssa_walk_t *z = &w[act[k]];
			ssa_aux_t *aux = &z->aux;
			int64_t l;
			int32_t c;
			if (z->stg == 0) {
				if (aux->n_a == 0 || aux->n_sa >= aux->max_sa) { act[k--] = act[--n_act]; continue; } // done
				z->x = aux->a[0];
				--aux->n_a;
				if (aux->n_a > 0) { // maintain heap, exactly as rb3_ssa_multi()
					aux->a[0] = aux->a[aux->n_a];
					ks_heapdown_ssa_intv(0, aux->n_a, aux->a);
				}
				if (e) { ssa_walk_pf(e, &z->x, 0); z->stg = 1; continue; }
			} else if (z->stg == 1) {
				ssa_walk_pf(e, &z->x, 1); z->stg = 2;
				continue;
			}
			z->stg = 0;
			rb3_fmi_rank2a(f, z->x.lo, z->x.hi, ok, ol);
			for (l = ok[0]; l < ol[0]; ++l) { // reaching sentinels
				aux->sa[aux->n_sa].sid = ssa->r2i[l];
				aux->sa[aux->n_sa].pos = z->x.off;
				aux->n_sa++;
				if (aux->n_sa == aux->max_sa) break;
			}
			if (aux->n_sa == aux->max_sa) { act[k--] = act[--n_act]; continue; }
			for (c = 1; c < 6; ++c)
				if (ok[c] < ol[c])
					ssa_add_intv_def(ssa, aux, f->acc[c] + ok[c], f->acc[c] + ol[c], z->x.off + 1, &pv, act[k]);
		}
	}
	for (k = 0; k < pv.n; ++k) { // the SSA entries of the sampled hits, a few prefetched ahead
		const ssa_dpend_t *p = &pv.a[k];
		rb3_pos_t *t = &w[p->own].aux.sa[p->idx];
		uint64_t x;
		if (k + 8 < pv.n) __builtin_prefetch(&ssa->ssa[pv.a[k + 8].l]);
		x = ssa->ssa[p->l];
		t->sid = x & ((1LL << ssa->ms) - 1), t->pos += x >> ssa->ms;
	}
	for (q = 0; q < n_intv; ++q) {
		n_sa_[q] = w[q].aux.n_sa;
		kfree(km, w[q].aux.a);
	}
	kfree(km, pv.a); kfree(km, act); kfree(km, w);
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

typedef struct { int64_t k, off; int32_t own; int8_t stg; } ssa_one_t;   // a group of one row
typedef struct { int64_t l, off; int32_t own; } ssa_pend_t;              // a hit waiting for its SSA entry

typedef struct {
	void *km;
	ssa_grp_t *g; int32_t n_g, m_g;
	ssa_one_t *o; int32_t n_o, m_o;
	ssa_pend_t *p; int32_t n_p, m_p;
} ssa_set_t;

static inline void ssa_set_pend(ssa_set_t *z, int64_t l, int64_t off, int32_t own)
{
	Kgrow(z->km, ssa_pend_t, z->p, z->n_p, z->m_p);
	z->p[z->n_p].l = l, z->p[z->n_p].off = off, z->p[z->n_p++].own = own;
}

static inline void ssa_set_one(ssa_set_t *z, const rld_t *e, int64_t k, int64_t off, int32_t own)
{
	Kgrow(z->km, ssa_one_t, z->o, z->n_o, z->m_o);
	z->o[z->n_o].k = k, z->o[z->n_o].off = off, z->o[z->n_o].own = own, z->o[z->n_o++].stg = 0;
	if (e) rld_prefetch_frame(e, k);
}

// Note the sampled rows of g that are not located yet (their SSA entries are read at the end, see
// ssa_set_t.p), then trim located rows off both ends. Returns the number of rows still to locate.
static inline int32_t ssa_grp_sample(const rb3_ssa_t *ssa, int64_t m, ssa_grp_t *g, ssa_set_t *z)
{
	int64_t k = ((g->lo - m) >> ssa->ss << ssa->ss) + m;
	int32_t a, b, n = (int32_t)(g->hi - g->lo);
	for (; k < g->hi; k += 1LL << ssa->ss) {
		if (k < g->lo || g->done[k - g->lo]) continue;
		ssa_set_pend(z, (k - m) >> ssa->ss, g->off, g->own);
		g->done[k - g->lo] = 1, --g->n_left;
	}
	if (g->n_left == 0) return 0;
	for (a = 0; g->done[a]; ++a) {}
	for (b = n; g->done[b-1]; --b) {}
	if (a > 0 || b < n) {
		if (a > 0) memmove(g->done, g->done + a, b - a);
		g->lo += a, g->hi = g->lo + (b - a);
	}
	return g->n_left;
}

// g (already sampled) goes on: as a single row if only one is left, else as a group
static inline void ssa_set_keep(ssa_set_t *z, const rld_t *e, const ssa_grp_t *g)
{
	if (g->hi - g->lo == 1) ssa_set_one(z, e, g->lo, g->off, g->own);
	else {
		Kgrow(z->km, ssa_grp_t, z->g, z->n_g, z->m_g);
		z->g[z->n_g] = *g, z->g[z->n_g].stg = 0;
		if (e) ssa_grp_pf_frame(e, &z->g[z->n_g]);
		++z->n_g;
	}
}

// n intervals at once: the groups of all of them take turns, so there is always other work to do
// while a prefetch is on its way (one interval alone runs out of groups towards the end of its walk).
// A rank is two cache misses (frame entry, then block headers), so each visit prepares the next:
// after a step the frame entry of the next rank is prefetched; on the next visit, the block it
// points to; on the visit after that, the rank itself. Most of the work is single rows, kept in
// their own compact list.
void rb3_ssa_multi_set_batch(void *km, const rb3_fmi_t *f, const rb3_ssa_t *ssa, int32_t n_intv, const int64_t *lo_, const int64_t *hi_, int64_t max_sa, rb3_pos_t **sa_, int64_t *n_sa_)
{
	int64_t m = f->acc[1], ok[RB3_ASIZE], ol[RB3_ASIZE], tmp[RB3_ASIZE], smask = (1LL << ssa->ss) - 1;
	int32_t i, q;
	const rld_t *e = f->is_fmd? f->e : 0;
	ssa_set_t z;
	ssa_grp_t g0, h[6];
	memset(&z, 0, sizeof(z));
	z.km = km;
	for (q = 0; q < n_intv; ++q) {
		int64_t lo = lo_[q], hi = hi_[q];
		n_sa_[q] = 0;
		if (max_sa == 0 || lo >= hi) continue;
		if (hi - lo > max_sa || hi - lo > SSA_SET_MAX || lo < m) { // capped, too wide, or sentinel rows: the sampling walk
			n_sa_[q] = rb3_ssa_multi(km, f, ssa, lo, hi, max_sa, sa_[q]);
			continue;
		}
		g0.lo = lo, g0.hi = hi, g0.off = 0, g0.n_left = (int32_t)(hi - lo), g0.stg = 0, g0.own = q;
		memset(g0.done, 0, hi - lo);
		if (ssa_grp_sample(ssa, m, &g0, &z)) ssa_set_keep(&z, e, &g0);
	}
	while (z.n_g > 0 || z.n_o > 0) {
		for (i = 0; i < z.n_o; ++i) { // single rows: one rank gives the character and the next row
			ssa_one_t *o = &z.o[i];
			int32_t c;
			if (e && o->stg == 0) { rld_prefetch_blk(e, o->k); o->stg = 1; continue; }
			c = rb3_fmi_rank1a(f, o->k, ok);
			if (c == 0) { // start of a sequence
				rb3_pos_t *sa = sa_[o->own];
				sa[n_sa_[o->own]].sid = ssa->r2i[ok[0]], sa[n_sa_[o->own]++].pos = o->off;
			} else {
				o->k = f->acc[c] + ok[c], ++o->off;
				if (((o->k - m) & smask) != 0) {
					if (e) rld_prefetch_frame(e, o->k);
					o->stg = 0;
					continue;
				}
				ssa_set_pend(&z, (o->k - m) >> ssa->ss, o->off, o->own);
			}
			z.o[i--] = z.o[--z.n_o]; // located
		}
		for (i = 0; i < z.n_g; ++i) {
			ssa_grp_t *g = &z.g[i];
			int32_t c, nc = 0, c1 = -1, n = (int32_t)(g->hi - g->lo), j;
			if (e && g->stg == 0) { ssa_grp_pf_blk(e, g); g->stg = 1; continue; }
			rb3_fmi_rank2a(f, g->lo, g->hi, ok, ol);
			for (c = 0; c < 6; ++c)
				if (ok[c] < ol[c]) ++nc, c1 = c;
			if (nc == 1 && c1 > 0) { // all rows preceded by the same base: same rows, same order
				g->lo = f->acc[c1] + ok[c1], g->hi = f->acc[c1] + ol[c1], ++g->off;
				if (ssa_grp_sample(ssa, m, g, &z) && g->hi - g->lo > 1) {
					if (e) ssa_grp_pf_frame(e, g);
					g->stg = 0;
					continue;
				}
				if (g->n_left > 0) ssa_set_one(&z, e, g->lo, g->off, g->own);
			} else if (nc == 1) { // all rows at the start of a sequence
				rb3_pos_t *sa = sa_[g->own];
				for (j = 0; j < n; ++j)
					if (!g->done[j]) sa[n_sa_[g->own]].sid = ssa->r2i[ok[0] + j], sa[n_sa_[g->own]++].pos = g->off;
			} else { // the rows diverge: split by the BWT character of each row
				int32_t cnt[6];
				uint8_t ch[SSA_SET_MAX];
				rb3_pos_t *sa;
				g0 = *g, sa = sa_[g0.own];
				for (j = 0; j < n; ++j) ch[j] = (uint8_t)rb3_fmi_rank1a(f, g0.lo + j, tmp);
				for (c = 0; c < 6; ++c) {
					cnt[c] = 0;
					h[c].lo = f->acc[c] + ok[c], h[c].hi = f->acc[c] + ol[c], h[c].off = g0.off + 1, h[c].n_left = 0, h[c].stg = 0, h[c].own = g0.own;
				}
				for (j = 0; j < n; ++j) {
					c = ch[j];
					if (c == 0) {
						if (!g0.done[j]) sa[n_sa_[g0.own]].sid = ssa->r2i[ok[0] + cnt[0]], sa[n_sa_[g0.own]++].pos = g0.off;
					} else {
						h[c].done[cnt[c]] = g0.done[j];
						if (!g0.done[j]) ++h[c].n_left;
					}
					++cnt[c];
				}
				z.g[i] = z.g[--z.n_g]; // the parent is gone; its place is taken before the new groups are appended
				for (c = 1; c < 6; ++c)
					if (ok[c] < ol[c] && h[c].n_left > 0 && ssa_grp_sample(ssa, m, &h[c], &z)) ssa_set_keep(&z, e, &h[c]);
				--i;
				continue;
			}
			z.g[i--] = z.g[--z.n_g]; // finished, or handed to the single-row list
		}
	}
	// the SSA entries of the hits: random reads into a large array, so prefetch a few ahead
	for (i = 0; i < z.n_p; ++i) {
		const ssa_pend_t *p = &z.p[i];
		uint64_t x;
		rb3_pos_t *sa = sa_[p->own];
		if (i + 8 < z.n_p) __builtin_prefetch(&ssa->ssa[z.p[i + 8].l]);
		x = ssa->ssa[p->l];
		sa[n_sa_[p->own]].sid = x & ((1LL << ssa->ms) - 1), sa[n_sa_[p->own]++].pos = p->off + (x >> ssa->ms);
	}
	kfree(km, z.g); kfree(km, z.o); kfree(km, z.p);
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
