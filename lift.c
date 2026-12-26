/* lift.c -- the "second SSA": a assembly->reference coordinate liftover for refmap.
 *
 * Motivation (see docs/results-maize.md, experiment E4): placing a query that is
 * absent from the reference by WALKING outward through assemblies is slow and its
 * single-anchor fallback is inaccurate. Instead, precompute a coordinate map from
 * every assembly genome to the reference, built from unique shared anchors, and at
 * query time PROJECT a assembly hit to an approximate reference coordinate. Where
 * no confident projection exists we return "no position" (NULL) rather than guess,
 * which keeps precision.
 *
 * Build: slide a k-mer along the reference sequences; for every k-mer that occurs
 * few enough times (<= max_occ, i.e. single-copy-per-taxon) locate all its hits.
 * A hit in the reference paired with each hit in a assembly is a liftover point
 * (assembly_seq, assembly_pos) -> (ref_seq, ref_pos), stored in forward-strand
 * coordinates and sorted per assembly sequence.
 *
 * Project: given a assembly hit, gather liftover points within +-win bp, take the
 * majority reference sequence, pick orientation (+1/-1) by the tighter residual,
 * and return the median-intercept projection -- unless support is thin or the
 * residual MAD is large, in which case the locus is not collinear -> NULL.
 */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include "fm-index.h"
#include "io.h"
#include "rb3priv.h"
#include "ketopt.h"
#include "kalloc.h"
#include "kthread.h"
#include "lift.h"

struct rb3_lift_s {
	int64_t n_seq;        // number of sequences (assembly keys)
	int64_t *off;         // off[sid]..off[sid+1] is the point range for assembly sid
	rb3_liftpt_t *pt;     // all points, sorted by (csid, cpos)
	int64_t n_pt;
	int32_t k, stride;    // LIFT\2 metadata (0 for LIFT\1)
	uint64_t seq_hash;    // LIFT\2 sequence table checksum (0 for LIFT\1)
	char *ref_prefix;     // LIFT\2 reference prefix (NULL for LIFT\1)
	void *mmap_base;      // non-NULL if off/pt are mmap'd
	size_t mmap_len;
	int mmap_fd;
	// bucket index, built at load: for assembly sid, bk[bk_off[sid] + b] is the first point with
	// cpos >= b << LIFT_BK_BITS (b in [0, n]) and bk[bk_off[sid] + n + 1 - 1] ... the last entry is off[sid+1].
	// A binary search for a position then starts inside one bucket instead of the whole sequence.
	int64_t *bk, *bk_off;
};

uint64_t rb3_sid_hash(const rb3_sid_t *sid)
{
	uint64_t h = 14695981039346656037ULL;
	int64_t i;
	const unsigned char *p;
	if (sid == 0) return 0;
	for (i = 0; i < sid->n_seq; ++i) {
		uint32_t len = (uint32_t)sid->len[i];
		for (p = (const unsigned char*)sid->name[i]; *p; ++p) { h ^= *p; h *= 1099511628211ULL; }
		h ^= 0xff; h *= 1099511628211ULL;
		h ^= len; h *= 1099511628211ULL;
	}
	return h? h : 1;
}

#define LIFT_BK_BITS 14

static void lift_bucket_index(rb3_lift_t *lf)
{
	int64_t sid, i, tot = 0;
	lf->bk_off = RB3_MALLOC(int64_t, lf->n_seq + 1);
	for (sid = 0; sid < lf->n_seq; ++sid) { // entries per sequence: buckets 0..nb-1, plus the end
		int64_t lo = lf->off[sid], hi = lf->off[sid + 1];
		lf->bk_off[sid] = tot;
		if (hi > lo) tot += (lf->pt[hi - 1].cpos >> LIFT_BK_BITS) + 2;
	}
	lf->bk_off[lf->n_seq] = tot;
	lf->bk = RB3_MALLOC(int64_t, tot > 0? tot : 1);
	for (sid = 0; sid < lf->n_seq; ++sid) {
		int64_t lo = lf->off[sid], hi = lf->off[sid + 1], *bk = lf->bk + lf->bk_off[sid], b = 0, nb;
		if (hi <= lo) continue;
		nb = (lf->pt[hi - 1].cpos >> LIFT_BK_BITS) + 1;
		for (i = lo; i < hi; ++i) {
			int64_t c = lf->pt[i].cpos < 0? 0 : lf->pt[i].cpos >> LIFT_BK_BITS;
			while (b <= c) bk[b++] = i;
		}
		while (b <= nb) bk[b++] = hi;
	}
}

/* ---- build ------------------------------------------------------------- */

static int lift_cmp(const void *a, const void *b)
{
	const rb3_liftpt_t *x = (const rb3_liftpt_t*)a, *y = (const rb3_liftpt_t*)b;
	if (x->csid != y->csid) return x->csid < y->csid? -1 : 1;
	if (x->cpos != y->cpos) return x->cpos < y->cpos? -1 : 1;
	return 0;
}

// forward-strand start of a length-rlen hit at (sid,pos)
static inline int64_t lift_fwd(const rb3_sid_t *sid, int64_t hsid, int64_t pos, int32_t rlen)
{
	int64_t clen = sid->len[hsid>>1];
	return (hsid & 1)? clen - (pos + rlen) : pos;
}

// Growable, multithreaded build context. Each of n_threads keeps its own output
// buffer + kalloc arena; anchors of one sequence are farmed out with kt_for and
// merged at finalize.
typedef struct {
	const rb3_fmi_t *f;
	const uint8_t *is_ref;
	int32_t k, stride, n_threads;
	int64_t max_occ;
	rb3_liftpt_t **buf;   // [tid] growable point buffer
	int64_t *bn, *bm;     // [tid] count/cap
	void **km;            // [tid] kalloc arena
	int64_t n_kmer;
	// per-sequence job passed to the workers:
	const uint8_t *seq;
	int64_t seq_len;
} lift_builder_t;

static lift_builder_t *lift_builder_init(const rb3_fmi_t *f, const uint8_t *is_ref, int32_t k, int32_t stride, int64_t max_occ, int32_t n_threads)
{
	int t;
	lift_builder_t *b = RB3_CALLOC(lift_builder_t, 1);
	b->f = f, b->is_ref = is_ref, b->k = k, b->stride = stride, b->max_occ = max_occ;
	b->n_threads = n_threads < 1? 1 : n_threads;
	b->buf = RB3_CALLOC(rb3_liftpt_t*, b->n_threads);
	b->bn = RB3_CALLOC(int64_t, b->n_threads);
	b->bm = RB3_CALLOC(int64_t, b->n_threads);
	b->km = RB3_CALLOC(void*, b->n_threads);
	for (t = 0; t < b->n_threads; ++t) b->km[t] = km_init();
	return b;
}

#define LIFT_BATCH 64

// Process a batch of anchors (index bi*LIFT_BATCH .. min((bi+1)*LIFT_BATCH, n_anchor)).
// Uses dynamic allocation up to b->max_occ (no 64-assembly cap!) and joint copy walking.
static void lift_worker(void *data, long bi, int tid)
{
	lift_builder_t *b = (lift_builder_t*)data;
	const rb3_fmi_t *f = b->f;
	void *km = b->km[tid];
	int32_t k = b->k, nb = 0, m;
	int64_t n_anchor = (b->seq_len - k) / b->stride + 1;
	int64_t st = (int64_t)bi * LIFT_BATCH, en = st + LIFT_BATCH < n_anchor? st + LIFT_BATCH : n_anchor, i;
	int64_t lo[LIFT_BATCH], hi[LIFT_BATCH], np[LIFT_BATCH];
	rb3_pos_t *pos[LIFT_BATCH];
	int64_t cap = b->max_occ;
	if (cap < 1) return;
	for (i = st; i < en; ++i) {
		int32_t j, bad = 0;
		const uint8_t *q = b->seq + i * b->stride;
		rb3_sai_t ik, ok[RB3_ASIZE];
		if (q[k-1] < 1 || q[k-1] > 4) continue;
		rb3_fmd_set_intv(f, q[k-1], &ik);
		if (ik.size == 0) continue;
		for (j = k - 2; j >= 0; --j) {
			if (q[j] < 1 || q[j] > 4) { bad = 1; break; }
			rb3_fmd_extend(f, &ik, ok, 1);
			if (ok[q[j]].size == 0) { bad = 1; break; }
			ik = ok[q[j]];
		}
		if (bad || ik.size < 1 || ik.size > cap) continue;
		lo[nb] = ik.x[0], hi[nb] = ik.x[0] + ik.size;
		pos[nb] = Kmalloc(km, rb3_pos_t, cap);
		++nb;
	}
	if (nb == 0) return;
	rb3_ssa_multi_set_batch(km, f, f->ssa, nb, lo, hi, cap, pos, np);
	for (m = 0; m < nb; ++m) {
		int64_t r, nref = 0, ref_sid = -1, ref_pos = -1;
		for (r = 0; r < np[m]; ++r) {           // require exactly one reference occurrence
			int64_t sid = pos[m][r].sid, sx = sid >> 1;
			if (b->is_ref[sx]) ref_sid = sx, ref_pos = lift_fwd(f->sid, sid, pos[m][r].pos, k), ++nref;
		}
		if (nref == 1) {
			for (r = 0; r < np[m]; ++r) {       // pair each assembly hit with the reference hit
				int64_t sid = pos[m][r].sid, sx = sid >> 1;
				if (b->is_ref[sx]) continue;
				Kgrow(0, rb3_liftpt_t, b->buf[tid], b->bn[tid], b->bm[tid]);
				b->buf[tid][b->bn[tid]].csid = (int32_t)sx;
				b->buf[tid][b->bn[tid]].cpos = (uint32_t)lift_fwd(f->sid, sid, pos[m][r].pos, k);
				b->buf[tid][b->bn[tid]].rsid = (int32_t)ref_sid;
				b->buf[tid][b->bn[tid]].rpos = (uint32_t)ref_pos;
				b->bn[tid]++;
			}
		}
		kfree(km, pos[m]);
	}
}

// Add one sequence (already nt6-encoded): fan its anchors across the threads.
static void lift_builder_add(lift_builder_t *b, int64_t len, const uint8_t *s)
{
	int64_t n_anchor, n_batch;
	if (len < b->k) return;
	n_anchor = (len - b->k) / b->stride + 1;
	n_batch = (n_anchor + LIFT_BATCH - 1) / LIFT_BATCH;
	b->n_kmer += n_anchor;
	b->seq = s, b->seq_len = len;
	kt_for(b->n_threads, lift_worker, b, n_batch);
}

static rb3_lift_t *lift_builder_finalize(lift_builder_t *b)
{
	rb3_lift_t *lf = RB3_CALLOC(rb3_lift_t, 1);
	int64_t i, n_pt = 0, o = 0;
	int t;
	lf->n_seq = b->f->sid->n_seq;
	for (t = 0; t < b->n_threads; ++t) n_pt += b->bn[t];
	lf->n_pt = n_pt;
	lf->pt = RB3_MALLOC(rb3_liftpt_t, n_pt > 0? n_pt : 1);
	for (t = 0; t < b->n_threads; ++t) {          // merge per-thread buffers
		if (b->bn[t]) memcpy(lf->pt + o, b->buf[t], b->bn[t] * sizeof(rb3_liftpt_t));
		o += b->bn[t];
		free(b->buf[t]); km_destroy(b->km[t]);
	}
	qsort(lf->pt, lf->n_pt, sizeof(rb3_liftpt_t), lift_cmp);
	lf->off = RB3_CALLOC(int64_t, lf->n_seq + 1);
	for (i = 0; i < lf->n_pt; ++i) lf->off[lf->pt[i].csid + 1]++;
	for (i = 0; i < lf->n_seq; ++i) lf->off[i + 1] += lf->off[i];
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s] scanned %ld k-mers, %ld liftover points\n",
				__func__, (long)b->n_kmer, (long)lf->n_pt);
	free(b->buf); free(b->bn); free(b->bm); free(b->km); free(b);
	return lf;
}

void rb3_lift_destroy(rb3_lift_t *lf)
{
	if (lf == 0) return;
	if (lf->mmap_base) {
		munmap(lf->mmap_base, lf->mmap_len);
		if (lf->mmap_fd >= 0) close(lf->mmap_fd);
	} else {
		free(lf->pt);
		free(lf->off);
	}
	free(lf->ref_prefix);
	free(lf->bk); free(lf->bk_off); free(lf);
}

/* ---- serialize --------------------------------------------------------- */

// LIFT\2: 8-byte aligned header + 16-byte rb3_liftpt_t records (33% smaller than LIFT\1, zero-copy mmap).
// Layout:
//   magic[8]        = "LIFT\2\0\0\0"
//   n_seq, n_pt     = int64_t[2]
//   k, stride       = int32_t[2]
//   ref_prefix_len  = int32_t
//   flags           = int32_t (0)
//   seq_hash        = uint64_t
//   ref_prefix_pad  = zero-padded to 8-byte boundary
//   off[n_seq + 1]  = int64_t[]
//   pt[n_pt]        = rb3_liftpt_t[] (16 bytes each)
int rb3_lift_dump(const rb3_lift_t *lf, const char *fn)
{
	FILE *fp = fn && strcmp(fn, "-")? fopen(fn, "wb") : stdout;
	char magic[8] = { 'L', 'I', 'F', 'T', 2, 0, 0, 0 };
	int32_t hdr32[4];
	int32_t plen = lf->ref_prefix? (int32_t)strlen(lf->ref_prefix) : 0;
	int32_t ppad = (plen + 7) & ~7;
	uint64_t sh = lf->seq_hash;
	if (fp == 0) return -1;
	hdr32[0] = lf->k, hdr32[1] = lf->stride, hdr32[2] = plen, hdr32[3] = 0;
	fwrite(magic, 1, 8, fp);
	fwrite(&lf->n_seq, 8, 1, fp);
	fwrite(&lf->n_pt, 8, 1, fp);
	fwrite(hdr32, 4, 4, fp);
	fwrite(&sh, 8, 1, fp);
	if (ppad > 0) {
		char *pbuf = RB3_CALLOC(char, ppad);
		if (plen > 0) memcpy(pbuf, lf->ref_prefix, (size_t)plen);
		fwrite(pbuf, 1, (size_t)ppad, fp);
		free(pbuf);
	}
	fwrite(lf->off, 8, (size_t)(lf->n_seq + 1), fp);
	fwrite(lf->pt, sizeof(rb3_liftpt_t), (size_t)lf->n_pt, fp);
	if (fp != stdout) fclose(fp);
	return 0;
}

typedef struct { int64_t cpos, rpos; int32_t csid, rsid; } liftpt_v1_t;

rb3_lift_t *rb3_lift_restore_mmap(const char *fn, int use_mmap)
{
	FILE *fp = fn && strcmp(fn, "-")? fopen(fn, "rb") : stdin;
	char magic[8];
	rb3_lift_t *lf;
	if (fp == 0) return 0;
	if (fread(magic, 1, 5, fp) != 5 || strncmp(magic, "LIFT", 4) != 0) {
		if (fp != stdin) fclose(fp);
		return 0;
	}
	lf = RB3_CALLOC(rb3_lift_t, 1);
	lf->mmap_fd = -1;
	if (magic[4] == 1) { // legacy LIFT\1 (24-byte records)
		int64_t rem, i;
		const int64_t CH = 65536;
		liftpt_v1_t *buf;
		if (fread(&lf->n_seq, 8, 1, fp) != 1 || fread(&lf->n_pt, 8, 1, fp) != 1) {
			free(lf); if (fp != stdin) fclose(fp); return 0;
		}
		lf->off = RB3_MALLOC(int64_t, lf->n_seq + 1);
		lf->pt = RB3_MALLOC(rb3_liftpt_t, lf->n_pt > 0? lf->n_pt : 1);
		if (fread(lf->off, 8, (size_t)(lf->n_seq + 1), fp) != (size_t)(lf->n_seq + 1)) {
			rb3_lift_destroy(lf); if (fp != stdin) fclose(fp); return 0;
		}
		buf = RB3_MALLOC(liftpt_v1_t, CH);
		for (i = 0, rem = lf->n_pt; rem > 0; ) {
			size_t ask = rem < CH? (size_t)rem : (size_t)CH, got, j;
			got = fread(buf, sizeof(liftpt_v1_t), ask, fp);
			if (got != ask) { free(buf); rb3_lift_destroy(lf); if (fp != stdin) fclose(fp); return 0; }
			for (j = 0; j < got; ++j, ++i) {
				lf->pt[i].cpos = (uint32_t)buf[j].cpos;
				lf->pt[i].rpos = (uint32_t)buf[j].rpos;
				lf->pt[i].csid = buf[j].csid;
				lf->pt[i].rsid = buf[j].rsid;
			}
			rem -= (int64_t)got;
		}
		free(buf);
		if (fp != stdin) fclose(fp);
		lift_bucket_index(lf);
		return lf;
	} else if (magic[4] == 2) { // LIFT\2 (16-byte records, 8-byte aligned for mmap)
		int32_t hdr32[4], ppad;
		size_t data_off;
		if (fread(magic + 5, 1, 3, fp) != 3 ||
			fread(&lf->n_seq, 8, 1, fp) != 1 || fread(&lf->n_pt, 8, 1, fp) != 1 ||
			fread(hdr32, 4, 4, fp) != 4 || fread(&lf->seq_hash, 8, 1, fp) != 1) {
			free(lf); if (fp != stdin) fclose(fp); return 0;
		}
		lf->k = hdr32[0], lf->stride = hdr32[1];
		ppad = (hdr32[2] + 7) & ~7;
		if (hdr32[2] < 0 || hdr32[2] > 4096) { free(lf); if (fp != stdin) fclose(fp); return 0; }
		if (ppad > 0) {
			char *pbuf = RB3_CALLOC(char, ppad + 1);
			if (fread(pbuf, 1, (size_t)ppad, fp) != (size_t)ppad) {
				free(pbuf); free(lf); if (fp != stdin) fclose(fp); return 0;
			}
			if (hdr32[2] > 0) {
				pbuf[hdr32[2]] = 0;
				lf->ref_prefix = pbuf;
			} else free(pbuf);
		}
		data_off = 48 + (size_t)ppad;
		if (use_mmap && fp != stdin && fn && strcmp(fn, "-")) {
			int fd;
			struct stat st;
			size_t need = data_off + (size_t)(lf->n_seq + 1) * 8 + (size_t)lf->n_pt * sizeof(rb3_liftpt_t);
			fclose(fp);
			fd = open(fn, O_RDONLY);
			if (fd >= 0 && fstat(fd, &st) == 0 && (size_t)st.st_size >= need) {
				void *mem = mmap(0, (size_t)st.st_size, PROT_READ, MAP_SHARED, fd, 0);
				if (mem != MAP_FAILED) {
					lf->mmap_base = mem, lf->mmap_len = (size_t)st.st_size, lf->mmap_fd = fd;
					lf->off = (int64_t*)((char*)mem + data_off);
					lf->pt = (rb3_liftpt_t*)((char*)mem + data_off + (size_t)(lf->n_seq + 1) * 8);
					lift_bucket_index(lf);
					return lf;
				}
			}
			if (fd >= 0) close(fd);
			fp = fopen(fn, "rb");
			if (fp == 0 || fseeko(fp, (off_t)data_off, SEEK_SET) != 0) {
				if (fp) fclose(fp);
				rb3_lift_destroy(lf);
				return 0;
			}
		}
		lf->off = RB3_MALLOC(int64_t, lf->n_seq + 1);
		lf->pt = RB3_MALLOC(rb3_liftpt_t, lf->n_pt > 0? lf->n_pt : 1);
		if (fread(lf->off, 8, (size_t)(lf->n_seq + 1), fp) != (size_t)(lf->n_seq + 1)) {
			rb3_lift_destroy(lf); if (fp != stdin) fclose(fp); return 0;
		}
		if (lf->n_pt > 0) {
			if (rld_n_load_threads > 1 && fp != stdin && fn && strcmp(fn, "-")) {
				if (rld_pread_mt(fileno(fp), (uint64_t)ftello(fp), lf->pt, (uint64_t)lf->n_pt * sizeof(rb3_liftpt_t), rld_n_load_threads) < 0) {
					rb3_lift_destroy(lf); fclose(fp); return 0;
				}
			} else if (fread(lf->pt, sizeof(rb3_liftpt_t), (size_t)lf->n_pt, fp) != (size_t)lf->n_pt) {
				rb3_lift_destroy(lf); if (fp != stdin) fclose(fp); return 0;
			}
		}
		if (fp != stdin) fclose(fp);
		lift_bucket_index(lf);
		return lf;
	}
	free(lf);
	if (fp != stdin) fclose(fp);
	return 0;
}

rb3_lift_t *rb3_lift_restore(const char *fn) { return rb3_lift_restore_mmap(fn, 0); }

int64_t rb3_lift_n_seq(const rb3_lift_t *lf) { return lf ? lf->n_seq : 0; }
int32_t rb3_lift_k(const rb3_lift_t *lf) { return lf ? lf->k : 0; }
int32_t rb3_lift_stride(const rb3_lift_t *lf) { return lf ? lf->stride : 0; }
uint64_t rb3_lift_seq_hash(const rb3_lift_t *lf) { return lf ? lf->seq_hash : 0; }
const char *rb3_lift_ref_prefix(const rb3_lift_t *lf) { return lf ? lf->ref_prefix : 0; }

const rb3_liftpt_t *rb3_lift_seq_points(const rb3_lift_t *lf, int64_t csid, int64_t *n)
{
	if (lf == 0 || csid < 0 || csid >= lf->n_seq) { *n = 0; return 0; }
	*n = lf->off[csid + 1] - lf->off[csid];
	return lf->pt + lf->off[csid];
}

/* ---- project ----------------------------------------------------------- */

// k-th smallest of a[0..n) by quickselect (a[] is reordered). The windows hold hundreds of
// anchors, and this is called for every located hit of every read: a full sort was 14% of refmap.
static int64_t i64_kth(int64_t *a, int64_t n, int64_t k)
{
	int64_t lo = 0, hi = n - 1;
	while (lo < hi) {
		int64_t x = a[(lo + hi) >> 1], i = lo, j = hi, t;
		do {
			while (a[i] < x) ++i;
			while (x < a[j]) --j;
			if (i <= j) { t = a[i], a[i] = a[j], a[j] = t; ++i, --j; }
		} while (i <= j);
		if (k <= j) hi = j;
		else if (k >= i) lo = i;
		else break;
	}
	return a[k];
}

static int64_t i64_median(int64_t *a, int64_t n) { return i64_kth(a, n, n>>1); }

// Optional LOCAL projection, tried before the wide-window median below. The wide
// median offset over +-win (500kb by default) is robust but coarse: maize has 10-100kb
// replacement/indel blocks every few hundred kb, so the median offset across a 1Mb
// window is often tens of kb off at the read itself (measured: only 33% of PLACED
// reads from collinear sequence land within 10kb of their true reference position).
// When enabled (lift_local_win > 0), the nearest anchors on each side within
// lift_local_win are used directly if they are collinear with each other; otherwise
// the wide median runs unchanged, so no read that projected before fails now.
static int64_t lift_local_win = 0, lift_local_tol = 1000;
__thread int rb3_lift_last_path; // debug: 0 fail, 1 local, 2 wide median, 3 breakpoint

void rb3_lift_set_local(int64_t local_win, int64_t local_tol)
{
	lift_local_win = local_win, lift_local_tol = local_tol;
}

// The projectors below run over a "view" of liftover points sorted by a key
// coordinate, mapping it to a value coordinate on a value sequence:
//  - forward (refmap/chain, rb3_lift_project*): pt[off[csid]..off[csid+1]), key =
//    assembly cpos, value = (rsid, rpos);
//  - inverse (extract --lift, rb3_lift_project_inv): one (gamete, rsid) bucket of a
//    rb3_lift_ridx_t, key = reference rpos, value = (csid, cpos).
// One implementation serves both so the reference->assembly projection is exactly the
// same algorithm (local bracket, then wide-window median/MAD) as refmap's.
typedef struct {
	const rb3_liftpt_t *pt;
	const int32_t *perm; // NULL = identity
	int64_t lo, hi;      // view = [lo,hi) (indices into perm[] or pt[])
	int inv;             // 0: key=cpos, value=(rsid,rpos); 1: key=rpos, value=(csid,cpos)
	int best_slope;      // lift_collinear: take the slope with the smaller residual (see there)
	const int64_t *bk;   // forward view only: bucket index of this sequence (NULL = none)
	int64_t n_bk;        // number of buckets; bk[] has n_bk + 1 entries
} lift_view_t;

// Narrow [*l,*r) for a binary search of key position t (first index with key >= t, or with key > t):
// every point before bucket t>>BITS has a smaller key, every point after it a larger one.
static inline void lv_narrow(const lift_view_t *v, int64_t t, int64_t *l, int64_t *r)
{
	int64_t b;
	if (v->bk == 0) return;
	b = t < 0? 0 : t >> LIFT_BK_BITS;
	if (b >= v->n_bk) b = v->n_bk - 1;
	if (*l < v->bk[b]) *l = v->bk[b];
	if (*r > v->bk[b + 1]) *r = v->bk[b + 1];
	if (*l > *r) *l = *r;
}

static inline const rb3_liftpt_t *lv_pt(const lift_view_t *v, int64_t i) { return v->perm? &v->pt[v->perm[i]] : &v->pt[i]; }
static inline int64_t lv_key(const lift_view_t *v, int64_t i) { const rb3_liftpt_t *p = lv_pt(v, i); return v->inv? p->rpos : p->cpos; }
static inline int64_t lv_val(const lift_view_t *v, int64_t i) { const rb3_liftpt_t *p = lv_pt(v, i); return v->inv? p->cpos : p->rpos; }
static inline int64_t lv_vsid(const lift_view_t *v, int64_t i) { const rb3_liftpt_t *p = lv_pt(v, i); return v->inv? p->csid : p->rsid; }

// Two anchors are collinear if their value spacing equals their key spacing (slope
// +1) or its negation (slope -1) within tol, on the same value sequence. Returns the
// slope sign, 0 if not. (Forward view: reference spacing vs assembly spacing.)
// The forward view tests slope +1 first, so two anchors closer than tol/2 always read
// as +1 even in an inverted region (the bracket clamp then bounds the error by the
// anchor gap); kept as is so refmap/chain output does not change. The inverse view
// (extract), where the orientation decides the output strand, sets best_slope and
// takes the slope with the smaller residual instead.
static int lift_collinear(const lift_view_t *v, int64_t x, int64_t y, int64_t tol)
{
	int64_t dc = lv_key(v, y) - lv_key(v, x), dr = lv_val(v, y) - lv_val(v, x);
	if (lv_vsid(v, x) != lv_vsid(v, y)) return 0;
	if (v->best_slope) {
		int64_t eP = llabs(dr - dc), eM = llabs(dr + dc);
		if ((eP < eM? eP : eM) > tol) return 0;
		return eP <= eM? 1 : -1;
	}
	if (llabs(dr - dc) <= tol) return 1;
	if (llabs(dr + dc) <= tol) return -1;
	return 0;
}

// *out_method: 1 = bracketed by a collinear pair, 2 = one-sided (nearer anchor
// confirmed by its neighbour). *out_sign = slope.
static int lift_project_local(const lift_view_t *v, int64_t cpos, int64_t *out_rsid, int64_t *out_rpos,
							  int *out_sign, int *out_method)
{
	int64_t lo = v->lo, hi = v->hi, j, l, r, L = -1, R = -1;
	int s;
	if (hi - lo < 2) return 0;
	l = lo, r = hi; // j = first index with key > cpos
	lv_narrow(v, cpos, &l, &r);
	while (l < r) { int64_t mid = (l + r) >> 1; if (lv_key(v, mid) <= cpos) l = mid + 1; else r = mid; }
	j = l;
	if (j - 1 >= lo && cpos - lv_key(v, j-1) <= lift_local_win) L = j - 1;
	if (j < hi && lv_key(v, j) - cpos <= lift_local_win) R = j;
	if (L >= 0 && R >= 0 && (s = lift_collinear(v, L, R, lift_local_tol)) != 0) { // bracketed by a collinear pair
		int64_t vl = lv_val(v, L), vr = lv_val(v, R);
		int64_t x = vl + s * (cpos - lv_key(v, L)), a = vl < vr? vl : vr, b = vl < vr? vr : vl;
		*out_rsid = lv_vsid(v, L), *out_rpos = x < a? a : x > b? b : x;
		if (out_sign) *out_sign = s;
		if (out_method) *out_method = 1;
		return 1;
	}
	// one-sided: the nearer anchor, confirmed by the next anchor on the same side
	{
		int64_t N = -1, N2 = -1;
		int64_t dL = L >= 0? cpos - lv_key(v, L) : -1, dR = R >= 0? lv_key(v, R) - cpos : -1;
		if (L >= 0 && (R < 0 || dL <= dR)) { N = L; N2 = (j - 2 >= lo && lv_key(v, L) - lv_key(v, j-2) <= lift_local_win)? j - 2 : -1; }
		else if (R >= 0) { N = R; N2 = (j + 1 < hi && lv_key(v, j+1) - lv_key(v, R) <= lift_local_win)? j + 1 : -1; }
		if (N >= 0 && N2 >= 0 && (s = lift_collinear(v, N, N2, lift_local_tol)) != 0) {
			*out_rsid = lv_vsid(v, N), *out_rpos = lv_val(v, N) + s * (cpos - lv_key(v, N));
			if (*out_rpos < 0) *out_rpos = 0;
			if (out_sign) *out_sign = s;
			if (out_method) *out_method = 2;
			return 1;
		}
	}
	return 0;
}

// Optional ROBUST local projection (lift_chain_nb > 0; replaces lift_project_local on the
// forward view). lift_project_local trusts the two anchors immediately flanking the hit. At
// s200 a stray anchor (a B73-unique k-mer whose assembly copy is a TE/paralog elsewhere) sits
// next to most hits in divergent sequence, so the flanking pair is "not collinear" and the
// hit falls through to the 500kb median, which lands 10-100kb off (in-panel Ki3 0.1x: 24% of
// per-assembly projections, only 4% of them within 2kb of the truth). Here an anchor is kept
// only if it is collinear with one of its next nb anchors (real alignment chains come in runs
// of anchors, strays are singletons); the dominant (value sequence, strand) among the kept
// anchors wins; the hit is interpolated between the nearest kept anchors on each side when
// they agree, else extrapolated from the nearer one and clamped between the two. Kept anchors
// whose diagonal is more than max_mad from the dominant set's median diagonal are ignored too
// (chained strays: a TE copy elsewhere on the same chromosome also yields runs of collinear
// anchors). Windows: 5*local_win, then win; failing both, the wide median below runs unchanged.
static int32_t lift_chain_nb = 0, lift_chain_interp = 0;

void rb3_lift_set_chain(int32_t nb, int interp)
{
	lift_chain_nb = nb, lift_chain_interp = interp;
}

static int lift_project_chain_win(const lift_view_t *v, void *km, int64_t cpos, int64_t W, int64_t D,
								  int64_t *out_rsid, int64_t *out_rpos, int *out_sign)
{
	int64_t lo = v->lo, hi = v->hi, a, b, n, i, k, l, r, best_key = -1, best_n = 0;
	int8_t *sg;
	int64_t vals_stk[256], cnts_stk[256], *vals = vals_stk, *cnts = cnts_stk;
	int nv = 0, mv = 256, u;
	l = lo, r = hi; lv_narrow(v, cpos - W, &l, &r); while (l < r) { int64_t m = (l + r) >> 1; if (lv_key(v, m) < cpos - W) l = m + 1; else r = m; } a = l;
	l = a, r = hi; lv_narrow(v, cpos + W, &l, &r); while (l < r) { int64_t m = (l + r) >> 1; if (lv_key(v, m) <= cpos + W) l = m + 1; else r = m; } b = l;
	n = b - a;
	if (n < 2) return 0;
	sg = Kcalloc(km, int8_t, n);
	for (i = 0; i < n; ++i)
		for (k = 1; k <= lift_chain_nb && i + k < n; ++k) {
			int s = lift_collinear(v, a + i, a + i + k, lift_local_tol);
			if (s == 0) continue;
			if (sg[i] == 0) sg[i] = s;
			if (sg[i + k] == 0) sg[i + k] = s;
		}
	for (i = 0; i < n; ++i) { // tally (value sequence, strand) over kept anchors
		int64_t key, f = -1;
		if (sg[i] == 0) continue;
		key = lv_vsid(v, a + i) * 2 + (sg[i] > 0);
		for (u = 0; u < nv; ++u) if (vals[u] == key) { f = u; break; }
		if (f < 0) {
			if (nv == mv) {
				int nmv = mv << 1;
				int64_t *nvp = Kmalloc(km, int64_t, nmv), *ncp = Kmalloc(km, int64_t, nmv);
				memcpy(nvp, vals, (size_t)nv * sizeof(int64_t));
				memcpy(ncp, cnts, (size_t)nv * sizeof(int64_t));
				if (vals != vals_stk) { kfree(km, vals); kfree(km, cnts); }
				vals = nvp, cnts = ncp, mv = nmv;
			}
			vals[nv] = key, cnts[nv++] = 1;
		}
		else ++cnts[f];
	}
	for (u = 0; u < nv; ++u) if (cnts[u] > best_n) best_n = cnts[u], best_key = vals[u];
	if (vals != vals_stk) { kfree(km, vals); kfree(km, cnts); }
	if (best_n < 2) { kfree(km, sg); return 0; }
	{
		int64_t L = -1, R = -1;
		int s = (best_key & 1)? 1 : -1;
		int64_t *dg = Kmalloc(km, int64_t, best_n), nd = 0, med;
		for (i = 0; i < n; ++i) // median diagonal of the dominant chain set: excludes chained TE/paralog strays
			if (sg[i] != 0 && lv_vsid(v, a + i) * 2 + (sg[i] > 0) == best_key)
				dg[nd++] = lv_val(v, a + i) - s * lv_key(v, a + i);
		med = i64_kth(dg, nd, nd >> 1);
		kfree(km, dg);
		for (i = 0; i < n; ++i) {
			int64_t x = a + i;
			if (sg[i] == 0 || lv_vsid(v, x) * 2 + (sg[i] > 0) != best_key) continue;
			if (llabs(lv_val(v, x) - s * lv_key(v, x) - med) > D) continue;
			if (lv_key(v, x) <= cpos) L = x;
			else { R = x; break; }
		}
		kfree(km, sg);
		if (L < 0 && R < 0) return 0;
		*out_rsid = best_key >> 1;
		if (out_sign) *out_sign = s;
		if (L >= 0 && R >= 0) {
			int64_t kL = lv_key(v, L), kR = lv_key(v, R), rL = lv_val(v, L), rR = lv_val(v, R);
			int64_t dL = cpos - kL, dR = kR - cpos;
			int64_t vL = rL + s * dL, vR = rR - s * dR, val, x0, x1;
			x0 = rL < rR? rL : rR, x1 = rL < rR? rR : rL;
			if (llabs(vL - vR) <= lift_local_tol || lift_chain_interp) val = rL + (int64_t)((double)(rR - rL) * dL / (dL + dR > 0? dL + dR : 1) + .5);
			else val = dL <= dR? vL : vR;
			*out_rpos = val < x0? x0 : val > x1? x1 : val;
		} else {
			int64_t N = L >= 0? L : R;
			*out_rpos = lv_val(v, N) + s * (cpos - lv_key(v, N));
			if (*out_rpos < 0) *out_rpos = 0;
		}
		return 1;
	}
}

static int lift_project_chain(const lift_view_t *v, void *km, int64_t cpos, int64_t win, int64_t max_mad,
							  int64_t *out_rsid, int64_t *out_rpos, int *out_sign, int *out_method)
{
	int64_t W[2]; int t;
	W[0] = 5 * lift_local_win, W[1] = win;
	for (t = 0; t < 2; ++t) {
		if (t > 0 && W[t] <= W[t-1]) continue;
		if (lift_project_chain_win(v, km, cpos, W[t], max_mad, out_rsid, out_rpos, out_sign)) {
			if (out_method) *out_method = 1;
			return 1;
		}
	}
	return 0;
}

// Core projector. Finds the value coordinate for a key position by fitting a
// colinear model to nearby shared anchors. When `allow_bp` and the locus is NOT
// colinear (an insertion/PAV sits between the flanking anchors -> large MAD), it
// falls back to the nearest anchor = the closest BREAKPOINT and sets *out_mode=1; a
// colinear projection sets *out_mode=0. Returns 0 when there is no confident
// projection nearby at all. win/max_mad in bp, min_support min anchors.
// *out_sign (may be NULL) = slope of the fit (0 for a breakpoint); *out_method (may
// be NULL) = 1/2 local (see lift_project_local), 3 wide-window median, 4 breakpoint.
static int lift_project_core(const lift_view_t *v, void *km, int64_t cpos,
							 int64_t win, int64_t max_mad, int32_t min_support, int allow_bp,
							 int64_t *out_rsid, int64_t *out_rpos, int *out_mode, int *out_sign, int *out_method)
{
	int64_t lo = v->lo, hi = v->hi;
	int64_t a, b, i, n, cnt, best_rsid, best_n, sign;
	int64_t *resP, *resM, madP, madM, med;
	rb3_lift_last_path = 0;
	if (lift_local_win > 0 && (!v->inv && lift_chain_nb > 0? lift_project_chain(v, km, cpos, win, max_mad, out_rsid, out_rpos, out_sign, out_method)
	                                                        : lift_project_local(v, cpos, out_rsid, out_rpos, out_sign, out_method))) {
		rb3_lift_last_path = 1;
		if (out_mode) *out_mode = 0;
		return 1;
	}
	if (hi - lo < min_support) return 0;
	// binary search the window [cpos-win, cpos+win] within [lo,hi)
	{
		int64_t l = lo, r = hi; // first index with key >= target-win
		int64_t t = cpos - win;
		lv_narrow(v, t, &l, &r);
		while (l < r) { int64_t mid = (l + r) >> 1; if (lv_key(v, mid) < t) l = mid + 1; else r = mid; }
		a = l;
		l = a, r = hi; t = cpos + win;
		lv_narrow(v, t, &l, &r);
		while (l < r) { int64_t mid = (l + r) >> 1; if (lv_key(v, mid) <= t) l = mid + 1; else r = mid; }
		b = l;
	}
	n = b - a;
	if (n < min_support) return 0;
	// majority value sequence in the window. O(n) via a small first-seen tally
	// (a window touches only a handful of sids); tie-break = earliest first
	// occurrence, identical to the previous O(n^2) scan so refmap output is unchanged.
	best_rsid = -1, best_n = 0;
	{
		int64_t vals_stk[256], cnts_stk[256], *vals = vals_stk, *cnts = cnts_stk;
		int nv = 0, mv = 256, u;
		for (i = a; i < b; ++i) {
			int64_t rs = lv_vsid(v, i), f = -1;
			for (u = 0; u < nv; ++u) if (vals[u] == rs) { f = u; break; }
			if (f < 0) {
				if (nv == mv) {
					int nmv = mv << 1;
					int64_t *nvp = Kmalloc(km, int64_t, nmv), *ncp = Kmalloc(km, int64_t, nmv);
					memcpy(nvp, vals, (size_t)nv * sizeof(int64_t));
					memcpy(ncp, cnts, (size_t)nv * sizeof(int64_t));
					if (vals != vals_stk) { kfree(km, vals); kfree(km, cnts); }
					vals = nvp, cnts = ncp, mv = nmv;
				}
				vals[nv] = rs, cnts[nv++] = 1;
			}
			else ++cnts[f];
		}
		for (u = 0; u < nv; ++u) if (cnts[u] > best_n) best_n = cnts[u], best_rsid = vals[u];
		if (vals != vals_stk) { kfree(km, vals); kfree(km, cnts); }
	}
	(void)cnt;
	if (best_n < min_support) return 0;
	// residuals for slope +1 (val-key) and -1 (val+key) over majority-sid points
	resP = Kmalloc(km, int64_t, best_n);
	resM = Kmalloc(km, int64_t, best_n);
	n = 0;
	for (i = a; i < b; ++i)
		if (lv_vsid(v, i) == best_rsid) {
			resP[n] = lv_val(v, i) - lv_key(v, i);
			resM[n] = lv_val(v, i) + lv_key(v, i);
			++n;
		}
	{
		int64_t *cpP = Kmalloc(km, int64_t, n), *cpM = Kmalloc(km, int64_t, n);
		int64_t mP, mM;
		memcpy(cpP, resP, n * 8); memcpy(cpM, resM, n * 8);
		mP = i64_median(cpP, n); mM = i64_median(cpM, n);
		for (i = 0; i < n; ++i) { cpP[i] = llabs(resP[i] - mP); cpM[i] = llabs(resM[i] - mM); }
		madP = i64_median(cpP, n); madM = i64_median(cpM, n);
		kfree(km, cpP); kfree(km, cpM);
		if (madP <= madM) sign = 1, med = mP;
		else sign = -1, med = mM;
		if ((madP <= madM? madP : madM) > max_mad) { // not colinear: an insertion between flanks
			kfree(km, resP); kfree(km, resM);
			if (!allow_bp) return 0;
			{ // breakpoint: nearest anchor (by key distance) on the majority sid
				int64_t best_d = -1, bp = -1;
				for (i = a; i < b; ++i) if (lv_vsid(v, i) == best_rsid) {
					int64_t d = llabs(lv_key(v, i) - cpos);
					if (best_d < 0 || d < best_d) best_d = d, bp = lv_val(v, i);
				}
				if (bp < 0) return 0;
				*out_rsid = best_rsid, *out_rpos = bp;
				rb3_lift_last_path = 3;
				if (out_mode) *out_mode = 1;
				if (out_sign) *out_sign = 0;
				if (out_method) *out_method = 4;
				return 1;
			}
		}
	}
	rb3_lift_last_path = 2;
	*out_rsid = best_rsid;
	*out_rpos = sign * cpos + med;
	if (*out_rpos < 0) *out_rpos = 0;   // extrapolation past a chromosome start -> clamp
	if (out_mode) *out_mode = 0;
	if (out_sign) *out_sign = (int)sign;
	if (out_method) *out_method = 3;
	kfree(km, resP); kfree(km, resM);
	return 1;
}

static inline void lift_view_fwd(lift_view_t *v, const rb3_lift_t *lf, int32_t csid)
{
	v->pt = lf->pt, v->perm = 0, v->lo = lf->off[csid], v->hi = lf->off[csid + 1], v->inv = 0, v->best_slope = 0;
	v->n_bk = lf->bk? lf->bk_off[csid + 1] - lf->bk_off[csid] - 1 : 0, v->bk = v->n_bk > 0? lf->bk + lf->bk_off[csid] : 0;
}

// Project a assembly hit (csid, cpos) to a reference coordinate. Returns 1 and sets
// *out_rsid,*out_rpos on success; returns 0 (NULL slot) when not confidently
// collinear. win/max_mad in bp, min_support minimum anchors in window.
int rb3_lift_project(const rb3_lift_t *lf, void *km, int32_t csid, int64_t cpos,
					 int64_t win, int64_t max_mad, int32_t min_support,
					 int64_t *out_rsid, int64_t *out_rpos)
{
	lift_view_t v;
	lift_view_fwd(&v, lf, csid);
	return lift_project_core(&v, km, cpos, win, max_mad, min_support, 0, out_rsid, out_rpos, 0, 0, 0);
}

// Like rb3_lift_project, but when the locus is NOT colinear (a PAV/insertion between
// the flanking anchors) it returns the nearest reference anchor = the closest
// reference breakpoint, with *out_mode=1 (colinear projection sets *out_mode=0). Used
// by `chain` to place assembly-only (PAV) reads at the flanking reference breakpoint.
int rb3_lift_project_bp(const rb3_lift_t *lf, void *km, int32_t csid, int64_t cpos,
						int64_t win, int64_t max_mad, int32_t min_support,
						int64_t *out_rsid, int64_t *out_rpos, int *out_mode)
{
	lift_view_t v;
	lift_view_fwd(&v, lf, csid);
	return lift_project_core(&v, km, cpos, win, max_mad, min_support, 1, out_rsid, out_rpos, out_mode, 0, 0);
}

/* ---- reference-position index (nearest-anchor queries) ----------------- */

// rb3_lift_t.pt[] is sorted by (csid,cpos) -- fine for the carrier-side projection
// in lift_project_core, but useless for "nearest anchor to reference position X for
// founder G", which is what a per-founder read-sharing/distance feature needs. This
// builds a second index over the SAME points: perm[] is a permutation of point
// indices into lf->pt, bucketed by (gamete,rsid) and sorted by rpos within each
// bucket, via a two-pass counting sort (same off[]-then-place idiom as
// lift_builder_finalize's own (csid)-keyed off[] above) followed by one qsort per
// bucket. off[] has n_gamete*n_seq+1 entries; most (gamete,rsid) combinations are
// empty (a founder only ever has anchors on its own chromosomes) but at real panel
// sizes (~25 gametes x ~24000 sequences) that's a few MB, not worth compacting.
struct rb3_lift_ridx_s {
	int32_t n_gamete;
	int64_t n_seq;   // == lf->n_seq; also the per-gamete bucket count (indexed by rsid)
	int64_t *off;    // off[g*n_seq+rsid]..off[g*n_seq+rsid+1] = range in perm[]
	int32_t *perm;   // n_pt entries: index into lf->pt, bucketed by (g,rsid), sorted by rpos
	const rb3_lift_t *lf; // NOT owned; caller must keep lf alive at least as long as this index
};

static const rb3_liftpt_t *ridx_sort_pt; // ridx_perm_cmp: the points of the lift being indexed (set before the sorts, read-only during them)

static int ridx_perm_cmp(const void *a, const void *b)
{
	int64_t xa = ridx_sort_pt[*(const int32_t*)a].rpos;
	int64_t xb = ridx_sort_pt[*(const int32_t*)b].rpos;
	return xa < xb? -1 : xa > xb? 1 : 0;
}

typedef struct { const rb3_lift_ridx_t *ridx; const int64_t *bk; } ridx_sort_t;

static void ridx_sort_worker(void *data, long i, int tid) // one bucket's slice of perm[], as in the serial loop
{
	const ridx_sort_t *d = (const ridx_sort_t*)data;
	int64_t lo = d->ridx->off[d->bk[i]], hi = d->ridx->off[d->bk[i] + 1];
	(void)tid;
	qsort(d->ridx->perm + lo, hi - lo, sizeof(int32_t), ridx_perm_cmp);
}

rb3_lift_ridx_t *rb3_lift_ridx_build(const rb3_lift_t *lf, const int32_t *sid2g, int32_t n_gamete)
{
	return rb3_lift_ridx_build_mt(lf, sid2g, n_gamete, 1);
}

// n_threads: the per-bucket sorts run in parallel (each bucket sorted by one qsort call, so the result
// does not depend on n_threads)
rb3_lift_ridx_t *rb3_lift_ridx_build_mt(const rb3_lift_t *lf, const int32_t *sid2g, int32_t n_gamete, int n_threads)
{
	rb3_lift_ridx_t *ridx;
	int64_t i, n_buckets, *cursor;
	if (lf == 0 || sid2g == 0 || n_gamete <= 0) return 0;
	ridx = RB3_CALLOC(rb3_lift_ridx_t, 1);
	ridx->n_gamete = n_gamete;
	ridx->n_seq = lf->n_seq;
	ridx->lf = lf;
	n_buckets = (int64_t)n_gamete * lf->n_seq;
	ridx->off = RB3_CALLOC(int64_t, n_buckets + 1);
	ridx->perm = RB3_MALLOC(int32_t, lf->n_pt > 0? lf->n_pt : 1);
	for (i = 0; i < lf->n_pt; ++i) { // pass 1: bucket sizes -> off[key+1]
		int32_t g = sid2g[lf->pt[i].csid];
		int64_t key = (int64_t)g * lf->n_seq + lf->pt[i].rsid;
		ridx->off[key + 1]++;
	}
	for (i = 0; i < n_buckets; ++i) ridx->off[i+1] += ridx->off[i]; // prefix sum
	cursor = RB3_MALLOC(int64_t, n_buckets);
	memcpy(cursor, ridx->off, n_buckets * sizeof(int64_t));
	for (i = 0; i < lf->n_pt; ++i) { // pass 2: place into perm[] via the cursor
		int32_t g = sid2g[lf->pt[i].csid];
		int64_t key = (int64_t)g * lf->n_seq + lf->pt[i].rsid;
		ridx->perm[cursor[key]++] = (int32_t)i;
	}
	free(cursor);
	ridx_sort_pt = lf->pt; // pass 3: sort each bucket's slice of perm[] by rpos
	if (n_threads <= 1) {
		for (i = 0; i < n_buckets; ++i) {
			int64_t lo = ridx->off[i], hi = ridx->off[i+1];
			if (hi - lo > 1) qsort(ridx->perm + lo, hi - lo, sizeof(int32_t), ridx_perm_cmp);
		}
	} else {
		ridx_sort_t d;
		int64_t *bk, n_bk = 0;
		for (i = 0; i < n_buckets; ++i) if (ridx->off[i+1] - ridx->off[i] > 1) ++n_bk;
		bk = RB3_MALLOC(int64_t, n_bk > 0? n_bk : 1);
		for (i = 0, n_bk = 0; i < n_buckets; ++i) if (ridx->off[i+1] - ridx->off[i] > 1) bk[n_bk++] = i;
		d.ridx = ridx, d.bk = bk;
		kt_for(n_threads, ridx_sort_worker, &d, n_bk);
		free(bk);
	}
	return ridx;
}

void rb3_lift_ridx_destroy(rb3_lift_ridx_t *ridx)
{
	if (ridx == 0) return;
	free(ridx->off); free(ridx->perm); free(ridx);
}

// rb3_lift_nearest_ref() for a run of calls with the same (gamete, rsid) and non-decreasing rpos: *hint
// (-1 to start) keeps the index found last; every point before it lies before rpos, so the search starts
// there and gallops. The same distance as rb3_lift_nearest_ref().
int64_t rb3_lift_nearest_ref_hint(const rb3_lift_ridx_t *ridx, int32_t gamete, int64_t rsid, int64_t rpos, int64_t *hint)
{
	int64_t key, lo, hi, l, r, b, step, best = -1;
	if (ridx == 0 || gamete < 0 || gamete >= ridx->n_gamete || rsid < 0 || rsid >= ridx->n_seq) return -1;
	key = (int64_t)gamete * ridx->n_seq + rsid;
	lo = ridx->off[key], hi = ridx->off[key + 1];
	if (hi <= lo) return -1;
	l = *hint >= lo && *hint <= hi? *hint : lo; // every index before l has rpos < the target
	for (b = l, step = 1; b < hi && ridx->lf->pt[ridx->perm[b]].rpos < rpos; b += step, step <<= 1)
		l = b + 1;
	r = b < hi? b : hi; // the first index with rpos >= the target is in [l, r]
	while (l < r) {
		int64_t mid = (l + r) >> 1;
		if (ridx->lf->pt[ridx->perm[mid]].rpos < rpos) l = mid + 1; else r = mid;
	}
	*hint = l;
	if (l < hi) best = ridx->lf->pt[ridx->perm[l]].rpos - rpos;
	if (l > lo) {
		int64_t d = rpos - ridx->lf->pt[ridx->perm[l-1]].rpos;
		if (best < 0 || d < best) best = d;
	}
	return best;
}

int64_t rb3_lift_nearest_ref(const rb3_lift_ridx_t *ridx, int32_t gamete, int64_t rsid, int64_t rpos)
{
	int64_t key, lo, hi, l, r, best = -1;
	if (ridx == 0 || gamete < 0 || gamete >= ridx->n_gamete || rsid < 0 || rsid >= ridx->n_seq) return -1;
	key = (int64_t)gamete * ridx->n_seq + rsid;
	lo = ridx->off[key], hi = ridx->off[key + 1];
	if (hi <= lo) return -1; // this gamete has no anchor at all on this reference sequence
	l = lo, r = hi; // first index with pt[perm[idx]].rpos >= rpos
	while (l < r) {
		int64_t mid = (l + r) >> 1;
		if (ridx->lf->pt[ridx->perm[mid]].rpos < rpos) l = mid + 1; else r = mid;
	}
	if (l < hi) best = ridx->lf->pt[ridx->perm[l]].rpos - rpos;       // nearest anchor at/after rpos
	if (l > lo) {                                                     // nearest anchor before rpos
		int64_t d = rpos - ridx->lf->pt[ridx->perm[l-1]].rpos;
		if (best < 0 || d < best) best = d;
	}
	return best;
}

// Inverse projection, reference -> assembly: the forward projector run over the
// (gamete, rsid) bucket of the reference-position index, i.e. with the roles of the
// two coordinates swapped. Honours rb3_lift_set_local() exactly as refmap does.
// A liftover point pairs the LEFTMOST base of the anchor k-mer on each side, which on
// an inverted (slope -1) locus pairs reference base r with assembly base c+k-1, not c;
// that k-1 is added back so a projected base lands on its own homologous base.
int rb3_lift_project_inv(const rb3_lift_ridx_t *ridx, void *km, int32_t gamete, int64_t rsid, int64_t rpos,
						 int64_t win, int64_t max_mad, int32_t min_support, int32_t anchor_k,
						 int64_t *out_csid, int64_t *out_cpos, int *out_sign, int *out_method)
{
	lift_view_t v;
	int64_t key;
	int sign = 0, ret;
	if (ridx == 0 || gamete < 0 || gamete >= ridx->n_gamete || rsid < 0 || rsid >= ridx->n_seq) return 0;
	key = (int64_t)gamete * ridx->n_seq + rsid;
	v.pt = ridx->lf->pt, v.perm = ridx->perm, v.lo = ridx->off[key], v.hi = ridx->off[key + 1], v.inv = 1, v.best_slope = 1, v.bk = 0, v.n_bk = 0;
	ret = lift_project_core(&v, km, rpos, win, max_mad, min_support, 0, out_csid, out_cpos, 0, &sign, out_method);
	if (ret && sign < 0 && anchor_k > 1) *out_cpos += anchor_k - 1;
	if (out_sign) *out_sign = sign;
	return ret;
}

int8_t rb3_lift_ternary_state(int in_gameteset, int64_t dist, int64_t thresh)
{
	if (in_gameteset) return 1;
	if (dist >= 0 && dist <= thresh) return 0;
	return -1;
}

static int lift_strp_cmp(const void *a, const void *b)
{
	return strcmp(*(char *const*)a, *(char *const*)b);
}

static int64_t lift_count_taxa(const rb3_sid_t *sid)
{
	int64_t j, n_s = sid->n_seq, n_taxa = 0;
	char **pre;
	if (n_s <= 0) return 0;
	pre = RB3_MALLOC(char*, n_s);
	for (j = 0; j < n_s; ++j) {
		const char *nm = sid->name[j], *us = strchr(nm, '_');
		int32_t pl = us? (int32_t)(us - nm) : (int32_t)strlen(nm);
		pre[j] = RB3_MALLOC(char, pl + 1);
		memcpy(pre[j], nm, pl);
		pre[j][pl] = 0;
	}
	qsort(pre, (size_t)n_s, sizeof(char*), lift_strp_cmp);
	for (j = 0; j < n_s; ++j)
		if (j == 0 || strcmp(pre[j], pre[j - 1]) != 0) ++n_taxa;
	for (j = 0; j < n_s; ++j) free(pre[j]);
	free(pre);
	return n_taxa;
}

/* ---- the `lift` subcommand (build + dump) ------------------------------ */

int main_lift(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int32_t c, k = 100, stride = 2000, n_threads = 4;
	int64_t max_occ = -1; // -1 = auto (#taxa)
	char *ref_prefix = 0, *out = "-";
	rb3_fmi_t f;
	rb3_lift_t *lf;
	lift_builder_t *bld;
	int64_t j, plen, n_ref = 0, n_taxa = 0;
	uint8_t *is_ref;
	rb3_seqio_t *fp;

	static ko_longopt_t lo[] = { { "ref-prefix", ko_required_argument, 301 }, { 0, 0, 0 } };
	while ((c = ketopt(&o, argc, argv, 1, "k:s:m:o:t:", lo)) >= 0) {
		if (c == 'k') k = atoi(o.arg);
		else if (c == 's') stride = rb3_parse_num(o.arg);
		else if (c == 'm') max_occ = atol(o.arg);
		else if (c == 'o') out = o.arg;
		else if (c == 't') n_threads = atoi(o.arg);
		else if (c == 301) ref_prefix = o.arg;
	}
	if (argc - o.ind < 2 || ref_prefix == 0) {
		fprintf(stderr, "Usage: ropebwt3 lift --ref-prefix=STR [-k %d -s %d -t %d -m auto] <idx.fmd> <ref.fa> [...]\n", k, stride, n_threads);
		fprintf(stderr, "Builds the assembly->reference coordinate liftover (the \"second SSA\") used by\n");
		fprintf(stderr, "`refmap --lift`. Feed the reference genome FASTA(s); anchors are shared k-mers.\n");
		return 1;
	}
	if (rb3_fmi_load_all(&f, argv[o.ind], RB3_LOAD_ALL) < 0) return 1;
	if (f.ssa == 0 || f.sid == 0) { fprintf(stderr, "ERROR: lift needs .ssa and .len.gz\n"); return 1; }

	plen = strlen(ref_prefix);
	is_ref = RB3_CALLOC(uint8_t, f.sid->n_seq);
	for (j = 0; j < f.sid->n_seq; ++j)
		if (strncmp(f.sid->name[j], ref_prefix, plen) == 0) is_ref[j] = 1, ++n_ref;
	if (n_ref == 0) { fprintf(stderr, "ERROR: no sequence starts with '%s'\n", ref_prefix); return 1; }
	if (max_occ < 0) { // auto = number of distinct taxa (name prefixes before '_'), O(N log N)
		n_taxa = lift_count_taxa(f.sid);
		max_occ = n_taxa;
	}
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s] ref sequences: %ld; max_occ: %ld\n", __func__, (long)n_ref, (long)max_occ);

	bld = lift_builder_init(&f, is_ref, k, stride, max_occ, n_threads);
	for (j = o.ind + 1; j < argc; ++j) {
		const char *name; int64_t len; char *s;
		fp = rb3_seq_open(argv[j], 0);
		if (fp == 0) { fprintf(stderr, "ERROR: cannot open '%s'\n", argv[j]); return 1; }
		while ((s = rb3_seq_read1(fp, &len, &name)) != 0) {
			rb3_char2nt6(len, (uint8_t*)s);
			lift_builder_add(bld, len, (uint8_t*)s);
		}
		rb3_seq_close(fp);
	}
	lf = lift_builder_finalize(bld);
	lf->k = k, lf->stride = stride, lf->seq_hash = rb3_sid_hash(f.sid), lf->ref_prefix = rb3_strdup(ref_prefix);
	rb3_lift_dump(lf, out);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s] wrote liftover: %ld points over %ld sequences to %s\n",
				__func__, (long)lf->n_pt, (long)lf->n_seq, out);
	rb3_lift_destroy(lf);
	free(is_ref);
	rb3_fmi_free(&f);
	return 0;
}
