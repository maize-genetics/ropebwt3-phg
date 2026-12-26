/* asmqc.c -- quick assembly-vs-reference QC from a `ropebwt3 lift` liftover map.
 *
 * Motivation: PHGv2 assembly QC (SNPs, indel bp, % of the reference covered) is
 * computed from an AnchorWave gVCF, which takes hours and hundreds of GB per
 * assembly. The liftover map already pairs every unique reference k-mer sampled
 * at a fixed stride with its exact occurrence(s) in each assembly of the index,
 * so the anchor-level picture (where the assembly is collinear with the
 * reference, where it is not, and roughly how diverged it is) can be read off it
 * in seconds -- before any base-level alignment.
 *
 * Method (lift-only mode), for every assembly sequence x reference sequence pair:
 *  1. Sort that pair's liftover points by reference position and chain them in
 *     two stages, both orientations. Stage 1 (blocks): minimap2-style DP with
 *     bounded look-back along a near-constant diagonal (|delta_asm - delta_ref|
 *     <= --block-diag), at least -n anchors per block. Stage 2: join same-strand
 *     blocks in order with a log-scaled gap penalty across gaps up to --max-gap
 *     (3 Mb by default for syntenic chains, to match AnchorWave's multi-Mb
 *     deletions; --max-gap-off for other chromosomes / scaffolds). Two stages keep
 *     a single stray anchor from being pulled across a large gap.
 *  2. Greedily extract chains (best score first, points used once). Chains to the
 *     assembly sequence with the same chromosome suffix as the reference sequence
 *     are syntenic; the orientation carrying more reference bp is "forward", the
 *     other "inverted". Chains to other chromosomes / scaffolds are reported apart.
 *  3. Coverage: union of syntenic chain spans on the reference = mapped bp (the
 *     analogue of PHG percentRefMapped); the rest is gap.
 *  4. Indel lower bound: between consecutive chained anchors, d = delta_asm -
 *     delta_ref > 0 is net inserted bp, < 0 net deleted bp. An interval holding
 *     both an insertion and a deletion only shows the net, so these are floors.
 *  5. Divergence estimate: on "tight" intervals (delta_ref <= --tight-gap and
 *     |d| <= --tight-diag, i.e. plainly collinear sequence), count the reference
 *     stride positions that are anchorable in the panel (some assembly carries
 *     that exact k-mer) but missing from this assembly. With f = present/(present
 *     + missing) the fraction of k-mers carried intact, the per-bp variant-event
 *     rate is estimated as 1 - f^(1/k) (independent-sites approximation; variants
 *     cluster, so this is a relative ranking more than an absolute rate).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <math.h>
#include "rb3priv.h"
#include "io.h"
#include "lift.h"
#include "asmvar.h"
#include <unistd.h>
#include "ketopt.h"
#include "kthread.h"
#define HAVE_KALLOC
#include "ksw2.h"
#include <pthread.h>

static FILE *qc_chain_fp = 0; // --chains output (NULL = off)
static FILE *qc_var_fp = 0;   // --variants output (NULL = off)
static char *qc_gvcf_dir = 0; // --gvcf output directory (NULL = off)
static pthread_mutex_t qc_chain_lock = PTHREAD_MUTEX_INITIALIZER;
static const char *qc_cls_name[] = { "syn", "syn_inv", "other_chr", "scaffold" };

#define QC_SYN_FWD 0
#define QC_SYN_INV 1
#define QC_OTHER   2
#define QC_SCAF    3

/* ---- base-level comparison between chained anchors (asmqc-fa) -----------
 *
 * Between two consecutive anchors of a syntenic chain, the reference segment R and the assembly
 * segment A (reverse-complemented on an inverted chain) are compared with AnchorWave's gap model:
 * match 0, mismatch 4, 2-piece affine gaps min(4+2l, 80+l) (ksw2, converted to an equivalent
 * positive-match scoring, see qa_ksw):
 *   - equal length and <= QA_GAPLESS_MM mismatches: gapless, mismatches = SNPs;
 *   - small and near-diagonal: one global alignment, unless deleting R + inserting A scores better;
 *   - otherwise breakpoints first: extend from both flanking anchors with z-drop (crossing SNPs and
 *     small indels, stopping where similarity collapses), re-align the extended pieces, and treat the
 *     middle between the breakpoints as a clean indel (one side empty), or split it on shared unique
 *     17-/13-mers (or place a short piece by 11-mer diagonal voting) and recurse, or take the better
 *     of alignment vs replacement;
 *   - replacement = AnchorWave's representation of unalignable sequence: R as one deletion, A as one
 *     insertion.
 * SNPs are also tallied by local density (>= 10 / >= 40 other SNPs within +-50 bp).
 */
#define QA_MAX_LEN   200000
#define QA_GAPLESS_MM 0.03
#define QA_SK    17
#define QA_SK2   13     // second seeding pass for diverged segments with no shared unique 17-mer
#define QA_VK    11     // diagonal voting k-mer (repeats allowed) for lopsided / repetitive gaps
#define QA_VBIN  256    // diagonal bin width
#define QA_VPAD  256    // window padding around the voted diagonal
#define QA_VOCC  8      // ignore voting k-mers occurring more often than this in the shorter sequence
#define QA_HIST  4096   // exact indel-size bins 1..QA_HIST-1, last bin = larger

typedef struct qa_var_s { int64_t pos, rlen, alen; uint8_t r, a, type; } qa_var_t;

typedef struct {
	uint8_t *rc; int64_t m_rc;              // reverse-complemented assembly segment (inverted chains)
	uint64_t *ka, *kb; int64_t m_ka, m_kb;  // seeding scratch
	int dump;                               // --variants: collect SNP / replacement records
	struct qa_var_s *v;                     // variant records
	int64_t n_v, m_v;
	// --gvcf: per-reference-base state (NULL = off), indexed by absolute reference position
	uint8_t *gst; int64_t gst_len;
	uint8_t gst_flag;                        // QA_G_MINUS / QA_G_NONDOM of the chain being aligned
	int gst_off;                             // > 0: do not record (ambiguous overlapping-anchor gaps)
	struct qa_gins_s *gi; int64_t n_gi, m_gi; // insertions: assembly bases before a reference position
	// --gvcf assembly coordinates (ASM_Start / ASM_End): 0-based forward-strand assembly position of every aligned
	// reference base (parallel to gst). Sequence lengths are int32_t (rb3_sid_t; asmqc-fa rejects longer
	// sequences), so every position fits 32 bits and the VCF Integer type
	uint32_t *gas;
	// the assembly segment being aligned: oriented index i of ga_base is forward assembly position ga_c0 + ga_dir * i
	const uint8_t *ga_base; int64_t ga_c0; int ga_dir;
	uint8_t *gpool; int64_t n_gp, m_gp;      // their sequences (nt6)
} qa_buf_t;
#define QA_VSNP 0
#define QA_VREP 1
#define QA_VINS 2
#define QA_VDEL 3

/* --gvcf base states (low 3 bits) and chain flags */
#define QA_G_NONE  0   // not aligned: no call
#define QA_G_MATCH 1   // aligned, equal to the reference
#define QA_G_SNP   2   // 2..5: aligned, assembly base A/C/G/T (nt6 code + 1)
#define QA_G_DEL   6   // reference base absent from the assembly (deleted / replaced)
#define QA_G_UNK   7   // aligned to or containing N: no call
#define QA_G_MINUS  0x40 // aligned on the assembly's reverse strand
#define QA_G_NONDOM 0x80 // from a chain against the chromosome's dominant orientation (an inversion)
typedef struct qa_gins_s { // inserted before reference pos
	int64_t pos, off, len;
	int64_t apos; int32_t adir; // forward assembly position of its first base (reference orientation); +1 / -1 for the following ones
	int32_t nc;                 // 1: left-alignment moved it where its bases are not one run next to its anchor (ASM_NONCONTIG)
} qa_gins_t;

static inline int64_t qa_gas_get(const qa_buf_t *b, int64_t pos) { return b->gas? (int64_t)b->gas[pos] : 0; }
static inline void qa_gas_set(qa_buf_t *b, int64_t pos, int64_t a) { if (b->gas) b->gas[pos] = (uint32_t)a; }
static inline int64_t qa_gas_of(const qa_buf_t *b, const uint8_t *ap) { return b->ga_c0 + b->ga_dir * (int64_t)(ap - b->ga_base); }

static inline void qa_gset(qa_buf_t *b, int64_t pos, int64_t len, uint8_t v)
{
	if (b == 0 || b->gst == 0 || b->gst_off > 0 || len <= 0) return;
	if (pos < 0) len += pos, pos = 0;
	if (pos + len > b->gst_len) len = b->gst_len - pos;
	if (len > 0) memset(b->gst + pos, v | b->gst_flag, len);
}

// a run of exact matches: reference pos + i <-> forward assembly position a0 + dir * i
static inline void qa_gset_match(qa_buf_t *b, int64_t pos, int64_t len, int64_t a0, int dir)
{
	int64_t i;
	if (b == 0 || b->gst == 0 || b->gst_off > 0 || len <= 0) return;
	if (pos < 0) len += pos, a0 -= dir * pos, pos = 0;
	if (pos + len > b->gst_len) len = b->gst_len - pos;
	if (len <= 0) return;
	memset(b->gst + pos, QA_G_MATCH | b->gst_flag, len);
	for (i = 0; i < len; ++i) qa_gas_set(b, pos + i, a0 + dir * i);
}

static inline void qa_gset1(qa_buf_t *b, int64_t pos, uint8_t r, const uint8_t *ap) // one aligned column; ap: its assembly base
{
	uint8_t a;
	if (b == 0 || b->gst == 0 || b->gst_off > 0 || pos < 0 || pos >= b->gst_len) return;
	a = *ap;
	b->gst[pos] = (r >= 1 && r <= 4 && a >= 1 && a <= 4? (r == a? QA_G_MATCH : QA_G_SNP + a - 1) : QA_G_UNK) | b->gst_flag;
	qa_gas_set(b, pos, qa_gas_of(b, ap));
}

static void qa_gins(qa_buf_t *b, int64_t pos, const uint8_t *a, int64_t len)
{
	if (b == 0 || b->gst == 0 || b->gst_off > 0 || len <= 0 || a == 0) return;
	if (b->n_gi == b->m_gi) b->m_gi = b->m_gi? b->m_gi * 2 : 1024, b->gi = (qa_gins_t*)realloc(b->gi, b->m_gi * sizeof(qa_gins_t));
	if (b->n_gp + len > b->m_gp) { b->m_gp = (b->n_gp + len) * 2; b->gpool = (uint8_t*)realloc(b->gpool, b->m_gp); }
	b->gi[b->n_gi].apos = qa_gas_of(b, a), b->gi[b->n_gi].adir = b->ga_dir, b->gi[b->n_gi].nc = 0;
	b->gi[b->n_gi].pos = pos, b->gi[b->n_gi].off = b->n_gp, b->gi[b->n_gi].len = len, b->n_gi++;
	memcpy(b->gpool + b->n_gp, a, len); b->n_gp += len;
}

static inline void qa_var_push(qa_var_t **v, int64_t *n, int64_t *m, int64_t pos, int64_t rlen, int64_t alen, uint8_t r, uint8_t a, uint8_t type)
{
	if (*n == *m) *m = *m? *m * 2 : 1024, *v = (qa_var_t*)realloc(*v, *m * sizeof(qa_var_t));
	(*v)[*n].pos = pos, (*v)[*n].rlen = rlen, (*v)[*n].alen = alen, (*v)[*n].r = r, (*v)[*n].a = a, (*v)[*n].type = type;
	++*n;
}

typedef struct {
	int64_t aln, snp, ins_n, ins_bp, ins_max, del_n, del_bp, del_max, rep_n;
	int64_t pen;                           // AnchorWave penalty of everything added (4/SNP, min(4+2l,80+l)/indel)
	int64_t snp_d10, snp_d40;              // SNPs with >= 10 / >= 40 other SNPs within +-50 bp (local mismatch >= ~10% / ~40%)
	int64_t *hist;                          // [2*QA_HIST]: insertion sizes, then deletion sizes
} qa_stat_t;

static void qa_buf_free(qa_buf_t *b)
{
	free(b->rc); free(b->ka); free(b->kb); free(b->v);
	free(b->gi); free(b->gpool); // gst is owned by the caller
	memset(b, 0, sizeof(*b));
}

// pos: reference position (0-based); aseq: the inserted assembly bases (insertions, for --gvcf; may be NULL)
static inline void qa_event(qa_stat_t *st, int64_t len, int is_del, qa_buf_t *b, int64_t pos, const uint8_t *aseq)
{
	if (len > 0 && b) { if (is_del) qa_gset(b, pos, len, QA_G_DEL); else qa_gins(b, pos, aseq, len); }
	if (len > 0 && b && b->dump) qa_var_push(&b->v, &b->n_v, &b->m_v, pos, is_del? len : 0, is_del? 0 : len, 0, 0, is_del? QA_VDEL : QA_VINS);
	int64_t bin = len < QA_HIST? len : QA_HIST - 1;
	if (len <= 0) return;
	st->pen += (4 + 2 * len < 80 + len)? 4 + 2 * len : 80 + len;
	if (st->hist == 0) st->hist = (int64_t*)calloc(2 * QA_HIST, sizeof(int64_t));
	st->hist[is_del * QA_HIST + bin]++;
	if (is_del) { st->del_n++, st->del_bp += len; if (len > st->del_max) st->del_max = len; }
	else { st->ins_n++, st->ins_bp += len; if (len > st->ins_max) st->ins_max = len; }
}

static void qa_replace(qa_stat_t *st, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, int64_t r0, int why)
{
	if (b->dump) qa_var_push(&b->v, &b->n_v, &b->m_v, r0, lr, la, (uint8_t)why, 0, QA_VREP);
	qa_gset(b, r0, lr, QA_G_DEL);
	qa_gins(b, r0, A, la);
	if (lr > 0) qa_event(st, lr, 1, 0, r0, 0); // the REP record already describes it
	if (la > 0) qa_event(st, la, 0, 0, r0, 0);
	if (lr > 0 && la > 0) st->rep_n++;
}

static inline int qa_acgt(uint8_t c) { return c >= 1 && c <= 4; }


/* AnchorWave's gap model: match 0, mismatch 4, 2-piece affine gaps min(4+2l, 80+l) (WFA penalties in
 * AnchorWave proali), here with ksw2's banded global alignment. ksw2 needs a positive match score
 * (with match 0 its SIMD scores go wrong), so the penalties are converted exactly: with match +a,
 * mismatch -(x-a), gap extend -(e-a/2) and the same opens, score = a(lr+la)/2 - penalty for every
 * alignment, so both rank alignments identically. a = 2: +2 / -2 / open 4 ext 1 / open 80 ext 0. */
#define QA_KSW_A     2
#define QA_KSW_MIS   4
#define QA_KSW_GO1   4
#define QA_KSW_GE1   2
#define QA_KSW_GO2   80
#define QA_KSW_GE2   1
#define QA_KSW_W     200            // band beyond the length difference
#define QA_KSW_CELLS 400000000LL    // (lr + la) x band cap per alignment (~bytes of traceback)

// local SNP-density classes of the SNPs of one alignment (positions ascending)
static void qa_snp_classes(const int64_t *p, int64_t n, qa_stat_t *st)
{
	int64_t i, lo = 0, hi = 0;
	for (i = 0; i < n; ++i) {
		while (p[lo] < p[i] - 50) ++lo;
		while (hi < n && p[hi] <= p[i] + 50) ++hi;
		if (hi - lo - 1 >= 10) st->snp_d10++;
		if (hi - lo - 1 >= 40) st->snp_d40++;
	}
}

/* Global 2-piece affine alignment of R[0,lr) (target) vs A[0,la) (query). Returns 1 and adds SNPs,
 * indels and aligned bp to st; -1 when the band would be too large; 0 (nothing added) when check_rep
 * is set and deleting R + inserting A scores better under the same model -- the band cannot represent
 * that path itself, AnchorWave's unbanded WFA can. */
static inline int64_t qa_gapcost(int64_t l)
{
	int64_t c1 = QA_KSW_GO1 + QA_KSW_GE1 * l, c2 = QA_KSW_GO2 + QA_KSW_GE2 * l;
	return l <= 0? 0 : c1 < c2? c1 : c2;
}

static void qa_replace_r(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, qa_stat_t *st, int64_t r0, int why);
static void qa_stat_add(qa_stat_t *d, const qa_stat_t *x);
static int qa_ksw(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, qa_stat_t *st, int64_t r0, int check_rep)
{
#define QA_KSW_B (QA_KSW_MIS - QA_KSW_A)
	static const int8_t mat[25] = { QA_KSW_A,-QA_KSW_B,-QA_KSW_B,-QA_KSW_B,-1, -QA_KSW_B,QA_KSW_A,-QA_KSW_B,-QA_KSW_B,-1,
		-QA_KSW_B,-QA_KSW_B,QA_KSW_A,-QA_KSW_B,-1, -QA_KSW_B,-QA_KSW_B,-QA_KSW_B,QA_KSW_A,-1, -1,-1,-1,-1,-1 };
	int64_t w = (lr > la? lr - la : la - lr) + QA_KSW_W, i, j, k, n_snp = 0;
	uint8_t *t, *qs;
	int64_t *sp;
	ksw_extz_t ez;
	if (lr > INT32_MAX / 4 || la > INT32_MAX / 4 || (lr + la) * (2 * w + 1) > QA_KSW_CELLS) return -1;
	t = (uint8_t*)malloc(lr + la + 2), qs = t + lr + 1;
	for (i = 0; i < lr; ++i) t[i] = qa_acgt(R[i])? R[i] - 1 : 4;
	for (i = 0; i < la; ++i) qs[i] = qa_acgt(A[i])? A[i] - 1 : 4;
	memset(&ez, 0, sizeof(ez));
	ksw_extd2_sse(0, (int)la, qs, (int)lr, t, 5, mat, QA_KSW_GO1, QA_KSW_GE1 - QA_KSW_A / 2, QA_KSW_GO2, QA_KSW_GE2 - QA_KSW_A / 2,
				  (int)w, -1, 0, 0, &ez);
	// back in AnchorWave units: penalty = a(lr+la)/2 - score
	if (check_rep && (ez.score <= KSW_NEG_INF / 2 || (QA_KSW_A / 2) * (lr + la) - ez.score > qa_gapcost(lr) + qa_gapcost(la))) {
		// AnchorWave's own scoring prefers deleting R and inserting A over this alignment
		kfree(0, ez.cigar); free(t);
		return 0;
	}
	sp = (int64_t*)malloc((lr < la? lr : la) * sizeof(int64_t) + 8);
	for (k = 0, i = j = 0; k < ez.n_cigar; ++k) {
		int op = ez.cigar[k] & 0xf, len = ez.cigar[k] >> 4, z;
		if (op == 0) { // M: target i, query j
			for (z = 0; z < len; ++z, ++i, ++j) {
				if (b->gst) qa_gset1(b, r0 + i, R[i], A + j);
				if (t[i] != qs[j] && t[i] < 4 && qs[j] < 4) {
					sp[n_snp++] = r0 + i;
					if (b->dump) qa_var_push(&b->v, &b->n_v, &b->m_v, r0 + i, 1, 1, R[i], A[j], QA_VSNP);
				}
			}
			st->aln += len;
		} else if (op == 1) { qa_event(st, len, 0, b, r0 + i, A + j); j += len; } // I: assembly has extra bases
		else if (op == 2) { qa_event(st, len, 1, b, r0 + i, 0); i += len; }      // D: reference bases missing
	}
	st->snp += n_snp, st->pen += 4 * n_snp;
	qa_snp_classes(sp, n_snp, st);
	kfree(0, ez.cigar);
	free(sp); free(t);
	return 1;
}

static int qa_cmp_u64(const void *a, const void *b)
{
	uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b;
	return x < y? -1 : x > y? 1 : 0;
}

#if QA_SK > 17 || QA_SK2 > 17 || QA_VK > 17
#error "QA_SK / QA_SK2 / QA_VK k-mers are packed as (code << 30 | pos): k must be <= 17"
#endif

// k-mers occurring exactly once in s[0,l): packed (code << 30 | pos), sorted by code; returns count
static int64_t qa_uniq_kmers(const uint8_t *s, int64_t l, int32_t sk, uint64_t **buf, int64_t *m)
{
	int64_t i, n = 0, w = 0, len = 0;
	uint64_t code = 0, mask = (1ULL << (2 * sk)) - 1;
	if (l < sk) return 0;
	if (l > *m) *m = l, *buf = (uint64_t*)realloc(*buf, l * sizeof(uint64_t));
	for (i = 0; i < l; ++i) {
		if (!qa_acgt(s[i])) { len = 0, code = 0; continue; }
		code = (code << 2 | (uint64_t)(s[i] - 1)) & mask;
		if (++len >= sk) (*buf)[n++] = code << 30 | (uint64_t)(i - sk + 1);
	}
	qsort(*buf, n, sizeof(uint64_t), qa_cmp_u64);
	for (i = 0; i < n; ) { // keep codes that occur once
		int64_t j = i + 1;
		while (j < n && (*buf)[j] >> 30 == (*buf)[i] >> 30) ++j;
		if (j - i == 1) (*buf)[w++] = (*buf)[i];
		i = j;
	}
	return w;
}

static void qa_align(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, int depth, qa_buf_t *b, qa_stat_t *st, int64_t r0);

/* Seeds for a gap the way an FM-index / minimap2 sees it: every shared QA_CK-mer, repeats included
 * (capped at QA_COCC copies per side), chained by dynamic programming (gain = newly matched bases,
 * gap cost 0.01*k*|d| + 0.5*log2|d|) -- unique-k-mer seeding finds nothing in TE-rich gaps where
 * every k-mer repeats. Returns the best chain's anchors, ascending in both coordinates. */
static int QA_CK = 19, QA_COCC = 32; // tunable for experiments (env QA_CK / QA_COCC / QA_CMIN)
static double QA_CMIN = 0.0;          // minimum chain score as a fraction of the shorter side
static int qa_chain_on = 0, qa_rescue_on = 0, qa_soft = 0; // env QA_CHAIN / QA_RESCUE / QA_SOFT

// experimental re-alignment of replacements (env QA_REALN*; see qa_replace_r)
typedef struct { int on, dry, force, win; double ratio, minid, bf; int64_t maxlen, b0, cells; FILE *log; } qa_realn_opt_t;
static qa_realn_opt_t qa_ro = { 0, 0, 0, 0, 0.5, 0.0, 0.1, 100000, 500, 2000000000LL, 0 };
// --homology (env QA_HOMO / QA_HOMO_LEN / QA_HOMO_ID / QA_HOMO_K / QA_HOMO_OCC; the options override the env)
static int qa_homo_on = 0, qa_homo_k = 15, qa_homo_occ = 32;
static int64_t qa_homo_len = 300;
static double qa_homo_id = 0.85;
static int qa_nosplitrep = 0;          // env QA_NOSPLITREP
static int64_t qa_gapglobal = 0;       // env QA_GAPGLOBAL
static const char *qa_only = 0;        // env QA_ONLY: align only this reference chromosome
static FILE *qa_dump_fp = 0;           // env QA_DUMP_ANCHORS: chained syntenic anchors

/* Read the experimental switches once, before any worker thread starts (and before the command-line options,
 * which override them). Every switch is a number parsed with atoi/atof/atol (QA_X=0 is off) except the file
 * names QA_REALN_LOG / QA_DUMP_ANCHORS and the chromosome name QA_ONLY. */
static void qa_env_init(void)
{
	char *e;
	if ((e = getenv("QA_CHAIN"))) qa_chain_on = atoi(e);
	if ((e = getenv("QA_RESCUE"))) qa_rescue_on = atoi(e);
	if ((e = getenv("QA_SOFT"))) qa_soft = atoi(e);
	if ((e = getenv("QA_CK"))) QA_CK = atoi(e);
	if ((e = getenv("QA_COCC"))) QA_COCC = atoi(e);
	if ((e = getenv("QA_CMIN"))) QA_CMIN = atof(e);
	if ((e = getenv("QA_REALN"))) qa_ro.on = atoi(e);
	if ((e = getenv("QA_REALN_DRY"))) qa_ro.dry = atoi(e);
	if ((e = getenv("QA_REALN_FORCE"))) qa_ro.force = atoi(e);
	if ((e = getenv("QA_REALN_WIN"))) qa_ro.win = atoi(e);
	if ((e = getenv("QA_REALN_RATIO"))) qa_ro.ratio = atof(e);
	if ((e = getenv("QA_REALN_MINID"))) qa_ro.minid = atof(e);
	if ((e = getenv("QA_REALN_BF"))) qa_ro.bf = atof(e);
	if ((e = getenv("QA_REALN_MAX"))) qa_ro.maxlen = atol(e);
	if ((e = getenv("QA_REALN_B"))) qa_ro.b0 = atol(e);
	if ((e = getenv("QA_REALN_CELLS"))) qa_ro.cells = atol(e);
	if ((e = getenv("QA_REALN_LOG")) && qa_ro.log == 0) {
		qa_ro.log = fopen(e, "w");
		if (qa_ro.log) fprintf(qa_ro.log, "#r0\tlr\tla\tband\tpen_aln\tpen_rep\tidentity\tn_snp\tn_gap\tgap_bp\taccepted\twhy\n");
		else fprintf(stderr, "[W::%s] QA_REALN_LOG: cannot write '%s'\n", __func__, e);
	}
	if ((e = getenv("QA_HOMO"))) qa_homo_on = atoi(e);
	if ((e = getenv("QA_HOMO_LEN"))) qa_homo_len = atol(e);
	if ((e = getenv("QA_HOMO_ID"))) qa_homo_id = atof(e);
	if ((e = getenv("QA_HOMO_K"))) qa_homo_k = atoi(e);
	if ((e = getenv("QA_HOMO_OCC"))) qa_homo_occ = atoi(e);
	if ((e = getenv("QA_NOSPLITREP"))) qa_nosplitrep = atoi(e);
	if ((e = getenv("QA_GAPGLOBAL"))) qa_gapglobal = atol(e);
	qa_only = getenv("QA_ONLY");
	if ((e = getenv("QA_DUMP_ANCHORS")) && qa_dump_fp == 0) {
		qa_dump_fp = fopen(e, "w");
		if (qa_dump_fp == 0) fprintf(stderr, "[W::%s] QA_DUMP_ANCHORS: cannot write '%s'\n", __func__, e);
	}
	if (QA_CK < 8 || QA_CK > 24) {
		fprintf(stderr, "[W::%s] QA_CK=%d out of range [8,24]; using 19\n", __func__, QA_CK);
		QA_CK = 19;
	}
}

// k-mer code (2k bits) and position share one uint64_t: 30 position bits while 2k <= 34, fewer above
static inline int qa_pos_bits(int32_t k) { return 2 * k <= 34? 30 : 64 - 2 * k; }

#define QA_CMAXP 4000000
#define QA_CH    64
#define QA_CMAXD 5000
// all k-mers of s[0,l): packed (code << pb | pos), pb = qa_pos_bits(k), sorted; 0 if l does not fit in pb bits
static int64_t qa_kmers_all(const uint8_t *s, int64_t l, int32_t k, uint64_t **buf, int64_t *m)
{
	int64_t i, n = 0, len = 0;
	int pb = qa_pos_bits(k);
	uint64_t code = 0, mask = (1ULL << (2 * k)) - 1;
	if (l < k || l > 1LL << pb) return 0;
	if (l > *m) *m = l, *buf = (uint64_t*)realloc(*buf, l * sizeof(uint64_t));
	for (i = 0; i < l; ++i) {
		if (!qa_acgt(s[i])) { len = 0, code = 0; continue; }
		code = (code << 2 | (uint64_t)(s[i] - 1)) & mask;
		if (++len >= k) (*buf)[n++] = code << pb | (uint64_t)(i - k + 1);
	}
	qsort(*buf, n, sizeof(uint64_t), qa_cmp_u64);
	return n;
}

static int64_t qa_chain_kmers_p(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, int32_t CK, int32_t COCC, double CMIN, int64_t **sr_, int64_t **sa_);
static int64_t qa_chain_kmers(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, int64_t **sr_, int64_t **sa_)
{
	return qa_chain_kmers_p(R, lr, A, la, b, QA_CK, QA_COCC, QA_CMIN, sr_, sa_);
}

/* Best collinear chain of shared CK-mers (repeats included, at most COCC copies per side), minimap2-style DP. */
static int64_t qa_chain_kmers_p(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, int32_t CK, int32_t COCC, double CMIN, int64_t **sr_, int64_t **sa_)
{
	int64_t nr, na, i, j, np = 0, best = -1, n, *pv;
	int pb = qa_pos_bits(CK);
	uint64_t *pr, pm = (1ULL << pb) - 1;
	double *f, bf = 0;
	*sr_ = *sa_ = 0;
	if (lr >= (1LL << pb) || la >= (1LL << pb)) return 0;
	nr = qa_kmers_all(R, lr, CK, &b->ka, &b->m_ka);
	na = qa_kmers_all(A, la, CK, &b->kb, &b->m_kb);
	pr = (uint64_t*)malloc(QA_CMAXP * sizeof(uint64_t));
	for (i = j = 0; i < nr && j < na && np < QA_CMAXP; ) {
		uint64_t ci = b->ka[i] >> pb, cj = b->kb[j] >> pb;
		int64_t i2 = i, j2 = j, x, y;
		if (ci < cj) { while (i < nr && b->ka[i] >> pb == ci) ++i; continue; }
		if (ci > cj) { while (j < na && b->kb[j] >> pb == cj) ++j; continue; }
		while (i2 < nr && b->ka[i2] >> pb == ci) ++i2;
		while (j2 < na && b->kb[j2] >> pb == cj) ++j2;
		if (i2 - i <= COCC && j2 - j <= COCC)
			for (x = i; x < i2; ++x) for (y = j; y < j2 && np < QA_CMAXP; ++y)
				pr[np++] = (b->ka[x] & pm) << 32 | (b->kb[y] & pm);
		i = i2, j = j2;
	}
	if (np == 0) { free(pr); return 0; }
	qsort(pr, np, sizeof(uint64_t), qa_cmp_u64);
	f = (double*)malloc(np * sizeof(double)), pv = (int64_t*)malloc(np * sizeof(int64_t));
	for (i = 0; i < np; ++i) {
		int64_t ri = (int64_t)(pr[i] >> 32), ai = (int64_t)(pr[i] & 0xffffffff);
		double fi = CK; int64_t pi = -1;
		for (j = i - 1; j >= 0 && i - j <= QA_CH; --j) {
			int64_t dr = ri - (int64_t)(pr[j] >> 32), da = ai - (int64_t)(pr[j] & 0xffffffff), d, g;
			double sc;
			if (dr <= 0 || da <= 0) continue;
			d = dr > da? dr - da : da - dr;
			if (d > QA_CMAXD) continue;
			g = dr < da? dr : da; if (g > CK) g = CK;
			sc = f[j] + g - (d? 0.01 * CK * d + 0.5 * log2((double)d) : 0.0);
			if (sc > fi) fi = sc, pi = j;
		}
		f[i] = fi, pv[i] = pi;
		if (fi > bf) bf = fi, best = i;
	}
	if (best < 0 || bf < CMIN * (lr < la? lr : la)) { free(pr); free(f); free(pv); return 0; }
	for (n = 0, i = best; i >= 0; i = pv[i]) ++n;
	*sr_ = (int64_t*)malloc(n * sizeof(int64_t)), *sa_ = (int64_t*)malloc(n * sizeof(int64_t));
	for (j = n, i = best; i >= 0; i = pv[i]) --j, (*sr_)[j] = (int64_t)(pr[i] >> 32), (*sa_)[j] = (int64_t)(pr[i] & 0xffffffff);
	free(pr); free(f); free(pv);
	return n;
}

/* Lopsided or repetitive gap with no shared unique seeds (e.g. a full TE in the reference, a solo LTR in
 * the assembly): find where the shorter sequence sits in the longer one by voting on diagonals with
 * (possibly repeated) QA_VK-mers, align it to that window, and count the rest of the longer sequence as
 * one deletion (reference longer) or insertion (assembly longer) on each side. Returns 1 if aligned. */
static int qa_diag(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, qa_stat_t *st, int64_t r0)
{
	int ref_long = lr >= la;
	const uint8_t *S = ref_long? A : R, *L = ref_long? R : A;
	int64_t ls = ref_long? la : lr, ll = ref_long? lr : la, i, n = 0, nb, best = -1, bv = 0, tot = 0, ws, we;
	uint64_t code = 0, mask = (1ULL << (2 * QA_VK)) - 1;
	int32_t len = 0, *votes;
	int r;
	if (ls < 200 || ls > QA_MAX_LEN || ll > 50 * (int64_t)QA_MAX_LEN) return 0;
	if (ls > b->m_ka) b->m_ka = ls, b->ka = (uint64_t*)realloc(b->ka, ls * sizeof(uint64_t));
	for (i = 0; i < ls; ++i) { // k-mers of the shorter sequence: (code << 30 | pos), sorted
		if (!qa_acgt(S[i])) { len = 0, code = 0; continue; }
		code = (code << 2 | (uint64_t)(S[i] - 1)) & mask;
		if (++len >= QA_VK) b->ka[n++] = code << 30 | (uint64_t)(i - QA_VK + 1);
	}
	if (n == 0) return 0;
	qsort(b->ka, n, sizeof(uint64_t), qa_cmp_u64);
	nb = (ll + ls) / QA_VBIN + 2; // diagonal = posL - posS + ls, binned
	votes = (int32_t*)calloc(nb, sizeof(int32_t));
	len = 0, code = 0;
	for (i = 0; i < ll; ++i) {
		int64_t lo, hi, j;
		if (!qa_acgt(L[i])) { len = 0, code = 0; continue; }
		code = (code << 2 | (uint64_t)(L[i] - 1)) & mask;
		if (++len < QA_VK) continue;
		{ // range of this code among S's k-mers
			uint64_t key = code << 30;
			int64_t a0 = 0, a1 = n;
			while (a0 < a1) { int64_t m = (a0 + a1) >> 1; if (b->ka[m] < key) a0 = m + 1; else a1 = m; }
			lo = a0, hi = a0;
			while (hi < n && b->ka[hi] >> 30 == code) ++hi;
		}
		if (hi - lo == 0 || hi - lo > QA_VOCC) continue;
		for (j = lo; j < hi; ++j) {
			int64_t d = (i - QA_VK + 1) - (int64_t)(b->ka[j] & 0x3fffffff) + ls;
			votes[d / QA_VBIN]++, ++tot;
		}
	}
	for (i = 0; i < nb; ++i) { // best pair of adjacent bins (an indel can split a diagonal)
		int64_t v = votes[i] + (i + 1 < nb? votes[i + 1] : 0);
		if (v > bv) bv = v, best = i;
	}
	free(votes);
	// require a clear diagonal: >= 10 votes and well above an even spread
	if (best < 0 || bv < 10 || bv * nb < 20 * tot) return 0;
	{
		int64_t d0 = best * QA_VBIN - ls; // posL - posS at the bin start
		ws = d0 - QA_VPAD; we = d0 + QA_VBIN * 2 + ls + QA_VPAD;
		if (ws < 0) ws = 0;
		if (we > ll) we = ll;
		if (we - ws < ls / 2) return 0;
	}
	r = ref_long? qa_ksw(R + ws, we - ws, A, la, b, st, r0 + ws, 1)
	             : qa_ksw(R, lr, A + ws, we - ws, b, st, r0, 1);
	if (r != 1) return 0;
	if (ref_long) { if (ws > 0) qa_event(st, ws, 1, b, r0, 0); if (ll - we > 0) qa_event(st, ll - we, 1, b, r0 + we, 0); }
	else { if (ws > 0) qa_event(st, ws, 0, b, r0, A); if (ll - we > 0) qa_event(st, ll - we, 0, b, r0 + lr, A + we); }
	return 1;
}

/* Before calling a segment replaced: if the two sides share sequence on some diagonal (11-mer voting,
 * repeats allowed), align that window with AnchorWave's scoring and keep it when it beats replacement;
 * the rest of the longer side is one indel. Off by default (QA_RESCUE=1): on Oh43 chr10 it added only
 * 0.1% shared AnchorWave SNPs (684,773 -> 685,382). */
static void qa_replace_or_rescue(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, qa_stat_t *st, int64_t r0, int why)
{
	if (qa_rescue_on && lr >= 200 && la >= 200 && qa_diag(R, lr, A, la, b, st, r0)) return;
	qa_replace_r(R, lr, A, la, b, st, r0, why);
}

static void qa_seeded(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, int depth, qa_buf_t *b, qa_stat_t *st, int64_t r0)
{
	int64_t nr, na, i, j, ns = 0, *sr, *sa, *tail, *prev, nl = 0, *keep, nk, pr, pa, rb = r0;
	int32_t sk = QA_CK, pass, chained;
	sr = sa = 0;
	// experimental (off by default, QA_CHAIN=1): all shared k-mers incl. repeats, best chain; on Oh43 chr10
	// it did not recover more AnchorWave SNPs than unique-k-mer seeding (k=11-19 tried)
	ns = qa_chain_on? qa_chain_kmers(R, lr, A, la, b, &sr, &sa) : 0;
	chained = ns > 0;
	for (pass = 0; pass < 2 && ns == 0; ++pass) { // fallback: unique 17-mers; if none are shared, unique 13-mers
		sk = pass == 0? QA_SK : QA_SK2;
		nr = qa_uniq_kmers(R, lr, sk, &b->ka, &b->m_ka);
		na = qa_uniq_kmers(A, la, sk, &b->kb, &b->m_kb);
		free(sr); free(sa);
		sr = (int64_t*)malloc((nr < na? nr : na) * sizeof(int64_t) + 8);
		sa = (int64_t*)malloc((nr < na? nr : na) * sizeof(int64_t) + 8);
		for (i = j = 0; i < nr && j < na; ) { // shared unique k-mers
			uint64_t ci = b->ka[i] >> 30, cj = b->kb[j] >> 30;
			if (ci < cj) ++i;
			else if (ci > cj) ++j;
			else sr[ns] = (int64_t)(b->ka[i] & 0x3fffffff), sa[ns] = (int64_t)(b->kb[j] & 0x3fffffff), ++ns, ++i, ++j;
		}
	}
	if (ns == 0) { free(sr); free(sa); if (!qa_diag(R, lr, A, la, b, st, r0) && qa_ksw(R, lr, A, la, b, st, r0, 1) != 1) qa_replace_r(R, lr, A, la, b, st, r0, 1); return; }
	if (!chained) { // order by reference position, then longest increasing subsequence on assembly position
		uint64_t *o = (uint64_t*)malloc(ns * sizeof(uint64_t));
		int64_t *tr = (int64_t*)malloc(ns * sizeof(int64_t)), *ta = (int64_t*)malloc(ns * sizeof(int64_t));
		for (i = 0; i < ns; ++i) o[i] = (uint64_t)sr[i] << 32 | (uint64_t)i;
		qsort(o, ns, sizeof(uint64_t), qa_cmp_u64);
		for (i = 0; i < ns; ++i) tr[i] = sr[o[i] & 0xffffffff], ta[i] = sa[o[i] & 0xffffffff];
		memcpy(sr, tr, ns * sizeof(int64_t)), memcpy(sa, ta, ns * sizeof(int64_t));
		free(o); free(tr); free(ta);
	}
	tail = (int64_t*)malloc(ns * sizeof(int64_t)), prev = (int64_t*)malloc(ns * sizeof(int64_t));
	if (chained) { // the chain is already collinear: keep every anchor
		for (i = 0; i < ns; ++i) tail[i] = i, prev[i] = i - 1;
		nl = ns;
	} else for (i = 0; i < ns; ++i) {
		int64_t lo = 0, hi = nl;
		while (lo < hi) { int64_t mid = (lo + hi) >> 1; if (sa[tail[mid]] < sa[i]) lo = mid + 1; else hi = mid; }
		prev[i] = lo > 0? tail[lo - 1] : -1;
		tail[lo] = i;
		if (lo == nl) ++nl;
	}
	keep = (int64_t*)malloc(nl * sizeof(int64_t));
	for (nk = nl, i = nl > 0? tail[nl - 1] : -1; i >= 0; i = prev[i]) keep[--nk] = i;
	// walk the seeds; merge overlapping seeds on one diagonal, drop other overlaps, recurse into gaps
	pr = 0, pa = 0;
	for (i = 0; i < nl; ++i) {
		int64_t r0 = sr[keep[i]], a0 = sa[keep[i]], r1 = r0 + sk, a1 = a0 + sk;
		if (r0 < pr || a0 < pa) {
			if (r0 - a0 == pr - pa && r1 > pr) { st->aln += r1 - pr; if (b->gst) qa_gset_match(b, rb + pr, r1 - pr, qa_gas_of(b, A + pa), b->ga_dir); pr = r1, pa = a1; } // same diagonal: extend
			continue;
		}
		qa_align(R + pr, r0 - pr, A + pa, a0 - pa, depth + 1, b, st, rb + pr);
		st->aln += sk;
		if (b->gst) qa_gset_match(b, rb + r0, sk, qa_gas_of(b, A + a0), b->ga_dir); // shared k-mer: exact match
		pr = r1, pa = a1;
	}
	qa_align(R + pr, lr - pr, A + pa, la - pa, depth + 1, b, st, rb + pr);
	free(sr); free(sa); free(tail); free(prev); free(keep);
}

static void qa_stat_add(qa_stat_t *d, const qa_stat_t *x)
{
	int64_t i;
	d->aln += x->aln, d->snp += x->snp, d->rep_n += x->rep_n, d->pen += x->pen, d->snp_d10 += x->snp_d10, d->snp_d40 += x->snp_d40;
	d->ins_n += x->ins_n, d->ins_bp += x->ins_bp, d->del_n += x->del_n, d->del_bp += x->del_bp;
	if (x->ins_max > d->ins_max) d->ins_max = x->ins_max;
	if (x->del_max > d->del_max) d->del_max = x->del_max;
	if (x->hist) {
		if (d->hist == 0) d->hist = (int64_t*)calloc(2 * QA_HIST, sizeof(int64_t));
		for (i = 0; i < 2 * QA_HIST; ++i) d->hist[i] += x->hist[i];
	}
}


/* ---- experimental: re-align replacements (env QA_REALN=1; off by default) ----
 * A replacement (R deleted, A inserted) is re-aligned end to end with AnchorWave's scoring in a wider band
 * (|lr-la| + max(QA_REALN_B, QA_REALN_BF * max(lr,la))). The alignment replaces the DEL+INS when
 *   min(lr,la) >= QA_REALN_RATIO * max(lr,la), max(lr,la) <= QA_REALN_MAX, identity >= QA_REALN_MINID, and
 *   either its AnchorWave penalty is <= the replacement's (QA_REALN_FORCE=0) or always (QA_REALN_FORCE=1).
 * QA_REALN_DRY=1 computes and logs only. QA_REALN_LOG=FILE logs every attempt. Segments longer than
 * QA_REALN_WIN (> 0) are cut into windows of that many bp, proportionally on both sides (AnchorWave -w style). */
static pthread_mutex_t qa_ro_lock = PTHREAD_MUTEX_INITIALIZER; // QA_REALN_LOG writes
static int64_t qa_ro_n[4]; // attempts, accepted, accepted ref bp, attempted ref bp
static const qa_realn_opt_t *qa_realn_opt(void) { return &qa_ro; } // set by qa_env_init()

// one global alignment in a wider band; commits (SNPs / indels / aligned bp + gVCF states) only if accepted
static int qa_ksw_try(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, qa_stat_t *st, int64_t r0, const qa_realn_opt_t *o, int why)
{
	static const int8_t mat[25] = { QA_KSW_A,-QA_KSW_B,-QA_KSW_B,-QA_KSW_B,-1, -QA_KSW_B,QA_KSW_A,-QA_KSW_B,-QA_KSW_B,-1,
		-QA_KSW_B,-QA_KSW_B,QA_KSW_A,-QA_KSW_B,-1, -QA_KSW_B,-QA_KSW_B,-QA_KSW_B,QA_KSW_A,-1, -1,-1,-1,-1,-1 };
	int64_t mx = lr > la? lr : la, bw = (int64_t)(o->bf * mx), w = (lr > la? lr - la : la - lr) + (o->b0 > bw? o->b0 : bw);
	int64_t i, j, k, n_snp = 0, n_m = 0, n_eq = 0, n_gap = 0, gap_bp = 0, pen, prep = qa_gapcost(lr) + qa_gapcost(la);
	uint8_t *t, *qs;
	ksw_extz_t ez;
	int acc;
	if (lr <= 0 || la <= 0 || lr > INT32_MAX / 4 || la > INT32_MAX / 4 || (lr + la) * (2 * w + 1) > o->cells) return 0;
	t = (uint8_t*)malloc(lr + la + 2), qs = t + lr + 1;
	for (i = 0; i < lr; ++i) t[i] = qa_acgt(R[i])? R[i] - 1 : 4;
	for (i = 0; i < la; ++i) qs[i] = qa_acgt(A[i])? A[i] - 1 : 4;
	memset(&ez, 0, sizeof(ez));
	ksw_extd2_sse(0, (int)la, qs, (int)lr, t, 5, mat, QA_KSW_GO1, QA_KSW_GE1 - QA_KSW_A / 2, QA_KSW_GO2, QA_KSW_GE2 - QA_KSW_A / 2, (int)w, -1, 0, 0, &ez);
	if (ez.score <= KSW_NEG_INF / 2 || ez.n_cigar == 0) { kfree(0, ez.cigar); free(t); return 0; }
	pen = (QA_KSW_A / 2) * (lr + la) - ez.score;
	for (k = 0, i = j = 0; k < ez.n_cigar; ++k) {
		int op = ez.cigar[k] & 0xf, len = ez.cigar[k] >> 4, z;
		if (op == 0) { for (z = 0; z < len; ++z, ++i, ++j) { ++n_m; if (t[i] == qs[j] && t[i] < 4) ++n_eq; else if (t[i] < 4 && qs[j] < 4) ++n_snp; } }
		else if (op == 1) j += len, ++n_gap, gap_bp += len;
		else if (op == 2) i += len, ++n_gap, gap_bp += len;
	}
	acc = (o->force || pen <= prep) && (n_m > 0 && (double)n_eq / n_m >= o->minid) && !o->dry;
	if (o->log) {
		pthread_mutex_lock(&qa_ro_lock);
		fprintf(o->log, "%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%.4f\t%ld\t%ld\t%ld\t%d\t%d\n", (long)r0, (long)lr, (long)la, (long)w, (long)pen, (long)prep,
				n_m? (double)n_eq / n_m : 0.0, (long)n_snp, (long)n_gap, (long)gap_bp, acc, why);
		pthread_mutex_unlock(&qa_ro_lock);
	}
	if (acc) { // commit, exactly as qa_ksw does
		int64_t *sp = (int64_t*)malloc((lr < la? lr : la) * sizeof(int64_t) + 8), ns = 0;
		for (k = 0, i = j = 0; k < ez.n_cigar; ++k) {
			int op = ez.cigar[k] & 0xf, len = ez.cigar[k] >> 4, z;
			if (op == 0) {
				for (z = 0; z < len; ++z, ++i, ++j) {
					if (b->gst) qa_gset1(b, r0 + i, R[i], A + j);
					if (t[i] != qs[j] && t[i] < 4 && qs[j] < 4) {
						sp[ns++] = r0 + i;
						if (b->dump) qa_var_push(&b->v, &b->n_v, &b->m_v, r0 + i, 1, 1, R[i], A[j], QA_VSNP);
					}
				}
				st->aln += len;
			} else if (op == 1) { qa_event(st, len, 0, b, r0 + i, A + j); j += len; }
			else if (op == 2) { qa_event(st, len, 1, b, r0 + i, 0); i += len; }
		}
		st->snp += ns, st->pen += 4 * ns;
		qa_snp_classes(sp, ns, st);
		free(sp);
	}
	kfree(0, ez.cigar); free(t);
	return acc? 1 : (pen <= prep || o->force)? -2 : -1; // -1: computed, the replacement scores better; -2: rejected by the identity floor
}


/* ---- homology rescue inside replacements (--homology; off by default) ----
 * A replacement pairs a deleted reference segment R with the inserted assembly segment A between the same aligned
 * flanks. Diverged but homologous pieces inside (e.g. ~90%-identical repeat copies with no shared unique k-mer, so the
 * seed-split alignment gave up) are recovered: chain all shared k-mers between R and A (repeats included, at most
 * qa_homo_occ copies per side; minimap2-style DP), take the best chain's span, align it end to end with AnchorWave's
 * scoring (banded ksw2), and keep it when both sides are >= qa_homo_len bp, its identity (equal / aligned columns)
 * is >= qa_homo_id and its penalty is below replacing it. The pieces left and right of an accepted block are searched
 * the same way (recursively); whatever is left stays a replacement. Unrelated sequence gives no long chain or fails
 * the identity floor. */
static int64_t qa_homo_n[3]; // blocks accepted, reference bp aligned, chains rejected by a floor

static void qa_homo_replace(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, qa_stat_t *st, int64_t r0, int why, int depth)
{
	int64_t ns = 0, *sr = 0, *sa = 0, rs, re, as, ae;
	int32_t k = qa_homo_k < 9? 9 : qa_homo_k > 17? 17 : qa_homo_k; // k-mer code + 30-bit position must fit in 64 bits
	if (depth < 16 && lr >= qa_homo_len && la >= qa_homo_len)
		ns = qa_chain_kmers_p(R, lr, A, la, b, k, qa_homo_occ, 0.0, &sr, &sa);
	if (ns > 0) {
		rs = sr[0], re = sr[ns - 1] + k, as = sa[0], ae = sa[ns - 1] + k;
		if (re - rs >= qa_homo_len && ae - as >= qa_homo_len) {
			qa_realn_opt_t o = *qa_realn_opt();
			int64_t n_v0 = b->n_v, n_gi0 = b->n_gi, n_gp0 = b->n_gp;
			qa_stat_t t; memset(&t, 0, sizeof(t));
			o.dry = 0, o.force = 0, o.minid = qa_homo_id, o.b0 = 200, o.bf = 0.05, o.log = 0;
			if (qa_ksw_try(R + rs, re - rs, A + as, ae - as, b, &t, r0 + rs, &o, why) == 1) {
				free(sr); free(sa);
				__sync_fetch_and_add(&qa_homo_n[0], 1); __sync_fetch_and_add(&qa_homo_n[1], re - rs);
				qa_homo_replace(R, rs, A, as, b, st, r0, why, depth + 1);                          // left of the block
				qa_stat_add(st, &t); free(t.hist);
				qa_homo_replace(R + re, lr - re, A + ae, la - ae, b, st, r0 + re, why, depth + 1); // right of it
				return;
			}
			b->n_v = n_v0, b->n_gi = n_gi0, b->n_gp = n_gp0; free(t.hist); // states in [rs,re) are overwritten below
			__sync_fetch_and_add(&qa_homo_n[2], 1);
		}
	}
	free(sr); free(sa);
	if (lr > 0 || la > 0) qa_replace(st, lr, A, la, b, r0, why);
}

static void qa_replace_r(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, qa_stat_t *st, int64_t r0, int why)
{
	const qa_realn_opt_t *o = qa_realn_opt();
	if (qa_homo_on > 0) { qa_homo_replace(R, lr, A, la, b, st, r0, why, 0); return; }
	if (o->on && lr > 0 && la > 0) {
		int64_t mx = lr > la? lr : la, mn = lr < la? lr : la;
		__sync_fetch_and_add(&qa_ro_n[0], 1); __sync_fetch_and_add(&qa_ro_n[3], lr);
		if (mn >= o->ratio * mx) {
			if (o->win > 0 && mx > o->win) { // AnchorWave-style windows: proportional cuts on both sides
				int64_t nw = (mx + o->win - 1) / o->win, x, n_v0 = b->n_v, n_gi0 = b->n_gi, n_gp0 = b->n_gp;
				int ok = 1;
				qa_stat_t t; memset(&t, 0, sizeof(t));
				for (x = 0; x < nw && ok; ++x) {
					int64_t r_a = lr * x / nw, r_b = lr * (x + 1) / nw, a_a = la * x / nw, a_b = la * (x + 1) / nw;
					ok = qa_ksw_try(R + r_a, r_b - r_a, A + a_a, a_b - a_a, b, &t, r0 + r_a, o, why) == 1;
				}
				if (ok) { qa_stat_add(st, &t); free(t.hist); __sync_fetch_and_add(&qa_ro_n[1], 1); __sync_fetch_and_add(&qa_ro_n[2], lr); return; }
				b->n_v = n_v0, b->n_gi = n_gi0, b->n_gp = n_gp0; free(t.hist); // base states are overwritten by the replacement
			} else if (mx <= o->maxlen && qa_ksw_try(R, lr, A, la, b, st, r0, o, why) == 1) {
				__sync_fetch_and_add(&qa_ro_n[1], 1); __sync_fetch_and_add(&qa_ro_n[2], lr);
				return;
			}
		}
	}
	qa_replace(st, lr, A, la, b, r0, why);
}

/* Seed-split-and-recurse is a sequence of locally optimal choices; a chance seed between unrelated
 * sequences can make the sum worse than replacing the whole segment. Keep whichever has the lower
 * AnchorWave penalty (variant records of the discarded option are rolled back). */
static void qa_seeded_or_replace(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, int depth, qa_buf_t *b, qa_stat_t *st, int64_t r0)
{
	qa_stat_t t;
	int64_t n_v0 = b->n_v, n_gi0 = b->n_gi, n_gp0 = b->n_gp;
	memset(&t, 0, sizeof(t));
	qa_seeded(R, lr, A, la, depth, b, &t, r0);
	if (qa_nosplitrep) t.pen = 0; // experimental (QA_NOSPLITREP=1): keep the seed-split result even when a replacement scores better
	if (t.pen > qa_gapcost(lr) + qa_gapcost(la)) {
		b->n_v = n_v0, b->n_gi = n_gi0, b->n_gp = n_gp0; // base states are overwritten by the replacement
		qa_replace_r(R, lr, A, la, b, st, r0, 1);
	} else qa_stat_add(st, &t);
	free(t.hist);
}

/* Extend from the start of R/A (or from the end when rev) with z-drop: SNPs and small indels are
 * crossed, extension stops where similarity collapses (an indel / rearrangement breakpoint).
 * Extension needs a positive match score; the extended pieces are re-aligned with AnchorWave's
 * scoring afterwards. Sets *er, *ea to the extended lengths. */
#define QA_EXT_MATCH 2
#define QA_EXT_ZDROP 200
#define QA_EXT_W     500
static void qa_extend(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, int rev, int64_t *er, int64_t *ea)
{
	static const int8_t mat[25] = { QA_EXT_MATCH,-QA_KSW_MIS,-QA_KSW_MIS,-QA_KSW_MIS,-1, -QA_KSW_MIS,QA_EXT_MATCH,-QA_KSW_MIS,-QA_KSW_MIS,-1,
		-QA_KSW_MIS,-QA_KSW_MIS,QA_EXT_MATCH,-QA_KSW_MIS,-1, -QA_KSW_MIS,-QA_KSW_MIS,-QA_KSW_MIS,QA_EXT_MATCH,-1, -1,-1,-1,-1,-1 };
	int64_t i, nr = lr < INT32_MAX / 4? lr : INT32_MAX / 4, na = la < INT32_MAX / 4? la : INT32_MAX / 4;
	uint8_t *t = (uint8_t*)malloc(nr + na + 2), *qs = t + nr + 1;
	ksw_extz_t ez;
	*er = *ea = 0;
	for (i = 0; i < nr; ++i) { uint8_t c = rev? R[lr - 1 - i] : R[i]; t[i] = qa_acgt(c)? c - 1 : 4; }
	for (i = 0; i < na; ++i) { uint8_t c = rev? A[la - 1 - i] : A[i]; qs[i] = qa_acgt(c)? c - 1 : 4; }
	memset(&ez, 0, sizeof(ez));
	ksw_extd2_sse(0, (int)na, qs, (int)nr, t, 5, mat, QA_KSW_GO1, QA_KSW_GE1, QA_KSW_GO2, QA_KSW_GE2, QA_EXT_W, QA_EXT_ZDROP, 0,
				  KSW_EZ_EXTZ_ONLY | KSW_EZ_SCORE_ONLY, &ez);
	if (ez.max > 0) *er = ez.max_t + 1, *ea = ez.max_q + 1;
	kfree(0, ez.cigar); free(t);
}

static void qa_align(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, int depth, qa_buf_t *b, qa_stat_t *st, int64_t r0)
{
	int64_t i, Lr, La, Rr, Ra;
	if (lr <= 0 && la <= 0) return;
	if (lr <= 0) { qa_event(st, la, 0, b, r0, A); return; }
	if (la <= 0) { qa_event(st, lr, 1, b, r0, 0); return; }
	if (lr == la) { // gapless fast path
		int64_t mm = 0, lim = (int64_t)(QA_GAPLESS_MM * lr);
		for (i = 0; i < lr && mm <= lim; ++i)
			if (R[i] != A[i] && qa_acgt(R[i]) && qa_acgt(A[i])) ++mm;
		if (mm <= lim) {
			st->aln += lr, st->snp += mm, st->pen += 4 * mm;
			if (b->gst) for (i = 0; i < lr; ++i) qa_gset1(b, r0 + i, R[i], A + i);
			if (mm) {
				int64_t *sp = (int64_t*)malloc(mm * sizeof(int64_t)), n = 0;
				for (i = 0; i < lr; ++i)
					if (R[i] != A[i] && qa_acgt(R[i]) && qa_acgt(A[i])) {
						sp[n++] = r0 + i;
						if (b->dump) qa_var_push(&b->v, &b->n_v, &b->m_v, r0 + i, 1, 1, R[i], A[i], QA_VSNP);
					}
				qa_snp_classes(sp, n, st);
				free(sp);
			}
			return;
		}
	}
	// small and near-diagonal: one global alignment (or a replacement if that scores better)
	if (lr <= 2000 && la <= 2000 && (lr > la? lr - la : la - lr) <= QA_KSW_W) {
		if (qa_ksw(R, lr, A, la, b, st, r0, 1) == 1) return;
		if (depth > 0) { qa_replace_or_rescue(R, lr, A, la, b, st, r0, 3); return; }
	}
	// breakpoints: extend from both flanking anchors
	qa_extend(R, lr, A, la, 0, &Lr, &La);
	if (Lr >= lr && La >= la) { // the extension crossed the whole gap
		if (qa_ksw(R, lr, A, la, b, st, r0, 1) != 1) qa_replace_or_rescue(R, lr, A, la, b, st, r0, 3);
		return;
	}
	if (Lr >= lr || La >= la) { // one side used up: aligned piece, then the rest of the other side is one indel
		if (qa_ksw(R, Lr, A, La, b, st, r0, 0) != 1) qa_replace_or_rescue(R, Lr, A, La, b, st, r0, 3);
		if (lr > Lr) qa_event(st, lr - Lr, 1, b, r0 + Lr, 0);
		if (la > La) qa_event(st, la - La, 0, b, r0 + Lr, A + La);
		return;
	}
	qa_extend(R + Lr, lr - Lr, A + La, la - La, 1, &Rr, &Ra);
	if (Lr > 0 && qa_ksw(R, Lr, A, La, b, st, r0, 0) != 1) qa_replace_or_rescue(R, Lr, A, La, b, st, r0, 3);
	if (Rr > 0 && qa_ksw(R + lr - Rr, Rr, A + la - Ra, Ra, b, st, r0 + lr - Rr, 0) != 1) qa_replace_or_rescue(R + lr - Rr, Rr, A + la - Ra, Ra, b, st, r0 + lr - Rr, 3);
	{ // the middle, between the two breakpoints
		const uint8_t *MR = R + Lr, *MA = A + La;
		int64_t mr = lr - Lr - Rr, ma = la - La - Ra, m0 = r0 + Lr;
		if (mr <= 0 || ma <= 0) { // a clean indel (one side empty)
			if (mr > 0) qa_event(st, mr, 1, b, m0, 0);
			if (ma > 0) qa_event(st, ma, 0, b, m0, MA);
			return;
		}
		if (depth >= 3 || (Lr == 0 && Rr == 0 && depth > 0)) { // nothing more to find: best of alignment vs replacement
			if (qa_ksw(MR, mr, MA, ma, b, st, m0, 1) != 1) qa_replace_or_rescue(MR, mr, MA, ma, b, st, m0, depth >= 3? 2 : 1);
			return;
		}
		qa_seeded_or_replace(MR, mr, MA, ma, depth, b, st, m0);
	}
}


/* --homology, gap level: the seed-split path can cut a gap so that a reference block and its diverged homologous
 * assembly copy end up in different sub-segments (one deleted, the other inserted). Chain all shared k-mers of the
 * whole gap (repeats included), keep dense runs of the chain as candidate blocks (>= qa_homo_len on both sides,
 * consecutive k-mers <= 100 bp apart), align each with AnchorWave's scoring (kept if identity >= qa_homo_id and it
 * beats replacing it), align the stretches between blocks with the usual heuristics, and keep this alignment of the
 * gap only if its total AnchorWave penalty is below the usual one. Returns 1 if it was kept (states/stats written). */
static int qa_homo_gap(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la, qa_buf_t *b, qa_stat_t *st, int64_t r0)
{
	int32_t k = qa_homo_k < 9? 9 : qa_homo_k > 17? 17 : qa_homo_k;
	int64_t ns, *sr = 0, *sa = 0, i, j, n_blk = 0, *bl = 0, pr, pa, n_v0, n_gi0, n_gp0, used = 0;
	qa_stat_t t1, t2;
	qa_realn_opt_t o;
	ns = qa_chain_kmers_p(R, lr, A, la, b, k, qa_homo_occ, 0.0, &sr, &sa);
	if (ns <= 0) { free(sr); free(sa); return 0; }
	bl = (int64_t*)malloc(ns * 4 * sizeof(int64_t));
	for (i = 0; i < ns; i = j + 1) { // dense runs of the chain
		for (j = i; j + 1 < ns && sr[j + 1] - sr[j] <= 100 && sa[j + 1] - sa[j] <= 100; ++j) {}
		if (sr[j] + k - sr[i] >= qa_homo_len && sa[j] + k - sa[i] >= qa_homo_len)
			bl[n_blk * 4] = sr[i], bl[n_blk * 4 + 1] = sr[j] + k, bl[n_blk * 4 + 2] = sa[i], bl[n_blk * 4 + 3] = sa[j] + k, ++n_blk;
	}
	free(sr); free(sa);
	if (n_blk == 0) { free(bl); return 0; }
	n_v0 = b->n_v, n_gi0 = b->n_gi, n_gp0 = b->n_gp;
	memset(&t1, 0, sizeof(t1)); memset(&t2, 0, sizeof(t2));
	qa_align(R, lr, A, la, 0, b, &t1, r0); // the usual alignment, for its penalty
	b->n_v = n_v0, b->n_gi = n_gi0, b->n_gp = n_gp0;
	o = *qa_realn_opt();
	o.dry = 0, o.force = 0, o.minid = qa_homo_id, o.b0 = 200, o.bf = 0.05, o.log = 0;
	for (i = 0, pr = pa = 0; i < n_blk; ++i) {
		int64_t rs = bl[i * 4], re = bl[i * 4 + 1], as = bl[i * 4 + 2], ae = bl[i * 4 + 3], mark = b->n_v;
		int64_t gi = b->n_gi, gp = b->n_gp;
		qa_stat_t tb; memset(&tb, 0, sizeof(tb));
		if (rs < pr || as < pa) continue;
		if (qa_ksw_try(R + rs, re - rs, A + as, ae - as, b, &tb, r0 + rs, &o, 1) != 1) { b->n_v = mark, b->n_gi = gi, b->n_gp = gp; free(tb.hist); continue; }
		qa_align(R + pr, rs - pr, A + pa, as - pa, 1, b, &t2, r0 + pr);
		qa_stat_add(&t2, &tb); free(tb.hist);
		pr = re, pa = ae, ++used;
	}
	if (used > 0) qa_align(R + pr, lr - pr, A + pa, la - pa, 1, b, &t2, r0 + pr);
	free(bl);
	if (used > 0 && t2.pen < t1.pen) {
		qa_stat_add(st, &t2);
		__sync_fetch_and_add(&qa_homo_n[0], used); __sync_fetch_and_add(&qa_homo_n[1], lr);
		free(t1.hist); free(t2.hist);
		return 1;
	}
	if (used > 0) __sync_fetch_and_add(&qa_homo_n[2], 1);
	b->n_v = n_v0, b->n_gi = n_gi0, b->n_gp = n_gp0; // the caller re-runs the usual alignment (it overwrites the states)
	free(t1.hist); free(t2.hist);
	return 0;
}

/* Compare the gap between consecutive chain anchors u -> v (reference ascending). */
static void qa_gap(const uint8_t *rs, const uint8_t *cs, int64_t ur, int64_t uc, int64_t vr, int64_t vc, int strand, int32_t k,
				   qa_buf_t *b, qa_stat_t *st)
{
	int64_t lr = vr - (ur + k), la, i;
	const uint8_t *R = rs + ur + k, *A;
	if (strand == 0) la = vc - (uc + k), A = cs + uc + k, b->ga_base = cs, b->ga_c0 = 0, b->ga_dir = 1;
	else { // reference ascending = assembly descending: assembly segment [vc + k, uc), reverse-complemented
		la = uc - (vc + k);
		if (la > b->m_rc) b->m_rc = la, b->rc = (uint8_t*)realloc(b->rc, la);
		for (i = 0; i < la; ++i) {
			uint8_t c = cs[uc - 1 - i];
			b->rc[i] = qa_acgt(c)? 5 - c : c;
		}
		A = b->rc, b->ga_base = b->rc, b->ga_c0 = uc - 1, b->ga_dir = -1;
	}
	if (lr < 0 || la < 0) { // anchors overlap on one side: net indel only
		int64_t d = la - lr; // = delta_asm - delta_ref
		b->gst_off++; // ambiguous placement: counted, but no base states / gVCF records
		if (d > 0) qa_event(st, d, 0, b, ur + k, 0); else if (d < 0) qa_event(st, -d, 1, b, ur + k, 0);
		b->gst_off--;
		return;
	}
	{ // experimental (QA_GAPGLOBAL=MAXLEN): the whole inter-anchor gap as one global alignment with AnchorWave's
	  // scoring (band |lr-la| + max(QA_REALN_B, QA_REALN_BF*max)), replacement when that scores better
		int64_t gmax = qa_gapglobal;
		if (gmax > 0 && lr > 0 && la > 0 && lr <= gmax && la <= gmax) {
			qa_realn_opt_t o = *qa_realn_opt();
			o.dry = 0, o.force = 0;
			int r = qa_ksw_try(R, lr, A, la, b, st, ur + k, &o, 9);
			if (r == 1) return;
			if (r == -1) { qa_replace(st, lr, A, la, b, ur + k, 9); return; } // the replacement beats the in-band optimum
			// 0 (too large) or -2 (below the identity floor): the usual breakpoint / seed path
		}
	}
	if (qa_homo_on > 0 && lr >= qa_homo_len && la >= qa_homo_len && qa_homo_gap(R, lr, A, la, b, st, ur + k)) return;
	qa_align(R, lr, A, la, 0, b, st, ur + k);
}

typedef struct {
	int64_t st, en;  // reference [st,en)
	int32_t cls;
} qc_ivl_t;

typedef struct {
	int64_t n_pts, n_chain, n_chain_inv, n_chained_anchor;
	int64_t ins_n, ins_bp, ins_max, del_n, del_bp, del_max;
	int64_t tight_bp, tight_present, tight_missing;
	int64_t n_ivl, m_ivl;
	qc_ivl_t *ivl;
	qa_stat_t b;            // base-level comparison (asmqc-fa only)
} qc_acc_t;

typedef struct {
	int32_t k, stride, h, min_anchor;
	int64_t max_gap, max_gap_off, min_span, tight_gap, tight_diag, block_diag;
} qc_opt_t;

typedef struct {
	const qc_opt_t *opt;
	const rb3_liftpt_t **sp; // [sid] liftover points of each assembly sequence
	const int64_t *sn;       // [sid] their count
	const rb3_sid_t *sid;
	int32_t n_taxa, n_ref;
	int32_t *seq_taxon;     // [sid] taxon index, -1 for reference sequences
	int32_t *seq_ref;       // [sid] reference index, -1 otherwise
	int64_t *taxon_st;      // sequences of taxon t: those with seq_taxon == t
	int32_t **ref_cum;      // [r] prefix count of panel-anchorable stride positions
	int64_t *ref_nb;        // [r] number of stride bins
	qc_acc_t *acc;          // [t * n_ref + r]
	const uint8_t **seq;    // [sid] nt6 sequences; NULL = anchors only (lift mode)
	char **taxa;            // [t] taxon names
	int32_t ref_plen;       // length of the reference prefix ("B73_") stripped for gVCF contig names
	struct qc_gpart_s *gp; int32_t n_gp, m_gp; // --gvcf part files written by the workers
} qc_ctx_t;

typedef struct qc_gpart_s { int32_t t, rsid, csid; int64_t covered; } qc_gpart_t;

static pthread_mutex_t qc_acc_lock = PTHREAD_MUTEX_INITIALIZER;

typedef struct { int64_t r, c; } qc_pt_t;
typedef struct { double f; int32_t i, s; } qc_cand_t;

static int qc_cmp_lpt(const void *a, const void *b)
{
	const rb3_liftpt_t *x = (const rb3_liftpt_t*)a, *y = (const rb3_liftpt_t*)b;
	if (x->rsid != y->rsid) return x->rsid < y->rsid? -1 : 1;
	if (x->rpos != y->rpos) return x->rpos < y->rpos? -1 : 1;
	if (x->cpos != y->cpos) return x->cpos < y->cpos? -1 : 1;
	return 0;
}

static int qc_cmp_cand(const void *a, const void *b)
{
	const qc_cand_t *x = (const qc_cand_t*)a, *y = (const qc_cand_t*)b;
	if (x->f != y->f) return x->f > y->f? -1 : 1;
	if (x->i != y->i) return x->i < y->i? -1 : 1;
	return x->s - y->s;
}

static int qc_cmp_ivl(const void *a, const void *b)
{
	const qc_ivl_t *x = (const qc_ivl_t*)a, *y = (const qc_ivl_t*)b;
	if (x->st != y->st) return x->st < y->st? -1 : 1;
	return x->en < y->en? -1 : x->en > y->en? 1 : 0;
}

static const char *qc_suffix(const char *name) // part after the first '_' (the chromosome label)
{
	const char *p = strchr(name, '_');
	return p? p + 1 : name;
}

// a chromosome label: "chr..." (any case), or a bare 1-2 digit number as some assemblies use ("1".."10")
static int qc_is_chr(const char *lab)
{
	if (strncasecmp(lab, "chr", 3) == 0) return 1;
	return lab[0] >= '0' && lab[0] <= '9' && (lab[1] == 0 || (lab[1] >= '0' && lab[1] <= '9' && lab[2] == 0));
}

// same chromosome label, ignoring a case-insensitive "chr" prefix and leading zeros ("chr01" == "chr1" == "Chr1")
static int qc_same_chrom(const char *a, const char *b)
{
	if (strncasecmp(a, "chr", 3) == 0) a += 3; // strip a literal "chr" only (bare numbers count as chromosomes too)
	if (strncasecmp(b, "chr", 3) == 0) b += 3;
	while (*a == '0' && a[1] != 0) ++a;
	while (*b == '0' && b[1] != 0) ++b;
	return strcasecmp(a, b) == 0;
}

static inline double qc_gap_pen(int64_t d)
{
	return d == 0? 0.0 : 2.0 + 4.0 * log2(1.0 + (double)d);
}

static void qc_add_ivl(qc_acc_t *a, int64_t st, int64_t en, int32_t cls)
{
	if (a->n_ivl == a->m_ivl) {
		a->m_ivl = a->m_ivl? a->m_ivl * 2 : 64;
		a->ivl = (qc_ivl_t*)realloc(a->ivl, a->m_ivl * sizeof(qc_ivl_t));
	}
	a->ivl[a->n_ivl].st = st, a->ivl[a->n_ivl].en = en, a->ivl[a->n_ivl].cls = cls;
	a->n_ivl++;
}

typedef struct {
	int64_t rst, ren, n, bp;  // reference span, anchor count, reference bp
	int32_t s, i_end, n_idx;  // strand (0 fwd, 1 rev), index of the last anchor
	int32_t *idx;             // anchor indices, ascending reference position
} qc_chain_t;

static __thread const qc_chain_t *g_blk; // qsort context for qc_cmp_blk
static int qc_cmp_blk(const void *a, const void *b)
{
	const qc_chain_t *x = &g_blk[*(const int32_t*)a], *y = &g_blk[*(const int32_t*)b];
	if (x->s != y->s) return x->s - y->s;
	return x->rst < y->rst? -1 : x->rst > y->rst? 1 : 0;
}

/* ---- soft anchors (QA_SOFT=1) ---------------------------------------------
 * Anchors are exact unique matches, but an alignment that crosses one can still score better under
 * AnchorWave's model (e.g. pairing two TE copies across it). Walking a chain, when a gap next to anchor
 * v is problematic (>= 1 kb deleted/inserted or a replacement), compare AnchorWave penalties:
 * keep v: P(u,v) + P(v,w) (v itself is an exact match, penalty 0) vs drop v: P(u,w). Drop v when that
 * is cheaper; the window keeps growing while dropping helps, up to QC_SOFT_MAX bp on either side. */
#define QC_SOFT_MAX 60000
static int64_t qc_soft_n[4]; // anchors seen, problem anchors, windows tried, anchors dropped (for QA_SOFT=2 stats)
static int qc_soft_on(void) { return qa_soft; }

static int64_t qc_gap_aw_pen(const qc_ctx_t *q, int32_t rsid, int32_t csid, const qc_pt_t *u, const qc_pt_t *v, int s, int32_t k, qa_buf_t *qb, int *problem)
{
	qa_stat_t t;
	int dump = qb->dump;
	memset(&t, 0, sizeof(t));
	qb->dump = 0;
	qa_gap(q->seq[rsid], q->seq[csid], u->r, u->c, v->r, v->c, s, k, qb, &t);
	qb->dump = dump;
	if (problem) *problem = (t.del_bp + t.ins_bp >= 1000 || t.rep_n > 0);
	free(t.hist);
	return t.pen;
}

static void qc_soften_chain(const qc_ctx_t *q, qc_chain_t *c, const qc_pt_t *pts, int32_t rsid, int32_t csid, int32_t k, qa_buf_t *qb)
{
	int32_t j, nk = 1, *kp;
	int64_t puv = -1;
	int prob_uv = 0;
	if (c->n_idx < 3) return;
	kp = (int32_t*)malloc(c->n_idx * sizeof(int32_t));
	kp[0] = c->idx[0];
	for (j = 1; j < c->n_idx; ++j) {
		const qc_pt_t *u = &pts[kp[nk - 1]], *v = &pts[c->idx[j]], *w;
		int64_t pvw, puw, dr, dc;
		int prob_vw = 0;
		if (puv < 0) puv = qc_gap_aw_pen(q, rsid, csid, u, v, c->s, k, qb, &prob_uv);
		if (j + 1 >= c->n_idx) { kp[nk++] = c->idx[j]; break; }
		w = &pts[c->idx[j + 1]];
		pvw = qc_gap_aw_pen(q, rsid, csid, v, w, c->s, k, qb, &prob_vw);
		dr = w->r - u->r, dc = c->s? u->c - w->c : w->c - u->c;
		__sync_fetch_and_add(&qc_soft_n[0], 1);
		if (prob_uv || prob_vw) __sync_fetch_and_add(&qc_soft_n[1], 1);
		if ((prob_uv || prob_vw) && dr <= QC_SOFT_MAX && dc > 0 && dc <= QC_SOFT_MAX) {
			int prob_uw = 0;
			__sync_fetch_and_add(&qc_soft_n[2], 1);
			puw = qc_gap_aw_pen(q, rsid, csid, u, w, c->s, k, qb, &prob_uw);
			if (puw < puv + pvw) { // dropping v is cheaper: the window now runs u -> w
				puv = puw, prob_uv = prob_uw;
				__sync_fetch_and_add(&qc_soft_n[3], 1);
				continue;
			}
		}
		kp[nk++] = c->idx[j];
		puv = pvw, prob_uv = prob_vw;
	}
	if (kp[nk - 1] != c->idx[c->n_idx - 1]) kp[nk++] = c->idx[c->n_idx - 1];
	memcpy(c->idx, kp, nk * sizeof(int32_t));
	c->n_idx = nk;
	free(kp);
}


/* ---- --gvcf: per-assembly gVCF from the base states of the syntenic chains ----
 *
 * Conventions follow the AnchorWave -> maf-to-gvcf-converter gVCFs: haploid GT, ref blocks
 * "<NON_REF>" with END, SNPs "X,<NON_REF>", indels anchored on the preceding reference base with
 * literal sequence (deletion REF = anchor + deleted bases, ALT = anchor), the anchor base consumed
 * by the indel record. Indels are left-aligned. A replacement (reference segment deleted, assembly
 * segment inserted at the same point) is a deletion record followed by an insertion anchored on the
 * first aligned base after it. Unaligned reference bases (no chain, other-chromosome / scaffold
 * blocks, N) get no record = missing. */
static int qa_cmp_gins(const void *a, const void *b)
{
	const qa_gins_t *x = (const qa_gins_t*)a, *y = (const qa_gins_t*)b;
	if (x->pos != y->pos) return x->pos < y->pos? -1 : 1;
	return x->off < y->off? -1 : x->off > y->off;
}

static int qa_has_ins(const qa_gins_t *gi, int64_t ni, int64_t lo, int64_t hi) // any insertion pos in [lo,hi]
{
	int64_t a0 = 0, a1 = ni;
	while (a0 < a1) { int64_t m = (a0 + a1) >> 1; if (gi[m].pos < lo) a0 = m + 1; else a1 = m; }
	return a0 < ni && gi[a0].pos <= hi;
}

static void qa_put_seq(FILE *fp, const uint8_t *s, int64_t l)
{
	static const char nt[] = "NACGTN";
	char buf[65536];
	int64_t i, n = 0;
	for (i = 0; i < l; ++i) {
		buf[n++] = nt[s[i] < 6? s[i] : 5];
		if (n == (int64_t)sizeof(buf)) fwrite(buf, 1, n, fp), n = 0;
	}
	if (n) fwrite(buf, 1, n, fp);
}

#define QA_GV(x) (g[x] & 7)
#define QA_NC_FLAG ";ASM_NONCONTIG" // the record's ASM_Start..ASM_End is not one assembly run: do not use the span
static void qc_gvcf_emit(FILE *fp, const char *chrom, const char *asm_lab, const uint8_t *R, int64_t len, uint8_t *g, qa_buf_t *b, int64_t cnt[8])
{
	static const char nt[] = "NACGTN";
	qa_gins_t *gi = b->gi;
	int64_t ni = b->n_gi, x, j, ns = 0;
	int64_t nbad[3] = { 0, 0, 0 }; // ASM_Start/ASM_End not one contiguous assembly run: ref blocks, insertions, replacements
	uint8_t *tmp = 0; int64_t m_tmp = 0;
	qsort(gi, ni, sizeof(qa_gins_t), qa_cmp_gins);
	// 1) left-align deletions: shift a run left while the base before it equals its last base. The base that would
	// become the run's anchor (p - 2) must itself be aligned, or already deleted (the run then joins that run);
	// otherwise the shift stops one base short, so a deletion is never moved onto the sequence start or next to an
	// uncalled base, where step 4 would have no anchor for it and drop the record
	for (x = 0; x < len; ) {
		int64_t p, e, e0;
		if (QA_GV(x) != QA_G_DEL) { ++x; continue; }
		for (e = x; e < len && QA_GV(e) == QA_G_DEL; ++e) {}
		p = x, e0 = e;
		while (p > 1 && QA_GV(p - 2) >= 1 && QA_GV(p - 2) <= QA_G_DEL && QA_GV(p - 1) == QA_G_MATCH && R[p - 1] == R[e - 1] && qa_acgt(R[p - 1]) && !qa_has_ins(gi, ni, p - 1, e)) {
			uint8_t fm = g[p - 1] & 0xc0; // the assembly base aligned to p - 1 moves to e - 1 with its strand / INV bits
			g[p - 1] = QA_G_DEL | (g[e - 1] & 0xc0);
			g[e - 1] = QA_G_MATCH | fm;
			qa_gas_set(b, e - 1, qa_gas_get(b, p - 1));
			--p, --e, ++ns;
		}
		x = e0;
	}
	// 2) left-align insertions (rotate the inserted sequence)
	for (j = 0; j < ni; ++j) {
		uint8_t *S = b->gpool + gi[j].off;
		int64_t L = gi[j].len, q = gi[j].pos, t = 0, r;
		while (q - 1 - t >= 1 && QA_GV(q - 1 - t) == QA_G_MATCH && qa_acgt(R[q - 1 - t]) && R[q - 1 - t] == S[(L - 1 - (t % L))]
			   && QA_GV(q - 2 - t) >= 1 && QA_GV(q - 2 - t) <= 5 && !(j > 0 && gi[j - 1].pos >= q - 1 - t)) ++t;
		if (t == 0) continue;
		// the t assembly bases before the insertion now follow it: reference q - r pairs L bases on. That is only
		// the same alignment if those t bases and the inserted ones are one assembly run on one strand; check all of
		// them first. Otherwise (bases from another chain) the call is still shifted, as without --gvcf, but no
		// position is moved and the record is flagged ASM_NONCONTIG
		for (r = 1; r <= t; ++r)
			if (qa_gas_get(b, q - r) != gi[j].apos - gi[j].adir * r || !(g[q - r] & QA_G_MINUS) != (gi[j].adir > 0)) break;
		if (r > t) {
			for (r = 1; r <= t; ++r) qa_gas_set(b, q - r, qa_gas_get(b, q - r) + gi[j].adir * L);
			gi[j].apos -= gi[j].adir * t;
		} else gi[j].nc = 1;
		r = t % L; // the new sequence = last r bases moved to the front
		if (r) {
			if (L > m_tmp) m_tmp = L, tmp = (uint8_t*)realloc(tmp, L);
			memcpy(tmp, S + L - r, r); memcpy(tmp + r, S, L - r); memcpy(S, tmp, L);
		}
		gi[j].pos = q - t, ++ns;
	}
	// 3) where each insertion goes: after its preceding base when that base is aligned and is not the
	// anchor of a deletion; an insertion inside or next to a deleted run (a replacement) is carried by
	// the run's last base instead (REF = that base, ALT = the inserted sequence), which keeps the
	// record sequence-exact; elsewhere (no aligned base before it) it is dropped
	for (j = 0; j < ni; ++j) {
		int64_t q = gi[j].pos, a = q - 1, e;
		if (a >= 0 && QA_GV(a) >= 1 && QA_GV(a) <= 5 && !(a + 1 < len && QA_GV(a + 1) == QA_G_DEL)) { gi[j].pos = a; continue; }
		if (q < len && QA_GV(q) == QA_G_DEL) {
			for (e = q; e < len && QA_GV(e) == QA_G_DEL; ++e) {}
			gi[j].pos = e - 1, cnt[7]++;
		} else if (a >= 0 && QA_GV(a) == QA_G_DEL) gi[j].pos = a, cnt[7]++;
		else gi[j].pos = -1, cnt[6]++;
	}
	qsort(gi, ni, sizeof(qa_gins_t), qa_cmp_gins);
	for (j = 0; j < ni && gi[j].pos < 0; ++j) {}
	// 4) records
	for (x = 0; x < len; ) {
		int v = QA_GV(x);
		uint8_t fl = g[x] & 0xc0;
		const char *strand = fl & QA_G_MINUS? "-" : "+", *inv = fl & QA_G_NONDOM? ";INV" : "";
		int sd = fl & QA_G_MINUS? -1 : 1; // assembly direction along the reference
		// ASM_Start / ASM_End (1-based): the assembly positions of the first / last base of the record's assembly
		// allele in reference order (so ASM_Start > ASM_End on the '-' strand), as maf-to-gvcf-converter writes them
		long as1 = v >= 1 && v <= 5? (long)qa_gas_get(b, x) + 1 : 0;
		if (v == QA_G_DEL) { // a deleted run: x - 1 is its anchor (already written) unless it had none
			int64_t e, carrier;
			int anchored = x > 0 && QA_GV(x - 1) >= 1 && QA_GV(x - 1) <= 5;
			for (e = x; e < len && QA_GV(e) == QA_G_DEL; ++e) {}
			while (j < ni && gi[j].pos < e - 1) ++j, cnt[6]++; // (cannot happen: carriers sit on the run's last base)
			carrier = j < ni && gi[j].pos == e - 1? e - 1 : -1;
			if (!anchored) cnt[5] += (carrier >= 0? e - 1 : e) - x;
			if (carrier >= 0) { // replacement: last deleted base carries the inserted sequence
				int64_t tot = 0, a0 = gi[j].apos, ad = gi[j].adir, bad = 0;
				fl = g[carrier] & 0xc0, strand = fl & QA_G_MINUS? "-" : "+", inv = fl & QA_G_NONDOM? ";INV" : "";
				if ((fl & QA_G_MINUS? -1 : 1) != ad || gi[j].nc) bad = 1;
				fprintf(fp, "%s\t%ld\t.\t%c\t", chrom, (long)carrier + 1, nt[R[carrier]]);
				for (; j < ni && gi[j].pos == carrier; ++j) {
					if (gi[j].apos != a0 + ad * tot || gi[j].adir != ad || gi[j].nc) bad = 1;
					qa_put_seq(fp, b->gpool + gi[j].off, gi[j].len), tot += gi[j].len;
				}
				nbad[2] += bad;
				fprintf(fp, ",<NON_REF>\t.\t.\tASM_Chr=%s;ASM_End=%ld;ASM_Start=%ld;ASM_Strand=%s%s%s\tGT:AD:DP:PL\t1:0,30,0:30:90,90,0\n",
						asm_lab, (long)(a0 + ad * (tot - 1)) + 1, (long)a0 + 1, strand, inv, bad? QA_NC_FLAG : "");
				cnt[2]++;
			}
			x = e;
			continue;
		}
		if (j < ni && gi[j].pos == x) { // insertion after x
			int64_t tot = 0, bad = 0;
			fprintf(fp, "%s\t%ld\t.\t%c\t%c", chrom, (long)x + 1, nt[R[x]], v == QA_G_MATCH? nt[R[x]] : nt[v - 1]);
			for (; j < ni && gi[j].pos == x; ++j) {
				if (gi[j].apos != as1 - 1 + sd * (tot + 1) || gi[j].adir != sd || gi[j].nc) bad = 1;
				qa_put_seq(fp, b->gpool + gi[j].off, gi[j].len), tot += gi[j].len;
			}
			nbad[1] += bad;
			fprintf(fp, ",<NON_REF>\t.\t.\tASM_Chr=%s;ASM_End=%ld;ASM_Start=%ld;ASM_Strand=%s%s%s\tGT:AD:DP:PL\t1:0,30,0:30:90,90,0\n",
					asm_lab, as1 + sd * (long)tot, as1, strand, inv, bad? QA_NC_FLAG : "");
			cnt[2]++; ++x;
			continue;
		}
		if (v >= 1 && v <= 5 && x + 1 < len && QA_GV(x + 1) == QA_G_DEL) { // deletion after x
			int64_t e, d_end;
			for (e = x + 1; e < len && QA_GV(e) == QA_G_DEL; ++e) {}
			d_end = j < ni && gi[j].pos == e - 1? e - 1 : e; // the run's last base may carry a replacement
			if (d_end > x + 1) {
				fprintf(fp, "%s\t%ld\t.\t", chrom, (long)x + 1);
				qa_put_seq(fp, R + x, d_end - x);
				fprintf(fp, "\t%c,<NON_REF>\t.\t.\tASM_Chr=%s;ASM_End=%ld;ASM_Start=%ld;ASM_Strand=%s%s\tGT:AD:DP:PL\t1:0,30,0:30:90,90,0\n",
						v == QA_G_MATCH? nt[R[x]] : nt[v - 1], asm_lab, as1, as1, strand, inv);
				cnt[3]++, cnt[4] += d_end - x - 1;
			} else if (v == QA_G_MATCH) // the run is one carrier base: x itself is a plain reference base
				fprintf(fp, "%s\t%ld\t.\t%c\t<NON_REF>\t.\t.\tASM_Chr=%s;ASM_End=%ld;ASM_Start=%ld;ASM_Strand=%s%s;END=%ld\tGT:AD:DP:PL\t0:30,0:30:0,90,90\n",
						chrom, (long)x + 1, nt[R[x]], asm_lab, as1, as1, strand, inv, (long)x + 1), cnt[0]++;
			else
				fprintf(fp, "%s\t%ld\t.\t%c\t%c,<NON_REF>\t.\t.\tASM_Chr=%s;ASM_End=%ld;ASM_Start=%ld;ASM_Strand=%s%s\tGT:AD:DP:PL\t1:0,30,0:30:90,90,0\n",
						chrom, (long)x + 1, nt[R[x]], nt[v - 1], asm_lab, as1, as1, strand, inv), cnt[1]++;
			x = d_end; // a carrier base (if any) is written by the deleted-run branch
			continue;
		}
		if (v == QA_G_MATCH) { // reference block
			int64_t y, z;
			for (y = x + 1; y < len && QA_GV(y) == QA_G_MATCH && (g[y] & 0xc0) == fl && !(j < ni && gi[j].pos == y)
				 && !(y + 1 < len && QA_GV(y + 1) == QA_G_DEL); ++y) {}
			int bad = 0;
			for (z = x + 1; z < y && !bad; ++z) bad = (qa_gas_get(b, z) != as1 - 1 + sd * (z - x)); // any assembly jump inside
			nbad[0] += bad;
			fprintf(fp, "%s\t%ld\t.\t%c\t<NON_REF>\t.\t.\tASM_Chr=%s;ASM_End=%ld;ASM_Start=%ld;ASM_Strand=%s%s%s;END=%ld\tGT:AD:DP:PL\t0:30,0:30:0,90,90\n",
					chrom, (long)x + 1, nt[R[x]], asm_lab, (long)qa_gas_get(b, y - 1) + 1, as1, strand, inv, bad? QA_NC_FLAG : "", (long)y);
			cnt[0] += y - x;
			x = y;
			continue;
		}
		if (v >= 2 && v <= 5) {
			fprintf(fp, "%s\t%ld\t.\t%c\t%c,<NON_REF>\t.\t.\tASM_Chr=%s;ASM_End=%ld;ASM_Start=%ld;ASM_Strand=%s%s\tGT:AD:DP:PL\t1:0,30,0:30:90,90,0\n",
					chrom, (long)x + 1, nt[R[x]], nt[v - 1], asm_lab, as1, as1, strand, inv);
			cnt[1]++; ++x;
			continue;
		}
		++x;
	}
	free(tmp);
	if (nbad[0] + nbad[1] + nbad[2] > 0)
		fprintf(stderr, "[W::%s] %s: ASM_Start..ASM_End is not one contiguous assembly run (flagged ASM_NONCONTIG) for %ld reference blocks, %ld insertions, %ld replacements\n",
				__func__, chrom, (long)nbad[0], (long)nbad[1], (long)nbad[2]);
	(void)ns;
}
#undef QA_GV

static void qc_gvcf_part_path(char *buf, size_t sz, const qc_ctx_t *q, int32_t t, int32_t rsid, int32_t csid)
{
	snprintf(buf, sz, "%s/.%s.%d.%d.part", qc_gvcf_dir, q->taxa[t], rsid, csid);
}

static void qc_gvcf_write_part(qc_ctx_t *q, int32_t rsid, int32_t csid, qa_buf_t *qb)
{
	char fn[4096];
	FILE *fp;
	int32_t t = q->seq_taxon[csid];
	int64_t cnt[8], covered;
	const char *alab = q->sid->name[csid], *u = strchr(alab, '_');
	memset(cnt, 0, sizeof(cnt));
	qc_gvcf_part_path(fn, sizeof(fn), q, t, rsid, csid);
	if ((fp = fopen(fn, "w")) == 0) { fprintf(stderr, "ERROR: cannot write '%s'\n", fn); exit(1); }
	setvbuf(fp, 0, _IOFBF, 1 << 22);
	qc_gvcf_emit(fp, q->sid->name[rsid] + q->ref_plen, u? u + 1 : alab, q->seq[rsid], q->sid->len[rsid], qb->gst, qb, cnt);
	fclose(fp);
	covered = cnt[0] + cnt[1] + cnt[2] + cnt[3] + cnt[4];
	fprintf(stderr, "[M::%s] %s %s: %ld ref-block bp, %ld SNPs, %ld insertions (%ld carried by a deleted base, %ld dropped), "
			"%ld deletions (%ld bp), %ld deleted bp without an anchor\n", __func__, q->taxa[t], q->sid->name[rsid] + q->ref_plen,
			(long)cnt[0], (long)cnt[1], (long)cnt[2], (long)cnt[7], (long)cnt[6], (long)cnt[3], (long)cnt[4], (long)cnt[5]);
	pthread_mutex_lock(&qc_chain_lock);
	if (q->n_gp == q->m_gp) q->m_gp = q->m_gp? q->m_gp * 2 : 32, q->gp = (qc_gpart_t*)realloc(q->gp, q->m_gp * sizeof(qc_gpart_t));
	q->gp[q->n_gp].t = t, q->gp[q->n_gp].rsid = rsid, q->gp[q->n_gp].csid = csid, q->gp[q->n_gp].covered = covered, q->n_gp++;
	pthread_mutex_unlock(&qc_chain_lock);
}

/* Concatenate the part files of every taxon into <dir>/<taxon>.g.vcf in reference order. When two
 * assembly sequences produced calls for one reference chromosome, the one covering more bases wins. */
static int qc_gvcf_finish(qc_ctx_t *q)
{
	int32_t t, i, r;
	char fn[4096], out[4096], *buf = (char*)malloc(1 << 22); // out: the taxon's gVCF; fn: each part file in turn
	int ret = 0;
	for (t = 0; t < q->n_taxa; ++t) {
		FILE *fp;
		int werr;
		snprintf(out, sizeof(out), "%s/%s.g.vcf", qc_gvcf_dir, q->taxa[t]);
		if ((fp = fopen(out, "w")) == 0) { fprintf(stderr, "ERROR: cannot write '%s'\n", out); free(buf); return 1; }
		fprintf(fp, "##fileformat=VCFv4.2\n");
		fprintf(fp, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed (constant: assembly call)\">\n");
		fprintf(fp, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read Depth (constant: assembly call)\">\n");
		fprintf(fp, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
		fprintf(fp, "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods (constant: assembly call)\">\n");
		fprintf(fp, "##INFO=<ID=ASM_Chr,Number=1,Type=String,Description=\"Assembly chromosome\">\n");
		fprintf(fp, "##INFO=<ID=ASM_End,Number=1,Type=Integer,Description=\"Assembly end position\">\n");
		fprintf(fp, "##INFO=<ID=ASM_NONCONTIG,Number=0,Type=Flag,Description=\"ASM_Start..ASM_End is not one contiguous assembly run (record built from more than one chain): do not use the span\">\n");
		fprintf(fp, "##INFO=<ID=ASM_Start,Number=1,Type=Integer,Description=\"Assembly start position\">\n");
		fprintf(fp, "##INFO=<ID=ASM_Strand,Number=1,Type=String,Description=\"Assembly strand\">\n");
		fprintf(fp, "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">\n");
		fprintf(fp, "##INFO=<ID=INV,Number=0,Type=Flag,Description=\"From a chain against the chromosome's dominant orientation (inversion)\">\n");
		fprintf(fp, "##ALT=<ID=NON_REF,Description=\"Any possible alternative allele at this location\">\n");
		fprintf(fp, "##source=ropebwt3 asmqc-fa --gvcf (anchors + AnchorWave-scored ksw2 gap alignment; syntenic chains only)\n");
		for (i = 0; i < q->sid->n_seq; ++i)
			if (q->seq_ref[i] >= 0) fprintf(fp, "##contig=<ID=%s,length=%ld>\n", q->sid->name[i] + q->ref_plen, (long)q->sid->len[i]);
		fprintf(fp, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n", q->taxa[t]);
		for (r = 0; r < q->sid->n_seq; ++r) {
			int32_t best = -1;
			if (q->seq_ref[r] < 0) continue;
			for (i = 0; i < q->n_gp; ++i)
				if (q->gp[i].t == t && q->gp[i].rsid == r) {
					if (best >= 0) fprintf(stderr, "[W::%s] %s: %s has calls from more than one assembly sequence; keeping the one covering more bases\n",
										   __func__, q->taxa[t], q->sid->name[r]);
					if (best < 0 || q->gp[i].covered > q->gp[best].covered) best = i;
				}
			for (i = 0; i < q->n_gp; ++i) {
				FILE *in;
				size_t n;
				if (q->gp[i].t != t || q->gp[i].rsid != r) continue;
				qc_gvcf_part_path(fn, sizeof(fn), q, t, r, q->gp[i].csid);
				if (i == best) {
					if ((in = fopen(fn, "r")) == 0) { fprintf(stderr, "ERROR: cannot read '%s'\n", fn); ret = 1; continue; }
					while ((n = fread(buf, 1, 1 << 22, in)) > 0) fwrite(buf, 1, n, fp);
					fclose(in);
				}
				unlink(fn);
			}
		}
		werr = ferror(fp); // a failed fwrite/fprintf (e.g. disk full) is not always reported again by fclose
		if (fclose(fp) != 0 || werr) { fprintf(stderr, "ERROR: failed writing '%s'\n", out); ret = 1; }
	}
	free(buf);
	return ret;
}

static FILE *qa_anchor_dump(void) { return qa_dump_fp; } // opened by qa_env_init()

/* Chain one (assembly sequence, reference sequence) group; pts sorted by r then c. */
static void qc_chain_group(const qc_ctx_t *q, qc_acc_t *a, int32_t csid, int32_t rsid, int64_t n, const qc_pt_t *pts, qa_buf_t *qb)
{
	const qc_opt_t *o = q->opt;
	int32_t r = q->seq_ref[rsid], s, i, j, k = o->k, n_ch = 0, m_ch = 0;
	double *f[2];
	int32_t *p[2];
	uint8_t *used;
	qc_cand_t *cand;
	qc_chain_t *ch = 0, *blk = 0;
	int32_t n_blk = 0, m_blk = 0;
	int64_t bp_strand[2] = {0, 0}, nc = 0;
	int is_syn = qc_same_chrom(qc_suffix(q->sid->name[csid]), qc_suffix(q->sid->name[rsid]));
	int is_scaf = !qc_is_chr(qc_suffix(q->sid->name[csid]));
	// syntenic chains may bridge AnchorWave-scale deletions; chains to other chromosomes and
	// scaffolds use a stricter cap so sparse stray anchors are not bridged into long false spans
	int64_t max_gap = is_syn? o->max_gap : o->max_gap_off;

	a->n_pts += n;
	if (n < 2) return;
	// stage 1: blocks = anchor chains along a near-constant diagonal (|d| <= --block-diag),
	// so a lone stray anchor can never be pulled across a large gap
	for (s = 0; s < 2; ++s) {
		f[s] = (double*)malloc(n * sizeof(double));
		p[s] = (int32_t*)malloc(n * sizeof(int32_t));
		for (i = 0; i < n; ++i) {
			int64_t ci = s? -pts[i].c : pts[i].c;
			double best = k;
			int32_t bj = -1;
			for (j = i - 1; j >= 0 && i - j <= o->h; --j) {
				int64_t dr = pts[i].r - pts[j].r, dc = ci - (s? -pts[j].c : pts[j].c), d;
				double sc;
				if (dr > max_gap) break;
				if (dr <= 0 || dc <= 0 || dc > max_gap) continue;
				d = dc > dr? dc - dr : dr - dc;
				if (d > o->block_diag) continue;
				sc = f[s][j] + (dr < k || dc < k? (dr < dc? dr : dc) : k) - qc_gap_pen(d);
				if (sc > best) best = sc, bj = j;
			}
			f[s][i] = best, p[s][i] = bj;
		}
	}
	cand = (qc_cand_t*)malloc(2 * n * sizeof(qc_cand_t));
	for (s = 0; s < 2; ++s)
		for (i = 0; i < n; ++i)
			if (p[s][i] >= 0) cand[nc].f = f[s][i], cand[nc].i = i, cand[nc].s = s, ++nc;
	qsort(cand, nc, sizeof(qc_cand_t), qc_cmp_cand);
	used = (uint8_t*)calloc(n, 1);
	for (i = 0; i < nc; ++i) {
		int32_t x = cand[i].i, cnt = 0, y;
		s = cand[i].s;
		if (used[x]) continue;
		for (y = x; y >= 0 && !used[y]; y = p[s][y]) ++cnt;
		if (cnt >= o->min_anchor) {
			qc_chain_t *c;
			int32_t t = cnt;
			if (n_blk == m_blk) m_blk = m_blk? m_blk * 2 : 16, blk = (qc_chain_t*)realloc(blk, m_blk * sizeof(qc_chain_t));
			c = &blk[n_blk++];
			c->idx = (int32_t*)malloc(cnt * sizeof(int32_t));
			c->n_idx = cnt, c->s = s, c->i_end = x, c->n = cnt;
			for (y = x; t > 0; y = p[s][y]) c->idx[--t] = y;
			c->rst = pts[c->idx[0]].r, c->ren = pts[x].r + k, c->bp = c->ren - c->rst;
		}
		for (y = x; y >= 0 && !used[y]; y = p[s][y]) used[y] = 1;
	}
	// stage 2: join same-strand blocks in order across gaps up to max_gap (AnchorWave-scale indels)
	if (n_blk > 0) {
		int32_t *ord = (int32_t*)malloc(n_blk * sizeof(int32_t)), *pb = (int32_t*)malloc(n_blk * sizeof(int32_t));
		double *g = (double*)malloc(n_blk * sizeof(double));
		uint8_t *bused = (uint8_t*)calloc(n_blk, 1);
		qc_cand_t *bc = (qc_cand_t*)malloc(n_blk * sizeof(qc_cand_t));
		g_blk = blk;
		for (i = 0; i < n_blk; ++i) ord[i] = i;
		qsort(ord, n_blk, sizeof(int32_t), qc_cmp_blk); // by (strand, reference start)
		for (i = 0; i < n_blk; ++i) {
			const qc_chain_t *bi = &blk[ord[i]];
			const qc_pt_t *fi = &pts[bi->idx[0]];
			double best = (double)bi->n * k;
			int32_t bj = -1;
			for (j = i - 1; j >= 0 && i - j <= o->h; --j) {
				const qc_chain_t *bjb = &blk[ord[j]];
				const qc_pt_t *lj = &pts[bjb->idx[bjb->n_idx - 1]];
				int64_t dr, dc, d;
				double sc;
				if (bjb->s != bi->s) break;
				dr = fi->r - lj->r, dc = bi->s? lj->c - fi->c : fi->c - lj->c;
				if (dr <= 0 || dc <= 0 || dr > max_gap || dc > max_gap) continue;
				d = dc > dr? dc - dr : dr - dc;
				sc = g[j] + (double)bi->n * k - qc_gap_pen(d);
				if (sc > best) best = sc, bj = j;
			}
			g[i] = best, pb[i] = bj;
			bc[i].f = best, bc[i].i = i, bc[i].s = 0;
		}
		qsort(bc, n_blk, sizeof(qc_cand_t), qc_cmp_cand);
		for (i = 0; i < n_blk; ++i) {
			int32_t x = bc[i].i, y, nb = 0, tot = 0, t;
			qc_chain_t *c;
			if (bused[x]) continue;
			for (y = x; y >= 0 && !bused[y]; y = pb[y]) ++nb, tot += blk[ord[y]].n_idx;
			if (n_ch == m_ch) m_ch = m_ch? m_ch * 2 : 16, ch = (qc_chain_t*)realloc(ch, m_ch * sizeof(qc_chain_t));
			c = &ch[n_ch];
			c->idx = (int32_t*)malloc(tot * sizeof(int32_t));
			c->n_idx = tot, c->n = tot, c->s = blk[ord[x]].s;
			for (t = tot, y = x; nb > 0; y = pb[y], --nb) { // blocks back to front
				const qc_chain_t *b = &blk[ord[y]];
				t -= b->n_idx;
				memcpy(c->idx + t, b->idx, b->n_idx * sizeof(int32_t));
				bused[y] = 1;
			}
			c->i_end = c->idx[tot - 1];
			c->rst = pts[c->idx[0]].r, c->ren = pts[c->i_end].r + k, c->bp = c->ren - c->rst;
			if (c->bp >= o->min_span) {
				bp_strand[c->s] += c->bp;
				++n_ch;
			} else free(c->idx);
		}
		free(ord); free(pb); free(g); free(bused); free(bc);
		for (i = 0; i < n_blk; ++i) free(blk[i].idx);
		free(blk);
	}
	// classify and accumulate
	for (i = 0; i < n_ch; ++i) {
		qc_chain_t *c = &ch[i];
		int32_t cls, dom = bp_strand[1] > bp_strand[0]? 1 : 0;
		cls = !is_syn? (is_scaf? QC_SCAF : QC_OTHER) : (c->s == dom? QC_SYN_FWD : QC_SYN_INV);
		qc_add_ivl(a, c->rst, c->ren, cls);
		if (qc_chain_fp) {
			int64_t cmin = INT64_MAX, cmax = -1;
			for (j = 0; j < c->n_idx; ++j) {
				int64_t cc = pts[c->idx[j]].c;
				if (cc < cmin) cmin = cc;
				if (cc > cmax) cmax = cc;
			}
			pthread_mutex_lock(&qc_chain_lock);
			fprintf(qc_chain_fp, "%s\t%ld\t%ld\t%s\t%ld\t%ld\t%c\t%ld\t%s\n", q->sid->name[rsid], (long)c->rst, (long)c->ren,
					q->sid->name[csid], (long)cmin, (long)cmax + k, "+-"[c->s], (long)c->n, qc_cls_name[cls]);
			pthread_mutex_unlock(&qc_chain_lock);
		}
		if (cls == QC_SYN_FWD || cls == QC_SYN_INV) {
			a->n_chain++;
			if (cls == QC_SYN_INV) a->n_chain_inv++;
			a->n_chained_anchor += c->n;
			for (j = 1; j < c->n_idx; ++j) {
				const qc_pt_t *u = &pts[c->idx[j-1]], *v = &pts[c->idx[j]];
				int64_t dr = v->r - u->r, dc = c->s? u->c - v->c : v->c - u->c, d = dc - dr;
				if (d > 0) { a->ins_n++, a->ins_bp += d; if (d > a->ins_max) a->ins_max = d; }
				else if (d < 0) { a->del_n++, a->del_bp -= d; if (-d > a->del_max) a->del_max = -d; }
				if (cls == QC_SYN_FWD && dr <= o->tight_gap && (d < 0? -d : d) <= o->tight_diag) {
					int64_t b0 = u->r / o->stride + 1, b1 = v->r / o->stride; // bins strictly between
					a->tight_bp += dr;
					a->tight_present++;
					if (b1 > b0 && b1 <= q->ref_nb[r]) a->tight_missing += q->ref_cum[r][b1] - q->ref_cum[r][b0];
				}
			}
		}
	}
	// base level (asmqc-fa): like AnchorWave, every reference base gets at most one alignment.
	// Inverted syntenic chains claim their gaps first (AnchorWave aligns inversions), then forward
	// chains by anchor count; an anchor or gap already >= half claimed (per base) is skipped. Two passes:
	// anchors and balanced gaps first, then lopsided gaps (> 2 kb, one side < half the other) -- so a
	// transposed or rearranged block inside a long gap of the main chain is aligned by its own chain, and
	// the main chain's gap only deletes what is left unclaimed.
	if (q->seq && is_syn && n_ch > 0 && qc_soft_on())
		for (i = 0; i < n_ch; ++i) qc_soften_chain(q, &ch[i], pts, rsid, csid, k, qb);
	if (q->seq && is_syn && n_ch > 0 && qa_only && strcmp(qc_suffix(q->sid->name[rsid]), qa_only) != 0) n_ch = 0, is_syn = 0; // experiments: one chromosome
	if (q->seq && is_syn && n_ch > 0) {
		int64_t nb = q->sid->len[rsid] + 2, z;
		if (qc_gvcf_dir) {
			qb->gst_len = q->sid->len[rsid];
			qb->gst = (uint8_t*)calloc(qb->gst_len + 1, 1);
			qb->gas = (uint32_t*)calloc(qb->gst_len + 1, sizeof(uint32_t));
			qb->n_gi = qb->n_gp = 0, qb->gst_off = 0;
		}
		uint64_t *cl = (uint64_t*)calloc(nb / 64 + 1, 8);
		int32_t *ord = (int32_t*)malloc(n_ch * sizeof(int32_t)), no = 0, dom = bp_strand[1] > bp_strand[0]? 1 : 0, pass;
		for (pass = 0; pass < 2; ++pass)
			for (i = 0; i < n_ch; ++i)
				if ((pass == 0) == (ch[i].s != dom)) ord[no++] = i;
		for (z = 1; z < no; ++z) { // stable by anchor count, descending, within each pass
			int32_t x = ord[z], y = (int32_t)z;
			while (y > 0 && (ch[ord[y-1]].s != dom) == (ch[x].s != dom) && ch[ord[y-1]].n < ch[x].n) ord[y] = ord[y-1], --y;
			ord[y] = x;
		}
#define QC_CLAIMED(x) (cl[(x) >> 6] >> ((x) & 63) & 1)
#define QC_CLAIM(x)   (cl[(x) >> 6] |= 1ULL << ((x) & 63))
		{
			int pass2;
			for (pass2 = 0; pass2 < 2; ++pass2) // 0: anchors + balanced gaps; 1: lopsided gaps
			for (z = 0; z < no; ++z) {
				qc_chain_t *c = &ch[ord[z]];
				qb->gst_flag = (c->s? QA_G_MINUS : 0) | (c->s != dom? QA_G_NONDOM : 0);
				for (j = 0; j < c->n_idx; ++j) {
					const qc_pt_t *v = &pts[c->idx[j]];
					int64_t b0, b1, x, tot, got;
					if (j > 0) { // the gap before this anchor
						const qc_pt_t *u = &pts[c->idx[j-1]];
						int64_t g0 = u->r + k, g1 = v->r, la = c->s? u->c - (v->c + k) : v->c - (u->c + k), lr = g1 - g0;
						int64_t mx = lr > la? lr : la, mn = lr < la? lr : la;
						int lopsided = mx > 2000 && mn * 2 < mx;
						if (lopsided == pass2) {
							int skip = 0, partial = 0;
							if (g1 > g0) {
								tot = g1 - g0;
								for (x = g0, got = 0; x < g1; ++x) got += QC_CLAIMED(x);
								if (got * 2 >= tot) skip = 1;
								else if (pass2 && got * 10 >= tot) partial = 1;
							}
							if (partial) { // other chains aligned part of it: delete only what is left
								int64_t run = 0;
								for (x = g0; x <= g1; ++x) {
									if (x < g1 && !QC_CLAIMED(x)) { QC_CLAIM(x); ++run; continue; }
									if (run > 0) qa_event(&a->b, run, 1, qb, x - run, 0), run = 0;
								}
								if (la > 0) { // the whole assembly side is inserted
									const uint8_t *cs = q->seq[csid], *aseq = 0;
									if (qb->gst) {
										if (c->s == 0) aseq = cs + u->c + k, qb->ga_base = cs, qb->ga_c0 = 0, qb->ga_dir = 1;
										else {
											int64_t y;
											if (la > qb->m_rc) qb->m_rc = la, qb->rc = (uint8_t*)realloc(qb->rc, la);
											for (y = 0; y < la; ++y) { uint8_t cc = cs[u->c - 1 - y]; qb->rc[y] = qa_acgt(cc)? 5 - cc : cc; }
											aseq = qb->rc, qb->ga_base = qb->rc, qb->ga_c0 = u->c - 1, qb->ga_dir = -1;
										}
									}
									qa_event(&a->b, la, 0, qb, g0, aseq);
								}
							} else if (!skip) {
								for (x = g0; x < g1; ++x) QC_CLAIM(x);
								qa_gap(q->seq[rsid], q->seq[csid], u->r, u->c, v->r, v->c, c->s, k, qb, &a->b);
							}
						}
					}
					if (pass2 == 0 && qa_anchor_dump()) { // experiments (QA_DUMP_ANCHORS=FILE): chained syntenic anchors
						pthread_mutex_lock(&qc_chain_lock);
						fprintf(qa_anchor_dump(), "%s\t%ld\t%s\t%ld\t%c\t%d\n", q->sid->name[rsid], (long)v->r, q->sid->name[csid], (long)v->c, "+-"[c->s], ord[z]);
						pthread_mutex_unlock(&qc_chain_lock);
					}
					if (pass2 == 0) { // the anchor itself (exact match)
						b0 = v->r, b1 = v->r + k;
						for (x = b0, got = 0; x < b1; ++x) got += QC_CLAIMED(x);
						if (got * 2 < k) {
							a->b.aln += k;
							qa_gset_match(qb, b0, k, c->s? v->c + k - 1 : v->c, c->s? -1 : 1); // anchor: exact unique match
							for (x = b0; x < b1; ++x) QC_CLAIM(x);
						}
					}
				}
			}
		}
#undef QC_CLAIMED
#undef QC_CLAIM
		free(cl); free(ord);
		qb->gst_flag = 0;
		if (qb->gst) {
			qc_gvcf_write_part((qc_ctx_t*)q, rsid, csid, qb);
			free(qb->gst); qb->gst = 0, qb->gst_len = 0, qb->n_gi = qb->n_gp = 0;
			free(qb->gas); qb->gas = 0;
		}
		if (qb->dump && qb->n_v > 0) {
			int64_t z2;
			static const char nt[] = "NACGTN";
			pthread_mutex_lock(&qc_chain_lock);
			for (z2 = 0; z2 < qb->n_v; ++z2) {
				const qa_var_t *w = &qb->v[z2];
				if (w->type == QA_VSNP)
					fprintf(qc_var_fp, "%s\t%s\t%ld\tSNP\t%c\t%c\t.\n", q->sid->name[csid], q->sid->name[rsid], (long)w->pos + 1, nt[w->r < 6? w->r : 5], nt[w->a < 6? w->a : 5]);
				else if (w->type == QA_VREP)
					fprintf(qc_var_fp, "%s\t%s\t%ld\tREP\t%ld\t%ld\t%d\n", q->sid->name[csid], q->sid->name[rsid], (long)w->pos + 1, (long)w->rlen, (long)w->alen, w->r);
				else
					fprintf(qc_var_fp, "%s\t%s\t%ld\t%s\t%ld\t%ld\t.\n", q->sid->name[csid], q->sid->name[rsid], (long)w->pos + 1, w->type == QA_VDEL? "DEL" : "INS", (long)w->rlen, (long)w->alen);
			}
			pthread_mutex_unlock(&qc_chain_lock);
			qb->n_v = 0;
		}
	}
	for (i = 0; i < n_ch; ++i) free(ch[i].idx);
	free(ch); free(used); free(cand);
	for (s = 0; s < 2; ++s) free(f[s]), free(p[s]);
}

static void qc_acc_merge(qc_acc_t *d, const qc_acc_t *x)
{
	int64_t i;
	d->n_pts += x->n_pts, d->n_chain += x->n_chain, d->n_chain_inv += x->n_chain_inv, d->n_chained_anchor += x->n_chained_anchor;
	d->ins_n += x->ins_n, d->ins_bp += x->ins_bp, d->del_n += x->del_n, d->del_bp += x->del_bp;
	if (x->ins_max > d->ins_max) d->ins_max = x->ins_max;
	if (x->del_max > d->del_max) d->del_max = x->del_max;
	d->tight_bp += x->tight_bp, d->tight_present += x->tight_present, d->tight_missing += x->tight_missing;
	for (i = 0; i < x->n_ivl; ++i) qc_add_ivl(d, x->ivl[i].st, x->ivl[i].en, x->ivl[i].cls);
	d->b.pen += x->b.pen;
	d->b.aln += x->b.aln, d->b.snp += x->b.snp, d->b.rep_n += x->b.rep_n, d->b.snp_d10 += x->b.snp_d10, d->b.snp_d40 += x->b.snp_d40;
	d->b.ins_n += x->b.ins_n, d->b.ins_bp += x->b.ins_bp, d->b.del_n += x->b.del_n, d->b.del_bp += x->b.del_bp;
	if (x->b.ins_max > d->b.ins_max) d->b.ins_max = x->b.ins_max;
	if (x->b.del_max > d->b.del_max) d->b.del_max = x->b.del_max;
	if (x->b.hist) {
		if (d->b.hist == 0) d->b.hist = (int64_t*)calloc(2 * QA_HIST, sizeof(int64_t));
		for (i = 0; i < 2 * QA_HIST; ++i) d->b.hist[i] += x->b.hist[i];
	}
}

static void qc_worker(void *data, long sx, int tid) // one assembly sequence per job
{
	qc_ctx_t *q = (qc_ctx_t*)data;
	int64_t n = q->sn[sx], i, i0;
	int32_t t = q->seq_taxon[sx];
	rb3_liftpt_t *tmp;
	qc_pt_t *pts;
	qa_buf_t qb;
	(void)tid;
	if (t < 0 || n == 0) return;
	memset(&qb, 0, sizeof(qb));
	qb.dump = (qc_var_fp != 0 && q->seq != 0);
	tmp = (rb3_liftpt_t*)malloc(n * sizeof(rb3_liftpt_t));
	pts = (qc_pt_t*)malloc(n * sizeof(qc_pt_t));
	memcpy(tmp, q->sp[sx], n * sizeof(rb3_liftpt_t));
	qsort(tmp, n, sizeof(rb3_liftpt_t), qc_cmp_lpt);
	for (i0 = 0, i = 1; i <= n; ++i) {
		if (i == n || tmp[i].rsid != tmp[i0].rsid) {
			int64_t j;
			int32_t r = q->seq_ref[tmp[i0].rsid];
			if (r >= 0) {
				qc_acc_t loc;
				memset(&loc, 0, sizeof(loc));
				for (j = i0; j < i; ++j) pts[j - i0].r = tmp[j].rpos, pts[j - i0].c = tmp[j].cpos;
				qc_chain_group(q, &loc, (int32_t)sx, tmp[i0].rsid, i - i0, pts, &qb);
				pthread_mutex_lock(&qc_acc_lock);
				qc_acc_merge(&q->acc[(int64_t)t * q->n_ref + r], &loc);
				pthread_mutex_unlock(&qc_acc_lock);
				free(loc.ivl); free(loc.b.hist);
			}
			i0 = i;
		}
	}
	free(tmp); free(pts);
	qa_buf_free(&qb);
}

static int64_t qc_union(const qc_acc_t *a, uint32_t cls_mask, qc_ivl_t *buf)
{
	int64_t i, n = 0, tot = 0, st = -1, en = -1;
	for (i = 0; i < a->n_ivl; ++i)
		if (cls_mask >> a->ivl[i].cls & 1) buf[n++] = a->ivl[i];
	qsort(buf, n, sizeof(qc_ivl_t), qc_cmp_ivl);
	for (i = 0; i < n; ++i) {
		if (buf[i].st > en) {
			if (en > st) tot += en - st;
			st = buf[i].st, en = buf[i].en;
		} else if (buf[i].en > en) en = buf[i].en;
	}
	if (en > st) tot += en - st;
	return tot;
}

static void qc_print_row(FILE *fp, const char *taxon, const char *chrom, int64_t len, int64_t n_anch,
						 const qc_acc_t *a, int64_t mapped, int64_t inv, int64_t other, int64_t scaf, int32_t k)
{
	double fi = a->tight_present + a->tight_missing > 0? (double)a->tight_present / (a->tight_present + a->tight_missing) : 0.0;
	double div = fi > 0.0? 1.0 - pow(fi, 1.0 / k) : 1.0;
	const qa_stat_t *bs = &a->b;
	int64_t q1 = 0, q2 = 0, q3 = 0, ni = bs->ins_n + bs->del_n, cum = 0, z;
	if (bs->hist && ni > 0) { // indel-size quartiles over insertions and deletions together
		for (z = 1; z < QA_HIST; ++z) {
			int64_t c0 = cum;
			cum += bs->hist[z] + bs->hist[QA_HIST + z];
			if (!q1 && cum * 4 >= ni) q1 = z;
			if (!q2 && cum * 2 >= ni) q2 = z;
			if (!q3 && cum * 4 >= 3 * ni) q3 = z;
			(void)c0;
		}
	}
	fprintf(fp, "%s\t%s\t%ld\t%ld\t%ld\t%ld\t%.6f\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%.6f\t%ld\t%ld\t%.6f\t%.6f"
			"\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%.6f\t%.6f\t%.6f\t%.3f\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\n",
			taxon, chrom, (long)len, (long)n_anch, (long)a->n_pts, (long)mapped, len? (double)mapped / len : 0.0,
			(long)inv, (long)other, (long)scaf, (long)(len - mapped), (long)a->n_chain, (long)a->n_chain_inv,
			(long)a->ins_n, (long)a->ins_bp, (long)a->ins_max, (long)a->del_n, (long)a->del_bp, (long)a->del_max,
			(long)a->tight_bp, len? (double)a->tight_bp / len : 0.0, (long)a->tight_present, (long)a->tight_missing, fi, div,
			(long)bs->snp, (long)ni, (long)bs->ins_n, (long)bs->del_n, (long)bs->ins_bp, (long)bs->del_bp,
			len? (double)bs->aln / len : 0.0, len? (double)bs->del_bp / len : 0.0, len? (double)bs->ins_bp / len : 0.0,
			ni? (double)(bs->ins_bp + bs->del_bp) / ni : 0.0, (long)q1, (long)q2, (long)q3,
			(long)(bs->ins_max > bs->del_max? bs->ins_max : bs->del_max), (long)bs->rep_n, (long)bs->snp_d10, (long)bs->snp_d40);
}


/* Shared driver: sid = all sequences (reference ones start with ref_prefix), sp/sn = the
 * liftover points of each assembly sequence. any_in (optional, indexed by reference order)
 * marks the anchorable stride bins used as the divergence denominator; NULL derives it from
 * the points (panel mode: a bin is anchorable if any assembly carries its k-mer). */
static int qc_run(const qc_opt_t *opt, const rb3_sid_t *sid, const char *ref_prefix,
				  const rb3_liftpt_t **sp, const int64_t *sn, uint8_t **any_in, const uint8_t **seqs, int n_threads, FILE *fp, int print_header)
{
	qc_ctx_t q;
	char **taxa = 0;
	int32_t m_taxa = 0, t, r;
	int64_t sx, plen, i, max_ivl = 0;
	qc_ivl_t *buf;
	uint8_t **any;

	memset(&q, 0, sizeof(q));
	q.opt = opt, q.sid = sid, q.sp = sp, q.sn = sn, q.seq = seqs;
	q.seq_taxon = (int32_t*)malloc(sid->n_seq * sizeof(int32_t));
	q.seq_ref = (int32_t*)malloc(sid->n_seq * sizeof(int32_t));
	plen = strlen(ref_prefix);
	for (sx = 0; sx < sid->n_seq; ++sx) {
		const char *nm = sid->name[sx], *u = strchr(nm, '_');
		int32_t l = u? (int32_t)(u - nm) : (int32_t)strlen(nm);
		q.seq_taxon[sx] = q.seq_ref[sx] = -1;
		if (strncmp(nm, ref_prefix, plen) == 0) { q.seq_ref[sx] = q.n_ref++; continue; }
		for (t = q.n_taxa - 1; t >= 0; --t) // taxa are contiguous in practice; scan back
			if ((int32_t)strlen(taxa[t]) == l && strncmp(taxa[t], nm, l) == 0) break;
		if (t < 0) {
			if (q.n_taxa == m_taxa) m_taxa = m_taxa? m_taxa * 2 : 32, taxa = (char**)realloc(taxa, m_taxa * sizeof(char*));
			taxa[q.n_taxa] = (char*)calloc(l + 1, 1);
			memcpy(taxa[q.n_taxa], nm, l);
			t = q.n_taxa++;
		}
		q.seq_taxon[sx] = t;
	}
	if (q.n_ref == 0) { fprintf(stderr, "ERROR: no sequence starts with '%s'\n", ref_prefix); return 1; }
	if (any_in == 0 && strchr(ref_prefix, '_')) // asmqc: a reference taxon containing '_' (e.g. B73_v5_chr1) breaks chromosome matching
		for (sx = 0; sx < sid->n_seq; ++sx)
			if (q.seq_ref[sx] >= 0 && !qc_is_chr(qc_suffix(sid->name[sx]))) {
				fprintf(stderr, "[W::%s] --ref-prefix '%s' contains '_': reference '%s' is read as taxon + chromosome '%s' (split at the first '_'), "
						"which matches no assembly chromosome; taxon names must not contain '_'\n", __func__, ref_prefix, sid->name[sx], qc_suffix(sid->name[sx]));
				break;
			}
	q.taxa = taxa, q.ref_plen = (int32_t)plen;

	q.ref_nb = (int64_t*)calloc(q.n_ref, sizeof(int64_t));
	q.ref_cum = (int32_t**)calloc(q.n_ref, sizeof(int32_t*));
	for (sx = 0; sx < sid->n_seq; ++sx)
		if (q.seq_ref[sx] >= 0) q.ref_nb[q.seq_ref[sx]] = sid->len[sx] / opt->stride + 1;
	if (any_in == 0) { // panel-anchorable reference stride bins: any assembly carries the anchor
		int64_t n_off = 0, n_all = 0;
		any = (uint8_t**)calloc(q.n_ref, sizeof(uint8_t*));
		for (r = 0; r < q.n_ref; ++r) any[r] = (uint8_t*)calloc(q.ref_nb[r], 1);
		for (sx = 0; sx < sid->n_seq; ++sx) {
			const rb3_liftpt_t *lp = sp[sx];
			for (i = 0; i < sn[sx]; ++i) {
				int32_t rr = lp[i].rsid >= 0 && lp[i].rsid < sid->n_seq? q.seq_ref[lp[i].rsid] : -1;
				if (rr < 0) continue;
				++n_all;
				if (lp[i].rpos % opt->stride != 0) ++n_off;
				if (lp[i].rpos / opt->stride < q.ref_nb[rr]) any[rr][lp[i].rpos / opt->stride] = 1;
			}
		}
		if (n_off > 0)
			fprintf(stderr, "[W::%s] %ld of %ld points are off the -s %d grid; is -s the stride the map was built with?\n",
					__func__, (long)n_off, (long)n_all, opt->stride);
		fprintf(stderr, "[M::%s] %ld liftover points, %d assemblies, %d reference sequences\n", __func__, (long)n_all, q.n_taxa, q.n_ref);
	} else any = any_in;
	for (r = 0; r < q.n_ref; ++r) {
		q.ref_cum[r] = (int32_t*)malloc((q.ref_nb[r] + 1) * sizeof(int32_t));
		q.ref_cum[r][0] = 0;
		for (i = 0; i < q.ref_nb[r]; ++i) q.ref_cum[r][i + 1] = q.ref_cum[r][i] + (any[r][i] != 0);
	}
	if (any_in == 0) {
		for (r = 0; r < q.n_ref; ++r) free(any[r]);
		free(any);
	}

	q.acc = (qc_acc_t*)calloc((int64_t)q.n_taxa * q.n_ref, sizeof(qc_acc_t));
	kt_for(n_threads, qc_worker, &q, sid->n_seq);
	if (qc_gvcf_dir && seqs && qc_gvcf_finish(&q) != 0) return 1;
	free(q.gp);

	// report
	for (i = 0; i < (int64_t)q.n_taxa * q.n_ref; ++i)
		if (q.acc[i].n_ivl > max_ivl) max_ivl = q.acc[i].n_ivl;
	buf = (qc_ivl_t*)malloc((max_ivl + 1) * sizeof(qc_ivl_t));
	if (print_header) fprintf(fp, "taxon\tchrom\tref_len\tn_anchorable\tn_pts\tmapped_bp\tfrac_mapped\tinv_bp\tother_chr_bp\tscaf_bp\tgap_bp"
		   "\tn_chain\tn_chain_inv\tins_n\tins_bp_lb\tins_max\tdel_n\tdel_bp_lb\tdel_max"
		   "\ttight_bp\tfrac_tight\ttight_present\ttight_missing\tfrac_intact\tdiv_est"
		   "\tnumSNPs\tnumIndels\tnumIns\tnumDel\tnumBasesInserted\tnumBasesDeleted\tpercentRefAligned\tpercentRefDeleted"
		   "\tpercentRefInserted\tmeanIndelSize\tlowerQuartileIndelSize\tmedianIndelSize\tupperQuartileIndelSize\tlargestIndel\tnumReplacements"
		   "\tnumSNPs_localMismatch10\tnumSNPs_localMismatch40\n");
	for (t = 0; t < q.n_taxa; ++t) {
		qc_acc_t tot;
		int64_t tl = 0, tanch = 0, tm = 0, tinv = 0, toth = 0, tsc = 0;
		memset(&tot, 0, sizeof(tot));
		for (sx = 0; sx < sid->n_seq; ++sx) {
			qc_acc_t *a;
			int64_t m, inv, oth, sc;
			if ((r = q.seq_ref[sx]) < 0) continue;
			a = &q.acc[(int64_t)t * q.n_ref + r];
			m = qc_union(a, 1u<<QC_SYN_FWD | 1u<<QC_SYN_INV, buf);
			inv = qc_union(a, 1u<<QC_SYN_INV, buf);
			oth = qc_union(a, 1u<<QC_OTHER, buf);
			sc = qc_union(a, 1u<<QC_SCAF, buf);
			qc_print_row(fp, taxa[t], sid->name[sx], sid->len[sx], q.ref_cum[r][q.ref_nb[r]], a, m, inv, oth, sc, opt->k);
			tl += sid->len[sx], tanch += q.ref_cum[r][q.ref_nb[r]], tm += m, tinv += inv, toth += oth, tsc += sc;
			{ qc_acc_t tmp_a = *a; tmp_a.n_ivl = 0; qc_acc_merge(&tot, &tmp_a); } // intervals are not needed for ALL
		}
		qc_print_row(fp, taxa[t], "ALL", tl, tanch, &tot, tm, tinv, toth, tsc, opt->k);
		if (toth + tsc > 0 && tm * 10 < toth + tsc) { // names most likely do not match (stderr only)
			int64_t ra = -1, as = -1;
			for (sx = 0; sx < sid->n_seq && (ra < 0 || as < 0); ++sx) {
				if (ra < 0 && q.seq_ref[sx] >= 0) ra = sx;
				if (as < 0 && q.seq_taxon[sx] == t) as = sx;
			}
			fprintf(stderr, "[W::%s] %s: %ld bp in same-chromosome chains but %ld bp on other chromosomes / scaffolds; chromosomes are "
					"matched by the text after the first '_' ('%s' -> '%s', '%s' -> '%s'): check that chromosome names agree and taxon names have no '_'\n",
					__func__, taxa[t], (long)tm, (long)(toth + tsc), sid->name[ra], qc_suffix(sid->name[ra]), sid->name[as], qc_suffix(sid->name[as]));
		}
		free(tot.ivl); free(tot.b.hist);
	}
	free(buf);

	for (i = 0; i < (int64_t)q.n_taxa * q.n_ref; ++i) free(q.acc[i].ivl), free(q.acc[i].b.hist);
	for (r = 0; r < q.n_ref; ++r) free(q.ref_cum[r]);
	for (t = 0; t < q.n_taxa; ++t) free(taxa[t]);
	free(q.acc); free(q.ref_cum); free(q.ref_nb); free(taxa);
	free(q.seq_taxon); free(q.seq_ref);
	return 0;
}

static ko_longopt_t qc_long_options[] = {
	{ "ref-prefix",  ko_required_argument, 301 },
	{ "max-gap",     ko_required_argument, 302 },
	{ "min-span",    ko_required_argument, 303 },
	{ "tight-gap",   ko_required_argument, 304 },
	{ "tight-diag",  ko_required_argument, 305 },
	{ "max-gap-off", ko_required_argument, 306 },
	{ "ref-name",    ko_required_argument, 307 },
	{ "chains",      ko_required_argument, 308 },
	{ "block-diag",  ko_required_argument, 309 },
	{ "variants",    ko_required_argument, 310 },
	{ "gvcf",        ko_required_argument, 311 },
	{ "homology",    ko_no_argument,       312 },
	{ "homology-len", ko_required_argument, 313 },
	{ "homology-id", ko_required_argument, 314 },
	{ "homology-k",  ko_required_argument, 315 },
	{ 0, 0, 0 }
};

static void qc_opt_init(qc_opt_t *opt)
{
	memset(opt, 0, sizeof(qc_opt_t));
	opt->k = 100, opt->stride = 2000, opt->h = 50, opt->min_anchor = 3;
	opt->max_gap = 3000000, opt->max_gap_off = 1000000, opt->min_span = 1000, opt->tight_gap = 1000, opt->tight_diag = 20, opt->block_diag = 10000;
}

// returns 0 if the option was consumed, -1 otherwise
static int qc_opt_parse1(qc_opt_t *opt, int c, const char *arg, int *n_threads, char **ref_prefix)
{
	if (c == 'k') opt->k = atoi(arg);
	else if (c == 's') opt->stride = (int32_t)rb3_parse_num(arg);
	else if (c == 't') *n_threads = atoi(arg);
	else if (c == 'h') opt->h = atoi(arg);
	else if (c == 'n') opt->min_anchor = atoi(arg);
	else if (c == 301 || c == 307) *ref_prefix = (char*)arg;
	else if (c == 302) opt->max_gap = rb3_parse_num(arg);
	else if (c == 303) opt->min_span = rb3_parse_num(arg);
	else if (c == 304) opt->tight_gap = rb3_parse_num(arg);
	else if (c == 305) opt->tight_diag = rb3_parse_num(arg);
	else if (c == 306) opt->max_gap_off = rb3_parse_num(arg);
	else if (c == 309) opt->block_diag = rb3_parse_num(arg);
	else if (c == 310) {
		qc_var_fp = fopen(arg, "w");
		if (qc_var_fp == 0) { fprintf(stderr, "ERROR: cannot write '%s'\n", arg); exit(1); }
		fprintf(qc_var_fp, "#asm_seq\tref_seq\tpos(1-based)\ttype\tref|ref_len\talt|asm_len\textra\n");
	}
	else if (c == 311) qc_gvcf_dir = (char*)arg;
	else if (c == 312) qa_homo_on = 1;
	else if (c == 313) qa_homo_len = rb3_parse_num(arg);
	else if (c == 314) qa_homo_id = atof(arg);
	else if (c == 315) qa_homo_k = atoi(arg);
	else if (c == 308) {
		qc_chain_fp = fopen(arg, "w");
		if (qc_chain_fp == 0) { fprintf(stderr, "ERROR: cannot write '%s'\n", arg); exit(1); }
		fprintf(qc_chain_fp, "ref_seq\tref_start\tref_end\tasm_seq\tasm_start\tasm_end\tstrand\tn_anchor\tclass\n");
	}
	else return -1;
	return 0;
}

static void qc_opt_usage(const qc_opt_t *opt, int n_threads)
{
	fprintf(stderr, "  -k INT          anchor k-mer length [%d]\n", opt->k);
	fprintf(stderr, "  -s NUM          anchor stride on the reference [%d]\n", opt->stride);
	fprintf(stderr, "  -t INT          threads [%d]\n", n_threads);
	fprintf(stderr, "  -h INT          chaining look-back in anchors [%d]\n", opt->h);
	fprintf(stderr, "  -n INT          min anchors per chain [%d]\n", opt->min_anchor);
	fprintf(stderr, "  --block-diag NUM  max |asm gap - ref gap| between anchors of one block [%ld]\n", (long)opt->block_diag);
	fprintf(stderr, "  --max-gap NUM   max reference/assembly gap between blocks of a syntenic chain [%ld]\n", (long)opt->max_gap);
	fprintf(stderr, "  --max-gap-off NUM  same, for chains to other chromosomes / scaffolds [%ld]\n", (long)opt->max_gap_off);
	fprintf(stderr, "  --min-span NUM  min reference span of a kept chain [%ld]\n", (long)opt->min_span);
	fprintf(stderr, "  --chains FILE   also write every kept chain (reference span, assembly span, strand, class)\n");
	fprintf(stderr, "  --variants FILE (asmqc-fa) also write every SNP and replaced segment on the reference\n");
	fprintf(stderr, "  --homology      inside replaced segments, align diverged homologous blocks (k-mer chains incl. repeats)\n");
	fprintf(stderr, "                  instead of calling them deleted+inserted [off]\n");
	fprintf(stderr, "  --homology-len NUM / --homology-id FLOAT / --homology-k INT  block floors and k [%ld / %.2f / %d]\n", (long)qa_homo_len, qa_homo_id, qa_homo_k);
	fprintf(stderr, "  --gvcf DIR      (asmqc-fa) write DIR/<taxon>.g.vcf per assembly: SNP/indel records + reference blocks of\n");
	fprintf(stderr, "                  every aligned base (syntenic chains only; unaligned bases are left uncovered = missing)\n");
	fprintf(stderr, "  --tight-gap NUM / --tight-diag NUM  collinear-interval limits for the divergence estimate [%ld/%ld]\n",
			(long)opt->tight_gap, (long)opt->tight_diag);
}

int main_asmqc(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	qc_opt_t opt;
	char *ref_prefix = 0;
	int32_t c, n_threads = 4, ret, k_set = 0, s_set = 0;
	int64_t sx;
	rb3_lift_t *lf;
	rb3_sid_t *sid;
	const rb3_liftpt_t **sp;
	int64_t *sn;

	qc_opt_init(&opt);
	while ((c = ketopt(&o, argc, argv, 1, "k:s:t:h:n:", qc_long_options)) >= 0) {
		if (c == 'k') k_set = 1;
		else if (c == 's') s_set = 1;
		qc_opt_parse1(&opt, c, o.arg, &n_threads, &ref_prefix);
	}
	if (argc - o.ind < 2 || ref_prefix == 0) {
		fprintf(stderr, "Usage: ropebwt3 asmqc --ref-prefix=STR [options] <idx.lift> <idx.fmd.len.gz>\n");
		fprintf(stderr, "Options (LIFT\\2 stores k and stride; pass -k/-s explicitly for legacy LIFT\\1):\n");
		qc_opt_usage(&opt, n_threads);
		return 1;
	}
	lf = rb3_lift_restore_mmap(argv[o.ind], 1);
	if (lf == 0) { fprintf(stderr, "ERROR: failed to read liftover map '%s'\n", argv[o.ind]); return 1; }
	if (!k_set && rb3_lift_k(lf) > 0) opt.k = rb3_lift_k(lf);
	if (!s_set && rb3_lift_stride(lf) > 0) opt.stride = rb3_lift_stride(lf);
	sid = rb3_sid_read(argv[o.ind + 1]);
	if (sid == 0) { fprintf(stderr, "ERROR: failed to read sequence list '%s'\n", argv[o.ind + 1]); return 1; }
	if (sid->n_seq != rb3_lift_n_seq(lf)) {
		fprintf(stderr, "ERROR: %ld sequences in '%s' but %ld in the liftover map\n", (long)sid->n_seq, argv[o.ind + 1], (long)rb3_lift_n_seq(lf));
		return 1;
	}
	sp = (const rb3_liftpt_t**)malloc(sid->n_seq * sizeof(rb3_liftpt_t*));
	sn = (int64_t*)malloc(sid->n_seq * sizeof(int64_t));
	for (sx = 0; sx < sid->n_seq; ++sx) sp[sx] = rb3_lift_seq_points(lf, sx, &sn[sx]);
	ret = qc_run(&opt, sid, ref_prefix, sp, sn, 0, 0, n_threads, stdout, 1);
	if (qc_chain_fp) fclose(qc_chain_fp), qc_chain_fp = 0;
	free(sp); free(sn);
	rb3_sid_destroy(sid);
	rb3_lift_destroy(lf);
	return ret;
}

/* ---- asmqc-fa: pairwise mode straight from FASTA, no index build ---------
 *
 * Reproduces the anchors `ropebwt3 lift` would produce for an index holding just the
 * reference and one assembly: every reference k-mer at offset i*stride (no N) that occurs
 * exactly once in the reference (both strands) and exactly once in the assembly (both
 * strands) becomes a point (cpos = forward-strand start in the assembly). Occurrences are
 * found with a polynomial rolling hash over both strands and verified base by base. The
 * reference anchor table and its uniqueness are computed once and reused for every
 * assembly given on the command line. The divergence denominator is "unique in the
 * reference" (there is no panel), so div_est is not directly comparable to panel mode.
 */

#define QF_B 0x9E3779B97F4A7C15ULL

typedef struct {
	uint64_t h;           // forward hash of the reference k-mer
	int64_t rpos, cpos;   // reference / assembly forward-strand start
	int32_t rsid, csid;   // sequence index (combined name space)
	uint32_t rocc, cocc;  // occurrences in reference / assembly (both strands)
} qf_anc_t;

typedef struct {
	int32_t n, m;
	char **name;          // "<taxon>_<label>"
	int64_t *len;
	uint8_t **seq;        // nt6 (1..4 = ACGT, else break)
} qf_seqs_t;

typedef struct {
	int32_t sidx;
	int64_t st, en;
} qf_tile_t;

typedef struct {
	int32_t k;
	uint64_t bk1, binv;   // B^(k-1), B^-1 (mod 2^64)
	uint64_t mask;
	uint64_t *slot;       // tagged open-addressing table: (upper32(h)<<32)|idx, UINT64_MAX = empty
	qf_anc_t *a;
	int64_t n;
	const qf_seqs_t *ref; // reference sequences (rsid = index in ref)
	const qf_seqs_t *cur; // sequences being scanned
	const qf_tile_t *tiles;
	int32_t csid_off;     // combined-space index of cur->seq[0]
	int is_ref_scan;
} qf_tab_t;

#define QF_TILE 8000000LL

static uint64_t qf_hash_fwd(const uint8_t *s, int32_t k)
{
	uint64_t h = 0;
	int32_t j;
	for (j = 0; j < k; ++j) h = h * QF_B + s[j];
	return h;
}

static inline int64_t qf_find(const qf_tab_t *T, uint64_t h, int64_t from)
{ // next anchor with hash h, starting at probe slot `from`; returns slot or -1.
  // 32-bit hash tag packed in upper half of slot eliminates >99.99999% of miss DRAM fetches into T->a.
	int64_t x;
	uint64_t tag = h >> 32;
	for (x = from & T->mask;; x = (x + 1) & T->mask) {
		uint64_t e = T->slot[x];
		if (e == UINT64_MAX) return -1;
		if ((e >> 32) == tag && T->a[(uint32_t)e].h == h) return x;
	}
}

static void qf_hit(qf_tab_t *T, int32_t sidx, const uint8_t *s, int64_t st, uint64_t h, int is_rc)
{
	int64_t x = (int64_t)(h ^ (h >> 29));
	int64_t sl;
	for (sl = qf_find(T, h, x); sl >= 0; sl = qf_find(T, h, sl + 1)) {
		qf_anc_t *e = &T->a[(uint32_t)T->slot[sl]];
		const uint8_t *r = T->ref->seq[e->rsid] + e->rpos;
		int32_t j, k = T->k, ok = 1;
		if (!is_rc) { for (j = 0; j < k; ++j) if (s[st + j] != r[j]) { ok = 0; break; } }
		else { for (j = 0; j < k; ++j) if (s[st + j] != 5 - r[k - 1 - j]) { ok = 0; break; } }
		if (!ok) continue;
		if (T->is_ref_scan) __sync_fetch_and_add(&e->rocc, 1);
		else if (__sync_fetch_and_add(&e->cocc, 1) == 0) e->cpos = st, e->csid = T->csid_off + sidx;
	}
}

static void qf_scan_worker(void *data, long tidx, int tid)
{
	qf_tab_t *T = (qf_tab_t*)data;
	int32_t sidx = T->tiles[tidx].sidx;
	const uint8_t *s = T->cur->seq[sidx];
	int64_t i, st = T->tiles[tidx].st, en = T->tiles[tidx].en;
	int32_t k = T->k, l = 0;
	uint64_t h = 0, hr = 0, p = 1;
	(void)tid;
	for (i = st; i < en; ++i) {
		uint8_t c = s[i];
		if (c < 1 || c > 4) { l = 0, h = hr = 0, p = 1; continue; }
		if (l < k) {
			h = h * QF_B + c;
			hr += (uint64_t)(5 - c) * p, p *= QF_B;
			++l;
		} else {
			uint8_t o = s[i - k];
			h = (h - o * T->bk1) * QF_B + c;
			hr = (hr - (uint64_t)(5 - o)) * T->binv + (uint64_t)(5 - c) * T->bk1;
		}
		if (l == k) {
			qf_hit(T, sidx, s, i - k + 1, h, 0);
			qf_hit(T, sidx, s, i - k + 1, hr, 1);
		}
	}
}

static void qf_scan(qf_tab_t *T, const qf_seqs_t *ss, int32_t csid_off, int is_ref, int n_threads)
{
	int32_t s;
	int64_t nt = 0, mt = 0;
	qf_tile_t *tiles = 0;
	for (s = 0; s < ss->n; ++s) {
		int64_t len = ss->len[s], p;
		if (len < T->k) continue;
		for (p = 0; p + T->k <= len; p += QF_TILE) {
			int64_t en = p + QF_TILE + T->k - 1;
			if (en > len) en = len;
			if (nt == mt) {
				mt = mt? mt << 1 : 64;
				tiles = (qf_tile_t*)realloc(tiles, (size_t)mt * sizeof(qf_tile_t));
			}
			tiles[nt].sidx = s, tiles[nt].st = p, tiles[nt].en = en;
			++nt;
		}
	}
	T->cur = ss, T->tiles = tiles, T->csid_off = csid_off, T->is_ref_scan = is_ref;
	if (nt > 0) kt_for(n_threads, qf_scan_worker, T, nt);
	free(tiles);
	T->tiles = 0;
}

static void qf_build_table(qf_tab_t *T, const qf_seqs_t *ref, int32_t k, int32_t stride)
{
	int64_t m = 0, i, cap = 1;
	int32_t r;
	uint64_t x;
	T->k = k, T->ref = ref;
	for (r = 0; r < ref->n; ++r) if (ref->len[r] >= k) m += (ref->len[r] - k) / stride + 1;
	T->a = (qf_anc_t*)calloc(m > 0? m : 1, sizeof(qf_anc_t));
	for (r = 0; r < ref->n; ++r) {
		for (i = 0; i + k <= ref->len[r]; i += stride) {
			const uint8_t *q = ref->seq[r] + i;
			int32_t j;
			for (j = 0; j < k; ++j) if (q[j] < 1 || q[j] > 4) break;
			if (j < k) continue;
			T->a[T->n].h = qf_hash_fwd(q, k), T->a[T->n].rpos = i, T->a[T->n].rsid = r, T->a[T->n].csid = -1;
			T->n++;
		}
	}
	while (cap < T->n * 2) cap <<= 1;
	T->mask = cap - 1;
	T->slot = (uint64_t*)malloc((size_t)cap * sizeof(uint64_t));
	for (i = 0; i < cap; ++i) T->slot[i] = UINT64_MAX;
	for (i = 0; i < T->n; ++i) {
		uint64_t h = T->a[i].h;
		for (x = (h ^ (h >> 29)) & T->mask; T->slot[x] != UINT64_MAX; x = (x + 1) & T->mask) {}
		T->slot[x] = ((h >> 32) << 32) | (uint32_t)i;
	}
	for (x = 1, i = 0; i < k - 1; ++i) x *= QF_B;
	T->bk1 = x;
	for (x = QF_B, i = 0; i < 6; ++i) x *= 2 - QF_B * x; // Newton: inverse mod 2^64
	T->binv = x;
}

static char *qf_taxon_from_path(const char *fn)
{
	const char *b = strrchr(fn, '/');
	char *t, *p;
	b = b? b + 1 : fn;
	t = strdup(b);
	if ((p = strchr(t, '.')) != 0) *p = 0;
	if ((p = strstr(t, "_renamed")) != 0 && p[8] == 0) *p = 0;
	for (p = t; *p; ++p) if (*p == '_') *p = '-'; // '_' separates taxon from chromosome label
	return t;
}

static int qf_load(const char *fn, const char *taxon, qf_seqs_t *ss)
{
	rb3_seqio_t *fp = rb3_seq_open(fn, 0);
	const char *nm;
	char *s;
	int64_t len;
	size_t tl = strlen(taxon);
	if (fp == 0) return -1;
	while ((s = rb3_seq_read1(fp, &len, &nm)) != 0) {
		const char *lab = nm;
		char *full;
		if (len > INT32_MAX) { // rb3_sid_t lengths and the gVCF's ASM_Start / ASM_End (VCF Integer) are 32-bit
			fprintf(stderr, "ERROR: sequence '%s' in '%s' is %ld bp, longer than the supported %d bp\n", nm, fn, (long)len, INT32_MAX);
			rb3_seq_close(fp);
			return -1;
		}
		// strip an existing "<taxon>_" prefix (case of PHG-renamed FASTAs); the taxon's '-' matches '_' in the
		// header, since qf_taxon_from_path turned '_' into '-' ("GEMS_0219.fa" + ">GEMS_0219_chr1" -> chr1)
		if (strlen(nm) > tl && nm[tl] == '_') {
			size_t j;
			for (j = 0; j < tl; ++j)
				if (nm[j] != taxon[j] && !(nm[j] == '_' && taxon[j] == '-')) break;
			if (j == tl) lab = nm + tl + 1;
		}
		if (ss->n == ss->m) {
			ss->m = ss->m? ss->m * 2 : 64;
			ss->name = (char**)realloc(ss->name, ss->m * sizeof(char*));
			ss->len = (int64_t*)realloc(ss->len, ss->m * sizeof(int64_t));
			ss->seq = (uint8_t**)realloc(ss->seq, ss->m * sizeof(uint8_t*));
		}
		full = (char*)malloc(tl + strlen(lab) + 2);
		sprintf(full, "%s_%s", taxon, lab);
		ss->name[ss->n] = full, ss->len[ss->n] = len;
		ss->seq[ss->n] = (uint8_t*)malloc(len + 1);
		memcpy(ss->seq[ss->n], s, len);
		rb3_char2nt6(len, ss->seq[ss->n]);
		ss->n++;
	}
	rb3_seq_close(fp);
	return 0;
}

static void qf_seqs_free(qf_seqs_t *ss)
{
	int32_t i;
	for (i = 0; i < ss->n; ++i) free(ss->name[i]), free(ss->seq[i]);
	free(ss->name); free(ss->len); free(ss->seq);
	memset(ss, 0, sizeof(*ss));
}

/* One assembly against the prepared reference table T: anchors, chains, base-level comparison, outputs.
 * as: the assembly's sequences named "<taxon>_<label>". */
static int qf_process(const qc_opt_t *opt, qf_tab_t *T, const qf_seqs_t *ref, uint8_t **any, const char *ref_pfx,
					  const char *taxon, const qf_seqs_t *as, int n_threads, int *header_done, double t0)
{
	rb3_sid_t sid;
	const rb3_liftpt_t **sp;
	int64_t *sn, np = 0, i;
	rb3_liftpt_t *pt;
	int32_t s, n_all;
	int ret;
	for (i = 0; i < T->n; ++i) T->a[i].cocc = 0, T->a[i].csid = -1;
	qf_scan(T, as, ref->n, 0, n_threads);
	// combined name space: reference sequences, then this assembly's
	n_all = ref->n + as->n;
	memset(&sid, 0, sizeof(sid));
	sid.n_seq = n_all;
	sid.name = (char**)malloc(n_all * sizeof(char*));
	sid.len = (int32_t*)malloc(n_all * sizeof(int32_t));
	for (s = 0; s < ref->n; ++s) sid.name[s] = ref->name[s], sid.len[s] = (int32_t)ref->len[s];
	for (s = 0; s < as->n; ++s) sid.name[ref->n + s] = as->name[s], sid.len[ref->n + s] = (int32_t)as->len[s];
	sn = (int64_t*)calloc(n_all, sizeof(int64_t));
	for (i = 0; i < T->n; ++i)
		if (T->a[i].rocc == 1 && T->a[i].cocc == 1) sn[T->a[i].csid]++, ++np;
	pt = (rb3_liftpt_t*)malloc((np > 0? np : 1) * sizeof(rb3_liftpt_t));
	sp = (const rb3_liftpt_t**)malloc(n_all * sizeof(rb3_liftpt_t*));
	{
		int64_t *fill = (int64_t*)calloc(n_all + 1, sizeof(int64_t));
		for (s = 0; s < n_all; ++s) fill[s + 1] = fill[s] + sn[s];
		for (s = 0; s < n_all; ++s) sp[s] = pt + fill[s];
		for (i = 0; i < T->n; ++i)
			if (T->a[i].rocc == 1 && T->a[i].cocc == 1) {
				rb3_liftpt_t *p = &pt[fill[T->a[i].csid]++];
				p->cpos = (uint32_t)T->a[i].cpos, p->rpos = (uint32_t)T->a[i].rpos, p->csid = T->a[i].csid, p->rsid = T->a[i].rsid;
			}
		free(fill);
	}
	fprintf(stderr, "[M::%s::%.1f] %s: %d sequences, %ld anchors unique in both\n", __func__, rb3_realtime() - t0, taxon, as->n, (long)np);
	{
		const uint8_t **seqs = (const uint8_t**)malloc(n_all * sizeof(uint8_t*));
		for (s = 0; s < ref->n; ++s) seqs[s] = ref->seq[s];
		for (s = 0; s < as->n; ++s) seqs[ref->n + s] = as->seq[s];
		ret = qc_run(opt, &sid, ref_pfx, sp, sn, any, seqs, n_threads, stdout, !*header_done);
		free((void*)seqs);
	}
	fflush(stdout);
	*header_done = 1;
	free(pt); free(sp); free(sn); free(sid.name); free(sid.len);
	return ret;
}

// reference table + uniqueness, shared by asmqc-fa and asmqc-idx
static uint8_t **qf_prepare_ref(qc_opt_t *opt, qf_tab_t *T, const qf_seqs_t *ref, int n_threads, double t0)
{
	uint8_t **any;
	int64_t i, n_uniq = 0;
	int32_t r;
	memset(T, 0, sizeof(*T));
	qf_build_table(T, ref, opt->k, opt->stride);
	qf_scan(T, ref, 0, 1, n_threads);
	any = (uint8_t**)calloc(ref->n, sizeof(uint8_t*));
	for (r = 0; r < ref->n; ++r) any[r] = (uint8_t*)calloc(ref->len[r] / opt->stride + 1, 1);
	for (i = 0; i < T->n; ++i)
		if (T->a[i].rocc == 1) any[T->a[i].rsid][T->a[i].rpos / opt->stride] = 1, ++n_uniq;
	fprintf(stderr, "[M::%s::%.1f] %ld stride %d-mers, %ld unique in the reference\n", __func__, rb3_realtime() - t0, (long)T->n, opt->k, (long)n_uniq);
	return any;
}

static void qf_finish(qf_tab_t *T, qf_seqs_t *ref, uint8_t **any, double t0)
{
	int32_t r;
	if (qc_soft_on() >= 2) fprintf(stderr, "[M::asmqc] soft anchors: %ld anchors, %ld next to a problem gap, %ld merged windows tried, %ld anchors dropped\n", (long)qc_soft_n[0], (long)qc_soft_n[1], (long)qc_soft_n[2], (long)qc_soft_n[3]);
	if (qa_homo_on > 0) fprintf(stderr, "[M::asmqc] homology rescue: %ld blocks aligned (%ld reference bp), %ld chains below a floor\n", (long)qa_homo_n[0], (long)qa_homo_n[1], (long)qa_homo_n[2]);
	fprintf(stderr, "[M::asmqc::%.1f] done\n", rb3_realtime() - t0);
	if (qc_chain_fp) fclose(qc_chain_fp), qc_chain_fp = 0;
	if (qc_var_fp) fclose(qc_var_fp), qc_var_fp = 0;
	for (r = 0; r < ref->n; ++r) free(any[r]);
	free(any); free(T->a); free(T->slot);
	qf_seqs_free(ref);
}

int main_asmqc_fa(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	qc_opt_t opt;
	char *ref_name = 0, *ref_taxon, *ref_pfx;
	int32_t c, n_threads = 8, a, ret = 0, header_done = 0;
	qf_seqs_t ref;
	qf_tab_t T;
	uint8_t **any;
	double t0 = rb3_realtime();

	qc_opt_init(&opt);
	qa_env_init();
	opt.stride = 200;
	while ((c = ketopt(&o, argc, argv, 1, "k:s:t:h:n:", qc_long_options)) >= 0)
		qc_opt_parse1(&opt, c, o.arg, &n_threads, &ref_name);
	if (argc - o.ind < 2) {
		fprintf(stderr, "Usage: ropebwt3 asmqc-fa [options] <ref.fa> <asm1.fa> [asm2.fa ...]\n");
		fprintf(stderr, "Pairwise QC of each assembly against the reference straight from FASTA (no index build).\n");
		fprintf(stderr, "Taxon names come from the file names (text before the first '.', '_renamed' dropped).\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  --ref-name STR  reference taxon name; '_' becomes '-' [from the file name]\n");
		qc_opt_usage(&opt, n_threads);
		return 1;
	}
	if (opt.k > 1000 || opt.k < 16) { fprintf(stderr, "ERROR: -k must be in [16,1000]\n"); return 1; }
	ref_taxon = ref_name? strdup(ref_name) : qf_taxon_from_path(argv[o.ind]);
	if (ref_name && strchr(ref_taxon, '_')) { // '_' separates taxon and chromosome: same rule as names from file names
		char *p;
		for (p = ref_taxon; *p; ++p) if (*p == '_') *p = '-';
		fprintf(stderr, "[W::%s] --ref-name '%s' contains '_', which separates the taxon from the chromosome; using '%s'\n", __func__, ref_name, ref_taxon);
	}
	ref_pfx = (char*)malloc(strlen(ref_taxon) + 2);
	sprintf(ref_pfx, "%s_", ref_taxon);
	memset(&ref, 0, sizeof(ref));
	if (qf_load(argv[o.ind], ref_taxon, &ref) < 0 || ref.n == 0) { fprintf(stderr, "ERROR: failed to read '%s'\n", argv[o.ind]); return 1; }
	fprintf(stderr, "[M::%s::%.1f] loaded reference %s: %d sequences\n", __func__, rb3_realtime() - t0, ref_taxon, ref.n);
	any = qf_prepare_ref(&opt, &T, &ref, n_threads, t0);
	for (a = o.ind + 1; a < argc; ++a) {
		qf_seqs_t as;
		char *taxon = qf_taxon_from_path(argv[a]);
		memset(&as, 0, sizeof(as));
		if (strcmp(taxon, ref_taxon) == 0) { fprintf(stderr, "ERROR: assembly '%s' has the reference's taxon name\n", argv[a]); ret = 1; free(taxon); continue; }
		if (qf_load(argv[a], taxon, &as) < 0 || as.n == 0) { fprintf(stderr, "ERROR: failed to read '%s'\n", argv[a]); ret = 1; free(taxon); continue; }
		ret |= qf_process(&opt, &T, &ref, any, ref_pfx, taxon, &as, n_threads, &header_done, t0);
		qf_seqs_free(&as);
		free(taxon);
	}
	qf_finish(&T, &ref, any, t0);
	free(ref_taxon); free(ref_pfx);
	return ret;
}

/* Public thread-safe wrapper for `ropebwt3 var`: aligns oriented assembly segment A[0..la)
 * against reference segment R[0..lr) (both nt6-encoded) using the same AnchorWave-scored
 * 2-piece affine gap model and local k-mer seeding as asmqc-fa. */
void rb3_asm_align_segment(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la,
						   int32_t anchor_k, uint8_t *gst,
						   rb3_var_ins_t **ins_out, int64_t *n_ins_out)
{
	qa_buf_t qb;
	qa_stat_t st;
	int64_t i;
	if (ins_out) *ins_out = 0;
	if (n_ins_out) *n_ins_out = 0;
	if (lr <= 0 || gst == 0) return;
	memset(gst, 0, (size_t)lr);
	if (la <= 0) return;
	memset(&qb, 0, sizeof(qb));
	memset(&st, 0, sizeof(st));
	qb.gst = gst, qb.gst_len = lr;
	qb.ga_base = A, qb.ga_c0 = 0, qb.ga_dir = 1;
	if (lr > 16384 && la > 16384) {
		int64_t *sr = 0, *sa = 0, na, r0 = 0, a0 = 0;
		int32_t ck = anchor_k >= 19 && anchor_k <= 31? anchor_k : 25;
		na = qa_chain_kmers_p(R, lr, A, la, &qb, ck, 8, 0.0, &sr, &sa);
		if (na > 0) {
			for (i = 0; i < na; ++i) {
				int64_t rl = sr[i] - r0, al = sa[i] - a0;
				if (rl > 0 || al > 0) {
					qb.ga_base = A, qb.ga_c0 = 0, qb.ga_dir = 1;
					qa_align(R + r0, rl, A + a0, al, 0, &qb, &st, r0);
				}
				qa_gset_match(&qb, sr[i], ck, sa[i], 1);
				r0 = sr[i] + ck, a0 = sa[i] + ck;
			}
			if (r0 < lr || a0 < la) {
				qb.ga_base = A, qb.ga_c0 = 0, qb.ga_dir = 1;
				qa_align(R + r0, lr - r0, A + a0, la - a0, 0, &qb, &st, r0);
			}
			free(sr); free(sa);
		} else {
			qa_align(R, lr, A, la, 0, &qb, &st, 0);
		}
	} else {
		qa_align(R, lr, A, la, 0, &qb, &st, 0);
	}
	for (i = 0; i < lr; ++i) gst[i] &= 7; /* strip chain orientation bits */
	if (ins_out && n_ins_out && qb.n_gi > 0) {
		rb3_var_ins_t *out = (rb3_var_ins_t*)malloc((size_t)qb.n_gi * sizeof(rb3_var_ins_t));
		for (i = 0; i < qb.n_gi; ++i) {
			out[i].pos = qb.gi[i].pos;
			out[i].len = qb.gi[i].len;
			out[i].seq = (uint8_t*)malloc((size_t)qb.gi[i].len);
			memcpy(out[i].seq, qb.gpool + qb.gi[i].off, (size_t)qb.gi[i].len);
		}
		*ins_out = out;
		*n_ins_out = qb.n_gi;
	}
	free(qb.gi); free(qb.gpool);
	free(st.hist);
	qa_buf_free(&qb);
}

/* ---- asmqc-idx: the same caller, sequences pulled from a ropebwt3 index (no FASTA) ----
 *
 * Every sequence of the reference (names "<ref-prefix>_*") and of each selected assembly ("<taxon>_*",
 * taxon = name up to the first '_') is extracted from the FMD through the sampled inverse suffix array
 * (`ropebwt3 isa`, or derived from the .ssa), in parallel 1-Mb chunks, into the same in-memory form
 * asmqc-fa reads from FASTA; the rest (anchors, chains, alignment, --gvcf / --chains / --variants and the
 * QC table) is asmqc-fa's code, so the output is the same as asmqc-fa on the FASTAs the index was built
 * from (verified byte-identical on real lines). */
#include "fm-index.h"
#include "isa.h"
#define QI_CHUNK 1000000
typedef struct { const rb3_fmi_t *f; const rb3_isa_t *isa; const int64_t *jsid, *st, *en; uint8_t **dst; int err; } qi_ctx_t;
static void qi_worker(void *data, long i, int tid)
{
	qi_ctx_t *c = (qi_ctx_t*)data;
	(void)tid;
	if (rb3_isa_extract(c->f, c->isa, c->jsid[i] * 2, c->st[i], c->en[i], c->dst[i]) < 0) c->err = 1;
}

// load the sequences j in idx[0..n) (len.gz order) into ss, named "<taxon>_<label>"
static int qi_load(const rb3_fmi_t *f, const rb3_isa_t *isa, const rb3_sid_t *sid, const int64_t *idx, int64_t n, const char *taxon, qf_seqs_t *ss, int n_threads)
{
	int64_t i, nc = 0, mc = 0, *jsid = 0, *st = 0, *en = 0;
	uint8_t **dst = 0;
	qi_ctx_t c;
	size_t tl = strlen(taxon);
	for (i = 0; i < n; ++i) {
		int64_t j = idx[i], len = sid->len[j], x;
		const char *nm = sid->name[j];
		char *full;
		if (ss->n == ss->m) {
			ss->m = ss->m? ss->m * 2 : 64;
			ss->name = (char**)realloc(ss->name, ss->m * sizeof(char*));
			ss->len = (int64_t*)realloc(ss->len, ss->m * sizeof(int64_t));
			ss->seq = (uint8_t**)realloc(ss->seq, ss->m * sizeof(uint8_t*));
		}
		full = (char*)malloc(tl + strlen(nm) + 2); // room for "<taxon>_<name>" when the name lacks the prefix
		if (strncmp(nm, taxon, tl) == 0 && nm[tl] == '_') strcpy(full, nm);
		else sprintf(full, "%s_%s", taxon, nm);
		ss->name[ss->n] = full, ss->len[ss->n] = len;
		ss->seq[ss->n] = (uint8_t*)malloc(len + 1);
		for (x = 0; x < len; x += QI_CHUNK) {
			if (nc == mc) {
				mc = mc? mc * 2 : 1024;
				jsid = (int64_t*)realloc(jsid, mc * 8), st = (int64_t*)realloc(st, mc * 8), en = (int64_t*)realloc(en, mc * 8);
				dst = (uint8_t**)realloc(dst, mc * sizeof(uint8_t*));
			}
			jsid[nc] = j, st[nc] = x, en[nc] = x + QI_CHUNK < len? x + QI_CHUNK : len, dst[nc] = ss->seq[ss->n] + x, ++nc;
		}
		ss->n++;
	}
	c.f = f, c.isa = isa, c.jsid = jsid, c.st = st, c.en = en, c.dst = dst, c.err = 0;
	kt_for(n_threads, qi_worker, &c, nc);
	free(jsid); free(st); free(en); free(dst);
	return c.err? -1 : 0;
}

int main_asmqc_idx(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	qc_opt_t opt;
	char *ref_prefix = 0, *ref_pfx, *isa_fn = 0, *list_fn = 0, *buf;
	int32_t c, n_threads = 8, ret = 0, header_done = 0, use_mmap = 1, a;
	int64_t i, j, n_tax = 0, m_tax = 0;
	char **tax = 0;
	rb3_sid_t *sid;
	rb3_fmi_t f;
	rb3_isa_t *isa;
	qf_seqs_t ref;
	qf_tab_t T;
	uint8_t **any;
	double t0 = rb3_realtime();
	static ko_longopt_t lopts[64];

	{ // asmqc's long options plus --isa / --lines / --no-mmap
		int32_t n = 0;
		while (qc_long_options[n].name) lopts[n] = qc_long_options[n], ++n;
		lopts[n].name = "isa", lopts[n].has_arg = ko_required_argument, lopts[n++].val = 401;
		lopts[n].name = "lines", lopts[n].has_arg = ko_required_argument, lopts[n++].val = 402;
		lopts[n].name = "no-mmap", lopts[n].has_arg = ko_no_argument, lopts[n++].val = 403;
		lopts[n].name = 0;
	}
	qc_opt_init(&opt);
	qa_env_init();
	opt.stride = 200;
	while ((c = ketopt(&o, argc, argv, 1, "k:s:t:h:n:", lopts)) >= 0) {
		if (c == 401) isa_fn = o.arg;
		else if (c == 402) list_fn = o.arg;
		else if (c == 403) use_mmap = 0;
		else qc_opt_parse1(&opt, c, o.arg, &n_threads, &ref_prefix);
	}
	if (argc - o.ind < 1 || ref_prefix == 0) {
		fprintf(stderr, "Usage: ropebwt3 asmqc-idx --ref-prefix=STR [options] <idx.fmd> [taxon ...]\n");
		fprintf(stderr, "asmqc-fa (pairwise QC, --gvcf variant calls) for assemblies inside a ropebwt3 index, no FASTA needed.\n");
		fprintf(stderr, "Sequences are extracted from the FMD with <idx.fmd>.len.gz and the entry points (.isa, else derived\n");
		fprintf(stderr, "from <idx.fmd>.ssa). Taxon = sequence name up to the first '_'. Without taxa or --lines: every\n");
		fprintf(stderr, "taxon except the reference, in index order. Output is identical to asmqc-fa on the FASTAs the\n");
		fprintf(stderr, "index was built from. gVCFs are plain text: compress with `bgzip -@4 X.g.vcf && bcftools index X.g.vcf.gz`.\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  --ref-prefix STR  reference taxon (sequences named STR_*; no '_' in STR), e.g. B73 [required]\n");
		fprintf(stderr, "  --lines FILE      taxa to call, one per line\n");
		fprintf(stderr, "  --isa FILE        entry points [<idx.fmd>.isa, else derived from <idx.fmd>.ssa]\n");
		fprintf(stderr, "  --no-mmap         read the FMD into memory instead of mmap\n");
		qc_opt_usage(&opt, n_threads);
		fprintf(stderr, "Memory: the FMD (mmap, shared between processes) + one assembly and the reference (~8-10 GB for maize).\n");
		return 1;
	}
	if (opt.k > 1000 || opt.k < 16) { fprintf(stderr, "ERROR: -k must be in [16,1000]\n"); return 1; }
	if (strchr(ref_prefix, '_')) { // taxon = sequence name up to the first '_' (as in asmqc / asmqc-fa)
		fprintf(stderr, "ERROR: --ref-prefix '%s' contains '_': a taxon is the sequence name up to the first '_'\n", ref_prefix);
		return 1;
	}
	buf = (char*)calloc(strlen(argv[o.ind]) + 16, 1);
	sid = rb3_sid_read(strcat(strcpy(buf, argv[o.ind]), ".len.gz"));
	if (sid == 0 || sid->n_seq == 0) { fprintf(stderr, "ERROR: failed to read '%s'\n", buf); return 1; }
	memset(&f, 0, sizeof(f));
	rb3_fmi_restore(&f, argv[o.ind], use_mmap);
	if (f.e == 0 && f.r == 0) { fprintf(stderr, "ERROR: failed to load the FM-index '%s'\n", argv[o.ind]); return 1; }
	if (f.acc[1] != sid->n_seq * 2) { fprintf(stderr, "ERROR: the index has %ld strings but .len.gz lists %ld sequences\n", (long)f.acc[1], (long)sid->n_seq); return 1; }
	if (isa_fn) isa = rb3_isa_restore(isa_fn);
	else {
		FILE *fp;
		strcat(strcpy(buf, argv[o.ind]), ".isa");
		if ((fp = fopen(buf, "rb")) != 0) { fclose(fp); isa = rb3_isa_restore(buf); }
		else isa = rb3_isa_from_ssa_file(strcat(strcpy(buf, argv[o.ind]), ".ssa"), sid->n_seq, sid->len, 12, RB3_ISA_FWD);
	}
	if (isa == 0 || rb3_isa_check_fmi(isa, &f) < 0) { fprintf(stderr, "ERROR: no usable entry points (.isa/.ssa) for this index\n"); return 1; }
	fprintf(stderr, "[M::%s::%.1f] index loaded: %ld sequences\n", __func__, rb3_realtime() - t0, (long)sid->n_seq);
	// taxa in index order
	for (i = 0; i < sid->n_seq; ++i) {
		const char *nm = sid->name[i], *u = strchr(nm, '_');
		int32_t l = u? (int32_t)(u - nm) : (int32_t)strlen(nm);
		if (n_tax > 0 && (int32_t)strlen(tax[n_tax - 1]) == l && strncmp(tax[n_tax - 1], nm, l) == 0) continue;
		for (j = 0; j < n_tax; ++j) if ((int32_t)strlen(tax[j]) == l && strncmp(tax[j], nm, l) == 0) break;
		if (j < n_tax) continue;
		if (n_tax == m_tax) m_tax = m_tax? m_tax * 2 : 64, tax = (char**)realloc(tax, m_tax * sizeof(char*));
		tax[n_tax] = (char*)calloc(l + 1, 1), memcpy(tax[n_tax], nm, l), ++n_tax;
	}
	// reference
	{
		int64_t *idx = (int64_t*)malloc(sid->n_seq * 8), n = 0;
		size_t pl = strlen(ref_prefix);
		for (i = 0; i < sid->n_seq; ++i)
			if (strncmp(sid->name[i], ref_prefix, pl) == 0 && sid->name[i][pl] == '_') idx[n++] = i;
		if (n == 0) { fprintf(stderr, "ERROR: no sequence named %s_*\n", ref_prefix); return 1; }
		memset(&ref, 0, sizeof(ref));
		if (qi_load(&f, isa, sid, idx, n, ref_prefix, &ref, n_threads) < 0) { fprintf(stderr, "ERROR: extraction failed for the reference\n"); return 1; }
		free(idx);
	}
	fprintf(stderr, "[M::%s::%.1f] extracted reference %s: %d sequences\n", __func__, rb3_realtime() - t0, ref_prefix, ref.n);
	ref_pfx = (char*)malloc(strlen(ref_prefix) + 2);
	sprintf(ref_pfx, "%s_", ref_prefix);
	any = qf_prepare_ref(&opt, &T, &ref, n_threads, t0);
	// selected taxa
	{
		char **want = 0;
		int64_t n_want = 0, m_want = 0;
		if (list_fn) {
			FILE *fp = fopen(list_fn, "r");
			char line[4096];
			if (fp == 0) { fprintf(stderr, "ERROR: cannot read '%s'\n", list_fn); return 1; }
			while (fgets(line, sizeof(line), fp)) {
				char *p = line + strcspn(line, " \t\r\n");
				*p = 0;
				if (line[0] == 0 || line[0] == '#') continue;
				if (n_want == m_want) m_want = m_want? m_want * 2 : 64, want = (char**)realloc(want, m_want * sizeof(char*));
				want[n_want++] = strdup(line);
			}
			fclose(fp);
		}
		for (a = o.ind + 1; a < argc; ++a) {
			if (n_want == m_want) m_want = m_want? m_want * 2 : 64, want = (char**)realloc(want, m_want * sizeof(char*));
			want[n_want++] = strdup(argv[a]);
		}
		if (n_want == 0) for (j = 0; j < n_tax; ++j) if (strcmp(tax[j], ref_prefix) != 0) {
			if (n_want == m_want) m_want = m_want? m_want * 2 : 64, want = (char**)realloc(want, m_want * sizeof(char*));
			want[n_want++] = strdup(tax[j]);
		}
		for (a = 0; a < n_want; ++a) {
			int64_t *idx = (int64_t*)malloc(sid->n_seq * 8), n = 0;
			size_t tl = strlen(want[a]);
			qf_seqs_t as;
			double t1 = rb3_realtime();
			if (strcmp(want[a], ref_prefix) == 0) { fprintf(stderr, "[W::%s] skipping the reference %s\n", __func__, want[a]); free(idx); continue; }
			if (strchr(want[a], '_')) { fprintf(stderr, "ERROR: taxon '%s' contains '_': a taxon is the sequence name up to the first '_'\n", want[a]); ret = 1; free(idx); continue; }
			for (i = 0; i < sid->n_seq; ++i)
				if (strncmp(sid->name[i], want[a], tl) == 0 && sid->name[i][tl] == '_') idx[n++] = i;
			if (n == 0) { fprintf(stderr, "ERROR: no sequence named %s_* in the index\n", want[a]); ret = 1; free(idx); continue; }
			memset(&as, 0, sizeof(as));
			if (qi_load(&f, isa, sid, idx, n, want[a], &as, n_threads) < 0) { fprintf(stderr, "ERROR: extraction failed for %s\n", want[a]); ret = 1; free(idx); qf_seqs_free(&as); continue; }
			fprintf(stderr, "[M::%s::%.1f] %s: extracted %ld sequences in %.1f s\n", __func__, rb3_realtime() - t0, want[a], (long)n, rb3_realtime() - t1);
			ret |= qf_process(&opt, &T, &ref, any, ref_pfx, want[a], &as, n_threads, &header_done, t0);
			qf_seqs_free(&as);
			free(idx);
		}
		for (a = 0; a < n_want; ++a) free(want[a]);
		free(want);
	}
	qf_finish(&T, &ref, any, t0);
	for (j = 0; j < n_tax; ++j) free(tax[j]);
	free(tax); free(ref_pfx); free(buf);
	rb3_isa_destroy(isa);
	rb3_fmi_free(&f);
	rb3_sid_destroy(sid);
	return ret;
}
