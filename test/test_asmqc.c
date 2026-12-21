/* Unit tests for asmqc.c (asmqc / asmqc-fa). The module's helpers are static, so the source is
 * included directly; nothing here goes through the CLI or reads files.
 *
 * Covered:
 *  - qa_gapcost: AnchorWave's 2-piece affine gap cost min(4+2l, 80+l), including the crossover
 *  - qa_ksw: with the positive-match conversion, ksw2's alignment has exactly the optimal AnchorWave
 *    penalty -- checked against an independent unbanded 2-piece affine DP (match 0, mismatch 4) on
 *    300 random pairs; and replacement is preferred for unrelated sequence (check_rep)
 *  - qa_snp_classes: local SNP-density classes against a brute-force count
 *  - qa_align: SNP positions, a 3 bp deletion, a 5 kb deletion, a 4 kb insertion, a replaced block
 *  - qa_extend: extension crosses SNPs and stops where the sequences diverge, both directions
 *  - qf_build_table / qf_scan: rolling-hash anchor table -- uniqueness counted on both strands, windows
 *    with N skipped, assembly hits found on the reverse strand at the right forward position
 *  - qc_same_chrom / qc_is_chr, qc_union, qc_acc_merge, qf_taxon_from_path
 *  - qa_homo_replace (--homology): inside a replaced segment, a ~10%-diverged homologous 1.5 kb block between
 *    unrelated flanks is aligned (base states MATCH/SNP over it, the flanks stay deleted); an unrelated pair stays a
 *    replacement; below the identity floor it stays a replacement
 *  - qc_gvcf_emit: deletion anchors after left-alignment; ASM_Start / ASM_End and strand after left-aligning a
 *    deletion across a chain boundary and an insertion over the same / another assembly run (ASM_NONCONTIG)
 */
#include "../asmqc.c"

static int n_pass = 0, n_fail = 0;
#define CHECK(cond, msg) do { if (cond) ++n_pass; else { ++n_fail; fprintf(stderr, "FAIL: %s\n", msg); } } while (0)

static uint64_t rs = 88172645463325252ULL;
static uint32_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (uint32_t)rs; }
static void rand_seq(uint8_t *s, int n) { for (int i = 0; i < n; ++i) s[i] = 1 + rnd() % 4; } // nt6: 1..4 = ACGT

/* reference: minimum AnchorWave penalty (match 0, mismatch 4, gaps min over pieces of o+e*l), full DP */
static int64_t ref_penalty(const uint8_t *R, int lr, const uint8_t *A, int la)
{
	const int64_t INF = 1LL << 50, o1 = 4, e1 = 2, o2 = 80, e2 = 1;
	int64_t sz = (int64_t)(lr + 1) * (la + 1) * 8;
	int64_t *H = (int64_t*)malloc(sz), *E1 = (int64_t*)malloc(sz), *E2 = (int64_t*)malloc(sz);
	int64_t *F1 = (int64_t*)malloc(sz), *F2 = (int64_t*)malloc(sz), res;
#define I(i, j) ((int64_t)(i) * (la + 1) + (j))
	for (int i = 0; i <= lr; ++i) for (int j = 0; j <= la; ++j) {
		int64_t h = INF, e1v = INF, e2v = INF, f1v = INF, f2v = INF;
		if (i == 0 && j == 0) { H[I(0,0)] = 0; E1[I(0,0)] = E2[I(0,0)] = F1[I(0,0)] = F2[I(0,0)] = INF; continue; }
		if (j > 0) { // consume A (insertion)
			e1v = H[I(i,j-1)] + o1 + e1; if (E1[I(i,j-1)] + e1 < e1v) e1v = E1[I(i,j-1)] + e1;
			e2v = H[I(i,j-1)] + o2 + e2; if (E2[I(i,j-1)] + e2 < e2v) e2v = E2[I(i,j-1)] + e2;
		}
		if (i > 0) { // consume R (deletion)
			f1v = H[I(i-1,j)] + o1 + e1; if (F1[I(i-1,j)] + e1 < f1v) f1v = F1[I(i-1,j)] + e1;
			f2v = H[I(i-1,j)] + o2 + e2; if (F2[I(i-1,j)] + e2 < f2v) f2v = F2[I(i-1,j)] + e2;
		}
		if (i > 0 && j > 0) h = H[I(i-1,j-1)] + (R[i-1] == A[j-1]? 0 : 4);
		if (e1v < h) h = e1v;
		if (e2v < h) h = e2v;
		if (f1v < h) h = f1v;
		if (f2v < h) h = f2v;
		H[I(i,j)] = h, E1[I(i,j)] = e1v, E2[I(i,j)] = e2v, F1[I(i,j)] = f1v, F2[I(i,j)] = f2v;
	}
	res = H[I(lr,la)];
#undef I
	free(H); free(E1); free(E2); free(F1); free(F2);
	return res;
}

/* banded version for long pairs: |j - i| <= w (the band qa_ksw uses), rolling rows */
static int64_t ref_penalty_banded(const uint8_t *R, int lr, const uint8_t *A, int la, int w)
{
	const int64_t INF = 1LL << 50, o1 = 4, e1 = 2, o2 = 80, e2 = 1;
	int W = 2 * w + 1;
	int64_t *ph = (int64_t*)malloc(W * 8 * 5), *ch = (int64_t*)malloc(W * 8 * 5), *t, res;
	// row layout: [H | E1 | E2 | F1 | F2], index x = j - i + w
#define AT(row, k, x) (row)[(k) * W + (x)]
	for (int x = 0; x < W * 5; ++x) ph[x] = INF;
	for (int i = 0; i <= lr; ++i) {
		for (int x = 0; x < W * 5; ++x) ch[x] = INF;
		for (int x = 0; x < W; ++x) {
			int j = i + x - w;
			int64_t h = INF, a1 = INF, a2 = INF, b1 = INF, b2 = INF;
			if (j < 0 || j > la) continue;
			if (i == 0 && j == 0) { AT(ch, 0, x) = 0; continue; }
			if (j > 0 && x > 0) { // same row, j-1
				a1 = AT(ch, 0, x-1) + o1 + e1; if (AT(ch, 1, x-1) + e1 < a1) a1 = AT(ch, 1, x-1) + e1;
				a2 = AT(ch, 0, x-1) + o2 + e2; if (AT(ch, 2, x-1) + e2 < a2) a2 = AT(ch, 2, x-1) + e2;
			}
			if (i > 0 && x + 1 < W) { // previous row, same j -> x+1
				b1 = AT(ph, 0, x+1) + o1 + e1; if (AT(ph, 3, x+1) + e1 < b1) b1 = AT(ph, 3, x+1) + e1;
				b2 = AT(ph, 0, x+1) + o2 + e2; if (AT(ph, 4, x+1) + e2 < b2) b2 = AT(ph, 4, x+1) + e2;
			}
			if (i > 0 && j > 0) h = AT(ph, 0, x) + (R[i-1] == A[j-1]? 0 : 4);
			if (a1 < h) h = a1;
			if (a2 < h) h = a2;
			if (b1 < h) h = b1;
			if (b2 < h) h = b2;
			AT(ch, 0, x) = h, AT(ch, 1, x) = a1, AT(ch, 2, x) = a2, AT(ch, 3, x) = b1, AT(ch, 4, x) = b2;
		}
		t = ph, ph = ch, ch = t;
	}
	res = AT(ph, 0, la - lr + w);
#undef AT
	free(ph); free(ch);
	return res;
}

static int mutate(const uint8_t *s, int n, uint8_t *o, double snp, double indel, int big)
{
	int m = 0;
	for (int i = 0; i < n; ++i) {
		double r = (rnd() % 100000) / 100000.0;
		if (big && i == n / 2) { if (rnd() % 2) { for (int z = 0; z < 100; ++z) o[m++] = 1 + rnd() % 4; } else { i += 99; continue; } }
		if (r < indel / 2) { int L = 1 + rnd() % 5; for (int z = 0; z < L; ++z) o[m++] = 1 + rnd() % 4; o[m++] = s[i]; }
		else if (r < indel) { i += rnd() % 5; }
		else if (r < indel + snp) { o[m++] = 1 + (s[i] - 1 + 1 + rnd() % 3) % 4; }
		else o[m++] = s[i];
	}
	return m;
}

static int has_var(const qa_buf_t *b, int type, int64_t pos, int64_t tol, int64_t len, int64_t len_tol)
{
	for (int64_t i = 0; i < b->n_v; ++i) {
		const qa_var_t *v = &b->v[i];
		int64_t L = type == QA_VDEL || type == QA_VREP? v->rlen : v->alen;
		if (v->type == type && llabs(v->pos - pos) <= tol && (type == QA_VSNP || llabs(L - len) <= len_tol)) return 1;
	}
	return 0;
}

static void test_gapcost(void)
{
	CHECK(qa_gapcost(0) == 0, "gapcost(0) = 0");
	CHECK(qa_gapcost(1) == 6, "gapcost(1) = 4+2");
	CHECK(qa_gapcost(76) == 156 && 4 + 2 * 76 == 156 && 80 + 76 == 156, "gapcost crossover at 76 (both pieces 156)");
	CHECK(qa_gapcost(77) == 157, "gapcost(77) uses the long piece 80+77");
	CHECK(qa_gapcost(1000) == 1080, "gapcost(1000) = 80+1000");
}

static void test_ksw_optimal(void)
{
	uint8_t R[400], A[700];
	int bad = 0;
	qa_buf_t b; memset(&b, 0, sizeof(b));
	for (int t = 0; t < 300; ++t) {
		int lr = 40 + rnd() % 260, la;
		qa_stat_t st; memset(&st, 0, sizeof(st));
		rand_seq(R, lr);
		la = mutate(R, lr, A, 0.02 + (t % 5) * 0.05, (t % 3) * 0.02, t % 7 == 0);
		if (la == 0) { A[0] = 1; la = 1; }
		qa_ksw(R, lr, A, la, &b, &st, 0, 0);
		if (st.pen != ref_penalty(R, lr, A, la)) {
			if (!bad) fprintf(stderr, "  case %d: lr=%d la=%d asmqc penalty %ld, optimum %ld\n", t, lr, la, (long)st.pen, (long)ref_penalty(R, lr, A, la));
			++bad;
		}
		free(st.hist);
	}
	CHECK(bad == 0, "qa_ksw (converted scoring) reaches the optimal AnchorWave penalty on 300 random pairs");
	{ // long diverged pairs (20 kb, 25% SNPs, 2% indels): ksw2 with a zero match score mis-scores these
		uint8_t *X = (uint8_t*)malloc(20000), *Y = (uint8_t*)malloc(22000);
		int bad2 = 0;
		for (int t = 0; t < 4; ++t) {
			int lx = 19000 + (int)(rnd() % 1000), ly;
			qa_stat_t st; memset(&st, 0, sizeof(st));
			rand_seq(X, lx);
			ly = mutate(X, lx, Y, 0.25, 0.02, 0);
			qa_ksw(X, lx, Y, ly, &b, &st, 0, 0);
			int64_t opt = ref_penalty_banded(X, lx, Y, ly, abs(lx - ly) + QA_KSW_W);
			if (st.pen != opt) { if (!bad2) fprintf(stderr, "  long case %d: lr=%d la=%d asmqc %ld, banded optimum %ld\n", t, lx, ly, (long)st.pen, (long)opt); ++bad2; }
			free(st.hist);
		}
		CHECK(bad2 == 0, "qa_ksw reaches the banded optimum on 20 kb pairs at 25% divergence");
		free(X); free(Y);
	}
	{ // unrelated 2 kb sequences: deleting + inserting is cheaper than aligning
		uint8_t *X = (uint8_t*)malloc(2000), *Y = (uint8_t*)malloc(2000);
		qa_stat_t st; memset(&st, 0, sizeof(st));
		rand_seq(X, 2000), rand_seq(Y, 2000);
		CHECK(qa_ksw(X, 2000, Y, 2000, &b, &st, 0, 1) == 0 && st.snp == 0, "unrelated 2 kb: check_rep prefers replacement, adds nothing");
		mutate(X, 2000, Y, 0.05, 0.0, 0);
		CHECK(qa_ksw(X, 2000, Y, 2000, &b, &st, 0, 1) == 1 && st.snp > 50, "5%-diverged 2 kb: aligned under check_rep");
		free(st.hist); free(X); free(Y);
	}
	qa_buf_free(&b);
}

static void test_snp_classes(void)
{
	int64_t p[200]; int n = 0;
	for (int i = 0; i < 100; i += 2) p[n++] = 1000 + i;      // dense block: 50 SNPs in 100 bp
	for (int i = 0; i < 20; ++i) p[n++] = 5000 + 37 * i;     // sparse
	p[n++] = 20000;                                          // isolated
	qa_stat_t st; memset(&st, 0, sizeof(st));
	qa_snp_classes(p, n, &st);
	int64_t d10 = 0, d40 = 0;
	for (int i = 0; i < n; ++i) { int c = 0; for (int j = 0; j < n; ++j) if (j != i && llabs(p[j] - p[i]) <= 50) ++c; d10 += c >= 10; d40 += c >= 40; }
	CHECK(st.snp_d10 == d10 && st.snp_d40 == d40, "qa_snp_classes matches a brute-force neighbour count");
	CHECK(d40 > 0 && d10 > d40, "fixture has both density classes");
}

static void test_align(void)
{
	qa_buf_t b; memset(&b, 0, sizeof(b)); b.dump = 1;
	uint8_t *R = (uint8_t*)malloc(20000), *A = (uint8_t*)malloc(20000);
	qa_stat_t st;
	// SNPs + a 3 bp deletion inside a 2 kb gap
	rand_seq(R, 2000); memcpy(A, R, 2000);
	A[100] = 1 + (R[100] % 4); A[900] = 1 + (R[900] % 4);
	memmove(A + 1500, A + 1503, 500 - 3);
	memset(&st, 0, sizeof(st)); b.n_v = 0;
	qa_align(R, 2000, A, 1997, 0, &b, &st, 1000000);
	CHECK(st.snp == 2 && has_var(&b, QA_VSNP, 1000100, 0, 0, 0) && has_var(&b, QA_VSNP, 1000900, 0, 0, 0), "qa_align: both SNPs at their exact reference positions");
	CHECK(st.del_n == 1 && st.del_bp == 3 && has_var(&b, QA_VDEL, 1001500, 3, 3, 0), "qa_align: one 3 bp deletion at ~1,001,500");
	free(st.hist);
	// a 5 kb deletion between 1 kb flanks
	rand_seq(R, 7000); memcpy(A, R, 1000); memcpy(A + 1000, R + 6000, 1000);
	memset(&st, 0, sizeof(st)); b.n_v = 0;
	qa_align(R, 7000, A, 2000, 0, &b, &st, 0);
	CHECK(st.snp == 0 && st.del_bp == 5000 && has_var(&b, QA_VDEL, 1000, 20, 5000, 0), "qa_align: 5 kb deletion, no SNPs");
	free(st.hist);
	// a 4 kb insertion
	rand_seq(R, 2000); memcpy(A, R, 1000); rand_seq(A + 1000, 4000); memcpy(A + 5000, R + 1000, 1000);
	memset(&st, 0, sizeof(st)); b.n_v = 0;
	qa_align(R, 2000, A, 6000, 0, &b, &st, 0);
	CHECK(st.snp == 0 && st.ins_bp == 4000 && has_var(&b, QA_VINS, 1000, 20, 4000, 0), "qa_align: 4 kb insertion, no SNPs");
	free(st.hist);
	// a replaced 3 kb block between 1 kb flanks: reference 3 kb deleted, assembly 3 kb inserted
	rand_seq(R, 5000); memcpy(A, R, 1000); rand_seq(A + 1000, 3000); memcpy(A + 4000, R + 4000, 1000);
	memset(&st, 0, sizeof(st)); b.n_v = 0;
	qa_align(R, 5000, A, 5000, 0, &b, &st, 0);
	if (getenv("TEST_ASMQC_VERBOSE")) {
		fprintf(stderr, "  replaced-block case: del_bp=%ld ins_bp=%ld snp=%ld del_n=%ld ins_n=%ld pen=%ld; records:", (long)st.del_bp, (long)st.ins_bp, (long)st.snp, (long)st.del_n, (long)st.ins_n, (long)st.pen);
		for (int64_t z = 0; z < b.n_v && z < 12; ++z) fprintf(stderr, " %d@%ld(%ld/%ld)", b.v[z].type, (long)b.v[z].pos, (long)b.v[z].rlen, (long)b.v[z].alen);
		fprintf(stderr, "\n");
	}
	CHECK(st.del_bp >= 2950 && st.del_bp <= 3050 && st.ins_bp >= 2950 && st.ins_bp <= 3050 && st.snp < 30,
		  "qa_align: unrelated 3 kb block is deleted + inserted, not force-aligned");
	free(st.hist);
	free(R); free(A); qa_buf_free(&b);
}

static void test_extend(void)
{
	uint8_t *R = (uint8_t*)malloc(3000), *A = (uint8_t*)malloc(3000);
	int64_t er, ea;
	rand_seq(R, 3000); memcpy(A, R, 1000); rand_seq(A + 1000, 2000);
	for (int i = 50; i < 1000; i += 50) A[i] = 1 + (R[i] % 4); // SNP every 50 bp inside the shared part
	qa_extend(R, 3000, A, 3000, 0, &er, &ea);
	CHECK(er >= 950 && er <= 1010 && ea >= 950 && ea <= 1010, "qa_extend: crosses SNPs, stops at ~1000 where the sequences diverge");
	rand_seq(R, 3000); rand_seq(A, 2000); memcpy(A + 2000, R + 2000, 1000);
	qa_extend(R, 3000, A, 3000, 1, &er, &ea);
	CHECK(er >= 950 && er <= 1010 && ea >= 950 && ea <= 1010, "qa_extend (reverse): extends ~1000 from the end");
	free(R); free(A);
}

static void test_hash_table(void)
{
	const int k = 31, stride = 200, L = 4000;
	qf_seqs_t ref, as;
	qf_tab_t T;
	memset(&ref, 0, sizeof(ref)); memset(&as, 0, sizeof(as)); memset(&T, 0, sizeof(T));
	ref.n = 2; ref.m = 2;
	ref.name = (char**)calloc(2, sizeof(char*)); ref.len = (int64_t*)calloc(2, sizeof(int64_t)); ref.seq = (uint8_t**)calloc(2, sizeof(uint8_t*));
	ref.name[0] = strdup("REF_chr1"); ref.name[1] = strdup("REF_chr2");
	ref.len[0] = L; ref.len[1] = 1000;
	ref.seq[0] = (uint8_t*)malloc(L); ref.seq[1] = (uint8_t*)malloc(1000);
	rand_seq(ref.seq[0], L); rand_seq(ref.seq[1], 1000);
	memcpy(ref.seq[1] + 100, ref.seq[0] + 400, k);                                  // forward copy of the k-mer at 400
	for (int i = 0; i < k; ++i) ref.seq[1][600 + i] = 5 - ref.seq[0][800 + k - 1 - i]; // reverse-complement copy of 800
	ref.seq[0][1210] = 5;                                                           // N inside the window at 1200
	qf_build_table(&T, &ref, k, stride);
	qf_scan(&T, &ref, 0, 1, 2);
	int64_t got[4] = {-1, -1, -1, -1}, has1200 = 0;
	for (int64_t i = 0; i < T.n; ++i) {
		if (T.a[i].rsid != 0) continue;
		if (T.a[i].rpos == 0) got[0] = T.a[i].rocc;
		if (T.a[i].rpos == 400) got[1] = T.a[i].rocc;
		if (T.a[i].rpos == 800) got[2] = T.a[i].rocc;
		if (T.a[i].rpos == 1200) has1200 = 1;
	}
	CHECK(got[0] == 1, "anchor table: a unique k-mer occurs once");
	CHECK(got[1] == 2, "anchor table: a forward copy on another sequence makes it non-unique");
	CHECK(got[2] == 2, "anchor table: a reverse-complement copy counts too (both strands)");
	CHECK(!has1200, "anchor table: windows containing N are skipped");
	// assembly = reverse complement of REF_chr1: anchors found on the reverse strand at the right forward start
	as.n = as.m = 1; as.name = (char**)calloc(1, sizeof(char*)); as.len = (int64_t*)calloc(1, sizeof(int64_t)); as.seq = (uint8_t**)calloc(1, sizeof(uint8_t*));
	as.name[0] = strdup("CAND_chr1"); as.len[0] = L; as.seq[0] = (uint8_t*)malloc(L);
	for (int i = 0; i < L; ++i) { uint8_t c = ref.seq[0][L - 1 - i]; as.seq[0][i] = c >= 1 && c <= 4? 5 - c : c; }
	qf_scan(&T, &as, 2, 0, 2);
	int ok = 1, n_chk = 0;
	for (int64_t i = 0; i < T.n; ++i)
		if (T.a[i].rsid == 0 && T.a[i].rocc == 1) {
			++n_chk;
			if (!(T.a[i].cocc == 1 && T.a[i].csid == 2 && T.a[i].cpos == L - T.a[i].rpos - k)) ok = 0;
		}
	CHECK(ok && n_chk >= 15, "assembly scan: every unique anchor found once on the reverse strand, cpos = L - rpos - k");
	free(T.a); free(T.slot); qf_seqs_free(&ref); qf_seqs_free(&as);
}

static void test_names_and_intervals(void)
{
	CHECK(qc_same_chrom("chr01", "chr1") && qc_same_chrom("Chr1", "chr1") && qc_same_chrom("chr10", "CHR10"), "qc_same_chrom: case and leading zeros ignored");
	CHECK(!qc_same_chrom("chr1", "chr10") && !qc_same_chrom("chr1", "scaf_1"), "qc_same_chrom: chr1 != chr10, chr != scaffold");
	CHECK(qc_is_chr("chr5") && qc_is_chr("Chr5") && !qc_is_chr("scaf_31") && !qc_is_chr("Pt"), "qc_is_chr");
	CHECK(qc_is_chr("10") && qc_is_chr("1") && !qc_is_chr("100") && !qc_is_chr("1a") && qc_same_chrom("10", "chr10") && !qc_same_chrom("1", "chr10"),
		  "qc_is_chr / qc_same_chrom: bare chromosome numbers (\"1\".. \"10\") are chromosomes");
	CHECK(!strcmp(qc_suffix("Oh43_chr10"), "chr10") && !strcmp(qc_suffix("GEMS-0219_scaf_3"), "scaf_3"), "qc_suffix: label after the first '_'");
	{
		char *a = qf_taxon_from_path("/x/y/Oh7B_renamed.fa"), *b2 = qf_taxon_from_path("B73.fa.gz"), *c = qf_taxon_from_path("GEMS_0219.fasta");
		CHECK(!strcmp(a, "Oh7B") && !strcmp(b2, "B73") && !strcmp(c, "GEMS-0219"), "qf_taxon_from_path: extensions, _renamed and '_' handled");
		free(a); free(b2); free(c);
	}
	qc_acc_t x, y; qc_ivl_t buf[8];
	memset(&x, 0, sizeof(x)); memset(&y, 0, sizeof(y));
	qc_add_ivl(&x, 0, 10, QC_SYN_FWD); qc_add_ivl(&x, 5, 20, QC_SYN_FWD); qc_add_ivl(&x, 30, 40, QC_SYN_INV);
	CHECK(qc_union(&x, 1u << QC_SYN_FWD, buf) == 20, "qc_union: overlapping spans counted once");
	CHECK(qc_union(&x, 1u << QC_SYN_FWD | 1u << QC_SYN_INV, buf) == 30, "qc_union: class mask");
	y.n_pts = 7; y.ins_max = 50; y.del_max = 3; y.b.snp = 4; y.b.pen = 16; y.b.del_max = 9;
	qa_event(&y.b, 9, 1, 0, 0, 0);
	qc_add_ivl(&y, 100, 200, QC_OTHER);
	x.ins_max = 10; x.b.snp = 1;
	qc_acc_merge(&x, &y);
	CHECK(x.n_pts == 7 && x.ins_max == 50 && x.b.snp == 5 && x.b.del_bp == 9 && x.b.hist && x.b.hist[QA_HIST + 9] == 1 && x.n_ivl == 4,
		  "qc_acc_merge: sums, maxima, histogram and intervals");
	free(x.ivl); free(y.ivl); free(x.b.hist); free(y.b.hist);
}

/* QA_CHAIN k-mers (QA_CK = 19 by default, 38-bit codes): the code must survive packing with the position.
 * Two 19-mers that differ only in their first two bases are different k-mers, not a shared seed. */
static void test_chain_kmers(void)
{
	uint8_t R[19], A[19], L[5000];
	int64_t i, n, *sr = 0, *sa = 0, ok = 1;
	int pb = qa_pos_bits(QA_CK);
	qa_buf_t b; memset(&b, 0, sizeof(b));
	CHECK(QA_CK == 19 && pb == 26 && qa_pos_bits(17) == 30, "qa_pos_bits: 30 position bits up to k=17, 64-2k above");
	rand_seq(R, 19); memcpy(A, R, 19);
	A[0] = 1 + R[0] % 4, A[1] = 1 + R[1] % 4; // first two bases changed, last 17 shared
	n = qa_kmers_all(R, 19, QA_CK, &b.ka, &b.m_ka); qa_kmers_all(A, 19, QA_CK, &b.kb, &b.m_kb);
	CHECK(n == 1 && b.ka[0] >> pb != b.kb[0] >> pb, "qa_kmers_all: 19-mers differing in the first 2 bases get different codes");
	CHECK(qa_chain_kmers(R, 19, A, 19, &b, &sr, &sa) == 0, "qa_chain_kmers: no seed between 19-mers differing in the first 2 bases");
	free(sr); free(sa);
	CHECK(qa_chain_kmers(R, 19, R, 19, &b, &sr, &sa) == 1 && sr[0] == 0 && sa[0] == 0, "qa_chain_kmers: identical 19-mers seed at (0,0)");
	free(sr); free(sa);
	rand_seq(L, 5000); // pack/unpack: every k-mer's code and position come back intact
	n = qa_kmers_all(L, 5000, QA_CK, &b.ka, &b.m_ka);
	for (i = 0; i < n && ok; ++i) {
		int64_t p = (int64_t)(b.ka[i] & ((1ULL << pb) - 1)), j;
		uint64_t c = 0;
		for (j = 0; j < QA_CK; ++j) c = c << 2 | (uint64_t)(L[p + j] - 1);
		if (c != b.ka[i] >> pb) ok = 0;
	}
	CHECK(n == 5000 - 18 && ok, "qa_kmers_all: code and position round-trip for every 19-mer");
	CHECK(qa_kmers_all(L, (1LL << pb) + 1, QA_CK, &b.ka, &b.m_ka) == 0, "qa_kmers_all: refuses a sequence longer than its position bits");
	qa_buf_free(&b);
}

static void test_homology(void)
{
	qa_buf_t b; memset(&b, 0, sizeof(b));
	uint8_t *R = (uint8_t*)malloc(8000), *A = (uint8_t*)malloc(8000), *H = (uint8_t*)malloc(2000);
	int64_t i, n_al, n_snp, n_del, lr, la, h_snp = 0, n_apos_bad = 0;
	qa_stat_t st;
	qa_homo_on = 1, qa_homo_len = 300, qa_homo_id = 0.85, qa_homo_k = 13;
	// R = 2 kb unrelated + H (1.5 kb) + 1 kb unrelated; A = 2.5 kb unrelated + H' (~8% substitutions, two 2-bp indels) + 0.7 kb unrelated
	rand_seq(H, 1500);
	rand_seq(R, 2000); memcpy(R + 2000, H, 1500); rand_seq(R + 3500, 1000); lr = 4500;
	rand_seq(A, 2500); la = 2500;
	for (i = 0; i < 1500; ++i) {
		if (i == 500 || i == 1000) { A[la++] = 1 + rnd() % 4; A[la++] = 1 + rnd() % 4; } // 2 bp insertions
		if (rnd() % 100 < 8) A[la++] = 1 + (H[i] % 4), ++h_snp; else A[la++] = H[i];
	}
	rand_seq(A + la, 700); la += 700;
	b.gst_len = 10000; b.gst = (uint8_t*)calloc(b.gst_len, 1);
	b.gas = (uint32_t*)calloc(b.gst_len, sizeof(uint32_t)); b.ga_base = A, b.ga_c0 = 0, b.ga_dir = 1; // assembly coordinates = offsets in A
	memset(&st, 0, sizeof(st));
	qa_homo_replace(R, lr, A, la, &b, &st, 0, 1, 0);
	for (i = 2000, n_al = n_snp = n_del = 0; i < 3500; ++i) {
		int v = b.gst[i] & 7;
		n_al += (v >= QA_G_MATCH && v <= QA_G_SNP + 3), n_snp += (v >= QA_G_SNP && v <= QA_G_SNP + 3), n_del += (v == QA_G_DEL);
		if (v >= QA_G_MATCH && v <= QA_G_SNP + 3) { // the recorded assembly position holds the called base
			int64_t ap = qa_gas_get(&b, i);
			if (ap < 2500 || ap >= la - 700 || A[ap] != (v == QA_G_MATCH? R[i] : v - 1)) ++n_apos_bad;
		}
	}
	CHECK(n_apos_bad == 0, "gvcf: the assembly position recorded for every aligned reference base holds the called base");
	CHECK(n_al >= 1400 && n_snp >= h_snp * 8 / 10 && n_snp <= h_snp * 12 / 10, "homology: the diverged homologous block inside a replacement is aligned (SNPs ~ planted)");
	for (i = 0, n_del = 0; i < 1900; ++i) n_del += ((b.gst[i] & 7) == QA_G_DEL);
	CHECK(n_del >= 1800, "homology: the unrelated left flank stays deleted");
	free(st.hist);
	// unrelated pair: stays a replacement
	memset(b.gst, 0, b.gst_len); b.n_gi = b.n_gp = 0;
	rand_seq(R, 3000); rand_seq(A, 3000);
	memset(&st, 0, sizeof(st));
	qa_homo_replace(R, 3000, A, 3000, &b, &st, 0, 1, 0);
	for (i = 0, n_del = 0; i < 3000; ++i) n_del += ((b.gst[i] & 7) == QA_G_DEL);
	CHECK(n_del == 3000 && st.snp == 0, "homology: an unrelated 3 kb pair stays deleted + inserted");
	free(st.hist);
	// the same homologous block with a 0.95 identity floor: not aligned
	memset(b.gst, 0, b.gst_len); b.n_gi = b.n_gp = 0;
	rand_seq(R, 2000); memcpy(R + 2000, H, 1500); rand_seq(R + 3500, 1000);
	qa_homo_id = 0.95;
	memset(&st, 0, sizeof(st));
	qa_homo_replace(R, lr, A, la, &b, &st, 0, 1, 0);
	for (i = 2000, n_del = 0; i < 3500; ++i) n_del += ((b.gst[i] & 7) == QA_G_DEL);
	CHECK(n_del == 1500, "homology: below the identity floor the block stays a replacement");
	free(st.hist);
	qa_homo_on = 0, qa_homo_id = 0.85;
	free(b.gst); b.gst = 0;
	free(b.gas); b.gas = 0;
	free(R); free(A); free(H); qa_buf_free(&b);
}

/* run qc_gvcf_emit on a reference string with per-base states; returns the number of deletion records and
 * their first POS / REF length, plus the count of deleted bases dropped for want of an anchor (cnt[5]) */
static int gvcf_dels(const char *ref, const char *state, long *pos1, int *reflen, int64_t *dropped)
{
	int64_t len = strlen(ref), i, cnt[8];
	uint8_t *R = (uint8_t*)malloc(len), *g = (uint8_t*)malloc(len);
	qa_buf_t b;
	FILE *fp = tmpfile();
	char line[1024];
	int n = 0;
	memset(&b, 0, sizeof(b)); memset(cnt, 0, sizeof(cnt));
	b.gas = (uint32_t*)calloc(len, sizeof(uint32_t)); // assembly position of each reference base (identity here)
	for (i = 0; i < len; ++i) {
		b.gas[i] = (uint32_t)i;
		R[i] = ref[i] == 'A'? 1 : ref[i] == 'C'? 2 : ref[i] == 'G'? 3 : 4;
		g[i] = state[i] == 'M'? QA_G_MATCH : state[i] == 'D'? QA_G_DEL : state[i] == 'U'? QA_G_UNK : QA_G_NONE;
	}
	qc_gvcf_emit(fp, "chr", "asm", R, len, g, &b, cnt);
	rewind(fp);
	*pos1 = -1, *reflen = 0;
	while (fgets(line, sizeof(line), fp)) {
		char rf[256], al[256]; long ps;
		if (sscanf(line, "%*s %ld %*s %255s %255[^,\t]", &ps, rf, al) == 3 && strlen(rf) > 1 && strlen(al) == 1) {
			if (n++ == 0) *pos1 = ps, *reflen = (int)strlen(rf);
		}
	}
	*dropped = cnt[5];
	fclose(fp); free(R); free(g); free(b.gas); qa_buf_free(&b);
	return n;
}

/* run qc_gvcf_emit with per-base states, strands ('+' / '-') and assembly positions (0-based), plus at most one
 * insertion (before reference ins_pos; ins_pos < 0: none); the records are written to out */
static void gvcf_run(const char *ref, const char *state, const char *strand, const uint32_t *gas,
					 int64_t ins_pos, const char *ins, int64_t ins_apos, int ins_adir, char *out, int m_out)
{
	int64_t len = strlen(ref), i, cnt[8];
	uint8_t *R = (uint8_t*)malloc(len), *g = (uint8_t*)malloc(len);
	qa_buf_t b;
	FILE *fp = tmpfile();
	size_t n;
	memset(&b, 0, sizeof(b)); memset(cnt, 0, sizeof(cnt));
	b.gas = (uint32_t*)calloc(len, sizeof(uint32_t));
	for (i = 0; i < len; ++i) {
		b.gas[i] = gas[i];
		R[i] = ref[i] == 'A'? 1 : ref[i] == 'C'? 2 : ref[i] == 'G'? 3 : 4;
		g[i] = (state[i] == 'M'? QA_G_MATCH : state[i] == 'D'? QA_G_DEL : QA_G_NONE) | (strand[i] == '-'? QA_G_MINUS : 0);
	}
	if (ins_pos >= 0) {
		int64_t l = strlen(ins);
		b.m_gi = b.n_gi = 1, b.gi = (qa_gins_t*)calloc(1, sizeof(qa_gins_t));
		b.m_gp = b.n_gp = l, b.gpool = (uint8_t*)malloc(l);
		for (i = 0; i < l; ++i) b.gpool[i] = ins[i] == 'A'? 1 : ins[i] == 'C'? 2 : ins[i] == 'G'? 3 : 4;
		b.gi[0].pos = ins_pos, b.gi[0].off = 0, b.gi[0].len = l, b.gi[0].apos = ins_apos, b.gi[0].adir = ins_adir, b.gi[0].nc = 0;
	}
	qc_gvcf_emit(fp, "chr", "asm", R, len, g, &b, cnt);
	rewind(fp);
	n = fread(out, 1, m_out - 1, fp);
	out[n] = 0;
	fclose(fp); free(R); free(g); free(b.gas); qa_buf_free(&b);
}

/* the record line at POS pos (copied into line), or 0 */
static const char *gvcf_rec(const char *out, long pos, char *line, int m)
{
	const char *p = out;
	while (*p) {
		const char *e = strchr(p, '\n');
		long ps;
		int l = e? (int)(e - p) : (int)strlen(p);
		if (sscanf(p, "%*s %ld", &ps) == 1 && ps == pos && l < m) { memcpy(line, p, l); line[l] = 0; return line; }
		if (!e) break;
		p = e + 1;
	}
	return 0;
}

static void test_gvcf_asmpos_shifts(void)
{
	char out[4096], l1[512], l2[512];
	const char *a, *c;
	{ // deletion left-aligned across a chain boundary: the moved assembly base keeps its own strand
		// ref CATTTGC; bases 0-3 matched on '+' (assembly 100-103), base 4 deleted by a '-' chain, 5-6 on '-'
		static const uint32_t gas[] = { 100, 101, 102, 103, 0, 50, 49 };
		gvcf_run("CATTTGC", "MMMMDMM", "++++---", gas, -1, 0, 0, 0, out, sizeof(out));
		a = gvcf_rec(out, 2, l1, sizeof(l1)), c = gvcf_rec(out, 4, l2, sizeof(l2));
		CHECK(a && strstr(a, "\tAT\tA,<NON_REF>") && strstr(a, "ASM_End=102;ASM_Start=102;ASM_Strand=+"),
			  "gvcf: left-aligned deletion record keeps its anchor's assembly position and strand");
		CHECK(c && strstr(c, "ASM_End=104;ASM_Start=103;ASM_Strand=+;END=5") && !strstr(c, "ASM_NONCONTIG"),
			  "gvcf: the base moved by deletion left-alignment carries its '+' strand with its assembly position");
		CHECK(gvcf_rec(out, 6, l1, sizeof(l1)) && strstr(l1, "ASM_End=50;ASM_Start=51;ASM_Strand=-;END=7"),
			  "gvcf: the '-' chain after the shifted deletion is its own block");
	}
	{ // insertion left-aligned over bases of the same assembly run: positions move with it, no flag
		// ref GCAAGT, assembly GCAAAGT: ref 0-3 -> 0-3, inserted A at 4, ref 4-5 -> 5-6
		static const uint32_t gas[] = { 0, 1, 2, 3, 5, 6 };
		gvcf_run("GCAAGT", "MMMMMM", "++++++", gas, 4, "A", 4, 1, out, sizeof(out));
		a = gvcf_rec(out, 2, l1, sizeof(l1)), c = gvcf_rec(out, 3, l2, sizeof(l2));
		CHECK(a && strstr(a, "\tC\tCA,<NON_REF>") && strstr(a, "ASM_End=3;ASM_Start=2;ASM_Strand=+\t"),
			  "gvcf: left-aligned insertion spans its anchor and inserted base in the assembly");
		CHECK(c && strstr(c, "ASM_End=7;ASM_Start=4;ASM_Strand=+;END=6"), "gvcf: the bases it moved over pair one assembly base on");
		CHECK(!strstr(out, "ASM_NONCONTIG"), "gvcf: a one-run left-alignment is not flagged");
	}
	{ // the same insertion from another chain (assembly 50): the call is shifted as before, positions are not
		static const uint32_t gas[] = { 0, 1, 2, 3, 5, 6 };
		gvcf_run("GCAAGT", "MMMMMM", "++++++", gas, 4, "A", 50, 1, out, sizeof(out));
		a = gvcf_rec(out, 2, l1, sizeof(l1)), c = gvcf_rec(out, 3, l2, sizeof(l2));
		CHECK(a && strstr(a, "\tC\tCA,<NON_REF>") && strstr(a, ";ASM_NONCONTIG\t"),
			  "gvcf: an insertion left-aligned over another chain's bases is still left-aligned and is flagged ASM_NONCONTIG");
		CHECK(c && strstr(c, "ASM_Start=3;") && strstr(c, ";ASM_NONCONTIG;END=6"),
			  "gvcf: the bases it moved over keep their own assembly positions; the block with the jump is flagged");
	}
}

static void test_gvcf_del_anchor(void)
{
	long pos; int rl, n; int64_t dr;
	// a deletion inside a homopolymer away from any edge is left-aligned all the way: anchor = the T before the run
	n = gvcf_dels("CGTAAAAACGTACG", "MMMMMMMDMMMMMM", &pos, &rl, &dr);
	CHECK(n == 1 && pos == 3 && rl == 2 && dr == 0, "gvcf: deletion in a homopolymer is left-aligned onto the base before the run");
	// homopolymer at the start of the sequence: the shift must stop one base short so the deletion keeps an anchor
	n = gvcf_dels("AAAAACGTACGTAC", "MMMDMMMMMMMMMM", &pos, &rl, &dr);
	CHECK(n == 1 && pos == 1 && rl == 2 && dr == 0, "gvcf: left-aligning to the sequence start keeps the deletion record (anchor = base 1)");
	// homopolymer that starts right after an unaligned base, and after a no-call (N) base
	n = gvcf_dels("CAAAAACGTACGTA", "-MMMDMMMMMMMMM", &pos, &rl, &dr);
	CHECK(n == 1 && pos == 2 && rl == 2 && dr == 0, "gvcf: left-aligning up to an unaligned base keeps the deletion record");
	n = gvcf_dels("CAAAAACGTACGTA", "UMMMDMMMMMMMMM", &pos, &rl, &dr);
	CHECK(n == 1 && pos == 2 && rl == 2 && dr == 0, "gvcf: left-aligning up to a no-call base keeps the deletion record");
	// two deletions in one homopolymer still join into one left-aligned record (the second run meets the first)
	n = gvcf_dels("CGTAAAAAAACGTA", "MMMMDMMMDMMMMM", &pos, &rl, &dr);
	CHECK(n == 1 && pos == 3 && rl == 3 && dr == 0, "gvcf: two deletions in one homopolymer join into one left-aligned record");
}

int main(void)
{
	test_gapcost();
	test_ksw_optimal();
	test_snp_classes();
	test_align();
	test_extend();
	test_hash_table();
	test_names_and_intervals();
	test_chain_kmers();
	test_homology();
	test_gvcf_del_anchor();
	test_gvcf_asmpos_shifts();
	printf("test_asmqc: %d passed, %d failed\n", n_pass, n_fail);
	return n_fail? 1 : 0;
}
