/* awscore_runs: forced global alignment of a deleted reference segment against the inserted assembly segment under
 * AnchorWave's scoring (match 0, mismatch 4, gaps min(4+2l, 80+l)); ksw2 2-piece affine with the same positive-match
 * transform as asmqc (+2/-2, gaps 4,1 / 80,0). Same core as ropebwt3-phg experiments/asmvar/awscore.c, plus the
 * reference offsets of every mismatch so the caller can compute SNP runs.
 *
 * stdin : id<TAB>refseq<TAB>asmseq            (one pair per line)
 * stdout: id lr la pen_opt pen_replacement identity n_aligned_cols n_snp ts tv n_gap gap_bp snp_offsets
 *         snp_offsets = comma-separated 0-based offsets in refseq of mismatching columns ("." if none)
 * build : gcc -O2 -I<ropebwt3-phg> awscore_runs.c <ropebwt3-phg>/ksw2_extd2_sse.o <ropebwt3-phg>/kalloc.o -o awscore_runs
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ksw2.h"
static int nt(int c) { switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1; case 'G': case 'g': return 2; case 'T': case 't': return 3; } return 4; }
static long gapcost(long l) { long a = 4 + 2 * l, b = 80 + l; return l <= 0? 0 : a < b? a : b; }
int main(void)
{
	static const int8_t mat[25] = { 2,-2,-2,-2,-1, -2,2,-2,-2,-1, -2,-2,2,-2,-1, -2,-2,-2,2,-1, -1,-1,-1,-1,-1 };
	size_t cap = 0; char *line = 0; ssize_t n;
	while ((n = getline(&line, &cap, stdin)) > 0) {
		char *id = strtok(line, "\t"), *r = strtok(0, "\t"), *a = strtok(0, "\t\n");
		long lr, la, i, j, k, w, mx, nm = 0, eq = 0, snp = 0, ts = 0, tv = 0, ng = 0, gb = 0, pen;
		uint8_t *t, *q; ksw_extz_t ez; int first = 1;
		if (!id || !r || !a) continue;
		lr = strlen(r), la = strlen(a); mx = lr > la? lr : la;
		w = (lr > la? lr - la : la - lr) + (mx / 5 > 500? mx / 5 : 500);
		t = (uint8_t*)malloc(lr + la + 2); q = t + lr + 1;
		for (i = 0; i < lr; ++i) t[i] = nt(r[i]);
		for (i = 0; i < la; ++i) q[i] = nt(a[i]);
		memset(&ez, 0, sizeof(ez));
		ksw_extd2_sse(0, (int)la, q, (int)lr, t, 5, mat, 4, 1, 80, 0, (int)w, -1, 0, 0, &ez);
		pen = (lr + la) - ez.score;
		for (k = 0, i = j = 0; k < ez.n_cigar; ++k) {
			int op = ez.cigar[k] & 0xf, len = ez.cigar[k] >> 4, z;
			if (op == 0) for (z = 0; z < len; ++z, ++i, ++j) {
				++nm;
				if (t[i] == q[j] && t[i] < 4) ++eq;
				else if (t[i] < 4 && q[j] < 4) { ++snp; if ((t[i] ^ q[j]) == 2) ++ts; else ++tv; }
			}
			else if (op == 1) j += len, ++ng, gb += len;
			else i += len, ++ng, gb += len;
		}
		printf("%s\t%ld\t%ld\t%ld\t%ld\t%.4f\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t", id, lr, la, pen, gapcost(lr) + gapcost(la),
			   nm? (double)eq / nm : 0.0, nm, snp, ts, tv, ng, gb);
		for (k = 0, i = j = 0; k < ez.n_cigar; ++k) {
			int op = ez.cigar[k] & 0xf, len = ez.cigar[k] >> 4, z;
			if (op == 0) for (z = 0; z < len; ++z, ++i, ++j) {
				if (t[i] != q[j] && t[i] < 4 && q[j] < 4) { printf(first? "%ld" : ",%ld", i); first = 0; }
			}
			else if (op == 1) j += len;
			else i += len;
		}
		if (first) putchar('.');
		putchar('\n');
		free(ez.cigar); free(t);
	}
	free(line);
	return 0;
}
