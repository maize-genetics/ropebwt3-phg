#ifndef RB3_ASMVAR_H
#define RB3_ASMVAR_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Base state codes written into gst[0..lr) by rb3_asm_align_segment(): */
#define RB3_VAR_NONE  0   /* unaligned / missing */
#define RB3_VAR_MATCH 1   /* aligned, equal to reference */
#define RB3_VAR_SNP_A 2   /* aligned, alt base A (nt6 + 1) */
#define RB3_VAR_SNP_C 3   /* aligned, alt base C */
#define RB3_VAR_SNP_G 4   /* aligned, alt base G */
#define RB3_VAR_SNP_T 5   /* aligned, alt base T */
#define RB3_VAR_DEL   6   /* deleted / replaced relative to reference */
#define RB3_VAR_UNK   7   /* aligned to or containing N */

typedef struct {
	int64_t pos;    /* 0-based ref offset within R[] where insertion occurs */
	int64_t len;    /* inserted length (bp) */
	uint8_t *seq;   /* nt6 inserted bases (caller frees) */
} rb3_var_ins_t;

/* Align an oriented assembly segment A[0..la) (nt6: 1..4=ACGT, 5=N) against a
 * reference segment R[0..lr) (nt6) using AnchorWave-scored 2-piece affine ksw2
 * alignment (with local k-mer anchoring for long segments). Thread-safe.
 *   gst:     caller-allocated array of length lr (zeroed inside)
 *   ins_out: optional; if non-NULL receives malloc'd array of insertions
 *   n_ins:   optional; count of insertions in *ins_out
 */
void rb3_asm_align_segment(const uint8_t *R, int64_t lr, const uint8_t *A, int64_t la,
						   int32_t anchor_k, uint8_t *gst,
						   rb3_var_ins_t **ins_out, int64_t *n_ins_out);

#ifdef __cplusplus
}
#endif

#endif
