"""Benchmark settings shared by metrics, figures, reports and the paper scripts."""

# Debug mode: Set to 1 for fast iteration with reduced max_iter values
demo_run = 0  # Default: 0 for production, 1 for debug/fast mode

# DE gene definition: real DE genes use DE_REAL_PADJ and DE_LFC_MIN; synthetic DE genes use
# paired strict and relaxed padj and |log2FC| cutoffs. Calls use the unshrunken (MLE) log2FC.
DE_REAL_PADJ = 0.05
DE_SYN_PADJ = (0.05, 0.075)
DE_LFC_MIN = 0.5
DE_SYN_LFC_MIN = {0.05: 0.5, 0.075: 0.4}
DE_RULES = {"strict": 0.05, "relaxed": 0.075}  # synthetic rule name -> padj cutoff
DE_DESIGNS = ("cond", "adj")  # `~ condition` and `~ age + sex + condition`
LFC_CLIP = 8  # log2FC r and slope use real and synthetic log2FC clipped to [-8, 8]
# Effect-size agreement (log2FC r, slope, sign) uses the apeGLM-shrunken log2FC; DE calls and
# gene recovery use padj and the MLE log2FC (`lfc`).
EFFECT_LFC = "lfc_shrunk"
MIN_REAL_DE = 20  # contrasts with fewer real DE genes are not summarized (scorecard, paper ranges)
BORDER_PADJ = 0.01  # real DE genes with real padj in [BORDER_PADJ, DE_REAL_PADJ) are borderline
PADJ_BINS = (0, 1e-10, 1e-6, 1e-3, BORDER_PADJ, DE_REAL_PADJ)  # strata of real padj (recall by band)

SHAP_MIN_K = 50  # SHAP r over the top max(SHAP_MIN_K, n active real-trained genes) genes
SHAP_SP_K = 50  # SHAP Spearman rho over the top SHAP_SP_K genes
ACTIVE_COEF = 1e-6  # a gene is active when any class coefficient exceeds this in magnitude
AI_FLAG = 0.2  # attribute inference: per-secret excess above this is a flagged secret
TVD_N_BOOT = 500  # clinical TVD sampling-noise band: bootstrap resamples

# Scorecard: seven graded checks per release. DE and GSEA checks use the age/sex-adjusted design
# over contrasts on the designated clinical columns with at least MIN_REAL_DE real DE genes.
SLOPE_LO, SLOPE_HI = 0.8, 1.25  # worst-contrast log2FC slope band (1 / 0.8 = 1.25)
SCORE_COEXP_MIN = 0.8
SCORE_MMD_MAX = 0.1
SCORE_RECALL_MIN = 0.8  # worst-contrast relaxed-rule recall
SCORE_GSEA_R_MIN = 0.8  # worst-contrast NES r
SCORE_AUC_GAP_MAX = 0.05  # |TSTR - TRTR| AUC
SCORE_SHAP_MIN = 0.8  # mean SHAP r


def de_label(threshold):
    """Metric suffix preserving thousandths: 0.05 -> padj_005, 0.075 -> padj_0075."""
    return "padj_0" + f"{threshold:.3f}"[2:].removesuffix("0")


def contrast_names(contrasts):
    """Metric names of [(column, case, reference)]; the column appears only for repeated pairs."""
    from collections import Counter

    pairs = Counter(contrast[1:] for contrast in contrasts)
    return [f"{column + '_' if pairs[(case, reference)] > 1 else ''}{case}_vs_{reference}"
            for column, case, reference in contrasts]
