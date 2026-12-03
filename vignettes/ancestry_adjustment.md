# Vignette: adjusting M-Learner for genetic ancestry (principal components)

This vignette shows how to control for genetic ancestry, using principal components (PCs) of the genotype matrix, when testing for polygenic heterogeneity of treatment effects with `M_Learner_I.R`.

**TL;DR**

```bash
Rscript M_Learner_I.R \
  --outcome Y.txt --treatment D.txt --prs prs.txt \
  --covariates pcs.txt --residualize_prs \
  --num_folds 5 --seed 123 --prop_learner constant --base_learners svm \
  --quantile_cutoffs 0.3333,0.6667 --significance_level 0.05 --output_path out/
```

`pcs.txt` holds the top genetic PCs, **computed within your analyzed sample**, with one row per individual in the same order as `Y.txt`, `D.txt` and `prs.txt`.

---

## 1. Why restricting to one ancestry group is not enough

PRS analyses are often restricted to individuals of a single continental ancestry group, for example European ancestry. That reduces confounding by ancestry but does not remove it. Genetic ancestry varies continuously *within* continental groups (for example, the north–south and east–west gradients within Europe). PRS are well known to correlate with these within-group axes, partly because of residual population stratification in the GWAS used to build them (see, e.g., Berg et al., 2019; Sohail et al., 2019, *eLife*).

In a randomized trial, randomization protects the **average** treatment effect, but it does **not** protect tests of **effect modification**. If a fine-scale ancestry axis is correlated with the PRS, and is also correlated with something that modifies treatment response (environment, diet, health-care access, geography or recruitment site), then a PES-by-treatment (PES×T) interaction can appear even when no genetic variant modifies the treatment effect. Adjusting for within-sample genetic PCs is the standard way to guard against this.

## 2. What `--covariates` and `--residualize_prs` do

Let `W` be the N×K covariate matrix, for example PC1–PC10. In each cross-fitting fold, M-Learner trains the proxy models on the auxiliary sample and then fits, on the main sample, the weighted regressions below. Here `H = (D − p) / (p(1 − p))`, `S` is the learned PES (CATE proxy) and `B` is the baseline proxy.

* **PES×T test (BLP):**
  `Y·H = α_B·B·H + α_W'·W·H + β1 + β2·(S − mean(S)) + δ'·(W − mean(W)) + ε`
* **Subgroup ATEs (GATES):**
  `Y·H = α_B·B·H + α_W'·W·H + Σ_k γ_k·1{S ∈ G_k} + δ'·(W − mean(W)) + ε`

Because `E[Y·H | S, W] = CATE`, the `δ'(W − mean W)` terms are **covariate-by-treatment interactions**. As a result:

* `β2` (reported as `beta.2`, the **PES×T interaction**) is the association between the PES and the treatment effect, **conditional on PC×T interactions**. It is no longer driven by any linear ancestry gradient in treatment response.
* `γ_k` are subgroup ATEs evaluated at the sample-average ancestry profile.
* The `W·H` terms absorb covariate main effects on the outcome, which improves precision.
* `δ` is reported as `covariate_x_T.csv`, which tells you directly whether ancestry modifies the treatment effect in your trial.
* **Feature importance (FIS)** for each PRS is computed from `CATE ~ PRS_j + W`, so it is also ancestry-adjusted.

`--residualize_prs` additionally regresses each PRS on `W` (an OLS fit that uses neither `Y` nor `D`) and builds the PES from the residuals. The machine-learning model therefore cannot encode the ancestry gradient into the PES in the first place. We recommend using **both** options together (see Section 5 for why).

Notes:

* The propensity score is unaffected. In an RCT, use `--prop_learner constant`.
* Any numeric covariate can go into `--covariates`, for example genotyping array or batch, recruitment site, age or sex. One-hot encode categorical covariates, dropping one level.
* Running without `--covariates` gives exactly the same results as previous versions.

## 3. Step 1: compute PCs within your analyzed sample

Compute PCs **after** restricting to the ancestry group you analyze, using LD-pruned common variants. Global PCs computed with a multi-continental reference panel separate continents well, but they capture little of the within-European structure that matters here.

```bash
# QC + LD pruning (exclude long-range LD regions, e.g. MHC, chr8 inversion;
# high_ld_regions_hg38.txt: one region per line as "chr start end label",
# 1-based coordinates, matching your genome build)
plink2 --bfile trial_EUR \
       --maf 0.01 --geno 0.02 --hwe 1e-6 \
       --exclude bed1 high_ld_regions_hg38.txt \
       --indep-pairwise 1000kb 1 0.1 \
       --out trial_EUR_pruned

# Top 20 PCs within the trial sample
plink2 --bfile trial_EUR \
       --extract trial_EUR_pruned.prune.in \
       --pca 20 \
       --out trial_EUR_pca
# -> trial_EUR_pca.eigenvec : #FID IID PC1 ... PC20
```

If the trial is small (N in the low thousands or fewer), PCs estimated in the trial alone can be noisy. A common alternative is to compute PCs in a larger reference sample of the same ancestry and **project** the trial participants onto them. In plink2, run `--pca allele-wts` in the reference sample, then `--score` the trial genotypes with those variant weights (see the plink2 documentation for `--pca`).

## 4. Step 2: align rows with the other input files

M-Learner input files have no ID column, so **row i must refer to the same person in every file**. For example, in R:

```r
library(data.table)
ids <- fread("trial_ids_in_analysis_order.txt")      # column IID, same order as Y/D/prs
pcs <- fread("trial_EUR_pca.eigenvec")                # #FID IID PC1..PC20
pcs <- pcs[match(ids$IID, pcs$IID)]
stopifnot(!anyNA(pcs$PC1), identical(pcs$IID, ids$IID))

K <- 10                                               # number of PCs to adjust for
fwrite(pcs[, paste0("PC", 1:K), with = FALSE], "pcs.txt", sep = "\t")
```

`pcs.txt` then looks like:

```
PC1	PC2	PC3	...	PC10
0.0123	-0.0045	0.0031	...	-0.0007
...
```

PCs from plink are on a small scale. That is fine, because only the linear span of `W` matters.

## 5. Step 3: run M-Learner, worked example

The repository includes a simulated trial (`example_data/ancestry_example/`, generated by `vignettes/simulate_ancestry_example.R`) with N = 2,000 participants of a single ancestry group, 6 PRS and 10 within-sample PCs. PC1 is a genuine ancestry gradient, and every PRS correlates with it (r ≈ 0.5) through residual stratification. There are two outcomes:

| File | Truth |
|---|---|
| `Y_ancestry.txt` | Treatment effect varies with **ancestry (PC1) only**. The PRS carry no effect-modifying signal. **True PES×T = 0.** |
| `Y_genetic.txt`  | Treatment effect varies with ancestry (PC1) **and** with an ancestry-independent genetic component of PRS1. **True PES×T ≠ 0.** |

Run all commands from the repository root:

```bash
cd mlearner
EX=example_data/ancestry_example
COMMON="--treatment $EX/D.txt --prs $EX/prs.txt --num_folds 5 --seed 123 \
  --prop_learner constant --base_learners svm --quantile_cutoffs 0.3333,0.6667 \
  --significance_level 0.05"
```

### 5a. No ancestry adjustment: a false positive

```bash
Rscript M_Learner_I.R --outcome $EX/Y_ancestry.txt $COMMON --output_path /tmp/anc_unadj_
```

```
===== PESxT interaction results =====
        Estimate   CB lower  CB upper    P value
beta.2 0.2786244 0.06505402 0.4921948 0.01055873

===== ATE in each subgroup =====
         Estimate  CB lower CB upper      P value
gamma.1 0.8031716 0.5871855 1.019158 3.137177e-13
gamma.2 1.0371015 0.8221911 1.252012 3.130651e-21
gamma.3 1.1932505 0.9776167 1.408884 2.087267e-27
```

The PES×T interaction is "significant" (P = 0.011) and the subgroup ATEs rise across PES tertiles. In this scenario, though, the effect modification is entirely due to ancestry.

### 5b. Adjusting for PCs (recommended: `--covariates` + `--residualize_prs`)

```bash
Rscript M_Learner_I.R --outcome $EX/Y_ancestry.txt $COMMON \
  --covariates $EX/pcs.txt --residualize_prs --output_path /tmp/anc_adj_
```

```
Adjusting for 10 covariate(s): PC1, PC2, PC3, PC4, PC5, PC6, PC7, PC8, PC9, PC10
PRS residualized on covariates before learning the PES.

===== PESxT interaction results =====
(adjusted for covariate main effects and covariate x treatment interactions)
          Estimate    CB lower   CB upper   P value
beta.2 -0.01538994 -0.08890965 0.05812976 0.6815998

===== Covariate x treatment interactions (jointly fitted with PESxT) =====
         Estimate    CB lower   CB upper      P value
PC1   0.639217095  0.52238783 0.75604636 7.878365e-27
PC2  -0.032676253 -0.13792032 0.07256781 5.428353e-01
PC3  -0.021552840 -0.13013625 0.08703057 6.972500e-01
...
PC10  0.014940824 -0.09778196 0.12766360 7.950311e-01

===== ATE in each subgroup =====
         Estimate  CB lower CB upper      P value
gamma.1 1.0159577 0.8216615 1.210254 1.202202e-24
gamma.2 1.0548292 0.8626691 1.246989 5.382168e-27
gamma.3 0.9824121 0.7870469 1.177777 6.466150e-23
```

The spurious PES×T signal disappears (P = 0.68), the subgroup ATEs are flat, and the covariate table correctly attributes the heterogeneity to PC1.

Using `--covariates` alone, without `--residualize_prs`, also removes the false positive (β2 = −0.16, P = 0.14). However, the PES is then partly a proxy for PC1, so the PES and PC1 compete for the same variance. Residualizing the PRS first gives a cleaner separation, and it is the setting we recommend.

### 5c. A real genetic signal survives adjustment

```bash
Rscript M_Learner_I.R --outcome $EX/Y_genetic.txt $COMMON \
  --covariates $EX/pcs.txt --residualize_prs --output_path /tmp/gen_adj_
```

```
===== PESxT interaction results =====
(adjusted for covariate main effects and covariate x treatment interactions)
       Estimate  CB lower  CB upper      P value
beta.2 0.458764 0.3095087 0.6080193 1.698288e-09

===== ATE in each subgroup =====
         Estimate  CB lower  CB upper      P value
gamma.1 0.7983757 0.6004618 0.9962896 2.649260e-15
gamma.2 1.1753312 0.9787279 1.3719346 1.042669e-31
gamma.3 1.5698904 1.3720540 1.7677268 1.520668e-54
```

Here the PES×T interaction remains strongly significant after adjustment. Without adjustment it was β2 = 0.65 (P = 3×10⁻¹⁹). Adjustment shrinks it to 0.46 because part of the unadjusted signal was ancestry.

### Summary of the example

| Scenario | Truth | Unadjusted β2 (P) | `--covariates` β2 (P) | `--covariates --residualize_prs` β2 (P) |
|---|---|---|---|---|
| Ancestry-only HTE | PES×T = 0 | 0.28 (0.011) ❌ | −0.16 (0.14) | −0.02 (0.68) |
| Ancestry + genetic HTE | PES×T ≠ 0 | 0.65 (3×10⁻¹⁹) | 0.56 (6×10⁻¹³) | 0.46 (1.7×10⁻⁹) |

## 6. Sensitivity analysis: number of PCs

Report results across a range of PC counts. Because the PC file is tab-delimited with PCs in order, `cut` gives you the top K:

```bash
for K in 1 2 5 10; do
  cut -f1-$K $EX/pcs.txt > /tmp/pcs_top$K.txt
  Rscript M_Learner_I.R --outcome $EX/Y_ancestry.txt $COMMON \
    --covariates /tmp/pcs_top$K.txt --residualize_prs --output_path /tmp/anc_K${K}_
done
```

| K PCs | Ancestry-only: β2 (P) | Ancestry + genetic: β2 (P) |
|---|---|---|
| 1  | −0.03 (0.57) | 0.45 (1.4×10⁻⁹) |
| 2  | −0.02 (0.66) | 0.46 (8.7×10⁻¹⁰) |
| 5  | −0.03 (0.51) | 0.48 (3.2×10⁻¹⁰) |
| 10 | −0.02 (0.68) | 0.46 (1.7×10⁻⁹) |

Stable estimates across K are reassuring. In this toy example one PC is enough because the structure is one-dimensional by construction. In real data, ancestry structure is usually spread over many PCs, so use at least 10 and check 20 or more.

## 7. Recommendations and limitations

* **Compute PCs within the analyzed sample** (or project onto a same-ancestry reference). Global, cross-continental PCs are not sufficient.
* Use `--covariates` **and** `--residualize_prs`. Also include technical and design covariates (genotyping batch or array, recruitment site) if they vary.
* Report `covariate_x_T.csv`. A strong PC×T interaction tells readers that ancestry-correlated effect modification exists in the trial and that adjustment was necessary.
* PC adjustment is **linear** in the top K PCs. It may not fully capture very fine-scale or non-linear structure (for example, local clustering), and it cannot address confounding that is not tagged by ancestry PCs, such as indirect or dynastic genetic effects and assortative mating. Within-family designs are the gold standard for those, but they are rarely feasible in RCTs. Interpret PES×T as an association between polygenic scores and treatment response that is robust to measured ancestry, rather than proof of a direct biological mechanism.

## References

* Berg JJ, et al. (2019). Reduced signal for polygenic adaptation of height in UK Biobank. *eLife* 8:e39725.
* Sohail M, et al. (2019). Polygenic adaptation on height is overestimated due to uncorrected stratification in genome-wide association studies. *eLife* 8:e39702.
* Price AL, et al. (2006). Principal components analysis corrects for stratification in genome-wide association studies. *Nature Genetics* 38:904–909.
* Chernozhukov V, Demirer M, Duflo E, Fernández-Val I (2018). Generic machine learning inference on heterogeneous treatment effects in randomized experiments. *NBER Working Paper* 24678.
