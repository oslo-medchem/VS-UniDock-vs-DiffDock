# Virtual Screening Benchmarking: Literature Review and Methodology Guide

**Compiled: 2026-03-07**

---

## Table of Contents

1. [Hawkins, Warren, Skillman & Nicholls -- "How to do an Evaluation: Pitfalls and Traps"](#1-hawkins-et-al-2008-pitfalls-and-traps)
2. [Nicholls -- "What Do We Know and When Do We Know It?"](#2-nicholls-2008-what-do-we-know)
3. [Truchon & Bayly -- BEDROC Metric](#3-truchon--bayly-2007-bedroc)
4. [Mysinger et al. -- DUD-E](#4-mysinger-et-al-2012-dud-e)
5. [Additional Key Benchmarking Resources](#5-additional-benchmarking-resources)
6. [Summary of Statistical Metrics for VS Evaluation](#6-summary-of-statistical-metrics)
7. [Best Practices Checklist](#7-best-practices-checklist)
8. [Journal of Chemical Education Author Guidelines](#8-journal-of-chemical-education-guidelines)

---

## 1. Hawkins et al. (2008) -- "Pitfalls and Traps"

**Full citation:**
Hawkins PCD, Warren GL, Skillman AG, Nicholls A. "How to do an evaluation: pitfalls and traps." *J Comput Aided Mol Des.* 2008; 22(3-4):179-190.
DOI: [10.1007/s10822-007-9166-3](https://doi.org/10.1007/s10822-007-9166-3)
PMID: 18217218 | PMCID: PMC2270916

**Erratum:**
Hawkins PCD, Warren GL, Skillman AG, Nicholls A. "How to do an evaluation: pitfalls and traps." (Erratum) *J Comput Aided Mol Des.* 2008; 22(3-4):191-192.
DOI: [10.1007/s10822-008-9201-z](https://doi.org/10.1007/s10822-008-9201-z)
- Corrects a mistranscription of the formula for calculating DPI (Diffraction-component Precision Index)
- Corrected versions of Equations 1 and 2, related text, Table 2, and Figures 3 and 4
- **Conclusions of the paper remain unchanged**

### 1.1 Key Pitfalls and Traps Identified

#### A. Pose Prediction Pitfalls

| Pitfall | Description |
|---------|-------------|
| **Mean vs. Median RMSD** | Using average RMSD is heavily biased by outliers; median is more robust |
| **RMSD without error bars** | Reporting RMSD without confidence intervals is meaningless |
| **RMSD < DPI fallacy** | ~31% of published evaluations report RMSD values less than the DPI of the crystal structure -- this is physically impossible (claiming greater precision than the experiment allows) |
| **Resolution misconception** | Resolution measures data quantity, NOT quality of the fitted model |
| **B-factor unreliability** | B-factors are refinement parameters, not experimental quantities; cannot compare across structures |
| **Ligand fitting errors** | ~10% of examined ligand structures exhibit strain >10 kcal/mol above MMFF94 refit (Perola study) |
| **Training on test data** | Circular validation from training scoring functions on evaluation datasets |
| **Non-standardized preprocessing** | Comparing tools using different preprocessing steps invalidates comparisons |

#### B. Virtual Screening Pitfalls

| Pitfall | Description |
|---------|-------------|
| **Property bias** | Actives systematically differ from decoys in MW, H-bond count, heavy atom count, LogP |
| **Analogue bias** | Active compounds share high structural similarity, inflating apparent discrimination |
| **Charge bias** | E.g., neuraminidase: mean active charge +1.76 vs. decoy charge +0.76 |
| **Low prevalence** | Insufficient active compounds inflate error bars |
| **Enrichment as sole metric** | Enrichment is dependent on dataset composition, lacks analytical error formulas, and exhibits "pernicious behavior" at the cutoff threshold |
| **1D property ranking** | In 50% of targets, simple property-based ranking (MW, logP) matches 3D tool performance |

### 1.2 Metrics Discussed

#### Diffraction-component Precision Index (DPI)

Establishes the lower bound on accuracy for pose comparisons:

```
sigma(r) = 2.2 * sqrt(N_atoms * V_a / (n_obs * R_free))
```

Where: N_atoms = atoms in unit cell; V_a = unit cell volume; n_obs = observations; R_free = quality metric

**Critical finding:** In 6 of 38 DUD co-crystal structures, DPI >= 1.5 A (ALR2, COX-2, EGFR, GR, InhA, p38). 56% of 556 structures have DPI > 0.5 A.

#### Enrichment Factor (EF)

```
EF = (Hits_x% / N_x%) / (Hits_total / N_total)
```

**Limitations:** Dataset-dependent, no analytical error formula, cannot compare across studies.

#### ROC AUC

**Recommended as the standard metric.** Ranges from 0.5 (random) to 1.0 (perfect). Advantages:
- Independent of dataset composition
- Permits analytical error estimation (Hanley method)
- Enables prediction of prospective utility
- Widely used in medical statistics, enabling cross-field comparison

### 1.3 Key Recommendations

1. **Adopt ROC AUC as the single standardized metric** across studies
2. **Report analytical Hanley-method error estimates** with 95% confidence intervals
3. **Use DUD/DUD-E benchmarks** with documented decoy selection methodology
4. **Match decoy properties** across 5 dimensions: H-donors, H-acceptors, rotatable bonds, LogP, MW
5. **Minimum ~40 actives per target** for statistical robustness; prevalence >= 3%
6. **Report median RMSD** (not mean) with bootstrap error bars for pose prediction
7. **Calculate DPI** for all crystal structures; reject structures where DPI exceeds accuracy threshold
8. **Apply ligand strain energy screening:** exclude structures with >10 kcal/mol strain
9. **Use R-free values** as mandatory quality metrics for structure selection

---

## 2. Nicholls (2008) -- "What Do We Know and When Do We Know It?"

**Full citation:**
Nicholls A. "What do we know and when do we know it?" *J Comput Aided Mol Des.* 2008; 22(3-4):239-255.
DOI: [10.1007/s10822-008-9170-2](https://doi.org/10.1007/s10822-008-9170-2)
PMID: 18253702 | PMCID: PMC2270923

### 2.1 Statistical Metrics and Formulas

#### AUC (Area Under the ROC Curve)

**Definition:** "The probability that a randomly chosen active has a higher score than a randomly chosen inactive."

Meets five quality criteria:
1. Independence from extensive variables
2. Robustness
3. Straightforward error bounds
4. No adjustable parameters
5. Interpretability

**Variance calculation:**
```
Var(active)  ~ SUM[p_i * (1 - p_i)] / N_actives
Var(inactive) ~ SUM[q_j * (1 - q_j)] / N_inactives
```

Where p_i = probability active i scores higher than an inactive; q_j = probability inactive j scores higher than an active.

#### Enrichment Factor (EF)

**Limitations identified:**
- Unstable at small percentages
- Dependent on extensive variables (number of actives/inactives)
- No agreed-upon percentile threshold
- Difficult error analysis

#### BEDROC (Boltzmann-Enhanced Discrimination of ROC)

**Formula structure:**
- Assigns weights using exponential decay: weight = exp(-beta * rank)
- beta parameter controls emphasis on top-ranked compounds
- Normalized by (max_score - worst_case) / (max_score - random_score)

**Limitations per Nicholls:**
- Dependent on extensive variables
- Includes free parameter beta
- Lacks absolute interpretability (scores only meaningful relative to other methods)
- **However:** Analysis of 270 virtual screens shows BEDROC and AUC are strongly correlated (Fig. 8 in paper) -- "Better AUC naturally leads to better BEDROC value and does so with surprisingly little variation"

#### RIE (Robust Initial Enhancement)

Similar to BEDROC with exponential weighting; normalizes by random distribution. Shares beta-parameter dependence limitation.

### 2.2 P-values and Statistical Significance

**Formula for paired method comparison (assuming Gaussian):**
```
Var_diff = Var(A) + Var(B) - 2 * Corr(A,B) * SD(A) * SD(B)
p-value  = erfc[|mean(A-B)| / sqrt(2 * Var_diff / N_targets)]
```

**Critical insight:** When methods A and B are tested on identical systems, correlation typically reduces variance of the difference substantially, making it possible to detect statistically significant differences even when individual error bars overlap.

**Key warning:** "The common practice of evaluating whether two methods are statistically different by whether their individual error bars overlap is generally incorrect."

### 2.3 Sample Size Requirements

| Parameter | Requirement | Rationale |
|-----------|-------------|-----------|
| **Targets** | 40+ for method comparison; **100+ for 95% CI between similar methods** | Target-to-target variance accounts for ~95% of observed confidence limits |
| **Actives per target** | >= 10 acceptable | More important for single-system studies |
| **Decoy:active ratio** | 4:1 minimum; 40:1 adds only ~1% error | Error dominated by active count, not decoy count |
| **Error scaling** | Error ~ sqrt(V/M) | 4x measurements needed to halve error |

**Critical finding:** Error contribution from insufficient actives is ~5% of observed confidence limit; error from target-to-target variation is ~95%. Therefore:
- For **single-system** evaluation: number of actives is fairly important
- For **cross-method** comparison: number of diverse targets dominates

### 2.4 Four Decoy Selection Strategies

1. **Universal decoys:** Any compound available for screening. Easy but "dog test" problem (too easy).
2. **Drug-like decoys:** Available and filtered (e.g., Lipinski). Better but company-biased.
3. **Mimetic decoys:** Property-matched to known actives (e.g., DUD). Stress-tests methods. "Depressingly effective" at defeating sophisticated methods.
4. **Modeled decoys:** 3D-model-derived. Most scientifically interesting but publication bias against failures.

### 2.5 Key Conclusions

- **Primary metric:** AUC as standard ("at least held as such a standard against which new measures are judged")
- **Supplementary:** ROC enrichment at 1%, 2% (if early behavior critical)
- **No evidence for biphasic behavior** in averaged ROC curves across large datasets
- **Always report:** Mean AUC, 95% CI, Pearson correlation, p-values for pairwise comparisons
- **Editorial recommendation:** "Editors of journals should never publish papers that suggest one method is better than another if these basic statistics are not employed"

---

## 3. Truchon & Bayly (2007) -- BEDROC

**Full citation:**
Truchon JF, Bayly CI. "Evaluating virtual screening methods: good and bad metrics for the 'early recognition' problem." *J Chem Inf Model.* 2007; 47(2):488-508.
DOI: [10.1021/ci600426e](https://doi.org/10.1021/ci600426e)
PMID: 17288412

### 3.1 The "Early Recognition" Problem

In practical VS, only the top-ranked compounds are tested experimentally. Therefore, metrics that emphasize early enrichment (placing actives at the top of the ranked list) are more practically relevant than metrics that weight all ranks equally.

### 3.2 Metrics Evaluated as "Good" vs. "Bad"

**Bad metrics (inappropriate for early recognition):**
- ROC AUC (weights all ranks equally)
- AUAC (Area Under Accumulation Curve)
- Average rank of actives

These metrics have behaviors that make them poor for comparing VS methods whose purpose is to rank actives early.

**Good metric -- BEDROC:**

```
BEDROC = [SUM(i=1 to n) exp(-alpha * x_i / N)] / [(n/N) * (1 - exp(-alpha)) / (exp(alpha/N) - 1)]
         * [R_a * exp(a*R_a) * (exp(a) - 1)] / [(exp(a) - exp(a*R_a)) * (exp(a*R_a) - 1)]
         + 1 / [1 - exp(a*(1 - R_a))]
```

Where:
- x_i = relative rank of the i-th active in the sorted list
- R_a = n/N (ratio of actives to total compounds)
- alpha = early recognition parameter (controls weighting)
- n = total number of actives
- N = total number of compounds screened

**RIE (Robust Initial Enhancement):**

```
RIE = [SUM(i=1 to n) exp(-alpha * r_i)] / [(n/N) * (1 - exp(-alpha)) / (exp(alpha/N) - 1)]
```

### 3.3 Recommended alpha Values

- **alpha = 20:** Focuses on approximately the top 8% of the ranked list (commonly used)
- **alpha = 80.5:** Very early enrichment focus (~top 2%)
- **alpha = 321.9:** Extremely early focus (~top 0.5%)

### 3.4 Key Properties of BEDROC

- Ranges from 0 to 1 (1 = best possible result)
- Contains the discrimination power of RIE
- Incorporates statistical significance from ROC
- Well-behaved boundaries
- Formally generalizes ROC to the early recognition problem

---

## 4. Mysinger et al. (2012) -- DUD-E

**Full citation:**
Mysinger MM, Carchia M, Irwin JJ, Shoichet BK. "Directory of Useful Decoys, Enhanced (DUD-E): Better Ligands and Decoys for Better Benchmarking." *J Med Chem.* 2012; 55(14):6582-6594.
DOI: [10.1021/jm300687e](https://doi.org/10.1021/jm300687e)
PMID: 22716043 | PMCID: PMC3405771

**Database URL:** [http://dude.docking.org](http://dude.docking.org)
**Decoy generator:** [http://dude.docking.org/generate](http://dude.docking.org/generate)

### 4.1 Dataset Composition

- **102 diverse protein targets** (including GPCRs, ion channels, nuclear hormone receptors, kinases, proteases, etc.)
- **22,886 clustered ligands** drawn from ChEMBL
- **Each active paired with ~50 property-matched decoys** drawn from ZINC
- Total: >1 million decoy molecules

### 4.2 Improvements Over Original DUD

| Feature | DUD (2006) | DUD-E (2012) |
|---------|-----------|-------------|
| Targets | 40 | 102 |
| Ligand source | Literature | ChEMBL (standardized) |
| Ligand clustering | Limited | Clustered for chemotype diversity |
| Property matching | 5 properties | 6 properties (added net charge) |
| Target diversity | Limited | GPCRs, ion channels, NHRs added |
| Decoy generator | Not available | Online automated tool |

### 4.3 Property Matching for Decoys

Decoys are matched to actives on:
1. Molecular weight
2. Calculated LogP
3. Number of rotatable bonds
4. Number of hydrogen bond donors
5. Number of hydrogen bond acceptors
6. **Net molecular charge** (new in DUD-E)

### 4.4 Chemotype Diversity

For each target, ligands are clustered by chemical topology to ensure structural diversity, preventing trivially high enrichment from analogue bias.

### 4.5 Usage for Benchmarking

- Docking all 102 targets used to improve balance between ligand desolvation and electrostatics in DOCK 3.6
- Online tool generates matched decoys for user-supplied ligands
- Standard benchmark for comparing docking programs and scoring functions

---

## 5. Additional Key Benchmarking Resources

### 5.1 DUDE-Z (Stein et al. 2021)

**Citation:** Stein RM, Yang Y, Balius TE, O'Meara MJ, Lyu JK, Young J, Tang K, Shoichet BK, Irwin JJ. "Property-Unmatched Decoys in Docking Benchmarks." *J Chem Inf Model.* 2021; 61(1):21-36.
DOI: [10.1021/acs.jcim.0c00598](https://doi.org/10.1021/acs.jcim.0c00598)
**URL:** [https://dudez.docking.org/](https://dudez.docking.org/)

**Key innovation:** Addresses over-optimization against property-matched decoys by adding:
- **43 targets** with 2,312 ligands and 69,994 property-matched decoys
- **732,309 extrema decoys** (charge extremes to test electrostatic over-optimization)
- **1,145,472 "Goldilocks" molecules** (library-representative decoys)

### 5.2 LIT-PCBA (Tran-Nguyen et al. 2020)

**Citation:** Tran-Nguyen VK, Jacquemard C, Rognan D. "LIT-PCBA: An Unbiased Data Set for Machine Learning and Virtual Screening." *J Chem Inf Model.* 2020; 60(9):4263-4273.
DOI: [10.1021/acs.jcim.0c00155](https://doi.org/10.1021/acs.jcim.0c00155)
**URL:** [http://drugdesign.unistra.fr/LIT-PCBA](http://drugdesign.unistra.fr/LIT-PCBA)

**Key innovation:** Uses **experimentally validated inactive compounds** (not computationally generated decoys):
- **15 targets** with 7,844 confirmed actives and 407,381 confirmed inactives
- Based on 149 dose-response PubChem bioassays
- Processed to remove false positives and assay artifacts
- Mimics real experimental screening decks in hit rate and potency distribution
- Notable advantages over DUD-E: multiple receptor structures per target, experimentally confirmed inactives

### 5.3 DEKOIS 2.0

Based on BindingDB bioactivity data: 81 diverse benchmark sets with enhanced physicochemical matching and sophisticated elimination of latent actives.

### 5.4 Recent Critical Papers on VS Benchmarking Bias

- **Chen et al. (2023):** "Beware of Simple Methods for Structure-Based Virtual Screening: The Critical Importance of Broader Comparisons." *J Chem Inf Model.* DOI: [10.1021/acs.jcim.3c00218](https://doi.org/10.1021/acs.jcim.3c00218) -- Warns that good VS benchmark performance may be for wrong reasons.

- **Sieg et al. (2019):** "In Need of Bias Control: Evaluating Chemical Data for Machine Learning in Structure-Based Virtual Screening." *J Chem Inf Model.* DOI: [10.1021/acs.jcim.8b00712](https://doi.org/10.1021/acs.jcim.8b00712) -- Identifies domain bias, artificial enrichment bias, and analogue bias in ML-based VS.

- **Wallach & Lilien:** Proposed virtual (non-synthetically feasible) decoys with matched physical properties to reduce benchmark bias and enable on-the-fly decoy generation.

### 5.5 Three Main Types of Bias in VS Benchmarking

1. **Analogue bias:** Active compounds share high structural similarity, making discrimination trivially easy
2. **Artificial enrichment:** Systematic property differences between actives and decoys allow simple property filters to achieve high enrichment
3. **False negative bias:** Decoys that are actually active for the target, misclassified as inactive

**Additional biases identified (post-2020):**
- **Domain bias:** Distribution shift between training and test sets
- **Decoy bias:** Using the same method to generate decoys for both training and test sets artificially improves performance

---

## 6. Summary of Statistical Metrics for VS Evaluation

### 6.1 Recommended Metrics (by consensus)

| Metric | Formula/Definition | Range | Strengths | Weaknesses |
|--------|-------------------|-------|-----------|------------|
| **ROC AUC** | Area under ROC curve (TPR vs. FPR) | 0.5-1.0 | Dataset-independent, analytical errors, no free parameters | Does not emphasize early enrichment |
| **BEDROC** | Exponentially weighted ROC (alpha parameter) | 0-1.0 | Emphasizes early enrichment, bounded, generalizes ROC | Free parameter alpha, extensive variable dependent |
| **EF at x%** | (Actives found in top x%) / (Expected by random) | 1 to N/n | Intuitive, practical | Dataset-dependent, no analytical errors, arbitrary threshold |
| **ROC enrichment at x%** | TPR at specified FPR (e.g., 0.5%, 1%, 2%) | 0-1.0 | References inactives not total, no free parameters | Single threshold |
| **RIE** | Exponentially weighted sum of active ranks | 0 to inf | Early enrichment emphasis | Free parameter, no analytical errors |
| **AUAC** | Area under accumulation curve | 0-1.0 | Simple | Poor for early recognition per Truchon & Bayly |

### 6.2 Practical Metric Selection Guide

**For comprehensive evaluation, report at minimum:**
1. **ROC AUC** with 95% confidence intervals (Hanley method)
2. **BEDROC** (alpha = 20) for early enrichment assessment
3. **EF at 1%** for practical utility estimate
4. **ROC enrichment at 0.5% and 1%** FPR
5. **Full ROC curve** (plotted, not just summary statistic)

**For method comparison, additionally report:**
6. Pearson correlation between methods on paired systems
7. Paired p-values using variance-corrected formula
8. Number of targets and actives per target

---

## 7. Best Practices Checklist for VS Benchmarking

### Dataset Construction
- [ ] Use established benchmark (DUD-E, DUDE-Z, LIT-PCBA, or DEKOIS 2.0)
- [ ] If custom dataset: match decoy properties on MW, LogP, HBD, HBA, rotatable bonds, net charge
- [ ] Cluster actives to remove trivial structural analogues
- [ ] Document decoy selection methodology explicitly (universal/drug-like/mimetic/modeled)
- [ ] Verify decoys are truly inactive (check for latent actives)
- [ ] Include >= 40 diverse targets for cross-method comparison
- [ ] Include >= 10 actives per target minimum
- [ ] Decoy:active ratio >= 40:1 (DUD-E standard); minimum 4:1

### Crystal Structure Quality
- [ ] Calculate DPI for all structures (Equation 1 from Hawkins et al.)
- [ ] Check R-free values
- [ ] Reject structures where DPI exceeds accuracy threshold
- [ ] Screen for ligand strain energy (exclude >10 kcal/mol)
- [ ] Visually inspect ligand fitting for obvious errors
- [ ] Standardize preprocessing across all methods being compared

### Statistical Reporting
- [ ] Report ROC AUC with 95% CI for every target
- [ ] Report BEDROC (alpha=20) for early enrichment
- [ ] Report EF at 1% for practical context
- [ ] Plot full ROC curves
- [ ] For method comparison: calculate Pearson correlation on paired systems
- [ ] For method comparison: report paired p-values with correlation correction
- [ ] Never claim superiority without non-overlapping corrected confidence intervals
- [ ] Include 100+ targets for 95% confidence between similar methods

### Controls and Validation
- [ ] Compare against trivial baselines (random, MW-based, property-based ranking)
- [ ] Verify that 3D methods outperform simple 1D property filters
- [ ] Check for charge bias between actives and decoys
- [ ] Test for analogue bias by clustering actives
- [ ] Consider both property-matched AND property-unmatched decoys (DUDE-Z approach)

---

## 8. Journal of Chemical Education (JCE) Author Guidelines

**Journal URL:** [https://pubs.acs.org/journal/jceda8](https://pubs.acs.org/journal/jceda8)
**Author Guidelines:** [https://publish.acs.org/publish/author_guidelines?coden=jceda8](https://publish.acs.org/publish/author_guidelines?coden=jceda8)
**Information for Authors:** [https://pubs.acs.org/page/jceda8/submission/authors.html](https://pubs.acs.org/page/jceda8/submission/authors.html)
**Templates:** [https://pubs.acs.org/page/jceda8/submission/jceda8_templates.html](https://pubs.acs.org/page/jceda8/submission/jceda8_templates.html)

### 8.1 Journal Scope

The Journal of Chemical Education publishes peer-reviewed articles as a resource to those in the field of chemical education. It addresses **chemical content, laboratory experiments, instructional methods, and pedagogies**. The audience includes instructors from middle school through graduate school, professional staff, and scientists in commerce, industry, and government.

**Relevance to computational chemistry / AI-assisted workflows:**
JCE actively publishes content in computational chemistry, molecular modeling, AI in chemistry education, and technology-enhanced learning. Recent examples include:
- "Artificial Intelligence in Chemistry Research -- Implications for Teaching and Learning" (2024, DOI: 10.1021/acs.jchemed.4c01033)
- "Integration of Computational Chemistry into the Undergraduate Organic Chemistry Laboratory Curriculum" (DOI: 10.1021/acs.jchemed.5b00815)
- "Integrating Computational Chemistry into Secondary School Lessons" (DOI: 10.1021/acs.jchemed.3c00908)
- "A Computational Chemistry Course for Teachers" (DOI: 10.1021/acs.jchemed.3c00645)

Data science, machine learning, and molecular modeling applications are valued for exposing students to contemporary research tools.

### 8.2 Manuscript Types (as of 2025)

| Type | Description | Word Limit |
|------|-------------|------------|
| **Article** | Research articles presenting original work in chemical education | ~7,000 words (CER) |
| **Laboratory Experiment** | Tested lab procedures with student data | Not specified; SI required |
| **Activity** | Hands-on activities for chemistry students | Not specified; SI required |
| **Demonstration** | Classroom demonstrations | Not specified; SI required |
| **Technology Report** | Technology-related work (software, hardware, online tools) | Not specified |
| **Commentary** | Informed opinion on chemistry education topics | 2,000 words max |
| **Communication** | Updates or extensions of published topics | 3,000 words max |
| **Tutorial** (NEW 2025) | Practical guides for teaching/learning topics | 5,000 words max |
| **Perspective** (NEW 2025) | Broader viewpoints on chemistry education | 5,000 words max |

**Note:** For Tutorial and Perspective manuscripts, tables, figures, and references are EXCLUDED from the word count.

### 8.3 Publication Criteria (All Manuscript Types)

All manuscripts are evaluated on five criteria:

1. **Scholarship:** Demonstrates scientific and scholarly rigor supported by up-to-date citations
2. **Novelty:** Exhibits originality through original scholarship or creative innovative practice
3. **Pedagogy:** Has pedagogical content and educational relevance demonstrating positive impact on teaching and learning
4. **Utility:** Useful to JCE readers by showing connection to teaching and learning within curricula or coursework
5. **Presentation:** Presents well-developed ideas in clear, concise English

### 8.4 Formatting Requirements

- **Language:** Literate, grammatically correct, scientific English; informal tone and overuse of first-person pronouns should be avoided
- **Nomenclature:** Systematic IUPAC nomenclature and SI units (including in table column headings)
- **Template:** JCE-specific manuscript template recommended for all manuscript types
- **No appendices:** Material that would be an appendix should be uploaded as separate Supporting Information
- **Figures/Schemes:** Use JCE-provided ChemDraw and PowerPoint templates for correct technical specifications (letter sizes, overall width)
- **ACS formatting guidelines** apply for references and general manuscript preparation

### 8.5 Supporting Information

- **Required** for Laboratory Experiment, Activity, and Demonstration manuscripts
- **Optional** for other manuscript types
- Must be provided in **editable format** (e.g., Word) so that adopters can adapt materials
- Supporting Information undergoes peer review

### 8.6 Scope Relevance for a VS Benchmarking / AI-Assisted Docking Paper

A virtual screening benchmarking study could potentially fit JCE if framed as:

- **Laboratory Experiment:** If the docking/VS workflow is presented as a student exercise with assessed learning outcomes
- **Activity:** If structured as a guided computational activity for undergraduate/graduate courses
- **Technology Report:** If focused on software tools and technology integration in education
- **Tutorial (NEW 2025):** If presented as a practical guide for teaching VS benchmarking methodology with sufficient detail for adoption
- **Article (CER):** If it includes chemical education research data on student learning outcomes

**Key requirement:** The manuscript must demonstrate clear pedagogical value and connection to teaching/learning -- purely methodological research without educational context would not fit JCE's scope. Frame the work around how students learn computational drug discovery concepts, not just the technical methodology itself.

---

## References (Complete List)

1. Hawkins PCD, Warren GL, Skillman AG, Nicholls A. "How to do an evaluation: pitfalls and traps." *J Comput Aided Mol Des.* 2008; 22(3-4):179-190. DOI: 10.1007/s10822-007-9166-3

2. Hawkins PCD, Warren GL, Skillman AG, Nicholls A. Erratum to: "How to do an evaluation: pitfalls and traps." *J Comput Aided Mol Des.* 2008; 22(3-4):191-192. DOI: 10.1007/s10822-008-9201-z

3. Nicholls A. "What do we know and when do we know it?" *J Comput Aided Mol Des.* 2008; 22(3-4):239-255. DOI: 10.1007/s10822-008-9170-2

4. Truchon JF, Bayly CI. "Evaluating virtual screening methods: good and bad metrics for the 'early recognition' problem." *J Chem Inf Model.* 2007; 47(2):488-508. DOI: 10.1021/ci600426e

5. Mysinger MM, Carchia M, Irwin JJ, Shoichet BK. "Directory of Useful Decoys, Enhanced (DUD-E): Better Ligands and Decoys for Better Benchmarking." *J Med Chem.* 2012; 55(14):6582-6594. DOI: 10.1021/jm300687e

6. Stein RM, et al. "Property-Unmatched Decoys in Docking Benchmarks." *J Chem Inf Model.* 2021; 61(1):21-36. DOI: 10.1021/acs.jcim.0c00598

7. Tran-Nguyen VK, Jacquemard C, Rognan D. "LIT-PCBA: An Unbiased Data Set for Machine Learning and Virtual Screening." *J Chem Inf Model.* 2020; 60(9):4263-4273. DOI: 10.1021/acs.jcim.0c00155

8. Chen L, et al. "Beware of Simple Methods for Structure-Based Virtual Screening: The Critical Importance of Broader Comparisons." *J Chem Inf Model.* 2023. DOI: 10.1021/acs.jcim.3c00218

9. Sieg J, Flachsenberg F, Rarey M. "In Need of Bias Control: Evaluating Chemical Data for Machine Learning in Structure-Based Virtual Screening." *J Chem Inf Model.* 2019. DOI: 10.1021/acs.jcim.8b00712
