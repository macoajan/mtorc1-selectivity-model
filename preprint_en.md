# Anabolic selectivity in the cachexia of KRAS G13D metastatic colorectal cancer: a multimodal mechanistic model identifies β-hydroxy-β-methylbutyrate as a candidate "signal-without-substrate" agent

**Álvaro L. Maroto-Conde**
Universidad de Córdoba, Córdoba, Spain
Correspondence: i82macoa@uco.es

*Hypothesis-article preprint. Hypothesis-generating model with largely uncalibrated parameters; predictions are relative and falsifiable. Not clinical guidance nor a supplementation recommendation.*

---

## Abstract

Cancer cachexia poses a therapeutic paradox: preserving muscle mass would call for **activating** mTORC1 in skeletal muscle, yet mTORC1 is also the growth engine of the tumor. In KRAS-mutant metastatic colorectal cancer (mCRC), the tumor carries constitutively elevated mTORC1, sharpening the dilemma. We ask whether a **selective** nutrition-and-exercise strategy exists—one that activates muscle mTORC1 without feeding the tumor—and build a multimodal mechanistic model to explore it, particularized to the KRAS **G13D** variant.

Four independent formalizations (a two-compartment ODE system, its optimization, a global Sobol sensitivity analysis, and a Boolean logical-network model) converge on a single control node: selectivity is governed by the state of the tumoral mTORC1 gate, whose fulcrum is **nutrient-independent amino-acid sensing** (macropinocytosis→Rag). A targeted novelty check revealed that the initial premise—a tumor metabolically **decoupled** from leucine—conflicts with recent evidence that KRAS-mutant tumors can be **leucine-avid**. We reformulate the model under this corrected premise and propose **β-hydroxy-β-methylbutyrate (HMB)**, a leucine metabolite that supplies the muscle anabolic signal without being a BCAA substrate the tumor can accumulate. In the reformulated, evidence-anchored model, a protocol of **pulsed HMB + resistance exercise** outperforms leucine in both selectivity and mass preservation, and the advantage **grows with the tumor's leucine avidity**. We derive falsifiable hypotheses (H1–H7) and an isogenic G13D experimental design to test them.

**Keywords:** cachexia; colorectal cancer; KRAS G13D; mTORC1; β-hydroxy-β-methylbutyrate; metabolic selectivity; mechanistic modeling.

---

## 1. Introduction

Cachexia affects a large proportion of patients with advanced cancer and contributes directly to mortality through loss of lean mass. Skeletal muscle acts as an amino-acid reservoir that the hypercatabolic state mobilizes at the expense of lean mass, a feature shared across multiple conditions (sepsis, trauma, organ failure, aging) [1]. Nutritional intervention seeks to reverse this balance but runs into an unresolved tension: the amino acids and anabolic agents that preserve muscle may also nourish the tumor. This tension—"do we feed the patient or the tumor?"—is under active review [2], yet lacks an operative mechanistic solution.

The problem worsens in tumors with a constitutively active PI3K/AKT/mTORC1 axis. In KRAS-mutant mCRC, oncogenic signaling keeps mTORC1 elevated with relative independence from nutritional state. The **G13D** variant is of particular interest: it retains some intrinsic GTP hydrolysis and residual GAP sensitivity—unlike codon-12 mutations—but drives mTORC1 through a dual route (ERK→RSK→TSC2 and PI3K→AKT→TSC2→Rheb), suggesting a distinctive signaling phenotype that has not been characterized in detail.

We ask whether the selectivity paradox is even resolvable in principle and, if so, which levers control it. We approach the question with a deliberately multimodal mechanistic model: not a single equation, but four formalizations with different mathematical assumptions, so that conclusions surviving a change of formalism can be attributed to the structure of the problem rather than to the details of any one model.

## 2. The model

### 2.1 Structure

The core is a two-compartment ordinary-differential-equation (ODE) system of 11 states coupling a **muscle** compartment (mTORC1, AMPK, myofibrillar protein synthesis, mass) and a **tumor** compartment (mTORC1, Warburg-type glycolytic flux, lactate, proliferation) through shared systemic pools (leucine, insulin, glucose). Signaling to mTORC1 is represented with Hill functions over the nutrient and mechanical inputs. Three selectivity levers structure the model:

- **L1 (muscle response to exercise):** resistance exercise opens a post-effort sensitization window that amplifies the muscle anabolic response. Well-supported premise.
- **L2 (tumoral oncogenic floor, `F_G13D`, and nutrient decoupling, `d`):** the tumor maintains a nutrient-independent mTORC1 floor; `d` measures how far it decouples from the systemic pool. Central hypothesis.
- **L3 (differential tumor exposure to exercise, `θ`):** of uncertain sign; downgraded to an unknown after evidence that exercise may normalize tumor vasculature.

The selectivity metric is the Anabolic Selectivity Index **ASI = ∫S dt / ∫(T·G) dt**, the ratio of cumulative muscle protein synthesis to cumulative tumoral activity (mTORC1 × Warburg).

### 2.2 Evidence anchoring

The four premises that carry the model's weight were put through a grounding pass over recent literature (26 verified sources). Anabolic resistance (P1) and exercise amplification of muscle anabolism (P2) held up. The premise of reduced pulse delivery to the tumor (P3) was qualified: aerobic exercise can **normalize** tumor vasculature and increase delivery, opposite in sign to what was assumed. The decisive premise—G13D nutrient decoupling (P4)—had only indirect support and was flagged explicitly as a hypothesis to be swept.

## 3. Model results

### 3.1 Selectivity is achievable and is governed by timing relative to exercise

Comparing four protocols with **matched** leucine budget (continuous refeeding; pulses; pulses+exercise; pulses+exercise+carbohydrate restriction), the **pulses + resistance exercise** protocol maximizes the ASI (+47% over continuous refeeding) and is the only one that preserves muscle mass. The protocol's selectivity comes from the exercise window (L1), not from the tumoral floor.

![F1 · Muscle vs tumoral mTORC1 trajectories by protocol]({{artifact:art_cde46413-5d16-47a0-81a5-6b3b618ac2c0}})

![F4 · Selectivity index by protocol]({{artifact:art_6e70f127-7dd3-4591-a017-d226efdb2bb3}})

### 3.2 Optimization confirms the timing independently

A differential-evolution optimization (fixed leucine budget, mass-preservation constraint) improves the ASI by +56% over the best manual design and, without being told to, places the pulse **+1.4 h after exercise**—independently confirming the timing hypothesis.

### 3.3 Selectivity is a pure two-parameter tumoral interaction

Global Sobol sensitivity analysis (4608 evaluations, 8 parameters) shows that ASI variance concentrates almost entirely in the **interaction** between the oncogenic floor `F_G13D` and the decoupling `d` (first-order indices ≈0, total indices ≈1 for both). At the optimized protocol, muscle and exercise biology has total effect ≈0—it is already optimized. The differential-exposure parameter `θ` (L3) has the smallest effect of all, validating its downgrade to an unknown.

![F9 · Global Sobol sensitivity and the F×d interaction]({{artifact:art_bd4daf3a-86a9-40c1-ad81-2f408ccc672c}})

### 3.4 Selectivity emerges from a disaggregated logical network and is structurally robust

A 9-node Boolean model that disaggregates the scalar mTORC1 proxy reproduces the selectivity phenotype **inheriting nothing from the ODE**. The tumoral floor is 100% robust to update order (200/200 asynchronous runs) and is broken only by two interventions: inhibiting macropinocytosis (closing the Rag branch) or knocking out both KRAS arms simultaneously. This molecularly identifies the abstract parameter `d` as **nutrient-independent amino-acid sensing via macropinocytosis**.

![F10 · mTORC1 logical network and structural robustness]({{artifact:art_f6f6e4c2-0083-40d2-b28f-a6821d102a28}})

## 4. A conflict with the evidence and its reformulation

### 4.1 The tumor may be leucine-avid, not decoupled

A targeted novelty check revealed that the central decoupling premise conflicts with recent evidence: in KRAS-mutant CRC, BCAAs (leucine included) can **accumulate** and activate mTORC1, and their restriction inhibits proliferation [3]. More generally, BCAA-metabolism dysregulation is **tumor-type-dependent**—it can be accumulation or increased catabolism—and exerts its pro-tumoral effects in part by activating mTORC [4]. If the G13D tumor is leucine-avid, pulsing leucine for the muscle would feed it too. This metabolic divergence is documented at the tissue level: in a C26 tumor mouse model, tumor tissue accumulates BCAAs with elevated BCKD activity while skeletal muscle of tumor-bearing animals shows reduced BCAA concentrations [5]—a tumor-accumulates/muscle-depletes gradient that is precisely what a "signal-without-substrate" strategy could exploit.

### 4.2 HMB as a "signal-without-substrate" agent

We reformulate the model under the corrected premise (leucine-avid tumor) and propose replacing leucine with **β-hydroxy-β-methylbutyrate (HMB)**, its metabolite. The rationale is mechanistic: HMB preserves the muscle **anabolic signal**—it potentiates protein synthesis and attenuates catabolism [6, 7]—but is **not a BCAA substrate** the tumor can accumulate and catabolize through the ECHS1/mTORC1 route. In a mouse model of esophageal squamous cell carcinoma with cachexia, HMB rescued grip strength and gastrocnemius weight to the levels of non-tumor animals [8]—evidence of muscle preservation in the presence of tumor, although that study did not quantify tumor weight, so the premise that the tumor "does not see it" remains a hypothesis to be tested (H7), not a datum. Notably, HMB in oncology has been studied as a generic perioperative support supplement [9], not as a metabolic-selectivity lever—the angle we propose.

### 4.3 The HMB advantage grows with tumor avidity

In the iso-dose, iso-timing comparison (HMB pulse vs leucine pulse), against a leucine-avid tumor background, HMB outperforms leucine in both ASI and mass preservation, and **the advantage increases monotonically with the tumor's leucine avidity**. After anchoring the three HMB-channel parameters to the available evidence (order-of-magnitude anchoring: 3 parameters against 3 observations), the conclusion survives at more conservative magnitudes. Notably, the calibrated value of the fraction of HMB the tumor "sees" (≈0.07) was **not imposed** but fixed by the observation that HMB preserves muscle mass without increasing body weight in the tumor-bearing mouse model. The absence of a tumor-weight increase is a *mechanistic assumption* of the model (HMB is not a BCAA substrate), not a measured datum—the available study did not quantify tumor weight—and is precisely what H7 proposes to verify.

![F12 · HMB reformulation calibrated to evidence]({{artifact:art_315a7526-0841-4054-84cc-09dc8ba3eb6d}})

Conceptually, this turns the original model's weakness into its strongest hypothesis: selectivity no longer depends on the tumor being decoupled (a fragile premise) but on a property **of the agent**—HMB is signal for muscle and non-substrate for tumor—which is measurable and robust.

### 4.4 HMB decouples selectivity from its most fragile parameter

A second Sobol analysis (4608 evaluations, fixed HMB protocol) quantifies this robustness. In the original leucine model, the nutrient-coupling parameter `d` carried almost all tumoral variance (total index ≈1.0). In the HMB model, the analogous parameter—the fraction of HMB the tumor "sees," `hmb_tumor_vis`—has the **smallest total index of the eight parameters** (≈0.007). That is, under an HMB protocol, selectivity becomes practically **insensitive** to how much of the agent the tumor takes up, because it takes up very little in any case. Variance shifts to being dominated by the intrinsic oncogenic floor `F_G13D` (total index 0.64)—a property of the tumor, not of the intervention—and, second, by leucine avidity, which participates in the higher-order interactions. This result is the quantitative signature of the signal-without-substrate thesis: HMB does not improve a number but **removes the system's dependence on the nutrient axis that previously governed it**.

![F13 · Global Sobol sensitivity over the HMB branch: the nutrient axis ceases to dominate]({{artifact:art_dc1bf388-720a-4ec0-aaa8-136662e074bc}})

## 5. Falsifiable hypotheses

| # | Prediction | Refutation experiment |
|---|---|---|
| H1 | The optimal anabolic pulse sits ~1 h post-resistance-exercise | Myofibrillar FSR (D₂O) × timing in a G13D mouse model |
| H2 | Exercise, not carbohydrate restriction, is the dominant lever of selectivity and mass preservation | 2×2 factorial design exercise × carbohydrate restriction |
| H3 | A post-exercise window with a duration threshold exists | p-S6K1/FSR kinetics post-exercise, cachectic vs healthy |
| H4 | The window is set by the joint floor-vs-decoupling balance, not by either alone | Basal p-S6K1 **and** leucine response in isogenic lines |
| **H6** | In a leucine-**avid** G13D tumor, pulsed HMB + exercise preserves muscle as well as or better than leucine with lower tumoral drive; the difference grows with avidity | Isogenic G13D (± KRAS-WT) × {leucine, HMB, control} × {± leucine restriction}: tumor p-S6K1 and proliferation; MPS (D₂O) and lean mass. **Refuted if** HMB activates tumoral mTORC1 like leucine or fails to preserve muscle |
| **H7** | HMB does not enter tumoral BCAA catabolism (ECHS1 route)—the origin of its selectivity | Metabolic tracing of labeled HMB in G13D organoids |

**Candidate biomarkers:** (1) fasting tumoral basal mTORC1 (p-S6K1/p-4E-BP1) as a predictor of window width; (2) tumor leucine avidity (BCAA accumulation, p-S6K1 response to leucine) as a criterion for choosing HMB over leucine.

## 6. Discussion

Four formalizations with different assumptions converge on a single control node—the strongest robustness evidence an uncalibrated model can offer: the conclusion depends on the structure of the problem, not on parameter values. The main contribution is not quantitative but conceptual—the formalization of a therapeutic paradox and the identification of a "signal-without-substrate" solution—together with a set of falsifiable predictions and a concrete experimental design to test them.

A distinctive methodological feature of this work is that the model **was tested against the literature and changed as a result**: the initial decoupling premise was replaced by leucine avidity, and that correction led directly to the HMB hypothesis. A model that corrects its own favored premise when the evidence demands it is fulfilling its hypothesis-generating role.

Positioning relative to prior modeling is modest: theoretical-experimental analyses of muscle anabolic agents exist [10], but, to the extent of our review, no model formalizes muscle-vs-tumor **selectivity** in cancer cachexia or proposes HMB as a metabolic-selectivity lever. A systematic screen of the HMB×cancer intersection (nine publications with both terms in the title) found none proposing HMB as a selective agent or evaluating whether it is a tumoral metabolic substrate: all study it as a generic support or mass-preservation supplement.

The strategy we propose is furthermore **complementary, not competing**, with the dominant mTORC1 line in oncology. The literature seeks to *inhibit* mTORC1 in the tumor—e.g., with selective nano-inhibitors that interfere with the lysosomal Arg-SLC38A9-mTORC1 axis [11]; our proposal seeks to *activate* mTORC1 in muscle without touching the tumoral one. The two could be combined.

A clinical argument reinforces the relevance of a mechanistically targeted use: trials of generic HMB in cancer have yielded inconsistent or negative results—a phase II trial of HMB/Arg/Gln in advanced lung cancer found no benefit in lean-mass preservation and was halted [12]. If undifferentiated HMB does not work, the reasonable path is not to discard it but to administer it where and when the model predicts selectivity: timed on the exercise window and in the tumor subgroup with the appropriate biology.

## 7. Limitations

This is a hypothesis-generating model, not a quantitative predictor. (1) Parameters are largely uncalibrated to patient or G13D-specific data, so predictions are relative. (2) The HMB channel is order-of-magnitude anchored (no confidence intervals), and one of its anti-catabolic parameters reached its bound, signaling a possible mass-preservation route not captured. (3) The leucine-avidity and tumoral-HMB-visibility parameters are hypothesis axes not directly measured for G13D—they are the first thing the experiment must verify. (4) The model assumes well-mixed compartments, with no tissue pharmacokinetics or intratumoral gradients. (5) The ASI metric is a ratio numerically unstable at the edges of parameter space; the horizon is short (7 days) and does not include real tumor-growth dynamics.

## 8. Conclusion

Anabolic selectivity in the cachexia of KRAS G13D mCRC is, according to this model, achievable in principle, and its control point is the tumoral mTORC1 gate—specifically nutrient-independent amino-acid sensing. If the G13D tumor turns out to be leucine-avid, HMB emerges as a rational candidate by its signal-without-substrate nature, with an advantage that scales with the severity of the problem. The predictions are falsifiable and the decisive experiment—isogenic G13D lines treated with leucine vs HMB—is feasible and inexpensive. The model does not recommend an intervention; it points to what to measure first.

---

## Materials and methods (summary)

ODE model integrated with `scipy.integrate.solve_ivp` (LSODA). Optimization by `differential_evolution`. Global Sobol sensitivity with Saltelli sampling (SALib, N=256). Boolean model with synchronous and asynchronous updating (200 seeds). Literature searches over Europe PMC (intensive search of 10 queries × 200 records, 1447 unique); language-model-assisted novelty screening over the decisive subsets, with binary classification of each HMB×cancer publication against the selectivity claim; cited PMIDs verified against retrieved abstracts. Code and data in the modules `mtorc1_model.py`, `mtorc1_reform.py`, `mtorc1_optimize.py`, `mtorc1_boolean.py` and associated data files. All figures at 300 dpi.

## Declarations

**Ethics approval:** Not applicable. This is an in-silico modeling study using no human or animal data; no ethical approval was required.

**Funding:** This research received no external funding.

**Competing interests:** The author declares no competing interests.

**Data and code availability:** The model modules (`mtorc1_model.py`, `mtorc1_reform.py`, `mtorc1_optimize.py`, `mtorc1_boolean.py`) and all analysis data files (Sobol samples and indices, protocol definitions, calibration and search records) are available in the [associated public repository](https://github.com/macoajan/mtorc1-selectivity-model/).

*Statement: research and mechanistic-modeling content. Not medical advice. Treatment, nutrition, and supplementation decisions for oncology patients rest with qualified healthcare professionals with access to the full clinical context.*

---

## References

1. Corsetti G, Pasini E. Amino Acids as Metabokines in Hypercatabolic States: Rethinking Nutritional Protein-Based Strategies Beyond Caloric Support. Nutrients. 2026:1703. PMID:42280346. doi:10.3390/nu18111703  
2. Corsetti G, Pasini E, Romano C, Dioguardi FS. Amino Acids Supplementation in Cancer: What Do We Feed, the Patient or the Tumor?. Nutrients. 2025:2813. PMID:40944200. doi:10.3390/nu17172813  
3. Li Z, Liu Z, Lin M, Pan H, Liu Y, Liu Y, et al. Acetylation-induced degradation of ECHS1 enhances BCAA accumulation and proliferation in KRAS-mutant colorectal cancer. Journal of experimental & clinical cancer research : CR. 2025:164. PMID:40437561. doi:10.1186/s13046-025-03399-3  
4. Wang L, Shi F, Cao Y, Xie L. Multiple roles of branched-chain amino acid metabolism in tumour progression. Journal of biomedical science. 2025:41. PMID:40205401. doi:10.1186/s12929-025-01132-y  
5. Zerrouk M, Delfinis LJ, Perry CGR, Adegoke OAJ. Differential branched-chain amino acid metabolism in tissues of tumor-bearing male mice. American journal of physiology. Regulatory, integrative and comparative physiology. 2026:R694-R714. PMID:42126062. doi:10.1152/ajpregu.00320.2025  
6. Smith K, Smith K, Abdullah H, Rudrappa S, Gates A, Lewis J, et al. The Effect of β-Hydroxy-β-Methyl Butyrate (HMB) upon Acute Fed-State Muscle Protein Turnover in Older Men and Women: A Randomized Double-Blind Controlled Crossover Clinical Trial. Nutrients. 2026:1449. PMID:42124050. doi:10.3390/nu18091449  
7. Wilkinson DJ, Gallagher IJ, Crossland H, Pereira SL, Rueda R, Phillips BE, et al. The Influence of Acute Beta-Hydroxy Beta-Methylbutyrate (HMB) Ingestion on the Human Skeletal Muscle Transcriptome. Nutrients. 2026:434. PMID:41683256. doi:10.3390/nu18030434  
8. Yamamoto M, Koyanagi K, Nishi T, Kazuno A, Shoji Y, Ninomiya Y, et al. Effects of β-hydroxy-β-methylbutyrate on skeletal muscle loss in a mouse model of esophageal squamous cell carcinoma. Annals of translational medicine. 2025:71. PMID:41502437. doi:10.21037/atm-25-126  
9. Takebayashi K, Kaida S, Otake R, Fukuo A, Miyake T, Kojima M, et al. HMB/Arg/Gln may improve short-term outcomes after esophagectomy in patients with thoracic esophageal cancer. Diseases of the esophagus : official journal of the International Society for Diseases of the Esophagus. 2025:doae121. PMID:39780739. doi:10.1093/dote/doae121  
10. Quiroga I, Cardenas-Garcia M, Hernández-Linares MG, Guerrero-Luna G, Flores-Manuel F. Theoretical-Experimental Analysis to Elucidate the Mechanism of Action of Novel Anabolic Agents. Molecules (Basel, Switzerland). 2025:4486. PMID:41302540. doi:10.3390/molecules30224486  
11. Kong L, Xu K, Bao X, Ye K, Fan D, Wang N, et al. mTORC1 Selective Nano-Inhibitor by Disrupting the Lysosomal Arginine-SLC38A9- mTORC1-CDKs Axis for Precision Bladder Cancer Therapy. Advanced materials (Deerfield Beach, Fla.). 2025:e2504798. PMID:40613244. doi:10.1002/adma.202504798  
12. Pascoe J, Jackson A, Gaskell C, Gaunt C, Thompson J, Billingham L, et al. Beta-hydroxy beta-methylbutyrate/arginine/glutamine (HMB/Arg/Gln) supplementation to improve the management of cachexia in patients with advanced lung cancer: an open-label, multicentre, randomised, controlled phase II trial (NOURISH). BMC cancer. 2021:800. PMID:34247580. doi:10.1186/s12885-021-08519-8  
13. Budagyan K, Cannon AC, Chatoff A, Benton D, Kurimchak AM, Araiza-Olivera D, et al. KRAS G12V mutation-selective requirement for ACSS2 in colorectal adenoma formation. Cell reports. 2025:115444. PMID:40131933. doi:10.1016/j.celrep.2025.115444  
