# Type 2 Diabetes: Cost-Effectiveness Model in R

This is an extension to one of my previous projects titled "t2d-markov-model" (https://github.com/H-D-Wilson/t2d-markov-model) unlike the previous one, this project takes place in R it estimates the cost-effectiveness of adding the drug dapagliflozin a SGLT2 inhibitor, to the standard care of newly diagnosed type 2 diabetes (T2D) patients as the drug has been shown to have some theruputic effect, and is conducted from an NHS hospital-cost perspective. It adds to my previous work by adding costs, quality-adjusted life years (QALYs), a comparison of two different strategies to treat T2D, as well as one way sensitivity analysis and probablistic sensitivity analysis to boot.

The  model is demonstration built from published sources, It is not a policy analysis. There are limitations  and are important considerations when interpreting the result.

## Main result

By using dapagliflozin's own trial hazard ratios (DECLARE-TIMI 58) as well as the NHS Drug Tariff price, the add-on cost is about  **£56 more per patient** over a 9-year period and there was gain in value of **0.005 QALYs** (roughly two days of full health), an **ICER of about £10,900 per QALY**. The treatment option was cost-effective in **83%** of 1,000 probabilistic simulations at £35,000 per QALY and **77%** at £25,000 per QALY. Pooled SGLT2-inhibitor hazard ratios were also tested alongside the DECLARE ratios, the ICER was about £3,800 per QALY.

The conclusion depends primarily on two variables: the macrovascular hazard ratio, whose DECLARE confidence interval includes no effect, and the drug price, which is close to the break even level, you can see more about this in results section ( [Results](#results)).

## Repository layout

```
t2d-HEOR-model-R/
├── R/
│   ├── Markov_matrix.R    # the transition matrix and cohort trace; validated against the Python model
│   ├── inputs.R           # this script reads and checks all inputs, inflates costs and builds base-case parameters
│   ├── model.R            # this script creates  the following custom functions run_model(), apply_hr(), build_arms(), evaluate()
│   ├── analysis.R         # script performs checks, scenarios, year-9 occupancy, drug-price analysis
│   ├── sensitivity.R      #  script does a one-way sensitivity analysis and makes a tornado chart
│   ├── psa.R              #  a probabilistic sensitivity analysis, CE plane, acceptability curve
│   └── run_all.R          # runs all the scripts with both hazard ratios simultaneously 
├── data/                  # all inputs CSVs, sources are included too (see below)
├── results/               # tables and figures written by the scripts
├── figures/               # contains the figures used in the README.md file
├── LICENSE                # includes the details of which specific licenses apply to the code and data
└── renv.lock              # this contains all of the packages used and there specific versions as well as other supporting information
```

## Reproducing the results

```r
renv::restore()
source("R/run_all.R")        # both hazard-ratio sets; outputs in results/
```

To run one set: `HR_SET <- "declare"` or `"pooled"`, then `source("R/analysis.R")`, `source("R/sensitivity.R")` or `source("R/psa.R")`. The random seed is fixed at 42. `analysis.R` runs 4 checks before reporting on: QALYs equal life years when every living-state utility is 1; a £1-per-year baseline cost equals life years; entry costs match an independent hand count; and the two arms are identical when both hazard ratios are 1.

## The model

**Structure.**  There are 5 states in this model, it is derived from the multi-state model used and developed by Kunina et al. (2025): these states include uncomplicated T2D, macrovascular complications (MVC), diabetic kidney disease (DKD), MVC + DKD, and death (absorbing). Annual cycles over 9 years, with a half-cycle correction. Costs and QALYs are discounted at 3.5% a year.

**Cohort and transitions.** The cohort matches Kunina's registry population, these are newly diagnosed adults with no prior MVC or DKD history, and have a mean age 61.6, with 54.7% of population being male. The annual transition probabilities are from my Python model and reproduce its 9-year state period and  shares exactly the same values (84.17% uncomplicated, 8.23% MVC, 1.11% DKD, 0.88% MVC + DKD, 5.61% dead).

**Definitions (Kunina et al., 2025).** MVC is ischaemic heart disease or  cerebrovascular disease these include transient ischemia and stroke. DKD is defined as 3 criteria these include, a GFR below 30, s GFR 30 to 44 with albuminuria; or a GFR 45 to 59 with macroalbuminuria. Once an event occurs the patient stays in that state, there are no recovery transitions.

**Strategies.**

| | Standard care   | Add-on                                                                                             |
|---|-----------------|----------------------------------------------------------------------------------------------------|
| Treatment | Background care | Dapagliflozin 10 mg once daily added to standard care                                              |
| Effect on entering MVC | none            | Hazard ratio 0.93 (0.84 to 1.03), DECLARE-TIMI 58 MACE                                             |
| Effect on entering DKD | none            | Hazard ratio 0.53 (0.43 to 0.66), DECLARE-TIMI 58 renal composite                                  |
| Mortality transitions | unchanged       | unchanged                                                                                          |
| Alternative set | n/a             | Pooled SGLT2-inhibitor meta-analysis: MACE 0.90 (0.85 to 0.95); kidney outcomes 0.62 (0.56 to 0.7) |

Hazard ratios are applied to rates, not probabilities: p' = 1 − (1 − p)^HR.

**Choice of hazard ratios.** The drug-specific trial is the base case because the price is dapagliflozin's, and due to 60% of DECLARE participants having a number of risk factors without an established cardiovascular disease, which resembles Kunina's cohort more closely than the high-risk trials that make up the majority of the pooled estimation. The pooled set is reported alongside it.

**The DKD state** is a weighted mean of 4 components: these are the aforementioned milder eGFR classes, which share the remaining weight equally, and dialysis or transplant, It is assumed to be  **3%** of the state cases (varied from 1% to 10%). This number of cases  is assumed because Kunina does not report the split of these components. Entering DKD does not incur an entry cost, since patients enter it by meeting an eGFR or albuminuria criteria not via an acute event.

## Inputs

All inputs are located in `data/` each one has a source column. It is important to note costs are held at their published values as well as the price year, and are then subsequently inflated once in R to 2026 prices using the Bank of England inflation calculator consumer price inflation, applied from each source’s price year to 2026. The 2026 adjustment is an estimation a small limitation is the NHS own inflation indices were not tested. Costs cover hospital care only, costs outside of hospital care environment are not included.

| Input | Value (2026 prices) | Source                                                                               |
|---|---|--------------------------------------------------------------------------------------|
| Baseline annual hospital cost | £864 | ASCEND reference patient, adjusted for the female share (45.3%)                      |
| MVC entry cost (weighted IHD and stroke) | £13,214 | UKPDS 84, inpatient event-year costs                                                 |
| MVC annual cost afterwards | £1,788 | UKPDS 84, inpatient subsequent-year costs                                            |
| DKD annual cost (3% dialysis or transplant) | £1,604 | ASCEND excess hospital costs by eGFR and albuminuria; ESRD subsequent-year cost      |
| Dapagliflozin 10 mg | £30.24 a year (£2.32 per 28 tablets) | NHS Drug Tariff, 2026                                                                |
| Baseline utility | 0.892 | Clarke et al. (UKPDS 62), Tobit EQ-5D tariff, adjusted for sex and diabetes duration |
| Utilities by state | Uncomplicated 0.892; MVC 0.777; DKD 0.828; MVC + DKD 0.713; death 0 | Baseline minus decrements; combined state assumed additive                           |

DKD components (2019/20 prices before inflation):

| Component | Annual cost | Utility decrement | Source                                                                                       |
|---|---|---|----------------------------------------------------------------------------------------------|
| GFR 45 to 59 with macroalbuminuria | £346 | 0.030 | ASCEND costs; Keng(a), utilities; Keng(b) et al. (2022)                                      |
| GFR 30 to 44 with albuminuria | £841 | 0.072 | as above                                                                                     |
| GFR below 30, not on dialysis | £651 | 0.080 | as above                                                                                     |
| Dialysis or transplant | £20,090 | 0.175 | ASCEND ESRD cost; Bagust and Beale (2005), with Kuo et al. (2021) as the lower value (0.148) |

## Results

### Base case, by share of the DKD state on dialysis or transplant

| Share on dialysis or transplant | Extra cost | Extra QALYs | ICER (per QALY) |
|---|---|---|---|
| 1% | £71 | 0.0051 | £13,873 |
| 3% (base) | £56 | 0.0052 | £10,871 |
| 5% | £42 | 0.0052 | £7,953 |
| 10% | £5 | 0.0054 | £999 |

At year 9 the add-on arm has fewer people in each complication state (MVC 7.94% against 8.23%, DKD 0.60% against 1.11%, both 0.45% against 0.88%) and the same mortality (5.60% against 5.61%), because in the transition probabilities excess mortality is seen in DKD complications modestly, MVC complication is absent of this (annual death probability 0.0061 vs 0.0064 in uncomplicated T2D), and the add-on has no direct effect on death. The QALY gain therefore comes entirely from quality of life.

### Drug price

The result is sensitive to the drug price. The ICER stays below the break-even points only when the annual drug price is under **£47** (£3.61 per 28 tablets) at £35,000 per QALY, or about **£40** (£3.08) at £25,000. It's important to note that the current drug price is below these break-even points (£30).

| Price per 28 tablets | Annual cost | ICER (per QALY) |
|---|---|---|
| £2.32 (Drug Tariff) | £30 | £10,871 |
| £13.92 | £181 | £227,831 |
| £36.59 (branded list price) | £477 | £651,821 |

The generic prices have been falling since the patent expired, so the Drug Tariff figure should be treated as being from a fixed point in time, as it may change.

### One-way sensitivity analysis

![Tornado chart](figures/tornado_declare.png)

The macrovascular hazard ratio dominates over the others. It is the only input where its confidence limits take the net monetary benefit below 0 at either threshold (at its upper limit of 1.03 the add-on offers no macrovascular benefit). In terms of influence they then follow as the MVC utility decrement, the dialysis share, the DKD hazard ratio and the discount rate. Baseline utility and baseline care cost cancel between arms and are omitted from the chart.

### Probabilistic sensitivity analysis (1,000 draws)

| | DECLARE hazard ratios | Pooled hazard ratios |
|---|---|---|
| Mean extra cost | £43 | £11 |
| Mean extra QALYs | 0.0052 | 0.0059 |
| ICER of the means | £8,351 | £1,859 |
| Probability cost-effective at £35,000 | 83% | 99% |
| Probability cost-effective at £25,000 | 77% | 98% |
| Probability cost-saving | 28% | 39% |

![Acceptability curves](figures/ceac_comparison.png)

The costs are drawn from gamma distributions, the utilities are derived from beta distributions, the hazard ratios are from lognormal distributions, and the dialysis part is from a triangular distribution (1%, 3%, 10%) which is an assumption in itself. Transition probabilities and the drug price were fixed.

The primary threshold is £35,000 per QALY, with £25,000 as an additional check, matching NICE's range since April 2nd 2026 [https://www.nice.org.uk/news/articles/changes-to-nice-s-cost-effectiveness-thresholds-take-effect].

## Limitations

- **Important to note that the costs are hospital costs exclusively.** Primary care, community care, background medication, dispensing fees and all other additional costs are excluded. These are largely common to both arms,however the drug's own dispensing cost is not in scope and is possibly as large as the drug itself.
- **The MVC definition is classed as  ischaemic heart disease and stroke only**, following Kunina definition. Heart failure and amputation are excluded, although UKPDS 84 reports them as components of MVC.
- **The Hazard ratios used come from trial composite endpoints** (MACE includes cardiovascular death; and the renal composite includes eGFR decline), these are then applied to model transitions that are defined differently. Cardiovascular death benefits seen in trials are not modelled in this pipeline.
- **Transition probabilities are static annual values** they are converted from Kunina's age-dependent estimations, which ignore competing comorbidities and compounding variables such as ageing. There are no recovery transitions modelled either and no treatment effect on mortality, treatment only affects the rates of entering MVC and DKD.
- **Worth mentioning that the DKD state is simplified.** you see the dialysis part is assumed, patients do not progress through stages within DKD they are fixed, and the costs and decrements come from different studies to one another.
- **Utilities** The utilities use the EQ-5D-3L based values as of 2026, NICE now uses the 5L value set. Also, worthy to mention that the baseline comes from a Tobit model, so its constant is on a latent scale and may exaggerate the average utility. Utilities do not decline with age in reality they would, and the combined MVC + DKD state is assumed to be additive, this was done for practically but is likely an oversimplification.
- **Cost and utility sources differ by country and date.** The transition dynamics are from Swedish registry data, the costs are English in origin, and the utility decrements are from UK and Taiwanese studies from points in time.
- **Drug price and adherence.** The price is a snapshot, full adherence is an assumption, and adverse events and monitoring are not modelled in this instance.
- **The QALY gain is small** about 0.005 per patient, so the result is quite sensitive to small changes in costs can sway this effect.
- The annual mortality for the MVC complication is not higher than the uncomplicated T2D in the  transition probabilities derived from the python model, so avoiding complications leads to no additional gain of life-years in this model, which makes the QALY gain conservative.
- **Uncertainty is partial.** Transition probabilities and the drug price are not varied in the probabilistic analysis which would be more reflective of reality.

## Possible extensions

- The Age-dependent transition hazards from Kunina's Table 4 could make a fine addition.
- Varying the transition probabilities in the probabilistic analysis would be an improvement.
- Adding primary care and medication costs, and heart failure and amputation as additional MVC components would be closer to the real costs.
- Model cardiovascular mortality benefit explicitly, would help elucidate further the effectiveness of the treatment strategy.
- Rebuild the model with a package such as heemod or hesim to for cross-checking the model.

## References

- Kunina, H., Franzén, S. and Kjellsson, M.C. (2025) Modeling of disease progression of type 2 diabetes using real-world data: quantifying competing risks of morbidity and mortality. *CPT: Pharmacometrics & Systems Pharmacology*, 14(3), 606–615. https://doi.org/10.1002/psp4.13301
- Alva, M.L., Gray, A., Mihaylova, B., Leal, J. and Holman, R.R. (2015) The impact of diabetes-related complications on healthcare costs: new results from the UKPDS (UKPDS 84). *Diabetic Medicine*. 32(4), 459-466
- Keng, M. J., Leal, J., Bowman, L., Armitage, J., Mihaylova, B. (2022) ASCEND Study Collaborative Group. Hospital costs associated with adverse events in people with diabetes in the UK. Diabetes, obesity & metabolism, 24(11), 2108–2117. https://doi.org/10.1111/dom.14796 (a)
- Keng, M. J., Leal, J., Bowman, L., Armitage, J., Mihaylova, B., & ASCEND Study Collaborative Group (2022). Decrements in health-related quality of life associated with adverse events in people with diabetes. Diabetes, obesity & metabolism, 24(3), 530–538. https://doi.org/10.1111/dom.14610 (b)
- Clarke, P., Gray, A. and Holman, R. (2002) Estimating utility values for health states of type 2 diabetic patients using the EQ-5D (UKPDS 62). *Medical Decision-Making*, 22(4), 340–349.
- Bagust, A. and Beale, S. (2005) Modelling EuroQol health-related utility values for diabetes-related complications from CODE-2 data. *Health Economics*. 14, 217–230
- Kuo, S., Yang, C. T., Chen, H. Y., & Ou, H. T. (2021) Valuing health states of people with type 2 diabetes: analyses of the nationwide representative linked databases. *Journal of Diabetes Investigation*. 12(9), 1749–1758.
- Tan et al. (2024) Health state utility values ranges across varying stages and severity of type 2 diabetes-related complications: a systematic review. *PLOS ONE*. https://doi.org/10.1371/journal.pone.0297589
- Wiviott, S.D. et al. (2019) Dapagliflozin and cardiovascular outcomes in type 2 diabetes (DECLARE-TIMI 58). *New England Journal of Medicine*, 380, 347–357.
- McGuire, D.K. et al. (2021) Association of SGLT2 inhibitors with cardiovascular and kidney outcomes in patients with type 2 diabetes: a meta-analysis. *JAMA Cardiology*.6(2), 148-158.
- UK eCKD Guide, The Renal Association (2019).
- NHS Business Services Authority, Drug Tariff, 2026.
- NICE health technology evaluations manual and cost-effectiveness thresholds, https://www.nice.org.uk/news/articles/changes-to-nice-s-cost-effectiveness-thresholds-take-effect.
