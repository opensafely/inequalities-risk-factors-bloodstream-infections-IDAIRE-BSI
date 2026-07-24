# Full risk-factor forest definitions

## Purpose and estimand

This branch extends the established matched case-control analysis to the 60 clinical characteristics reported by van Staa and colleagues in *Infection* 2024, together with the study's existing deprivation, ethnicity, frailty, BMI, smoking, antibiotic, multimorbidity, care-home, and peri-index COVID-19 variables.

Each characteristic is analysed in a separate conditional logistic regression:

`resistance-coded BSI case ~ characteristic + strata(matched set)`

The estimates are crude matched odds ratios. They should not be described as mutually adjusted effects or causal effects. The established resistant-BSI cases, general-population controls, matched sets, and inherited control index dates are reused. Additional clinical histories are extracted in a second pass and do not redefine either cohort.

## Ascertainment principles

- Primary-care diagnoses use curated SNOMED CT or CTV3 codelists where an appropriate list is available.
- Secondary-care diagnoses use ICD-10 prefixes in APCS spells admitted before the matched index date.
- A factor combines primary-care and secondary-care history where suitable definitions are available in both sources.
- Absence means no qualifying coded history in the available source data.
- The definitions reproduce the factor labels and broad concepts in the published paper. The paper's original CPRD code lists were not available in the article, so these are OpenSAFELY-compatible operational definitions and should receive clinical review before interpretation.

## Patient characteristics

| Characteristic | Operational definition |
|---|---|
| Deprivation | Existing IMD quintile at the established extraction date, Q5 least deprived as reference |
| Ethnicity | Existing six-category combined primary-care and SUS ethnicity, White as reference |
| Frailty | Existing NHSD mild, moderate, and severe frailty SNOMED CT refsets, none as reference |
| BMI | Latest valid primary-care BMI before index date, restricted to adults and values 10-100 kg/m2; categories <18.5, 18.5 to <25, 25 to <35, 35 to <40, 40 or more, and missing |
| Smoking | Existing smoking status, never as reference |
| Prior-year antibiotics | Existing 0, 1, 2-3, and 4 or more course categories |
| Antibiotics within 6 weeks | Existing dm+d antibiotic exposure flag |
| Multimorbidity | Existing count bands 0, 1, 2, and 3 or more |
| Care-home residence | Existing OpenSAFELY care-home status definition |
| Peri-index COVID-19 | Existing COVID-19 record within 6 weeks of the index date |

## Clinical characteristics

| Factor | Primary-care definition | Prior APCS ICD-10 definition or derivation |
|---|---|---|
| Activity limitations | None added | Z73.6, Z74.0-Z74.3, Z74.8-Z74.9 |
| Alcohol problems | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Anaemia | None added | D50-D64 |
| Anorexia or bulimia | None added | F50.0-F50.3 |
| Anxiety | OpenSAFELY anxiety disorders SNOMED CT codelist | F40-F41 |
| Arthritis | OpenSAFELY osteoarthritis CTV3 codelist | M05-M09, M13, M15-M19 |
| Asthma | Existing NHSD asthma SNOMED CT refset | Not added |
| Atrial fibrillation | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Autoimmune disease | Existing rheumatoid arthritis, connective tissue disorder, inflammatory bowel disease, and multiple sclerosis flags | D59.1, D69.0, G35, K50-K51, M30-M36 |
| Cancer | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Cerebrovascular disease | Existing Bristol stroke and transient ischaemic attack SNOMED CT codelist | Not added |
| Chronic kidney disease | Existing PRIMIS CKD stage 3-5 SNOMED CT codelist | Not added |
| Chronic liver disease or viral hepatitis | Existing PRIMIS chronic liver disease SNOMED CT codelist, which includes chronic viral hepatitis | Not added |
| Chronic sinusitis | None added | J32 |
| Connective tissue disorder | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| COPD | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Dementia | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Depression | NHSD depression SNOMED CT refset | F32-F33 |
| Diabetes | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Diverticular disease | None added | K57 |
| Dizziness | OpenSAFELY dizziness symptom SNOMED CT codelist | R42 |
| Deep-vein thrombosis | None added | I80.1-I80.3, I82.4-I82.5 |
| Dyspnoea | OpenSAFELY breathlessness symptom SNOMED CT codelist | R06.0 |
| Epilepsy | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Falls | NHSD falls SNOMED CT refset | R29.6, W00-W19 |
| Foot problems | None added | L84, L97, M20.1-M20.6, M21.4, M21.6, M77.3-M77.5 |
| Fragility fracture | OpenSAFELY fragility CTV3 codelist | M80 |
| Hearing impairment | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Heart failure | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Heart valve disease | None added | I05-I09, I34-I39 |
| Hemiplegia | None added | G81 |
| HIV | Existing OpenSAFELY HIV/AIDS SNOMED CT codelist | Not added |
| Housebound | Existing OpenSAFELY housebound SNOMED CT codelist | Not added |
| Hyperlipidaemia | OpenSAFELY dyslipidaemia SNOMED CT codelist | E78 |
| Hypertension | Existing NHSD hypertension SNOMED CT refset | Not added |
| Hypotension or syncope | None added | I95, R55 |
| Immunodeficiency disorder | Existing PRIMIS immunosuppression diagnosis SNOMED CT codelist | Not added |
| Inflammatory bowel disease | Existing OpenSAFELY inflammatory bowel disease SNOMED CT codelist | Not added |
| Irritable bowel syndrome | Existing Bristol multimorbidity SNOMED CT codelist | Not added |
| Ischaemic heart disease | Existing Bristol coronary heart disease SNOMED CT codelist | Not added |
| Learning disability | Existing PRIMIS learning disability SNOMED CT codelist | Not added |
| Memory or cognitive problems | None added | R41 |
| Mobility or transfer problems | OpenCodelists poor mobility or housebound SNOMED CT codelist | R26, Z74.0-Z74.3 |
| Multiple sclerosis | NHSD multiple sclerosis SNOMED CT refset | G35 |
| Osteoporosis | Existing NHSD osteoporosis SNOMED CT refset | Not added |
| Pancreatitis | None added | K85, K86.0-K86.3 |
| Parkinson disease | Existing NHSD Parkinson disease SNOMED CT refset | Not added |
| Peptic ulcer disease | NHSD peptic ulcer SNOMED CT refset | K25-K28 |
| Peripheral arterial disease | Existing OpenSAFELY peripheral arterial disease SNOMED CT codelist | Not added |
| Prostate disorders | None added | N40-N42 |
| Psoriasis or eczema | OpenSAFELY psoriasis CTV3 codelist | L20-L30, L40 |
| Rheumatoid arthritis or connective tissue disorder | Union of the existing rheumatoid arthritis and connective tissue disorder flags | Not added |
| Schizophrenia or bipolar disorder | Existing Bristol psychosis and bipolar disorder SNOMED CT codelist | Not added |
| Skin ulcer | None added | L89, L97, L98.4 |
| Sleep disturbance | OpenSAFELY sleep disturbance symptom SNOMED CT codelist | G47 |
| Social vulnerability | None added | Z55-Z65 |
| Thyroid disease | Existing NHSD hypothyroidism SNOMED CT refset | E00-E07 |
| Urinary incontinence | OpenCodelists urinary incontinence SNOMED CT codelist | N39.3-N39.4, R32 |
| Visual impairment | OpenSAFELY visual disturbance SNOMED CT codelist | H53-H54 |
| Weight loss or anorexia | OpenSAFELY weight loss and reduced appetite SNOMED CT codelist | R63.0, R63.4, R64 |

## Disclosure control and release

For a binary characteristic, the odds ratio and confidence interval are suppressed when any case or control by exposure cell contains 1-7 people. For a categorical characteristic, each comparison is suppressed when the reference or comparison level contains 1-7 cases or controls. Counts are not written to the release table. The OpenSAFELY action emits one aggregate file:

`output/tables/full_risk_factor_or_table.csv`

The forest plot is drawn locally from this released table by `analysis/plot_full_risk_factor_forest.R`.
