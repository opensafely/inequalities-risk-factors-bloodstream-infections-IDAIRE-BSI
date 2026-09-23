# IDAIRE-BSI

[View on OpenSAFELY](https://jobs.opensafely.org/repo/https%253A%252F%252Fgithub.com%252Fopensafely%252Finequalities-risk-factors-bloodstream-infections-IDAIRE-BSI/)

## Study purpose

This repository contains the analysis code and codelists for [OpenSAFELY Project 198](https://www.opensafely.org/project/198/), examining inequalities and patient factors associated with antibiotic-resistance-coded bloodstream infection in England before, during and after the COVID-19 pandemic. The study uses linked OpenSAFELY-TPP records from June 2017 to June 2025 and includes matched case-control analyses, comparisons within the bloodstream-infection cohort, temporal trends and 30-day mortality.

The analysis workflow is defined in `project.yaml`. Research code is in `analysis/`, and codelists and their source metadata are in `codelists/`. Files in `dummy_tables/` are synthetic inputs for local workflow validation. They are not patient-level study records. The `output/` and `logs/` directories contain only tracked placeholder files; study results are managed through the OpenSAFELY output-release process.

Details of the purpose and any published outputs from this project can be found at the link above.

The contents of this repository MUST NOT be considered an accurate or valid representation of the study or its purpose. 
This repository may reflect an incomplete or incorrect analysis with no further ongoing work.
The content has ONLY been made public to support the OpenSAFELY [open science and transparency principles](https://www.opensafely.org/about/#contributing-to-best-practice-around-open-science) and to support the sharing of re-usable code for other subsequent users.
No clinical, policy or safety conclusions must be drawn from the contents of this repository.

# About the OpenSAFELY framework

The OpenSAFELY framework is a Trusted Research Environment (TRE) for electronic
health records research in the NHS, with a focus on public accountability and
research quality.

Read more at [OpenSAFELY.org](https://opensafely.org).

# Licences
As standard, research projects have a MIT license. 
