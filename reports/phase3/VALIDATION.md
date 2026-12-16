# Validation of Phase 3

- Numerical validation passed on the archived cohort: 1,094 unique patients, 1,069 with known pathological stage.
- Four manual Welch statistics, degrees of freedom and confidence limits match scipy.stats.ttest_ind (relative tolerance 1e-12).
- Classical ANOVA matches its sums-of-squares calculation; Welch ANOVA p-value matches the F tail with the calculated degrees of freedom.
- Two-proportion z squared and its p-value match uncorrected Pearson chi-square.
- BH and Holm calculations match fixed reference examples. BY sensitivity leaves all four gene hypotheses unrejected.
- Simulated standard errors for n=25,100,400 are within 4% of the exact empirical-population standard errors.
- All pre-existing analysis code, processed data, figures, and Phase 1/2 reports match the downloaded upstream snapshot byte for byte.
- Persian PDF: 7 pages, visually reviewed; no missing-character, overflow, or layout warnings in the final XeLaTeX build.

Upstream snapshot: bedf65fff2aba73da0a7ac9aaed4ce21d55f6851.
Input SHA-256: d3419700e549bd37db42143346b8949aea0b7d51984ded80ff2e1d16b4057da9.
The validation checks computation and rendering, not the truth of population/model assumptions.
