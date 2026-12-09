# Caregiver guesses in a small randomized ADHD study

**Finding:** Caregivers in the sham group were more likely to guess “sham” than caregivers in the active group. The direction of this descriptive difference holds under every completion of the eight missing caregiver responses, but the reported counts do not establish that caregivers knew the assignment or that guesses biased their symptom ratings.

Source: [Schlechter et al., JAMA Network Open, December 3, 2026](https://doi.org/10.1001/jamanetworkopen.2026.46972), Figure 1, Table 3 and Blinding Integrity; [PubMed abstract](https://pubmed.ncbi.nlm.nih.gov/43131047/). All inputs are published anonymous aggregate counts. This audit concerns masking in the trial and gives no treatment or device instructions.

## What the aggregate counts can establish

Among caregivers who answered after the intervention, 10/19 (52.6%) in the sham arm and 3/17 (17.6%) in the active arm guessed sham, a **35.0-percentage-point** gap. The two other responses were “active” (5/19 vs 7/17) and “uncertain” (4/19 vs 7/17). These three categories are not equivalent, and an uncertain response is not missing.

Four guesses in each randomized arm were unavailable: there were 23 assigned sham and 21 assigned active. If each missing response were filled with a hypothetical answer from the same three choices, the caregiver gap stays between **10.1 and 46.6 points**, depending on the assignment. The minimum puts all four missing active-arm answers in “sham” and none of the missing sham-arm answers there: 10/23 − 7/21. The maximum is 14/23 − 3/21. These are sharp finite-sample bounds, not confidence intervals or a claim about guesses caregivers who never started the trial actually would have made.

The comparable participant-reported gap is 4.0 points among respondents (3/19 vs 2/17), and could range from −15.5 to +20.9 points with all missing responses included. Thus the directional result is specific to caregiver guesses.

## Why this does not settle masking or efficacy

The article reports omnibus exact P values of .11 (caregivers) and .90 (participants). The probability-ordered conditional exact implementation here gives .10458 and .90296, respectively. The focused caregiver sham-vs-other contrast gives nominal two-sided Fisher P=.04114, but this is a post hoc contrast, not confirmatory evidence. Its P value can range from .00206 to .54774 across missing-response completions. The descriptive direction is robust to missingness, but statistical significance is not. A nonsignificant omnibus test also does not show equivalence of the response distributions.

The parent-rated inattention estimate was exploratory, and the prespecified working-memory outcome did not show a statistically significant between-arm difference. There are no linked tables here pairing caregiver beliefs with reported symptoms. The counts cannot distinguish accurate recognition, guesses influenced by other cues or by changes in the child, response conventions, or random imbalance. They cannot detect, establish, or adjust for expectation effects on ratings.

## Replay

Run `python3 check.py` (standard library only). It sums exact conditional table probabilities and exhausts the 225 possible count completions per respondent type. Independent closed-form checks verify the binary bounds. With SciPy installed, `python3 independent.py` verifies the observed P values via sequential hypergeometric probabilities and SciPy's binary exact test. Outputs are in `results.txt` and `independent.txt`.
