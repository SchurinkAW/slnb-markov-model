SLNB Markov model
R code for a Markov microsimulation that projects distant metastasis-free survival (DMFS) in melanoma for two strategies:

SLNB: patients with a positive sentinel node, with or without adjuvant immunotherapy.
Observation: patients who develop a nodal recurrence, with or without neoadjuvant immunotherapy.
Results are produced separately for intermediate-thickness and thick melanoma, over a 10-year horizon in monthly cycles.

Model
Input curves are digitized from published Kaplan-Meier curves. Each curve is smoothed with a GAM (mgcv), predicted per month and forced to be monotone.

SLNB model (states: NED → DD) The monthly probability of distant disease follows the DMFS curve of SN-positive patients. The treatment effect is applied as a proportional hazard: S_treated(t) = S(t)^HR.

Observation model (states: NED → N+ → DD)

NED → N+ follows the time-to-nodal-recurrence curve. A fraction c of nodal recurrences presents with synchronous distant metastases and moves directly to DD.
N+ → DD follows the DMFS curve of patients with nodal recurrence, after removing the synchronous metastases.
The treatment effect is HR = a × b: the adjuvant HR (vs observation) multiplied by the neoadjuvant-vs-adjuvant HR.
Each scenario simulates 100,000 individuals.

Parameters
Parameter	Description	Base	Range
d	HR adjuvant therapy, occult (SN+) nodal metastases	0.64	0.64–0.81
a	HR adjuvant therapy, clinical nodal metastases	0.64	0.58–0.64
b	HR neoadjuvant vs adjuvant therapy	0.57	0.52–0.63
c	Proportion of nodal recurrences with synchronous distant metastases	0.05	0.02–0.10
The one-way sensitivity analysis (tornado.R) uses a = 0.58 and d = 0.81 as its base case.
