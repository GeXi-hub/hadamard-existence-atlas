# Evidence method and limitations
Initial snapshot: 24 December 2026. This is a bounded literature index, not a worldwide classification.

- BH(n,k) means an n by n orthogonal complex matrix whose entries are k-th roots of unity. GH(n;EA(q)) uses the additive group of a field of prime-power order q; row differences must be balanced over all q elements. GH implies BH(n,p) for characteristic p; the reverse implication holds only for q=p prime.
- Small BH baseline: Butson Home, updated 23 November 2026, orders 2–21 and phases 2–17. Its numerical classifications are reduced to positive, zero, or unknown status; matrix files and class counts are not mirrored. Blank entries are checked by the Lam–Leung necessary weight condition.
- GH baseline: Lampio 2015, Table 3.1, all 239 pairs with order 2–100 and prime-power group order dividing n. Original E/N/? and method number retained. Factual parameters were checked against the full eligible domain.
- Recent updates: Bruzda et al. (2026); Kolpakov v1 (indices 8 and 12); Schumer December 18; selected explicit quaternary matrices linked by Zaitsev; real Hadamard survey by Egan et al. Source status and date are not a proof audit.
- The already-public gexi research archive v0.1.3, DOI 10.5281/zenodo.25599331, contributes 26 selected parameter records and ten main theorem records. Coverage labels are retained. No unpublished results are included.
- Elementary deductions: orthogonality gives a vanishing sum (Lam–Leung weight obstruction); Fourier matrices use n-th roots; root alphabets are nested under phase divisibility; tensor products multiply orders at a common phase; group quotients preserve balanced GH differences; nontrivial characters give prime-phase BH. For prime k, the minimal polynomial of a primitive k-th root forces balanced multiplicities, giving the BH/GH equivalence. Nonexistence propagates to subalphabets, not to larger alphabets.
- Direct facts and derived facts are distinguished by the basis column. Historical is the baseline marker even if a later result supersedes it. Research_record is the public archive's status, not a claim of originality.
- Status: exists and nonexistence mean a source reports the result or a stated rule deduces it; open-recent means a specified recent source explicitly calls the case unknown; open-historical means a historical source listed the case open and this bounded pass has no resolution; not-reviewed means no conclusion. No missing row establishes nonexistence or openness.
- The initial search covers specified sources, not all journals, preprints, private work or all families. Historical question marks must be checked individually before research. Model-restricted impossibility is not global nonexistence. Recent preprints may require independent proof review.

## Maintenance
Use stable IDs BH-n-k and GH-n-q. In an issue, provide the parameter, precise statement, source (with theorem/table number and version), and proof or certificate link. A new claimed result needs mathematical and bibliographic review; conflicting evidence must be resolved rather than overwritten. For archived research, link the original version DOI instead of replacing it. Do not copy third-party matrix data without permission.

Run python build_catalog.py to reproduce the initial machine-readable index from the dated source status facts and rule implementation. This validates bookkeeping and arithmetic conditions, not the full external literature proofs.

## 24 December living increment

The dated gexi BH-011–015 statements are linked to the research repository rather than the V0.1.3 DOI. The bounded atlas evaluates the new index-20 threshold at selected field orders 31–100 and records BH(58,10). The full q=5 screen is imported from DEC24_FINITE_SCREEN.csv: 3,821 exclusions and 55 not-determined entries. These 55 entries are not assigned open-recent status. The recorded reason and classical-overlap flag are preserved; the original full certificates/manuscripts are not republished.


## 25 December increment

The generator appends selected explicit BH/GH existence pairs, tests existing BH rows against BH-019–024, and adds their square-free instances at order at most 100. Existing source evidence is preserved and any conflict stops generation. BH-025–028 are structural records only; they do not change existence status. The historical Dec 24 screen remains unchanged. Source: https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/RESEARCH_UPDATE_2026-12-25.md
