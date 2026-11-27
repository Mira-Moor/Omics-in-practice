# Module 4B — Methods and analytical decisions

## Integration strategy

RNA differential results (DESeq2, 4 days vs 0 hours) and protein differential results (limma on observed VSN-normalised intensities, 4-day drug vs DMSO) were imported from the upstream analyses. Ensembl version suffixes were stripped for annotation matching. RNA features without mapped symbols or with symbols associated with multiple annotation entries were excluded from gene-level integration. Protein groups with missing or multiple gene symbols and all groups associated with duplicated symbols were excluded. The remaining datasets were joined one-to-one by gene symbol, retaining finite primary effect sizes.

The primary correlation uses unshrunken RNA log2 fold changes and non-imputed protein VSN differences. Spearman rank correlation is the primary measure; Pearson correlation is supporting. The existing sensitivity comparisons use RNA apeglm-shrunken log2 fold changes and protein observed log2 fold changes on the same matched genes. No upstream statistical models are refitted in this module.

| Decision | Rationale |
|---|---|
| Non-imputed protein statistics as primary | Avoid making significance depend on estimated missing intensities. Module 4A retains BPCA imputation as a sensitivity analysis. |
| Preserve VSN difference as protein effect | Use the same effect measure as the primary limma analysis; do not describe it as an ordinary log2 fold change. |
| Conservative one-to-one matching | Avoid arbitrary assignment of ambiguous protein groups or duplicated symbols. This reduces coverage. |
| RNA differential classification: adjusted p < 0.05 and absolute log2FC ≥ 1 | Retain the established integration criterion. |
| Protein differential classification: BH-adjusted p < 0.05 and absolute VSN difference > 1 | Retain the established protein effect criterion using non-imputed statistics. |

Matched genes were classified as significant in both assays in the same or opposite directions, RNA only, protein only, or neither. UBTF was retained and highlighted as the assigned protein of interest.

## Gene Ontology analysis

Separate up and down foregrounds were constructed for each assay, using assay-specific backgrounds of eligible features with finite effect sizes and adjusted p-values. The RNA enrichment foreground intentionally uses the broader criterion of adjusted p < 0.05 and the sign of the unshrunken log2 fold change, without the absolute log2FC ≥ 1 filter used for differential classification. Protein enrichment uses BH-adjusted p < 0.05 and VSN difference > 1 (increased) or < -1 (decreased). Stable Ensembl gene IDs and representative UniProt accessions (`ID`) were used for RNA and protein lists, respectively.

PANTHER 19.0 statistical overrepresentation tests were performed using Homo sapiens, GO biological process complete (GO release 2026-04-28; overrepresentation test release 2024-08-07), Fisher's exact test and FDR correction. Custom assay-specific reference lists were supplied. Significant overrepresentation was defined as FDR < 0.05 and positive enrichment direction. The two increased-feature plots display the ten most significant overrepresented non-root terms, ordered by FDR, raw p-value and GO identifier. Bubble size denotes observed mapped count and colour denotes −log10(FDR). The dashed line marks fold enrichment = 1.

Shared overrepresented GO terms were matched by GO ID, not term name. Selected biologically relevant processes, specified in the private configuration, were examined for shared contributing genes after verifying that all remained significant in both assays. Contributors were extracted from PANTHER JSON exports using submitted IDs, linked to the corresponding expression results, then matched by gene symbol. This is a focused interpretation of selected shared processes, not an exhaustive search for the optimal terms.

## Reproducibility checks and documented exceptions

- Exact foreground/background membership checks compare revised lists with the historical submissions; any changes are recorded locally.
- Text and JSON exports were compared for GO identifiers, observed statistical counts, enrichment direction, FDR, raw p-values and fold enrichment, allowing for the precision actually printed in the text table. Unexplained differences or significance discrepancies are flagged for review.
- The GO root `GO:0008150` (biological_process) appeared in each text export but not in the corresponding JSON GO records. It is retained in complete results and historical comparisons but exempted from contributor-level checks and excluded from the plots.
- A documented contributor-count exception is handled through a private, dataset-specific configuration: two distinct input identifiers may correspond to one mapped entry. The script checks the exact configured pattern; all other mismatches are flagged. The candidate mapping was inferred from the local audit, not directly verified in the original PANTHER mapping records. Protein attribution for the configured gene pair requires caution because peptide-level evidence was not assessed.
- The final script reports validation flags and records input hashes and session information. Historical comparison outputs are retained locally to substantiate the revision, not treated as additional biological experiments.

## Interpretation and limitations

RNA and protein contrasts have different controls; their effect sizes and enrichment magnitudes are not directly interchangeable. Correlation is across genes, not a paired biological-replicate analysis. VSN differences are not RNA log2 fold changes. Identifier exclusion and PANTHER mapping reduce the effective tested sets; mapping is not complete. GO terms overlap hierarchically and are not independent biological observations. Enrichment and concordant changes can indicate an associated molecular response, but do not establish functional differentiation, causal drug mechanisms, or direct UBTF regulation. Selected processes are descriptive follow-up of shared enrichment. UBTF expression and abundance results do not directly measure its regulatory activity.

The final manuscript should report the main biological findings, use the correlation and enrichment figures where relevant, and provide separate data-availability and code-availability statements. Detailed audit tables belong with reproducibility records rather than the main Results section. No additional analytical method is required for the currently agreed Module 4B scope.
