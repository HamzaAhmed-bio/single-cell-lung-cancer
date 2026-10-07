# Verification and review

- All 26 computational checks in `results/validation.json` passed, including independent paired permutation calculations, BH adjustments, exact pseudobulk-to-cell UMI totals, cell manifests and ZIP integrity.
- Reviewed the saved scientific figures for labels, clipping, legends, sample identities and consistency with result tables. Re-rendered the pseudobulk MDS with separated labels and paired lines after detecting label overlap.
- The HTML embeds its PNG figures so it does not depend on adjacent image files. Its structure and image inclusion were checked. A full browser rendering of the local HTML was not available in this environment.
- The primary analysis retains 80,576 cells; the doublet sensitivity retains 75,818. All ten paired donors remain in both expression models. Leave-one-pair-out models retain nine pairs each.
- Canonical marker patterns broadly support the published broad labels. Some epithelial islands are donor-dominated; no malignancy or universal subtype is assigned from the embedding.
- Subtype mixture inspection and leave-one-donor-out fitting are explicitly post-hoc robustness analyses. They do not replace independent validation or resolve within-subtype expression regulation.
