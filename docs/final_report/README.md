# Final report

**Submitted version: [Group8_Final_Report.pdf](Group8_Final_Report.pdf)** · [Word file](Group8_Final_Report.docx). These are copies of the fourth draft under the submission name.

**[Fourth draft PDF](Final_Report_Fourth_Draft.pdf)** · [Editable Word file](Final_Report_Fourth_Draft.docx) · [Ivy’s handoff for Jimmy](../HANDOFF_FOR_JIMMY.md)

The fourth draft evaluates a five-gene expression model trained in Liu and tested in Hugo, Riaz and Gide. It uses training-fold preprocessing and the final Liu scaling parameters for each external patient. See [the model and results](../../results/tables/revision4/) and [the report figures](../../results/figures/report/).

The report, code link, team contributions and AI disclosure fit on pages 1–5. Page 6 contains references. The repository is public, so the code link on page 5 opens without signing in.

## Edits to the fourth draft on Dec 13 (Jimmy)

These changed wording, references and one figure label. No number, table or analysis changed.

- **Section 1:** added one sentence linking prior work to our questions; question 1 now names the Liu et al. (2019) cohort.
- **Section 2:** the change from the proposal now mentions instructor feedback; the Liu source in Table 1 reads "Nat Med suppl.", with the file names (MOESM3/4) in the source line under the table.
- **Section 3.2:** added one sentence saying C and the cutoff were not tuned, and why.
- **Section 5:** the Conclusion now opens by answering question 1 (ANOVA F with 95 genes, 0.604; five Spearman genes, 0.594).
- **References:** unnumbered and alphabetical to match the author–year citations; en dashes in all page ranges; full URL for the NCI page.
- **Figure 2a:** method labels now match Table 2 (see `shown` in `scripts/19_report_figures.py`). The figure was redrawn here with Liberation Sans, which has the same metrics as Arial.
- **Spelling:** American spelling throughout the body, as in our proposal.
- **Layout:** the repository link on page 5 now uses the same font size as the text around it.

## Earlier drafts

| Draft | Files | Approach |
|---|---|---|
| Third | [PDF](Final_Report_Third_Draft.pdf) · [Word](Final_Report_Third_Draft.docx) | Eight gene selectors and twenty panel sizes in Liu, with cohort-specific scaling. [Jimmy’s notes for Ivy](../HANDOFF_FOR_IVY.md) describe this draft. |
| Second | [PDF](Final_Report_Second_Draft.pdf) · [Word](Final_Report_Second_Draft.docx) | Liu discovery and three external cohorts, with five selection methods. |
| First | [PDF](Final_Report_First_Draft.pdf) · [Word](Final_Report_First_Draft.docx) | Original single-cell discovery analysis. |

Each draft has its own filenames. Keep earlier PDFs and Word files intact.
