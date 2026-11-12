# AI tool use log

Course policy: AI tools are allowed for the project, but we are responsible for any generated
content and must cite the tools used. This log feeds the report's appendix.

| Date | Tool | Used for | Reviewed by |
|---|---|---|---|
| 2026-11-07 | Claude (Anthropic) | Drafted repository structure, config, steps 0-3, check-in summary script and synthetic-fixture test | (team member) |
| 2026-11-11 | OpenAI Codex; Scanpy skill consulted | Audited missing intermediates; retrieved public GEO expression/metadata; wrote and ran expression recovery and external-input audit scripts; prepared step-by-step explanation | Automated ID, label, proportion and discovery-score checks passed; team review pending |
| 2026-11-11 | OpenAI Codex | Clarified four-cohort scope; retrieved Gide metadata and Liu expression/clinical files from official mirror; verified LFS hashes and initial clinical joins | Automated checks passed; final inclusion rules and human review pending |
| 2026-11-11 | OpenAI Codex; scikit-learn and statistical-analysis skills | Implemented patient-level harmonization, prescoring plan amendment for missing CCL5, nested CV, frozen models, four-cohort evaluation, uncertainty, figures and teaching notes | 11 synthetic tests, source/label checks and three independent AI reviews passed; human team review pending |
| 2026-11-11 | Three separate Codex review agents, explicitly requested by user | Independently checked clinical joins and original sources; model/statistical implementation; numeric predictions, metrics, bootstrap intervals, DeLong/BH, hashes and output presentation | Review findings and remaining caveats documented in `REVIEW_RECORD_V1.md`; not human peer review |
