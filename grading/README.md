# grading: coursework grading automation

Unrelated to the research code. A uv project (`pyproject.toml`, `uv.lock`); the AI graders need `OPENAI_API_KEY`.

## AI-assisted grading (`ai/`)

| File | What it does |
|---|---|
| `grader.py` | Builds a rubric from an assignment sheet (or loads one), then scores each submission (PDF, notebook, code) against it into written and code results CSVs. |
| `report_grader.py` | Feedback-oriented grading of project reports (PDF or Word) against free-form guidelines; the output is narrative feedback, with scoring de-emphasized. |
| `reviewer_from_results.py` | `reviewer_from_results.py <dir>`: a local web UI to review `grader.py`'s written and code CSVs side by side, edit the feedback and write the gradebook. |
| `report_reviewer_from_results.py` | The same review UI for `report_grader.py`'s output, showing each submitted PDF/DOCX beside its feedback. |
| `rename_log.md`, `result_report_feedback.json` | Outputs of a past grading run (a submission rename log and report feedback). They name students. |

## Instructor-in-the-loop checklists (`instructor_in_loop/`)

Run in order from a folder holding `submissions/<student>/`:

1. `prepare_submissions.py`: per student, the file tree and extracted text (`pdftotext` for PDFs) →
   `prepared_submissions/<student>.json`.
2. `generate_checklists.py`: for each prepared submission, a Markdown checklist of the requirements in
   `requirements.yaml` with the evidence `evidence_extractor.py` found (keyword matches per requirement) →
   `checklists/`. The course, sheet and keywords are hard-coded for one exercise sheet.

`generate_checklists.py` imports `yaml` (PyYAML), which `pyproject.toml` does not declare.

## Verification

No tests yet. Untested: `grader.py`, `report_grader.py`, `reviewer_from_results.py`,
`report_reviewer_from_results.py`, `prepare_submissions.py`, `generate_checklists.py`, `evidence_extractor.py`.

### Last verified

- none: no test covers this folder yet
