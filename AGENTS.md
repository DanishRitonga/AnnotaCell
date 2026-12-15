# AGENTS.md

Instructions for an agent that works in this repository. Read this file before
you change code or documentation.

## 1. Project

AnnotaCell ranks cell types for one scRNA-seq cluster. The input is one gene
list and one tissue. The output is a ranked shortlist and a calibrated set. The
model is a linear ranker with five features. The app is a Streamlit page. The
app runs on a Hugging Face Space.

## 2. Layout

| path | contents |
|---|---|
| `prediction/` | features, scorer, calibration, verification, `model.json` |
| `dataIngestion/` | CELLxGENE client, SQLite cache, panel builder, alias index |
| `train/` | pair tables, evaluation, artifact |
| `backend/` | serving app, cache prefetcher, Dockerfile, requirements, Space card |
| `frontend/` | SvelteKit app on Vercel (planned, see `docs/INTERFACE.md`) |
| `legacy/` | generation-1 code, read-only reference |
| `scripts/` | cache filler, alias builder, Space sync, git hook |
| `docs/` | MODEL, SCHEMA, PIPELINE, APP, INTERFACE, PLAN, AUDIT |
| `README.md`, `AGENTS.md` | entry point and these rules |

## 3. Commands

```bash
uv sync

# app, local and read-only
CELLXGENE_DB=cellxgene.sqlite uv run streamlit run backend/app.py

# training: both panel families, the shipped configuration
uv run python -m train.m2_baseline --panel both --refresh-panels --rebuild
uv run python -m train.m3_ranker --panel both \
  --features pc_rel,me_rel,pc_sq,me_sq,pc_me --artifact prediction/model.json

# panels (needs the AnnData group)
uv run --group panels python -m dataIngestion.panels build-all --resume

# deploy the payload
uv run --with "huggingface_hub>=0.27" python scripts/sync_space.py --reason "..."
```

The nested arm search takes approximately 22 minutes. Do not start it unless
the user asks for it.

## 4. Hard rules

1. **Training and serving must agree.** The gate and the feature functions are
   shared. If you change one side, change the other side. Then rebuild the pair
   tables and the artifact.
2. **Use `--panel both` for the shipped model.** The default `expression` gives
   half of the table. Check `trained_on` and `features` after each fit.
3. **Never mix snapshots.** Each cache write has the pinned snapshot. Each read
   filters on it. Do not bypass `snapshot_id`.
4. **The serving client is read-only.** Use `CellxGeneClient(..., read_only=True)`.
   It must not run DDL, fetch expression or write markers.
5. **Do not commit data files.** `cellxgene.sqlite`, `cellxgene-slim.sqlite`,
   `train/.cache/` and `dist/` stay out of git.
6. **The sync payload is `backend/` plus `prediction/` plus `dataIngestion/`.**
   The deployment files (`Dockerfile`, `requirements.txt`, `README.md`,
   `.dockerignore`) go to the Space root. The code goes to `backend/`. The
   payload excludes `*.sqlite`, `*.part`, `panels.py` and the retired files.
   Keep the YAML front matter in `backend/README.md`. The Space reads it as its
   configuration.
7. **Trace each number to an artifact or a run.** Do not edit a metric by hand.
   The source is `prediction/model.json` or a fresh command output.
8. **The gate is candidate-scoped and limited.** Count only genes that a
   candidate can express. Limit `min_present` to the best attainable value. Do
   not return to a tissue-wide or snapshot-wide denominator.
9. **A pair table has a schema.** Tables without `closure_depth`, `collection`,
   `purity` or `kind` are stale. Rebuild them with `--rebuild`.
10. **History is append-only.** Do not rewrite the experiment narrative in
    `docs/PLAN.md` or the findings in `docs/AUDIT.md`. Add a new dated section.

## 5. Writing style: ASD-STE100

All documentation uses ASD-STE100 (Simplified Technical English). This rule
covers `README.md`, `AGENTS.md`, `docs/MODEL.md`, `docs/SCHEMA.md`,
`docs/PIPELINE.md`, `docs/APP.md`, `docs/INTERFACE.md`, `backend/README.md` and
`train/README.md`.
For `docs/PLAN.md` and `docs/AUDIT.md`, write new sections in this style. Do not
rewrite existing findings or historical tables.

### 5.1 Sentence rules

- Write one instruction in one sentence.
- Keep a procedural sentence at 20 words or fewer.
- Keep a descriptive sentence at 25 words or fewer.
- Use the imperative for a step. Example: "Run the script."
- Use the simple present for a description. Example: "The client reads the
  cache."
- Use the simple past for history. Example: "The fit gave 0.549."
- Use the active voice. Use the passive only when the actor is not known.
- Use "must" for a requirement. Use "can" for a possibility.
- Do not use "should", "may", "might", "could" or "will".
- Do not use a contraction.
- Do not use a semicolon. Write two sentences.
- Do not use "e.g.", "i.e." or "etc.". Write "for example", "that is" or "and
  other items".
- Do not use the "-ing" form as the main verb.
- Put a maximum of three nouns together. Split a longer noun cluster with
  "of" or "for".
- Do not use "we", "our" or "us".

### 5.2 Word rules

- Use one word for one item. Do not use a synonym for variety.
- Define a technical term at the first use.
- Use these terms in this meaning:

| term | meaning |
|---|---|
| cache | the SQLite file with expression rows and marker rows |
| cell type | one ontology term for a cell |
| tissue | one coarse ontology term for a tissue |
| panel | the DE gene table of one dataset and one tissue |
| pair table | the `(cluster, candidate)` feature table |
| fold | one held-out collection or dataset |
| gate | the minimum `n_present` value for an eligible candidate |
| artifact | `prediction/model.json` |
| Space | the Hugging Face deployment |
| payload | the files that `scripts/sync_space.py` uploads |

- Use these verbs for these actions: "make" for a build, "write" for a file,
  "get" for a fetch, "check" for a test, "show" for a display, "start" and
  "stop" for a process.
- Do not use "utilize", "leverage", "possess" or "perform".
- Do not use marketing words.
- Do not use an emoji. The only exception is the YAML card in
  `backend/README.md`.

### 5.3 Document rules

- Give one topic for each section.
- Start with a short paragraph. Then use a list or a table.
- Use a numbered list for a procedure.
- Use a table for a comparison. Do not write the same data again in the prose.
- Keep code blocks, commands, paths, field names and identifiers unchanged.
- Give the units and the null rule at each data format.
- Put each link on the line where the reader needs it.
- Add a "Related:" line at the top of a reference document.
- State a limitation as a limitation. Do not hide it in a footnote.

## 6. Checklist before you commit a document

1. Read each sentence. Count the words. Split a sentence over the limit.
2. Search for `;`, `e.g.`, `i.e.`, `etc.`, `should`, `may`, `might`, `could`
   and `will`. Remove each hit.
3. Search for a contraction. Write the full form.
4. Check the terminology table. Use one term for one item.
5. Check each number against `prediction/model.json` or a command output.
6. Check each table for the same column count in each row.
7. Check each code fence for a closing fence.
8. Build the app or run the command that the document describes.

## 7. Checks after a code change

There is no test suite. Use the narrow check for the change:

- prediction or features: run the bone marrow sample and compare the output
  with `docs/MODEL.md`.
- client, cache or snapshot: use a temporary cache. Never change
  `cellxgene.sqlite` or `cellxgene-slim.sqlite`.
- training or evaluation: run `m2` and `m3` for the affected panel family.
  Report the new `trained_on`, the weights and the metrics.
- app: open the page and run one prediction. Also test the `/markers` toggle.
- sync: use `--dry-run` first. Then check the Space file list and the runtime
  stage.
