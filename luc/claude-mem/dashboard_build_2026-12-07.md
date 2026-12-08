# Dashboard build: the outcome catalogue as a dashboard page (D-021)

> **RESUMED 18:54 (Luc): "Okay, can we proceed with the dashboard?"** (At 18:34 he had asked for direct links to the figure files, which I gave.) Build it: follow "Next steps" and record each finished step in "Progress" at the end.

- **Request (Luc, Dec 7, about 18:15):** "Can you put the outcome catalog on a dashboard page?"
- **Paused 18:30** at Luc's request ("Wait, first prepare for compaction; we will resume post compaction").
- Resumed after compaction; follow "Next steps" below.

## The page (exists, still EMPTY)
- **Artifact:** a Claude artifact of the dashboard type "Data" (type slug `7dfcf06e-b15d-4b48-aeaf-1d6edfc6d7a0`).
  - slug `06936800-4d17-4221-b302-cf04c5b3e2b8`;
  - URL https://claude.ai/artifact/1p6bcAdaumMwYjSNo34G3H;
  - title "Outcome catalogue: three species on the honeycomb";
  - version at creation `1796685870-366e`;
  - private to Luc. Nothing has been written to it yet.
- **Tools:** the claude-artifacts MCP. Load the schemas with ToolSearch:
  - `create_from_type`, `describe_type`, `upload_asset`, `list_files`;
  - `db_write`, `db_get`, `db_whoami` for the page's store.
- **Type instructions:** `describe_type(slug=<type slug>, file=...)`. Reread `artifact-type/reference/one-writer.md` and `design-defaults.md` before writing the page.

## Type rules that matter (summary; the type's own files win)
- **Store:** content lives in the artifact's store, written with `db_write`; keep each call under 64 KB.
  - `dash/meta`: `{title}`;
  - `datasets/<id>`: one per data file;
  - `files/index.html`: `{text}`, plus `files/app.js`, loaded by `<script src="app.js">`.
- **Data files:** uploaded with `upload_asset` (at most 10 per call), which returns `/_blob/<id>`.
  - Dataset: `{title, description, source: {kind: "file", url, name, format: "json"}, updated: {at: ISO with Z, by}, fixed: true}`.
  - JSON file: `{rows, meta}` with `meta = [{label: "export_dashboard.py", value: <code>, type: "code", lang: "python"}, {label: "Input", value}]`. No NaN.
- **index.html** starts with `<meta name="dash-one-writer">`, then `<meta name="dash-form" content="dashboard">`.
  - Static words go in the HTML.
  - Scripts write only inside `data-draw="name"` elements, stored empty or holding "—", via `dash.draw(name, fn)`.
  - Outside drawings, scripts only set class, style, hidden, aria-* and value.
  - Card skeletons as a `<template>` (static labels), cloned inside a drawing.
- **Marks:**
  - each value: `data-source`, `data-field`, `data-where="col=value"` (percent-encode & = %);
  - tables: `data-source` and `data-row-key` on `<table>`, `data-field` on each `<th>`, `data-key` on each `<tr>`;
  - charts: `data-source="id1 id2"` on the container;
  - totals: `dash.calc(id, {inputs, fn, title, description})`.
- **Styles:** on our own classes (the page mounts in `#dash-root`). Tokens:
  - colours: `--color-fg`, `--color-fg-muted`, `--color-bg`, `--color-panel`, `--color-border-line`, `--color-ok/warn/bad`;
  - fonts: `--font-anthropic-sans`, `--font-anthropic-serif`;
  - sizes: `--cds-font-size-caption/body/heading/title`; spacing `--cds-gap-*`, `--cds-pad-*`, `--cds-radius`;
  - charts: `dash.colors[i]` (set as style); `--cds-chart-grid/axis/reference/muted`;
  - tooltips: `--cds-surface-popover`, `--cds-border`, `--cds-shadow-popover`.
- **Layout and accessibility:**
  - class `dash-skeleton` on boxes while loading; `min-height` on chart boxes;
  - tooltips `absolute` inside a `relative` box;
  - `svg` with `role="img"` and an `aria-label`;
  - sizes from `clientWidth`; must work at 400 px.
- **Tabs:** `<section>`s with `hidden`.
  - `dash.setLink(id)` on switch; open `location.hash` on load.
  - Print: `beforeprint` unhides every section, `afterprint` restores; `@media print` hides the tab bar, `break-before: page` per section.
- **After writing:** `db_whoami` gives the user id. Then read:
  - `data/users/<id>/check`: checking / still_loading / not_shown / passed / failed;
  - `runs`: the problems;
  - `page`: the HTML as it shows.

  Fix until `check` says passed.
- **Hand-over** (short, plain):
  - what the page shows;
  - that every number comes from the runs (nothing made up);
  - that everyone who can open the page can read its attached files;
  - what Luc can do next: ask for charts or controls by name; download a source's rows as CSV from Sources; as an editor, replace an attached file there;
  - the files are fixed exports; rerunning the export script regenerates them.

## Privacy
- Nothing personal in uploads: no username, no absolute paths (`stage_dir` is excluded), no names.
- The script takes its paths as arguments; its text goes into the files' meta.
- Page text is neutral: no "Luc", and "your call" is removed by the script's `REPLACE` map.

## Design (my defaults, D-021)
- **Tabs:** Overview | Two species 1:1 | Three species 1:1:1 | Three species 2:2:1 | How to read.
- **Datasets:**
  - `catalogue`: 28 rows. Columns: id (c11-01 …), case, order, section, name, runs, borderline, crossover, labels, ideal_1..3, ideal_A, meas_1..3, meas_A, ideal_vec, meas_vec, looks, why, where, notes.
  - `examples`: the gallery picks, 47 rows: the run's fields plus outcome_id, rank and img url.
  - `runs`: all 2205 runs. Columns: params, ε, edge, minority, outcome, detail, borderline, equilibrated, A*, A*_X.
  - `notes`: rows of id, group (pattern / method / caveat), title and text, with numbers computed in the script.
  - `exact`: T/|ε| of T_c (0.37966) and of the A* = 0.5 crossing (0.50349).
- **Calcs:**
  - `cases`: per case, runs, equilibrated, borderline, outcomes and crossovers;
  - `by_T`: case, outcome, T, runs and borderline, over equilibrated runs.
- **Overview tab:**
  - a lede sentence and 3 KPI cards from `cases`;
  - a species colour legend: G `#257de0`, P `#f47230`, E `#d9d9d9`;
  - the 8 pattern notes.
- **1:1 tab:**
  - an ε–T scatter: x is the pair's ε, y is T on a log scale; colour = outcome, shape = edge, ring = borderline; exact lines from `exact`;
  - the summary table;
  - the cards.
- **1:1:1 and 2:2:1 tabs:**
  - a heatmap of outcome × T counts (single hue, tooltip);
  - an A* strip chart: runs as dots, the ideal as a diamond, the measured mean as a tick;
  - the summary table;
  - the cards.
- **Card** (from `<template>`; static labels):
  - header: number, name, runs/borderline, crossover badge;
  - snapshots: 256 px, `image-rendering: pixelated`, with captions (detail; V_GP, V_PP, T; A*_(G,P,E); A*; minority);
  - vector mini-chart: bars are the measured mean, diamonds the ideal, on −1 to 1;
  - Looks like / Why / Where / Notes: text split on "\n"; lines starting "• " become list items.
- **How to read tab:** the method and caveat notes, plus the ε formulas.

## Export script
- **Where:** `$SCR/dash/export_dashboard.py`, in the scratchpad.
- **Status:** written 18:30, **NOT YET RUN OR TESTED**.
- **Run** from `luc/full_simulator`:
  `PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=$SCR/numba_cache nice -n 10 python3 $SCR/dash/export_dashboard.py . ../claude-mem/outcome_catalogue_2026-12-07.md $SCR/dash/out [$SCR/dash/img_urls.json]`
- **Fix these first:**
  1. Second pattern note: use `att[att.case == "1:1:1"].et.min()` and `att[att.case == "2:2:1"].et.min()`. Expect −3.3 and −6.7, ratio 2–7, 26 pairs.
  2. The `same` A* grouping: rewrite simply (cluster `ideal_A` within 0.015 per case; keep groups of 3 or more). Expect three groups:
     - 1:1:1, A* 0: random; a·b compound, c apart; a, b apart, c between them;
     - 2:2:1, A* −0.25: three outcomes;
     - 2:2:1, A* ≈ +0.37–0.38: three outcomes.
  3. Print the parsed prose of all 28 outcomes and check it: labels, nested bullets, cooling-path tables, the 3.4 variants table, no "you" or "your".
  4. Compare the vectors and counts with `analysis/outcomes/catalogue.md`.
  5. Expected numbers:
     - 2133 pairs in 711 clear runs; the highest ε/T of a touching pair is 2.00;
     - wetting: 49 runs with ρ ≤ 0.05 (≤ 0.007 when strictly greater);
     - the "between" tie: 30 of 32 clear runs;
     - `runs.json`: 2205 rows.

## Next steps (in order)
1. Fix and test the script (above). Look at a few snapshot PNGs against the catalogue strips.
2. Upload `out/img/*.png` (47 files, 10 per call). Save `{run_id: url}` to `$SCR/dash/img_urls.json`, then rerun the script with it.
3. Upload the 5 JSON files. Write `dash/meta` and the 5 datasets in one `db_write`.
4. Write `files/index.html`, then `files/app.js`, each in its own call under 64 KB.
5. Check `check`, `runs` and `page`; fix until passed.
6. Hand over to Luc. Update D-021, the boards and the memory file.

## index.html contract (must match `$SCR/dash/page/app.js`; extracted from the code 23:35)
- **Head:** `<meta name="dash-one-writer">`, then `<meta name="dash-form" content="dashboard">`; `<style>`; body ends with `<script src="app.js"></script>`.
- **Tabs:** buttons inside `.oc-tabs` (role tablist) with `data-tab` ∈ overview, two, c111, c221, method (`id="tab-<id>"`, role tab); pages are `<section class="oc-page" id="<id>" hidden>` (role tabpanel). app.js sets hidden, aria-selected and tabindex itself.
- **Draws** (`data-draw`, stored empty or "—"):
  - `v`: one value. `data-source`, `data-field`, `data-where` (e.g. `case=all`, `id=tc`); `data-fmt="2f"` gives 2 decimals, otherwise an int with commas. Lede and KPIs use source `cases` (case = 1:1, 1:1:1, 2:2:1, all; fields runs, equilibrated, borderline, outcomes, crossovers). Exact values: source `exact`, field `eps_over_T`, where `id=cross` / `id=tc`.
  - `notes`: `<ol>` or `<dl>` with `data-group` = pattern | method | caveat.
  - `table`: a `<table>` with `data-source="catalogue" data-row-key="id" data-case="1:1"` and a `<th data-field>` per column: section, name, runs, borderline, ideal_vec, ideal_A, meas_vec, meas_A (empty tbody).
  - `collapse` (1:1 tab; `data-source="runs exact exact_curve catalogue"`, class oc-chart oc-chart-collapse).
  - `heat`, `strip`, `where_pick` (a `<select class="dash-select">`), `where` (inside `.oc-scroll`), each with `data-case="1:1:1"` or `"2:2:1"`.
  - `cards` with `data-case`.
- **Templates:**
  - `#oc-card-tpl`: `.oc-sec`, `.oc-name`, `.oc-runs`, `.oc-border`, `.oc-badge` (hidden), `.oc-snaps`, `.oc-labels`, `.oc-vecchart`, `.oc-ideal-wrap` (holding `.oc-ideal` and `.oc-idealA`), `.oc-noideal`, `.oc-meas`, `.oc-measA`, and `.oc-f-looks/why/where/notes`, each with a static `.oc-lab` label and an empty `.oc-text`.
  - `#oc-snap-tpl`: a `<figure>` with `<img>` and a figcaption: `.oc-detail`; `.oc-cap-border` ("borderline"); a line with `.oc-vgp`, `.oc-vpp`, `.oc-t`, `.oc-cap-et` (holding `.oc-et`), `.oc-cap-min` (holding `.oc-min`); `.oc-a`; `.oc-cap-x[data-sp=G|P|E]`, each holding `.oc-ax`.
  - `#oc-badge-tpl`: the "crossover" badge used in tables.
- **Other hooks:** `.oc-sw[data-c="<i>"]` (key swatches coloured from `dash.colors[i]`); `<p class="oc-err" data-err-for="<ids>" hidden>`, one per chart.
- **Classes the script sets (need CSS):** oc-axis, oc-axlabel, oc-bandlabel, oc-bar, oc-cell, oc-cell-empty, oc-celltext, oc-on-dark, oc-collabel, oc-dot, oc-dot-hollow, oc-exact, oc-grid, oc-ideal, oc-linkbtn, oc-list, oc-mean, oc-name-cell, oc-pt, oc-pt-hollow, oc-reflabel, oc-refline, oc-ring, oc-rowlabel, oc-sub, oc-sw-hollow, oc-tcline, oc-tick, oc-tip, oc-w and oc-w-{hit,bord,other,neq,none}, oc-zero.
- **Static text:** no counts that come from the data (write "the outcomes", not "nine"). Species colours: G `#257de0`, P `#f47230`, E `#d9d9d9`.

## Progress
- 18:54 resumed; boards updated. Next: step 1 (fix and test the script).
- 19:08 export fixed (role_names is a plain string, no literal_eval; attracting-pairs note; A* groups; prose capitals; "no ideal" lines dropped) and run from scratch: 28 outcomes match the generated catalogue.md; notes numbers verified; no names or paths in any file. Added runs.outcome_id, eps_over_T, and exact_curve.json (A* vs ε/T; nn_corr(K_c) = 4/(3√3) checked).
- 19:08 uploaded 47 snapshots (map run_id → url by sha256 in `$SCR/dash/img_urls.json`, `uploads.tsv`) and the data files:
  catalogue /_blob/3a9857a115dc0ac9437f37e5a3e34a49 · examples /_blob/94697726511d8942e13dc0578734e622 · runs /_blob/2435e4f87e5e8aa9b37c5a7cd46262f1 · notes /_blob/6a7e4664b054ae371db755744bf26181 · exact /_blob/044826be70c6e563aecf99448ae3937c · exact_curve /_blob/ef93671e5b723523163a5364e2f56500
  Next: write datasets + dash/meta, then files/app.js, then files/index.html; check.
- 19:10 notes A* group printed to 3 decimals ("+0.375"); all six JSON re-uploaded (same code in every file's meta); the six earlier uploads deleted. CURRENT data URLs:
  catalogue /_blob/cca4869894ca86c504373bd4b08e3558 · examples /_blob/d78702ce12e0ea7ea5872a29272d93bc · runs /_blob/645dfef7239d139cb8d022cb089d7492 · notes /_blob/c6a4bebcd36e5e7cc1ee7d4ac9858947 · exact /_blob/2106cf733602bec35f7a467a0e4e77d1 · exact_curve /_blob/f13a06e7f5ac7d45602c48d62645b908
- 19:19 wrote `$SCR/dash/page/app.js` (32.8 KB, sha256 7a39b8d222c0…): calcs `cases`, `by_T`; draws v, notes, table, collapse, heat, strip, where_pick, where, cards; tabs, print and error notes. Uses no `?.` or `??`.
- 19:20–23:30 session interrupted.
- 23:31 Luc: "Prepare for compaction, and change the settings to autocompaction at 1M tokens." `node --check app.js` passes. The section "index.html contract" above lists everything index.html must provide. **The artifact store is still EMPTY** (no datasets, no files).
  **NEXT:** (1) write `$SCR/dash/page/index.html` per the contract and check that every app.js hook exists in it; (2) `db_write` dash/meta and the six datasets (CURRENT URLs from 19:10), one doc per call, no `ifVersion` (empty store); (3) `files/app.js`, then `files/index.html`; (4) `db_whoami`, then read check, runs and page until passed; (5) hand over; update the boards.
  If the scratchpad is gone (reboot), regenerate the data with `export_dashboard.py`; app.js would have to be rewritten from the summary and the contract.
- 23:40–23:50 (after compaction; Luc: "we may resume the current work"):
  - app.js: added a `cut` drawing (prints APART, so the text matches the reference lines) and `[data-goto]` buttons (overview table → tab). Double quotes and backslashes removed from both files (BLOB is now `new RegExp(...)`, split on `String.fromCharCode(10)`), so they go into db_write with only `\n` escapes.
  - index.html written to the contract (attributes in single quotes). Overview: lede, 3 KPI cards, runs-per-composition table (static rows, `v` cells), "What is being sorted" panel (states V_GG = −1 in every run and why E clumps with V_EE = 0: Luc's question), pattern notes. Static checks pass (every hook present, no on*= or forbidden tags, no personal words).
  - Store written (04:43Z = 23:43 EST): `dash/meta`, six datasets (CURRENT URLs above; local sha256 matches), `files/app.js` (v1), `files/index.html` (v1). Store total 69,439 bytes, exactly the predicted compact-JSON size + 205 per doc, so both files arrived byte-exact in length.
  - User id `u_vav8z3VaZkpfbNOBdmCYTw`. First `check`/`runs` read: not there yet (page probably not open). NEXT: re-read check/runs/page; fix; hand over.
- **Dec 8, 00:45–00:58 (D-022): snapshots redrawn as triangles + energy traces.**
  - Export (`$SCR/dash/export_dashboard.py`; the old square version is `export_dashboard.squares.py`): snapshots drawn by `analyze_overnight._state_image` (triangles, true geometry, 400 × 693 px, 16-colour palette, median 30 KB); examples rows gained `drift_z` and `equil_sweeps`; new `traces.json` (energy per site every 100 sweeps of each example run, 11 797 rows). All other rows identical to the previous export (checked). Output `$SCR/dash/out_tri/`.
  - Uploaded 47 new PNGs (map run_id → url in `$SCR/dash/img_urls_tri.json`, matched by sha256 and by upload order) and 7 JSON. CURRENT data URLs: catalogue /_blob/a72dd0336cd96dd7945d2f57f2d449e2 · examples /_blob/97010ed9b6456c473d4c107ff91ded76 · runs /_blob/40a5637e12b0576041d9e648a4b6479e · notes /_blob/c7d0996e2f3a8b2697a9f573ee2d246e · exact /_blob/26d658f6af7b535e5721f6565c6f4f3e · exact_curve /_blob/47ff9c40b5045ebc86480e1f57d13a80 · traces /_blob/406c58f118ddeacba18b19f22308c630
  - Store: datasets/* v2 (url + updated.at 05:53:31Z), new datasets/traces v1; files/app.js v6 (traceChart, cards draw traces after insertion) and files/index.html v8 (tall snapshot frames, .oc-trace holder + CSS, overview paragraph on triangles and traces, cards also read `traces`, "seven fixed files"), all by db_str_replace; listing checked. The store now counts 21 documents (history records of edited documents, it seems), so the byte-count check no longer applies.
  - NOT deleted: the previous 47 square PNGs (`uploads.tsv`) and the previous six JSON (URLs in the 19:10 entry above); nothing references them. Optional cleanup.
  - Page still not opened, so not yet judged: read `data/users/u_vav8z3VaZkpfbNOBdmCYTw/check`, `runs`, `page` when Luc opens it.
- **Dec 8, 11:20–11:40 (step 3 of the refine analysis): dashboard switched to the combined data.** Export (`$SCR/dash/export_dashboard.py`; previous version `export_dashboard.dec8am.py`) reads `output/refine_2026-12-08/analysis/outcomes.csv`; notes reworded (2T rule, "between" needs attraction not a tie, grid, long runs, broad ✱ rows) and formats fixed (ratio 1.5–13, ρ ≤ 0.051). 49 examples (3.10, 3.11 gained one), 8901 runs, 19 799 trace points. 35 new snapshots uploaded, 14 reused (map `$SCR/dash/img_urls_step3.json`, checked by hash and order). CURRENT data URLs: catalogue /_blob/9de74defd2833d35ffe6afdb224f7d3a · examples /_blob/559e5c50f8fe675fcba791b5e03bd304 · runs /_blob/5b89e82b4bacc42ae10bac83ef6ed2d1 · notes /_blob/621e766f9f101a6fabad0ee53daeb4c2 · exact /_blob/bacae796343f635fb32666418509b310 · exact_curve /_blob/484c3d840911363a0898c77d52f17546 · traces /_blob/5b1427535c887ca31c7bb96e27c77ff3. Datasets v3 (traces v2), files/app.js v7 (where chart widens to ≥ 3 px per cell, scrolls). Still not judged (page not opened). Unused older assets not deleted.
- **Dec 8, 11:50–15:29: unused uploads deleted.** Luc, 11:50: "Yes, delete the old unused dashboard uploads". One delete prompt was rejected partway through; Luc then wrote "You have my permission to delete this assets, since I approved the task before." After a compaction he wrote: "I give you permission to delete these assets without my explicit [yes]". Auto mode was on for the last 29 deletes; no permission settings were changed.
  - Deleted 93 assets that nothing referenced: the 47 square snapshots (19:08 round), the 33 triangle snapshots of the 00:5x round that step 3 did not reuse, and 13 superseded data files (the six of 19:10 and the seven of 00:5x). The list is `$SCR/dash/to_delete.txt`, which is all uploads minus `$SCR/dash/referenced.json`.
  - Kept 56: the 7 current data files and 49 snapshots, 14 of which were reused from the triangle round.
  - Checked afterwards:
    - `list_assets` gives 56 files (6.38 MB), exactly the set in `referenced.json` (saved as `$SCR/dash/remaining_after_cleanup.txt`);
    - every `/_blob/` id named in `page/index.html`, `page/app.js` and `img_urls_step3.json` is still stored;
    - the 7 `datasets/*` documents (v3; traces v2) point at the 7 kept JSON files.
  - The page has still not been opened (no `check` document at 15:2x).
