# INTERFACE — design reference from the Karhutla dashboard

This file records the visual elements and the rules of the reference project.
The AnnotaCell frontend must use these elements. The reference is
<https://github.com/DanishRitonga/karhutla> (branch `master`, read 2026-12-13).
The live Space of the reference is not available. The source files are the
reference:

- `web/src/index.css`
- `web/src/App.jsx`
- `web/src/Skeletons.jsx`
- `web/index.html`
- `web/README.md`

The reference uses React and Indonesian text. AnnotaCell uses SvelteKit and
English text. The AnnotaCell frontend lives in `frontend/`. The visual language
and the rules transfer. The code does not.

## 1. Principles

1. **No number starts in the frontend.** Each value comes from the API. There
   is no simulation and no placeholder that looks like data.
2. **One value for one model output.** The reference shows one probability for
   one window. It does not invent seven daily values. AnnotaCell shows the
   fields that the model gives. It does not add a trend or a per-day view.
3. **Each value has a source.** A value that is not from the model has a tag
   with its source. The tag text comes from the API.
4. **Neutral chrome, one hot ramp.** The interface uses neutral gray-green
   surfaces. The warm ramp has one meaning only: the data scale.
5. **No radius. No shadow. One-pixel rules.** Each border is 1 px. Each corner
   is square.
6. **Skeletons are gray.** A skeleton never uses the data ramp. An empty orange
   box reads as a high value before any number arrives.
7. **Viewport lock on a laptop.** The strip and the page head stay. The main
   panel shrinks. The rail scrolls alone. The page does not scroll at 1366x768.
8. **Density is a feature.** The rows are compact. The type is small. The
   screen shows data, not decoration.

## 2. Tokens

These values are from `web/src/index.css:8-33`.

| token | value | use |
|---|---|---|
| `--paper` | `#e7eae5` | page background |
| `--surface` | `#f5f6f3` | panel background |
| `--surface-sunk` | `#dde2da` | track, skeleton, map fill |
| `--ink` | `#161a17` | text, strip background, primary button |
| `--ink-mute` | `#5c645d` | labels, secondary text |
| `--ink-faint` | `#8b938c` | strip labels, placeholders |
| `--rule` | `#c6ccc4` | normal border |
| `--rule-strong` | `#98a29a` | panel outer border, page head, fields |
| `--r1` | `#ffffb2` | data scale, lowest band |
| `--r2` | `#fecc5c` | data scale, second band |
| `--r3` | `#fd8d3c` | data scale, third band |
| `--r4` | `#e31a1c` | data scale, highest band |
| `--font-display` | IBM Plex Sans Condensed, IBM Plex Sans, system-ui | page title, buttons, eyebrow |
| `--font-body` | IBM Plex Sans, system-ui | body text |
| `--font-mono` | IBM Plex Mono, ui-monospace | numbers, ids, tags, strip |

The font weights are 600 for the display family and 400 and 500 for the body
and mono families (`web/index.html`).

Base rules (`web/src/index.css:35-73`):

- `box-sizing: border-box` on each element.
- Body: 14 px, line-height 1.5, antialiased text, `overflow: hidden`.
- No radius on a button or an input.
- Focus: 2 px solid `--ink`, offset 1 px.

The ramp is the ColorBrewer YlOrRd 4-class scale. It is sequential and safe for
deuteranopia. Do not replace it with a green-to-red ramp.

## 3. Type

| role | size | weight | spacing | color |
|---|---|---|---|---|
| `.eyebrow` | 11 px | 600 display | 0.09em, uppercase | `--ink-mute` |
| page title | 24 px | 600 display | -0.01em | `--ink` |
| page description | 14 px | 400 body | normal | `--ink-mute` |
| `.num` | inherit | 400 to 500 mono | tabular numbers | `--ink` |
| `.tag` | 10.5 px | 400 mono | 0.04em, uppercase | `--ink-mute` |
| strip | 11.5 px | 400 mono | 0.02em | `--paper` on `--ink` |
| footer | 12 px | 400 body | normal | `--ink-mute` |

Rules: use `.num` for each number, id an ontology code and a timestamp. Use
`.eyebrow` for a panel label. Do not use a bold body word as a label.

## 4. Layout

| element | rule |
|---|---|
| `.app` | flex column, `height: 100dvh` |
| `.strip` | dark bar, full width, sticky by structure |
| `.shell` | flex 1, `max-width: 1440px`, `padding: 0 20px 14px`, centered |
| `.pagehead` | `padding: 18px 0 12px`, bottom border 1 px `--rule-strong`, margin 12 px |
| page title | 24 px display, margin 0 |
| page description | margin-top 4 px, `max-width: 78ch` |
| `.layout` | grid `minmax(0, 1fr) clamp(272px, 28vw, 400px)`, gap 14 px |
| `.rail` | `overflow-y: auto`, `overscroll-behavior: contain` |
| `.pagefoot` | margin-top 12 px, top border 1 px `--rule`, 12 px, mute |

The reference locks the height because a map needs the remaining height. For
AnnotaCell, the main panel is a table. Keep the lock while the table fits. If
the table is longer than the screen, let the main panel scroll and keep the
rail locked. Do not let the page scroll on a laptop.

Compact rules:

- Height 900 px or less: page head 13/9 px, title 20 px, description 12.5 px,
  hide the footer, panel body 10/12 px, row 5 px.
- Height 660 px or less: description 12 px, line-height 1.4, shell bottom
  10 px, panel head 6/11 px.
- Width 900 px or less, or height 480 px or less: normal flow, single column,
  page scroll, rail not clipped, footer shown.

## 5. Components

### Status strip

`background: --ink`, text `--paper`, mono 11.5 px. Inner row: max-width
1440 px, padding 7 px 24 px, gap 4 px 28 px, wrap. Each item has a label in
`<b>` with `--ink-faint` and 7 px space. A dot of 6 px shows a state. The dot
is `--r4` for live and `--ink-faint` for a fallback.

AnnotaCell items: data snapshot, cache state, model file, conformal `q`, API
state. Show the values. Do not show a label without a value.

### Panel

`background: --surface`, border 1 px `--rule`. Two adjacent panels share one
border: `.panel + .panel { border-top: none }`. Head: flex, baseline, space
between, padding 9 px 13 px, bottom border. Body: padding 12 px 13 px. A panel
in the rail has no outer margin.

AnnotaCell panels: input, ranked table, calibrated set, lineage, alternatives,
confidence, verification.

### Data row

Flex, baseline, space between, gap 12 px, padding 7 px 0, bottom border 1 px
`--rule`, no border on the last row. Label in `--ink-mute`. Value in mono.

Use a row for each metric: candidates, eligible, set size, coverage, margin,
`n_present`.

### Field and button

Field: flex 1, `--surface`, border 1 px `--rule-strong`, padding 7 px 10 px.
Placeholder `--ink-faint`.

Button: `--ink` background, `--paper` text, border 1 px `--ink`, padding
7 px 16 px, display 12 px, 600, 0.04em, uppercase. Disabled: `--surface-sunk`
background, `--rule-strong` border, `--ink-faint` text, `not-allowed` cursor.

The submit button is disabled while the request runs. Show `…` in the button,
as the reference does.

### Tag

Mono 10.5 px, 0.04em, uppercase, padding 1 px 6 px, border 1 px
`--rule-strong`, color `--ink-mute`, `white-space: nowrap`. Warning variant:
border `--ink`, color `--ink`, background `--r1`.

AnnotaCell tags: `snapshot 1762972271`, `q 2.574`, `coverage 90%`,
`eligible`, `uncached`, `synonym`.

### Legend

A bar of 14 px height with one segment for each band. The segments are
proportional. A 1 px `--rule-strong` border. Ticks are 10.5 px mono at the band
limits, absolute positions, first tick left, last tick right. A label row of
11.5 px with a 9 px swatch for each band.

If AnnotaCell uses the ramp, define the bands and the labels once and use the
same values in the table, the tag and the legend.

### Ranked bar row

A button with a full width, left text, no background, no border except a
bottom rule, padding 7 px 0. Inside: a line with the label and a mono value, and
a 3 px track on `--surface-sunk` with a 3 px fill in `--ink-mute`. The width is
the value divided by the maximum.

Use this pattern for the tissue presets and for the shortlist preview.

### Skeleton

`.sk`: `--surface-sunk`, `overflow: hidden`, a pseudo-element with a
left-to-right white sweep, 1.3 s ease-in-out, infinite. The sweep uses a
transform on a pseudo-element. Do not animate `background-position`.

Rules (`web/src/Skeletons.jsx`):

- The skeleton occupies the same box as the real content. The swap does not
  move the layout.
- The skeleton uses gray only. It never uses the data ramp.
- The skeleton has no fake text. Do not write "Loading…" in place of a number.
- One skeleton for each panel. Do not use one flag for the page.
- Text skeleton: last line is 58% wide, so the block reads as a paragraph.

AnnotaCell skeletons: strip values, count rows, table (10 rows, 5 columns),
set panel, lineage chain, verification table.

### Error state

The reference shows one page (`web/src/App.jsx:351-380`):

1. The strip stays, with the API state.
2. A title: "API tidak terjangkau" (API not reachable).
3. One mono line with the API base and the error.
4. The text: the three most frequent causes, in order of probability.
5. An ordered list. Each item names the fix command or the variable.

AnnotaCell error copy:

1. "The backend is not running." Give the uvicorn command.
2. "The API base is not set." Give the variable name and the current value.
3. "The origin is not in the CORS list." Give the variable name.

The style: max-width 620 px, top padding 48 px, display 22 px title. Do not
hide the API base.

### Loading and partial states

Each request has its own flag. A panel with data does not wait for a slower
panel. The reference loads four endpoints in parallel and shows four skeletons.

The health request tells the strip state. A failed health request does not
block the other requests. Show the failure in the strip.

## 6. Copy rules

- Title: object, scope, horizon. Example in the reference: "Risiko karhutla
  Riau, 7 hari ke depan".
- Description: one sentence for the model unit. Example: "The model gives one
  value for the whole window, not a value for each day."
- A label is a noun. A value is mono. Do not put a unit in a label when the
  value has it.
- An absent value is `—`. Do not write "0" or "N/A".
- A value that is not from the model has a source tag.
- The error page gives the address and the fix. It does not say "Something went
  wrong".
- Do not add a number that the API did not send.

## 7. Accessibility

- `:focus-visible` is 2 px `--ink` with a 1 px offset.
- `prefers-reduced-motion` turns off each transition and each animation.
- A visual element has `role="img"` and an `aria-label`. A loading element has
  `aria-busy="true"`.
- Color is not the only channel. Each band has a text label.
- A chart cell is not the only keyboard path. The reference gives a list of
  buttons as the keyboard path to the detail panel. AnnotaCell uses the table
  rows as links or buttons.
- Use one `h1` for the page. Panel labels use `.eyebrow`, not a heading level.

## 8. Mapping to AnnotaCell

| reference element | AnnotaCell element |
|---|---|
| status strip | snapshot, cache file, model, conformal `q`, API state |
| page title and description | "Cell types for one cluster" and the tissue |
| map panel | ranked table: rank, cell type, ontology, score, `pc_rel`, `me_rel`, genes, eligible |
| map legend | score bands, or eligible and not eligible. Define one meaning only |
| rail: province summary | calibrated set and lowest common ancestor |
| rail: selected cell | lineage support and margin |
| rail: district ranking | alternatives, ranked by score |
| rail: automatic summary | confidence and provenance |
| rail: ask box | gene input and submit, or verification toggle |
| footer | snapshot, weights, coverage, training rows |
| error page | API base, error, three causes |

Rules for the port:

- Keep the neutral chrome. Use `--r1` to `--r4` only for the score scale.
- Do not color a cell-type name. The name is text.
- Put the table in the main panel. Put the calibrated set in the first rail
  panel. It is the primary result.
- Use the row pattern for the counts. Use the tag pattern for provenance.
- Keep the density. Do not add cards, radii, shadows or icons.
- Use the skeleton for each panel. Do not show an empty table.
- Put the sample genes and the tissue presets in the input panel, as buttons
  with the bar pattern.

## 9. Do not copy

- The Indonesian text.
- The React code and the map projection.
- The 5 km resolution, the 7-day window and the risk thresholds. They are
  specific to the reference model.
- The "ask" box. AnnotaCell has no such endpoint.
- The four-class names "Rendah", "Sedang", "Tinggi", "Sangat tinggi". Use the
  AnnotaCell score bands.

## 10. Port checklist

- [ ] Copy the tokens to `frontend/src/app.css`.
- [ ] Load the three IBM Plex families with the same weights.
- [ ] Build the strip, shell, page head, grid and rail.
- [ ] Build the panel, panel head, panel body and data row.
- [ ] Build the field, button, tag, eyebrow and num classes.
- [ ] Build the legend and the bar row.
- [ ] Build the skeleton block, row, text and table.
- [ ] Build the error page with the API base and the three causes.
- [ ] Add the 900 px and 480 px flow rules.
- [ ] Add the focus ring and the reduced-motion rule.
- [ ] Check the layout at 1366x768 and at 390x844.
