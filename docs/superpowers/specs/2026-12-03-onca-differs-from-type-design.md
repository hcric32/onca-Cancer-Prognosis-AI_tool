# Onca: how a tumour's evolution differs from its cancer type (design)

Status: APPROVED by Harry 2026-12-04 as drafted (Claude's calls in §5.2 and §5.5 accepted). Branch `m1c-differs-from-type`.
This is step 2 of the order Harry agreed on 2026-12-03. It builds the evolution displays that
were deferred in `docs/superpowers/specs/2026-11-20-onca-evolution-path-design.md` §10, now that
gain timing is validated (check 1w, rule B).

## 1. Intent and why

Harry's aim, in his words: when a researcher opens a doubled tumour's evolution section, they
should come away knowing **"how the tumour's evolution differs from its cancer type."** He also
wants to see **where** the changes around doubling sit in the genome, and whether tumours share
those locations.

This serves Onca's purpose (copy-number events → the tumour's trajectory → aggression and
resistance). A tumour that departs from its type's usual order of events stands out for closer
study. Onca shows the departure and its evidence. It does not say what the departure means.

## 2. Goals

1. A **"How this tumour differs from doubled TCGA <type>"** block, with three parts:
   1. **Timing unlike its type:** the tumour's event falls on the opposite side of doubling from
      where its type usually places it.
   2. **Uncommon in its type:** the tumour has an event that few doubled tumours of its type have.
   3. **Matches its type:** a one-line list of events that agree.
   The block goes in the browser analysis page, the written report and the chat.
2. **Tier frequencies with their uncertainty**, e.g. "after doubling in 82% (69-90%) of 219
   doubled TCGA STAD tumours". The paths file already holds these; nothing shows them yet. This is
   deferred item §4.3.
3. **Placing the tumour against its type's path**: which of the type's common before-doubling and
   after-doubling events it has, and on which side. This is deferred item §4.4.
4. **A chromosome map** of the tumour's timed events, each arm coloured by timing, with the
   departures marked and the type's frequency shown alongside. It appears on the analysis page
   and in `onca plot`.
5. **The comparison browser page** gains an evolution section. It shows each tumour's departures
   and maps side by side, and the arms where the compared tumours share timed events or
   departures ("similarity in location"). This is deferred item §4.5.

## 3. Non-goals and anti-goals

- **No interpretation, prognosis or treatment wording.** The block describes; it never says
  "aggressive", "unusual biology" or what comes of it. The existing policy filter stays as it is.
- **Aggressiveness and heterogeneity are not part of this step.** They are the next stage, which
  starts with a research item (memory `onca-aggressiveness-stage`).
- **No new validated claim.** A departure joins two things that already exist: the tumour's
  label, which keeps its own badge, and a TCGA frequency, which is descriptive. No registry check
  is added and no mark changes.
- **LOH timing is never shown as a frequency.** By rule construction LOH tiers are 100% "before"
  (spec 2026-11-20 §10). LOH can therefore never be "timing unlike its type". LOH can still be
  "uncommon in its type", because prevalence is not timing.
- **The deferred §4.1 "all events vs recurrent events" counts are not built.** Harry's aim makes
  "uncommon in its type" the useful form of that idea. The two-count display stays deferred.
- **An anti-goal:** a block that looks like a finding when it rests only on unvalidated events.
  Departures from loss events, and from labels outside the tested allele states, carry their
  badges. Only validated departures count in the block's summary line.

## 4. Approaches considered

- **A. Computed once at analysis time and saved in the result (chosen by Harry, 2026-12-03).**
  Each departure is stored in the evolution reading with the event, the tumour's label, the
  type's tier, fraction and range, the prevalence, and the `paths_version` used. Every surface
  reads the saved copy, as "what comes next" already does, so a saved analysis never changes
  behind the user's back. Cost: analyses saved before this change show "not available, re-run to
  see it" until they are re-run.
- **B. Computed at display time** from the saved labels plus the packaged paths. Old analyses
  would get it for free, but a paths rebuild would silently change a saved analysis, and each
  surface would recompute it. Not chosen.

## 5. The how: decided

### 5.1 Saved in the reading

`EvolutionReading` gains a `departures` section built in `assess_evolution` from the packaged
path:

- `timing_unlike`: a list of events with the tumour's label, the type's tier, `fraction_in_tier`,
  `ci_low`, `ci_high`, the number with a timed vote, and the event's badge.
- `uncommon`: a list of events with `prevalence`, `n_with_event`, `n_doubled` and the badge.
- `matches`: a list of event ids.
- `path_events`: for placement (goal 3), the type's events whose tier is confident, each with the
  tumour's status: has it on the same side, has it on the other side, has it with an ambiguous
  label, or lacks it.
- It is present only when `status == "placed"`. Analyses saved before this change load with
  `departures = None` and show "How this tumour differs: not available for analyses saved before
  this feature; re-run the analysis to see it."

### 5.2 Rules (Claude's calls; Harry may change any before approval)

- **Timing unlike its type:**
  - The tumour's event has label `before` or `after`.
  - The type's path has that event in the **opposite** tier with `ci_low > 0.5`.
  - `ci_low > 0.5` means the type confidently places it on the other side; a coin-flip type tier
    is never called a departure.
  - Events with an ambiguous label, a tied or absent tier, or LOH kind are never timing
    departures.
- **Uncommon in its type:** the tumour has the event (any label, ambiguous included) and its
  prevalence among the type's doubled tumours is **below 10%**, or the event is absent from the
  path. The display says "in 6% of 219 doubled TCGA STAD tumours" or "not seen in doubled TCGA
  STAD tumours", always with n.
  - *Amended 2026-12-04 after final review: events absent from the path are excluded (absent can
    mean tied or all-ambiguous, not unseen) until a paths rebuild stores their prevalence.* Only
    events in the path with prevalence below 10% are "uncommon"; driver amplifications (never in
    the paths) are not listed. The "not seen in doubled TCGA STAD tumours" wording is removed.
- **Matches its type:** the event's label agrees with a confident type tier (`ci_low > 0.5`).
- **Which events count:**
  - Every event kind shown in the evidence table is eligible, and each row carries the event's
    existing badge.
  - The summary line ("2 timing departures, 1 uncommon event") counts only events whose label is
    validated, i.e. gains in the tested allele states (`label_validated`).
  - Badges are as today: "not validated" for losses and LOH-from-loss, and "untested allele
    state" for gains above major 3-4.
- **Placement (goal 3):** "Of STAD's common after-doubling events, this tumour has 5 of 12 (7p,
  7q, 13q, 20p, 20q)". "Common" means prevalence ≥ 20% with a confident tier. The before tier
  reads the same way. This replaces nothing; `evolution_line` stays as it is.
- **QC and draft notes** carry over unchanged. A QC-failed tumour shows the block marked
  unreliable.

### 5.3 Where it appears

**Browser analysis page.** The block sits above the evidence table. Sketch, which Harry liked:

```
How this tumour differs from doubled TCGA STAD (n = 219)
2 timing departures, 1 uncommon event (validated events only)
Timing unlike its type
  8q gain   this tumour: before doubling   STAD: after in 82% (69–90%, n = 50)   validated
  8p gain   this tumour: before doubling   STAD: after in 78% (…)                validated
Uncommon in its type
  3q gain   in 6% of doubled STAD tumours                                         untested allele state
Matches its type: 7p, 7q, 13q, 20p, 20q gains (after doubling)
Of STAD's common after-doubling events, this tumour has 5 of 12.
```

**Chromosome map** (new figure, on the analysis page and from `onca plot`):
- It builds on the existing arm-map figure layout (`arm_map_chart`).
- Row 1, the tumour: each arm's timed event, coloured before, after or ambiguous, with the kind
  shown by symbol and departures outlined.
- Row 2, the type: each arm's share of doubled tumours with a gain before vs after doubling, as
  bars or shading.
- It draws arms only. Doubling itself has no location, and the figure says so in its caption.

**Written report.** An "How this tumour differs from its type" subsection inside the evolution
section, with the same content as sentences, each carrying its badge.

**Chat.**
- Departures and tier frequencies become citable values (`evolution.departure.<event>`,
  `evolution.tier.<event>`). The evolution lookup tool returns them, and the system prompt
  explains them in one paragraph.
- The new grounding rule (ruleset 4) extends to these slots. A departure or tier slot must sit
  directly after its own arm or gene name, because its text ("after in 82% of 219 doubled TCGA
  STAD tumours") does not name the event. The ruleset version is bumped to 5.
- The gain-timing caveat closing line also fires when an answer cites a gain's departure or tier
  value.

**Comparison browser page.** A new evolution section: each tumour's evolution line, its
departures block and its chromosome map, side by side, then **"Shared timed events"**, the arms
where two or more compared tumours have the same event on the same side, and **"Shared
departures"**. Tumours stay letter-keyed (A, B), as on the rest of the comparison page and in the
comparison chat.

**Command line.** One line under the evolution line: "Differs from TCGA STAD: 2 timing departures,
1 uncommon event (validated events only)". No detail.

### 5.4 Caveats

- The simplest-order caveat keeps Harry's scope: one note under the evolution table, and one chat
  closing line for answers about gain timing. The departures block sits next to the table, so
  that one note covers it; there is no second copy.
- The type frequencies come from TCGA ASCAT profiles labelled with Onca's own rules. The block's
  heading names the cohort and the paths version, so a reader can tell it is "compared with
  Onca's reading of TCGA", not with an external truth.

### 5.5 Builder-check answers (Claude's calls, 2026-12-03)

*Amended 2026-12-04 after final review: events absent from the path are excluded (absent can mean
tied or all-ambiguous, not unseen) until a paths rebuild stores their prevalence.* This applies to
item 4 (amplifications take part in "uncommon" only once the paths store them) and to the map's
type row (item 6: an arm whose gain is absent from the path is marked "n/a" (not available) with no bar, never 0%; 2026-12-05: was a full-height grey bar, which could read as 100%).

1. **The timed-vote n for a tier ("n = 50").**
   - `evolution_paths.json` does not store it, but it is recoverable exactly. `fraction_in_tier`
     is stored unrounded (k/n), and `ci_low`/`ci_high` are the builder's own `wilson(k, n)`.
   - For all 2,620 events in paths `2026-11-28.2`, exactly one n in 1..`n_with_event` satisfies
     `round(f·n)/n == f` and reproduces both bounds bit-for-bit (checked 2026-12-03).
   - The code recovers n this way when loading paths, and refuses the paths file if any event has
     no unique n. A test pins the 2,620/2,620 result.
   - No paths rebuild, version bump or re-approval is needed.
2. **Low n.** The only gate is the registry's `min_doubled_per_cancer_type` (40), which is
   already applied: no path, no block. Every "uncommon" line shows its n, so a reader sees "2 of
   41". No extra suppression.
3. **Which kinds are in which part.**
   - LOH is excluded from every timing-based part: timing unlike, matches, placement counts and
     map timing shading. LOH appears only under "uncommon in its type", as prevalence.
   - Losses are eligible everywhere and carry "not validated".
   - Placement counts ("has 5 of 12 common after-doubling events") include gains only, the one
     kind whose timing is validated. Common losses are listed on a separate line marked "not
     validated".
4. **Label values.**
   - Arm events carry `before`, `after` or `ambiguous`; driver amplifications carry `present`.
   - Only `before` and `after` are timed. `ambiguous` counts as "has it, timing ambiguous".
   - Amplifications (`present`) take part only in "uncommon".
   - `path_events` lists only path events with a confident tier (`ci_low > 0.5`).
5. **Draft state.** The existing draft note carries over unchanged. "Validated events only" keeps
   its meaning: the event label's badge, which already reflects validation status.
6. **Map, row 2.** Prevalence-weighted: the share of **all** doubled tumours of the type with the
   arm's gain timed before, and the share with it timed after (`k / n_doubled` on each side,
   where k is that side's count of timed votes recovered from the tier fraction and n; saved in
   the departures as `type_gain_timing`). Gains only, because LOH is never shown as a timing frequency and
   loss timing is not validated.
   - **Row 1:** an arm's gain or loss is one arm call (never both), drawn by timing colour.
     Copy-neutral LOH is a separate small marker on the arm.
7. **The comparison page.**
   - **"Shared timed events":** the same event id with the same label (`before` or `after`) in
     two or more tumours. Ambiguous labels are not shared.
   - Tumours that are not placed show their evolution message and are left out of shared lists.
   - **"Shared departures":** allowed across different cancer types. The heading states that each
     departure is relative to that tumour's own cancer type, and each row names the type.
8. **Chat slots.**
   - Keys include the kind (`evolution.departure.8q_gain`, `evolution.tier.8q_gain`).
   - The adjacency rule is ruleset 4's: the arm or gene name within the last four words since the
     previous slot.
   - The gain-timing caveat fires only for gain events (labels, departures or tiers), never for
     losses.
9. **Old results.** `departures` is optional and defaults to `None`. Old results.json files
   (without the key) load unchanged under `extra="forbid"`, and a test loads a pre-feature result
   file.

## 6. Constraints

- The results schema stays readable. Old results load with `departures = None` and nothing else
  changes. If the builder finds `schema_version` must change, it bumps it and keeps loading
  version 1.
- Grounding: the model never types a number; every percentage and n travels as a slot; nothing
  identifies the sample to the model (pseudonyms as today).
- No LOH timing frequency anywhere (§3).
- `paths_version` is saved with the departures, and a display shows it.
- The figures follow the project's existing chart rules (the `dataviz` method and the colours of
  the existing evolution chart).
- Tests pin every rule in §5.2, including the boundaries: `ci_low` exactly 0.5 and prevalence
  exactly 10% are **not** departures.

## 7. Left to the builder

- The exact field names and models inside `departures`.
- The chart's exact encoding within §5.3.
- Ordering within lists. Proposed: timing departures by `fraction_in_tier`, highest first;
  uncommon events by prevalence, lowest first.
- How the comparison page lays out three or more tumours.

## 8. Decisions recorded

- 2026-12-03, Harry: aim = how the tumour's evolution differs from its cancer type; parts 1
  (timing unlike its type) and 2 (uncommon in its type) agreed; he liked the sketch; the block
  appears in chat too; he wants location and similarity between tumours; approach A (computed at
  analysis time, saved).
- 2026-12-03, Harry: aggressiveness and heterogeneity is the next stage, as evidence only and
  never a prognosis.
- Claude's calls, open to change at approval: `ci_low > 0.5` for a confident tier; prevalence
  < 10% for "uncommon"; ≥ 20% for "common" in placement; summary counts validated events only;
  §4.1 two-count display left deferred.
