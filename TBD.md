# Open questions for Luka

Every item is a placeholder in `config.SITE`, in `config.py`. Nothing here
was invented to look
complete — each is a real gap with a default that is probably wrong
somewhere.

Thresholds recovered from the observatory's own planner (`planets-new.py`) are
marked **legacy**; they are almost certainly right, but worth confirming that
they are still what you actually use rather than what the code drifted to.

## 1. Dome / horizon geometry — which sectors are real obstructions?

**The question has changed shape.** The mask no longer removes anything. Every
sector is now marked `"soft"` in `config.SITE.horizon_mask`, meaning a target in
poor sky stays in the queue carrying a warning badge rather than vanishing.

That change was made because the reason for avoiding the north is Trieste's
light dome — the town sits 41 km away at bearing 3.0° true — and light
pollution makes a target *poor*, not *unreachable*. An impactor discovered in
the north has to appear on this board. It also matches the legacy planner,
which has no azimuth mask at all, only a flat altitude floor.

On the night this was built, that reprieved **105 ephemeris rows** that the
old code was deleting outright: 69 in the west, 27 in the south-west, 6 in the
north-west and 3 in the north.

| Sector | Azimuth | Prefer above | Problem |
|---|---|---|---|
| N  | 337.5–22.5° | any altitude | is the avoided sector really 45° wide? |
| NE | 22.5–67.5°  | 20° | from "above 20 in South and East" |
| E  | 67.5–112.5° | 20° | ” |
| SE | 112.5–157.5°| 20° | ” |
| S  | 157.5–202.5°| 20° | ” |
| SW | 202.5–247.5°| 30° | **never specified — we interpolated** |
| W  | 247.5–292.5°| 40° | "below 30-40 in the west" vs "West = 40" |
| NW | 292.5–337.5°| 40° | "northwest is 50" vs "Northwest = 40" |

**What we need from you:**

1. **Is any sector a genuine physical obstruction** — terrain, a building, a
   mount limit — rather than a preference? Mark that one `"hard"` and it will
   reject again. Nothing is hard today.
2. The numbers above, particularly SW, which we invented.
3. Is the real mask a smooth profile rather than eight sectors? Find_Orb
   supports a continuous horizon (`site_L01.txt`) — if one exists, we should
   use it directly. The sky map draws the sectors as a visible staircase, so
   the eight-step approximation is easy to judge by eye.

**Azimuth convention: RESOLVED, no longer a question.** MPC reports azimuth
from south; we convert to compass bearings on parse. That the notes are also
compass bearings was confirmed empirically against 579 ephemeris lines in the
legacy planner's own nightly output for 2026-03 to 2026-09:

| Sector | read as compass | read as raw MPC |
|---|---|---|
| N  | **5** | **228** |
| NE | 18 | 27 |
| E  | 98 | 10 |
| SE | 182 | 11 |
| S  | 228 | 5 |
| SW | 27 | 18 |
| W  | 10 | 98 |
| NW | 11 | 182 |

Read as compass, 88% of six months of real targets sit in E/SE/S, five of 579
fall in the north, and W/NW are nearly empty — matching "avoid north
completely", "above 20 in South and East", "West/Northwest = 40" and "before
it crosses meridian". Read as raw MPC, north would be the busiest sector of
all. Only the compass reading is consistent.

What remains open is the *numbers*, not the convention.

## 2. Upper elevation limit

You mentioned "lower **and upper** elevation" but gave no upper value. Fork
mounts commonly have a zenith blind spot. `max_altitude` is unset, so no upper
limit is applied at all.

## 3. Exposure floor

The rule itself is now known — `minutes = 10 + (V − 18) × 5`, **legacy**.

But it is unbounded below: at V=12.5 it returns −17.5 minutes, which the legacy
planner prints verbatim. We clamp at `exposure_floor_min = 1.0`. What should
the real floor be? Is there also a maximum total integration per target?

## 4. Confirm the recovered thresholds

All **legacy**, all now active:

| Setting | Value |
|---|---|
| `min_score` | 25 |
| `min_arc_days` | 0.01 |
| `max_not_seen_days` | 4 |
| `max_mag` | 21.6 |
| `min_motion` | 0.7 ″/min |
| `moon_sep_min` | 20° |
| `sun_alt_max` | −15° |
| `max_scatteredness` | (2000, 2000)″ |
| `neo_only` | q < 1.3 or e > 0.5 |

Note `min_alt = 15` is effectively dead: we pass `oalt=20` to MPC (as the
legacy planner does), so the server never returns anything below 20°. The 15
can only matter if raised above 20. Worth deciding which number you actually
want.

## 5. Already-observed rule

The legacy planner discards any object whose astrometry already contains an
`L01` observation. We reproduce this (`skip_already_observed`). Should a target
really drop out after a single night, or should it come back for a second
epoch after some interval?

## 6. Does anything read the plan file?

We write `plans/YYYY-MM-DD.txt` in the legacy format every cycle. Is that file
consumed by a script or by the telescope software, or only read by a person? It
determines how strictly we need to match byte-for-byte.

One known difference: our lines omit the trailing `Map/Offsets` text. That is
HTML link text scraped along with the row, not data. Easy to add back if
something parses positionally.

## 7. Survey priorities

`high_priority_surveys` / `low_priority_surveys` are empty. The tabular feed
does not carry the discovering survey; we guess it from the designation prefix,
which is a heuristic. Does survey affect your priorities in practice?

## 8. Ordering

We now order chronologically by time of best observable altitude, matching the
legacy planner. Our intrinsic score is a separate column. Is the chronological
sequence what you actually work from, or do you re-order by hand in practice?

---

## Worth a look in the current output

**Bright near-duplicate clusters.** A recent run surfaced six `SK000a*` objects
at nearly identical coordinates with V ≈ 12.5. Objects that bright on NEOCP are
unusual, and six co-located ones suggests one object submitted as several
tracklets, or satellite debris. Should we de-duplicate by position, or cap
brightness?

**Long-period comets.** `A11GrOJ` came through with e=0.998, a=2411 AU, i=126°
(retrograde) — a comet, not a NEO. It is correctly excluded by the q/e rule,
but only because we parse it at all; the legacy parser drops such rows before
the filter ever sees them. Are comets ever wanted?
