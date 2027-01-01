# What does one cut know about the next?

In many banded agates the bands follow the old cavity wall. If each band advanced evenly along the wall, a polished face limits what can lie behind it.

## Proved (Lean 4.19, [OneCut.lean](../../lean/one-cut/OneCut.lean), standard axioms only)

- **Two answers.** If a point's growth line crosses the cut, the time it formed is one of exactly two values, both computable from the cut.
- **One yes or no per region.** On a connected region where the two answers differ, the choice is the same throughout.
- **Both faces.** A growth line running from face to face leaves no choice.
- **It degrades gently.** Reading error and uneven growth add; they do not multiply. No slope is measured.

The mathematics is short and its parts are known (McShane-Whitney extensions of distance functions). Nothing here claims otherwise. For agate, neither the method nor a test was found in a moderate search. The closest practical work rebuilds *wood* from photographs of its faces (Mokume, 2025).

## Tested on simulated stones, and stopped

**Decision, 2026-12-21: this line stops as a way to predict the inside of a slab.** Rounds two and three each missed marks written in advance, which triggers the program's stop rule.

| Round | What was asked | Result |
|---|---|---|
| 1 | Two clean photos, slabs 2-5 mm | Passed its marks as written: 65.5% against 41.5% for plain averaging. The critic then showed the rival was unfair. |
| 2 | Is the recovered clock the discovery? | Missed two of three marks. |
| 3 | Ordinary slabs, 5-8 mm | Missed two of three marks: 31.0% against 9.9% for plain averaging and 14.3% for averaging with the recovered clock. |

**Why it stops.** At 5-8 mm even a perfect choice between the two allowed answers scores 33%. The missing information is not on the faces.

### What the independent critic found

- **The first rival was unfair.** Give plain averaging the recovered clock and round one's lead falls from 24 points to about 4.
- **The harness had a bug.** In rounds one and two (mild clock) the hidden clock could run backwards, in 17 of 24 stones. It hurt the method and explains seed 518, marked known and almost all wrong. The strong clock used elsewhere is always increasing.
- **"Known" was loosely defined.** An impossible reading, with the earliest time after the latest, counted as known. The round-one figure is 91.5% pooled over points, 89.3% averaged over stones that have any, and 55.8% as the program printed it. The rules did not say which.
- **"Blur" was per-pixel noise.**
- **The clock reader is fragile.** It takes a minimum, so one misplaced band can collapse it without warning.
- **The stones obey the theorem by construction.** They test the code, not the idea.
- **One Lean comment claimed more than its proof.** Now fixed: `no_reader` proves the missing statement.

### What survives

- The geometry above, with `no_reader` and `clock` added.
- Across one saw cut (0.66 mm) the next face is right 98% of the time. Plain averaging does as well, so this is no gain.
- Where the two answers nearly coincide, the point is almost always right. The method can say where it does not know.

### Also true

- It fails on the engine's lapis stone, whose growth speed varies about 2x from place to place.
- No real stone was tested.

## If it is reopened

It needs a different source of information, not more tuning: light sent through the slab, its edge, or a dome that shows many depths at once. Test on real sections first.
