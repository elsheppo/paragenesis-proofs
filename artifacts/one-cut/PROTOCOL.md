# Blind test of the two-photo method

Written before the held-out stones were run. Method frozen at sha256 `783fe790d3927db9` (`slab.rs`).

- **Development stones:** seeds 100-107. Everything was tuned on these. Their scores do not count.
- **Held-out stones:** seeds 500-523. Run once per condition.
- **Input:** band order on both faces, and the slab thickness. No growth speed, slope or direction.
- **Target:** the middle plane. A point is right if it is within half of one band, with 14 bands across the stone.
- **Conditions:** clean; blur of 0.3 of a band; fronts up to 10% and 25% uneven from place to place.
- **Passes if,** on clean held-out stones, the mean beats the best of averaging and nearest face by 15 points, the wrong twin scores at least 20 points lower, and points marked "known" are right at least 85% of the time.
- **Fails otherwise,** and the claim is withdrawn.

# Second blind test: is the clock the discovery?

Round one passed on clean photos and failed on blurred ones. A fairer baseline then showed that averaging the faces *after* applying the recovered clock does nearly as well as the full method. So round two tests the clock itself. Method frozen at sha256 `65ce8aded126f370` (`slab3.rs`), smoothing 8. Written before these stones were run.

- **Held-out stones:** seeds 600-623. Development stayed on 100-107.
- **Conditions:** mild clock, clean; strong clock (band spacing varies up to 6 times), clean; strong clock with blur 0.3; strong clock with blur 0.3 and fronts up to 15% uneven.
- **Passes if,** in every condition: averaging with the recovered clock beats plain averaging by 10 points; points marked "known" are right at least 85% of the time; and the wrong twin scores at least 20 points below the method.
- **Also reported, with no pass mark:** thin against thick slabs, and one face alone against both.

# Third blind test: slabs of ordinary thickness

Prompted by Shep: asking for a thin slab was a limit of the method, not of stones. New rule: take the **latest** time both faces allow ("always late"), because fronts can meet inside a stone but cannot start there. Method frozen at sha256 `60b81a24464bfb94` (`slab5.rs`), smoothing 8. Written before these stones were run.

- **Held-out stones:** seeds 700-723, strong clock, blur 0.3, fronts up to 15% uneven.
- **Thickness:** 0.66 mm (one saw cut), 2-4 mm, 5-8 mm.
- **Passes if,** at 5-8 mm: "always late" is at least 20 points above both averages and above the wrong twin. At 2-4 mm: at least 10 points above plain averaging. At 0.66 mm: at least 95% right.
