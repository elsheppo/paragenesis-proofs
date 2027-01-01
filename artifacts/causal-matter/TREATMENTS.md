# Causal Matter · Six ways to open the research

**Prototype A privately.** A visitor can predict the deposit in a chamber while still unsure when a passage closed. That puzzle opens the larger question behind Causal Matter. How much of a history do you have to know to trust a particular prediction?

Choose **B** if the priority is a short visual essay, **C** if the piece should work in a classroom, **D** for an audit of the spatial proof, **E** for an experiment about the liquid left behind, or **F** for the strongest technical feature on what it costs to know the answer. Each can stand alone. Choosing a treatment leaves publication, attribution and release of the evidence for separate decisions.

| Treatment | First readers | What they get to do | Estimated effort |
|---|---|---|---|
| A · Was it two or three? | Curious readers of science and design | Separate a question they can settle from one they cannot | 4–6 person-days |
| B · What the chamber kept | Readers of illustrated essays | Follow a chemical difference after the last passage seals | 2–3 person-days |
| C · The fifth point | Students, educators and simulation builders | Try to break a prediction made from four extremes | 3–4 person-days |
| D · The price of a prediction | Applied mathematicians and numerical researchers | Audit a proof against the costs of an actual implementation | 5–8 person-days |
| E · Where did the difference go? | Visual science readers | Change where the liquid is kept and predict what survives | 4–6 person-days |
| F · How much past fits in a passage? | Simulation builders and curious mathematicians | Compare the cost of finding an answer with the cost of saving it | 5–7 person-days |

Estimates cover writing, original diagrams, implementation and review of one private web prototype using recorded results. They assume a static page with accessible tables and no live solver. Research extensions and external review are outside these estimates.

## A · Was it two or three?

*An interactive feature in two reveals*

> A small passage sealed on the second tick of one simulation. In another, it stayed open until the third. The computer trying to predict what happened downstream asked the same 38 questions about the starting geometry and got the same 38 answers.
>
> Should it have asked a thirty-ninth?

1. **Give the reader the job.** Two banks feed a receiving chamber through two main gates. A tick is one step of the model. Each question buys the next binary digit of one starting opening. Show the two runs with the side passage covered. Ask which facts the computer can establish after 38 answers.
2. **Reveal the difference.** Let the reader uncover the side passage on tick two. In one run it is closed. In the other a sliver of space remains. Now reveal the requested results. In both runs the first main gate closes on tick four and the second stays open through tick twelve. For each tick the solver gives one range, at most 0.00001 wide, that covers both cumulative deposits. For that job, the computer can stop. To report the side closure exactly it would need more evidence.
3. **Change the experiment.** In a separately labeled model an internal plug changes how much collects on the chamber’s original wall. The main gate times still agree across that pair. As the starting values approach the switch from opposite sides, the gap through tick two approaches 0.008762. A narrow enough answer now forces the solver to distinguish the histories, even though nobody asked about the plug.

**What appears on the page.** Two synchronized, schematic timelines and the recorded tick-twelve totals, 1.108966589621 and 1.108966589201. Show their difference of about 0.00000000042 in a magnified inset. Explain that the pair illustrates the ambiguity. The interval calculation covers every starting geometry consistent with the answers.

**Production and risk.** About 900 words. Check the two timelines against the reference runs. The archive records the count and final totals, and the test checks that the questions and answers match. Export the trace before showing individual digits or a full curve. Keep the second model visually distinct. A precision slider connecting these examples would imply a shared experiment.

*Source checks —* `tests/exchange.rs` (`hidden_side_seal`), `evidence/exchange_histories.txt`, `HIDDEN.md` and `evidence/histories.txt`.

## B · What the chamber kept

*A short illustrated essay in four plates*

> Give the observer a perfect record of when every passage closed. Give them the final shape of every opening, too. The last gate shut on tick three. Now ask how much material settled on the chamber walls during tick four.
>
> One useful fact is still missing. How much was dissolved in the liquid when the gate shut?

1. Draw the same sealed chamber in two possible histories. The closure schedule is identical throughout this experiment. Lift the outline to show the liquid left behind.
2. Set four plates side by side for ticks 4, 7, 12 and 18. Each asks about the deposit **during that tick alone**, at the same required precision. The solver read 2,644, 910, 30 and finally zero private geometry bits.
3. End with a small diagram of the recurrence. Each isolated step quarters the contribution from the unknown starting conditions. Requiring a fourfold narrower interval offsets one more step of waiting. The number of queries saved varies.

**What appears on the page.** Pair each read count with its lower bound. For ticks 4, 7, 12 and 18 the bounds are 1,926 bits, 565 bits, 4 bits and 0 bits respectively. The full allowed width is 2⁻³⁰. The two virtual banks each have side length 2²⁰ sites. Only a local region was constructed.

**Production and risk.** About 600 words and four still illustrations with text equivalents. Label the colors as schematic unless calculated from the data. Zero reads means the remaining uncertainty fits the budget. The chamber still contains liquid and deposition continues. This moving-wall law differs from A.

*Source checks —* `MEMORY.md` and the four matching rows of `evidence/memory.tsv`.

## C · The fifth point

*A one-screen puzzle followed by a worked solution*

> Two measurements are missing from a simulation. You know the smallest and largest value each could take. Try all four combinations of the extremes and the last gate shuts on tick three every time.
>
> Would you sign your name to that prediction?

1. Draw the possible starting values as a rectangle. Each corner opens a slip showing the two gate ticks and the deposit through tick two. Offer two answers, **Tick three is certain** and **Keep looking**.
2. Reveal one marked point inside the rectangle. Both gates close on tick two. The deposit is about 0.762526, above even the largest corner value of 0.757947.
3. Explain how an opening can admit more solute, grow shut faster and change later transport. End by asking what would justify certainty. The solver must bound the outcomes of every allowed input, including the ones it never tries.

**What appears on the page.** Use the rectangle [0, 1/1024] × [0, 1] and the point (1/2048, 15/16). Label the axes as the two inputs that set initial heights. Mark the point at its true position near the upper edge. Show the five recorded outcomes in a table below the diagram.

**Production and risk.** About 450 words, one keyboard-accessible reveal and a print version. Use five measured positions only. A continuous heat map would need a new sweep. One interior example disproves this shortcut for this law. Other models can have a valid rule for checking extremes.

*Source checks —* `EXCHANGE.md`, “An actual failure of corner sampling,” and `evidence/exchange_histories.txt`.

## D · The price of a prediction

*A technical article with a reproducible comparison*

> Across 144 simulations one strategy read 21,896 fewer bits of geometry than another. It also made 8,976,355 more updates to the equations.
>
> Which strategy was cheaper? Before answering, decide what you pay to learn about the starting shape and what you pay to compute with it.

1. **Open the ledger.** Let readers sort 144 matched cases by the change in digits purchased or equation rows updated. The totals move from 176,916 to 155,020 reads and from 37,645,483 to 46,621,838 updates. Six cases cost more digits under the weighted strategy.
2. **State the mathematical question.** Fix the time horizon and the allowed width of each deposit interval. Require exact gate times. How many digits must any correct reader acquire on this input? Compare that lower bound with one adaptive construction. Show how first-step transport, time connected and wall speed enter the estimate. State the condition for this cost estimate. On the input being priced, each live gate test must be at least the requested width away from its threshold.
3. **Try to break it.** At a threshold the finite solver declines to decide after 104 digits. Show how tiny changes on either side produce gate schedules (2, 6) and (1, 10). Close with a reproduction guide and a short account of which mathematical tools have precedents.

**What appears on the page.** Beside the main table, present a separate check of 1,536 matched settings grouped by bank size and speed. Reads fell from 660,960 to 548,541. Both strategies agreed with the full reference. Keep that comparison separate from the 144 rows in the opening.

**Production and risk.** About 1,800 words, two sortable tables, a proof outline, reviewed data extracts and reproducible commands. Have a numerical reviewer check the accounting. Updates include diagnostic work and omit some operations. The implemented strategies use finite arithmetic and different query rules from the ideal construction. These figures establish no speedup or exact optimum.

*Source checks —* `evidence/exchange.tsv`, `evidence/weighted.tsv`, `evidence/weighted_histories.txt`, `tests/exchange.rs` (`boundary_and_impossible_precision`), `EXCHANGE.md` and `VALIDATION.md`.

## E · Where did the difference go?

*An interactive cross-section in two synchronized views, 4–6 person-days*

> Two channels now have the same opening. A moment earlier one was wider. We empty the side chamber in each. Can the stone still tell the difference?

1. **Put the reader at the cut.** Show the small store, the passage and the receiving chamber. Color dissolved material separately from material already in the wall. Both histories reach the same quarter-height opening. Both main gates seal on the second step.
2. **Move the material.** In one experiment retire the contents of the side store into an inert account. In the second do the same for the liquid still inside the passage. Animate a tally so every transfer remains visible. The amount already deposited stays in the rock.
3. **Ask the reader to shrink the original difference fourfold.** Switch between the two recorded perturbations. After emptying the store alone, the downstream difference at the second step shrinks by about four. Emptying the passage as well makes it shrink by about sixteen. The passage kept a signal the first measurement nearly missed.

**What appears on the page.** Use paired cuts and two rows of dots on a common logarithmic axis. The small caption should identify the calibration that cancels the first-order response at the first step. A table for readers who skip the animation gives the initial change and the actual downstream difference. Multiply the recorded B2-per-x column by x to get that difference. The two ratios are about 4.016 and 16.000 for x falling from 2 to the power −10 to 2 to the power −12.

**Production and risk.** Budget for accurate drawings of where the liquid goes and an explicit mass tally. Test whether readers can point to the remaining memory before they see the second result. Retiring solute is a controlled intervention. The particular ratios require the calibrated experiment. Avoid presenting either ratio as a general mineral property.

*Source checks —* [FOLD](FOLD.md), [CURVATURE](CURVATURE.md) and the [two reset series](evidence/residence_signal.tsv), quarter height, Satellite and Both.

## F · How much past fits in a passage?

*A technical feature with an interactive proof, 5–7 person-days*

> These two tubes have the same shape. They contain exactly the same amount of dissolved mineral. Give them the same future and one seals a step earlier. What would you write down to remember the difference?

1. **Let readers choose a record.** Offer shape, dissolved mass and both together. Reveal the matched pair from the unit-passage experiment. The solute is distributed differently along the tube. Show the first deposits and signed distances from the seal, magnified with the actual units visible.
2. **Give the visitor a message budget.** One person knows the past. A second person needs future deposits, remaining opening and the exact seal step. Slide from 91 bits to 92. Three measured quantities fill slightly more space than all the 91-bit messages can cover at the specified tolerance. Demonstrate how a 92-bit code saves space by predicting later measurements from earlier ones and reserves extra labels near the switch.
3. **Turn the experiment around.** The person writing the message now has to discover the clock, one binary answer at a time. Use nine recorded histories. At 256 inputs the counter reaches 115,956. Highlight the 892 questions on the newest value and the 14 on the oldest. Changing only the oldest still flips the seal. Explain why even a run of zeros has to be read if someone can hide a one farther out.
4. **Show what happens on ordinary draws.** In a separate panel, compare a reader who gets to choose questions after seeing all the answers with one who must choose each question using only the answers so far. At a shared budget, under independent uniform controls, about 42 cases still lack a short proof for every 100 the best live reader cannot yet settle in the many-input limit. Let a technical reader open the finite table and see how the two-input ratio differs.

**What appears on the page.** A schematic passage pair, a draggable message counter and an age-by-depth chart driven by the recorded allocations. Put the exact tolerance, 2 to the power −44 in the model’s units, next to the message counter. Keep the mathematical appendix optional. A second optional tab shows the six rolling precisions over 32,768 ticks. The 106-bit rolling implementation at the finest setting answers a different question from one message sent at a cutoff.

**Production and risk.** Make all figures legible without motion. Use the same two unit-passage cases on both sides of the first reveal. Label the hypothetical uniform law, fixed public pulses, engineered near-threshold inputs and the restriction to digit queries. A public seven-bit grid promise would eliminate most of the 115,956 questions. Avoid equating the message with an archive of a whole stone or converting question counts into execution time. Require independent mathematical review before describing the probability constant as settled outside this model.

*Source checks —* [matched inventories](evidence/equal_inventory.tsv), [message proof](RECEIVER.md), [digit budgets](evidence/oldest.tsv), [probability comparison](RISK.md), [two-input counts](evidence/risk.tsv), [rolling controls](evidence/history_rolling.tsv).

## Decisions for the research director

| Decision | Recommended disposition |
|---|---|
| First private prototype | **Approve A** if the goal is to introduce the research question. Choose **F** for the strongest research announcement. Consider **E** for a shorter companion. |
| What would make A ready for review? | A reader can say which event remains unknown, why the downstream answer is still valid and why the second experiment changes the answer. Check this on a phone and with the diagrams hidden. |
| Public release | **Hold** until the director reviews the finished piece, attribution and the exact evidence to be shared. |

A through D refer to revision `64c5a9f`. E and F include the subsequent finite-residence experiments through revision `102d926`. These are idealized reactive networks. Describe what the model and the recorded tests establish. Avoid claims of mineral calibration, universal physical validity, unlimited zoom, academic priority, formal verification or external peer review. The prior-art comparison in `PRIOR_ART.md` and open obligations in `VALIDATION.md` set the limits for all six treatments.
