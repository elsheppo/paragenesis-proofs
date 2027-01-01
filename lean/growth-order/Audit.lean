import GrowthOrder
import Lean.Util.CollectAxioms

/-! Check the exported results for proof gaps and extra axioms transitively.
This runs every time verify.sh is called, even after an incremental build. -/
open Lean Elab Command

run_cmd do
  let permitted := [``propext, ``Classical.choice, ``Quot.sound]
  let results := [
    ``GrowthOrder.signal_nonneg,
    ``GrowthOrder.signal_at_tangent,
    ``GrowthOrder.signal_le_peak,
    ``GrowthOrder.visible_iff,
    ``GrowthOrder.fixed_iff,
    ``GrowthOrder.guided_iff,
    ``GrowthOrder.oneRay_iff,
    ``GrowthOrder.fixed64,
    ``GrowthOrder.guided1,
    ``GrowthOrder.robust_iff,
    ``GrowthOrder.reach_formula,
    ``GrowthOrder.known_rim_iff,
    ``GrowthOrder.three_vs_sixty_seven,
    ``GrowthOrder.Gaps.threshold,
    ``GrowthOrder.Gaps.optimal_reach,
    ``GrowthOrder.Gaps.subcritical,
    ``GrowthOrder.Gaps.critical,
    ``GrowthOrder.Gaps.supercritical,
    ``GrowthOrder.Gaps.doublet_sandwich,
    ``GrowthOrder.Gaps.doublet_size,
    ``GrowthOrder.Gaps.constants_exist,
    ``GrowthOrder.Gaps.packet_gap,
    ``GrowthOrder.Gaps.scan_necessary,
    ``GrowthOrder.Gaps.scan_sufficient,
    ``GrowthOrder.Gaps.doublet_budget,
    ``GrowthOrder.Gaps.quadratic_budget,
    ``GrowthOrder.Gaps.quartic_budget,
    ``GrowthOrder.Gaps.quartic_necessary,
    ``GrowthOrder.Gaps.quartic_sufficient,
    ``GrowthOrder.Gaps.quartic_rate,
    ``GrowthOrder.Gaps.quartic_threshold,
    ``GrowthOrder.Gaps.quartic_base,
    ``GrowthOrder.Gaps.quartic_window,
    ``GrowthOrder.Packets.node_strict,
    ``GrowthOrder.Packets.cos_cancel,
    ``GrowthOrder.Packets.moment,
    ``GrowthOrder.Packets.quiet,
    ``GrowthOrder.Packets.tail,
    ``GrowthOrder.Layers.alternating_read,
    ``GrowthOrder.Layers.alt_profile,
    ``GrowthOrder.Layers.balance,
    ``GrowthOrder.Layers.gap_bound,
    ``GrowthOrder.Layers.necessary,
    ``GrowthOrder.Layers.prim_x,
    ``GrowthOrder.Layers.prim_z,
    ``GrowthOrder.Layers.weighted_z,
    ``GrowthOrder.Layers.eliminate,
    ``GrowthOrder.Layers.alignment,
    ``GrowthOrder.Layers.select_roots,
    ``GrowthOrder.Layers.local_mass,
    ``GrowthOrder.Layers.local_scan,
    ``GrowthOrder.Layers.window_read,
    ``GrowthOrder.Layers.window_scan,
    ``GrowthOrder.Layers.target,
    ``GrowthOrder.Layers.unobstructed,
    ``GrowthOrder.Layers.compensate,
    ``GrowthOrder.Layers.legal,
    ``GrowthOrder.Layers.works,
    ``GrowthOrder.Layers.sufficient,
    ``GrowthOrder.Layers.design,
    ``GrowthOrder.Layers.Pair.bounds,
    ``GrowthOrder.Layers.Pair.ordered,
    ``GrowthOrder.Layers.Pair.runs,
    ``GrowthOrder.Layers.Pair.edges,
    ``GrowthOrder.Layers.profiles,
    ``GrowthOrder.Layers.hard_histories,
    ``GrowthOrder.Layers.binary_design,
    ``GrowthOrder.Layers.cost_upper,
    ``GrowthOrder.Layers.cost_lower,
    ``GrowthOrder.Layers.rates_agree,
    ``GrowthOrder.Layers.not_empty,
    ``GrowthOrder.Layers.linear_cost,
    ``GrowthOrder.Layers.transition,
    ``GrowthOrder.Layers.disjoint_iff,
    ``GrowthOrder.Layers.robust_iff,
    ``GrowthOrder.Layers.robust_transition,
    ``GrowthOrder.Layers.decoder_gap,
    ``GrowthOrder.Layers.terminal_witness,
    ``GrowthOrder.Layers.continuous_scan]
  for name in results do
    let some (.thmInfo _) := (← getEnv).find? name
      | throwError "Expected a theorem at {name}"
    let deps ← liftCoreM (Lean.collectAxioms name)
    for ax in deps do
      unless permitted.contains ax do
        throwError "{name} uses an unexpected axiom {ax}"
  logInfo m!"{results.length} theorems passed. Allowed axioms are {permitted}."

#print axioms GrowthOrder.three_vs_sixty_seven
#print axioms GrowthOrder.fixed64
#print axioms GrowthOrder.guided1
#print axioms GrowthOrder.Gaps.scan_necessary
#print axioms GrowthOrder.Gaps.scan_sufficient
#print axioms GrowthOrder.Gaps.doublet_budget
#print axioms GrowthOrder.Gaps.quadratic_budget
#print axioms GrowthOrder.Gaps.quartic_budget
#print axioms GrowthOrder.Gaps.quartic_threshold
#print axioms GrowthOrder.Gaps.quartic_base
#print axioms GrowthOrder.Gaps.quartic_window
#print axioms GrowthOrder.Packets.tail
#print axioms GrowthOrder.Layers.necessary
#print axioms GrowthOrder.Layers.local_scan
#print axioms GrowthOrder.Layers.design
#print axioms GrowthOrder.Layers.binary_design
#print axioms GrowthOrder.Layers.transition
#print axioms GrowthOrder.Layers.robust_transition
#print axioms GrowthOrder.Layers.decoder_gap
#print axioms GrowthOrder.Layers.continuous_scan
