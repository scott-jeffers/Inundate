module

public import InundateProofs.MassConservation

/-!
The gate's guard against an incomplete proof. Each theorem may use only Lean's three standard
axioms. A `sorry` anywhere beneath one adds `sorryAx` to its list, the message below changes,
and `#guard_msgs` fails the build. (`warningAsError` in `lakefile.toml` also fails a `sorry`
directly.)
-/

/--
info: 'Inundate.step_conserves_mass' depends on axioms: [propext, Classical.choice, Quot.sound]
-/
#guard_msgs in #print axioms Inundate.step_conserves_mass

/--
info: 'Inundate.mass_error_eq_sum_residuals' depends on axioms: [propext, Classical.choice, Quot.sound]
-/
#guard_msgs in #print axioms Inundate.mass_error_eq_sum_residuals

/--
info: 'Inundate.closed_network_conserves_volume' depends on axioms: [propext, Classical.choice, Quot.sound]
-/
#guard_msgs in #print axioms Inundate.closed_network_conserves_volume
