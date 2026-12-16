# Force mains: Hazen–Williams and Darcy–Weisbach friction (spec 3.3)

## Why

Benchmark1D2D A1P-001 (one pipe, Darcy–Weisbach with Colebrook–White) and A1P-010 (the Alperovits–Shamir two-loop network, Hazen–Williams) test a pressure pipe's friction law. Inundate had Manning's law only, and refused EPA SWMM's `FORCE_MAIN` sections.

## What Inundate does

- A circular conduit may carry a friction law for when it is full: Hazen–Williams (`u = 0.849 C R^0.63 S^0.54`, EPA SWMM 5.2.4's law) or Darcy–Weisbach (`S = f u²/2gD`, with `f` from Colebrook–White solved to round-off, `64/Re` when laminar and EPA SWMM's linear transition). Below full it takes Manning's law. The law is a friction rate `γ`, implicit in the new flow like Manning's (spec 4.1).
- Network files give it per conduit (`"friction"`). `.inp` files give it by `FORCE_MAIN` sections and `FORCE_MAIN_EQUATION`, with EPA SWMM's equivalent Manning's n below full. The frozen `--swmm5` mode refuses force mains.
- **A fix found on the way (spec 4.3).** A node's withdrawals (negative inflows) now count in the outflow `Q_out` over which draining conduits share the feeders' momentum flux. Before, at A1P-010's junction 7 the 25 mm pipe 8 was the only conduit leaving, beside a 0.056 m³/s demand, so it took the whole flux of the 0.254 m pipe feeding the node. That is about 12 m of head, so it carried 76 % too much, and the network's heads were up to 0.33 m off. The workspace tests pass unchanged; the gate's other cases are checked by CI.

## Benchmark1D2D

`scripts/a1p_inputs.py` builds each case as an Inundate network. The reservoir is a fixed-head outfall. Demands are negative inflows, ramped in after the pipes have filled from empty, and the run lasts 4 h to reach a steady state. Results are written as piezometric heads, as the case contract asks. Scored with the benchmark at the gate's pin (`ee4ac22`):

| Case | Run | Result | Limit |
| :--- | :--- | :--- | :--- |
| A1P-001 | default | head loss 3.0948 m against 3.0938 m, +0.034 %; profile L2 0.6 mm | 1 %, 5 cm |
| A1P-010 | `--local-inertial` | heads Linf 2.4 cm, flows L2 0.0004 % | 5 cm, 0.1 % |
| A1P-010 | default (full momentum) | heads Linf 8.6 cm, flows L2 0.0037 % | fails heads |
| A1P-010 | default, before the withdrawal fix | heads Linf 0.33 m, flows L2 0.062 % | fails heads |

- **A1P-001.** The remaining +0.034 % is the case's `g = 9.81` against Inundate's 9.80665: the loss scales as `1/g`.
- **A1P-010, local inertial.** The case defines steady flow by continuity and "zero head loss around each loop", with friction alone. That is the local inertial equation, so the gate runs it with `--local-inertial`. Its 2.4 cm is mostly the Hazen–Williams constant: EPA SWMM's law written as `S = K Q^1.852 C^−1.852 D^−4.87` has `K = 10.674`, against the case's 10.667. That is 0.07 % of the network's 26 m of loss.
- **A1P-010, full momentum.** The default engine also exchanges momentum at the junctions, by the node flux rule of spec 4.3. Where a 1.46 m/s pipe divides into 1.14 m/s pipes, the pressure rises by about 4 cm, and the friction-only solution leaves that out. The heads differ by up to 8.6 cm, and the flows still agree to 0.004 %.

## Against EPA SWMM 5.2.4

`crates/inundate-io/tests/swmm/forcemain_hw.inp` and `forcemain_dw.inp` (test `force_mains_lose_head_as_epa_swmm_does`): full 1 ft force mains, 2,000 ft long, carry 2 and 4 cfs into an outfall held 11 ft above the junctions' inverts. Junction depth above that level after 3 h, in ft:

| Law | Flow | Inundate | EPA SWMM |
| :--- | ---: | ---: | ---: |
| H-W, C = 120 | 2 cfs | 4.8189 | 4.8142 |
| H-W, C = 120 | 4 cfs | 17.3944 | 17.3794 |
| D-W, 0.06 in | 2 cfs | 6.2041 | 6.2304 |
| D-W, 0.06 in | 4 cfs | 24.6508 | 24.7102 |

Hazen–Williams agrees within 0.1 %. Darcy–Weisbach is within 0.5 %, from EPA SWMM's Swamee–Jain approximation of Colebrook–White.
