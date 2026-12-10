# Lean proofs

Lean 4 proofs of the numerical properties listed in design spec Section 10.2. CI builds them on
every pull request (job `lean`), so a change that breaks a proof cannot merge.

| Spec 10.2 target | File | Status |
| :--- | :--- | :--- |
| 2. One step conserves mass exactly | `InundateProofs/MassConservation.lean` | Proved |
| 1, 3, 4 | | Not started |

## Build

```sh
curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain none
cd proofs
lake exe cache get   # Mathlib's prebuilt files, about 2 minutes
lake build
lake env leanchecker InundateProofs.MassConservation   # kernel replay, one module per call
```

`lean-toolchain` pins Lean (v4.36.0) and `lakefile.toml` pins Mathlib to the release of the
same version. Move them together, in their own pull request.
