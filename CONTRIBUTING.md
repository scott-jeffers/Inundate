# Contributing to Inundate

Inundate is open to everyone. A few rules keep it trustworthy.

1. **Sign off every commit** (Developer Certificate of Origin, `git commit -s`). There is no contributor licence agreement.
2. **Disclose AI assistance** in the commit message. AI agents commit under their own identity, with a sign-off naming the person they act for, for example `Signed-off-by: Claude (AI agent) on behalf of Jane Doe <jane@example.com>`.
3. **No change merges unless the verification gate passes**: unit tests, the Benchmark1D2D cases in scope, the parity tests in scope, and any Lean proofs the change touches. A change that alters numerical results says so and explains why. `docs/TESTING.md` sets out the order of testing, from the 40-second fast loop to whole storms.
4. **No unverified claims.** Accuracy and speed figures in documentation must come from a recorded, reproducible run. Novelty claims need a cited search of prior work.
5. **Licence hygiene.** Port from EPA SWMM (public domain) freely, saying so in the source. Adapt MIT or Apache code only with its notice kept. Never copy from copyleft-licensed code or code with no stated licence.
