# Agent guide: Inundate

Read this before changing anything. `AGENTS.md` points here.

## What this is

A new, open (MIT / Apache-2.0), SWMM-compatible engine for coupled 1D pipe-network and 2D overland flow, written in Rust. The owner is Scott Jeffers. The standard is **the best possible engine with no shortcuts**: correctness and verification come before speed of delivery.

## Rules

1. **Design before code.** Numerical work follows `docs/design/`. A change to the method changes the spec first, in the same pull request.
2. **The verification gate is not optional.** See CONTRIBUTING.md. Never weaken a test, tolerance or benchmark to make a change pass. Explain any result change.
3. **Claims are derived, never asserted.** No speed-up, accuracy figure or "first" in any document without a recorded run or a cited prior-art search.
4. **Licence hygiene.** EPA SWMM 5 is public domain: port freely, with a comment naming the source file. OpenSWMM is MIT: keep its notice on anything adapted. Bob Dickinson's SwmmXsect has no licence: cite it, never copy it. Never copy copyleft code.
5. **Commits.** Work on a branch and open a pull request; never push to `main` directly. Add a DCO sign-off: `Signed-off-by: Claude (AI agent) on behalf of Scott Jeffers <scottjeffers@anthroeng.com>`. Disclose AI use in the message.
6. **Citations.** Verify every DOI against Crossref before citing it.
