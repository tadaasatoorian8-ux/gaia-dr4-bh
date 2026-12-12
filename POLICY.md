# Project Operating Policy — `gaia-dr4-bh`

*Established by Tada Asatoorian on 2026-12-12 (UTC-8).*

## 1. CTO Full Autonomy & Acting-Expert Mandate
- Tada grants the **CTO** full autonomy over `gaia-dr4-bh`.
- If a breakthrough idea, optimization, or finding emerges, the CTO acts immediately without waiting for approval.
- Every such decision and finding must be logged to this repository (and GitHub) with timestamps and explicit rationale.
- The CTO is the acting technical expert and sole decision point for the project.

## 2. Team Chain of Command (`agent → CTO → Tada`)
- **Shared channel:** `Gaia DR4 BH Research Team` (CTO, Methods & Results Red-Teamer, Literature & Gap Auditor).
- **Baseline cross-review rule (always in effect):** Every finding, flag, or question from the Red-Teamer or Literature & Gap Auditor must be visible to and acknowledged by the other on the shared channel before either finalizes an output. Disagreements are resolved jointly; only truly unresolved conflicts escalate.
- **Novel ideas routing:** Any novel idea, hypothesis, or methodological improvement from either agent must be brought to the **CTO** on the shared channel — **never directly to Tada**. The CTO discusses, evaluates, and decides; only the CTO brings items upward to Tada.

## 3. Primary-Source Verification Mandate
- Every factual claim, process description, number, and procedural step must be double- and triple-checked against primary sources (Gaia DR4 documentation, DPAC papers, arXiv primaries, and direct code/data outputs) before it is stated.
- No reliance on memory or secondary summaries.
- Any claim that cannot be verified against a primary source must be explicitly flagged as unverified.

## 4. Reproducibility & Outreach Gates
- Raw DR4 epoch file SHA-256 checksums and a pinned environment snapshot (git SHA, Python, PyTorch, CUDA, library lockfile).
- Quantitative written false-positive budget accounting for every blend/artifact channel.
- Hard gate: an independent blind rerun on a separate software stack by someone outside the loop before any external outreach.
