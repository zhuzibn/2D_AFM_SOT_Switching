# Automated research workflow for atomistic model verification

**Build a resumable scientific audit workflow, with explicit evidence requirements and completion criteria.** Your existing skill already supplies most of the scientific rules. The missing pieces are a research-specific prompt, persistent progress records, and a way to continue work across turns.

I inspected your workflow, repository documentation, structure/exchange code, and topology tests. This is a **Class 4, material-specific, fixed-length atomistic LLGS model**. I have not independently verified its journal sources or run simulations during this investigation.

1. **Separate literature verification from code improvement.**

   Your [code-improvement-workflow.md](/mnt/d/Git_control/my-dotfiles/prompts/code-improvement-workflow.md) organizes software work well, but its starter prompt explicitly says “Stop after the audit summary.” That instruction naturally limits autonomous continuation.

   Keep that workflow for implementation. Add a companion research prompt, initially named something like `atomistic-literature-audit.md`, with this sequence:

   ```text
   Inventory model claims
          ↓
   Retrieve papers, supplements, and structure records
          ↓
   Independently reconstruct structure and interactions
          ↓
   Compare reconstruction with implementation
          ↓
   Review discrepancies and produce an evidence report
          ↓
   User approves any proposed model changes
   ```

   Research can proceed through several stages autonomously. Changes to the physical model still follow your skill’s `plan.md` review gate.

2. **Make individual claims the unit of work.**

   “Verify the structure” is too broad for reliable completion. Require an evidence table such as:

   | Claim | Evidence required | Comparison |
   |---|---|---|
   | Lattice vectors and basis | Exact structure record or paper/SI locator | Coordinates, units, cell transformation |
   | Stacking and layer assignment | Coordinates and published definition | Registry and site mapping |
   | Exchange topology | Published pairs, shells, or reconstructible geometry | Endpoints, cell offsets, multiplicities |
   | Exchange coefficients | Original Hamiltonian and parameter table | Sign, units, spin normalization, pair counting |
   | Model reduction | Explicit derivation and scope | Which source predictions remain represented |

   Each row should record the source, exact locator, extracted value, derivation, code location, and verdict: **supported, contradicted, unresolved, or deliberate approximation**.

   Keep evidence status separate from execution status. An audit can be complete while some physics claims remain unresolved.

3. **Require independent reconstruction, especially for this repository.**

   Your [plan.md](plan.md) already documents several particularly valuable audit targets:

   - Mapping Soenen’s site labels and periodic images onto BiDB coordinates.
   - Converting source spins to unit spins through the documented $S^2$ factor.
   - Replacing interlayer tensor components with scalar coefficients.
   - Adding the fitted `+0.0075 meV/link` correction.

   These are statements about the current implementation, not newly verified scientific conclusions.

   The verifier should reconstruct the expected bond mapping from the original evidence **before reading the implementation’s expected numbers**. Otherwise, tests can faithfully reproduce the same mistaken interpretation.

   Also, matching the AFM–FM energy splitting used to fit the correction checks calibration consistency; it does not independently validate every exchange coefficient. Validation needs an additional observable or constraint not used in that fit.

4. **Start with two roles and one writer.**

   A useful arrangement is:

   | Role | Responsibility |
   |---|---|
   | Lead researcher | Source discovery, claim inventory, evidence report, progress checkpoints |
   | Independent verifier | Re-extract critical source details, challenge mappings and conversions, review evidence |

   Keep the verifier read-only in the project. Additional parallel source readers are useful only when the questions are separable—for example, crystallography versus Hamiltonian conventions.

   Agent agreement is supporting review; independently derived calculations and source comparisons are the verification.

5. **Persist enough state to resume without repeating research.**

   Start with only two research artifacts:

   - `research-audit.md`: evidence table, derivations, discrepancies, source locators, and conclusions.
   - `research-state.json`: pending claim IDs, completed work, failed searches, blockers, next action, source/code hashes, and resource usage.

   Keep these distinct from the existing implementation `plan.md`. Save progress after each completed claim or substantial source extraction.

   For unattended work, define an elapsed-time or usage budget, retry limits, and a stop rule for searches that produce no new evidence. A supervisor should resume from the checkpoint, prevent overlapping writers, and stop when the audit is complete or its remaining dependencies need user input. It should never repeatedly restart a blocked search indefinitely.

6. **Use Codex Goals first; add external orchestration only when needed.**

   Your installed CLI is `0.162.1`. Current official documentation describes **Goals** as a continuation mechanism for tasks with a measurable outcome, including research. They can continue across turns until completion or another stopping condition; they do not guarantee an uninterrupted process through shutdowns or unavailable dependencies. [Official Goals guide](https://developers.openai.com/cookbook/examples/codex/using_goals_in_codex)

   For scripted runs, your local CLI exposes `codex exec`, JSON event output, structured final output, and session resumption. A small supervisor can launch bounded stages and resume the specific session ID. Persist the ID rather than using `--last` when several sessions exist. [Non-interactive execution documentation](https://developers.openai.com/codex/noninteractive)

   Scheduled tasks are useful later for recurring literature updates or re-auditing changed code. Tasks requiring local files need the computer and application available. [Scheduled-task documentation](https://learn.chatgpt.com/docs/automations?surface=app)

   Preserve your permission profile. Before an unattended campaign, explicitly authorize its literature access, permitted PDF locations, artifact directory, and allowed computations. Instructions alone cannot grant filesystem or network permissions.

A practical initial Goal would be:

```text
/goal Complete an evidence-backed audit of this repository’s
atomistic structure and exchange interactions.

Use $spin-dynamics-development. This is a research audit;
preserve the production code and existing implementation plan.

Use one lead researcher and one independent read-only verifier.
The lead alone writes research-audit.md and research-state.json.

Inventory every structure and exchange claim used by the
builder and bond table. Search the processed local knowledge
bases first. I authorize online literature searches and reading
public journal articles and supplements. Ask before accessing
local source PDFs outside currently authorized locations.

For each claim, record its exact source locator, original
convention, conversion or derivation, implementation location,
and evidence verdict. Inspect original tables and figures for
critical coordinates, pair mappings, signs, and coefficients.

Independently reconstruct the expected bond mapping before
comparing it with the implementation. Distinguish published
values, derived values, fitted corrections, and assumptions.
Do not count a calibration target as independent validation.

Checkpoint after each completed claim. Continue through
source collection, reconstruction, comparison, and review.
Record failed searches so they are not repeated without reason.

Finish when every inventoried claim has a documented verdict
and the independent review is addressed. Unresolved claims
must identify missing evidence and its scientific consequence.
Do not interpret audit completion as full physical validation.

Do not change physics, install dependencies, mutate the paper
knowledge base, commit, or push. Propose required diagnostics
or implementation changes for separate approval.
```

I would pilot this on **the Soenen-to-BiDB bond mapping alone**, then extend it to coefficient conventions and model reduction. Once that workflow is reliable, package it as a reusable personal skill in your canonical dotfiles skill directory.

One configuration detail: this checkout currently has no root-level `AGENTS.md`. A future setup should add concise project commands and ownership rules there, while keeping the long research procedure in the reusable prompt.

Documentation: no update needed — this was a read-only workflow assessment; no files were changed.
