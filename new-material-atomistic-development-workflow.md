# Developing an atomistic model for a new material

You’re right. **For a new material, the workflow must cover scientific model selection, literature research, derivation, implementation, and validation.** Verification is a gate within that process.

Your existing skill already supports much of this. What you need is a reusable **new-material development workflow** that coordinates those activities and lets agents continue between clearly defined decision points.

For illustration, I’ll assume **bulk α-MnTe at low temperature**, with atom-resolved classical spins. That is a proposed starting scope, not a finalized MnTe specification.

1. **Start with the physical question and required fidelity.**

   “Build an MnTe model” still leaves several consequential choices:

   | Intended study | What the model must resolve |
   |---|---|
   | Equilibrium order and basic dynamics | Crystal geometry, relevant exchange, anisotropy, moments |
   | Domain walls or switching | Spatial geometry, in-plane anisotropy, boundaries, damping, drive |
   | Altermagnetic magnon splitting | Symmetry-distinct interactions and suitable spectral observables |
   | Temperature-dependent behavior | Thermal model, stochastic integration, sampling and finite-size effects |
   | Electronic spin splitting or transport | Additional electronic-structure or transport modeling |

   For α-MnTe, the literature describes a NiAs-type structure and A-type antiferromagnetic order. Those facts guide discovery, but implementation still needs exact coordinates, site mappings, and interaction definitions. [MnTe structure and symmetry study](https://www.nature.com/articles/s41535-025-00784-1)

   **The agent’s first deliverable should be a recommended model scope, supported by literature, with the few choices that require your decision.**

2. **Research candidate models before choosing parameters.**

   The research agent should collect coherent candidate parameterizations—not combine attractive numbers from unrelated papers.

   MnTe illustrates why this matters:

   - A 2006 neutron-scattering study modeled measured dispersions using exchange through third neighbors and planar anisotropy. This is a candidate starting point for a limited baseline. [Physical Review B 73, 104403](https://doi.org/10.1103/PhysRevB.73.104403)
   - A 2024 study observed altermagnetic magnon splitting and explained it through symmetric exchange. That introduces a more demanding validation target. [Physical Review Letters 133, 156702](https://doi.org/10.1103/PhysRevLett.133.156702)
   - A 2025 study discusses disagreements in the predicted in-plane exchange and identifies direction-dependent tenth-neighbor exchange in its explanation of chiral magnon splitting. [Physical Review B 111, 104416](https://doi.org/10.1103/PhysRevB.111.104416)

   These sources suggest different levels of model fidelity. They do **not** establish that a third-neighbor model will reproduce the later splitting results.

   For each candidate, agents should extract structure, Hamiltonian, parameter conventions, applicability, uncertainty, and available benchmarks. Missing coefficients should lead to a narrower model, a search for additional evidence, or a separately scoped fitting/DFT task.

3. **Produce a source-backed specification before coding.**

   This is where your existing `plan.md` requirement becomes central. For a new material, it should define:

   - Crystal cell, magnetic sites, sublattices, coordinate system, and boundaries.
   - Each interaction’s endpoints or symmetry class, coefficient, units, and provenance.
   - Hamiltonian, spin normalization, pair counting, and derived effective fields.
   - Dynamical equation, damping, initial states, solver, and outputs.
   - Literature comparisons and quantitative acceptance criteria.
   - Missing evidence and explicit modeling approximations.

   Separate the **chemical structure** from the **dynamical degrees of freedom**. Keeping an atom in the structural record does not automatically mean assigning it an independent classical spin.

   Also separate **material parameters** from numerical choices. An agent may choose an initial timestep for convergence testing; it should not invent a damping value and present it as measured MnTe data.

   Your skill requires approval of the concrete `plan.md` before implementation. Once approved, agents can execute its stages without asking again for routine choices covered by that plan.

4. **Implement through stages that each produce working code and evidence.**

   | Stage | Implementation | Required gate |
   |---|---|---|
   | Structure | Source record, cell replication, site mapping | Coordinates, species, symmetry and replication checks |
   | Interactions | Explicit bond table and parameter conversion | Source-to-bond mapping, multiplicity, periodic images |
   | Static physics | Energy and conservative fields | Analytical limits and finite-difference derivatives |
   | Magnetic state | Reference states and relaxation diagnostics | Published order, competing-state energies, stability |
   | Dynamics | LLGS RHS and approved torques | Signs, units, tangent derivative, limiting cases |
   | Integration | Approved deterministic solver | Timestep convergence, spin norms, energy behavior |
   | Scientific benchmark | Target observables | Comparison with specified literature data |
   | Target application | Finite geometry, temperature, or drive as approved | Corresponding boundary, sampling, or drive checks |

   The structure and bond table should be established before trajectory simulations. A smooth-looking trajectory provides little evidence that the crystal or exchange mapping is correct.

   For the magnetic state, relaxation from one initialized AFM configuration is insufficient: agents should test competing states and suitable perturbations, and state whether the evidence establishes local stability or something stronger.

5. **Give agents complementary responsibilities.**

   For a substantial new model, I recommend:

   | Role | Ownership |
   |---|---|
   | Lead model developer | Scope, `plan.md`, implementation, integration, final decisions |
   | Literature researcher | Original papers/SI, structure and parameter extraction, contradictions |
   | Independent verifier | Independent derivations, source comparisons, stage acceptance |

   Use one writer in the implementation tree. The researcher and verifier return findings to the lead. The verifier should derive expected results from sources or analytical limits rather than simply copying implementation constants.

   Reuse verified numerical infrastructure where appropriate. **Starting a new material model does not require rewriting an already validated LLGS kernel**, but it does require independently establishing the new material’s geometry, interactions, and parameter assumptions.

6. **Organize long-running work into two campaigns.**

   ```text
   Campaign A: investigate → compare models → derive → write plan.md
                                          ↓
                                  Your scientific review
                                          ↓
   Campaign B: implement → test → independently review → benchmark
                         ↑                    |
                         └── repair within approved scope ──┘
   ```

   Campaign A can run autonomously until it produces a reviewable specification. Campaign B can continue across the approved implementation stages.

   A failed test should trigger diagnosis and repair within scope. A finding that requires a different Hamiltonian, parameter source, or scientific objective should return to the plan-review gate.

   Keep durable checkpoints containing the active stage, approved plan revision, evidence collected, commands/results, unresolved issues, and next action. Set resource budgets and search limits. “Keep running until the physics is correct” is not a defensible completion criterion.

7. **Use your existing instruction layers for different purposes.**

   | Location | What belongs there |
   |---|---|
   | Global `AGENTS.md` | General permissions and engineering discipline |
   | Project `AGENTS.md` | Material scope, architecture, commands, protected outputs |
   | `spin-dynamics-development` | Shared scientific contracts and mandatory gates |
   | New-material workflow prompt | Research-to-implementation sequence and agent roles |
   | `plan.md` | The specific approved material model |
   | Evidence/progress records | Sources, discrepancies, completed stages, resumable state |

   Start with a reusable prompt. Promote it to a skill after one successful material-development pilot reveals which steps actually repeat.

A suitable initial instruction would be:

```text
Prepare a source-backed development plan for a new atomistic
model of bulk alpha-MnTe.

Use $spin-dynamics-development. Treat this as Class 4.
The initial proposed objective is low-temperature equilibrium
order and small-amplitude spin dynamics. Evaluate whether a
fixed-length classical model is appropriate for that objective.

Use a lead model developer, a literature researcher, and an
independent read-only verifier.

Compare published structure and exchange parameterizations.
Recommend the smallest coherent model that supports the
objective. Identify which additional interactions would be
required for altermagnetic magnon-splitting claims.

Create plan.md using the required skill template. Include exact
source-to-structure and source-to-bond mappings, parameter
conversions, effective-field derivations, implementation stages,
and independently checkable acceptance criteria.

Work autonomously through the authorized research and planning
steps. Maintain checkpoints and record unsuccessful searches.
Mark missing evidence explicitly.

Stop for review of the completed plan before implementation.
Do not invent missing coefficients or silently combine
incompatible parameterizations.
```

After approving that plan, the continuation instruction is much shorter:

```text
Implement the approved plan.md revision.

Proceed autonomously through its implementation and verification
stages. Require each stage to pass before beginning the next.
Have the independent verifier review each completed gate.

Repair implementation errors within the approved specification.
Return for review if the scientific specification must change.
Preserve checkpoints, commands, results, and unresolved risks.

Finish with a runnable example, reproducible validation results,
documented limitations, and updated project documentation.
Do not commit or push.
```

For MnTe, I would make the first milestone **a sourced bulk structure, verified interaction table, and stable magnetic reference state**. The next milestone would add dynamics and one specified literature benchmark. Switching, thermal behavior, and magnon splitting should each enter when the research objective requires them.

The MnTe sources above establish useful research directions; I have not extracted their full parameter tables or produced an implementation-ready specification.

Documentation: no update needed — this response proposes the expanded workflow; no files were changed.
