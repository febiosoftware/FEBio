# Fluid AMR with hanging nodes: status, bugs found, open issues

Branch `fluid-amr-linear-constraints`, based on `develop` at `be0e19541` (merge of PR #164, fluid shock capturing).
Date: 2027-01-02.

## Goal

Adaptive refinement (`hex_refine2d`) of shock waves in compressible-fluid problems, e.g. the stationary normal shock in a converging-diverging nozzle (`models/nozzle_amr.feb`). A new mesh-adaptor criterion, `"fluid dilatation gradient"`, flags the elements across the shock. `hex_refine2d` splits them and ties the resulting hanging nodes down with linear constraints.

Refinement itself worked from the start. Solving on the refined mesh did not: the solve returned NaN right away. Most of the causes were in the linear-constraint code, which had only ever been exercised by solid elements. Several bugs are fixed on this branch. Some issues remain open, and this AMR code's author is best placed to resolve them (sections C and D).

## A. What is on this branch

| File | Change |
|---|---|
| `FEBioFluid/FEFluidDilatationGradientCriterion.{h,cpp}` (new) | Mesh-adaptor criterion `"fluid dilatation gradient"`. The element value is the largest jump in element-averaged J = 1 + e between an element and its face neighbors. That is a discrete \|grad J\| times h, so it is large only where the mesh does not resolve J. Element averages are used because the nodal dilatation can carry a node-to-node (hourglass) oscillation that cancels in the averages; a nodal max-min version failed for that reason. Registered in `FEBioFluid/FEBioFluid.cpp`. |
| `FECore/FELinearConstraintManager.{h,cpp}` | (1) The element-local dof to global dof mapping is fixed (bug B1). (2) Chained constraints are flattened and cycles are reported (bug B4). (3) Elements with no constrained node are skipped early. |
| `FEBioFluid/FEFluidResidualVector.{h,cpp}` | `Assemble` now really overrides `FEGlobalVector::Assemble` (bug B2). |
| `FEBioMix/FEBiphasicSolver.cpp`, `FEBioMix/FEMultiphasicSolver.cpp` | Linear constraints are enforced again after the pressures and concentrations are updated (bug B3). |
| `FEAMR/FEHexRefine2D.cpp` | The node-matching tolerance is now relative to the size of the edge or face being split (bug B5). |
| `AMR_handoff/` | This file and the test models. This folder is for the hand-off only and should not be merged. |

## B. Bugs found in existing code (fixed on this branch)

**B1. `FELinearConstraintManager` assumed element-local dof k is global dof k.**
`AssembleStiffness` and `AssembleResidual` looked up the constraint table as `m_LCT(node, i % ndn)`. That holds for solids (x, y, z are global dofs 0..2), but not for:
- fluids, whose elements store wx, wy, wz, ef, i.e. global dofs 3..6 or so;
- biphasic elements, whose 4th slot is p, which is not global dof 3;
- surface loads with a partial dof list.

The wrong constraint was applied, or none was. The fix (`ElementDofMap`) finds each slot's global dof from the element's own equation numbers: an equation number identifies exactly one dof of a node. A parent dof has no equation number (-1), so it is identified from the same slot on the element's other nodes. No call-site or API changes were needed.

**B2. `FEFluidResidualVector::Assemble` was not an override.**
It was declared as `Assemble(en, elm, fe)`, while the base virtual is `Assemble(en, elm, fe, bool bdom = false)`. Fluid domains call `R.Assemble(...)` through a `FEGlobalVector&`, so the base version ran, and that version never calls the linear-constraint manager. As a result, for fluids the stiffness was transformed for the hanging nodes but the residual was not. Newton stalled (line-search steps down to 0.04, residual not decreasing). After the fix, `fl11` with one refinement converges in 3 iterations right after the refinement.

**B3. Biphasic and multiphasic solvers enforced the constraints before updating p and c.**
In `UpdateKinematics`, `LCM.Update()` was called before `UpdatePoro()` and `UpdateSolute()`, so hanging-node pressures lagged one iteration behind. This had no effect before B1 was fixed, because the p constraint was never actually applied. Once B1 was fixed it showed up as linear convergence. `LCM.Update()` is now called again after the updates.
- TestSuite `ar03` (biphasic + `hex_refine`) now needs 59 iterations instead of 96, and its answer changes (13.66 becomes 2.449). The old answer dropped the p constraint at hanging nodes. **The `ar03` gold standard will need updating.** I did not change it.

**B4. Chained constraints were unsupported, and failed silently.**
`FELinearConstraintManager::Activate()` returned `false` when a child dof is the parent of another constraint. It returned before resizing `m_up` and before activating the constraints, and both callers (`FEModel::Reactivate`, `FEAnalysis`) ignore the return value. The result was a NaN much later. `Activate()` now flattens the chains (`ResolveConstraints`) into per-constraint lists of free dofs, used in assembly, `BuildMatrixProfile`, `PrepStep` and `Update`:
- The stored constraints are not modified, so they stay valid when `hex_refine2d` removes one in the chain.
- Coefficients and offsets can have load curves (TestSuite `mi37`), so the lists store pointers to them and multiply them when used, never copies.
- A cycle gives the error `Linear constraints form a cycle: node 5 (dof 0) -> node 6 (dof 0) -> node 5`.

Test: `models/mi04_chain.feb` (mi04 with 5 -> 8 replaced by 5 -> 6 -> 8) gives displacements identical to mi04. `models/mi04_cycle.feb` gives the cycle error.

**B5. `hex_refine2d` matched new nodes to existing nodes with an absolute tolerance.**
`findNodeInMesh(mesh, r, tol = 1e-9)` compares a *squared* distance, so the matching distance is 3.2e-5 in model units. The nozzle is in metres with 1 mm elements; after 5 refinements the elements are 3.1e-5 m. An edge midpoint then matched one of the edge's own end nodes, which created a hanging node constrained to itself. The tolerance is now `(1e-6 * edge or face size)^2`.
- `FEHexRefine.cpp` still defines the function with an absolute `tol = 1e-12` (distance 1e-6). It is safer but has the same problem in small units, e.g. microns expressed in metres.
- The two files declare different default tolerances for the same function (1e-12 in the definition, 1e-9 in the `FEHexRefine2D.cpp` declaration).

## C. Open issues (not fixed)

**C1. New nodes get zero previous-step values.** This is the most important open issue for dynamic problems.
`UpdateNewNodes` (in `FEHexRefine2D`, and the same pattern in `FEHexRefine` and `FETetRefine`) interpolates the current nodal values (`node.set(j, v)`), but `m_val_p` stays 0. The step is then re-solved (`adaptor_re_solve`), and in a dynamic fluid run the new nodes' acceleration becomes a = a_p(1 - 1/gamma) + (v - 0)/(gamma dt), which is huge. The next time step starts with a residual around 1e13 and diverges.
- `models/fl11_hexrefine2d.feb` shows it: 3 iterations right after the refinement, then failure at the next step.
- It also makes runs depend on thread count and timing; the same input took 4, 6 or 75 iterations on different runs.
- Suggested fix: add `FENode::set_prev(int, double)` (`m_val_p` is private) and interpolate `m_val_p` in the same loops as `m_val_t`. The same applies to any other history the solver keeps per node.

**C2. Nozzle: NaN after the 8th refinement.**
With B1–B5 fixed, `models/nozzle_amr.feb` refines at every time step of step 2. Refinements 1–7 each converge in 3–6 iterations; refinement 7 leaves 8,037 elements. After the 8th refinement (9,948 elements, 814 hanging nodes, 44 elements rejected), the first iteration gives NaN.
- It is not a zero diagonal (`check_zero_diagonal` found none).
- No chained constraints occur at any stage.
- Candidates:
  - degenerate or inverted elements from repeated refinement next to rejected elements;
  - C1 (zero previous values) accumulating over refinements;
  - the frictionless-wall constraint (`FEConstraintFrictionlessWall`, surface `slip_wall`) seeing new or hanging nodes on its surface;
  - a data-mapping problem in `TransferMapData`.

**C3. `Activate()` results are ignored.**
`FEModel::Reactivate()` and `FEAnalysis::Activate()` ignore `FELinearConstraintManager::Activate()`'s return value. A constraint cycle is logged, but the run continues and fails later (a negative Jacobian in `mi04_cycle.feb`).

**C4. `RemoveLinearConstraint` problems.**
- It erases the pointer without deleting the constraint, which leaks memory.
- It calls `Deactivate()`, which sets the parent dof to `DOF_OPEN` even if a boundary condition fixed it. This relies on `Reactivate()` re-applying the BCs before the next solve.
- Between removal and the next `Activate()`, indices into `m_LinC` shift. The manager's resolved lists are rebuilt in `Activate()`, and `Update`/`PrepStep` bound-check against them.

**C5. Hanging nodes on boundaries with prescribed BCs.**
A hanging node on, e.g., the inlet surface gets both the prescribed BC and the linear constraint. `Reactivate()` activates BCs first and then the constraints, so `DOF_FIXED` from the constraint wins, and the BC value is overwritten by `LCM.Update()`. That is probably right for continuity, but the assembly's `assert(lm == -1)` for parent dofs assumes it, and asserts are off in Release.

**C6. `FindHangingNodes` constrains every dof.**
It creates one constraint per dof (`MAX_DOFS`) per hanging node, including inactive dofs: 8,954 constraints for 814 hanging nodes. This is harmless but costly.

**C7. Smaller items.**
- `hex_refine2d` throws `"Error in FEHexRefine2D!"` for element sets defined by explicit element lists (`UpdateElementSet` only rebuilds domain-based sets).
- A step-level `MeshAdaptor` in step 2 still logs "Applying mesh adaptors" during step 1.
- `FEFluidResidualVector::Assemble` divides by `en.size()` without a check.
- TestSuite `fl11` with AMR fails at steady state on a relative dilatation norm that is at round-off (7.8e-36 vs 5.1e-37 required). The test model sets `min_residual = 1e-20` to avoid it.

## D. Files involved in AMR for shock problems

- **Criterion:**
  - `FEBioFluid/FEFluidDilatationGradientCriterion.{h,cpp}`
  - `FEBioFluid/FEBioFluid.cpp` (registration)
  - `FECore/FEMeshAdaptorCriterion.{h,cpp}`
- **Refinement:**
  - `FEAMR/FEHexRefine2D.{h,cpp}` (used here)
  - `FEAMR/FEHexRefine.{h,cpp}` (3D; same tolerance and previous-value issues)
  - `FEAMR/FETetRefine.cpp`
  - `FEAMR/FERefineMesh.{h,cpp}` (topology, data mapping, `UpdateModel`)
  - `FECore/FEMeshTopo`, `FEElemElemList`
- **Hanging-node constraints:**
  - `FECore/FELinearConstraintManager.{h,cpp}`
  - `FECore/FELinearConstraint.{h,cpp}`
  - `FECore/FELinearSystem.cpp`, `FEBioMech/FESolidLinearSystem.cpp` (stiffness assembly calls)
  - `FEBioFluid/FEFluidResidualVector.{h,cpp}`, `FEBioMech/FEResidualVector.{h,cpp}` (residual assembly calls)
- **Nodal data:** `FECore/FENode.{h,cpp}` (`m_val_t`, `m_val_p`, `UpdateValues`; a `set_prev` setter is needed for C1).
- **Model life cycle:**
  - `FECore/FEAnalysis.cpp` (adaptor loop, `adaptor_re_solve`, `InitSolver`)
  - `FECore/FEModel.cpp` (`Reactivate`)
- **Fluid solver:** `FEBioFluid/FEFluidSolver.cpp`:
  - `UpdateKinematics`, where the accelerations come from current and previous values;
  - `PrepStep`;
  - re-initialization after remeshing.
- **Shock physics (already on `develop` via PR #164):**
  - `FEBioFluid/FENewtonianFluid.{h,cpp}` (artificial bulk viscosity Cq/Cl)
  - `FEViscosity`, `FEViscConst`, `FEViscBarus`, `FEVisclnJ`
  - `FEBioFluid/FEFluidNaturalFlux.{h,cpp}`
  - `FEBioFluid/FEBioFluidPlot.{h,cpp}` (Mach number, bulk viscosity plots)
- **Constraints in the nozzle model:** `FEBioFluid/FEConstraintFrictionlessWall.{h,cpp}`.

## E. Tests

**Test models** (in `AMR_handoff/models/`; each file's header comment says what it tests):
- `nozzle_amr.feb`: the shock nozzle.
  - Step 1 develops the flow: 900 steps of 1e-5 s, a few minutes on 24 threads.
  - Step 2 adapts at every step.
- `fl11_hexrefine2d.feb`: small dynamic fluid case with one refinement.
- `mi04_chain.feb`, `mi04_cycle.feb`: chained and cyclic constraints.

**TestSuite results** against the local baseline `baseline-d60255bd2.json`:
- All cases pass in the fluid, fluid solutes, FSI, biphasic FSI, CFD material, biphasic, biphasic solute, multiphasic and triphasic categories.
- In AMR and miscellaneous, the only change caused by this branch is `ar03` (B3).
- `ar04`, `ar05`, `mi48` and `mi49` differ from the baseline identically at `develop` HEAD, so that is baseline drift, not this branch.

**Build note:** if `febio4` fails to load with `symbol not found ... __ZTI11FEViscosity`, the CMake-generated project predates PR #164. Rerun `cmake .` in the build folder.

## F. Resuming this work

- The branch holds all the code. This file lists what is done and what is open.
- To reproduce:
  1. Build `febio4` from this branch.
  2. Run `febio4 -i models/nozzle_amr.feb` (or the smaller models).
  3. In the log, look for `Hanging nodes`, `Chained linear constraints resolved`, and the per-step iteration counts.
- Natural next steps:
  1. C1 (previous values at new nodes), then rerun `fl11_hexrefine2d.feb` to completion.
  2. C2 (NaN at the 8th nozzle refinement): check the refined elements' Jacobians, the frictionless-wall surface, and the mapped data.
  3. C3 (make constraint activation failures stop the run).
