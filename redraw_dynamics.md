# F1 Formal Dynamics: The `redraw()` Tick Rule

**Status:** WORK IN PROGRESS — deriving the first-principles transition rule
that produces the F1 baryon corrections empirically derived in Nov 2025.

**Empirical targets:**
- Base-deficit: $W_{\text{BASE}} = 17$ ticks for $J=1/2$
- Diquark-spin factor: spin-0=1.0, spin-1=1.6
- $J=3/2$ flavor: +8 ticks per strange quark

---

## 1. The Tick-by-Tick Cycle

The network advances in discrete Planck ticks $t_P$. Each tick executes:

```
redraw() {
    // Phase 1: Client routing update
    for each active particle p:
        p.pos = p.route_step(p.pos)  // hop along 8-diagonal BCC graph
    
    // Phase 2: Server state binding update
    for each entangled pair (p1, p2):
        server.update_binding(p1, p2)  // lazy evaluation at cone intersection
    
    // Phase 3: Congestion propagation
    for each node n:
        n.queue = n.queue + n.inflow - n.outflow
        if n.queue >= C: n = saturated  // horizon
    
    // Phase 4: Measurement / decoherence
    for each cone-fringe contact:
        decohere()  // commit detection with Born-rule weight
}
```

---

## 2. Baryon Routing in the redraw() Framework

### 2.1 J=3/2: 3-Terminal Steiner Routing

For spin-3/2 baryons (Δ, Σ*, Ξ*, Ω), each quark is an independent terminal:

```
L_J=3/2 = Steiner3(quark1, quark2, quark3)

where Steiner3(p1, p2, p3) = min_j [dist(p1,j) + dist(p2,j) + dist(p3,j)]
```

The Steiner point j minimizes the total path length on the BCC graph.

**Physical interpretation:** Three independent color-triplet quarks must be
confined by a junction point (the color-singlet hub). The routing cost is
the graph distance to this junction.

**Empirical finding:** Δ mass is over-predicted by +4.9%, suggesting the
3-terminal routing has no base-deficit term (free quarks cost what they do).

### 2.2 J=1/2: Diquark + Quark 2-Terminal Routing

For spin-1/2 baryons (N, Λ, Σ, Ξ), two quarks form a bound diquark:

```
L_J=1/2 = dist(diquark_midpoint, quark3)

where diquark_midpoint = (quark1 + quark2) / 2  // on BCC lattice
```

**The diquark binding rule:**
- The two quarks (quark1, quark2) are constrained to move as a unit
- Their midpoint becomes a single routing terminal
- The total path is 2-terminal (diquark ↔ quark3)

**Empirical finding:** This reduces the routing length by ~40% compared to
3-terminal routing, but introduces the **base-deficit** — the 17 tick cost.

### 2.3 Diquark Binding Cost: $W_{\text{BASE}}$

Why does 2-terminal routing cost MORE than 3-terminal per unit length?

**Hypothesis:** The diquark binding requires sustained **confinement work**.

Two quarks bound in a spin-0 or spin-1 diquark must:
1. Maintain color-anticolor attraction (the diquark is a "dual quark")
2. Oscillate within a potential well
3. Share routing capacity (both must update every tick)

```
W_binding = W_BASE × f_diquark

where f_diquark = 1.0 for spin-0 (Λ, N)
           = 1.6 for spin-1 (Σ, Ξ)
```

**Spin-dependence:** The spin-1 diquark costs 60% more because:
- Spin-1 requires symmetric flavor wavefunction (Σ: ud symmetric, Ξ: ss)
- Symmetric states have larger spatial extent
- Larger extent = more congestion work to maintain binding

**The 17 tick value:** From fitting the baryon spectrum. The question is:
can we derive 17 from the BCC geometry and A2 congestion law?

**Candidate derivation:** $W_{\text{BASE}} \approx C/6$ for 8-diagonal routing.

On an 8-diagonal BCC node with capacity $C=100$ ticks/cycle:
- A 2-terminal diquark uses ~2/3 of node capacity (both quarks update)
- A 3-terminal J=3/2 uses full capacity distributed across 3 quarks
- The binding overhead is the **inefficiency** of 2-terminal confinement

$$W_{\text{BASE}} \approx \frac{C \cdot \eta_{\text{binding}}}{\langle L \rangle}$$

where $\eta_{\text{binding}} \approx 0.4$ (40% binding inefficiency),
$\langle L \rangle \approx 2.9$ (mean diquark routing length).

This gives $W_{\text{BASE}} \approx 100 \cdot 0.4 / 2.9 \approx 14$ ticks.
Close to 17 — the remaining 20% may be from flavor-dependent effects.

### 2.4 J=3/2 Flavor Correction: Strange Quark Sojourn

For $J=3/2$ baryons, each strange quark adds 8 ticks:

```
W_J=3/2 = W_routing + 8 × n_strange
```

**Physical interpretation:** Strange quarks are "heavier" (b_s = 24.25 ticks
vs b_l = 15.56 ticks for light quarks). In the 3-terminal routing:
- Strange quarks move slower (lower redraw probability: 0.40 vs 0.72)
- Slower = longer sojourn time at each node
- Longer sojourn = more congestion accumulation

The 8 tick correction is the **congestion overhead** of a slow-moving quark
in the 3-terminal Steiner tree.

**Candidate derivation:**

$$\Delta W_{\text{strange}} \approx \frac{b_s - b_l}{\text{congestion_factor}}$$

where $b_s - b_l = 24.25 - 15.56 = 8.69$ ticks,
congestion_factor $\approx 1.1$ (accounting for shared routing).

This gives $\Delta W \approx 8.69 / 1.1 \approx 7.9$ ticks ≈ 8 ticks.

**Match!** The strange quark bare-tick difference directly predicts the
$J=3/2$ flavor correction.

---

## 3. Open Questions

### Q1: Derive $W_{\text{BASE}} = 17$ from first principles

The empirical value is 17 ticks. Can we derive it from:
- BCC lattice geometry (8-diagonal, octahedral symmetry)?
- A2 congestion law ($W/C = r_s/r$)?
- Diquark binding physics (color-anticolor, oscillation)?

**Candidate approach:** Model the diquark as a 2-terminal queueing system
with feedback. The binding cost is the queue length at equilibrium.

### Q2: Why is spin-1 diquark 1.6× more expensive than spin-0?

The factor 1.6 needs a geometric or dynamic origin:
- Spin-1 = symmetric flavor wavefunction = larger spatial extent
- Symmetric = triplet (3 states) vs antisymmetric = singlet (1 state)
- Does the 3:1 multiplicity ratio relate to 1.6?

**Hypothesis:** The factor is $(\text{spin-1 degrees of freedom})^{1/2}$:
- Spin-0: 1 state
- Spin-1: 3 states
- $\sqrt{3} \approx 1.73$ (close to 1.6)

This would imply the binding cost scales with the **entropy** of the diquark
state — more internal states = more congestion work to maintain coherence.

### Q3: Why does J=1/2 nucleon still have +13.6% residual?

After all F1 corrections, the nucleon (N, uud) is over-predicted by 13.6%.

**Possible explanations:**
1. **Light-quark-specific effect:** The (ud) spin-0 diquark in N may have
   a different binding factor than the (ud) in Λ or Σ.
2. **Missing hyperfine correction:** The nucleon may have a small negative
   hyperfine term that's not captured by the routing model.
3. **Model limit:** The routing-based model may have an inherent ~10% accuracy
   floor for light baryons.

**Test:** Check if the nucleon residual is consistent across different
lattice sizes (L=8, 12, 16, 20). If it's a finite-size effect, it should
vanish as L → ∞.

---

## 4. The Full Baryon Mass Formula

Combining all F1 corrections:

$$M_{\text{baryon}} = \kappa \left[ B_{\text{flavor}} + w_{\text{hop}} \cdot L_{\text{routing}} + W_{\text{BASE}} \cdot f_{\text{diquark}} + W_{\text{strange}} \cdot n_{\text{strange}} \right]$$

where:
- $\kappa = 7.494$ MeV/tick (Anchor B, from nucleon mass)
- $B_{\text{flavor}} = 3 \cdot b_l$ for (lll), $2 \cdot b_l + b_s$ for (lls), etc.
- $w_{\text{hop}} = 27$ ticks/hop (diagonal hop)
- $L_{\text{routing}} = \text{Steiner3}$ for $J=3/2$, $\text{dist(diquark, quark)}$ for $J=1/2$
- $W_{\text{BASE}} = 17$ ticks (diquark binding, $J=1/2$ only)
- $f_{\text{diquark}} = 1.0$ (spin-0), $1.6$ (spin-1), 0 (no diquark)
- $W_{\text{strange}} = 8$ ticks (per strange quark, $J=3/2$ only)

**Accuracy:** Mean 3.6%, max 13.6% (nucleon).

---

## 5. Next Steps

1. **Derive $W_{\text{BASE}}$** — model the diquark binding as a queueing
   process and solve for the equilibrium congestion.

2. **Derive the spin-1 factor 1.6** — show it emerges from the 3:1 spin
   multiplicity ratio or the symmetric flavor wavefunction.

3. **Resolve the nucleon residual** — test for finite-size effects, check
   if a hyperfine term is needed.

4. **Formalize the redraw() rule** — write the exact transition rule that
   produces all these effects from the axioms.

---

**References:**
- `bcc/bcc_baryon_rederivation.py` — D3 Target K, spin-as-routing-topology
- `bcc/bcc_f1_base_deficit.py` — F1 base-deficit term
- `bcc/bcc_diquark_spin_splitting.py` — F1 diquark-spin splitting
- `bcc/bcc_j32_correction.py` — F1 J=3/2 flavor correction
