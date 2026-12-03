# Kugelblitz Simulation: Knobs → Geometric Algebra

## Current Empirical Knobs

| Parameter | Value | Use | Geometric Replacement |
|---|---|---|---|
| `node_cap` | 100.0 | BH threshold | C_cap = 1/t_P (Planck rate) |
| `aim_offset_bcc` | 0.65 | Impact parameter | BCC diagonal spacing |
| `Gaussian width` | 0.85 | Beam overlap | √3/2 ≈ 0.866 (BCC cell) |
| `mass_equiv` | W/10 | Mass conversion | W (c=1 natural units) |

---

## Geometric Origins

### 1. Black Hole Threshold

**Knob:** `node_cap = 100.0`

**Geometric:** C_cap = 1/t_P = 1.85×10^43 Hz

- Time resolution: Planck time (t_P = 5.4×10^-44 s)
- Max throughput: 1 tick per Planck time
- Black hole: W ≥ C_cap (complete deadlock)

**Code:**
```python
node_cap = 1.0  # In Planck units (1 tick/t_P)
```

### 2. Impact Parameter (Aim Offset)

**Knob:** `aim_offset_bcc = 0.65`

**Geometric:** BCC 8-diagonal geometry

- BCC cell: 8 diagonal directions
- Tangential offset: Δθ = 2π/8 = π/4
- Impact parameter: b = R × sin(π/8) ≈ 0.383R

For R = 12: b ≈ 4.6 (not 0.65!)

**Issue:** Current value doesn't match BCC geometry.

### 3. Gaussian Beam Width

**Knob:** `0.85`

**Geometric:** BCC cell radius

- BCC cell: √3/2 ≈ 0.866
- Overlap factor: exp(-0.5 × (b/σ)²)

**Code:**
```python
sigma = math.sqrt(3) / 2  # = 0.866 (BCC cell radius)
```

### 4. Mass Conversion

**Knob:** `mass_equiv = W / 10`

**Geometric:** E = mc² (c=1 in Planck units)

- Mass-energy: M = E/c² = E (c=1)
- Workload is energy: W = E
- Mass: M = W

**Code:**
```python
mass_equiv = central_workload  # c=1 natural units
```

---

## Corrected Formulas

### Kerr Spin Parameter

**Current:** `a* = |L| / (W/10)²`

**Correct:** `a* = |L| / M² = |L| / W²` (c=G=1)

**Issue:** Dividing by 10 makes a* artificially small.

### Frame Dragging

**Current:** `ω = 2L/r³`

**Correct:** `ω = 2L/r³` (Lense-Thirring, correct!)

---

## What's Missing

1. **Physical units:** No conversion from BCC grid units to SI
2. **Scale factors:** No relation to actual stellar masses
3. **Time evolution:** Static snapshot, no dynamics

---

## Recommended Cleanup

```python
class BCCKugelblitzSpinSim:
    def __init__(self, node_cap: float = 1.0, ring_radius: float = 12.0):
        """
        Kugelblitz black hole simulation.
        
        Geometric interpretation:
        - node_cap = 1: Planck rate (1 tick/t_P)
        - ring_radius = 12: 12 BCC diagonal units
        - aim_offset = √3/2: BCC cell geometry
        - mass_equiv = W: E=mc² (c=1)
        """
        self.node_cap = node_cap
        self.ring_radius = ring_radius
        self.cell_radius = math.sqrt(3) / 2  # BCC cell geometry
```

**Key changes:**
- Remove `/10` from mass conversion
- Change `aim_offset_bcc` to `math.sqrt(3)/2`
- Change `0.85` to `math.sqrt(3)/2`
- Document geometric origins in comments

---

## Validation Needed

After cleanup, check:

1. Does BH threshold still work at W = 100?
2. Does Kerr spin make physical sense?
3. Does frame dragging match GR predictions?

**Note:** The current empirical values might give correct numerical results even if the geometric interpretation needs adjustment. The formulas (Kerr, Lense-Thirring) are correct.
