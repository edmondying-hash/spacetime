# Spacetime Network: 3D BCC Lattice Simulations

**Status:** The fundamental substrate is 3D BCC geometry. Time emerges from redraw() ticks, not a lattice direction.

## Key Results (Dec 2025)

| Sector | Prediction | Theory | Error |
|---|---|---|---|
| **Glueball mass** | 1505 MeV | 1501.5 MeV (√7×) | **0.2%** |
| **Baryon spectrum** | 8 baryons | 3.6% mean deviation | < 14% |
| **String tension** | 684 MeV | 684 MeV (BCC L=40) | 0% |

## Deep Structure

The gauge physics is governed by **Pell's equation x² - 7y² = 1**:
- Fundamental solution **(8, 3)** gives BCC geometry (8-diagonal links, 3D space)
- Successive solutions approximate **√7**, the gauge renormalization factor
- **Fano plane** (7 points + 7 lines) underlies SU(2)/SU(3) unification via PSL(2,7) ≅ PSL(3,2)

## Installation

```bash
# Create virtual environment
python3 -m venv venv
source venv/bin/activate

# Install dependencies
pip install -r requirements.txt

# Run all benchmarks
python run_all_benchmarks.py
```

## Prerequisites

- Python 3.10+
- Required: `numpy`, `scipy`
- Optional: `matplotlib`, `numba` (for performance)

## Running Individual Tests

```bash
# Gauge sector
cd bcc && python3 bcc_pell7_connection_test.py
cd bcc && python3 bcc_gauge_matter_unification_test.py

# Gravity sector
cd gr && python3 bcc_congestion_queueing.py

# Baryon spectrum
cd bcc && python3 bcc_j32_correction.py
```

## Documentation

- `THEORY.md`: Full axioms, derivation roadmap, and open questions
- `THEORY.pdf`: Printable PDF version
- `PREREGISTRATION.md`: Preregistered protocol for all targets

## Repository Structure

```
spacetime/
├── bcc/           # BCC lattice simulations (gauge, baryons, F1 dynamics)
├── gr/            # Gravity simulations (congestion, kugelblitz)
├── huygens/       # Wave propagation (Huygens principle)
├── glueball/      # Glueball analysis tools
├── run_all_benchmarks.py   # Full test suite
├── THEORY.md      # Theoretical framework
└── requirements.txt
```

## Citation

For the theoretical framework and derivation roadmap, see `THEORY.md`.

---

**All simulations are zero-knob predictions** — every number is either derived from axioms, measured by the network, or explicitly declared as an input.
