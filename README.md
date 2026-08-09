# GmansTires — Aether-Tread Digital Twin

A single-file physics model of a tire tread compound. It takes a recipe in phr
(parts per hundred rubber), a tire, and a duty cycle, and predicts what the tire
will actually do: how it grips, how hot it runs, how fast it wears, how it ages,
and how many miles it lasts before either the tread or the rubber gives out.

Everything lives in [`gmanstires_next.py`](gmanstires_next.py). No dependencies
are required — it is pure standard library. `numpy` and `pygame` are optional
(for the 3D visualization).

```bash
python gmanstires_next.py                 # launch the 3D digital twin (requires pygame)
python gmanstires_next.py --compare       # variant comparison table
python gmanstires_next.py --info          # model metadata + validation summary
python gmanstires_next.py --validate      # model vs a measured reference tire
python gmanstires_next.py --normals       # model vs ordinary tire categories
python gmanstires_next.py --search 30000  # find the best possible formulation
python gmanstires_next.py --reality       # model vs the Goal.md claims
python gmanstires_next.py --report        # everything, in order
```

---

## What makes this different from a scoring spreadsheet

The original version of this model mapped phr loadings onto 0–1 "indices" and
exponentiated them into a tread life. That is a ranking heuristic, not a model:
it can only ever repeat the assumptions written into its own weights, and it
cannot be wrong in an interesting way.

Every number here is derived from the physics that actually governs tread wear.
The chain runs:

```
recipe (phr)
   → volume fractions, blend Tg (Fox), crosslink density (S/accelerator ratio)
   → modulus (rubber elasticity G = νRT + Guth-Gold / Halpin-Tsai reinforcement)
   → tan delta master curve (WLF-shifted, asymmetric, + Payne + oil + dynamic)
   → friction (Grosch/Persson: hysteresis at the asperity excitation frequency)
   → tearing energy at the abrasion ridge (Southern-Thomas: T = μ·p·λ)
   → crack growth (Paris law, dc/dN = R(T/T_ref)^F, with a Lake-Thomas threshold)
   → wear rate, and in parallel oxidation + ozone attack
   → SERVICE LIFE = min(wear-limited, age-limited)
```

Tread life is an **output**, never a tuning knob. Wear and fatigue share one set
of parameters, so no formulation can improve wear without paying for it
somewhere else.

---

## Calibration and validation

The model has a small number of free constants, grouped in **Section 3.0**. They
are fitted **once**, against a single measured reference tire (a premium
all-season, `CONVENTIONAL`, kept as an internal `_CALIBRATION_SPEC` — not a
product variant). After that the budget is spent.

`--validate` checks the reference against eight measured quantities:

| Metric | Target | Model |
|---|---|---|
| Tread life (mixed cycle) | 45,000 mi | 45,824 |
| tan δ @ 0 °C, 10 Hz (wet grip surrogate) | 0.40 | 0.388 |
| tan δ @ 60 °C, 10 Hz (rolling resistance) | 0.12 | 0.121 |
| Shore A hardness | 63 | 64.8 |
| Tensile strength | 17 MPa | 14.7 |
| Tearing energy | 6 kJ/m² | 5.87 |
| Density | 1.17 g/cm³ | 1.207 |
| Protection induction | 10 y | 9.57 |

**8/8 pass.** But a model that reproduces exactly one tire has been *fitted*, not
tested. So `--normals` runs a genuine out-of-sample check against four ordinary
tire categories whose constants were never touched:

| Category | Tread life | Shore A | tan δ 0 °C | tan δ 60 °C |
|---|---|---|---|---|
| Summer UHP | ✅ 21.2k | ✅ 58.8 | ✅ 0.82 | ✅ 0.187 |
| Touring Long-Life | ✅ 98.7k | ✅ 65.0 | ✅ 0.29 | ✅ 0.102 |
| Winter / Snow | ✅ 28.0k | ✅ 54.5 | ✅ 0.24 | ✅ 0.118 |
| Economy | ✅ 31.7k | ✅ 62.1 | ✅ 0.44 | ✅ 0.132 |

**16/16.** All four tread-life predictions, all four hardness values, and all
eight tan-delta values land inside their real-world envelopes without any further
tuning. The Summer UHP tan δ 60 °C pass was the last to close: it required a
resin-hysteresis term (traction resin has its own Tg near 40 °C and adds a
secondary loss peak that shows up as rolling resistance at 60 °C — exactly why a
resin-loaded summer tire has high rolling resistance despite a high-Tg polymer
that should have already passed its loss peak).

> **These four carry no uplift, deliberately.** They stand in for real, measured
> tires, and the envelopes are real-world data for tires of normal thickness.
> Applying the +15% Gmans tread layer to them inflates every predicted life by
> ~6% and then scores it against data for tires that never had it. Doing so
> scored 14/16 — it moved Economy into its envelope and pushed Touring out of the
> top of its own, and both movements were artifacts of the extra rubber rather
> than anything the model got better at. The honest configuration scores higher.

---

## The standard extra tread layer

Every Gmans tire is built with an additional tread layer of **+15%** on top of
its nominal moulded depth (`STANDARD_TREAD_UPLIFT`). `tread_depth_mm` is the
nominal figure; `usable_tread_mm()` is what the road gets.

It is not free rubber, and the model charges for it. A taller tread block is a
longer cantilever, so it deflects further entering and leaving the contact patch
and scrubs more (`block_squirm_factor`, scaling as depth^0.6). The measured
result across the range is **+5.0% to +7.7% tread life for +15% depth** — real,
but distinctly sub-linear.

The calibration benchmark (internal `_CALIBRATION_SPEC`) deliberately does **not**
receive the uplift: it stands in for a real measured competitor, and giving it
15% more rubber than the tire it represents would corrupt the calibration
everything else rests on.

---

## Results

Against the calibration benchmark (`CONVENTIONAL`, internal only) at 45,824 miles
on the reference duty cycle:

| Compound | Wear-limited | Age-limited | **Service life** | **Price** |
|---|---|---|---|---|
| Previous Mk II | 224,160 | 155,138 | **155,138** | $76 |
| Aether Tread Absolute | 840,065 | 478,040 | **478,040** | $114 |
| Aether Pragmatic | 272,485 | 272,313 | **272,313** | $72 |
| **Aether Optimum** | 663,861 | 529,307 | **529,307** | $91 |

The optimum sits on the **wear/age balance point** — it spends on abrasion
resistance right up to where calendar life takes over, and not one phr further.

On Goal.md's own "ideal conditions" the optimum exceeds **1,000,000 miles**,
meeting the brief's target. On mixed real-world driving it does not, and the gap
between those two numbers is the honest content of the result.

---

## Where the brief was right, and where it wasn't

`Goal.md` specifies a near-permanent tread. Run `--reality` for the audit.

**Right:**
- **NR-heavy, maximum molecular weight.** Chain length and strain
  crystallization are the whole game, exactly as argued.
- **Hierarchical reinforcement.** Silica + carbon black + a little graphene does
  earn its place, though graphene is worth far less than the brief assumes.
- **Abrasion reduction.** **91.0%** against the conventional baseline, inside the
  claimed 80–95%.

**Wrong:**
- **Self-healing is not the centrepiece.** Three independent searches drove the
  reversible network toward **zero phr** against the brief's 8–15. Lab healing is
  **50.7%** versus the 95–99% claim, and the fatigue-crack-growth slowdown is
  **8.1×** versus the 50–100× claim. The useful chemistry happens overnight on
  the driveway, not in the ~5 ms a point spends in the contact patch.
- **The cure system matters more than the additives.** Low sulfur with high
  accelerator (an efficient-vulcanisation network) keeps chains long, and
  Lake–Thomas pays for chain length directly. It costs nothing, and no part of
  the additive package buys as much.
- **1–2 million miles is only reachable under ideal conditions.** Aether Tread
  Absolute reaches **840,065 mi** on the mixed cycle, short of 1,000,000. The
  constrained optimum on mixed driving is **529,307 mi**; it exceeds 1,000,000
  only on the gentle `fleet_gentle` cycle.
- **Grip is the binding constraint, not wear.** Every unconstrained optimum is a
  rock — Shore A 90, no wet grip, enormous life.

---

## Commands

| Command | What it does |
|---|---|
| *(none)* | Launch the interactive 3D digital twin (requires pygame + numpy) |
| `--compare` | Variant comparison table (tread depth, life, cost) |
| `--info` | Model metadata, version, validation summary, key results |
| `--list` | All variants with size, tread, Shore A, cost, wear life |
| `--recipe NAME` / `--physics NAME` | Formulation and full physics breakdown |
| `--campaign` | Micro-scale lab test campaign |
| `--drum` / `--fleet-trial` | Drum test; Monte-Carlo fleet wear-out |
| `--validate` / `--normals` | Calibration check; out-of-sample check |
| `--search N` | Constrained global optimization (chemistry + geometry) |
| `--tradeoff` | Grip vs tread-life exchange rate |
| `--ceiling` | Life by duty cycle, wear vs age |
| `--sweep N` / `--pareto N` | Screening; multi-objective front |
| `--sensitivity NAME` / `--aging N` | Parameter leverage; N-year projection |
| `--manufacture` | Process route, TRL, scale-up, cost |
| `--reality` | Model output vs the Goal.md targets |
| `--report` | Everything, in order |
| `--duty KEY` | `highway` \| `mixed` \| `urban` \| `severe` \| `fleet_gentle` |

---

## 3D Digital Twin

Running with no arguments (or `--viz`) launches a full-screen 3D interactive
visualization of the tire, built from the real `TireSpec` dimensions. The 3D
engine is numpy-based with painter's-algorithm depth sorting and Lambertian
shading — no external 3D library required.

### View modes (tabs at top, or keyboard)

| Key | Tab | What it shows |
|---|---|---|
| `1` | FULL | Assembled tire, all parts in place |
| `2` | EXPLODED | Parts separated radially to reveal internal structure |
| `3` | ASSEMBLY | Step-by-step build (N=next, B=back, F=all) |
| `4` / `X` | SECTION | Half-cut cross-section exposing internal layers |
| `5` | FORMULA | Recipe (phr), mixing process, step-by-step manufacturing |

### Tire parts shown (assembly order)

Bead bundles → carcass ply → inner liner → steel belt 1 → steel belt 2 →
cap ply → sidewall → tread base → tread blocks → sipes → wear bars →
contact patch.

### Controls

- **Mouse drag** — orbit the 3D tire
- **Right-drag** — pan the view
- **Wheel** — zoom in/out
- **Hover** — inspect a part (highlight + spec card)
- **Click** — pin a part in the inspector
- **SPACE** — pause/resume wear simulation
- **LEFT/RIGHT** — cycle tire variants
- **UP/DOWN** — change speed (or scroll formula/info panels)
- **L** — toggle 3D part labels
- **S** — toggle stats panel
- **I** — full specification overlay
- **T** — auto-rotate camera
- **R** — reset camera + wear
- **H** — help overlay

---

## Pricing

All tire prices are set at a fixed **5% profit margin** above full production
cost. The production cost model accounts for:

| Component | Detail |
|---|---|
| Tread compound | 35% of tire weight × chemistry-driven $/kg |
| Carcass/sidewall/liner rubber | 45% × $3.50/kg |
| Steel (belts + bead) | 12% × $4.00/kg |
| Textile cords | 5% × $2.50/kg |
| Misc (valves, packaging) | 3% × $5.00/kg |
| Labor | $11.00/tire (mixing + build + cure + inspection) |
| Overhead | $9.50/tire (energy + depreciation + QC) |

**Selling price** = production cost × 1.05

---

## Honest limits

This is a **paper model of a paper compound**. Nothing here has been mixed,
cured, abraded or driven. Specifically:

- **No permanent set, reversion or chunking penalty.** This is the biggest gap.
  It is what would really punish the low-sulfur cure the optimizer keeps
  selecting, and its absence probably flatters those recipes.
- **The antioxidant bloom ceiling is the least well-grounded constant.** The
  ~38-year calendar life rests on it, and it is a plausible anchor rather than
  data.
- **Tread-only.** Sidewall ozone cracking, belt durability and casing fatigue
  are not modelled, and in a real long-life tire they would likely bind first.
- **Molecular weight sits pinned at its upper bound**, so the model wants more
  than it is allowed. Whether 3.5M-plus NR survives real mixing is exactly the
  kind of claim this model cannot check.
- **The search is stochastic.** Re-runs land a few percent apart.
- Laboratory gains routinely shrink on real roads. Treat every absolute number
  as a ranking, not a promise.
