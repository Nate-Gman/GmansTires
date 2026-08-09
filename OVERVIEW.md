# Aether-Tread — Technical Overview

A walk through what the model computes, why each step is there, and what the
results mean. [`README.md`](README.md) is the quick start; this is the reasoning.

---

## 1. The problem, stated honestly

`Goal.md` asks for a tread that lasts 1–2 million miles. The instinct is to treat
that as a materials problem — find a tougher rubber. It isn't, and the model's
main contribution is showing why.

Friction and wear are the **same physical quantity seen twice**. A tire grips
because the tread deforms into road asperities and dissipates energy; that same
dissipated energy, delivered at the tip of an abrasion ridge, is what tears the
rubber off. In the model this is a single line:

```
T = μ · p · λ        (tearing energy at the abrasion ridge)
```

Every mechanism that raises grip raises `T`. Crack growth then goes as `T^F` with
`F` between 2 and 4. So a compound cannot escape the trade by being cleverer — it
can only move along it. That is why every unconstrained optimization run returns
a rock: Shore A 90, no wet grip, enormous life, useless tire.

---

## 2. The physics chain

### 2.1 Composition → structure

- **Volume fractions, not phr.** Reinforcement theory is written in volume
  fraction. 45 phr of silica (ρ 2.0) and 45 phr of carbon black (ρ 1.8) are not
  the same amount of filler.
- **Blend Tg** by the Fox equation, corrected for epoxidation (+0.9 °C per mol%),
  traction resin (saturating, ~+22 °C asymptote) and process oil (−0.65 °C/phr).
- **Crosslink density** from the sulfur/**accelerator ratio**, not sulfur alone.
  That ratio also sets the sulfidic rank: low S/Acc gives short, stable
  monosulfidic links; high S/Acc gives weak polysulfidic ones.
- **Trapped entanglements** carry load exactly like crosslinks — but only while
  trapped, and mixing chops the chains that trap them. This is the term the
  "preserve maximum chain length" strategy is aimed at.

### 2.2 Structure → mechanical properties

- **Modulus**: `G = ν·R·T` (rubber elasticity — note rubber gets *stiffer* when
  hot, because its elasticity is entropic), amplified by Guth-Gold for spherical
  fillers and randomly-oriented Halpin-Tsai for platelets.
- **Two moduli, deliberately.** Small-strain dynamic modulus drives hysteresis
  and heat; the Payne-softened large-strain modulus drives hardness, contact
  patch and block squirm. Using one for both is the fastest way to be wrong by
  a factor of two.
- **Strength** by Lake-Thomas: `T0 = (3/8)·N_s·n·U`. Intrinsic tearing energy
  scales with **network chain length**, so raising crosslink density raises
  modulus and cuts hysteresis but *shortens* the chains. You cannot have both.

### 2.3 The tan-delta master curve

One asymmetric log-normal peak positioned by WLF, plus four additive terms:

| Term | What it is | Where it bites |
|---|---|---|
| Polymer | Glass transition relaxation | Wet grip at 0 °C, fuel at 60 °C |
| Payne | Filler network breaking/reforming | Hysteresis you pay for and get no grip from |
| Oil | Free process oil dissipating | Rises with temperature |
| Resin | Traction resin's own Tg (~40 °C) | Secondary loss peak at 60 °C — rolling resistance |
| Dynamic | Reversible bonds cycling | The softening penalty of self-healing |

The asymmetry matters. A symmetric Gaussian puts tan δ at 0 °C an order of
magnitude too low and makes every wet-grip comparison meaningless.

### 2.4 Wear

Southern-Thomas: **abrasion IS fatigue crack growth** at the abrasion-pattern
ridge. Depth removed per metre of sliding is `(dc/dN) / λ` — a ratio of two
lengths. Because wear and fatigue share one parameter set, a formulation cannot
improve one without paying in the other.

Three inputs are easy to get catastrophically wrong here, and all three were
wrong in earlier drafts:

| Mistake | Consequence |
|---|---|
| Vehicle speed instead of **sliding** speed | μ = 1.6, which no tire produces |
| Inflation pressure as **contact** pressure | Under-predicts T at every asperity |
| Asperity radius instead of **pattern wavelength** | Two orders of magnitude in life |

### 2.5 Aging — two clocks

- **Oxidation** (bulk): antioxidant depletes first, then chain scission
  embrittles the tread.
- **Ozone** (surface): attacks double bonds directly, needs no mechanical
  energy, and does not care whether the car is driven.

Both scale with backbone unsaturation, which is where natural rubber's fatigue
advantage gets its bill.

**The subtlety that matters:** an ozone crack in a *tread* races against
abrasion. The crack grows down while the surface is worn away beneath it. If the
tread renews faster, the crack never accumulates — which is precisely why ozone
cracking is a **sidewall** failure in the real world. Treads outrun it.

That stops being true only when the tread wears slowly enough to lose the race,
which is exactly the regime a near-permanent compound creates. **The design's own
success is what exposes it to ozone.**

---

## 3. Calibration discipline

Free constants are grouped in one block (Section 3.0) and fitted **once**,
against a single measured reference tire (kept as an internal `_CALIBRATION_SPEC`,
not a product variant). Two rules keep this honest:

1. **The reference tire gets no special treatment.** It carries no +15% tread
   uplift, because it stands in for a real measured competitor. It is not listed
   in `VARIANTS` and does not appear in `--compare` or the 3D viz — it exists
   solely as the calibration anchor.
2. **Out-of-sample testing.** Four ordinary tire categories — summer UHP,
   touring long-life, winter, economy — are scored against real-world envelopes
   with no further tuning. **16/16.**

That second suite is what catches overfitting, and it has repeatedly. It exposed
that resin was modelled only as a Tg-shifter (Summer UHP came out at Shore A 51
against a real 58–68), that soft compounds didn't squirm enough, that the silane
coupling penalty was being applied to carbon black which needs no silane, that
free oil dissipates at service temperature, and that traction resin has its own
Tg and adds a secondary loss peak at 60 °C (Summer UHP tan δ 60 °C was the last
check to close — 0.162 against a 0.18 floor, fixed by a resin-hysteresis term).

It also caught **my own error**: I first gave Winter an expected tan δ(0 °C) of
0.35–0.70, which is summer-tire intuition. A winter compound is formulated for
compliance below freezing, so by 0 °C it is already past its loss peak. The model
was right and the envelope was wrong.

---

## 4. What the optimization found

`--search` optimizes 21 variables (chemistry **and** tread geometry) across all
12 categorical combinations, ~278,000 candidates, under hard constraints holding
grip and rolling resistance at the reference tire's level.

Two design decisions make it meaningful:

- **Feasibility-first ranking**, not a weighted penalty. Life spans two orders of
  magnitude across the design space, so any finite penalty is eventually
  out-earned by a constraint violation. The first attempt divided life by
  violation count and returned a Shore A 92 brick claiming 3 million miles.
- **Service life, not wear life**, as the objective. Optimizing pure wear buys
  something no driver can spend, and worse: natural rubber has the best fatigue
  behaviour *and* the worst ozone resistance, so a wear-only objective loads up
  on NR and never sees the bill.

The result sits on the **wear/age balance point** — 664,000 miles wear-limited
against 529,000 age-limited. It spends on abrasion resistance right up to where
calendar life takes over, and not one phr further. That balance is the signature
of a correctly posed objective.

---

## 5. Errors found and fixed

Kept as a record, because several changed the *conclusion*, not just the number.

| Error | Effect |
|---|---|
| Entanglement density 1000× low (kg/m³ ÷ g/mol) | Zeroed the whole entanglement term |
| `Mc` returned kg/mol labelled g/mol | Drove Lake-Thomas `T0` into its floor |
| Polymer bases summing to 35 and 72 phr | Reference compound filler-choked at φ=0.42 |
| tan δ peak at 11.5 decades instead of ~0.7 | Wet grip meaningless |
| Guth-Gold rod form at aspect 250 | Claimed 12× modulus from 3.5 phr graphene |
| Wear counted every asperity × sliding distance | ~10⁹ cycles/km → a 6-mile tire |
| **NR/SBR crack curves crossed at 450 J/m²** | **Model rewarded SBR's higher exponent — it was arguing against natural rubber** |
| Healing extent saturated with time, not coverage | Bought full healing with 1.25 phr |
| Age cap a flat constant | Binding constraint carried no material information |
| Silane penalty applied to carbon black | Economy compound too soft and short-lived |
| Resin modelled as Tg-shift + modulus only | Summer UHP tan δ 60 °C at 0.16 vs 0.18 floor |

The seventh is the one worth dwelling on. With it, the optimizer returned an
SBR-heavy compound and the model appeared to contradict the brief's NR-heavy
premise. Fixing the anchor **flipped the answer completely** to 92 phr natural
rubber. A model can be confidently, articulately wrong.

---

## 6. Conclusions

1. **The brief's core premise is right.** NR-heavy at maximum molecular weight;
   chain length and strain crystallization are the whole game.
2. **The cure system beats the additive package.** Low sulfur with high
   accelerator keeps chains long, and Lake-Thomas pays for chain length
   directly. It costs nothing.
3. **Self-healing is not the centrepiece.** Three independent searches drove the
   reversible network toward zero against the brief's 8–15 phr. A dynamic bond
   gets ~5 ms per revolution in the contact patch; the useful healing happens
   overnight on the driveway. The chemistry is real, the emphasis is not.
4. **Geometry is worth as much as chemistry.** Tread depth and void fraction
   together move life as far as the entire recipe.
5. **1–2 million miles is reachable only under ideal conditions** — which is
   what the brief itself specifies. On mixed driving the ceiling is ~529,000.
6. **The tread stops being the limiting part.** Past the balance point the rubber
   ages out on a calendar rather than an odometer, and further abrasion
   resistance buys nothing a driver can use.

---

## 7. What would have to be true

This is a paper model of a paper compound. The load-bearing assumptions:

- **3.5M molecular weight NR survives mixing.** The bound is binding, so the
  model wants more than it is allowed. Whether that survives a real mixer is
  exactly the claim it cannot check.
- **The antioxidant bloom ceiling.** The ~39-year calendar life rests on it, and
  it is a plausible anchor, not data.
- **No permanent set, reversion or chunking penalty.** The biggest gap. It is
  what would really punish the low-sulfur cure the optimizer keeps selecting,
  and its absence probably flatters those recipes.
- **Tread only.** Sidewall ozone, belt durability and casing fatigue are not
  modelled, and in a genuinely long-life tire one of them would likely bind
  first.

---

## 8. 3D Digital Twin

Running with no arguments (or `--viz`) launches a full-screen 3D interactive
visualization built from the real `TireSpec` dimensions. The engine is
numpy-based — rotation matrices, painter's-algorithm depth sorting, Lambertian
shading — with no external 3D library.

### What it shows

The tire is built from 12 parts in assembly order, each with real dimensions
derived from the size string and compound:

1. **Bead bundles** — 2× steel wire rings at the rim seat
2. **Carcass ply** — polyester/nylon cord, bead-to-bead
3. **Inner liner** — butyl rubber air barrier (~3 mm)
4. **Steel belt 1** — angled steel cords (~20°)
5. **Steel belt 2** — opposite angle (~20°)
6. **Cap ply** — nylon overlay for belt edge containment
7. **Sidewall** — flex rubber with anti-ozonant
8. **Tread base** — bonding layer to belts (~2 mm)
9. **Tread blocks** — 24 blocks, depth scales with wear
10. **Sipes** — thin slits for wet/snow grip
11. **Wear bars** — amber replace indicators at 1.6 mm
12. **Contact patch** — elliptical footprint on the ground

### View modes

| Mode | Key | What it does |
|---|---|---|
| Full | `1` | Assembled tire, all parts in place |
| Exploded | `2` | Parts separated radially to reveal internal structure |
| Assembly | `3` | Step-by-step build (N=next, B=back, F=all) |
| Section-cut | `4`/`X` | Half-cut cross-section exposing internal layers |
| Formula | `5` | Recipe (phr), 8-step mixing process, manufacturing guide |

### Interaction

- **Hover** any part to highlight it and pop it out slightly; the inspector
  panel (top-right) shows its name, dimensions, function, and material.
- **Click** to pin a part in the inspector.
- **Drag** to orbit, **right-drag** to pan, **wheel** to zoom.
- **SPACE** runs the wear simulation — tread blocks shrink in real time as
  depth decreases, and the tread colour shifts with bulk temperature.
- **LEFT/RIGHT** cycles between the four product variants.

The **Formula tab** (`5`) is an educational overlay: it lists the complete phr
recipe for the current compound, walks through the 8-step mixing and curing
process with real temperatures and times, explains how to read a phr formula,
and shows the physics outputs computed from the recipe.

---

## 9. Pricing model

All tire prices are set at a fixed **5% profit margin** above full production
cost. The model breaks the cost down explicitly:

| Component | Weight fraction | Rate |
|---|---|---|
| Tread compound | 35% | chemistry-driven (`compound_cost_usd_kg`) |
| Carcass/sidewall/liner rubber | 45% | $3.50/kg |
| Steel (belts + bead wire) | 12% | $4.00/kg |
| Textile cords (polyester/nylon) | 5% | $2.50/kg |
| Misc (valves, rim protection, packaging) | 3% | $5.00/kg |

Labor is $11.00/tire (mixing $2.50 + green tire build $4.00 + curing $3.00 +
inspection $1.50). Overhead is $9.50/tire (energy $4.00 + equipment
depreciation $3.00 + QC/packaging/warehouse $2.50).

**Selling price** = (materials + labor + overhead) × 1.05.

The tread compound cost is the only component that varies between variants — it
is computed from the recipe via `compound_cost_usd_kg()`, which sums each
ingredient's phr × unit cost and applies the processing route's cost multiplier.
The Aether Tread Absolute compound at $17.21/kg (silica + graphene + dynamic
bonds + low-shear mixing) costs more than the Pragmatic at $7.00/kg, and the
price reflects that honestly.

Nothing here has been mixed, cured, abraded or driven.
