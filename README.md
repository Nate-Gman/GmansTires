# GmansTires — Aether-Tread Digital Twin

## What this is

This is a computer model of a tire tread. You give it a rubber recipe (what
goes into the compound, in phr — parts per hundred rubber), a tire size, and a
driving profile, and it predicts what the tire will actually do on the road:

- **How well it grips** the road (dry and wet friction coefficient)
- **How hot it runs** (bulk tread temperature under load)
- **How fast it wears** (rubber removed per mile)
- **How it ages** (oxidation and ozone cracking over years)
- **How many miles it lasts** before either the tread runs out or the rubber
  gets too old

The key difference from a spreadsheet: **tread life is an output, not an
input**. You cannot tell the model "make this tire last 500,000 miles." You
change the recipe, the physics computes what happens, and the life falls out.
This means the model can be wrong — and that is the point. A model that can
only repeat its own assumptions cannot teach you anything.

Everything lives in a single file: [`gmanstires_next.py`](gmanstires_next.py).
It needs no dependencies for the physics — just Python. `numpy` and `pygame`
are optional, needed only for the 3D visualization.

---

## Quick start

```bash
python gmanstires_next.py                 # launch the 3D digital twin (needs pygame + numpy)
python gmanstires_next.py --compare       # side-by-side comparison of all tire variants
python gmanstires_next.py --info          # model summary: version, validation, key results
python gmanstires_next.py --validate      # does the model match a real measured tire?
python gmanstires_next.py --normals       # does it match ordinary tires it was never tuned for?
python gmanstires_next.py --search 30000  # search for the best possible recipe
python gmanstires_next.py --reality       # how do the results compare to the original Goal.md claims?
python gmanstires_next.py --report        # run everything and print a full report
```

---

## The four tire variants

The model ships with four product variants. Each is a real tire size with a
real compound recipe, and the physics computes its life from scratch:

| Variant | Size | Tread depth | Price | What it is |
|---|---|---|---|---|
| Previous Mk II | 235/45R18 | 8.0 mm + 15% | $76 | The last-generation tire, for comparison |
| Aether Tread Absolute | 245/40R19 | 9.0 mm + 15% | $114 | Maximum performance, no cost limit |
| Aether Pragmatic | 235/45R18 | 8.5 mm + 15% | $72 | Best value — most of the gain, half the cost |
| Aether Optimum | 225/50R17 | 13.9 mm + 15% | $91 | The constrained search winner — balanced |

There is also a fifth tire hidden inside the model: the **calibration
benchmark**. This is a real, measured premium all-season tire (a competitor's
product) that the model was tuned against. It is not a Gmans product — it
exists solely as the reference point that all the physics constants are
calibrated to. You will not see it in `--compare` or the 3D viz.

---

## How the physics works (plain language)

The model chains together a series of physics steps, each one feeding the next.
Here is what happens when you change a recipe and the model computes a tire life:

### Step 1: Recipe → molecular structure

The recipe is a list of ingredients in **phr** (parts per hundred rubber). For
example, "50 phr silica" means: for every 100 grams of rubber, add 50 grams of
silica. The model first converts these weights into **volume fractions**,
because reinforcement physics works on volume, not weight — 50 phr of silica
(dense) and 50 phr of carbon black (lighter) are different amounts of filler.

From the recipe it computes:
- **Blend glass transition temperature (Tg)** — the temperature below which the
  rubber turns glassy and brittle. Lower Tg = better wet grip (the rubber stays
  soft and compliant at cold temperatures). The Fox equation blends the Tg of
  each polymer, adjusted for epoxidation, resins, and oil.
- **Crosslink density** — how many chemical bridges connect the polymer chains.
  More crosslinks = harder rubber, less hysteresis (less heat), but shorter
  chains between bridges = weaker (the Lake-Thomas tradeoff, see below).
- **Trapped entanglements** — polymer chains that are physically knotted
  together. These carry load like crosslinks, but mixing chops the chains and
  frees them. This is why "preserve maximum chain length" matters: longer
  chains survive mixing with more entanglements intact.

### Step 2: Structure → mechanical properties

From the molecular structure, the model computes:
- **Modulus (stiffness)** — how hard the rubber is. Rubber elasticity is
  entropic, so rubber actually gets *stiffer* when hot (unlike steel). The
  model uses two different moduli: a small-strain dynamic modulus (which drives
  heat buildup and rolling resistance) and a Payne-softened large-strain modulus
  (which drives hardness, contact patch shape, and tread block squirm). Using
  one modulus for both is the fastest way to be wrong by a factor of two.
- **Strength** — the Lake-Thomas equation says the energy to tear the rubber
  scales with the length of the chains between crosslinks. So raising crosslink
  density raises stiffness but *lowers* tear strength — you cannot have both.
  This is the fundamental tension in rubber compound design.

### Step 3: Viscoelasticity → friction and heat

The model builds a **tan delta master curve** — a graph of how much energy the
rubber dissipates at each temperature and frequency. This one curve predicts
both wet grip (tan delta at 0°C, where the rubber is near its Tg and
dissipates a lot of energy gripping cold asperities) and rolling resistance
(tan delta at 60°C, where the rubber should be well above its Tg and
dissipating very little).

The curve has five components: the polymer glass transition, the filler
network (Payne effect), free process oil, traction resin (which has its own
Tg near 40°C and adds a secondary loss peak), and the reversible dynamic bonds
(the self-healing chemistry). Getting the shape of this curve right is what
makes the grip predictions honest.

### Step 4: Friction + contact pressure → wear

This is the core insight: **friction and wear are the same thing**. A tire
grips because the tread deforms into road asperities and dissipates energy.
That same dissipated energy, delivered at the tip of an abrasion ridge, is
what tears the rubber off. The model captures this in one equation:

```
T = μ × p × λ        (tearing energy at the abrasion ridge)
```

Where μ is the friction coefficient, p is the contact pressure, and λ is the
pattern wavelength. Crack growth then goes as T^F, where F is between 2 and 4.
This means **every mechanism that raises grip also raises wear** — you cannot
escape the trade, you can only move along it. That is why every unconstrained
optimization returns a rock: Shore A 90, no wet grip, enormous life, useless
tire.

### Step 5: Two aging clocks

The tread ages in two ways simultaneously:
- **Oxidation** (bulk): the antioxidant package slowly depletes, then
  thermo-oxidative chain scission embrittles the rubber. This is temperature-
  driven and happens whether the car is driven or not.
- **Ozone** (surface): ozone gas attacks the polymer's double bonds directly,
  growing surface cracks. This does not need mechanical energy.

Here is a subtle point: an ozone crack in the tread races against abrasion.
The crack grows down while the surface is worn away beneath it. If the tread
renews faster than the crack grows, the crack never accumulates — which is why
ozone cracking is a **sidewall** failure in the real world (sidewalls don't
wear). But if you make a near-permanent tread that barely wears, the tread
loses that race. **The design's own success is what exposes it to ozone.**

### Step 6: Service life

```
SERVICE LIFE = min(wear-limited miles, age-limited miles)
```

The tire is done when either the tread runs out or the rubber gets too old —
whichever comes first. This is why optimizing pure wear life is a trap: a tire
that never wears out still ages out on a calendar, and all the extra abrasion
resistance bought nothing a driver can use.

---

## Why tread life is an output, not a knob

In the original version of this model, phr loadings were mapped onto 0–1
"indices" and exponentiated into a tread life number. That is a ranking
heuristic — it can only repeat the assumptions baked into its own weights. It
cannot be wrong in an interesting way, and it cannot tell you *why* one recipe
lasts longer than another.

This model is different. Every number is derived from physics that actually
governs tread wear. The chain is:

```
recipe (phr)
   → volume fractions, blend Tg, crosslink density
   → modulus (rubber elasticity + filler reinforcement)
   → tan delta master curve (WLF-shifted, asymmetric)
   → friction (hysteresis at the asperity excitation frequency)
   → tearing energy at the abrasion ridge (Southern-Thomas)
   → crack growth (Paris law with Lake-Thomas threshold)
   → wear rate (mm/km)
   → oxidation + ozone aging (in parallel)
   → SERVICE LIFE = min(wear-limited, age-limited)
```

Wear and fatigue share one set of parameters, so no formulation can improve
wear without paying for it somewhere else. Change the recipe → physics
recomputes → life changes honestly.

---

## Calibration and validation

### Fitting: one tire, once

The model has a small number of free constants (grouped in Section 3.0 of the
code). They are fitted **once** against a single measured reference tire — a
real premium all-season competitor. After that, the tuning budget is spent.
No constant is ever re-tuned to make a new variant look better.

The reference tire is kept as an internal `_CALIBRATION_SPEC`. It is not a
product variant — it does not appear in `--compare`, `--list`, or the 3D viz.
It exists solely as the calibration anchor.

### In-sample check: `--validate`

Does the model reproduce the tire it was tuned to?

| Metric | Target | Model |
|---|---|---|
| Tread life (mixed cycle) | 45,000 mi | 45,824 |
| tan δ @ 0 °C (wet grip) | 0.40 | 0.388 |
| tan δ @ 60 °C (rolling resistance) | 0.12 | 0.121 |
| Shore A hardness | 63 | 64.8 |
| Tensile strength | 17 MPa | 14.7 |
| Tearing energy | 6 kJ/m² | 5.87 |
| Density | 1.17 g/cm³ | 1.207 |
| Protection induction | 10 y | 9.57 |

**8/8 pass.** But reproducing the one tire you tuned to only proves you
fitted, not that you modelled.

### Out-of-sample check: `--normals`

The real test: does the model predict tires it was **never** tuned to? Four
ordinary tire categories — summer UHP, touring long-life, winter, economy —
are scored against real-world data envelopes with no further tuning:

| Category | Tread life | Shore A | tan δ 0 °C | tan δ 60 °C |
|---|---|---|---|---|
| Summer UHP | ✅ 21.2k | ✅ 58.8 | ✅ 0.82 | ✅ 0.187 |
| Touring Long-Life | ✅ 98.7k | ✅ 65.0 | ✅ 0.29 | ✅ 0.102 |
| Winter / Snow | ✅ 28.0k | ✅ 54.5 | ✅ 0.24 | ✅ 0.118 |
| Economy | ✅ 31.7k | ✅ 62.1 | ✅ 0.44 | ✅ 0.132 |

**16/16.** All four tread-life predictions, all four hardness values, and all
eight tan-delta values land inside their real-world envelopes without any
further tuning.

This out-of-sample suite is what catches overfitting, and it has repeatedly.
It caught: resin modelled only as a Tg-shifter (Summer UHP hardness was 51
against a real 58–68), the silane penalty applied to carbon black (which
needs no silane), free oil not dissipating at service temperature, and
traction resin missing its own secondary loss peak at 60°C.

---

## The standard extra tread layer

Every Gmans tire is built with **+15% more tread** than its nominal moulded
depth. So a tire listed as "8.0 mm" actually has 9.2 mm of usable tread.

This is not free rubber. A taller tread block is a longer cantilever — it
deflects more entering and leaving the contact patch, scrubbing more rubber
off. The model charges for this via a `block_squirm_factor` that scales as
depth^0.6. The net result across the range is **+5.0% to +7.7% tread life for
+15% more depth** — real, but distinctly sub-linear. You get less than
proportional return on extra rubber.

The calibration benchmark does **not** get this uplift. It stands in for a
real measured competitor tire that never had the extra layer, and giving it
15% more rubber than the tire it represents would corrupt the calibration.

---

## Results

| Variant | Wear-limited | Age-limited | **Service life** | **Price** |
|---|---|---|---|---|
| Previous Mk II | 224,160 mi | 155,138 mi | **155,138 mi** | $76 |
| Aether Tread Absolute | 840,065 mi | 478,040 mi | **478,040 mi** | $114 |
| Aether Pragmatic | 272,485 mi | 272,313 mi | **272,313 mi** | $72 |
| **Aether Optimum** | 663,861 mi | 529,307 mi | **529,307 mi** | $91 |

For context, the calibration benchmark (a real premium all-season) lasts about
**45,800 miles** on the same duty cycle. Every Gmans variant is at least 3×
that, and the Aether Tread Absolute is 18×.

The Aether Optimum sits on the **wear/age balance point** — it spends on
abrasion resistance right up to where calendar aging takes over, and not one
phr further. That balance is the signature of a correctly posed optimization:
it does not waste money on abrasion resistance the driver can never use.

On Goal.md's own "ideal conditions" (gentle driving, moderate temperatures),
the optimum exceeds **1,000,000 miles**, meeting the original brief's target.
On mixed real-world driving it does not, and the gap between those two numbers
is the honest content of the result.

---

## Where the original brief was right, and where it wasn't

`Goal.md` specified a near-permanent tread compound. Run `--reality` for the
full audit.

**What the brief got right:**
- **Natural rubber, maximum molecular weight.** Chain length and strain
  crystallization are the whole game, exactly as argued. The optimizer loads
  up on NR at the highest MW it is allowed.
- **Hierarchical reinforcement.** Silica + carbon black + a little graphene
  does earn its place, though graphene is worth far less than the brief
  assumed.
- **Abrasion reduction of 80–95%.** The model achieves **91.0%** reduction
  against the conventional baseline — inside the claimed range.

**What the brief got wrong:**
- **Self-healing is not the centrepiece.** Three independent optimization
  searches drove the self-healing chemistry toward **zero phr** against the
  brief's 8–15. The reason: a dynamic bond gets about 5 milliseconds per
  revolution in the contact patch — not enough time to exchange. The useful
  healing happens overnight on the driveway, not while driving. Lab healing is
  50.7% (vs. the claimed 95–99%), and the fatigue crack growth slowdown is 8.1×
  (vs. the claimed 50–100×).
- **The cure system matters more than the additives.** Low sulfur with high
  accelerator (an efficient-vulcanisation network) keeps polymer chains long,
  and tear strength pays for chain length directly. It costs nothing, and no
  part of the additive package buys as much life.
- **1–2 million miles needs ideal conditions.** On mixed real-world driving,
  the best tire reaches 840,000 miles (Aether Tread Absolute) and the
  constrained optimum reaches 529,000. The 1,000,000-mile target is only met
  on the gentle `fleet_gentle` duty cycle.
- **Grip is the binding constraint, not wear.** Every unconstrained
  optimization returns a rock — Shore A 90, no wet grip, enormous life, useless
  tire. The model must be constrained to hold grip at the reference tire's
  level, and under that constraint the life is finite.

---

## Compound formulas (phr)

All quantities are in **phr** — parts per hundred rubber by weight. 100 phr of
rubber + 50 phr silica means: for every 100 g of rubber, add 50 g of silica.

### Previous Mk II — 235/45R18, $76

*Last-generation self-healing tread. Moderate-shear latex co-precipitation.
Compound cost: $7.81/kg.*

| Ingredient group | Ingredient | phr | Notes |
|---|---|---|---|
| **Polymer backbone** | UHMW epoxidized NR | 58.0 | Mw 1.50×10⁶, 8 mol% epoxidation |
| | Hydrogenated BR | 14.0 | 60% hydrogenation |
| | Functional SBR | 28.0 | |
| | **Total polymer** | **100.0** | |
| **Cure / network** | Sulfur | 2.2 | |
| | Accelerator (CBS/TBBS) | 1.7 | Sulfenamide, delayed action |
| | ZnO + MgO co-activator | 5.0 | |
| | Reversible dynamic bonds | 9.0 | See mix below |
| **Reinforcement** | Silica | 40.0 | Primary filler |
| | Carbon black | 30.0 | Secondary filler |
| | Graphene | 1.0 | No interphase treatment |
| | Cellulose | 0.0 | |
| | Silane (TESPT) | 3.2 | Auto: 8% of silica |
| | **Total filler** | **71.0** | |
| **Protective** | Antioxidant | 3.5 | Conventional PPD |
| | Performance resin | 2.5 | |
| | Process oil | 6.0 | |

Dynamic bond mix: disulfide 35% · h-bond 40% · ionic 20% · vitrimer 5%

### Aether Tread Absolute — 245/40R19, $114

*Maximum performance formulation. Low-shear solution co-precipitation.
Compound cost: $17.21/kg.*

| Ingredient group | Ingredient | phr | Notes |
|---|---|---|---|
| **Polymer backbone** | UHMW epoxidized NR | 70.0 | Mw 2.40×10⁶, 15 mol% epoxidation |
| | Hydrogenated BR | 20.0 | 100% hydrogenation |
| | Functional SBR | 10.0 | |
| | **Total polymer** | **100.0** | |
| **Cure / network** | Sulfur | 1.5 | Low sulfur → long chains |
| | Accelerator (CBS/TBBS) | 1.9 | |
| | ZnO + MgO co-activator | 6.0 | |
| | Reversible dynamic bonds | 11.5 | See mix below |
| **Reinforcement** | Silica | 45.0 | |
| | Carbon black | 25.0 | |
| | Graphene | 3.5 | With elastic interphase |
| | Cellulose | 2.0 | Recycled textile waste |
| | Silane (TESPT) | 3.6 | |
| | **Total filler** | **75.5** | |
| **Protective** | Antioxidant | 5.0 | Next-gen oligomeric (polymer-bound) |
| | Performance resin | 4.0 | |
| | Process oil | 2.0 | |

Dynamic bond mix: disulfide 40% · h-bond 22% · ionic 20% · vitrimer 18%

### Aether Pragmatic — 235/45R18, $72

*Best value — most of the Aether gain at half the cost. Moderate-shear latex
co-precipitation. Compound cost: $7.00/kg.*

| Ingredient group | Ingredient | phr | Notes |
|---|---|---|---|
| **Polymer backbone** | UHMW epoxidized NR | 60.0 | Mw 1.60×10⁶, 10 mol% epoxidation |
| | Hydrogenated BR | 14.0 | 100% hydrogenation |
| | Functional SBR | 26.0 | |
| | **Total polymer** | **100.0** | |
| **Cure / network** | Sulfur | 1.9 | |
| | Accelerator (CBS/TBBS) | 1.8 | |
| | ZnO + MgO co-activator | 5.5 | |
| | Reversible dynamic bonds | 6.0 | See mix below |
| **Reinforcement** | Silica | 52.0 | High silica for wet grip + low RR |
| | Carbon black | 22.0 | |
| | Graphene | 0.8 | With elastic interphase |
| | Cellulose | 1.0 | |
| | Silane (TESPT) | 4.2 | |
| | **Total filler** | **75.8** | |
| **Protective** | Antioxidant | 4.0 | Next-gen oligomeric |
| | Performance resin | 3.0 | |
| | Process oil | 5.0 | |

Dynamic bond mix: disulfide 45% · h-bond 25% · ionic 30% · vitrimer 0%

### Aether Optimum — 225/50R17, $91

*Constrained global search winner — maximum service life holding grip and
rolling resistance at the reference tire's level. Low-shear solution
co-precipitation. Compound cost: $10.74/kg. Pair with 13.9 mm tread, 18% void.*

| Ingredient group | Ingredient | phr | Notes |
|---|---|---|---|
| **Polymer backbone** | UHMW epoxidized NR | 66.4 | Mw 1.05×10⁶, 1.6 mol% epoxidation |
| | Hydrogenated BR | 2.7 | 96% hydrogenation |
| | Functional SBR | 31.0 | |
| | **Total polymer** | **100.0** | |
| **Cure / network** | Sulfur | 1.9 | |
| | Accelerator (CBS/TBBS) | 3.0 | High accelerator → efficient vulcanisation |
| | ZnO + MgO co-activator | 3.9 | |
| | Reversible dynamic bonds | 0.0 | Search drove self-healing to zero |
| **Reinforcement** | Silica | 65.2 | Very high silica |
| | Carbon black | 20.6 | |
| | Graphene | 2.5 | With elastic interphase |
| | Cellulose | 0.9 | |
| | Silane (TESPT) | 4.3 | |
| | **Total filler** | **89.2** | |
| **Protective** | Antioxidant | 16.0 | Next-gen, very high loading |
| | Performance resin | 9.1 | |
| | Process oil | 0.7 | Almost no oil |

Dynamic bond mix: disulfide 35.9% · h-bond 32.7% · ionic 7.1% · vitrimer 24.4%
(note: 0 phr total, so these fractions are latent — no dynamic bonds are
actually added)

---

## Mixing instructions

All four variants follow the same 8-step manufacturing process. The
temperatures, times, and phr values are real — they come from the recipe
tables above and standard rubber processing practice.

### Step 1: Polymer blending (Banbury / internal mixer)

**Temperature:** 40–60°C
**Time:** 2–3 minutes

Charge the polymer backbone into the internal mixer and masticate to break
down the high-MW natural rubber and blend the three polymers uniformly.

- Add UHMW-NR + hydrogenated BR + functional SBR (the phr values from the
  recipe table)
- The goal is a uniform polymer blend with maximum molecular weight retention
- Conventional dry mixing retains ~55% of initial MW; low-shear
  co-precipitation retains ~93%
- The processing route (listed in each recipe) determines how much MW survives

### Step 2: Filler incorporation (high-shear stage)

**Temperature:** 130–150°C
**Time:** 3–5 minutes

Add the fillers and silane. This is the most critical step — poor dispersion
here means agglomerates that act as crack initiators in service.

- Add silica + carbon black (from the recipe)
- Add silane **together with** the silica — the silane reacts with the silica
  surface (Si-OH + TESPT → Si-O-Si, hydrophobation) and this reaction needs
  >130°C to activate
- Add graphene + cellulose
  - If the recipe has graphene interphase treatment, the graphene has a grafted
    polymer shell for elastic load transfer
  - Without interphase treatment, bare graphene creates a stiff interphase that
    is a crack initiation site
- Keep below 160°C — above this the silane degrades
- Target dispersion quality depends on the processing route:
  - Conventional dry mixing: ~62%
  - Latex co-precipitation: ~84%
  - Low-shear solution: ~96%

### Step 3: Oil + resin addition (softening stage)

**Temperature:** 100–120°C
**Time:** 2 minutes

The compound has cooled from the filler stage. Now add the liquid and
low-melting-point ingredients.

- Add process oil + performance resins (from the recipe)
- Add antioxidant/antiozonant
  - Next-gen oligomeric AO is polymer-bound — it blooms out slowly and lasts
    for decades
  - Conventional PPD migrates to the surface faster — shorter protection life
- Oil lowers viscosity and improves processing; resins build tack (the
  compound needs to stick to itself during tire building)

### Step 4: Dynamic bond incorporation

**Temperature:** below 110°C
**Time:** 2 minutes

If the recipe has reversible dynamic bonds (Previous Mk II: 9.0 phr, Aether
Tread Absolute: 11.5 phr, Pragmatic: 6.0 phr, Optimum: 0 phr), add them now.

- The dynamic bond package is a mix of four chemistries (see each recipe's
  mix percentages):
  - **Disulfide metathesis** (Ea = 62 kJ/mol) — exchanges under the exact
    shear and frictional heat of a contact patch; the self-repair chemistry
  - **Hydrogen bonding** (Ea = 34 kJ/mol) — fast and cold, but weak; a repair
    tack coat, not a load path
  - **Ionic / metal-ligand** (Ea = 51 kJ/mol) — sacrificial bonds that break
    first and reform, dissipating energy
  - **Vitrimer transesterification** (Ea = 88 kJ/mol) — strong and stable, but
    frozen below ~80°C (stable at service temperature)
- Keep below 110°C — these bonds are thermally activated and you do not want
  them exchanging in the mixer

### Step 5: Curative addition (final pass)

**Temperature:** 80–100°C (below scorch safety)
**Time:** 1–2 minutes only

Add the cure system. This is the most time-sensitive step — too long and the
compound begins to crosslink in the mixer (scorch), ruining it.

- Drop the mixer temperature to 80–100°C
- Add sulfur + accelerator + ZnO/MgO (from the recipe)
- The accelerator is a sulfenamide (CBS/TBBS) — it gives a safe scorch time
  (delayed action) so the compound does not crosslink prematurely
- Mix for 1–2 minutes ONLY
- Dump the compound at below 110°C

### Step 6: Extrusion / calendering (green tire build)

**Temperature:** 90–110°C (extruder profile)

The mixed compound is now shaped into the tire components and assembled on a
building drum.

- **Extrude the tread profile** through a shaped die
  - Tread width and depth come from the TireSpec (e.g., 245 mm wide, 9.0 mm
    deep for Aether Tread Absolute)
  - The groove and sipe pattern is formed in the die (void fraction from the
    recipe: typically 18–30%)
- **Calender** the sidewall and inner liner sheets to the required thickness
- **Build the green tire** on the drum, in this order:
  1. Inner liner (butyl rubber, ~3 mm — the air barrier)
  2. Carcass ply (polyester/nylon cord, bead-to-bead)
  3. Bead bundles (steel wire, 2 rings)
  4. Steel belt 1 (angled ~20°)
  5. Steel belt 2 (opposite ~20°)
  6. Cap ply (nylon overlay)
  7. Sidewall rubber
  8. Tread (the extruded profile)
- Spray with release agent and place in the curing mold

### Step 7: Vulcanization (curing press)

**Mold temperature:** 150–170°C
**Bladder pressure:** 1.5–2.0 MPa (steam or hot water)
**Cure time:** 10–15 minutes (depends on tire thickness)

The green tire is cured in a heated mold under pressure. This is where the
crosslinks form.

- Sulfur crosslinks form: C-Sx-C bridges between polymer chains
  - Low sulfur + high accelerator (as in Aether Tread Absolute) gives short,
    stable monosulfidic links → long chains → high tear strength
  - High sulfur + low accelerator gives long, weak polysulfidic links → short
    chains → lower tear strength
- The dynamic bonds also activate during cure: disulfide metathesis and ionic
  exchange establish the reversible network
- The mold imprints the tread pattern (grooves, sipes) into the surface
- Demold and cool to room temperature

### Step 8: Post-cure (optional, for advanced compounds)

**Temperature:** 80°C
**Time:** 2 hours

For compounds with vitrimer dynamic bonds, a post-cure annealing step lets the
vitrimer network relax into its equilibrium state.

- Post-cure annealing: 80°C for 2 hours (vitrimer relaxation)
- Final testing: Shore A hardness, tensile strength, tear strength, tan delta
  at 0°C and 60°C
- Mount on rim, balance, ready for service

---

## 3D Digital Twin

Running with no arguments (or `--viz`) launches a full-screen 3D interactive
visualization of the tire, built from the real tire dimensions. The 3D engine
is written from scratch in numpy — rotation matrices, painter's-algorithm
depth sorting, Lambertian shading — with no external 3D library.

### What you see

The tire is assembled from 12 parts, each with real dimensions derived from
the tire size string and compound recipe:

1. **Bead bundles** — two steel wire rings that anchor the tire to the rim
2. **Carcass ply** — polyester/nylon cords running bead-to-bead
3. **Inner liner** — butyl rubber that holds the air in (≈3 mm)
4. **Steel belt 1** — angled steel cords for tread stability (≈20°)
5. **Steel belt 2** — opposite angle for footprint shape (≈20°)
6. **Cap ply** — nylon overlay that keeps the belts from separating at speed
7. **Sidewall** — flex rubber with anti-ozonant for ozone protection
8. **Tread base** — bonding layer between belts and tread (≈2 mm)
9. **Tread blocks** — 24 blocks around the circumference, depth shrinks with wear
10. **Sipes** — thin slits in the blocks for wet and snow grip
11. **Wear bars** — amber indicators that show when the tire needs replacing
12. **Contact patch** — the elliptical footprint where rubber meets road

### View modes (click the tabs at top, or press the number keys)

| Key | Tab | What it shows |
|---|---|---|
| `1` | FULL | The assembled tire, all parts in place |
| `2` | EXPLODED | Parts separated outward to reveal the internal structure |
| `3` | ASSEMBLY | Build the tire one part at a time (N=next, B=back, F=all) |
| `4` / `X` | SECTION | Half-cut cross-section — removes the front half so you can see inside |
| `5` | FORMULA | The complete recipe, mixing process, and manufacturing guide |

### What the Formula tab shows

Press `5` (or click the FORMULA tab) to open a scrollable educational overlay
with four sections:

1. **Compound Recipe (phr)** — every ingredient in the current compound, with
   its phr value, unit cost, and what it does. Grouped by polymer backbone,
   cure system, reinforcement, protective package, and dynamic bonds.
2. **Mixing Process — Step by Step** — the 8-step manufacturing process with
   real temperatures, times, and the actual phr values from the recipe. From
   polymer blending through filler incorporation, curative addition,
   extrusion, vulcanization, and post-cure.
3. **How to Read This Formula** — a plain-language guide explaining what phr
   means, what each ingredient group does, and the key tradeoffs (the "magic
   triangle" of wet grip vs. rolling resistance vs. wear).
4. **Physics Outputs** — the computed results from this recipe: Tg, hardness,
   tensile, tear, friction, wear rate, tread life, and aging — emphasizing
   that these are outputs, not inputs.

### Controls

- **Mouse drag** — orbit around the tire
- **Right-drag** — pan the view
- **Wheel** — zoom in/out
- **Hover** — highlight a part and see its spec in the inspector panel
- **Click** — pin a part in the inspector (click again to unpin)
- **SPACE** — run/pause the wear simulation (tread shrinks in real time)
- **LEFT/RIGHT** — switch between tire variants
- **UP/DOWN** — change simulated speed (or scroll the formula/info panels)
- **L** — toggle 3D part labels
- **S** — toggle the physics stats panel
- **I** — full specification overlay
- **T** — auto-rotate the camera
- **R** — reset camera and wear
- **H** — help overlay
- **ESC** — quit

---

## Pricing

All tire prices are set at a fixed **5% profit margin** above full production
cost. No markup games, no "what the market will bear" — just cost + 5%.

### What goes into the production cost

| Component | How it's priced |
|---|---|
| **Tread compound** (35% of tire weight) | Computed from the recipe — each ingredient's phr × unit cost, × the processing route's cost multiplier. This is the only part that varies between variants. |
| **Carcass/sidewall/liner rubber** (45%) | $3.50/kg — standard general-purpose rubber |
| **Steel** (belts + bead wire, 12%) | $4.00/kg |
| **Textile cords** (polyester/nylon, 5%) | $2.50/kg |
| **Misc** (valves, packaging, etc., 3%) | $5.00/kg |
| **Labor** | $11.00/tire — mixing ($2.50) + building ($4.00) + curing ($3.00) + inspection ($1.50) |
| **Overhead** | $9.50/tire — energy ($4.00) + equipment depreciation ($3.00) + QC/packaging ($2.50) |

**Selling price** = (materials + labor + overhead) × 1.05

### Why the prices differ

The only variable is the tread compound cost, which is driven by the chemistry.
The Aether Tread Absolute uses silica + graphene + dynamic bonds + low-shear
mixing, which costs $17.21/kg. The Aether Pragmatic uses a simpler compound at
$7.00/kg. The price difference ($114 vs. $72) reflects that material cost
honestly — the rest of the tire (carcass, steel, labor, overhead) is identical.

---

## Commands

| Command | What it does |
|---|---|
| *(none)* | Launch the 3D digital twin (requires pygame + numpy) |
| `--compare` | Side-by-side variant comparison: tread, life, cost |
| `--info` | Model metadata, version, validation summary, key results |
| `--list` | All variants with size, tread, Shore A, cost, wear life |
| `--recipe NAME` | Full formulation (phr) for a named compound |
| `--physics NAME` | Full physics breakdown for a named compound |
| `--campaign` | Micro-scale lab test campaign |
| `--drum` | Simulated drum test |
| `--fleet-trial` | Monte-Carlo fleet wear-out simulation |
| `--validate` | Calibration check: does the model match the reference tire? |
| `--normals` | Out-of-sample check: does it match ordinary tire categories? |
| `--search N` | Constrained global optimization (chemistry + geometry, N candidates) |
| `--tradeoff` | Grip vs. tread-life exchange rate |
| `--ceiling` | Life by duty cycle, showing wear-limited vs. age-limited |
| `--sweep N` | Screening search over the variable space |
| `--pareto N` | Multi-objective Pareto front (life vs. grip vs. cost) |
| `--sensitivity NAME` | Parameter leverage: which inputs matter most? |
| `--aging N` | N-year aging projection |
| `--manufacture` | Process route, TRL, scale-up analysis, cost breakdown |
| `--reality` | Model output vs. the original Goal.md claims |
| `--report` | Run everything and print a full report |
| `--duty KEY` | Override the duty cycle: `highway` / `mixed` / `urban` / `severe` / `fleet_gentle` |

---

## Honest limits

This is a **paper model of a paper compound**. Nothing here has been mixed,
cured, abraded, or driven. Specifically:

- **No permanent set, reversion, or chunking penalty.** This is the biggest
  gap. These failure modes would really punish the low-sulfur cure system the
  optimizer keeps selecting, and their absence probably flatters those recipes.
- **The antioxidant bloom ceiling is the least well-grounded constant.** The
  ~39-year calendar life rests on it, and it is a plausible anchor rather than
  measured data.
- **Tread only.** Sidewall ozone cracking, belt durability, and casing fatigue
  are not modelled. In a real long-life tire, one of these would likely be the
  first thing to fail — not the tread.
- **Molecular weight sits pinned at its upper bound.** The model wants more
  than it is allowed. Whether 3.5M-plus natural rubber actually survives real
  mixing is exactly the kind of claim this model cannot check.
- **The search is stochastic.** Re-runs land a few percent apart.
- Laboratory gains routinely shrink on real roads. Treat every absolute number
  as a ranking, not a promise.
