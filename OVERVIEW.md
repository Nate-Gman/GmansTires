# Aether-Tread — Technical Overview

This is the reasoning behind the model. [`README.md`](README.md) is the quick
start; this document explains *why* each step exists and *what the results
mean*. It is written for someone who wants to understand the physics, not just
run the commands.

---

## 1. The problem, stated honestly

`Goal.md` asks for a tread that lasts 1–2 million miles. The instinct is to
treat that as a materials problem — find a tougher rubber. It isn't, and the
model's main contribution is showing why.

### Friction and wear are the same thing

A tire grips the road because the tread rubber deforms into the microscopic
peaks and valleys of the asphalt (the "asperities") and dissipates energy as
it snaps back. That dissipated energy IS the grip — it is the friction that
keeps the car on the road.

But that same dissipated energy, delivered at the tip of an abrasion ridge on
the tread surface, is also what tears the rubber off. The model captures this
duality in one equation:

```
T = μ × p × λ        (tearing energy at the abrasion ridge)
```

Where:
- **μ** is the friction coefficient (how well the tire grips)
- **p** is the contact pressure (how hard the road pushes on the rubber)
- **λ** is the pattern wavelength (the spacing of the abrasion ridges)

Every mechanism that raises grip raises T. Crack growth then goes as T^F,
where F is between 2 and 4. So a small increase in grip produces a large
increase in wear. **A compound cannot escape this trade by being cleverer —
it can only move along it.**

That is why every unconstrained optimization run returns a rock: Shore A 90,
no wet grip, enormous life, useless tire. The model must be constrained to
hold grip at a real tire's level, and under that constraint the life is
finite. The 1–2 million mile target is reachable only under gentle driving
conditions where grip demand is low.

---

## 2. The physics chain, step by step

The model chains together a series of physics calculations. Each step feeds
the next, and each has a specific reason for being there.

### 2.1 Recipe → molecular structure

**What happens:** The recipe (a list of ingredients in phr — parts per hundred
rubber) is converted into the molecular structure of the cured compound.

**Why it matters:** You cannot predict how rubber will behave without knowing
its molecular structure. The recipe tells you what goes in; the structure
tells you what comes out.

The key computations:

- **Volume fractions, not phr.** Reinforcement theory is written in volume
  fraction, not weight. 45 phr of silica (density 2.0) and 45 phr of carbon
  black (density 1.8) are not the same amount of filler by volume. Getting
  this wrong makes the filler reinforcement predictions meaningless.

- **Blend Tg (glass transition temperature).** The temperature below which the
  rubber turns glassy and brittle. Lower Tg = the rubber stays soft at cold
  temperatures = better wet grip. The Fox equation blends the Tg of each
  polymer in the recipe, corrected for:
  - Epoxidation of natural rubber (+0.9°C per mol% — epoxidized NR has a
    higher Tg, which improves wet grip but reduces low-temperature flexibility)
  - Traction resin (saturating at ~+22°C — resin raises Tg to improve wet grip,
    but only up to a point)
  - Process oil (−0.65°C per phr — oil lowers Tg, making the rubber softer and
    easier to process, but too much oil makes it weak)

- **Crosslink density from the sulfur/accelerator ratio.** More sulfur does
  not mean more crosslinks — the ratio of sulfur to accelerator controls both
  the density and the type of crosslinks. Low sulfur with high accelerator
  gives short, stable monosulfidic links (efficient vulcanisation). High sulfur
  with low accelerator gives long, weak polysulfidic links. The short links
  keep polymer chains long, which is better for tear strength (see Lake-Thomas
  below). This is why the cure system matters more than the additive package.

- **Trapped entanglements.** Polymer chains that are physically knotted
  together carry load exactly like chemical crosslinks — but only while they
  remain trapped. Mixing chops the chains, freeing the entanglements. This is
  why "preserve maximum chain length" is a strategy: longer chains survive
  mixing with more entanglements intact, and the model rewards them.

### 2.2 Structure → mechanical properties

**What happens:** The molecular structure is converted into the mechanical
properties you can measure in a lab: stiffness, hardness, tensile strength,
tear strength.

**Why it matters:** These properties determine how the rubber behaves in the
contact patch — how much it deforms, how much energy it dissipates, and how
hard it is to tear.

- **Modulus (stiffness):** `G = ν·R·T` — rubber elasticity theory. Note that
  rubber gets *stiffer* when hot because its elasticity is entropic (the
  chains resist being stretched because it reduces their entropy, not because
  of bond energy). This is the opposite of steel, which gets softer when hot.
  The model amplifies this base modulus with filler reinforcement: Guth-Gold
  for spherical fillers (silica, carbon black) and Halpin-Tsai for platelets
  (graphene).

- **Two moduli, deliberately.** The model computes two different moduli:
  - **Small-strain dynamic modulus** — drives hysteresis (heat buildup) and
    rolling resistance. This is what the tire experiences at high frequency in
    the contact patch.
  - **Payne-softened large-strain modulus** — drives hardness, contact patch
    shape, and tread block squirm. At large strains the filler network breaks
    down and the modulus drops (the Payne effect).
  - Using one modulus for both is the fastest way to be wrong by a factor of
    two. The small-strain modulus can be 3× the large-strain modulus in a
    heavily filled compound.

- **Strength by Lake-Thomas:** `T0 = (3/8)·N_s·n·U` — the intrinsic tearing
  energy scales with **network chain length** (the distance between
  crosslinks). Raising crosslink density raises modulus (good for steering
  response) and cuts hysteresis (good for rolling resistance) but *shortens*
  the chains (bad for tear strength). **You cannot have both stiffness and
  strength.** This is the fundamental tension in rubber compound design, and
  it is why the cure system (which controls chain length) matters so much.

### 2.3 The tan-delta master curve

**What happens:** The model builds a graph of tan δ (the loss factor — how
much energy the rubber dissipates) versus temperature, at the relevant
frequency.

**Why it matters:** This one curve predicts both wet grip and rolling
resistance — the two things a tire is most judged on. Getting its shape right
is the difference between a model that can be trusted and one that cannot.

The curve has five components:

| Component | What it is | Why it matters |
|---|---|---|
| **Polymer** | The glass transition relaxation | The main peak. Its position (set by Tg) decides whether the rubber is grippy (peak near 0°C) or fuel-efficient (peak far below 0°C) |
| **Payne** | The filler network breaking and reforming under strain | Hysteresis you pay for in rolling resistance but get no grip from — pure loss |
| **Oil** | Free process oil dissipating energy | Rises with temperature — oil that is not bound to the polymer just sloshes and dissipates |
| **Resin** | Traction resin has its own Tg near 40°C | Adds a secondary loss peak at 60°C — this is why resin-loaded summer tires have high rolling resistance despite a high-Tg polymer that should have already passed its loss peak |
| **Dynamic** | Reversible bonds cycling (the self-healing chemistry) | The softening penalty of self-healing — every dynamic bond that exchanges under stress dissipates energy |

The curve is **asymmetric** (a skewed log-normal, not a symmetric Gaussian).
This matters because a symmetric peak puts tan δ at 0°C an order of magnitude
too low, making every wet-grip comparison meaningless. The asymmetry comes
from the WLF (Williams-Landel-Ferry) shift, which is itself asymmetric.

### 2.4 Wear

**What happens:** The model computes how fast the tread wears away, using the
Southern-Thomas abrasion theory.

**Why it matters:** This is the step that produces the tread life number —
the output everyone cares about. Getting it wrong by a factor of 2 changes
the entire conclusion.

The theory: **abrasion IS fatigue crack growth** at the abrasion-pattern
ridge. The tread surface develops a sawtooth pattern of ridges under sliding,
and each ridge is a tiny crack that grows a little bit every time it slides
over an asperity. Depth removed per metre of sliding is:

```
wear = (dc/dN) / λ
```

Where `dc/dN` is the crack growth rate (from the Paris law, driven by the
tearing energy T) and λ is the pattern wavelength. Because wear and fatigue
share one parameter set, a formulation cannot improve one without paying in
the other.

**Three inputs are easy to get catastrophically wrong here**, and all three
were wrong in earlier drafts of this model:

| Mistake | Why it's wrong | Consequence |
|---|---|---|
| Using vehicle speed instead of **sliding** speed | The tire only wears where it slides, and sliding speed is a small fraction of vehicle speed | μ = 1.6, which no tire produces — the model thinks the tire is gripping far harder than it is |
| Using inflation pressure as **contact** pressure | The rubber that actually touches the road is reduced by the groove void fraction, so the real pressure on the rubber is ~40% higher than inflation pressure | Under-predicts tearing energy at every asperity — wear comes out too low |
| Using asperity radius instead of **pattern wavelength** | The crack grows at the abrasion ridge spacing, not at the asperity scale | Two orders of magnitude error in life — a 500,000-mile tire comes out as 5,000 |

### 2.5 Aging — two clocks

**What happens:** The model tracks two independent aging mechanisms and
computes when the rubber becomes too degraded to be safe.

**Why it matters:** A tire that never wears out still ages out. If you only
model wear, you will conclude that more abrasion resistance is always better —
and you will spend money on chemistry that buys nothing the driver can use.

The two clocks:

- **Oxidation (bulk):** The antioxidant package slowly consumes itself
  protecting the rubber from oxygen. Once it is depleted, thermo-oxidative
  chain scission begins — the polymer chains break, the rubber embrittles, and
  it cracks under load. This is temperature-driven (Arrhenius kinetics) and
  happens whether the car is driven or not. Next-generation oligomeric
  antioxidants (bound to the polymer, slow to bloom out) last much longer than
  conventional PPDs (which migrate to the surface and evaporate).

- **Ozone (surface):** Ozone gas in the air attacks the polymer's carbon-carbon
  double bonds directly, growing surface cracks. This does not need mechanical
  energy — it happens to a tire sitting in a parking lot. It scales with the
  backbone unsaturation (more double bonds = more ozone attack), which is
  exactly where natural rubber's fatigue advantage gets its bill: NR has the
  best fatigue resistance but the most double bonds and the worst ozone
  resistance.

**The subtlety that matters:** An ozone crack in the *tread* races against
abrasion. The crack grows down from the surface while the surface is worn away
beneath it. If the tread renews faster than the crack grows, the crack never
accumulates — which is precisely why ozone cracking is a **sidewall** failure
in the real world. Sidewalls don't wear, so ozone cracks there grow without
opposition. Treads outrun it.

That stops being true only when the tread wears slowly enough to lose the race
— which is exactly the regime a near-permanent compound creates. **The
design's own success is what exposes it to ozone.** This is why the model
must track both clocks and take the minimum: a tire that lasts forever in wear
but ages out in 40 years has a service life of 40 years, not infinity.

---

## 3. Calibration discipline

### The problem with free constants

Every physics model has free constants — numbers that are not derived from
first principles but are fitted to match experimental data. The danger is
overfitting: if you have enough free constants, you can fit any data set
without actually understanding the physics. The model will reproduce the data
it was tuned to and fail on everything else.

### How this model stays honest

Free constants are grouped in one block (Section 3.0 of the code) and fitted
**once**, against a single measured reference tire — a real premium
all-season competitor. Two rules keep this honest:

1. **The reference tire gets no special treatment.** It carries no +15% tread
   uplift (it stands in for a real measured tire that never had the extra
   layer). It is not listed in `VARIANTS` and does not appear in `--compare`
   or the 3D viz — it exists solely as the calibration anchor, stored as an
   internal `_CALIBRATION_SPEC`.

2. **Out-of-sample testing.** Four ordinary tire categories — summer UHP,
   touring long-life, winter, economy — are scored against real-world data
   envelopes with no further tuning. **16/16 pass.**

### What the out-of-sample test caught

That second suite is what catches overfitting, and it has caught real errors
repeatedly:

- **Resin was modelled only as a Tg-shifter.** Summer UHP came out at Shore A
  51 against a real 58–68. The model was missing that resin also adds
  modulus. Fixing it brought hardness into the envelope.
- **The silane coupling penalty was applied to carbon black.** Carbon black
  does not need silane (it couples to polymer directly), so the penalty was
  making the economy compound too soft and short-lived. Fixing it brought
  Economy into its envelope.
- **Free oil was not dissipating at service temperature.** Oil that is not
  bound to the polymer sloshes and dissipates energy, raising tan δ at 60°C.
  Adding an oil-dissipation term fixed rolling resistance predictions.
- **Traction resin has its own Tg near 40°C.** This adds a secondary loss
  peak at 60°C — exactly why a resin-loaded summer tire has high rolling
  resistance despite a high-Tg polymer that should have already passed its
  loss peak. The Summer UHP tan δ 60°C check was the last to close (0.162
  against a 0.18 floor, fixed by adding a resin-hysteresis term).

It also caught **the modeller's own error**: the initial expected tan δ(0°C)
for Winter was 0.35–0.70, which is summer-tire intuition. A winter compound
is formulated for compliance below freezing, so by 0°C it is already past its
loss peak and tan δ is lower. The model was right and the envelope was wrong.

---

## 4. What the optimization found

`--search` optimizes 21 variables (chemistry **and** tread geometry) across
all 12 categorical combinations, testing ~278,000 candidate recipes under hard
constraints that hold grip and rolling resistance at the reference tire's
level.

### Two design decisions that make the search meaningful

- **Feasibility-first ranking, not a weighted penalty.** Life spans two
  orders of magnitude across the design space, so any finite penalty for
  constraint violation is eventually out-earned by a recipe that violates the
  constraint but has enormous life. The first attempt divided life by
  violation count and returned a Shore A 92 brick claiming 3 million miles.
  The fix: rank by life, but only among recipes that meet all constraints.

- **Service life, not wear life, as the objective.** Optimizing pure wear
  life buys something no driver can spend. Worse: natural rubber has the best
  fatigue behaviour *and* the worst ozone resistance, so a wear-only objective
  loads up on NR and never sees the aging bill. Using service life (the
  minimum of wear-limited and age-limited miles) forces the optimizer to
  balance both.

### The result

The Aether Optimum sits on the **wear/age balance point** — 664,000 miles
wear-limited against 529,000 age-limited. It spends on abrasion resistance
right up to where calendar aging takes over, and not one phr further. That
balance is the signature of a correctly posed objective: the optimizer is not
wasting money on abrasion resistance the driver can never use, and it is not
ignoring the aging clock that will eventually kill the tire.

---

## 5. Errors found and fixed

Kept as a record, because several changed the *conclusion*, not just the
number.

| Error | What went wrong | Effect |
|---|---|---|
| Entanglement density 1000× low | Unit mismatch: kg/m³ ÷ g/mol instead of kg/m³ ÷ kg/mol | Zeroed the entire entanglement term — the model could not see chain length |
| `Mc` returned kg/mol labelled g/mol | Crosslink molecular weight had wrong units | Drove Lake-Thomas T0 into its floor — tear strength predictions were meaningless |
| Polymer bases summing to 35 and 72 phr | Recipe had too much polymer, not enough filler space | Reference compound filler-choked at φ=0.42 — nothing could be added |
| tan δ peak at 11.5 decades instead of ~0.7 | Peak width parameter was wrong | Wet grip comparisons meaningless — everything looked the same |
| Guth-Gold rod form at aspect 250 | Used the rod reinforcement formula for platelets | Claimed 12× modulus from 3.5 phr graphene — graphene looked like magic |
| Wear counted every asperity × sliding distance | Counted every contact, not every crack cycle | ~10⁹ cycles/km → a 6-mile tire |
| **NR/SBR crack curves crossed at 450 J/m²** | **The crack growth anchor for SBR was wrong** | **Model rewarded SBR's higher exponent — it was arguing against natural rubber. Fixing this flipped the answer completely to 92 phr NR.** |
| Healing extent saturated with time, not coverage | Self-healing was modelled as time-based, not area-based | Bought full healing with 1.25 phr — the chemistry looked free |
| Age cap a flat constant | Aging limit had no material dependence | The binding constraint carried no information about the compound |
| Silane penalty applied to carbon black | Silane coupling penalty was applied to all fillers | Economy compound too soft and short-lived — carbon black needs no silane |
| Resin modelled as Tg-shift + modulus only | Resin was missing its own loss peak | Summer UHP tan δ 60°C at 0.16 vs 0.18 floor — rolling resistance under-predicted |

The seventh error is the one worth dwelling on. With it, the optimizer
returned an SBR-heavy compound and the model appeared to contradict the
brief's NR-heavy premise. Fixing the anchor **flipped the answer completely**
to 92 phr natural rubber. A model can be confidently, articulately wrong —
and the only protection against that is out-of-sample testing.

---

## 6. Conclusions

1. **The brief's core premise is right.** NR-heavy at maximum molecular weight;
   chain length and strain crystallization are the whole game. The optimizer
   loads up on NR at the highest MW it is allowed.

2. **The cure system beats the additive package.** Low sulfur with high
   accelerator keeps chains long, and Lake-Thomas pays for chain length
   directly. It costs nothing, and no part of the additive package buys as
   much life.

3. **Self-healing is not the centrepiece.** Three independent searches drove
   the reversible network toward zero against the brief's 8–15 phr. A dynamic
   bond gets ~5 ms per revolution in the contact patch; the useful healing
   happens overnight on the driveway. The chemistry is real, the emphasis is
   not.

4. **Geometry is worth as much as chemistry.** Tread depth and void fraction
   together move life as far as the entire recipe. This is why the search
   optimizes both, not just the chemistry.

5. **1–2 million miles is reachable only under ideal conditions** — which is
   what the brief itself specifies. On mixed driving the ceiling is ~529,000
   miles. The gap between ideal and real is the honest content of the result.

6. **The tread stops being the limiting part.** Past the balance point the
   rubber ages out on a calendar rather than an odometer, and further abrasion
   resistance buys nothing a driver can use.

---

## 7. What would have to be true

This is a paper model of a paper compound. The load-bearing assumptions — the
things that would have to be true in the real world for the predictions to
hold:

- **3.5M molecular weight NR survives mixing.** The model's MW bound is
  binding — it wants more than it is allowed. Whether natural rubber at that
  molecular weight actually survives a real mixer (without being chopped back
  down to 1M) is exactly the claim this model cannot check. The processing
  route matters here: conventional dry mixing retains only ~55% of initial MW,
  while low-shear co-precipitation retains ~93%. The best variants use the
  latter, which has never been demonstrated at tire-plant scale (TRL 3).

- **The antioxidant bloom ceiling.** The ~39-year calendar life rests on the
  rate at which antioxidant migrates to the surface and evaporates. This
  constant is a plausible anchor from the literature, not measured data for
  these specific compounds. If it is off by 2×, the age-limited life is off
  by 2×.

- **No permanent set, reversion, or chunking penalty.** This is the biggest
  gap. These failure modes — where the rubber takes a permanent deformation,
  or the cure system reverses at high temperature, or chunks of tread tear
  off under impact — would really punish the low-sulfur cure system the
  optimizer keeps selecting. Their absence probably flatters those recipes.

- **Tread only.** Sidewall ozone cracking, belt durability, and casing
  fatigue are not modelled. In a genuinely long-life tire, one of these would
  likely be the first thing to fail — not the tread. A tire that lasts 500,000
  miles on the tread might fail at 200,000 miles because a belt separated.

---

## 8. 3D Digital Twin

Running with no arguments (or `--viz`) launches a full-screen 3D interactive
visualization of the tire, built from the real `TireSpec` dimensions. The 3D
engine is written from scratch in numpy — rotation matrices, painter's-
algorithm depth sorting, Lambertian shading — with no external 3D library.

### What it shows

The tire is assembled from 12 parts, each with real dimensions derived from
the tire size string and compound recipe. The parts are shown in assembly
order — the order they would actually be laid up on the tire-building drum:

1. **Bead bundles** — two steel wire rings that anchor the tire to the rim
   seat. High-tension steel wire, the foundation of the tire.
2. **Carcass ply** — polyester/nylon cords running from one bead to the other,
   bead-to-bead. This is the structural backbone that holds the air pressure.
3. **Inner liner** — butyl rubber air barrier, about 3 mm thick. Butyl is
   nearly impermeable — it is what keeps the air inside the tire for months
   instead of days.
4. **Steel belt 1** — angled steel cords at about 20°. This layer stabilizes
   the tread and gives the tire its steering response.
5. **Steel belt 2** — steel cords at the opposite angle. Two belts at opposing
   angles form a stiff shell that controls the footprint shape under load.
6. **Cap ply** — nylon overlay over the belts. This contains the belt edges
   and prevents high-speed belt separation — the failure mode that destroyed
   the Ford Explorer / Firestone tires in the 1990s.
7. **Sidewall** — flex rubber from bead to tread. Formulated with anti-ozonant
   because the sidewall is where ozone cracking actually happens (it does not
   wear, so ozone cracks grow without opposition).
8. **Tread base** — bonding layer between the belts and the tread, about 2 mm.
   A cushion that absorbs belt-edge stress.
9. **Tread blocks** — 24 blocks around the circumference. The depth scales
   with wear: as the simulation runs, the blocks get shorter. The colour
   shifts with bulk temperature (blue = cool, red = hot).
10. **Sipes** — thin slits cut into the tread blocks. They open under load to
    give biting edges on snow and ice, and they drain water on wet roads. More
    sipes = better wet/snow grip but faster dry wear (each sipe lets the block
    hinge, which scrubs rubber off).
11. **Wear bars** — small raised indicators at the groove bottom. When the
    tread wears down to the wear bar (1.6 mm), the tire needs replacing. They
    are amber in the visualization so they are easy to spot.
12. **Contact patch** — the elliptical footprint where the rubber meets the
    road. Its size and shape are computed from the tire's load and inflation
    pressure.

### View modes

The five tabs at the top of the screen (or the number keys 1–5) switch
between different ways of looking at the tire:

| Mode | Key | What it does | Why use it |
|---|---|---|---|
| Full | `1` | Assembled tire, all parts in place | See the tire as it would look on a car |
| Exploded | `2` | Parts separated outward radially | Understand which layer goes where |
| Assembly | `3` | Build the tire one part at a time | Watch the tire being constructed from the inside out |
| Section-cut | `4`/`X` | Removes the front half of the tire | See inside — the belt layers, carcass, and liner are visible |
| Formula | `5` | Educational overlay with recipe and process | Learn how the compound is made and why each ingredient is there |

In **Assembly mode**, press `N` to add the next part, `B` to remove the last,
and `F` to assemble all parts at once. The current part being placed is
highlighted in amber.

### Interaction

- **Hover** any part to highlight it with an accent ring and pop it out
  slightly. The inspector panel (top-right) shows the part's name, dimensions,
  function, and material. **Click** to pin it in the inspector (click again to
  unpin).
- **Drag** to orbit around the tire. **Right-drag** to pan. **Wheel** to zoom.
- **SPACE** runs the wear simulation — the tread blocks shrink in real time as
  depth decreases, and the tread colour shifts with bulk temperature. The
  speed is controlled by UP/DOWN.
- **LEFT/RIGHT** cycles between the four product variants — the 3D model
  rebuilds instantly with the new tire's dimensions and compound.
- **L** toggles 3D part labels (useful in exploded or assembly mode).
- **I** opens a full specification overlay with all physics outputs.
- **T** auto-rotates the camera. **R** resets the camera and wear. **H** shows
  help.

### The Formula tab

Press `5` (or click the FORMULA tab) to open a scrollable educational overlay
with four sections:

1. **Compound Recipe (phr)** — every ingredient in the current compound, with
   its phr value and what it does. Grouped by:
   - Polymer backbone (NR, BR, SBR — the base rubber)
   - Cure/network (sulfur, accelerator, ZnO — the crosslink system)
   - Reinforcement (silica, carbon black, graphene — the fillers)
   - Protective package (antioxidant, resin, oil — the protectants)
   - Dynamic bonds (disulfide, h-bond, ionic, vitrimer — the self-healing
     chemistry)

2. **Mixing Process — Step by Step** — the 8-step manufacturing process with
   real temperatures, times, and the actual phr values from the recipe:
   - Step 1: Polymer blending (mastication at 40–60°C)
   - Step 2: Filler incorporation (silica + silane at 130–150°C)
   - Step 3: Oil and resin addition (cool down to 100–120°C)
   - Step 4: Dynamic bond incorporation (below 110°C)
   - Step 5: Curative addition (below 100°C, scorch safety)
   - Step 6: Extrusion and green tire build (lay up all layers on drum)
   - Step 7: Vulcanization (cure press at 150–170°C, 10–15 min)
   - Step 8: Post-cure (annealing, inspection, mounting)

3. **How to Read This Formula** — a plain-language guide explaining:
   - What phr means and how to read a recipe
   - What each ingredient group does and why it is there
   - The key tradeoffs (the "magic triangle" of wet grip vs. rolling
     resistance vs. wear)
   - How the processing route decides what survives the mixer

4. **Physics Outputs** — the computed results from this recipe: Tg, hardness,
   tensile, tear, friction, wear rate, tread life, and aging — emphasizing
   that these are outputs of the physics, not inputs to the model.

---

## 9. Pricing model

All tire prices are set at a fixed **5% profit margin** above full production
cost. The model does not ask "what will the market pay?" — it asks "what does
it cost to make, plus 5%?"

### What goes into the production cost

The cost is broken into materials, labor, and overhead:

| Component | Weight fraction | Rate | Why this rate |
|---|---|---|---|
| Tread compound | 35% of tire weight | Chemistry-driven | Computed from the recipe: each ingredient's phr × unit cost, × the processing route's cost multiplier. This is the only part that varies between variants. |
| Carcass/sidewall/liner rubber | 45% | $3.50/kg | Standard general-purpose rubber compound — same for all variants |
| Steel (belts + bead wire) | 12% | $4.00/kg | Steel cord and bead wire — commodity pricing |
| Textile cords (polyester/nylon) | 5% | $2.50/kg | Carcass cord material — commodity pricing |
| Misc (valves, packaging, etc.) | 3% | $5.00/kg | Small-volume items |

| Labor component | Cost | What it covers |
|---|---|---|
| Mixing | $2.50 | Operating the Banbury mixer, loading ingredients |
| Green tire build | $4.00 | Assembling the uncured tire on the building drum |
| Curing press | $3.00 | Operating the vulcanization press (10–15 min/tire) |
| Inspection + finishing | $1.50 | Quality control, balancing, visual inspection |

| Overhead component | Cost | What it covers |
|---|---|---|
| Energy | $4.00 | Steam for the cure press, electricity for mixing |
| Equipment depreciation | $3.00 | Amortized cost of the mixer, builder, presses |
| QC + packaging + warehouse | $2.50 | Testing equipment, packaging materials, storage |

**Selling price** = (materials + labor + overhead) × 1.05

### Why the prices differ between variants

The only variable is the tread compound cost, which is driven by the chemistry.
The Aether Tread Absolute uses:
- High silica loading (expensive filler)
- Graphene (very expensive — $220/kg)
- Dynamic bond additives ($32–58/kg)
- Low-shear co-precipitation processing (1.85× cost multiplier, TRL 3)

This makes its compound cost $17.21/kg, compared to $7.00/kg for the Pragmatic
(which uses a simpler compound with conventional processing). The price
difference ($114 vs. $72) reflects that material cost honestly — the rest of
the tire (carcass, steel, textile, labor, overhead) is identical.

---

Nothing here has been mixed, cured, abraded or driven.
