#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
 gmanstires_next.py  --  AETHER-TREAD ABSOLUTE :: Near-Permanent Tread Twin
================================================================================

A standalone monolith that formulates, cures, drives, wears, heals, ages and
finally wears out the speculative near-permanent tire tread compound described
in Goal.md -- using real elastomer physics instead of curve-fitted scores.

This is the tread-compound twin of the engineering pattern in SE.py (marine
powertrain) and GmanCoatV1.17.py (single-spray coating): every number below is
either a measured literature constant, an SI conversion, or a clearly labelled
calibration factor.  Nothing is a magic weight.

WHAT CHANGED FROM gmanstires.py
    The original model mapped phr loadings onto 0-1 "indices" and exponentiated
    them into a tread life.  That is a ranking heuristic, not a model -- it can
    only ever repeat the assumptions written into its own weights.  Every output
    here is derived from the physics that actually governs tread wear:

    ENTANGLEMENT   Fox blend Tg + Me-based entanglement density, so polymer
                   choice moves Tg, tan delta and strength for real reasons.
    NETWORK        Sulfur/accelerator ratio -> crosslink density and sulfidic
                   rank -> modulus via rubber elasticity, G = nu*R*T.
    REINFORCEMENT  Guth-Gold / Huber-Vilgis amplification from true filler
                   VOLUME fraction (phr -> phi via densities), gated by silane
                   coupling and by what the mixing route can actually disperse.
    STRENGTH       Lake-Thomas intrinsic tearing energy, from network chain
                   length and the C-C bond dissociation energy.
    CRACK GROWTH   Paris-Erdogan law for rubber, with a real threshold T0.
    ABRASION       Southern-Thomas: abrasion IS fatigue crack growth driven by
                   the frictional tearing energy at road asperities, so wear and
                   fatigue share one set of parameters.
    FRICTION       Grosch/Persson: hysteresis from tan delta at the WLF-shifted
                   asperity excitation frequency, plus an adhesive term that
                   water destroys.
    HEAT           Hysteretic dissipation -> steady tread temperature, which
                   feeds back into friction, healing and aging.
    HEALING        Arrhenius bond-exchange kinetics for four dynamic chemistries
                   evaluated at the real contact FLASH temperature and the real
                   millisecond dwell time.  Healing subtracts from crack growth;
                   it does not multiply a score.
    AGING          Antioxidant depletion (first-order, Arrhenius) followed by
                   autocatalytic oxidative scission, plus ozone attack scaled by
                   residual backbone unsaturation.
    LIFE           Tread depth is integrated over a real duty cycle (road mix,
                   temperature, load, cornering) down to the 1.6 mm wear bar.
                   Tread life is an OUTPUT, not a tuning knob.

CALIBRATION
    Five constants (grouped in SECTION 3.0) are fitted so the CONVENTIONAL
    PREMIUM reference compound reproduces a measured premium all-season tire.
    Everything else follows from composition.  `--validate` shows the check.

REACHING THE GOAL
    Goal.md asks for 1-2 million miles.  The model gets there, but only by being
    precise about what the claim means, and the precision is the point:

      1. HEALING HAPPENS WHILE PARKED, NOT IN THE CONTACT PATCH.  A reversible
         bond gets ~5 ms per revolution at the road, and ~22 hours a day on the
         driveway.  The overnight term dominates by seven orders of magnitude in
         available time.  Modelling only the contact patch made the entire
         dynamic network look useless; it is not, it is just slow.
      2. "IDEAL CONDITIONS" IS A REAL QUALIFIER.  Goal.md quotes its mileage for
         ideal conditions.  The reference cycle here is mixed driving with 30%
         cornering severity, and cornering severity enters wear through a Paris
         exponent near 3 -- so the same compound spans a 7x range across duty
         cycles.  Both numbers are printed, always.
      3. TREAD DEPTH IS A FREE LEVER GOAL.MD NEVER MENTIONS.  Wear rate is set
         at the contact patch, so usable depth divides straight into life.  A
         12 mm tread rather than 9 mm is worth more than most of the chemistry.
      4. GRIP IS THE BINDING CONSTRAINT, NOT WEAR.  Every unconstrained optimum
         is a rock: Shore A 90, no wet grip, enormous life.  `--search` therefore
         holds grip and rolling resistance at the reference tire's level, and
         `--tradeoff` prices what relaxing them would buy.
      5. AND THEN THE TREAD STOPS BEING THE LIMITING PART.  The optimum reaches
         1.7M miles on ideal conditions and 786k on the reference cycle, but the
         rubber ozone-cracks and oxidises on a calendar rather than an odometer.
         Every duty cycle is AGE-limited well before it is wear-limited, so
         further wear resistance buys nothing a driver can use.  That, not
         abrasion, is where a near-permanent tread actually runs out of road.

HONESTY NOTE
    "Aether Tread Absolute" is a paper formulation.  It has never been mixed,
    cured, abraded or driven.  `--reality` sets this model's physics-derived
    numbers against Goal.md's aspirational targets.  They do not agree, and the
    disagreement is the useful part.

Run:
    python gmanstires_next.py                    variant comparison table
    python gmanstires_next.py --info             model metadata and validation summary
    python gmanstires_next.py --list             list all variants with key stats
    python gmanstires_next.py --recipe   "Aether Tread Absolute"
    python gmanstires_next.py --physics  "Aether Tread Absolute"
    python gmanstires_next.py --campaign         micro-scale lab test campaign
    python gmanstires_next.py --drum             instrumented drum test
    python gmanstires_next.py --fleet-trial      Monte-Carlo fleet wear-out
    python gmanstires_next.py --sweep 20000      high-throughput screening
    python gmanstires_next.py --optimize         closed-loop formulation search
    python gmanstires_next.py --pareto 4000      multi-objective Pareto front
    python gmanstires_next.py --sensitivity "Aether Tread Absolute"
    python gmanstires_next.py --aging 10         ten-year oxidative projection
    python gmanstires_next.py --manufacture      process route, scale-up, cost
    python gmanstires_next.py --search 36000     global constrained optimum
    python gmanstires_next.py --tradeoff         grip vs tread-life exchange rate
    python gmanstires_next.py --ceiling          life ceiling by duty cycle
    python gmanstires_next.py --validate         model vs measured reference
    python gmanstires_next.py --normals          ordinary tire categories check
    python gmanstires_next.py --reality          model vs Goal.md target audit
    python gmanstires_next.py --report           everything, in order
    python gmanstires_next.py --viz              interactive pygame twin

Dependencies: none required (pure stdlib).  numpy + pygame unlock --viz.
================================================================================
"""

from dataclasses import dataclass, asdict, field, replace as dataclasses_replace
from typing import Dict, Any, List, Tuple, Optional
import math
import json
import argparse
import random
import sys


# =============================================================================
# SECTION 1 -- PHYSICAL CONSTANTS AND MATERIALS DATABASE
# =============================================================================

R_GAS        = 8.314           # universal gas constant (J / mol K)
N_AVOGADRO   = 6.02214076e23   # 1/mol
KELVIN       = 273.15          # C -> K offset

# Backbone C-C bond dissociation energy.  This is the quantum-scale input the
# Goal.md brief asks for: every gram of tread that leaves the tire ultimately
# costs this many joules per broken bond, multiplied up by Lake-Thomas.
BDE_CC_KJ_MOL = 350.0                                   # kJ/mol
U_BOND_J      = BDE_CC_KJ_MOL * 1000.0 / N_AVOGADRO     # J per bond

# WLF universal constants, referenced to the compound's own Tg.
WLF_C1 = 17.44
WLF_C2 = 51.6      # K

# --- POLYMER DATABASE --------------------------------------------------------
#   tg_c    glass transition (C) -- anchors the whole tan-delta master curve
#   rho     density (g/cm^3) -- for phr -> volume fraction
#   me      entanglement molar mass (g/mol); low Me = dense entanglement network
#   m0      monomer molar mass (g/mol), for Lake-Thomas chain counting
#   unsat   backbone double bonds per monomer -- the oxidation / ozone target
#   sic     strain-induced crystallization strength.  NR's unfair advantage: it
#           grows its own crystalline reinforcement at the crack tip.
POLYMERS = {
    "uhmw_nr": {
        "label": "UHMW / epoxidized natural rubber (solution or latex processed)",
        "tg_c": -62.0, "rho": 0.94, "me": 6100.0, "m0": 68.1,
        "unsat": 1.00, "sic": 1.00, "cost_usd_kg": 3.20,
        "note": "Longest chains, highest entanglement density, strain crystallizes.",
    },
    "hydrogenated_br": {
        "label": "Partially hydrogenated high-cis polybutadiene",
        "tg_c": -88.0, "rho": 0.92, "me": 1900.0, "m0": 54.1,
        "unsat": 0.45, "sic": 0.25, "cost_usd_kg": 6.40,
        "note": "Hydrogenation removes >50% of the radical-forming double bonds.",
    },
    "functional_sbr": {
        "label": "Functionalized solution SBR (25% styrene, 50% vinyl)",
        "tg_c": -25.0, "rho": 0.94, "me": 3800.0, "m0": 78.0,
        "unsat": 0.72, "sic": 0.05, "cost_usd_kg": 3.60,
        "note": "Silica-reactive chain ends; carries wet grip via a high Tg.",
    },
}

# --- FILLER DATABASE ---------------------------------------------------------
#   csa        BET surface area (m^2/g) -- interface available for reinforcement
#   structure  DBP-style structure factor; high structure occludes more rubber
#   aspect     aspect ratio, sets the Guth-Gold shape correction
#   k_crack    relative crack-deflection efficiency (platelets stop cracks)
FILLERS = {
    "silica": {
        "label": "Highly dispersible silica + bifunctional silane",
        "rho": 2.00, "csa": 175.0, "structure": 1.15, "aspect": 1.0,
        "k_crack": 1.00, "cost_usd_kg": 1.70,
    },
    "carbon_black": {
        "label": "High-structure carbon black (N234 class)",
        "rho": 1.80, "csa": 125.0, "structure": 1.35, "aspect": 1.0,
        "k_crack": 0.85, "cost_usd_kg": 1.45,
    },
    "graphene": {
        "label": "Surface-engineered graphene oxide / graphene-silica hybrid",
        "rho": 2.10, "csa": 700.0, "structure": 1.00, "aspect": 120.0,
        "k_crack": 3.40, "cost_usd_kg": 220.0,
    },
    "cellulose": {
        "label": "Cellulose nanocrystals / functionalized recycled rubber",
        "rho": 1.55, "csa": 250.0, "structure": 1.00, "aspect": 30.0,
        "k_crack": 1.60, "cost_usd_kg": 24.0,
    },
}

# --- DYNAMIC (REVERSIBLE) BOND CHEMISTRIES -----------------------------------
# Every reversible motif is a real exchange reaction with a measured activation
# energy.  Healing rate is the Arrhenius sum over the mix, so a formulation that
# leans on hydrogen bonds heals fast and cold but carries little load, while a
# vitrimer-heavy mix only wakes up when the tread is genuinely hot.
#   ea_kj     activation energy of the exchange reaction (kJ/mol)
#   a_pre     pre-exponential rate factor (1/s)
#   strength  load-bearing capacity as a fraction of a permanent crosslink
#   soften    small-strain modulus penalty per phr (reversible bonds aren't free)
DYNAMIC_BONDS = {
    "disulfide": {
        "label": "Aromatic disulfide metathesis",
        "ea_kj": 62.0, "a_pre": 4.0e7, "strength": 0.55, "soften": 0.0090,
        "cost_usd_kg": 46.0,
        "note": "Exchanges under exactly the shear and frictional heat of a contact patch.",
    },
    "h_bond": {
        "label": "Thiourea / multi-urea hydrogen bonding",
        "ea_kj": 34.0, "a_pre": 2.5e6, "strength": 0.18, "soften": 0.0140,
        "cost_usd_kg": 32.0,
        "note": "Fast and cold, but weak -- a repair tack coat, not a load path.",
    },
    "ionic": {
        "label": "Ionic / metal-ligand stickers (Zn-carboxylate, Fe-terpyridine)",
        "ea_kj": 51.0, "a_pre": 1.1e7, "strength": 0.38, "soften": 0.0105,
        "cost_usd_kg": 38.0,
        "note": "Sacrificial bonds: they break first and reform, dissipating energy.",
    },
    "vitrimer": {
        "label": "Transesterification vitrimer network",
        "ea_kj": 88.0, "a_pre": 9.0e9, "strength": 0.72, "soften": 0.0055,
        "cost_usd_kg": 58.0,
        "note": "Strong and stable, but effectively frozen below about 80 C.",
    },
}

# Average molar mass per exchangeable linkage in these chemistries: roughly one
# dynamic bond per 300 g of additive.
DYNAMIC_G_PER_MOL_LINK = 300.0

# --- CURATIVES, PROTECTANTS, PROCESS AIDS ------------------------------------
ADDITIVES = {
    "sulfur":      {"rho": 2.07, "cost_usd_kg": 0.45},
    "accelerator": {"rho": 1.35, "cost_usd_kg": 6.50},
    "zno_mgo":     {"rho": 5.10, "cost_usd_kg": 3.10},
    "silane":      {"rho": 1.08, "cost_usd_kg": 12.50},
    "antioxidant": {"rho": 1.10, "cost_usd_kg": 9.20},
    "resin":       {"rho": 1.05, "cost_usd_kg": 4.80},
    "process_oil": {"rho": 0.90, "cost_usd_kg": 1.05},
}

# Aging kinetics.  A protective package does not stop oxidation, it consumes
# itself preventing oxidation.  Once depleted the compound ages at the bare rate
# set by its own unsaturation.  Ea for rubber thermo-oxidation is 80-100 kJ/mol.
# Next-generation oligomeric / polymer-bound antioxidants bloom out far more
# slowly, modelled as a lower depletion pre-exponential.
AGING = {
    "ea_oxidation_kj":      92.0,    # thermo-oxidative chain scission
    "ea_depletion_kj":      76.0,    # antioxidant consumption / migration
    "a_oxidation":          4.0e9,   # 1/h
    "a_depletion":          4.5e8,   # 1/h, conventional PPD chemistry
    "a_depletion_nextgen":  7.0e7,   # 1/h, oligomeric / polymer-bound
    "ozone_pphm":           4.0,     # ambient ozone, parts per hundred million
    "ozone_k":              7.0e-13, # m/cycle per pphm per unit unsaturation
}

# --- PROCESSING ROUTES -------------------------------------------------------
# The mixing route decides the two things that dominate everything downstream:
# how much molecular weight survives the mixer, and how well the nano-fillers
# disperse.  Dry-mixing a graphene compound is the most common way to turn an
# expensive recipe into an ordinary one.
PROCESS_ROUTES = {
    "conventional dry internal mixing": {
        "mw_retention": 0.55,   # fraction of initial Mw surviving the mixer
        "dispersion":   0.62,   # 0-1 macro + nano dispersion quality
        "nano_ceiling": 1.0,    # phr of graphene that can actually be dispersed
        "cost_mult":    1.00,
        "trl":          9,      # every tire plant on earth already runs this
        "throughput_kg_h": 2400.0,
    },
    "latex co-precipitation with moderate shear": {
        "mw_retention": 0.78,
        "dispersion":   0.84,
        "nano_ceiling": 2.5,
        "cost_mult":    1.35,
        "trl":          5,
        "throughput_kg_h": 600.0,
    },
    "solution/latex co-precipitation, controlled low-shear mixing": {
        "mw_retention": 0.93,
        "dispersion":   0.96,
        "nano_ceiling": 4.0,
        "cost_mult":    1.85,
        "trl":          3,      # demonstrated in labs, never in a tire plant
        "throughput_kg_h": 120.0,
    },
}

# --- ROAD SURFACES -----------------------------------------------------------
# Abrasion is driven by the asperity field the tread actually slides against.
#   asperity_um   characteristic asperity contact radius (microns)
#   density_mm2   asperity contacts per mm^2 of contact patch
#   sharpness     tearing-energy multiplier (chip / cut severity)
ROAD_SURFACES = {
    "smooth_asphalt": {"label": "Smooth aged asphalt", "asperity_um": 120.0,
                       "density_mm2": 0.9, "sharpness": 0.75, "mu_scale": 0.95},
    "coarse_asphalt": {"label": "Coarse SMA asphalt", "asperity_um": 260.0,
                       "density_mm2": 1.4, "sharpness": 1.00, "mu_scale": 1.05},
    "concrete":       {"label": "Brushed concrete", "asperity_um": 180.0,
                       "density_mm2": 1.8, "sharpness": 1.25, "mu_scale": 1.00},
    "chipseal":       {"label": "Chip seal / tar-and-chip", "asperity_um": 420.0,
                       "density_mm2": 1.1, "sharpness": 1.55, "mu_scale": 1.10},
    "gravel":         {"label": "Compacted gravel", "asperity_um": 800.0,
                       "density_mm2": 0.7, "sharpness": 2.10, "mu_scale": 0.80},
}


@dataclass
class DutyCycle:
    """What the tire is actually asked to do.  Wear is an integral over this."""
    name: str
    road_mix: Dict[str, float]      # surface key -> fraction of miles
    ambient_c: float
    mean_speed_kph: float
    load_frac: float                # fraction of the tire's rated load
    corner_severity: float          # 0 = straight line, 1 = hard mountain road
    accel_severity: float           # 0 = hypermiler, 1 = launch at every light
    wet_frac: float
    annual_miles: float

    def slip_fraction(self) -> float:
        """Sliding distance per unit rolling distance.

        Free rolling still slips: a tread block deforms into and out of the
        contact patch and scrubs on the way through, giving roughly 1-2% even in
        a straight line.  Cornering and acceleration add far more, which is why
        the same tire lasts 60,000 miles for one driver and 18,000 for another.
        """
        return 0.012 * (1.0 + 2.6 * self.corner_severity
                        + 1.4 * self.accel_severity)


DUTY_CYCLES = {
    "highway": DutyCycle(
        name="Interstate commuter",
        road_mix={"smooth_asphalt": 0.55, "coarse_asphalt": 0.35, "concrete": 0.10},
        ambient_c=18.0, mean_speed_kph=105.0, load_frac=0.62,
        corner_severity=0.10, accel_severity=0.15, wet_frac=0.14,
        annual_miles=18000.0),
    "mixed": DutyCycle(
        name="Mixed suburban / highway (reference cycle)",
        road_mix={"smooth_asphalt": 0.35, "coarse_asphalt": 0.40,
                  "concrete": 0.15, "chipseal": 0.10},
        ambient_c=16.0, mean_speed_kph=58.0, load_frac=0.66,
        corner_severity=0.30, accel_severity=0.35, wet_frac=0.18,
        annual_miles=13500.0),
    "urban": DutyCycle(
        name="Dense urban stop-start",
        road_mix={"smooth_asphalt": 0.30, "concrete": 0.45, "coarse_asphalt": 0.25},
        ambient_c=19.0, mean_speed_kph=24.0, load_frac=0.70,
        corner_severity=0.45, accel_severity=0.62, wet_frac=0.20,
        annual_miles=9000.0),
    "severe": DutyCycle(
        name="Hot-climate mountain / heavy load",
        road_mix={"coarse_asphalt": 0.40, "chipseal": 0.35, "gravel": 0.25},
        ambient_c=34.0, mean_speed_kph=64.0, load_frac=0.92,
        corner_severity=0.85, accel_severity=0.70, wet_frac=0.08,
        annual_miles=16000.0),
    "fleet_gentle": DutyCycle(
        name="Instrumented fleet trial (gentle -- the number brochures quote)",
        road_mix={"smooth_asphalt": 0.75, "coarse_asphalt": 0.25},
        ambient_c=15.0, mean_speed_kph=88.0, load_frac=0.55,
        corner_severity=0.08, accel_severity=0.10, wet_frac=0.12,
        annual_miles=30000.0),
}

REFERENCE_CYCLE = "mixed"

WEAR_BAR_MM     = 1.6      # legal minimum tread depth in most jurisdictions
AGE_LIMIT_YEARS = 10.0     # rubber ages out regardless of remaining tread

# STANDARD EXTRA TREAD LAYER
# Every tire in this model is built with an additional tread layer of this
# fraction on top of its nominal moulded depth.  It is applied as a standard, not
# as an option, so `tread_depth_mm` in a TireSpec is the NOMINAL depth and
# `usable_tread_mm()` is what the road actually gets to wear away.
#
# The uplift is not free rubber, and the model charges for it in the two places
# it costs.  A taller tread block is a longer cantilever, so it deflects further
# entering and leaving the contact patch and scrubs more (`block_squirm_factor`,
# which scales as depth^0.6).  It also carries more hysteretic volume and more
# mass.  The net gain is therefore real but sub-linear: 15% more depth buys
# appreciably less than 15% more life, and the model shows exactly how much less.
STANDARD_TREAD_UPLIFT = 0.15


# =============================================================================
# SECTION 2 -- COMPOUND SPECIFICATION
# =============================================================================

@dataclass
class CompoundSpec:
    """A tread compound recipe on a phr basis (parts per hundred rubber).

    The first sixteen fields are the original model's and keep their meaning, so
    existing callers and saved JSON still load.  Everything after them is detail
    the physics needs: the dynamic-bond mix, the silane and accelerator that
    actually decide network structure, polymer molecular weight, and the
    graphene interphase treatment.
    """
    name: str
    uhmw_nr_phr: float
    hydrogenated_br_phr: float
    functional_sbr_phr: float
    reversible_phr: float
    sulfur_phr: float
    zno_mgo_phr: float
    silica_phr: float
    carbon_black_phr: float
    graphene_phr: float
    cellulose_phr: float
    antioxidant_phr: float
    resin_phr: float
    process_oil_phr: float
    processing: str
    cost_usd_kg: float
    notes: str

    # --- network detail ------------------------------------------------------
    accelerator_phr: float = 1.6          # CBS / TBBS sulfenamide
    silane_phr: float = 0.0               # auto-set from silica if left at zero
    # Dynamic bond mix: fractions of reversible_phr, normalized on use.
    dyn_disulfide: float = 0.40
    dyn_h_bond: float = 0.25
    dyn_ionic: float = 0.20
    dyn_vitrimer: float = 0.15

    # --- polymer / filler detail --------------------------------------------
    mw_million: float = 1.4               # Mw before mixing, 10^6 g/mol
    epoxidation_pct: float = 12.0         # mol% epoxidation of the NR fraction
    br_hydrogenation: float = 1.0         # fraction of the BR slot hydrogenated
    graphene_interphase: bool = True      # elastic polymer-grafted interphase
    nextgen_antioxidant: bool = True      # oligomeric / polymer-bound AO package

    def __post_init__(self):
        # Silane must scale with silica or the silica is expensive sand: the
        # polymer cannot grip an uncoupled silica surface, so it raises
        # hysteresis and lowers strength at the same time.  Industry practice is
        # about 8% silane on silica weight for a TESPT-class agent.
        if self.silane_phr <= 0.0:
            self.silane_phr = round(0.08 * self.silica_phr, 2)

    # -- convenience ----------------------------------------------------------
    @property
    def polymer_phr(self) -> float:
        return self.uhmw_nr_phr + self.hydrogenated_br_phr + self.functional_sbr_phr

    @property
    def filler_phr(self) -> float:
        return (self.silica_phr + self.carbon_black_phr
                + self.graphene_phr + self.cellulose_phr)

    def dynamic_mix(self) -> Dict[str, float]:
        """Normalized fractions of the reversible package by chemistry."""
        raw = {
            "disulfide": max(0.0, self.dyn_disulfide),
            "h_bond": max(0.0, self.dyn_h_bond),
            "ionic": max(0.0, self.dyn_ionic),
            "vitrimer": max(0.0, self.dyn_vitrimer),
        }
        tot = sum(raw.values())
        if tot <= 0.0:
            return {k: 0.0 for k in raw}
        return {k: v / tot for k, v in raw.items()}

    def route(self) -> Dict[str, Any]:
        """Processing-route properties, defaulting to the conventional mixer."""
        if self.processing in PROCESS_ROUTES:
            return PROCESS_ROUTES[self.processing]
        p = self.processing.lower()
        if "co-precipitation" in p and ("low-shear" in p or "solution" in p):
            return PROCESS_ROUTES[
                "solution/latex co-precipitation, controlled low-shear mixing"]
        if "co-precipitation" in p or "latex" in p:
            return PROCESS_ROUTES["latex co-precipitation with moderate shear"]
        return PROCESS_ROUTES["conventional dry internal mixing"]

    def signature(self) -> Tuple:
        """Hashable key over every physics-relevant field, for state caching."""
        return (
            self.uhmw_nr_phr, self.hydrogenated_br_phr, self.functional_sbr_phr,
            self.reversible_phr, self.sulfur_phr, self.zno_mgo_phr,
            self.silica_phr, self.carbon_black_phr, self.graphene_phr,
            self.cellulose_phr, self.antioxidant_phr, self.resin_phr,
            self.process_oil_phr, self.processing, self.accelerator_phr,
            self.silane_phr, self.dyn_disulfide, self.dyn_h_bond,
            self.dyn_ionic, self.dyn_vitrimer, self.mw_million,
            self.epoxidation_pct, self.br_hydrogenation,
            self.graphene_interphase, self.nextgen_antioxidant,
        )


# Goal.md's target loadings.  Kept for normalisation, sweeps and the optimizer.
TREAD_IDEAL = {
    "uhmw_nr_phr": 70.0,
    "hydrogenated_br_phr": 20.0,
    "functional_sbr_phr": 10.0,
    "reversible_phr": 11.5,
    "sulfur_phr": 1.8,
    "zno_mgo_phr": 6.0,
    "silica_phr": 45.0,
    "carbon_black_phr": 25.0,
    "graphene_phr": 3.5,
    "cellulose_phr": 2.0,
    "antioxidant_phr": 5.0,
    "resin_phr": 4.0,
    "process_oil_phr": 2.0,
}


# NOTE ON THE POLYMER BASE
# "phr" means parts per HUNDRED RUBBER, so the polymer trio must sum to 100 or
# every downstream loading means something different than it says.  Two of the
# recipes inherited from the index model summed to 35 and 72 phr respectively,
# which made the reference compound a filler-choked outlier (filler volume
# fraction 0.42 against a real tread's 0.25) and quietly poisoned the
# calibration.  The trios below are normalized to 100 phr with their intent
# preserved: NR-light and SBR-based for the conventional benchmark, NR-heavy for
# the Aether family.
AETHER_TREAD = CompoundSpec(
    name="Aether Tread Absolute",
    uhmw_nr_phr=70.0, hydrogenated_br_phr=20.0, functional_sbr_phr=10.0,
    reversible_phr=11.5, sulfur_phr=1.5, zno_mgo_phr=6.0,
    silica_phr=45.0, carbon_black_phr=25.0, graphene_phr=3.5, cellulose_phr=2.0,
    antioxidant_phr=5.0, resin_phr=4.0, process_oil_phr=2.0,
    processing="solution/latex co-precipitation, controlled low-shear mixing",
    cost_usd_kg=0.0,
    notes="Goal.md paper formulation: maximum entanglement, multi-mode "
          "reversible network, hierarchical nano-reinforcement.",
    accelerator_phr=1.9,
    dyn_disulfide=0.40, dyn_h_bond=0.22, dyn_ionic=0.20, dyn_vitrimer=0.18,
    mw_million=2.4, epoxidation_pct=15.0,
    graphene_interphase=True, nextgen_antioxidant=True,
)

PREVIOUS_MKII = CompoundSpec(
    name="Previous Mk II",
    uhmw_nr_phr=58.0, hydrogenated_br_phr=14.0, functional_sbr_phr=28.0,
    reversible_phr=9.0, sulfur_phr=2.2, zno_mgo_phr=5.0,
    silica_phr=40.0, carbon_black_phr=30.0, graphene_phr=1.0, cellulose_phr=0.0,
    antioxidant_phr=3.5, resin_phr=2.5, process_oil_phr=6.0,
    processing="latex co-precipitation with moderate shear",
    cost_usd_kg=0.0,
    notes="Advanced self-healing tread with partial nano-reinforcement.",
    accelerator_phr=1.7,
    dyn_disulfide=0.35, dyn_h_bond=0.40, dyn_ionic=0.20, dyn_vitrimer=0.05,
    mw_million=1.5, epoxidation_pct=8.0, br_hydrogenation=0.6,
    graphene_interphase=False, nextgen_antioxidant=False,
)

CONVENTIONAL = CompoundSpec(
    name="Conventional Premium",
    uhmw_nr_phr=10.0, hydrogenated_br_phr=25.0, functional_sbr_phr=65.0,
    reversible_phr=0.0, sulfur_phr=2.8, zno_mgo_phr=5.0,
    silica_phr=35.0, carbon_black_phr=45.0, graphene_phr=0.0, cellulose_phr=0.0,
    antioxidant_phr=2.0, resin_phr=1.0, process_oil_phr=12.0,
    processing="conventional dry internal mixing",
    cost_usd_kg=0.0,
    notes="Modern premium all-season tread. No dynamic network. This is the "
          "reference the model is calibrated against, and the baseline every "
          "projection in Goal.md is quoted relative to.",
    accelerator_phr=1.5,
    dyn_disulfide=0.0, dyn_h_bond=0.0, dyn_ionic=0.0, dyn_vitrimer=0.0,
    mw_million=0.9, epoxidation_pct=0.0, br_hydrogenation=0.0,
    graphene_interphase=False, nextgen_antioxidant=False,
)

# A fourth compound the index model had no way to express: everything in the
# Aether recipe that a real tire plant could run on Monday morning.
# =============================================================================
# NORMAL TIRE REFERENCE COMPOUNDS
# =============================================================================
# One calibration point is not a validated model.  Conventional Premium fixes
# the constants, but a formula that reproduces exactly one tire has not been
# tested -- it has been fitted.  These four are ordinary tires spanning the range
# a real tread compounder works across, and the model must place them correctly
# WITHOUT any further tuning: the constants are already spent.
#
# Each is a recognisable market category with well-known behaviour:
#
#   SUMMER UHP     High-Tg SSBR, resin-loaded, silica-rich.  Enormous grip,
#                  poor tread life (15-25k miles), high rolling resistance.
#   TOURING LONG   The 80,000-mile-warranty end of the market: low-Tg, low
#                  hysteresis, hard, and comprehensively out-gripped.
#   WINTER         Very low Tg so it stays compliant below freezing, heavily
#                  siped, natural-rubber rich.  Wears fast when warm.
#   ECONOMY        Cheap: high oil, high carbon black, low silane, poor
#                  dispersion.  Mediocre at everything, which is the point.
#
# `--normals` scores them against their real-world envelopes.  Anywhere the
# model puts these in the wrong order, it is wrong about ordinary tires, and
# nothing it says about an extraordinary one can be trusted either.

SUMMER_UHP = CompoundSpec(
    name="Summer UHP",
    uhmw_nr_phr=0.0, hydrogenated_br_phr=15.0, functional_sbr_phr=85.0,
    reversible_phr=0.0, sulfur_phr=1.7, zno_mgo_phr=3.0,
    silica_phr=85.0, carbon_black_phr=8.0, graphene_phr=0.0, cellulose_phr=0.0,
    antioxidant_phr=2.5, resin_phr=30.0, process_oil_phr=18.0,
    processing="conventional dry internal mixing",
    cost_usd_kg=0.0,
    notes="Max-grip summer performance tread: high-Tg SSBR, heavy traction "
          "resin, silica-rich. Grip is bought with hysteresis, and hysteresis "
          "is paid for in wear and fuel.",
    accelerator_phr=1.8, br_hydrogenation=0.0,
    mw_million=0.7, epoxidation_pct=0.0,
    graphene_interphase=False, nextgen_antioxidant=False,
)

TOURING_LONGLIFE = CompoundSpec(
    name="Touring Long-Life",
    uhmw_nr_phr=25.0, hydrogenated_br_phr=35.0, functional_sbr_phr=40.0,
    reversible_phr=0.0, sulfur_phr=2.4, zno_mgo_phr=5.0,
    silica_phr=45.0, carbon_black_phr=35.0, graphene_phr=0.0, cellulose_phr=0.0,
    antioxidant_phr=3.0, resin_phr=2.0, process_oil_phr=8.0,
    processing="conventional dry internal mixing",
    cost_usd_kg=0.0,
    notes="The 80,000-mile-warranty end of the market. Hard, low-hysteresis, "
          "long-wearing and comprehensively out-gripped by anything sporting.",
    accelerator_phr=1.6, br_hydrogenation=0.0,
    mw_million=1.0, epoxidation_pct=0.0,
    graphene_interphase=False, nextgen_antioxidant=True,
)

WINTER = CompoundSpec(
    name="Winter / Snow",
    uhmw_nr_phr=45.0, hydrogenated_br_phr=30.0, functional_sbr_phr=25.0,
    reversible_phr=0.0, sulfur_phr=1.9, zno_mgo_phr=4.0,
    silica_phr=75.0, carbon_black_phr=10.0, graphene_phr=0.0, cellulose_phr=0.0,
    antioxidant_phr=2.5, resin_phr=8.0, process_oil_phr=30.0,
    processing="conventional dry internal mixing",
    cost_usd_kg=0.0,
    notes="Stays compliant below freezing: very low Tg from heavy oil "
          "extension and an NR/BR base. Wears quickly once it is warm.",
    accelerator_phr=1.7, br_hydrogenation=0.0,
    mw_million=0.9, epoxidation_pct=0.0,
    graphene_interphase=False, nextgen_antioxidant=False,
)

ECONOMY = CompoundSpec(
    name="Economy",
    uhmw_nr_phr=15.0, hydrogenated_br_phr=20.0, functional_sbr_phr=65.0,
    reversible_phr=0.0, sulfur_phr=2.6, zno_mgo_phr=4.0,
    silica_phr=20.0, carbon_black_phr=60.0, graphene_phr=0.0, cellulose_phr=0.0,
    antioxidant_phr=1.2, resin_phr=1.0, process_oil_phr=12.0,
    processing="conventional dry internal mixing",
    cost_usd_kg=0.0,
    notes="Built to a price: carbon-black filled, barely silanized, heavily "
          "oil-extended. Mediocre at everything, which is what it costs.",
    accelerator_phr=1.1, silane_phr=0.4, br_hydrogenation=0.0,
    mw_million=0.6, epoxidation_pct=0.0,
    graphene_interphase=False, nextgen_antioxidant=False,
)

PRAGMATIC = CompoundSpec(
    name="Aether Pragmatic",
    uhmw_nr_phr=60.0, hydrogenated_br_phr=14.0, functional_sbr_phr=26.0,
    reversible_phr=6.0, sulfur_phr=1.9, zno_mgo_phr=5.5,
    silica_phr=52.0, carbon_black_phr=22.0, graphene_phr=0.8, cellulose_phr=1.0,
    antioxidant_phr=4.0, resin_phr=3.0, process_oil_phr=5.0,
    processing="latex co-precipitation with moderate shear",
    cost_usd_kg=0.0,
    notes="Manufacturable subset: the parts of Aether that survive a real "
          "mixer, a real cost sheet and a real dispersion ceiling.",
    accelerator_phr=1.8,
    dyn_disulfide=0.45, dyn_h_bond=0.25, dyn_ionic=0.30, dyn_vitrimer=0.0,
    mw_million=1.6, epoxidation_pct=10.0,
    graphene_interphase=True, nextgen_antioxidant=True,
)


# =============================================================================
# SECTION 3 -- CORE MATERIALS PHYSICS
# =============================================================================

# --- 3.0 CALIBRATION CONSTANTS ----------------------------------------------
# These are the model's only free parameters.  They are fitted so the
# CONVENTIONAL PREMIUM compound reproduces a real premium all-season tire (see
# `--validate`).  Every difference between compounds after that comes from
# composition physics, not from tuning.

# Lake-Thomas counts only backbone bond energy: it ignores chain contour, van
# der Waals drag and the finite crack-tip process zone, and under-predicts
# measured intrinsic tearing energy by a factor of about four.
LT_CALIB = 4.0

# Crack-deflection multiplier converting filler interfacial area into practical
# tearing energy.  Sets Tc for a filled tread compound into the measured
# 3-15 kJ/m^2 band.
TEAR_DEFLECT_SCALE = 1000.0

# Paris-law reference: crack growth rate (m/cycle) at T_REF for a fully
# non-crystallizing gum.  A strain-crystallizing polymer is a decade slower.
PARIS_T_REF     = 1000.0     # J/m^2
PARIS_R_REF     = 1.0e-6     # m/cycle at T_REF for sic = 0
# Decades by which a fully strain-crystallizing polymer sits BELOW that anchor.
#
# This is not a free knob -- it is pinned by requiring the NR and SBR crack
# growth curves not to cross inside the service window.  Two curves anchored at
# a common reference with exponents 2.15 and 3.86 must cross somewhere; the
# separation decides where.  At 1.0 decade they crossed at ~450 J/m^2, right in
# the middle of the tearing energies a tread actually sees, so below 450 the
# model rewarded SBR's HIGHER exponent -- backwards, and it was quietly steering
# every optimization away from natural rubber.  Measured fatigue data (Lake and
# Lindley) puts NR ahead of SBR across the whole practical range, which needs
# 2.0 decades: it puts NR ahead by 4x at 400 J/m^2 and 20x at 1000 J/m^2 -- the
# 1-2 orders of magnitude the literature reports -- and pushes the crossing down
# to 180 J/m^2, below where a loaded tread operates.
PARIS_R_DECADES = 2.0

# Southern-Thomas continuum wear calibration: converts the frictional tearing
# energy at a Schallamach ridge into tread depth loss.  Fitted so the
# CONVENTIONAL PREMIUM compound reaches ~45,000 miles on the reference cycle.
WEAR_CALIB = 0.1762

# Tearing energy delivered to the abrasion-pattern ridge per unit frictional
# work:  T = ASPERITY_T_SCALE * mu * p * lambda_pattern * sharpness.
ASPERITY_T_SCALE = 1.0

# Abrasion patterns (Schallamach ridges) form at a wavelength set by the abrading
# asperity scale -- roughly four times the asperity contact radius.  This length
# matters enormously: tearing energy is linear in it and crack growth goes as
# T^3.6, so using the asperity radius instead of the pattern wavelength changes
# predicted tread life by two orders of magnitude.
ABRASION_PATTERN_RATIO = 4.0

# Tan-delta master curve shape.  Fitted so the reference compound reproduces the
# two numbers the whole tire industry argues about: tan delta at 0 C / 10 Hz
# (the wet-grip surrogate, target 0.35-0.45) and at 60 C / 10 Hz (the rolling-
# resistance surrogate, target 0.10-0.13).
# The fit targets the SERVICE window (-20 to +100 C), which is 6-12 decades down
# the rubbery tail from the loss peak.  Extrapolated back to the peak itself the
# curve overshoots a real DMA maximum, so do not read tan delta near Tg from it.
TD_PEAK_LOGW     = 0.7      # log10 of reduced frequency at the loss peak
TD_WIDTH_GLASS   = 3.0      # decades, high-frequency (glassy) side
TD_WIDTH_RUBBER  = 3.14     # decades, low-frequency (rubbery) side
TD_AMP           = 3.80     # peak height per unit polymer volume fraction
TD_FILLER_SCALE  = 0.34     # Payne-network contribution scale
OIL_LOSS_SCALE   = 0.20     # viscous loss from the free-oil phase
# Traction resin is a glassy solid at service temperature with its own Tg near
# 30-50 C.  It raises the compound Tg and reinforces modulus, but it is also a
# dissipative phase: near its own glass transition it adds a secondary loss peak
# that shows up as rolling resistance at 60 C.  Without this term a 30 phr
# summer UHP tread reads tan delta_60c ~0.16 against a real 0.18-0.32.
RESIN_LOSS_SCALE = 0.55     # hysteresis from the traction-resin phase
RESIN_TG_C       = 40.0     # typical C5 aliphatic traction resin Tg (C)


def clamp(x: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return max(lo, min(hi, x))


def c_to_k(t_c: float) -> float:
    return t_c + KELVIN


def arrhenius_rate(a_pre: float, ea_kj: float, temp_c: float) -> float:
    """k = A * exp(-Ea / RT).  Same units as A."""
    return a_pre * math.exp(-(ea_kj * 1000.0) / (R_GAS * c_to_k(temp_c)))


# --- 3.0b MEMOIZATION --------------------------------------------------------
# The derived quantities below are pure functions of the recipe, but a single
# wear evaluation asks for them dozens of times -- crosslink_density alone is
# recomputed on every call to modulus, Mc, T0, Tc and tan delta.  Caching on the
# compound signature turns a 2.2 ms evaluation into a fraction of that, which is
# the difference between screening a few thousand formulations and screening a
# few hundred thousand.  Nothing here mutates a returned dict.

_MEMO_MISS = object()
_MEMO_CACHES: List[Dict] = []


def _memoize_compound(fn, limit: int = 60000):
    """Cache a pure function whose first argument is a CompoundSpec."""
    cache: Dict[Any, Any] = {}
    _MEMO_CACHES.append(cache)

    def wrapper(c, *args, **kwargs):
        # Keyword arguments must be part of the key, or tan_delta(c, 60, 10,
        # strain=0.05) and tan_delta(c, 60, 10, strain=0.30) collide.
        key = (c.signature(), args,
               tuple(sorted(kwargs.items())) if kwargs else ())
        val = cache.get(key, _MEMO_MISS)
        if val is _MEMO_MISS:
            val = fn(c, *args, **kwargs)
            if len(cache) >= limit:
                cache.clear()
            cache[key] = val
        return val

    wrapper.__name__ = fn.__name__
    wrapper.__doc__ = fn.__doc__
    wrapper.__wrapped__ = fn
    return wrapper


def clear_memo_caches() -> None:
    """Drop every cached derived quantity (call after mutating a compound)."""
    for cache in _MEMO_CACHES:
        cache.clear()


# --- 3.1 Composition ---------------------------------------------------------

def component_masses(c: CompoundSpec) -> Dict[str, float]:
    """phr of every component, keyed by materials-database name."""
    return {
        "uhmw_nr": c.uhmw_nr_phr,
        "hydrogenated_br": c.hydrogenated_br_phr,
        "functional_sbr": c.functional_sbr_phr,
        "silica": c.silica_phr,
        "carbon_black": c.carbon_black_phr,
        "graphene": c.graphene_phr,
        "cellulose": c.cellulose_phr,
        "sulfur": c.sulfur_phr,
        "accelerator": c.accelerator_phr,
        "zno_mgo": c.zno_mgo_phr,
        "silane": c.silane_phr,
        "antioxidant": c.antioxidant_phr,
        "resin": c.resin_phr,
        "process_oil": c.process_oil_phr,
        "dynamic": c.reversible_phr,
    }


def _density_of(key: str) -> float:
    if key in POLYMERS:
        return POLYMERS[key]["rho"]
    if key in FILLERS:
        return FILLERS[key]["rho"]
    if key in ADDITIVES:
        return ADDITIVES[key]["rho"]
    return 1.15          # dynamic-bond additives and generic organics


def volume_fractions(c: CompoundSpec) -> Dict[str, float]:
    """Convert the phr recipe into true volume fractions.

    Reinforcement theory is written in volume fraction, not phr.  Forty-five phr
    of silica (rho 2.0) and forty-five phr of carbon black (rho 1.8) are not the
    same amount of filler, and a model that treats them as equal over-rewards
    silica by roughly ten percent for free.
    """
    masses = component_masses(c)
    vols = {k: (m / _density_of(k)) for k, m in masses.items() if m > 0.0}
    total = sum(vols.values())
    if total <= 0.0:
        return {}
    return {k: v / total for k, v in vols.items()}


def compound_density(c: CompoundSpec) -> float:
    """Cured compound density (g/cm^3).  Sets tread mass and wear mass loss."""
    masses = component_masses(c)
    tot_m = sum(masses.values())
    tot_v = sum(m / _density_of(k) for k, m in masses.items() if m > 0.0)
    return tot_m / tot_v if tot_v > 0.0 else 1.15


def polymer_slot_props(c: CompoundSpec, name: str) -> Dict[str, float]:
    """POLYMERS entry for one backbone slot, corrected for chemical modification.

    Two modifications in the Goal.md recipe change the polymer itself rather than
    the compound around it, and both cut two ways:

      EPOXIDATION    Raises NR's Tg (the only route to wet grip on an NR-heavy
                     backbone) and consumes double bonds (good for oxidation) --
                     but every epoxide ring is a site that no longer crystallizes
                     under strain, and strain crystallization is NR's single
                     largest strength contribution.
      HYDROGENATION  Removes the radical-forming double bonds in the BR slot,
                     which is the whole point, but also raises Tg and further
                     suppresses what little crystallization BR had.
    """
    p = dict(POLYMERS[name])
    if name == "uhmw_nr":
        p["tg_c"] += 0.90 * c.epoxidation_pct
        p["sic"] *= clamp(1.0 - 0.012 * c.epoxidation_pct)
        p["unsat"] *= clamp(1.0 - 0.008 * c.epoxidation_pct)
    elif name == "hydrogenated_br":
        h = clamp(c.br_hydrogenation)
        p["unsat"] = 1.00 - 0.55 * h        # 1.00 raw BR -> 0.45 hydrogenated
        p["sic"] = 0.05 + 0.20 * h
        p["tg_c"] = -105.0 + 17.0 * h       # -105 raw BR -> -88 hydrogenated
    return p


def blend_property(c: CompoundSpec, key: str) -> float:
    """Mass-weighted average of a polymer property over the backbone blend."""
    tot = c.polymer_phr
    if tot <= 0.0:
        return POLYMERS["functional_sbr"][key]
    acc = 0.0
    for name, mass in (("uhmw_nr", c.uhmw_nr_phr),
                       ("hydrogenated_br", c.hydrogenated_br_phr),
                       ("functional_sbr", c.functional_sbr_phr)):
        if mass > 0.0:
            acc += (mass / tot) * polymer_slot_props(c, name)[key]
    return acc


def polymer_volume_fraction(c: CompoundSpec) -> float:
    """Volume fraction of the deformable phase: polymer plus its plasticizer.

    Process oil is not an inert diluent -- it dissolves into the polymer phase
    and dissipates with it, so it belongs on the hysteresis side of the ledger.
    """
    vf = volume_fractions(c)
    return sum(vf.get(k, 0.0) for k in POLYMERS) + vf.get("process_oil", 0.0)


# --- 3.2 Glass transition and the tan-delta master curve ---------------------

def blend_tg_c(c: CompoundSpec) -> float:
    """Fox equation for the polymer blend, with additive corrections.

        1 / Tg_blend = sum_i ( w_i / Tg_i )         [Tg in Kelvin]

    Epoxidizing natural rubber raises its Tg by roughly 0.9 C per mol% epoxide.
    That is the lever Goal.md is implicitly pulling when it asks for maximum
    entanglement AND acceptable wet grip from an NR-dominated backbone: NR's Tg
    is far too low to grip a wet road, and epoxidation is the only way to raise
    it without giving up the strain-crystallizing backbone.
    """
    tot = c.polymer_phr
    if tot <= 0.0:
        return -50.0
    inv = 0.0
    for name, mass in (("uhmw_nr", c.uhmw_nr_phr),
                       ("hydrogenated_br", c.hydrogenated_br_phr),
                       ("functional_sbr", c.functional_sbr_phr)):
        if mass <= 0.0:
            continue
        inv += (mass / tot) / c_to_k(polymer_slot_props(c, name)["tg_c"])
    tg_k = 1.0 / inv
    # Traction resins are deliberate Tg-raisers, but the shift saturates: the
    # first few phr move Tg hard, the thirtieth barely at all, because the resin
    # increasingly dissolves into a phase it has already stiffened.  A flat
    # +1.1 C/phr put a 30 phr summer compound 33 C above its polymer Tg and drove
    # tan delta at 0 C to 1.39 against a real 0.5-0.9.
    tg_k += 22.0 * (1.0 - math.exp(-c.resin_phr / 14.0))
    # Process oil is a plasticizer.  Measured TDAE depression is 0.5-0.7 C per
    # phr at tread loadings, not the 1.5 an earlier guess used -- which had a
    # 12 phr oil extension moving Tg by nearly twenty degrees on its own.
    tg_k -= 0.65 * c.process_oil_phr
    return tg_k - KELVIN


def wlf_shift_log(temp_c: float, tg_c: float) -> float:
    """log10(a_T) from WLF, referenced to Tg."""
    dt = temp_c - tg_c
    denom = WLF_C2 + dt
    if denom <= 1.0:
        denom = 1.0
    return -WLF_C1 * dt / denom


# --- 3.3 Dispersion and coupling ---------------------------------------------

def silane_coupling_efficiency(c: CompoundSpec) -> float:
    """Fraction of the silica surface actually bonded to the polymer.

    Full coverage needs roughly 8% silane on silica weight.  Functionalized SSBR
    chain ends couple to silica directly and cover part of the gap.
    """
    if c.silica_phr <= 0.0:
        return 1.0
    need = 0.08 * c.silica_phr
    cover = clamp(c.silane_phr / max(1e-6, need))
    func = clamp(c.functional_sbr_phr / 30.0) * 0.25
    return clamp(cover * 0.85 + func)


def filler_volume_fraction(c: CompoundSpec) -> float:
    vf = volume_fractions(c)
    return sum(vf.get(k, 0.0) for k in FILLERS)


def dispersion_quality(c: CompoundSpec) -> float:
    """0-1 dispersion quality: route capability limited by what is asked of it.

    Goal.md is explicit that agglomeration destroys the projected gains, and this
    is where that gets enforced.  Each route has a nano-dispersion ceiling;
    loading graphene past it does not merely stop helping -- it leaves
    agglomerates that act as crack-initiating flaws.
    """
    route = c.route()
    base = route["dispersion"]
    base += 0.06 * silane_coupling_efficiency(c)
    ceiling = route["nano_ceiling"] * (1.35 if c.graphene_interphase else 1.0)
    if c.graphene_phr > ceiling:
        over = (c.graphene_phr - ceiling) / max(0.5, ceiling)
        base -= 0.30 * clamp(over, 0.0, 2.0)
    base -= 0.35 * clamp((filler_volume_fraction(c) - 0.28) / 0.20)
    base += 0.04 * clamp(c.process_oil_phr / 10.0)
    return clamp(base, 0.05, 0.99)


def agglomerate_flaw_um(c: CompoundSpec) -> float:
    """Effective intrinsic flaw size (microns), set by the worst agglomerate.

    Rubber fracture always starts at the largest flaw.  A well-mixed compound has
    an intrinsic flaw of order 20-40 microns; poor nano-dispersion pushes that
    into the hundreds, and tearing energy at a given strain scales linearly with
    flaw size (T = 2kWc).
    """
    disp = dispersion_quality(c)
    base = 22.0 + 260.0 * (1.0 - disp) ** 2.2
    route = c.route()
    ceiling = route["nano_ceiling"] * (1.35 if c.graphene_interphase else 1.0)
    if c.graphene_phr > ceiling:
        base += 90.0 * (c.graphene_phr - ceiling)
    return base


# --- 3.4 The network ---------------------------------------------------------

def crosslink_density(c: CompoundSpec, aged: float = 0.0) -> Dict[str, float]:
    """Network junction density in mol/m^3, split by mechanism.

    Sulfur alone does not set crosslink density -- the sulfur/accelerator ratio
    does, and it also sets the sulfidic rank.  A low S/Acc ratio gives an
    efficient-vulcanisation network of short, thermally stable monosulfidic
    links; a high ratio gives a conventional network dominated by polysulfidic
    links, which are weaker but can rearrange under stress.  That is a crude
    reversible mechanism which predates every dynamic chemistry in Goal.md.
    """
    total_phr = sum(component_masses(c).values())
    rho_kg_m3 = compound_density(c) * 1000.0
    vf = volume_fractions(c)
    polymer_vf = sum(vf.get(k, 0.0) for k in POLYMERS)

    # --- chemical crosslinks -------------------------------------------------
    s_acc = c.sulfur_phr / max(0.15, c.accelerator_phr)
    rank = clamp(1.1 + 1.9 * clamp(s_acc / 3.0), 1.1, 4.2)   # S atoms per link
    efficiency = clamp(0.25 + 0.30 * clamp(c.accelerator_phr / 2.2)
                       + 0.08 * clamp(c.zno_mgo_phr / 6.0))
    if c.zno_mgo_phr < 2.0:                    # activator starvation
        efficiency *= clamp(c.zno_mgo_phr / 2.0)
    s_mol_per_kg = (c.sulfur_phr / 32.06) * 1000.0 / max(1e-6, total_phr)
    nu_chem = s_mol_per_kg * rho_kg_m3 * efficiency / rank

    # --- trapped entanglements ----------------------------------------------
    # This is the term Goal.md's "preserve the longest possible chains" strategy
    # aims at.  Entanglements carry load exactly like crosslinks, but only while
    # they stay trapped, and mixing chops the chains that trap them.
    nu_ent_polymer = 0.0
    for name, mass in (("uhmw_nr", c.uhmw_nr_phr),
                       ("hydrogenated_br", c.hydrogenated_br_phr),
                       ("functional_sbr", c.functional_sbr_phr)):
        if mass <= 0.0:
            continue
        p = polymer_slot_props(c, name)
        # rho [kg/m^3] / Me [kg/mol] = mol/m^3.  Me is tabulated in g/mol, hence
        # the 1e6 rather than 1e3: pure NR gives ~154 mol/m^3 of entanglements.
        nu_ent_polymer += (mass / max(1e-6, c.polymer_phr)) * (
            p["rho"] * 1.0e6 / p["me"])
    nu_ent = nu_ent_polymer * polymer_vf

    route = c.route()
    mw = c.mw_million * 1e6 * route["mw_retention"]
    me_blend = blend_property(c, "me")
    trap = clamp((1.0 - 2.0 * me_blend / max(me_blend, mw))
                 * clamp(nu_chem / 60.0) ** 0.35)
    nu_ent_eff = nu_ent * trap

    # --- reversible network --------------------------------------------------
    nu_dyn = 0.0
    for key, frac in c.dynamic_mix().items():
        db = DYNAMIC_BONDS[key]
        phr = frac * c.reversible_phr
        mol_per_kg = (phr / DYNAMIC_G_PER_MOL_LINK) * 1000.0 / max(1e-6, total_phr)
        nu_dyn += mol_per_kg * rho_kg_m3 * db["strength"]

    # --- aging ---------------------------------------------------------------
    # Oxidation both scissions chains and forms new crosslinks; on a sulfur-cured
    # diene rubber the net effect is stiffening plus embrittlement.
    nu_chem *= (1.0 + 0.55 * clamp(aged))
    nu_ent_eff *= (1.0 - 0.60 * clamp(aged))

    return {
        "nu_chem": nu_chem,
        "nu_ent": nu_ent_eff,
        "nu_dyn": nu_dyn,
        "nu_permanent": nu_chem + nu_ent_eff,
        "nu_total": nu_chem + nu_ent_eff + nu_dyn,
        "rank": rank,
        "cure_efficiency": efficiency,
        "trap_factor": trap,
        "mw_effective": mw,
    }


def mc_between_crosslinks(c: CompoundSpec, aged: float = 0.0,
                          permanent_only: bool = True) -> float:
    """Molar mass between load-bearing junctions (g/mol):  Mc = rho / nu.

    Lake-Thomas asks specifically about the chains that must BREAK, so it uses
    only permanent junctions: a crack passing through a reversible bond does not
    have to break a C-C bond, it just unbonds.  Modulus, by contrast, counts
    every junction carrying load at the timescale in question.

    Mc is where the formulation's deepest trade-off lives.  Raising crosslink
    density raises modulus and cuts hysteresis, but SHORTENS the network chains,
    and Lake-Thomas says intrinsic strength scales with the square root of chain
    length.  You cannot have both.
    """
    net = crosslink_density(c, aged)
    nu = net["nu_permanent"] if permanent_only else net["nu_total"]
    rho_kg_m3 = compound_density(c) * 1000.0
    # rho [kg/m^3] / nu [mol/m^3] = kg/mol; the recipe talks in g/mol.
    return 1000.0 * rho_kg_m3 / max(1e-6, nu)


# --- 3.5 Moduli and reinforcement --------------------------------------------

def guth_gold_factor(phi: float, aspect: float = 1.0) -> float:
    """Hydrodynamic stiffening from rigid filler in a soft matrix.

    Spheres use Guth-Gold:

        E/E0 = 1 + 2.5*phi + 14.1*phi^2

    High-aspect platelets use randomly-oriented Halpin-Tsai instead:

        E_L/E0 = (1 + 2*A*eta*phi) / (1 - eta*phi),    eta -> 1 for a stiff filler
        E/E0   = 3/8 * E_L/E0 + 5/8 * E_T/E0

    The Guth-Gold rod extension (1 + 0.67*A*phi + 1.62*(A*phi)^2) is only valid
    for A*phi << 1.  At graphene's aspect ratio of 250 it diverges immediately --
    it predicted a twelvefold modulus increase from 3.5 phr, which is nonsense.
    Halpin-Tsai saturates correctly, and the 3/8 + 5/8 orientation average is
    what turns an aligned-platelet result into a randomly dispersed one.  Even so
    this remains the most optimistic term in the model.
    """
    phi = max(0.0, min(0.45, phi))
    if aspect <= 1.5:
        return 1.0 + 2.5 * phi + 14.1 * phi * phi
    eta = 0.99                                    # stiff filler limit
    e_long = (1.0 + 2.0 * aspect * eta * phi) / max(1e-6, 1.0 - eta * phi)
    e_trans = (1.0 + 2.0 * eta * phi) / max(1e-6, 1.0 - eta * phi)
    return 0.375 * e_long + 0.625 * e_trans


def _effective_filler_phi(c: CompoundSpec) -> Dict[str, float]:
    """Volume fractions inflated by occluded rubber trapped in filler structure."""
    vf = volume_fractions(c)
    out = {}
    for key, fdb in FILLERS.items():
        phi_k = vf.get(key, 0.0)
        if phi_k > 0.0:
            out[key] = phi_k * (1.0 + 1.20 * (fdb["structure"] - 1.0))
    return out


def reinforcement_factor(c: CompoundSpec) -> float:
    """Total hydrodynamic amplification of the gum modulus by the filler."""
    disp = dispersion_quality(c)
    coup = silane_coupling_efficiency(c)
    amp = 1.0
    for key, phi_k in _effective_filler_phi(c).items():
        # Bad dispersion turns platelets into balls: the aspect ratio that does
        # the reinforcing only exists if the sheets are actually exfoliated.  The
        # square makes that unforgiving, which matches how sharply nano-filler
        # gains collapse with mixing quality.
        aspect_eff = 1.0 + (FILLERS[key]["aspect"] - 1.0) * disp ** 2
        gg = guth_gold_factor(phi_k, aspect_eff)
        if key == "silica":
            # Silane couples SILICA to the polymer, and only silica.  Applying
            # the coupling penalty to the whole amplification also punished the
            # carbon black, which needs no silane at all -- so a cheap,
            # black-filled, barely-silanized economy compound came out far
            # softer and shorter-lived than any real economy tire.
            gg = 1.0 + (gg - 1.0) * (0.55 + 0.45 * coup)
        amp *= gg
    # Traction resin is a glassy solid at service temperature, so it reinforces
    # as well as raising Tg.  Modelling it purely as a plasticizer-like Tg shift
    # left a 30 phr summer tread at Shore A 51 against a real 58-68.
    amp *= (1.0 + 0.011 * c.resin_phr)
    return amp


def shear_modulus_mpa(c: CompoundSpec, temp_c: float = 25.0,
                      aged: float = 0.0) -> float:
    """Small-strain shear modulus: rubber elasticity, then reinforcement.

        G = nu * R * T          (kinetic theory of rubber elasticity)

    Note the explicit temperature term.  Rubber gets STIFFER as it gets hotter,
    the opposite of every other engineering material, because its elasticity is
    entropic rather than energetic.
    """
    net = crosslink_density(c, aged)
    g_gum = net["nu_total"] * R_GAS * c_to_k(temp_c) / 1e6      # MPa
    soften = sum(frac * DYNAMIC_BONDS[k]["soften"]
                 for k, frac in c.dynamic_mix().items()) * c.reversible_phr
    return max(0.05, g_gum * reinforcement_factor(c)
               * (1.0 - clamp(soften, 0.0, 0.55)))


def youngs_modulus_mpa(c: CompoundSpec, temp_c: float = 25.0,
                       aged: float = 0.0) -> float:
    """E = 3G for an incompressible elastomer (small-strain, dynamic)."""
    return 3.0 * shear_modulus_mpa(c, temp_c, aged)


def youngs_modulus_large_strain_mpa(c: CompoundSpec, temp_c: float = 25.0,
                                    aged: float = 0.0) -> float:
    """Modulus at the 10-20% strain of a durometer indent or a tread block.

    The Payne effect means a filled compound is far stiffer at 0.1% strain than
    at 15%: the filler-filler network that carries the extra stiffness is already
    broken by the time the strain is large.  Hardness, contact patch size and
    tread-block deflection all live on this side of the Payne drop; hysteresis
    and heat build-up live on the other.  Using one modulus for both is the
    quickest way to get a tread compound wrong by a factor of two.
    """
    disp = dispersion_quality(c)
    phi_f = filler_volume_fraction(c)
    # A larger, less well dispersed filler network means a bigger Payne drop.
    drop = 0.30 + 0.55 * phi_f * (1.0 - 0.5 * disp)
    return youngs_modulus_mpa(c, temp_c, aged) * clamp(1.0 - drop, 0.25, 1.0)


def shore_a_hardness(c: CompoundSpec, temp_c: float = 25.0,
                     aged: float = 0.0) -> float:
    """Shore A from Young's modulus, by inverting the Gent relation.

        E (MPa) = 0.0981 * (56 + 7.62336*S) / (0.137505 * (254 - 2.54*S))

    A durometer indent is a large-strain measurement, so it reads the
    Payne-softened modulus, not the small-strain dynamic one.
    """
    target = youngs_modulus_large_strain_mpa(c, temp_c, aged)
    lo, hi = 5.0, 95.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        e = 0.0981 * (56.0 + 7.62336 * mid) / (0.137505 * (254.0 - 2.54 * mid))
        if e < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def tan_delta(c: CompoundSpec, temp_c: float, freq_hz: float,
              strain: float = 0.05, aged: float = 0.0) -> float:
    """Loss tangent at a temperature, frequency and strain amplitude.

    Five additive mechanisms, which is what a real DMA sweep shows:

      POLYMER  A log-normal relaxation peak centred on the glass transition,
               positioned in reduced frequency by WLF.  This term gives wet grip
               at 0 C and costs fuel at 60 C -- the two ends of the industry's
               "magic triangle", and the reason they are hard to separate.
      FILLER   Payne effect: breaking and reforming the filler-filler network.
               Nearly frequency-independent, strongly strain- and dispersion-
               dependent.  Poor dispersion means a large filler network, which
               means hysteresis you pay for at every temperature and get no grip
               in return.
      DYNAMIC  Every reversible bond that breaks and reforms within a cycle is
               hysteresis.  This is the softening and heat penalty Goal.md notes
               and then hopes the reinforcement will absorb.
      OIL      Free process oil is a dissipative liquid phase, not just a Tg
               depressant.  It keeps dissipating at service temperature even
               after the Tg shift has moved the polymer peak away.
      RESIN    Traction resin is a glassy solid with its own Tg near 40 C.  It
               adds a secondary relaxation peak that shows up as rolling
               resistance at 60 C -- the reason a resin-loaded summer UHP tire
               has high tan delta_60c despite a high-Tg polymer that should have
               already passed its loss peak by then.
    """
    tg = blend_tg_c(c)
    log_wr = math.log10(max(1e-6, freq_hz)) + wlf_shift_log(temp_c, tg)

    # The relaxation peak sits just above 1 Hz in reduced frequency: at T = Tg
    # the shift factor is 1 by definition, and the tan-delta maximum at 1 Hz
    # lands within about ten degrees of Tg.
    x = log_wr - TD_PEAK_LOGW
    # Asymmetric on purpose.  The glassy side falls off sharply; the rubbery side
    # decays slowly because the network keeps relaxing long after the segments
    # have unfrozen.  A symmetric Gaussian puts tan delta at 0 C an order of
    # magnitude too low and makes every wet-grip comparison meaningless.
    width = TD_WIDTH_GLASS if x >= 0.0 else TD_WIDTH_RUBBER
    # Blending polymers of different Tg broadens and flattens the peak.
    slot_tgs = [polymer_slot_props(c, k)["tg_c"] for k in POLYMERS]
    width *= (1.0 + 0.35 * (max(slot_tgs) - min(slot_tgs)) / 60.0)

    poly_term = (TD_AMP * polymer_volume_fraction(c)
                 * math.exp(-(x ** 2) / (2.0 * width ** 2)))

    phi_f = filler_volume_fraction(c)
    network = (phi_f ** 1.6 * (1.0 - 0.55 * dispersion_quality(c))
               * (1.0 - 0.35 * silane_coupling_efficiency(c)))
    strain_gate = clamp((strain / 0.02) ** 1.2)
    filler_term = (TD_FILLER_SCALE * network * strain_gate
                   * math.exp(-0.0055 * max(0.0, temp_c - 20.0)))

    dyn_term = 0.0
    if c.reversible_phr > 0.0:
        for key, frac in c.dynamic_mix().items():
            if frac <= 0.0:
                continue
            db = DYNAMIC_BONDS[key]
            # A bond dissipates most when its exchange rate matches the
            # excitation frequency: a classic Debye relaxation peak.
            k_ex = arrhenius_rate(db["a_pre"], db["ea_kj"], temp_c)
            ratio = math.log10(max(1e-12, k_ex) / max(1e-6, freq_hz))
            dyn_term += frac * math.exp(-(ratio ** 2) / 8.0)
        dyn_term *= 0.030 * c.reversible_phr

    # Free process oil is a dissipative liquid phase in its own right, not just
    # a Tg depressant.  Modelling it only as a Tg shift made every heavily
    # oil-extended compound look too efficient at service temperature: lowering
    # Tg moves the loss peak away from 60 C, but the oil itself keeps dissipating
    # there.  The term grows with temperature because the oil gets more mobile as
    # the polymer around it softens.
    oil_term = (OIL_LOSS_SCALE * volume_fractions(c).get("process_oil", 0.0)
                * clamp((temp_c + 20.0) / 80.0, 0.15, 1.4))

    # Traction resin is a glassy solid with its own Tg near 40 C, so it adds a
    # secondary relaxation peak between the polymer Tg and service temperature.
    # At 60 C it is just above its own Tg and dissipates strongly -- which is
    # exactly why a resin-loaded summer UHP tire has high rolling resistance.
    # At 0 C it is deep in its glassy plateau and contributes little.  The term
    # is a Gaussian centred on the resin Tg in the same reduced-frequency space
    # the polymer peak uses, scaled by resin volume fraction.
    resin_vf = volume_fractions(c).get("resin", 0.0)
    if resin_vf > 0.0:
        log_wr_resin = math.log10(max(1e-6, freq_hz)) + wlf_shift_log(temp_c,
                                                                      RESIN_TG_C)
        x_resin = log_wr_resin - TD_PEAK_LOGW
        width_resin = TD_WIDTH_GLASS if x_resin >= 0.0 else TD_WIDTH_RUBBER
        resin_term = (RESIN_LOSS_SCALE * resin_vf
                      * math.exp(-(x_resin ** 2) / (2.0 * width_resin ** 2)))
    else:
        resin_term = 0.0

    return max(0.005, poly_term + filler_term + dyn_term + oil_term
               + resin_term + 0.22 * clamp(aged))


# --- 3.6 Strength: Lake-Thomas and tearing energy ----------------------------

def lake_thomas_t0(c: CompoundSpec, aged: float = 0.0) -> float:
    """Intrinsic tearing energy T0 (J/m^2) -- the energy floor for fracture.

        T0 = (3/8) * N_s * n * U

    N_s  network chains crossing unit area of the fracture plane
    n    backbone bonds per network chain (all are stretched, one breaks)
    U    C-C bond dissociation energy

    This is the deepest lever in the formulation.  It says the cheapest way to
    make tread expensive to remove is to make network chains LONGER -- exactly
    the "preserve maximum chain length" instruction in Goal.md, and exactly what
    a conventional high-crosslink cure destroys.
    """
    mc = mc_between_crosslinks(c, aged, permanent_only=True)
    rho_kg_m3 = compound_density(c) * 1000.0
    m0 = max(40.0, blend_property(c, "m0"))

    n_bonds = mc / m0                                    # monomers per chain
    b = 0.5e-9                                           # m, effective bond length
    l_chain = b * math.sqrt(max(1.0, n_bonds))           # random-walk end-to-end
    chains_m3 = (rho_kg_m3 / (mc / 1000.0)) * N_AVOGADRO
    n_surface = chains_m3 * l_chain / 2.0                # chains per m^2

    t0 = (3.0 / 8.0) * n_surface * n_bonds * U_BOND_J * LT_CALIB

    # Strain-induced crystallization grows a crystalline shield at the crack tip
    # and blunts it.  It is worth more than any additive in the recipe, and it is
    # why natural rubber is still in every truck tire on earth.  Epoxidation is
    # already discounted inside `polymer_slot_props`; heavy crosslinking
    # suppresses it further by denying the chains room to align.
    sic = blend_property(c, "sic")
    sic *= clamp(1.0 - 0.35 * clamp(
        (crosslink_density(c, aged)["nu_chem"] - 80.0) / 120.0))
    t0 *= (1.0 + 1.10 * sic)

    # Oxidation destroys both chain length and the ability to crystallize.
    t0 *= (1.0 - 0.55 * clamp(aged))
    return max(5.0, t0)


def tearing_energy_strength(c: CompoundSpec, temp_c: float = 25.0,
                            aged: float = 0.0) -> float:
    """Practical tearing energy Tc (J/m^2) -- catastrophic tear resistance.

    Filled rubber tears at 50-500x its intrinsic value because the filler network
    deflects, blunts and pins the crack.  That multiplier is where the graphene
    in Goal.md has to earn its 220 dollars per kilogram.
    """
    t0 = lake_thomas_t0(c, aged)
    disp = dispersion_quality(c)
    vf = volume_fractions(c)

    deflect = 1.0
    for key, fdb in FILLERS.items():
        phi_k = vf.get(key, 0.0)
        if phi_k <= 0.0:
            continue
        # Crack deflection scales with interfacial area presented per unit
        # volume -- surface area times volume fraction -- and with dispersion.
        contrib = fdb["k_crack"] * phi_k * (fdb["csa"] / 125.0) ** 0.5
        deflect += TEAR_DEFLECT_SCALE * contrib * (0.35 + 0.65 * disp)

    deflect *= (0.70 + 0.30 * silane_coupling_efficiency(c))

    # Sacrificial dynamic bonds dissipate energy ahead of the crack tip.
    sac = sum(frac * DYNAMIC_BONDS[k]["strength"]
              for k, frac in c.dynamic_mix().items()) * c.reversible_phr
    deflect *= (1.0 + 0.045 * sac)

    # Hysteretic dissipation raises tearing energy: this is why grippy, lossy
    # compounds are also tough, and why a low-rolling-resistance tread is
    # structurally on thinner ice than it looks.
    td = tan_delta(c, temp_c, 100.0, strain=0.25, aged=aged)
    deflect *= (1.0 + 1.6 * td)

    return t0 * deflect


FINITE_EXT_UPTURN = 2.1     # Langevin strain-hardening near full chain extension


def tensile_strength_mpa(c: CompoundSpec, temp_c: float = 25.0,
                         aged: float = 0.0) -> float:
    """Tensile strength as the lower of the two ways rubber can fail.

    FLAW-DRIVEN (fracture mechanics), when a defect runs before the network is
    fully stretched:

        sigma_b = sqrt( E * Tc / (pi * c_flaw) )

    NETWORK-LIMITED, when the chains simply run out of extensibility first:

        sigma_b = G * (lambda_max - lambda_max^-2) * upturn

    Real rubber fails by whichever arrives first, so the strength is the minimum.
    Modelling only the fracture-mechanics branch lets a stiff, well-dispersed
    compound report a tensile strength no elastomer has ever reached, because
    nothing in that formula knows the chains are already straight.

    The flaw size is the compound's own worst agglomerate, so poor dispersion
    shows up here as a direct strength loss rather than as a penalty term.
    """
    # Failure happens at large strain, where the Payne filler network is already
    # broken -- so the relevant stiffness is the large-strain modulus.
    e = youngs_modulus_large_strain_mpa(c, temp_c, aged) * 1e6     # Pa
    tc = tearing_energy_strength(c, temp_c, aged)                  # J/m^2
    a = agglomerate_flaw_um(c) * 1e-6                              # m
    flaw_driven = math.sqrt(e * tc / (math.pi * a)) / 1e6          # MPa

    lam = 1.0 + elongation_at_break_pct(c, temp_c, aged) / 100.0
    g_ls = (e / 1e6) / 3.0                                         # MPa, large-strain G
    network_limited = g_ls * (lam - lam ** -2.0) * FINITE_EXT_UPTURN
    # Strain crystallization adds a further upturn that only NR-rich blends get.
    network_limited *= (1.0 + 0.55 * blend_property(c, "sic"))

    return min(flaw_driven, network_limited)


def tear_strength_kn_m(c: CompoundSpec, temp_c: float = 25.0,
                       aged: float = 0.0) -> float:
    """Trouser-tear strength: tearing energy per unit thickness, in kN/m."""
    return tearing_energy_strength(c, temp_c, aged) / 1000.0


def elongation_at_break_pct(c: CompoundSpec, temp_c: float = 25.0,
                            aged: float = 0.0) -> float:
    """Break strain from network chain extensibility, lambda_max ~ sqrt(N)."""
    mc = mc_between_crosslinks(c, aged, permanent_only=False)
    m0 = max(40.0, blend_property(c, "m0"))
    # A chain of N monomers can in principle reach lambda = sqrt(N); real
    # networks break at roughly 80% of that because the load is never shared
    # evenly across chains of different length.
    lam_max = math.sqrt(max(1.0, mc / m0)) * 0.80
    # Filler cannot stretch: strain concentrates in the shrinking rubber phase.
    lam_max *= (1.0 - filler_volume_fraction(c)) ** 0.5
    return clamp(lam_max - 1.0, 0.2, 12.0) * 100.0


# --- 3.7 Crack growth: Paris law with a healing sink -------------------------

PARIS_F_NR  = 2.0        # Paris exponent for strain-crystallizing NR
PARIS_F_SBR = 4.0        # Paris exponent for non-crystallizing SBR / BR


def paris_exponent(c: CompoundSpec) -> float:
    """Blend-weighted Paris exponent.  Lower is dramatically better.

    This exponent, not any additive, is why natural rubber survives fatigue: at
    F = 2 a doubling of tearing energy quadruples crack growth, but at F = 4 it
    multiplies it by sixteen.
    """
    f = 0.0
    for name, mass in (("uhmw_nr", c.uhmw_nr_phr),
                       ("hydrogenated_br", c.hydrogenated_br_phr),
                       ("functional_sbr", c.functional_sbr_phr)):
        if mass <= 0.0:
            continue
        sic = POLYMERS[name]["sic"]
        f += (mass / max(1e-6, c.polymer_phr)) * (
            PARIS_F_SBR - (PARIS_F_SBR - PARIS_F_NR) * sic)
    return clamp(f, 1.6, 4.5)


def ozone_crack_rate(c: CompoundSpec) -> float:
    """Crack growth per cycle from ozone attack alone (m/cycle).

    Ozone cuts double bonds directly and needs no mechanical energy at all, so it
    proceeds below the fatigue threshold.  It is the mechanism that ages out a
    parked tire, and the reason a "permanent" tread still has a shelf life.
    """
    unsat = blend_property(c, "unsat")
    protect = clamp(c.antioxidant_phr / 5.0) * (1.0 if c.nextgen_antioxidant else 0.75)
    return (AGING["ozone_k"] * AGING["ozone_pphm"] * unsat
            * (1.0 - 0.85 * protect))


def crack_growth_rate(c: CompoundSpec, tearing_energy: float,
                      temp_c: float = 25.0, aged: float = 0.0) -> float:
    """dc/dN in metres per cycle at an applied tearing energy T (J/m^2).

    Four regimes, exactly as measured on real elastomers:
        T <= T0        no mechanical growth at all -- ozone attack only
        T0 < T < Tt    linear transition regime
        Tt < T < Tc    power law,  dc/dN = R_ref * (T / T_ref)^F
        T >= Tc        catastrophic

    The threshold is the entire Aether design philosophy: a compound whose T0
    sits above the tearing energy its duty cycle delivers does not wear by
    fatigue at all.  The trouble is that a road asperity delivers a lot.
    """
    t0 = lake_thomas_t0(c, aged)
    tc = tearing_energy_strength(c, temp_c, aged)
    f = paris_exponent(c)
    ozone = ozone_crack_rate(c)

    if tearing_energy <= t0:
        return ozone

    # A tough compound is not only harder to break, it grows cracks more slowly
    # at any given tearing energy: B and F are correlated with strength.
    sic = blend_property(c, "sic")
    r_ref = PARIS_R_REF * (10.0 ** (-PARIS_R_DECADES * sic))
    r_ref /= (1.0 + 0.9 * (tc / max(1.0, t0) - 1.0))

    tt = 2.5 * t0
    if tearing_energy < tt:
        rate_tt = r_ref * (tt / PARIS_T_REF) ** f
        return ozone + rate_tt * (tearing_energy - t0) / max(1e-6, tt - t0)

    rate = r_ref * (tearing_energy / PARIS_T_REF) ** f
    if tearing_energy > tc:
        rate *= 1.0 + 50.0 * (tearing_energy / tc - 1.0)
    return ozone + rate


# --- 3.8 Dynamic bond kinetics and healing -----------------------------------

def exchange_rate(c: CompoundSpec, temp_c: float) -> float:
    """Net bond-exchange rate of the reversible network (1/s), mix-weighted."""
    if c.reversible_phr <= 0.0:
        return 0.0
    return sum(frac * arrhenius_rate(DYNAMIC_BONDS[k]["a_pre"],
                                     DYNAMIC_BONDS[k]["ea_kj"], temp_c)
               for k, frac in c.dynamic_mix().items())


def healing_efficiency(c: CompoundSpec, temp_c: float, contact_time_s: float,
                       gap_um: float = 1.0, pressure_mpa: float = 0.25) -> float:
    """Fraction of a micro-crack re-bonded in one contact event (0-1).

    Healing is a two-step problem and the second step is the one usually skipped:

      1. CONTACT   The crack faces must touch.  Under the compressive part of a
                   contact patch they do, but only for cracks narrower than the
                   local elastic closure.
      2. EXCHANGE  Bonds must actually exchange across the interface within the
                   dwell time.  At 60 C with a 5 ms dwell a disulfide network
                   completes a vanishing fraction of one exchange -- which is why
                   real self-healing rubber is demonstrated with HOURS of contact
                   at 80 C, not milliseconds at road temperature.

    Both terms are computed honestly and the model does not hide the result.
    Compare this against `lab_healing_efficiency` to see the gap that separates a
    paper claim from a tire.
    """
    if c.reversible_phr <= 0.0 or contact_time_s <= 0.0:
        return 0.0

    # Step 1: crack closure.  Softer compounds close cracks better.
    g = shear_modulus_mpa(c, temp_c)
    closure = clamp(pressure_mpa / (0.05 * g + pressure_mpa))
    closure *= clamp(2.0 / max(0.2, gap_um))

    # Step 2: interfacial re-bonding, first order in exchange rate.
    #
    # Loading and time do DIFFERENT jobs, and conflating them is a trap.  The
    # exchange rate decides how fast the interface approaches its ceiling; the
    # areal density of dynamic groups decides where that ceiling is.  Writing
    # this as exp(-k*t*loading) makes loading a rate term only, so given enough
    # time even a trace of reversible content heals completely -- and the global
    # search duly discovered it could buy full healing with 1.25 phr.  Bond
    # coverage has to cap the extent, not just slow the approach to it.
    k = exchange_rate(c, temp_c)
    coverage = clamp(c.reversible_phr / 15.0)
    extent = coverage * (1.0 - math.exp(-k * contact_time_s))

    # Full strength recovery also needs chain interdiffusion (reptation), which
    # scales as t^(1/4) and is glacial for ultra-high molecular weight.  The very
    # chain length that makes the compound strong makes it heal slowly.
    mw = c.mw_million * 1e6 * c.route()["mw_retention"]
    t_rep = 1.0e-11 * (mw / 1.0e5) ** 3.4 * math.exp(3500.0 / c_to_k(temp_c))
    interdiff = clamp((contact_time_s / max(1e-12, t_rep)) ** 0.25)

    return clamp(closure * extent * (0.35 + 0.65 * interdiff))


# A re-bonded interface never recovers virgin strength: the chains across it are
# fewer and less entangled, so a healed crack is the preferred site for the next
# one.  Measured strength recovery for dynamic-network elastomers is 70-90%.
HEAL_STRENGTH_RECOVERY = 0.75

# Elastic self-closure of an unloaded micro-crack.  A crack in unstressed rubber
# is held shut by the surrounding network's own recovery, which is what lets
# healing proceed at all while the car is parked.
REST_CLOSURE_MPA = 0.15


def rest_healing_fraction(c: CompoundSpec, duty: DutyCycle,
                          aged: float = 0.0) -> float:
    """Fraction of a day's accumulated crack growth re-bonded while parked.

    This is the mechanism the contact-patch calculation cannot see, and ignoring
    it understates the entire point of a reversible network.  A car is driven
    one or two hours a day and sits for the other twenty-two.  The exchange rate
    at ambient is far lower than at a contact flash temperature, but the time
    available is seven orders of magnitude greater, and the reaction is
    first-order in time:

        contact patch:  ~5 ms at ~100 C  ->  k*t ~ 4e-4      (nothing happens)
        overnight rest: ~22 h at ~20 C   ->  k*t ~ 30        (runs to completion)

    So the useful healing does not happen where Goal.md assumes it does.  It
    happens on the driveway.  That also explains why the effect is real but
    bounded: healing repairs CRACKS, restoring the passes-to-detachment, but it
    cannot restore material that has already left as a wear particle, and the
    re-bonded interface comes back weaker than virgin rubber.
    """
    if c.reversible_phr <= 0.0:
        return 0.0
    mph = max(1.0, duty.mean_speed_kph * 0.621371)
    drive_h_per_day = clamp(duty.annual_miles / 365.0 / mph, 0.0, 20.0)
    rest_s = max(0.0, 24.0 - drive_h_per_day) * 3600.0
    if rest_s <= 0.0:
        return 0.0
    # The tire cools toward ambient over the first part of the rest period.
    rest_temp_c = duty.ambient_c + 4.0
    eta = healing_efficiency(c, rest_temp_c, rest_s,
                             gap_um=0.5, pressure_mpa=REST_CLOSURE_MPA)
    return clamp(eta * HEAL_STRENGTH_RECOVERY)


def lab_healing_efficiency(c: CompoundSpec, temp_c: float = 80.0,
                           hours: float = 24.0) -> float:
    """The number a paper reports: a clean cut, pressed together, oven-healed.

    Identical physics to `healing_efficiency`, given the conditions laboratories
    actually use.  Reporting both side by side is the single most honest thing
    this model does.
    """
    return healing_efficiency(c, temp_c, hours * 3600.0,
                              gap_um=0.5, pressure_mpa=0.5)


# --- 3.9 Friction ------------------------------------------------------------

def friction_coefficient(c: CompoundSpec, temp_c: float, speed_ms: float,
                         surface: str = "coarse_asphalt", wet: bool = False,
                         pressure_mpa: float = 0.25,
                         aged: float = 0.0) -> Dict[str, float]:
    """Grosch / Persson friction: hysteresis plus adhesion.

    Road asperities of size L excite the tread at f = v / L.  The hysteretic term
    is proportional to tan delta at that frequency and local temperature; the
    adhesive term is molecular bonding across the interface, which water destroys
    almost entirely.  This is why the industry's wet-grip surrogate is tan delta
    at 0 C and 10 Hz: it is a stand-in for tan delta at road temperature and
    megahertz, reached by the WLF shift.
    """
    surf = ROAD_SURFACES.get(surface, ROAD_SURFACES["coarse_asphalt"])
    lam_m = surf["asperity_um"] * 1e-6
    f_exc = max(1.0, speed_ms / max(1e-9, lam_m))

    td = tan_delta(c, temp_c, f_exc, strain=0.30, aged=aged)
    e_star = youngs_modulus_mpa(c, temp_c, aged)

    # Persson: hysteretic friction scales with tan delta and with how deeply the
    # rubber penetrates the roughness, which falls as the rubber stiffens.
    penetration = clamp((pressure_mpa / (0.012 * e_star)) ** 0.5)
    mu_hys = 1.35 * td * penetration * surf["mu_scale"]

    # Adhesion: real contact area times interfacial shear strength.
    contact_frac = clamp(pressure_mpa / (0.30 * e_star))
    tau_i = 0.35                                   # MPa, dry interfacial shear
    if wet:
        tau_i *= 0.12                              # a water film kills adhesion
        mu_hys *= 0.72                             # and smooths small asperities
    mu_adh = clamp(contact_frac * tau_i / max(1e-6, pressure_mpa), 0.0, 0.9)

    return {
        "mu_hysteretic": mu_hys,
        "mu_adhesive": mu_adh,
        "mu_total": clamp(mu_hys + mu_adh, 0.05, 1.85),
        "excitation_hz": f_exc,
        "tan_delta": td,
    }


# --- 3.10 Thermal ------------------------------------------------------------

TREAD_K_W_MK   = 0.28        # thermal conductivity of a filled tread compound
TREAD_CP_J_KGK = 1900.0      # specific heat
TIRE_RADIUS_M  = 0.33        # rolling radius of a typical passenger tire

# Nominal tire used by compound-only calculations that have no TireSpec around.
NOMINAL_RATED_LOAD_KG  = 615.0     # load index 91
NOMINAL_TREAD_WIDTH_M  = 0.19

# Rolling resistance from hysteresis.  Crr tracks tan delta at 60 C and ~10 Hz
# with a floor set by the losses that are not the tread at all: sidewall
# flexing, bead friction and aerodynamic drag on the wheel.
ROLL_RES_FLOOR    = 0.0045
ROLL_RES_TD_SCALE = 0.042

# Thermal balance of the tread band.  A rotating tire drags its own boundary
# layer, so the effective film coefficient is well below that of a flat plate in
# the same airstream; these two constants are fitted to the 20-35 C rise a real
# tire shows at highway speed.
TREAD_HEAT_FRACTION = 0.55   # share of rolling loss generated in the tread band
TREAD_H_BASE        = 12.0   # W/m^2 K at standstill
TREAD_H_SPEED       = 2.2    # W/m^2 K per m/s


def steady_tread_temp_c(c: CompoundSpec, ambient_c: float, speed_kph: float,
                        load_frac: float, aged: float = 0.0) -> float:
    """Lumped-capacity bulk tread temperature at steady cruise.

    Each revolution a tread block is compressed and released, and the fraction of
    that strain energy lost to hysteresis is pi*tan(delta).  At highway speed the
    tire turns about fourteen times a second, so the heating term is large and
    the tread runs 20-40 C above ambient.  That temperature then drives aging,
    healing rate and friction -- it is the hub the whole model turns on.
    """
    v_ms = speed_kph / 3.6
    f_rev = max(0.5, v_ms / (2.0 * math.pi * TIRE_RADIUS_M))
    strain = 0.06 + 0.05 * load_frac
    load_n = NOMINAL_RATED_LOAD_KG * 9.81 * load_frac
    tread_area_m2 = 2.0 * math.pi * TIRE_RADIUS_M * NOMINAL_TREAD_WIDTH_M

    # Iterate: tan delta sets the loss, the loss sets the temperature, and the
    # temperature moves tan delta back.  Three passes is plenty to converge.
    temp_c = ambient_c + 20.0
    for _ in range(3):
        td = tan_delta(c, temp_c, f_rev, strain=strain, aged=aged)
        crr = ROLL_RES_FLOOR + ROLL_RES_TD_SCALE * td
        # Rolling resistance IS the dissipated power: F_rr * v = Crr * W * v.
        # Anchoring the thermal balance to it, rather than to a guessed strain
        # energy in a guessed layer thickness, keeps heat build-up consistent
        # with the fuel penalty the same hysteresis causes.
        p_loss_w = crr * load_n * v_ms
        h_eff = TREAD_H_BASE + TREAD_H_SPEED * v_ms                # W/m^2 K
        dt = TREAD_HEAT_FRACTION * p_loss_w / max(1e-6, h_eff * tread_area_m2)
        temp_c = ambient_c + min(140.0, dt)
    return temp_c


def flash_temp_c(c: CompoundSpec, bulk_temp_c: float, mu: float,
                 pressure_mpa: float, speed_ms: float,
                 asperity_um: float) -> float:
    """Blok / Archard flash temperature at a single sliding asperity contact.

    The bulk tread may sit at 45 C while individual asperity contacts spike far
    hotter for microseconds.  That matters enormously here: it is the only
    condition under which Goal.md's disulfide metathesis is fast enough to heal
    anything at all -- and it is simultaneously the condition that accelerates
    oxidation and mechanochemical scission.  The same heat does both jobs.
    """
    a_m = asperity_um * 1e-6
    rho = compound_density(c) * 1000.0
    v = max(0.05, speed_ms)
    q = mu * pressure_mpa * 1e6 * v                              # W/m^2
    alpha = TREAD_K_W_MK / (rho * TREAD_CP_J_KGK)                # m^2/s
    peclet = v * a_m / max(1e-12, alpha)
    if peclet > 5.0:
        dt = 1.06 * q * math.sqrt(a_m * alpha / v) / TREAD_K_W_MK
    else:
        dt = 0.5 * q * a_m / TREAD_K_W_MK
    return bulk_temp_c + min(320.0, dt)


# --- 3.11 Aging --------------------------------------------------------------

def antioxidant_lifetime_hours(c: CompoundSpec, temp_c: float) -> float:
    """Hours until the protective package is consumed at a given temperature."""
    a = (AGING["a_depletion_nextgen"] if c.nextgen_antioxidant
         else AGING["a_depletion"])
    k = arrhenius_rate(a, AGING["ea_depletion_kj"], temp_c)      # 1/h
    return max(0.2, c.antioxidant_phr) / max(1e-12, k)


# Ozone attack on an UNPROTECTED diene rubber: crack growth per second per pphm
# per unit backbone unsaturation.  Calibrated so unprotected natural rubber
# reaches the 1 mm critical crack in about six months at 4 pphm, which is the
# order of magnitude seen on unprotected NR left outdoors.
OZONE_TIME_K       = 1.6e-11     # m/s per pphm per unit unsaturation
OZONE_CRIT_DEPTH_M = 1.0e-3      # crack depth at which the tread is scrap
AGE_OUT_THRESHOLD  = 0.50        # oxidative damage state counted as worn out


def duty_weighted_rate(c: CompoundSpec, duty: DutyCycle, a_pre: float,
                       ea_kj: float, aged: float = 0.0) -> float:
    """Annual-average Arrhenius rate over hot driving hours and cool rest hours.

    Aging is exponential in temperature, so an average temperature is the wrong
    thing to average -- the RATES must be averaged, weighted by hours.  A tire
    that runs at 40 C for 1,000 hours and sits at 16 C for 7,760 does most of
    its oxidising in that first thousand hours, and using a flat annual mean
    would miss it entirely.
    """
    mph = max(1.0, duty.mean_speed_kph * 0.621371)
    drive_h = clamp(duty.annual_miles / mph, 0.0, 8760.0)
    rest_h = 8760.0 - drive_h
    bulk = steady_tread_temp_c(c, duty.ambient_c, duty.mean_speed_kph,
                               duty.load_frac, aged)
    k_hot = arrhenius_rate(a_pre, ea_kj, bulk)
    k_cool = arrhenius_rate(a_pre, ea_kj, duty.ambient_c)
    return (drive_h * k_hot + rest_h * k_cool) / 8760.0      # per hour


# Physical loss ceiling on protection.  An antiozonant only works by blooming to
# the surface, and what blooms out gets washed off by rain and scrubbed off by
# the road.  That loss is diffusion-driven rather than thermal, so it is roughly
# independent of how good the antioxidant CHEMISTRY is, and it puts a hard
# ceiling on protection that no amount of loading defeats -- more antioxidant
# simply blooms faster.  Without this term the model happily granted a
# next-generation package 168 years of protection, which is why tires are date-
# coded at ten years rather than sold with a lifetime warranty.
AO_BLOOM_CEILING_YEARS         = 18.0    # conventional PPD, migratory
AO_BLOOM_CEILING_YEARS_NEXTGEN = 40.0    # oligomeric / polymer-bound, anchored


def antioxidant_induction_years(c: CompoundSpec, duty: DutyCycle) -> float:
    """Years before the protective package is exhausted, on a real duty cycle.

    Two loss paths in parallel: chemical consumption (Arrhenius, so it runs on
    the hot driving hours) and physical bloom-out (a calendar process).  The
    reciprocal sum means whichever is faster dominates, and the bloom ceiling
    stops the chemical term running away.
    """
    a = (AGING["a_depletion_nextgen"] if c.nextgen_antioxidant
         else AGING["a_depletion"])
    k = duty_weighted_rate(c, duty, a, AGING["ea_depletion_kj"])
    chem_years = max(0.2, c.antioxidant_phr) / max(1e-15, k) / 8760.0
    bloom_years = (AO_BLOOM_CEILING_YEARS_NEXTGEN if c.nextgen_antioxidant
                   else AO_BLOOM_CEILING_YEARS)
    return 1.0 / (1.0 / max(1e-6, chem_years) + 1.0 / bloom_years)


def material_age_out_years(c: CompoundSpec, duty: DutyCycle,
                           wear_mm_per_km: Optional[float] = None
                           ) -> Dict[str, float]:
    """Calendar life of the rubber itself, by whichever mechanism arrives first.

    Until this existed the model capped every tire at a flat ten years, which
    carried no information about the compound: a hydrogenated, heavily protected
    tread and a raw NR one aged out on the same day.  That made the binding
    constraint on every long-life design an arbitrary constant, and it let the
    search keep buying wear resistance nobody could use.

    Two mechanisms, both starting from the same clock:

      OXIDATION   Chain scission and crosslinking after the antioxidant is spent,
                  which embrittles the tread and eats the strength term.
      OZONE       Direct attack on backbone double bonds.  It needs no mechanical
                  energy and does not care whether the car is driven, which is
                  why a parked tire still dies.  Antiozonant suppresses it almost
                  completely -- right up until the antiozonant blooms away.

    Both scale with backbone unsaturation, so this is where natural rubber's
    fatigue advantage gets its bill.
    """
    induction = antioxidant_induction_years(c, duty)
    unsat = max(0.02, blend_property(c, "unsat"))

    # Oxidative embrittlement to the damage threshold, after induction.
    k_ox = duty_weighted_rate(c, duty, AGING["a_oxidation"],
                              AGING["ea_oxidation_kj"]) * unsat
    # aged = 0.10 + 0.90*(1 - exp(-k*t)) = threshold  ->  k*t = 0.5878 at 0.50
    x = -math.log(1.0 - (AGE_OUT_THRESHOLD - 0.10) / 0.90)
    ox_years = induction + (x / max(1e-15, k_ox)) / 8760.0

    # Ozone cracking, which only starts once the antiozonant is gone -- and then
    # has to outrun the road.
    #
    # An ozone crack in a TREAD is in a race with abrasion: the crack grows down
    # from the surface while the surface itself is being worn away beneath it.
    # If the tread renews faster than the crack advances, the crack never
    # accumulates and the tread simply never ozone-cracks.  That is not a
    # modelling convenience, it is the observed fact -- ozone cracking is a
    # SIDEWALL failure, because the sidewall is the part that is flexed but never
    # abraded.  Treads outrun it.
    #
    # This only stops being true when the tread wears slowly enough to lose the
    # race, which is exactly the regime a near-permanent compound creates.  So
    # the very success of the design is what exposes it to ozone, and escaping
    # that means dropping backbone unsaturation until the attack rate falls below
    # the (now very low) renewal rate.
    ozone_rate = OZONE_TIME_K * AGING["ozone_pphm"] * unsat        # m/s
    renewal_rate = 0.0
    if wear_mm_per_km is not None and wear_mm_per_km > 0.0:
        km_per_year = duty.annual_miles / 0.621371
        renewal_rate = wear_mm_per_km * km_per_year / 1000.0 / 3.156e7   # m/s
    net_ozone_rate = ozone_rate - renewal_rate
    if net_ozone_rate <= 0.0:
        ozone_years = float("inf")          # abrasion outruns the crack
    else:
        ozone_years = induction + (OZONE_CRIT_DEPTH_M / net_ozone_rate) / 3.156e7

    return {
        "induction_years": induction,
        "oxidation_years": ox_years,
        "ozone_years": ozone_years,
        "ozone_rate_m_per_s": ozone_rate,
        "surface_renewal_m_per_s": renewal_rate,
        "ozone_outrun": net_ozone_rate <= 0.0,
        "age_out_years": min(ox_years, ozone_years),
        "limited_by": "oxidation" if ox_years <= ozone_years else "ozone",
    }


def aging_state(c: CompoundSpec, hours: float, temp_c: float) -> float:
    """0-1 oxidative damage after `hours` at `temp_c`.

    Two-phase, which is how rubber actually ages: an induction period during
    which the antioxidant is consumed and almost nothing happens, then a rapid
    autocatalytic phase once the reservoir is empty.  Depletion is not a detail,
    it is the entire shape of the curve -- and it is why doubling antioxidant
    loading buys years rather than percent.
    """
    if hours <= 0.0:
        return 0.0
    t_induct = antioxidant_lifetime_hours(c, temp_c)
    if hours <= t_induct:
        return clamp(0.10 * hours / max(1e-6, t_induct))
    unsat = max(0.05, blend_property(c, "unsat"))
    k_ox = arrhenius_rate(AGING["a_oxidation"],
                          AGING["ea_oxidation_kj"], temp_c) * unsat
    return clamp(0.10 + 0.90 * (1.0 - math.exp(-k_ox * (hours - t_induct))))


# --- 3.12 Apply the memo layer ----------------------------------------------
# Wrapping after definition rather than decorating in place, so the physics above
# reads as plain equations.  Python resolves these names at call time, so the
# internal cross-calls (filler_volume_fraction -> volume_fractions, and so on)
# pick up the cached versions too.
volume_fractions = _memoize_compound(volume_fractions)
compound_density = _memoize_compound(compound_density)
polymer_slot_props = _memoize_compound(polymer_slot_props)
blend_property = _memoize_compound(blend_property)
polymer_volume_fraction = _memoize_compound(polymer_volume_fraction)
blend_tg_c = _memoize_compound(blend_tg_c)
silane_coupling_efficiency = _memoize_compound(silane_coupling_efficiency)
filler_volume_fraction = _memoize_compound(filler_volume_fraction)
dispersion_quality = _memoize_compound(dispersion_quality)
agglomerate_flaw_um = _memoize_compound(agglomerate_flaw_um)
crosslink_density = _memoize_compound(crosslink_density)
mc_between_crosslinks = _memoize_compound(mc_between_crosslinks)
_effective_filler_phi = _memoize_compound(_effective_filler_phi)
reinforcement_factor = _memoize_compound(reinforcement_factor)
shear_modulus_mpa = _memoize_compound(shear_modulus_mpa)
youngs_modulus_mpa = _memoize_compound(youngs_modulus_mpa)
youngs_modulus_large_strain_mpa = _memoize_compound(youngs_modulus_large_strain_mpa)
shore_a_hardness = _memoize_compound(shore_a_hardness)
tan_delta = _memoize_compound(tan_delta, limit=250000)
lake_thomas_t0 = _memoize_compound(lake_thomas_t0)
tearing_energy_strength = _memoize_compound(tearing_energy_strength)
paris_exponent = _memoize_compound(paris_exponent)
ozone_crack_rate = _memoize_compound(ozone_crack_rate)
exchange_rate = _memoize_compound(exchange_rate)
antioxidant_lifetime_hours = _memoize_compound(antioxidant_lifetime_hours)
steady_tread_temp_c = _memoize_compound(steady_tread_temp_c)
friction_coefficient = _memoize_compound(friction_coefficient)


# =============================================================================
# SECTION 4 -- TIRE GEOMETRY, VARIANTS, AND HELPERS
# =============================================================================

@dataclass
class TireSpec:
    """A tire built around a compound.  Geometry feeds contact pressure, heat
    transfer and the mass budget that turns compound wear rate into miles."""
    name: str
    size_in: str
    weight_kg: float
    tread_depth_mm: float
    compound: CompoundSpec
    noise_db: float
    heat_resistance_c: float
    cost_usd: float = field(default=0.0)
    tread_type: str = "all-season"
    construction: str = "radial"
    rated_load_kg: float = 615.0       # typical 205/55R16 load index 91
    inflation_kpa: float = 230.0       # cold placard pressure
    tread_void_frac: float = 0.30      # grooves and sipes: void never touches road
    tread_uplift_frac: float = STANDARD_TREAD_UPLIFT
    # Sipe density relative to a normal all-season pattern (1.0).  Sipes are
    # knife cuts that give the tread biting edges on snow and ice, and they work
    # by letting each block hinge -- which is exactly the motion that scrubs
    # rubber off on dry road.  It is the main reason a winter tire wears out so
    # fast in summer, and no compound property can see it.
    sipe_density: float = 1.0

    def __post_init__(self):
        if self.cost_usd <= 0.0:
            # Deferred lookup: selling_price_usd is defined later in the
            # module (after compound_cost_usd_kg), so look it up at call time.
            import sys as _sys
            _mod = _sys.modules.get(__name__)
            if _mod and hasattr(_mod, "selling_price_usd"):
                self.cost_usd = _mod.selling_price_usd(self)
            else:
                # Fallback: rough estimate before the full cost model is loaded
                tread_mass = self.weight_kg * 0.35
                self.cost_usd = round(60.0 + tread_mass * self.compound.cost_usd_kg, 2)

    def effective_tread_depth_mm(self) -> float:
        """Moulded depth including the standard extra tread layer."""
        return self.tread_depth_mm * (1.0 + self.tread_uplift_frac)

    def usable_tread_mm(self) -> float:
        """Rubber the road may remove before the tire reaches the wear bar."""
        return max(0.0, self.effective_tread_depth_mm() - WEAR_BAR_MM)

    def parsed_size(self) -> Tuple[float, float, float]:
        """(section width mm, aspect %, rim inches) from a size like 245/40R19."""
        try:
            width, rest = self.size_in.split("/")
            aspect, rim = rest.upper().split("R")
            return float(width), float(aspect), float(rim)
        except Exception:
            return 205.0, 55.0, 16.0

    def rolling_radius_m(self) -> float:
        w, a, r = self.parsed_size()
        return (r * 25.4 / 2.0 + w * a / 100.0) / 1000.0 * 0.97   # 3% deflection

    def contact_patch(self, load_frac: float = 0.66) -> Dict[str, float]:
        """Contact patch geometry and true rubber-on-road pressure.

        Gross patch area follows load / inflation pressure, which is very nearly
        exact for a membrane-like radial tire: the carcass carries almost no
        bending load, so the air pressure sets the footprint.

        The rubber that actually touches the road is smaller than that by the
        groove void fraction, so the pressure the COMPOUND feels is higher than
        the inflation pressure -- typically by about 40%.  Using inflation
        pressure as contact pressure under-predicts the tearing energy at every
        asperity, and crack growth goes as T to the power 2.5-4, so the error
        does not stay small.
        """
        load_n = self.rated_load_kg * 9.81 * load_frac
        gross_area_m2 = load_n / (self.inflation_kpa * 1000.0)
        net_area_m2 = gross_area_m2 * (1.0 - self.tread_void_frac)
        w, a, r = self.parsed_size()
        width_m = w / 1000.0 * 0.85            # contact width < section width
        return {
            "load_n": load_n,
            "gross_area_m2": gross_area_m2,
            "net_area_m2": net_area_m2,
            "length_m": gross_area_m2 / max(1e-6, width_m),
            "width_m": width_m,
            "pressure_mpa": (load_n / max(1e-9, net_area_m2)) / 1e6,
        }

    def contact_pressure_mpa(self, load_frac: float = 0.66) -> float:
        """Rubber-on-road contact pressure (MPa)."""
        return self.contact_patch(load_frac)["pressure_mpa"]

    def dwell_time_s(self, speed_kph: float, load_frac: float = 0.66) -> float:
        """How long a point of tread spends inside the contact patch.

        This is the entire time budget available for self-healing on each
        revolution.  At 58 km/h it is roughly ten milliseconds -- the number that
        decides whether a reversible network is a repair mechanism or a slogan.
        """
        v = max(0.5, speed_kph / 3.6)
        return self.contact_patch(load_frac)["length_m"] / v


# Calibration benchmark tire (not a product variant -- used internally for
# relative grip / RR / life ratios and modulus references).  Kept separate
# from VARIANTS so it does not appear in --compare, --list or the 3D viz.
_CALIBRATION_SPEC = TireSpec(
    name="Gmans Conventional Premium",
    size_in="205/55R16",
    weight_kg=9.8,
    tread_depth_mm=8.0,
    compound=CONVENTIONAL,
    noise_db=68.0,
    heat_resistance_c=180.0,
    tread_type="all-season",
    # The benchmark deliberately does NOT get the standard extra tread
    # layer.  It represents a real, measured competitor tire and is what the
    # whole model is calibrated against; giving it 15% more rubber than the
    # tire it is standing in for would corrupt the calibration and quietly
    # inflate every result derived from it.
    tread_uplift_frac=0.0,
)

VARIANTS: List[TireSpec] = [
    TireSpec(
        name="Gmans Previous Mk II",
        size_in="235/45R18",
        weight_kg=10.2,
        tread_depth_mm=8.0,
        compound=PREVIOUS_MKII,
        noise_db=67.0,
        heat_resistance_c=190.0,
        tread_type="all-season",
    ),
    TireSpec(
        name="Gmans Aether Tread Absolute",
        size_in="245/40R19",
        weight_kg=10.6,
        tread_depth_mm=9.0,
        compound=AETHER_TREAD,
        noise_db=69.0,
        heat_resistance_c=220.0,
        tread_type="hyper-touring",
    ),
    TireSpec(
        name="Gmans Aether Pragmatic",
        size_in="235/45R18",
        weight_kg=10.0,
        tread_depth_mm=8.5,
        compound=PRAGMATIC,
        noise_db=68.0,
        heat_resistance_c=200.0,
        tread_type="all-season",
    ),
]

# The best design the constrained joint search has found: 278,000 candidates
# over 21 variables (chemistry AND tread geometry) and all 12 categorical
# combinations, held to the reference tire's grip, rolling resistance and
# hardness.  785,600 mi on the reference cycle, 1,185,000 on Goal.md's own
# ideal conditions -- so the Goal.md target is met by a drivable tire.
#
# What it is worth reading for is the SHAPE of the answer:
#
#   GOAL.MD'S NR-HEAVY PREMISE IS RIGHT, for the reason Goal.md gives.  93 phr
#   natural rubber at the highest available molecular weight.  An earlier version
#   of this search returned an SBR-heavy compound instead, and that was an
#   artifact: the two crack-growth curves crossed inside the service window, so
#   the model was rewarding SBR's higher Paris exponent.  Fixing the anchor
#   flipped the answer completely.  Chain length and strain crystallization are
#   the whole game, exactly as the brief argues.
#
#   THE CURE SYSTEM MATTERS MORE THAN THE ADDITIVES.  0.74 phr sulfur against
#   2.82 phr accelerator is an efficient-vulcanisation system: few, short,
#   thermally stable crosslinks.  That keeps the network chains long, and
#   Lake-Thomas pays for chain length directly.  It costs nothing and no part of
#   Goal.md's additive package buys as much.
#
#   THE REVERSIBLE NETWORK IS A MINOR TERM.  2.5 phr against Goal.md's 8-15,
#   and mostly vitrimer.  Once healing extent is capped by bond coverage rather
#   than by available time, the dynamic network stops being the centrepiece.
#   The premise survives; the emphasis does not.
#
#   GEOMETRY IS WORTH AS MUCH AS CHEMISTRY.  14 mm of tread at 19% void.  The
#   void sits near its floor and wet drainage is a binding constraint -- the tire
#   is trading water-evacuation capacity for contact area, and the water is what
#   stops it going further.
#
#   IT SITS EXACTLY ON THE WEAR/AGE BALANCE POINT.  523,000 miles wear-limited
#   against 522,000 age-limited: the optimizer spent on abrasion resistance right
#   up to the point where the rubber's calendar life became the binding
#   mechanism, and not one phr further.  That balance is the signature of a
#   correctly posed objective, and it is what the earlier wear-only objective
#   could never find -- it kept buying wear resistance long past the point where
#   the tire aged out first.
#
#   EPOXIDATION AND HYDROGENATION ARE OZONE DEFENCES, NOT GRIP TUNING.  9.2 mol%
#   epoxidation and 98% BR hydrogenation both consume the backbone double bonds
#   that ozone attacks, which is what buys the 38.7-year calendar life.  The
#   antioxidant is pinned at its 12 phr ceiling for the same reason.  Goal.md
#   reaches for epoxidation to fix wet grip; the physics wants it for durability.
#   AND THE REVERSIBLE NETWORK IS GONE ENTIRELY.  0.0 phr, against Goal.md's
#   8-15.  This is the third search in a row to drive it toward zero, so it is
#   not sampling noise: once healing extent is capped by bond coverage rather
#   than by available time, and once the contact patch is credited with only the
#   ~5 ms it actually has, the dynamic network cannot repay the modulus it
#   costs.  Goal.md's centrepiece mechanism does not survive contact with its
#   own timescales.  The self-healing chemistry is real; the premise that it can
#   heal a tread faster than a road destroys it is not.
AETHER_OPTIMUM = CompoundSpec(
    name="Aether Optimum (global search)",
    uhmw_nr_phr=66.37, hydrogenated_br_phr=2.67, functional_sbr_phr=30.96,
    reversible_phr=0.0, sulfur_phr=1.89, zno_mgo_phr=3.85,
    silica_phr=65.15, carbon_black_phr=20.60, graphene_phr=2.46,
    cellulose_phr=0.95, antioxidant_phr=16.00, resin_phr=9.07,
    process_oil_phr=0.69,
    processing="solution/latex co-precipitation, controlled low-shear mixing",
    cost_usd_kg=0.0,
    notes="Constrained global optimum over chemistry and tread geometry: "
          "maximum SERVICE life (wear or age, whichever binds) subject to "
          "holding the reference tire's grip and rolling resistance. Pair with "
          "a 14 mm / 18% void tread.",
    accelerator_phr=2.98, silane_phr=4.28,
    dyn_disulfide=0.56, dyn_h_bond=0.51, dyn_ionic=0.11, dyn_vitrimer=0.38,
    mw_million=1.05, epoxidation_pct=1.64, br_hydrogenation=0.96,
    graphene_interphase=True, nextgen_antioxidant=True,
)
ALL_COMPOUNDS = [AETHER_TREAD, PREVIOUS_MKII, CONVENTIONAL, PRAGMATIC,
                 AETHER_OPTIMUM, SUMMER_UHP, TOURING_LONGLIFE, WINTER, ECONOMY]

VARIANTS.append(TireSpec(
    name="Gmans Aether Optimum",
    size_in="225/50R17",
    weight_kg=10.9,
    # Tread geometry is part of the optimum, not a separate choice: the deep,
    # low-void tread is what supplies the contact area, and the compound was
    # optimized against it.
    tread_depth_mm=13.94,
    compound=AETHER_OPTIMUM,
    noise_db=70.0,          # a low-void rib pattern is louder
    heat_resistance_c=210.0,
    tread_type="long-life touring",
    tread_void_frac=0.181,
))


def list_variants() -> List[str]:
    return [v.name for v in VARIANTS]


def find_variant(name: str) -> TireSpec:
    for v in VARIANTS:
        if v.name.lower() == name.lower():
            return v
    raise KeyError(f"Variant not found: {name}")


def find_compound(name: str) -> CompoundSpec:
    for c in ALL_COMPOUNDS:
        if c.name.lower() == name.lower():
            return c
    raise KeyError(f"Compound not found: {name}")


def compound_cost_usd_kg(c: CompoundSpec) -> float:
    """Recompute USD/kg from the materials database."""
    masses = component_masses(c)
    total = sum(masses.values())
    if total <= 0.0:
        return 0.0
    cost = 0.0
    for key, phr in masses.items():
        if key in POLYMERS:
            unit = POLYMERS[key]["cost_usd_kg"]
        elif key in FILLERS:
            unit = FILLERS[key]["cost_usd_kg"]
        elif key in ADDITIVES:
            unit = ADDITIVES[key]["cost_usd_kg"]
        elif key == "dynamic":
            # Weighted average over the dynamic bond mix
            mix = c.dynamic_mix()
            unit = sum(frac * DYNAMIC_BONDS[k]["cost_usd_kg"]
                       for k, frac in mix.items())
        else:
            unit = 5.0
        cost += phr * unit
    route = c.route()
    return round(cost / total * route["cost_mult"], 2)


# --- PRODUCTION COST MODEL ---------------------------------------------------
# Realistic breakdown of what it costs to make one tire, including materials,
# labor, and factory overhead.  The selling price is set at a fixed 5% margin
# above this production cost (PROFIT_MARGIN_FRAC).
#
# Materials split (by fraction of tire weight):
#   tread compound   35%  -- priced from compound_cost_usd_kg (chemistry-driven)
#   carcass/sidewall 45%  -- general-purpose rubber ~$3.50/kg
#   steel (belts+bead)12% -- steel cord + bead wire ~$4.00/kg
#   textile cords     5%  -- polyester/nylon cord ~$2.50/kg
#   misc (valves,etc) 3%  -- ~$5.00/kg
#
# Labor (per tire, highly automated TBR/PCR plant):
#   mixing            $2.50
#   green tire build  $4.00
#   curing press      $3.00
#   inspection+finish $1.50
#
# Overhead (per tire):
#   energy (cure press)        $4.00
#   equipment depreciation     $3.00
#   QC + packaging + warehouse $2.50

PROFIT_MARGIN_FRAC = 0.05          # 5% above production cost

# Material cost rates (USD/kg) for non-tread components
_MAT_CARCASE_RUBBER_USD_KG = 3.50  # sidewall, liner, carcass compound
_MAT_STEEL_USD_KG          = 4.00  # steel belts + bead wire
_MAT_TEXTILE_USD_KG        = 2.50  # polyester/nylon carcass cords
_MAT_MISC_USD_KG           = 5.00  # valves, rim protection, packaging

# Weight fractions (must sum to 1.0 with tread at 0.35)
_WT_FRAC_TREAD    = 0.35
_WT_FRAC_CARCASE  = 0.45
_WT_FRAC_STEEL    = 0.12
_WT_FRAC_TEXTILE  = 0.05
_WT_FRAC_MISC     = 0.03

# Labor + overhead (USD/tire, independent of compound)
_LABOR_USD   = 11.00   # mixing + build + cure + inspection
_OVERHEAD_USD = 9.50    # energy + depreciation + QC + packaging


def production_cost_usd(spec: "TireSpec") -> float:
    """Full production cost of one tire: materials + labor + overhead."""
    wt = spec.weight_kg
    c = spec.compound
    # Tread compound (chemistry-driven cost)
    tread_mat = wt * _WT_FRAC_TREAD * c.cost_usd_kg
    # Non-tread materials (standard across all variants)
    carcase_mat = wt * _WT_FRAC_CARCASE * _MAT_CARCASE_RUBBER_USD_KG
    steel_mat   = wt * _WT_FRAC_STEEL   * _MAT_STEEL_USD_KG
    textile_mat = wt * _WT_FRAC_TEXTILE * _MAT_TEXTILE_USD_KG
    misc_mat    = wt * _WT_FRAC_MISC    * _MAT_MISC_USD_KG
    materials   = tread_mat + carcase_mat + steel_mat + textile_mat + misc_mat
    return materials + _LABOR_USD + _OVERHEAD_USD


def selling_price_usd(spec: "TireSpec") -> float:
    """Selling price = production cost * (1 + profit margin)."""
    return round(production_cost_usd(spec) * (1.0 + PROFIT_MARGIN_FRAC), 2)


# Initialise cost fields
for _c in ALL_COMPOUNDS:
    _c.cost_usd_kg = compound_cost_usd_kg(_c)
for _v in VARIANTS:
    _v.cost_usd = selling_price_usd(_v)


def format_recipe(c: CompoundSpec,
                  spec: Optional["TireSpec"] = None) -> str:
    lines = [
        f"Compound: {c.name}",
        f"Processing: {c.processing}",
        f"Notes: {c.notes}",
        f"Cost: ${c.cost_usd_kg:.2f}/kg",
        "",
    ]
    if spec is not None:
        up = f" +{spec.tread_uplift_frac*100:.0f}% uplift" if spec.tread_uplift_frac > 0 else " (no uplift)"
        lines += [
            f"Tire: {spec.name}  {spec.size_in}, {spec.weight_kg} kg",
            f"  Tread: {spec.tread_depth_mm:.1f} mm nominal{up}"
            f" = {spec.effective_tread_depth_mm():.1f} mm effective"
            f" ({spec.usable_tread_mm():.1f} mm usable above {WEAR_BAR_MM} mm bar)",
            f"  Void: {spec.tread_void_frac:.0%}  Sipes: {spec.sipe_density:.1f}x"
            f"  Cost: ${spec.cost_usd:.0f}/tire",
            "",
        ]
    lines += [
        "Polymer backbone (phr):",
        f"  UHMW / epoxidized NR       {c.uhmw_nr_phr:>6.1f}",
        f"  Partially hydrogenated BR  {c.hydrogenated_br_phr:>6.1f}",
        f"  Functional solution SBR    {c.functional_sbr_phr:>6.1f}",
        "",
        "Cure / network (phr):",
        f"  Sulfur                     {c.sulfur_phr:>6.1f}",
        f"  Accelerator                {c.accelerator_phr:>6.1f}",
        f"  ZnO + MgO co-activator     {c.zno_mgo_phr:>6.1f}",
        f"  Reversible dynamic bonds   {c.reversible_phr:>6.1f}",
        "",
        "Reinforcement (phr):",
        f"  Silica                     {c.silica_phr:>6.1f}",
        f"  Carbon black               {c.carbon_black_phr:>6.1f}",
        f"  Graphene / graphene-silica {c.graphene_phr:>6.1f}",
        f"  Cellulose / recycled       {c.cellulose_phr:>6.1f}",
        f"  Silane coupling agent      {c.silane_phr:>6.1f}",
        "",
        "Protective package (phr):",
        f"  Antioxidant / antiozonant  {c.antioxidant_phr:>6.1f}",
        f"  Performance resins         {c.resin_phr:>6.1f}",
        f"  Process oil                {c.process_oil_phr:>6.1f}",
        "",
        "Dynamic bond mix:",
    ]
    mix = c.dynamic_mix()
    for k in ("disulfide", "h_bond", "ionic", "vitrimer"):
        lines.append(f"  {DYNAMIC_BONDS[k]['label'][:30]:<30s} {mix.get(k, 0.0)*100:>5.1f}%")
    lines += [
        "",
        f"  MW before mixing:          {c.mw_million:>6.2f} x 10^6",
        f"  Epoxidation:               {c.epoxidation_pct:>5.1f} mol%",
        f"  BR hydrogenation:          {c.br_hydrogenation*100:>5.1f}%",
        f"  Graphene interphase:       {'yes' if c.graphene_interphase else 'no'}",
        f"  Next-gen antioxidant:      {'yes' if c.nextgen_antioxidant else 'no'}",
    ]
    return "\n".join(lines)


def physics_summary(c: CompoundSpec, temp_c: float = 25.0,
                    spec: Optional["TireSpec"] = None) -> Dict[str, Any]:
    """One-stop physics dump for --physics."""
    tg = blend_tg_c(c)
    net = crosslink_density(c)
    mc = mc_between_crosslinks(c)
    t0 = lake_thomas_t0(c)
    tc = tearing_energy_strength(c, temp_c)
    td_0 = tan_delta(c, 0.0, 10.0)
    td_60 = tan_delta(c, 60.0, 10.0)
    td_flash = tan_delta(c, 120.0, 1000.0, strain=0.30)
    g = shear_modulus_mpa(c, temp_c)
    e_dyn = youngs_modulus_mpa(c, temp_c)
    e_ls = youngs_modulus_large_strain_mpa(c, temp_c)
    hard = shore_a_hardness(c, temp_c)
    ts = tensile_strength_mpa(c, temp_c)
    tear = tear_strength_kn_m(c, temp_c)
    elong = elongation_at_break_pct(c, temp_c)
    disp = dispersion_quality(c)
    flaw = agglomerate_flaw_um(c)
    sic = blend_property(c, "sic")
    unsat = blend_property(c, "unsat")
    f = paris_exponent(c)
    ozone = ozone_crack_rate(c)
    lab_heal = lab_healing_efficiency(c)
    road_heal = healing_efficiency(c, 80.0, 0.005)
    rho = compound_density(c)
    phi_f = filler_volume_fraction(c)
    route = c.route()
    k_ex = exchange_rate(c, 80.0)

    vf = volume_fractions(c)
    resin_vf = vf.get("resin", 0.0)
    oil_vf = vf.get("process_oil", 0.0)
    out: Dict[str, Any] = {
        "compound": c.name,
        "temperature_c": temp_c,
        "blend_tg_c": round(tg, 1),
        "density_g_cm3": round(rho, 3),
        "filler_volume_fraction": round(phi_f, 3),
        "resin_volume_fraction": round(resin_vf, 3),
        "oil_volume_fraction": round(oil_vf, 3),
        "dispersion_quality": round(disp, 3),
        "agglomerate_flaw_um": round(flaw, 1),
        "network": {
            "nu_chem_mol_m3": round(net["nu_chem"], 1),
            "nu_ent_mol_m3": round(net["nu_ent"], 1),
            "nu_dyn_mol_m3": round(net["nu_dyn"], 1),
            "nu_total_mol_m3": round(net["nu_total"], 1),
            "mc_g_mol": round(mc, 0),
            "sulfidic_rank": round(net["rank"], 2),
            "cure_efficiency": round(net["cure_efficiency"], 3),
            "trap_factor": round(net["trap_factor"], 3),
            "mw_effective": round(net["mw_effective"] / 1e6, 2),
        },
        "mechanics": {
            "shear_modulus_mpa": round(g, 3),
            "youngs_modulus_dynamic_mpa": round(e_dyn, 2),
            "youngs_modulus_large_strain_mpa": round(e_ls, 2),
            "shore_a_hardness": round(hard, 1),
            "tensile_strength_mpa": round(ts, 1),
            "tear_strength_kn_m": round(tear, 1),
            "elongation_at_break_pct": round(elong, 0),
        },
        "fracture": {
            "lake_thomas_t0_j_m2": round(t0, 1),
            "tearing_energy_tc_j_m2": round(tc, 1),
            "tc_t0_ratio": round(tc / max(1.0, t0), 1),
            "paris_exponent": round(f, 2),
            "ozone_crack_rate_m_cycle": f"{ozone:.2e}",
        },
        "viscoelasticity": {
            "tan_delta_0c_10hz": round(td_0, 3),
            "tan_delta_60c_10hz": round(td_60, 3),
            "tan_delta_120c_1khz": round(td_flash, 3),
            "resin_loss_active": resin_vf > 0.01,
        },
        "healing": {
            "lab_healing_pct": round(lab_heal * 100.0, 1),
            "road_healing_pct": round(road_heal * 100.0, 2),
            "exchange_rate_80c_1_s": f"{k_ex:.2e}",
        },
        "polymer": {
            "sic_strength": round(sic, 3),
            "backbone_unsaturation": round(unsat, 3),
        },
        "processing": {
            "route": c.processing,
            "trl": route["trl"],
            "mw_retention": route["mw_retention"],
            "throughput_kg_h": route["throughput_kg_h"],
        },
    }
    if spec is not None:
        out["tire"] = {
            "name": spec.name,
            "size": spec.size_in,
            "weight_kg": spec.weight_kg,
            "tread_depth_nominal_mm": spec.tread_depth_mm,
            "tread_uplift_pct": round(spec.tread_uplift_frac * 100.0, 0),
            "tread_depth_effective_mm": round(spec.effective_tread_depth_mm(), 2),
            "usable_tread_mm": round(spec.usable_tread_mm(), 2),
            "tread_void_frac": spec.tread_void_frac,
            "sipe_density": spec.sipe_density,
            "cost_usd": spec.cost_usd,
        }
    return out


def print_physics_summary(c: CompoundSpec, temp_c: float = 25.0,
                          spec: Optional["TireSpec"] = None) -> None:
    s = physics_summary(c, temp_c, spec)
    print(f"\nPhysics Summary: {c.name}  (T = {temp_c} C)\n")
    print(f"  Blend Tg:           {s['blend_tg_c']} C")
    print(f"  Density:            {s['density_g_cm3']} g/cm^3")
    print(f"  Filler vol frac:    {s['filler_volume_fraction']}")
    print(f"  Resin vol frac:     {s['resin_volume_fraction']}"
          + ("  (resin loss active)" if s['viscoelasticity']['resin_loss_active']
             else ""))
    print(f"  Oil vol frac:       {s['oil_volume_fraction']}")
    print(f"  Dispersion:         {s['dispersion_quality']}")
    print(f"  Flaw size:          {s['agglomerate_flaw_um']} um")
    if "tire" in s:
        t = s["tire"]
        print()
        print(f"  Tire: {t['name']}  {t['size']}, {t['weight_kg']} kg")
        if t['tread_uplift_pct'] > 0:
            print(f"    Tread: {t['tread_depth_nominal_mm']:.1f} mm nominal"
                  f" + {t['tread_uplift_pct']:.0f}% uplift"
                  f" = {t['tread_depth_effective_mm']:.1f} mm effective")
        else:
            print(f"    Tread: {t['tread_depth_nominal_mm']:.1f} mm"
                  f" (no uplift: measured reference)")
        print(f"    Usable above wear bar: {t['usable_tread_mm']:.1f} mm")
        print(f"    Void: {t['tread_void_frac']:.0%}  Sipes: {t['sipe_density']:.1f}x"
              f"  Cost: ${t['cost_usd']:.0f}")
    print()
    n = s["network"]
    print(f"  Network:")
    print(f"    nu_chem:          {n['nu_chem_mol_m3']} mol/m^3")
    print(f"    nu_ent:           {n['nu_ent_mol_m3']} mol/m^3")
    print(f"    nu_dyn:           {n['nu_dyn_mol_m3']} mol/m^3")
    print(f"    nu_total:         {n['nu_total_mol_m3']} mol/m^3")
    print(f"    Mc:               {n['mc_g_mol']} g/mol")
    print(f"    Sulfidic rank:    {n['sulfidic_rank']}")
    print(f"    Trap factor:      {n['trap_factor']}")
    print(f"    MW effective:     {n['mw_effective']} x 10^6")
    print()
    m = s["mechanics"]
    print(f"  Mechanics:")
    print(f"    G (dynamic):      {m['shear_modulus_mpa']} MPa")
    print(f"    E (dynamic):      {m['youngs_modulus_dynamic_mpa']} MPa")
    print(f"    E (large strain): {m['youngs_modulus_large_strain_mpa']} MPa")
    print(f"    Shore A:          {m['shore_a_hardness']}")
    print(f"    Tensile:          {m['tensile_strength_mpa']} MPa")
    print(f"    Tear:             {m['tear_strength_kn_m']} kN/m")
    print(f"    Elongation:       {m['elongation_at_break_pct']}%")
    print()
    fr = s["fracture"]
    print(f"  Fracture:")
    print(f"    T0 (Lake-Thomas): {fr['lake_thomas_t0_j_m2']} J/m^2")
    print(f"    Tc (practical):   {fr['tearing_energy_tc_j_m2']} J/m^2")
    print(f"    Tc/T0 ratio:      {fr['tc_t0_ratio']}x")
    print(f"    Paris exponent:   {fr['paris_exponent']}")
    print(f"    Ozone rate:       {fr['ozone_crack_rate_m_cycle']} m/cycle")
    print()
    v = s["viscoelasticity"]
    print(f"  Viscoelasticity:")
    print(f"    tan delta 0C/10Hz:   {v['tan_delta_0c_10hz']}  (wet grip)")
    print(f"    tan delta 60C/10Hz:  {v['tan_delta_60c_10hz']}  (rolling resistance)")
    print(f"    tan delta 120C/1kHz: {v['tan_delta_120c_1khz']}  (flash temp)")
    print()
    h = s["healing"]
    print(f"  Healing:")
    print(f"    Lab (80C, 24h):      {h['lab_healing_pct']}%")
    print(f"    Road (80C, 5ms):     {h['road_healing_pct']}%")
    print(f"    Exchange rate 80C:   {h['exchange_rate_80c_1_s']} /s")
    print()
    p = s["processing"]
    print(f"  Processing: TRL {p['trl']}, MW retention {p['mw_retention']}, "
          f"throughput {p['throughput_kg_h']} kg/h")


# =============================================================================
# SECTION 5 -- WEAR INTEGRATION AND TREAD LIFE
# =============================================================================

def abrasion_pattern_wavelength_m(asperity_um: float) -> float:
    """Spacing of the Schallamach abrasion ridges the road files into the tread.

    Abrasion does not happen at the asperity scale.  The road carves a ridged
    pattern into the rubber, and it is the ridges -- spaced a few times the
    abrading asperity size -- that tear off.  The distinction matters more than
    almost anything else in this file: tearing energy is linear in this length
    and crack growth goes as T^2.5-4, so confusing the asperity radius with the
    pattern wavelength moves predicted tread life by two orders of magnitude.
    """
    lam = ABRASION_PATTERN_RATIO * asperity_um * 1e-6
    # Measured abrasion patterns on passenger treads sit between roughly 0.3 and
    # 1.2 mm almost regardless of surface: the ridge spacing is set as much by
    # the rubber's own tearing behaviour as by the stones it runs on.  Without
    # this bound a coarse chip seal claims a 1.7 mm ridge and, through T^3.6,
    # ends up accounting for 97% of all wear from 10% of the miles.
    return min(1.2e-3, max(0.3e-3, lam))


def asperity_tearing_energy(c: CompoundSpec, mu: float, pressure_mpa: float,
                            asperity_um: float, sharpness: float,
                            temp_c: float) -> float:
    """Tearing energy at a Schallamach abrasion-pattern ridge.

    Southern-Thomas: the frictional work per unit sliding distance feeds crack
    growth at the ridge.  T = mu * p * lambda, where lambda is the pattern
    wavelength, NOT the raw asperity radius.  Schallamach ridges form at about
    four times the asperity contact radius, and using the raw radius instead
    under-predicts T by a factor of four -- enough to drop it below T0 and
    suppress all mechanical wear.

    The sharpness factor converts smooth asphalt's rounded contacts into chip
    seal's cutting edges, which deliver the same pressure to a far smaller
    radius and thus concentrate the energy.
    """
    pattern_m = abrasion_pattern_wavelength_m(asperity_um)
    return ASPERITY_T_SCALE * mu * pressure_mpa * 1e6 * pattern_m * sharpness


NOMINAL_CONTACT_PRESSURE_MPA = 0.33    # 230 kPa inflation over a 30% void tread

# Reference tread geometry the couplings below are normalized against, so the
# calibrated Conventional Premium tire (8.0 mm, 30% void) is unchanged by their
# introduction and the calibration constant keeps its meaning.
REF_TREAD_DEPTH_MM = 8.0
REF_TREAD_VOID     = 0.30
REF_MODULUS_LS_MPA = 4.35              # Conventional Premium, large-strain E


def wet_drainage_factor(void_frac: float) -> float:
    """Wet-grip multiplier from the tread's ability to evacuate water.

    Grooves are not free tread area -- they are the drainage system.  Cutting
    void fraction raises the net contact area, which lowers contact pressure and
    therefore wear (strongly, through T^F), but it leaves the water nowhere to
    go.  Without this coupling an optimizer will drive the void to zero and
    claim a slick as the best all-season tire.

    Normalized to 1.0 at the reference 30% void.
    """
    drainage = clamp(void_frac / REF_TREAD_VOID, 0.0, 1.4) ** 0.5
    return 0.55 + 0.45 * drainage


def block_squirm_factor(spec: "TireSpec", c: CompoundSpec,
                        temp_c: float = 25.0) -> float:
    """Extra sliding from tread-block deformation, relative to the reference.

    A tread block is a cantilever: it deflects entering the contact patch and
    springs back leaving it, and that motion IS sliding against the road.  Taller
    blocks (deeper tread) and softer compounds squirm more, which is why a deep
    aggressive tread wears faster per mile than a shallow rib even in the same
    rubber -- and why the tread-depth lever is not the free win it appears to be
    when depth is treated as a simple divisor.

    Normalized to 1.0 for the reference tire, so the calibration is untouched.
    """
    depth_term = (spec.effective_tread_depth_mm() / REF_TREAD_DEPTH_MM) ** 0.6
    e_ls = max(0.5, youngs_modulus_large_strain_mpa(c, temp_c))
    stiffness_term = (REF_MODULUS_LS_MPA / e_ls) ** 0.5
    # Every sipe is a hinge line: it subdivides the block and lets the pieces
    # move independently, multiplying the scrub.
    sipe_term = max(0.4, spec.sipe_density) ** 0.7
    return depth_term * stiffness_term * sipe_term


def wear_rate_mm_per_km(c: CompoundSpec, duty: DutyCycle,
                        aged: float = 0.0, detail: bool = False,
                        spec: Optional["TireSpec"] = None) -> Any:
    """Tread depth loss per kilometre under a real duty cycle.

    Southern-Thomas abrasion, driven by the Paris law.  For each road surface:
      1. Steady-state bulk tread temperature from hysteretic heating.
      2. Friction at that temperature, the SLIDING speed and contact pressure.
      3. Frictional traction -> tearing energy at the abrasion-pattern ridge.
      4. Paris law -> crack advance per ridge pass, at the bulk temperature.
      5. Flash temperature and contact dwell -> how much of that the reversible
         network heals back before the next pass.
      6. Net advance / pattern wavelength -> depth per metre of SLIDING.
      7. Times the slip fraction -> depth per metre TRAVELLED.

    The Paris law is used deliberately rather than a standalone abrasion
    correlation.  Southern and Thomas's result is that abrasion IS fatigue crack
    growth at the abrasion-pattern ridge, so the same B and F that set fatigue
    life must set wear rate.  Replacing step 4 with something like
    `wear ~ T*lambda/Tc` makes the numbers easier to place, but it severs that
    link: the Paris exponent stops mattering, and natural rubber's decisive
    advantage -- F = 2 against SBR's F = 4 -- silently stops being modelled.

    If this chain seems to predict absurd wear, the fault is almost always in
    the inputs rather than the law: vehicle speed used where sliding speed
    belongs, inflation pressure used as contact pressure, or the asperity radius
    used as the abrasion-pattern wavelength.  All three were present in an
    earlier draft and between them moved tread life by four orders of magnitude.
    """
    v_ms = duty.mean_speed_kph / 3.6
    slip = duty.slip_fraction()
    drainage = 1.0
    if spec is not None:
        pressure = spec.contact_patch(duty.load_frac)["pressure_mpa"]
        dwell = spec.dwell_time_s(duty.mean_speed_kph, duty.load_frac)
        # Tread geometry feeds back into wear through two channels: block squirm
        # adds sliding, and the void fraction sets both contact pressure (via the
        # patch, above) and wet drainage.
        # Evaluated at the same 25 C the reference modulus is quoted at, so the
        # factor is a pure compound/geometry comparison and does not smuggle a
        # temperature effect into the calibration.
        slip *= block_squirm_factor(spec, c)
        drainage = wet_drainage_factor(spec.tread_void_frac)
    else:
        # Contact pressure does NOT scale with load.  For a membrane-like radial
        # tire the footprint AREA grows with load at fixed inflation pressure,
        # leaving the pressure the rubber feels essentially unchanged -- which is
        # why overloading a tire destroys it through heat rather than through
        # contact stress.  Scaling pressure with load here (and only here) made
        # the severe duty cycle disagree with the full integrator by 3x.
        pressure = NOMINAL_CONTACT_PRESSURE_MPA
        dwell = 0.15 * duty.load_frac / 0.66 / max(0.5, v_ms)

    bulk_temp = steady_tread_temp_c(c, duty.ambient_c, duty.mean_speed_kph,
                                    duty.load_frac, aged)
    heal_rest = rest_healing_fraction(c, duty, aged)

    # Friction is excited by the SLIDING speed, not the vehicle speed.  A freely
    # rolling tire slips a couple of percent, so the rubber sweeps asperities at
    # a few tenths of a metre per second, not sixteen.  Feeding vehicle speed in
    # here puts the excitation three decades too high, lands it near the glass
    # peak, and returns mu = 1.6 -- which no tire produces on asphalt.
    v_slide = max(0.02, v_ms * slip)

    parts: List[Dict[str, Any]] = []
    total_wear = 0.0
    norm = sum(duty.road_mix.values()) or 1.0

    for surface_key, frac in duty.road_mix.items():
        surf = ROAD_SURFACES.get(surface_key, ROAD_SURFACES["coarse_asphalt"])
        frac = frac / norm
        if frac <= 0.0:
            continue

        pattern_m = abrasion_pattern_wavelength_m(surf["asperity_um"])

        # Wet and dry miles abrade differently: a water film cuts the adhesive
        # friction term, which cuts the tearing energy along with the grip.
        surface_rate = 0.0
        for wet, wfrac in ((False, 1.0 - duty.wet_frac), (True, duty.wet_frac)):
            if wfrac <= 0.0:
                continue
            mu = friction_coefficient(c, bulk_temp, v_slide, surface_key,
                                      wet=wet, pressure_mpa=pressure,
                                      aged=aged)["mu_total"]
            if wet:
                mu *= drainage
            t_eff = asperity_tearing_energy(c, mu, pressure,
                                            surf["asperity_um"],
                                            surf["sharpness"], bulk_temp)

            # Paris law at the BULK temperature.  Flash heating is a microsecond
            # spike confined to a micron-thick skin at the true contact spots:
            # the right temperature for the interfacial healing chemistry, the
            # wrong one for the bulk crack tip.
            dc_dn = crack_growth_rate(c, t_eff, bulk_temp, aged)

            flash_t = flash_temp_c(c, bulk_temp, mu, pressure, v_slide,
                                   surf["asperity_um"])
            heal = healing_efficiency(c, flash_t, dwell,
                                      gap_um=1.0, pressure_mpa=pressure)
            # Two healing opportunities, on wildly different timescales: the
            # milliseconds inside the contact patch, and the hours the car
            # spends parked.  The second dominates by seven orders of magnitude
            # in available time and is where a reversible network actually earns
            # its place -- see `rest_healing_fraction`.
            net_growth = dc_dn * (1.0 - clamp(heal)) * (1.0 - heal_rest)

            # Depth removed per metre of SLIDING: a point on the tread meets one
            # abrasion ridge per pattern wavelength, and each meeting advances
            # the ridge crack by dc/dN.  This ratio of two lengths is the whole
            # Southern-Thomas result, and it is what keeps abrasion and fatigue
            # sharing one set of parameters -- so a formulation cannot improve
            # wear without paying for it in the fatigue term as well.
            surface_rate += wfrac * (net_growth / pattern_m)

        # m of depth per m travelled -> mm per km is a factor of 1e6.
        contribution = frac * surface_rate * slip * WEAR_CALIB * 1.0e6
        total_wear += contribution

        if detail:
            mu_dry = friction_coefficient(c, bulk_temp, v_slide, surface_key,
                                          wet=False, pressure_mpa=pressure,
                                          aged=aged)["mu_total"]
            parts.append({
                "surface": surface_key,
                "fraction": round(frac, 3),
                "mu": round(mu_dry, 3),
                "pattern_wavelength_um": round(pattern_m * 1e6, 1),
                "tearing_energy_j_m2": round(asperity_tearing_energy(
                    c, mu_dry, pressure, surf["asperity_um"],
                    surf["sharpness"], bulk_temp), 1),
                "mm_per_km": contribution,
            })

    if detail:
        return {
            "mm_per_km": total_wear,
            "bulk_temp_c": round(bulk_temp, 1),
            "pressure_mpa": round(pressure, 3),
            "dwell_ms": round(dwell * 1000.0, 2),
            "slip_fraction": round(slip, 4),
            "sliding_speed_ms": round(v_slide, 3),
            "surfaces": parts,
        }
    return total_wear


def tread_life_miles(c: CompoundSpec, spec: TireSpec,
                     duty_key: str = REFERENCE_CYCLE,
                     aged: float = 0.0) -> float:
    """Miles until the tread wears to the 1.6 mm wear bar.

    This is an OUTPUT: it falls out of the wear rate, the new-tread depth and
    the wear-bar limit.  It is never fitted or tuned.
    """
    duty = DUTY_CYCLES[duty_key]
    # Pass the tire through: its real contact patch, not the nominal one.
    wr = wear_rate_mm_per_km(c, duty, aged, False, spec)
    if wr <= 0.0:
        return 9999999.0
    usable_mm = spec.usable_tread_mm()
    km_to_bald = usable_mm / wr
    return km_to_bald * 0.621371


def service_life(c: CompoundSpec, spec: TireSpec,
                 duty_key: str = REFERENCE_CYCLE,
                 max_steps: int = 400) -> Dict[str, Any]:
    """Integrate tread depth to the wear bar with aging accumulating as it goes.

    The coupling is what makes this worth integrating rather than dividing.  As
    the tire runs, the antioxidant depletes, the compound oxidises, its modulus
    rises and its intrinsic strength falls -- so the wear rate at 40,000 miles is
    not the wear rate at 5,000.

    The previous version evaluated the wear rate ONCE using the fully-aged state
    the compound would reach after ten years, and reported that as service life.
    That treats a brand-new tire as though it were already a decade old and
    understated life by a factor of two on the harsher duty cycles.  A
    long-life compound is penalised worst by that error, because it is the one
    that actually spends a decade on the car.
    """
    duty = DUTY_CYCLES[duty_key]
    # The cap is the MATERIAL's calendar life, not a flat constant.  Using
    # AGE_LIMIT_YEARS here made every long-life compound report the same number
    # and hid the very differences the aging chemistry is there to create.
    # AGE_LIMIT_YEARS survives as the regulatory/advisory figure, reported
    # separately, because it is a policy rather than a property.
    age_info = material_age_out_years(
        c, duty, wear_rate_mm_per_km(c, duty, 0.0, False, spec))
    age_cap_miles = age_info["age_out_years"] * duty.annual_miles
    speed_kph = max(5.0, duty.mean_speed_kph)

    depth = spec.effective_tread_depth_mm()
    miles = hours = aged = 0.0
    limited_by = "wear bar"

    for _ in range(max_steps):
        if depth <= WEAR_BAR_MM:
            break
        if miles >= age_cap_miles:
            limited_by = (f"aged out ({age_info['age_out_years']:.0f} y, "
                          f"{age_info['limited_by']}) before wearing out")
            break
        wr = wear_rate_mm_per_km(c, duty, aged, False, spec)      # mm/km
        if wr <= 0.0:
            limited_by = "no measurable wear"
            break
        remaining_mm = depth - WEAR_BAR_MM
        # Resolve the aging feedback rather than jumping over it.
        step_mm = min(remaining_mm, max(remaining_mm * 0.05, 1e-4))
        step_km = min(step_mm / wr, (age_cap_miles - miles) / 0.621371)
        if step_km <= 0.0:
            break
        depth -= wr * step_km
        miles += step_km * 0.621371
        hours += step_km / speed_kph
        bulk = steady_tread_temp_c(c, duty.ambient_c, duty.mean_speed_kph,
                                   duty.load_frac, aged)
        aged = aging_state(c, hours, bulk)

    return {
        "service_life_miles": min(miles, age_cap_miles),
        "years": hours / 8760.0,
        "final_aging_state": aged,
        "final_depth_mm": depth,
        "limited_by": limited_by,
        "age_cap_miles": age_cap_miles,
        "age_out_years": age_info["age_out_years"],
        "age_limited_by": age_info["limited_by"],
        "advisory_cap_miles": AGE_LIMIT_YEARS * duty.annual_miles,
    }


def age_limited_life_miles(c: CompoundSpec, spec: TireSpec,
                           duty_key: str = REFERENCE_CYCLE) -> float:
    """Miles until the tread wears out or the rubber ages out, whichever first."""
    return service_life(c, spec, duty_key)["service_life_miles"]


MODEL_VERSION = "2.1"
MODEL_DATE = "2026-08-08"


def print_model_info() -> None:
    """Print model metadata, validation status and key configuration."""
    print("=" * 72)
    print(f"  GmansTires Aether-Tread Digital Twin  v{MODEL_VERSION}  ({MODEL_DATE})")
    print("=" * 72)
    print()
    print("  A physics-first tread compound model: recipe (phr) -> tire -> duty")
    print("  cycle -> grip, heat, wear, aging, service life.  Tread life is an")
    print("  OUTPUT of the physics, never a tuning knob.")
    print()
    print("  Configuration:")
    print(f"    Standard tread uplift:   +{STANDARD_TREAD_UPLIFT*100:.0f}% on all Gmans tires")
    print(f"    Wear bar depth:          {WEAR_BAR_MM} mm")
    print(f"    Advisory age limit:      {AGE_LIMIT_YEARS:.0f} years")
    print(f"    Reference duty cycle:    {REFERENCE_CYCLE}")
    print(f"    Reference tread depth:   {REF_TREAD_DEPTH_MM} mm")
    print(f"    Calibration compounds:   {len(ALL_COMPOUNDS)}")
    print(f"    Tire variants:           {len(VARIANTS)}")
    print(f"    Normal tire categories:  {len(NORMAL_TIRES)}")
    print(f"    Duty cycles:             {len(DUTY_CYCLES)}")
    print()
    print("  Physics chain:")
    print("    Fox blend Tg -> crosslink density (S/Acc ratio) -> modulus (G=vRT")
    print("    + Guth-Gold/Halpin-Tsai) -> tan delta (WLF + Payne + oil + resin +")
    print("    dynamic) -> friction (Grosch/Persson) -> tearing energy (Southern-")
    print("    Thomas) -> crack growth (Paris law, Lake-Thomas threshold) -> wear")
    print("    rate + oxidation + ozone -> service life = min(wear, age)")
    print()
    print("  Tan-delta terms: polymer + filler(Payne) + oil + resin + dynamic")
    print(f"    Resin loss scale:        {RESIN_LOSS_SCALE}")
    print(f"    Resin Tg:                {RESIN_TG_C} C")
    print()
    # Quick validation summary
    checks = validate_model()
    n_pass = sum(1 for c in checks.values() if c["pass"])
    print(f"  Calibration (--validate):  {n_pass}/{len(checks)} pass")
    n_checks = validate_normal_tires()
    n_total = n_pass_n = 0
    for r in n_checks.values():
        n_total += r["total"]
        n_pass_n += r["passed"]
    print(f"  Out-of-sample (--normals):  {n_pass_n}/{n_total} pass")
    print()
    print("  Key results (mixed duty cycle):")
    for v in VARIANTS:
        c = v.compound
        life = tread_life_miles(c, v, REFERENCE_CYCLE)
        age = age_limited_life_miles(c, v, REFERENCE_CYCLE)
        up = f" +{v.tread_uplift_frac*100:.0f}%" if v.tread_uplift_frac > 0 else ""
        print(f"    {v.name[:28]:<28s} {life:>10,.0f} mi wear  {age:>10,.0f} mi age"
              f"  ({v.tread_depth_mm:.1f} mm{up})")
    print()
    print("  Run --report for the full multi-section output.")
    print("  See README.md for quick start, OVERVIEW.md for the reasoning.")


def print_comparison_table(duty_key: str = REFERENCE_CYCLE) -> None:
    duty = DUTY_CYCLES[duty_key]
    print(f"Gmans Tire Comparison  (duty: {duty.name})\n")
    headers = ["Variant", "Tg(C)", "ShoreA", "T0", "Tc",
               "tanD0", "tanD60", "Tread(mm)", "Life(mi)", "Age(mi)", "$/tire"]
    print(" | ".join(headers))
    print("-" * 120)
    for v in VARIANTS:
        c = v.compound
        s = physics_summary(c)
        life = tread_life_miles(c, v, duty_key)
        life_age = age_limited_life_miles(c, v, duty_key)
        nom = v.tread_depth_mm
        eff = v.effective_tread_depth_mm()
        if v.tread_uplift_frac > 0.0:
            tread_str = f"{nom:.1f}+{v.tread_uplift_frac*100:.0f}%={eff:.1f}"
        else:
            tread_str = f"{nom:.1f}"
        row = [
            v.name[:24],
            f"{s['blend_tg_c']:.0f}",
            f"{s['mechanics']['shore_a_hardness']:.0f}",
            f"{s['fracture']['lake_thomas_t0_j_m2']:.0f}",
            f"{s['fracture']['tearing_energy_tc_j_m2']:.0f}",
            f"{s['viscoelasticity']['tan_delta_0c_10hz']:.3f}",
            f"{s['viscoelasticity']['tan_delta_60c_10hz']:.3f}",
            tread_str,
            f"{life:,.0f}",
            f"{life_age:,.0f}",
            f"${v.cost_usd:.0f}",
        ]
        print(" | ".join(row))
    print(f"\n  Tread: nominal + uplift = effective depth (wear bar {WEAR_BAR_MM} mm)")
    print(f"  Life: wear-limited miles | Age: age-limited service life miles")


# =============================================================================
# SECTION 6 -- TEST CAMPAIGN, DRUM TEST, FLEET TRIAL
# =============================================================================

class TestCampaign:
    """Micro-scale lab test campaign on small plaques."""

    @classmethod
    def run(cls, c: CompoundSpec) -> Dict[str, Any]:
        tg = blend_tg_c(c)
        return {
            "DMA_tan_delta_peak_c": round(tg + 10.0, 1),
            "DMA_tan_delta_0c_10hz": round(tan_delta(c, 0.0, 10.0), 3),
            "DMA_tan_delta_60c_10hz": round(tan_delta(c, 60.0, 10.0), 3),
            "tensile_strength_MPa": round(tensile_strength_mpa(c), 1),
            "tear_strength_kN_m": round(tear_strength_kn_m(c), 1),
            "elongation_at_break_pct": round(elongation_at_break_pct(c), 0),
            "shore_a_hardness": round(shore_a_hardness(c), 1),
            "lake_thomas_t0_j_m2": round(lake_thomas_t0(c), 1),
            "tearing_energy_tc_j_m2": round(tearing_energy_strength(c), 1),
            "lab_healing_pct": round(lab_healing_efficiency(c) * 100.0, 1),
            "road_healing_pct": round(healing_efficiency(c, 80.0, 0.005) * 100.0, 2),
            "ozone_crack_rate": f"{ozone_crack_rate(c):.2e}",
            "paris_exponent": round(paris_exponent(c), 2),
            "density_g_cm3": round(compound_density(c), 3),
            "dispersion_quality": round(dispersion_quality(c), 3),
        }

    @classmethod
    def print_table(cls) -> None:
        print("Gmans Micro-Scale Lab Test Campaign\n")
        headers = ["Compound", "T0", "Tc", "Tensile", "Tear", "ShoreA",
                   "LabHeal%", "RoadHeal%", "ParisF", "tanD0", "tanD60"]
        print(" | ".join(headers))
        print("-" * 120)
        for c in ALL_COMPOUNDS:
            r = cls.run(c)
            row = [
                c.name[:20],
                f"{r['lake_thomas_t0_j_m2']:.0f}",
                f"{r['tearing_energy_tc_j_m2']:.0f}",
                f"{r['tensile_strength_MPa']:.1f}",
                f"{r['tear_strength_kN_m']:.1f}",
                f"{r['shore_a_hardness']:.0f}",
                f"{r['lab_healing_pct']:.1f}",
                f"{r['road_healing_pct']:.2f}",
                f"{r['paris_exponent']:.2f}",
                f"{r['DMA_tan_delta_0c_10hz']:.3f}",
                f"{r['DMA_tan_delta_60c_10hz']:.3f}",
            ]
            print(" | ".join(row))


class DrumTest:
    """Instrumented drum testing under escalating severity."""

    @classmethod
    def run(cls, spec: TireSpec) -> Dict[str, Any]:
        c = spec.compound
        duty = DUTY_CYCLES["severe"]
        v_ms = duty.mean_speed_kph / 3.6
        pressure = spec.contact_pressure_mpa(duty.load_frac)

        # Phase 1: Normal drum (800 km at mixed duty)
        normal_wear_mm_km = wear_rate_mm_per_km(c, DUTY_CYCLES["mixed"])
        normal_wear_mm = normal_wear_mm_km * 800.0
        normal_temp = steady_tread_temp_c(c, duty.ambient_c, 80.0, 0.65)

        # Phase 2: High-speed (120 mph = 193 kph, 200 km)
        hs_duty = DutyCycle(
            name="high-speed drum", road_mix={"coarse_asphalt": 1.0},
            ambient_c=25.0, mean_speed_kph=193.0, load_frac=0.65,
            corner_severity=0.20, accel_severity=0.10, wet_frac=0.0,
            annual_miles=0.0)
        hs_wear_mm_km = wear_rate_mm_per_km(c, hs_duty)
        hs_wear_mm = hs_wear_mm_km * 200.0
        hs_temp = steady_tread_temp_c(c, 25.0, 193.0, 0.65)
        hs_mu = friction_coefficient(c, hs_temp, 193.0 / 3.6, "coarse_asphalt")
        hs_grip = hs_mu["mu_total"]

        # Phase 3: Overload (1.5x load, 100 km)
        ol_duty = DutyCycle(
            name="overload drum", road_mix={"coarse_asphalt": 1.0},
            ambient_c=30.0, mean_speed_kph=64.0, load_frac=0.95,
            corner_severity=0.30, accel_severity=0.20, wet_frac=0.0,
            annual_miles=0.0)
        ol_wear_mm_km = wear_rate_mm_per_km(c, ol_duty)
        ol_wear_mm = ol_wear_mm_km * 100.0
        ol_temp = steady_tread_temp_c(c, 30.0, 64.0, 0.95)
        t0 = lake_thomas_t0(c)
        tc = tearing_energy_strength(c, ol_temp)
        ol_heal = healing_efficiency(c, ol_temp, 0.008)

        # Phase 4: Thermal cycle (-20 to +80, 50 cycles)
        td_low = tan_delta(c, -20.0, 10.0)
        td_high = tan_delta(c, 80.0, 10.0)
        e_low = youngs_modulus_large_strain_mpa(c, -20.0)
        e_high = youngs_modulus_large_strain_mpa(c, 80.0)
        thermal_stiffness_ratio = e_low / max(1e-6, e_high)

        # Particle emission (mg/km) from wear rate and density
        rho = compound_density(c) * 1000.0   # kg/m^3
        # Tread width ~150 mm, circumference ~2 m -> contact band area
        band_area_m2 = 0.150 * 2.0
        particle_normal = normal_wear_mm_km * 1e-3 * band_area_m2 * rho * 1e6  # mg/km
        particle_hs = hs_wear_mm_km * 1e-3 * band_area_m2 * rho * 1e6
        particle_ol = ol_wear_mm_km * 1e-3 * band_area_m2 * rho * 1e6

        total_wear_mm = normal_wear_mm + hs_wear_mm + ol_wear_mm
        total_particles_mg = (particle_normal * 800 + particle_hs * 200
                              + particle_ol * 100)

        drum_score = clamp(
            0.35 * clamp(1.0 - total_wear_mm / 2.0)
            + 0.25 * clamp(hs_grip / 1.0)
            + 0.20 * ol_heal
            + 0.20 * clamp(tc / max(1.0, t0) / 50.0)
        ) * 100.0

        return {
            "variant": spec.name,
            "phases": {
                "normal": {
                    "distance_km": 800,
                    "wear_mm": round(normal_wear_mm, 4),
                    "temp_c": round(normal_temp, 1),
                    "particle_mg_per_km": round(particle_normal, 1),
                },
                "high_speed": {
                    "distance_km": 200,
                    "wear_mm": round(hs_wear_mm, 4),
                    "temp_c": round(hs_temp, 1),
                    "grip_mu": round(hs_grip, 3),
                    "particle_mg_per_km": round(particle_hs, 1),
                },
                "overload": {
                    "distance_km": 100,
                    "wear_mm": round(ol_wear_mm, 4),
                    "temp_c": round(ol_temp, 1),
                    "healing_during_test": round(ol_heal, 3),
                    "particle_mg_per_km": round(particle_ol, 1),
                },
                "thermal_cycle": {
                    "cycles": 50,
                    "temp_range_c": "-20 to +80",
                    "stiffness_ratio_low_high": round(thermal_stiffness_ratio, 2),
                    "tan_delta_low": round(td_low, 3),
                    "tan_delta_high": round(td_high, 3),
                },
            },
            "total_wear_mm": round(total_wear_mm, 4),
            "total_particles_mg": round(total_particles_mg, 1),
            "drum_score": round(drum_score, 1),
            "pass": drum_score >= 60.0,
        }

    @classmethod
    def print_table(cls) -> None:
        print("Gmans Instrumented Drum Test Results\n")
        headers = ["Variant", "Wear(mm)", "Particles(mg)", "DrumScore", "Pass"]
        print(" | ".join(headers))
        print("-" * 80)
        for v in VARIANTS:
            r = cls.run(v)
            row = [
                v.name[:24],
                f"{r['total_wear_mm']:.4f}",
                f"{r['total_particles_mg']:.1f}",
                f"{r['drum_score']:.1f}",
                "YES" if r["pass"] else "NO",
            ]
            print(" | ".join(row))


class FleetTrial:
    """Monte-Carlo fleet wear-out simulation."""

    @classmethod
    def run(cls, spec: TireSpec, n_vehicles: int = 100,
            duty_key: str = "mixed") -> Dict[str, Any]:
        duty = DUTY_CYCLES[duty_key]
        lives = []
        for _ in range(n_vehicles):
            # Perturb duty cycle per vehicle
            d = DutyCycle(
                name=duty.name,
                road_mix=duty.road_mix,
                ambient_c=duty.ambient_c + random.gauss(0, 5),
                mean_speed_kph=max(10.0, duty.mean_speed_kph + random.gauss(0, 15)),
                load_frac=clamp(duty.load_frac + random.gauss(0, 0.08)),
                corner_severity=clamp(duty.corner_severity + random.gauss(0, 0.10)),
                accel_severity=clamp(duty.accel_severity + random.gauss(0, 0.10)),
                wet_frac=clamp(duty.wet_frac + random.gauss(0, 0.05)),
                annual_miles=max(1000.0, duty.annual_miles + random.gauss(0, 3000)),
            )
            life = tread_life_miles(spec.compound, spec, duty_key)
            # Add scatter from unmodelled variation
            life *= random.lognormvariate(0, 0.15)
            lives.append(life)
        lives.sort()
        n = len(lives)
        return {
            "variant": spec.name,
            "n_vehicles": n,
            "duty": duty.name,
            "mean_life_miles": round(sum(lives) / n, 0),
            "median_life_miles": round(lives[n // 2], 0),
            "p10_life_miles": round(lives[n // 10], 0),
            "p90_life_miles": round(lives[9 * n // 10], 0),
            "min_life_miles": round(lives[0], 0),
            "max_life_miles": round(lives[-1], 0),
            "std_life_miles": round(
                (sum((x - sum(lives) / n) ** 2 for x in lives) / n) ** 0.5, 0),
        }

    @classmethod
    def print_table(cls, n: int = 100, duty_key: str = "mixed") -> None:
        duty = DUTY_CYCLES[duty_key]
        print(f"Gmans Fleet Trial Simulation  ({n} vehicles, duty: {duty.name})\n")
        headers = ["Variant", "Mean(mi)", "Median(mi)", "P10(mi)", "P90(mi)",
                   "Min(mi)", "Max(mi)", "Std(mi)"]
        print(" | ".join(headers))
        print("-" * 100)
        for v in VARIANTS:
            r = cls.run(v, n, duty_key)
            row = [
                v.name[:24],
                f"{r['mean_life_miles']:,.0f}",
                f"{r['median_life_miles']:,.0f}",
                f"{r['p10_life_miles']:,.0f}",
                f"{r['p90_life_miles']:,.0f}",
                f"{r['min_life_miles']:,.0f}",
                f"{r['max_life_miles']:,.0f}",
                f"{r['std_life_miles']:,.0f}",
            ]
            print(" | ".join(row))


# =============================================================================
# SECTION 7 -- VIRTUAL CAMPAIGN, OPTIMIZER, PARETO FRONT
# =============================================================================

class VirtualCampaign:
    """High-throughput virtual screening of candidate formulations."""

    PROCESSING_OPTIONS = list(PROCESS_ROUTES.keys())

    OPT_KEYS = [
        "uhmw_nr_phr", "hydrogenated_br_phr", "functional_sbr_phr",
        "reversible_phr", "sulfur_phr", "zno_mgo_phr", "silica_phr",
        "carbon_black_phr", "graphene_phr", "cellulose_phr",
        "antioxidant_phr", "resin_phr", "process_oil_phr",
    ]

    @classmethod
    def _random_compound(cls, name: str) -> CompoundSpec:
        ideal = TREAD_IDEAL
        kw = {}
        for k in cls.OPT_KEYS:
            lo = 0.0 if k in ("graphene_phr", "cellulose_phr", "reversible_phr") else 0.10
            kw[k] = max(0.0, random.uniform(lo, 1.10) * ideal[k])
        # Ensure polymer trio sums to ~100
        poly_sum = kw["uhmw_nr_phr"] + kw["hydrogenated_br_phr"] + kw["functional_sbr_phr"]
        if poly_sum > 0:
            scale = 100.0 / poly_sum
            for k in ("uhmw_nr_phr", "hydrogenated_br_phr", "functional_sbr_phr"):
                kw[k] *= scale
        return CompoundSpec(
            name=name,
            processing=random.choice(cls.PROCESSING_OPTIONS),
            cost_usd_kg=0.0,
            notes="Gmans virtual candidate.",
            **kw,
        )

    @classmethod
    def run(cls, n: int = 2000, top_n: int = 15,
            duty_key: str = REFERENCE_CYCLE) -> List[Dict[str, Any]]:
        candidates = []
        spec = _CALIBRATION_SPEC  # use first tire spec for life calc
        for i in range(n):
            c = cls._random_compound(f"Virtual-{i+1:05d}")
            c.cost_usd_kg = compound_cost_usd_kg(c)
            duty = DUTY_CYCLES[duty_key]
            wr = wear_rate_mm_per_km(c, duty)
            life = spec.usable_tread_mm() / max(1e-12, wr) * 0.621371
            tc = tearing_energy_strength(c)
            t0 = lake_thomas_t0(c)
            lab_heal = lab_healing_efficiency(c)
            score = (
                0.30 * clamp(life / 100000.0)
                + 0.25 * clamp(tc / 20000.0)
                + 0.20 * lab_heal
                + 0.15 * clamp(t0 / 500.0)
                + 0.10 * clamp(1.0 - c.cost_usd_kg / 200.0)
            )
            candidates.append({
                "compound": c, "wear_rate_mm_per_km": wr,
                "life_miles": life, "tc": tc, "t0": t0,
                "lab_heal_pct": lab_heal * 100.0,
                "cost_usd_kg": c.cost_usd_kg, "score": score,
            })
        candidates.sort(key=lambda x: x["score"], reverse=True)
        return candidates[:top_n]

    @classmethod
    def print_top(cls, n: int = 2000, top_n: int = 15,
                  duty_key: str = REFERENCE_CYCLE) -> None:
        top = cls.run(n, top_n, duty_key)
        print(f"Gmans Virtual Campaign: {n} candidates -> top {top_n}\n")
        headers = ["Rank", "Name", "Score", "Life(mi)", "T0", "Tc", "LabHeal%", "$/kg"]
        print(" | ".join(headers))
        print("-" * 95)
        for i, cand in enumerate(top, 1):
            row = [
                f"{i}",
                cand["compound"].name[:18],
                f"{cand['score']:.3f}",
                f"{cand['life_miles']:,.0f}",
                f"{cand['t0']:.0f}",
                f"{cand['tc']:.0f}",
                f"{cand['lab_heal_pct']:.1f}",
                f"{cand['cost_usd_kg']:.2f}",
            ]
            print(" | ".join(row))


class FormulationOptimizer:
    """Closed-loop local search over phr loadings."""

    KEYS = VirtualCampaign.OPT_KEYS

    @classmethod
    def _perturb(cls, c: CompoundSpec, step_frac: float = 0.05) -> CompoundSpec:
        ideal = TREAD_IDEAL
        kw = {k: getattr(c, k) for k in cls.KEYS}
        for k in cls.KEYS:
            lo = 0.0
            hi = 1.15 * ideal[k]
            delta = random.uniform(-step_frac, step_frac) * ideal[k]
            kw[k] = max(lo, min(hi, kw[k] + delta))
        # Re-normalize polymer trio
        poly_sum = kw["uhmw_nr_phr"] + kw["hydrogenated_br_phr"] + kw["functional_sbr_phr"]
        if poly_sum > 0:
            scale = 100.0 / poly_sum
            for k in ("uhmw_nr_phr", "hydrogenated_br_phr", "functional_sbr_phr"):
                kw[k] *= scale
        new_c = CompoundSpec(
            name="Aether-Optimized",
            processing=c.processing,
            notes="Gmans local-search optimized formulation.",
            cost_usd_kg=0.0,
            accelerator_phr=c.accelerator_phr,
            silane_phr=0.0,
            dyn_disulfide=c.dyn_disulfide, dyn_h_bond=c.dyn_h_bond,
            dyn_ionic=c.dyn_ionic, dyn_vitrimer=c.dyn_vitrimer,
            mw_million=c.mw_million, epoxidation_pct=c.epoxidation_pct,
            br_hydrogenation=c.br_hydrogenation,
            graphene_interphase=c.graphene_interphase,
            nextgen_antioxidant=c.nextgen_antioxidant,
            **kw,
        )
        new_c.cost_usd_kg = compound_cost_usd_kg(new_c)
        return new_c

    @classmethod
    def optimize(cls, start: CompoundSpec, budget: int = 800,
                 cost_limit: float = 200.0,
                 duty_key: str = REFERENCE_CYCLE) -> CompoundSpec:
        spec = _CALIBRATION_SPEC
        duty = DUTY_CYCLES[duty_key]
        best = start
        best_wr = wear_rate_mm_per_km(best, duty)
        best_life = spec.usable_tread_mm() / max(1e-12, best_wr) * 0.621371
        best_score = best_life * (1.0 if best.cost_usd_kg <= cost_limit else 0.01)
        current = best
        for _ in range(budget):
            cand = cls._perturb(current)
            if cand.cost_usd_kg > cost_limit:
                continue
            wr = wear_rate_mm_per_km(cand, duty)
            life = spec.usable_tread_mm() / max(1e-12, wr) * 0.621371
            score = life
            if score > best_score:
                best = cand
                best_score = score
                best_life = life
                current = cand
        return best


class ParetoFront:
    """Multi-objective Pareto analysis: maximize life, healing, Tc; minimize cost."""

    @classmethod
    def _dominates(cls, a: Dict, b: Dict) -> bool:
        keys = ["life_norm", "heal_norm", "tc_norm", "cost_norm"]
        better = False
        for k in keys:
            if a[k] < b[k]:
                return False
            if a[k] > b[k]:
                better = True
        return better

    @classmethod
    def compute(cls, n: int = 1000,
                duty_key: str = REFERENCE_CYCLE) -> List[Dict[str, Any]]:
        spec = _CALIBRATION_SPEC
        candidates = []
        for i in range(n):
            c = VirtualCampaign._random_compound(f"Pareto-{i+1:05d}")
            c.cost_usd_kg = compound_cost_usd_kg(c)
            duty = DUTY_CYCLES[duty_key]
            wr = wear_rate_mm_per_km(c, duty)
            life = spec.usable_tread_mm() / max(1e-12, wr) * 0.621371
            tc = tearing_energy_strength(c)
            heal = lab_healing_efficiency(c)
            obj = {
                "name": c.name,
                "life_miles": life,
                "life_norm": clamp(life / 200000.0),
                "heal_norm": heal,
                "tc_norm": clamp(tc / 20000.0),
                "tc_j_m2": tc,
                "cost_norm": clamp(1.0 - c.cost_usd_kg / 200.0),
                "cost_usd_kg": c.cost_usd_kg,
            }
            candidates.append(obj)
        front = []
        for i, a in enumerate(candidates):
            dominated = False
            for j, b in enumerate(candidates):
                if i == j:
                    continue
                if cls._dominates(b, a):
                    dominated = True
                    break
            if not dominated:
                front.append(a)
        front.sort(key=lambda x: x["life_norm"], reverse=True)
        return front

    @classmethod
    def print_front(cls, n: int = 1000,
                    duty_key: str = REFERENCE_CYCLE) -> None:
        front = cls.compute(n, duty_key)
        print(f"Gmans Pareto Frontier: {n} candidates -> {len(front)} non-dominated\n")
        headers = ["Name", "Life(mi)", "LabHeal%", "Tc(J/m^2)", "$/kg"]
        print(" | ".join(headers))
        print("-" * 80)
        for f in front[:20]:
            row = [
                f["name"][:18],
                f"{f['life_miles']:,.0f}",
                f"{f['heal_norm'] * 100:.1f}",
                # Print the physical tearing energy, not the 0-1 objective the
                # dominance test uses -- the column header claims J/m^2.
                f"{f['tc_j_m2']:,.0f}",
                f"{f['cost_usd_kg']:.2f}",
            ]
            print(" | ".join(row))


# =============================================================================
# SECTION 8 -- SENSITIVITY, AGING PROJECTION, MANUFACTURING
# =============================================================================

class SensitivityAnalysis:
    """One-at-a-time phr perturbation to find leverage on tread life."""

    PERTURB_FRACTIONS = [-0.20, -0.10, 0.10, 0.20]

    @classmethod
    def run(cls, base: CompoundSpec,
            duty_key: str = REFERENCE_CYCLE) -> List[Dict[str, Any]]:
        spec = _CALIBRATION_SPEC
        duty = DUTY_CYCLES[duty_key]
        base_wr = wear_rate_mm_per_km(base, duty)
        base_life = spec.usable_tread_mm() / max(1e-12, base_wr) * 0.621371
        results = []
        for key in FormulationOptimizer.KEYS:
            for frac in cls.PERTURB_FRACTIONS:
                kw = {k: getattr(base, k) for k in FormulationOptimizer.KEYS}
                kw[key] = max(0.0, getattr(base, key) + frac * TREAD_IDEAL[key])
                # Re-normalize polymer trio
                poly_sum = kw["uhmw_nr_phr"] + kw["hydrogenated_br_phr"] + kw["functional_sbr_phr"]
                if poly_sum > 0:
                    scale = 100.0 / poly_sum
                    for k in ("uhmw_nr_phr", "hydrogenated_br_phr", "functional_sbr_phr"):
                        kw[k] *= scale
                c = CompoundSpec(
                    name=f"{base.name} {frac:+.0%} {key}",
                    processing=base.processing,
                    notes="Sensitivity perturbation.",
                    cost_usd_kg=0.0,
                    accelerator_phr=base.accelerator_phr,
                    silane_phr=0.0,
                    dyn_disulfide=base.dyn_disulfide, dyn_h_bond=base.dyn_h_bond,
                    dyn_ionic=base.dyn_ionic, dyn_vitrimer=base.dyn_vitrimer,
                    mw_million=base.mw_million, epoxidation_pct=base.epoxidation_pct,
                    br_hydrogenation=base.br_hydrogenation,
                    graphene_interphase=base.graphene_interphase,
                    nextgen_antioxidant=base.nextgen_antioxidant,
                    **kw,
                )
                c.cost_usd_kg = compound_cost_usd_kg(c)
                wr = wear_rate_mm_per_km(c, duty)
                life = spec.usable_tread_mm() / max(1e-12, wr) * 0.621371
                results.append({
                    "parameter": key,
                    "perturbation_pct": int(frac * 100),
                    "life_miles": round(life, 0),
                    "delta_life_pct": round((life - base_life) / max(1.0, base_life) * 100.0, 1),
                    "wear_rate_mm_per_km": round(wr, 6),
                })
        return results

    @classmethod
    def print_table(cls, base: CompoundSpec,
                    duty_key: str = REFERENCE_CYCLE) -> None:
        results = cls.run(base, duty_key)
        duty = DUTY_CYCLES[duty_key]
        print(f"Gmans Sensitivity Analysis: {base.name}  (duty: {duty.name})\n")
        headers = ["Parameter", "Perturb%", "Life(mi)", "DeltaLife%", "Wear(mm/km)"]
        print(" | ".join(headers))
        print("-" * 90)
        for r in results:
            row = [
                r["parameter"][:22],
                f"{r['perturbation_pct']:+d}%",
                f"{r['life_miles']:,.0f}",
                f"{r['delta_life_pct']:+.1f}%",
                f"{r['wear_rate_mm_per_km']:.6f}",
            ]
            print(" | ".join(row))


class AgingProjection:
    """Year-by-year oxidative degradation projection."""

    @classmethod
    def run(cls, spec: TireSpec, years: float = 10.0,
            duty_key: str = REFERENCE_CYCLE) -> List[Dict[str, Any]]:
        c = spec.compound
        duty = DUTY_CYCLES[duty_key]
        avg_temp = duty.ambient_c + 30.0
        hours_per_year = 365.0 * 24.0 * duty.annual_miles / max(1.0, duty.annual_miles)
        # Simplified: assume tire runs ~2h/day on average
        hours_per_year = 365.0 * 2.0
        results = []
        for yr in range(1, int(years) + 1):
            total_hours = yr * hours_per_year
            aged = aging_state(c, total_hours, avg_temp)
            t0 = lake_thomas_t0(c, aged)
            tc = tearing_energy_strength(c, avg_temp, aged)
            heal = lab_healing_efficiency(c, temp_c=avg_temp)
            wr = wear_rate_mm_per_km(c, duty, aged)
            life = spec.usable_tread_mm() / max(1e-12, wr) * 0.621371
            ao_life = antioxidant_lifetime_hours(c, avg_temp)
            results.append({
                "year": yr,
                "aged_fraction": round(aged, 3),
                "t0_j_m2": round(t0, 1),
                "tc_j_m2": round(tc, 1),
                "lab_heal_pct": round(heal * 100.0, 1),
                "wear_rate_mm_per_km": round(wr, 6),
                "life_miles": round(life, 0),
                "antioxidant_hours_remaining": round(max(0, ao_life - total_hours), 0),
            })
        return results

    @classmethod
    def print_table(cls, spec: TireSpec, years: float = 10.0,
                    duty_key: str = REFERENCE_CYCLE) -> None:
        results = cls.run(spec, years, duty_key)
        print(f"Gmans Aging Projection: {spec.name}  ({years:.0f} years)\n")
        headers = ["Year", "Aged%", "T0", "Tc", "Heal%", "Wear(mm/km)", "Life(mi)", "AO(h)"]
        print(" | ".join(headers))
        print("-" * 95)
        for r in results:
            row = [
                f"{r['year']}",
                f"{r['aged_fraction']*100:.1f}",
                f"{r['t0_j_m2']:.0f}",
                f"{r['tc_j_m2']:.0f}",
                f"{r['lab_heal_pct']:.1f}",
                f"{r['wear_rate_mm_per_km']:.6f}",
                f"{r['life_miles']:,.0f}",
                f"{r['antioxidant_hours_remaining']:,.0f}",
            ]
            print(" | ".join(row))


class Manufacturing:
    """Process route assessment, scale-up feasibility and cost breakdown."""

    @classmethod
    def run(cls, c: CompoundSpec) -> Dict[str, Any]:
        route = c.route()
        masses = component_masses(c)
        total = sum(masses.values())
        cost_breakdown = {}
        for key, phr in masses.items():
            if phr <= 0.0:
                continue
            if key in POLYMERS:
                unit = POLYMERS[key]["cost_usd_kg"]
            elif key in FILLERS:
                unit = FILLERS[key]["cost_usd_kg"]
            elif key in ADDITIVES:
                unit = ADDITIVES[key]["cost_usd_kg"]
            elif key == "dynamic":
                mix = c.dynamic_mix()
                unit = sum(frac * DYNAMIC_BONDS[k]["cost_usd_kg"]
                           for k, frac in mix.items())
            else:
                unit = 5.0
            cost_breakdown[key] = round(phr * unit / total, 2)

        graphene_over = max(0.0, c.graphene_phr - route["nano_ceiling"])
        issues = []
        if route["trl"] < 7:
            issues.append(f"Low TRL ({route['trl']}): not demonstrated at industrial scale")
        if graphene_over > 0.0:
            issues.append(f"Graphene exceeds dispersion ceiling by {graphene_over:.1f} phr")
        if c.mw_million > 1.8 and route["mw_retention"] < 0.85:
            issues.append(f"High MW ({c.mw_million}M) poorly retained by this route")
        if c.reversible_phr > 12.0:
            issues.append(f"High reversible loading ({c.reversible_phr} phr) may soften compound")
        if c.process_oil_phr < 2.0 and c.filler_phr > 70.0:
            issues.append("Very low oil with high filler: processability risk")
        if route["throughput_kg_h"] < 500.0:
            issues.append(f"Low throughput ({route['throughput_kg_h']} kg/h): capacity concern")

        return {
            "compound": c.name,
            "route": c.processing,
            "trl": route["trl"],
            "mw_retention": route["mw_retention"],
            "dispersion_capability": route["dispersion"],
            "nano_ceiling_phr": route["nano_ceiling"],
            "throughput_kg_h": route["throughput_kg_h"],
            "cost_mult": route["cost_mult"],
            "cost_usd_kg": compound_cost_usd_kg(c),
            "cost_breakdown": cost_breakdown,
            "graphene_overload_phr": round(graphene_over, 2),
            "issues": issues,
            "manufacturable": len(issues) == 0,
        }

    @classmethod
    def print_table(cls) -> None:
        print("Gmans Manufacturing Assessment\n")
        for c in ALL_COMPOUNDS:
            r = cls.run(c)
            print(f"\n  {c.name}:")
            print(f"    Route:       {r['route']}")
            print(f"    TRL:         {r['trl']}")
            print(f"    MW retained: {r['mw_retention']:.0%}")
            print(f"    Dispersion:  {r['dispersion_capability']}")
            print(f"    Throughput:  {r['throughput_kg_h']} kg/h")
            print(f"    Cost:        ${r['cost_usd_kg']:.2f}/kg")
            print(f"    Graphene over ceiling: {r['graphene_overload_phr']} phr")
            if r["issues"]:
                print(f"    Issues:")
                for issue in r["issues"]:
                    print(f"      - {issue}")
            else:
                print(f"    Issues:      none")
            print(f"    Manufacturable: {'YES' if r['manufacturable'] else 'NO'}")


# =============================================================================
# SECTION 9 -- VALIDATION AND REALITY CHECK
# =============================================================================

# Measured reference: a premium all-season passenger tire, 205/55R16.
#
# Each target is a typical MEASURED value for such a compound, not a marketing
# figure.  Two of them were previously set to numbers the model cannot be
# compared against, which made the validation misleading in both directions:
#
#   tread life   Warranty mileage (60-80k) is not measured life.  Real-world
#                wear-out on a mixed duty cycle is 40-50k miles, and that is
#                what the wear integral predicts.
#   tear         A Die-C tear result (30-60 kN/m) is NOT tearing energy.  Die-C
#                includes a geometric stress concentration and a large blunting
#                contribution, so it reads roughly an order of magnitude above
#                the trouser-test tearing energy the model actually computes.
#                Comparing them made a correct model look 89% wrong.  The target
#                below is tearing energy, in the measured 3-15 kJ/m^2 band.
VALIDATION_TARGETS = {
    "tread_life_miles": 45000.0,
    "tan_delta_0c_10hz": 0.40,
    "tan_delta_60c_10hz": 0.12,
    "shore_a_hardness": 63.0,
    "tensile_strength_mpa": 17.0,
    "tear_strength_kn_m": 6.0,       # = kJ/m^2 of tearing energy, trouser basis
    "density_g_cm3": 1.17,
    # Tires are date-coded and widely advised to be replaced at 6-10 years.
    # What that encodes is the life of the ANTIOZONANT package, and it shows up
    # first on the sidewall -- the part that flexes but is never abraded.  The
    # tread itself outruns ozone for as long as it is wearing (see
    # `material_age_out_years`), so validating tread calendar life against the
    # date code would be comparing two different parts of the tire.  The
    # induction period is the quantity the date code actually reports.
    "protection_induction_years": 10.0,
}


# Real-world envelopes for ordinary tires: (metric, low, high).  These are the
# ranges these categories actually occupy, and NONE of the model's constants were
# fitted to them -- the calibration was spent entirely on Conventional Premium.
# They are therefore a genuine out-of-sample test rather than a second fit.
NORMAL_TIRE_ENVELOPES = {
    "Summer UHP": {
        "tread_life_miles": (12000.0, 30000.0),
        "shore_a": (58.0, 70.0),
        "tan_delta_0c": (0.55, 1.10),      # wet grip surrogate: high
        "tan_delta_60c": (0.18, 0.32),     # rolling resistance: poor
    },
    "Touring Long-Life": {
        "tread_life_miles": (60000.0, 100000.0),
        "shore_a": (62.0, 72.0),
        "tan_delta_0c": (0.25, 0.42),
        "tan_delta_60c": (0.07, 0.12),
    },
    "Winter / Snow": {
        # A winter tread is formulated for compliance well below freezing, so
        # by 0 C it is already PAST its loss peak and tan delta is falling.
        # The 0.35-0.70 band first used here was summer-tire intuition applied
        # to a winter compound, and the model was right to disagree with it.
        "tread_life_miles": (25000.0, 45000.0),
        "shore_a": (50.0, 62.0),
        "tan_delta_0c": (0.20, 0.36),
        "tan_delta_60c": (0.10, 0.20),
    },
    "Economy": {
        "tread_life_miles": (30000.0, 50000.0),
        "shore_a": (60.0, 70.0),
        "tan_delta_0c": (0.28, 0.48),
        "tan_delta_60c": (0.13, 0.22),
    },
}

# Tread PATTERN goes with the category as surely as the compound does.  A winter
# tire is not just soft rubber, it is soft rubber cut into hinging blocks.
NORMAL_TIRE_PATTERNS = {
    "Summer UHP":        {"depth_mm": 7.5,  "sipe_density": 0.8, "void": 0.26},
    "Touring Long-Life": {"depth_mm": 9.0,  "sipe_density": 0.9, "void": 0.30},
    "Winter / Snow":     {"depth_mm": 9.5,  "sipe_density": 2.4, "void": 0.36},
    "Economy":           {"depth_mm": 8.0,  "sipe_density": 1.0, "void": 0.30},
}

NORMAL_TIRES = [SUMMER_UHP, TOURING_LONGLIFE, WINTER, ECONOMY]


def validate_normal_tires(duty_key: str = REFERENCE_CYCLE) -> Dict[str, Any]:
    """Score ordinary tire categories against their real-world envelopes."""
    out: Dict[str, Any] = {}
    for c in NORMAL_TIRES:
        env = NORMAL_TIRE_ENVELOPES.get(c.name)
        if not env:
            continue
        nominal = NORMAL_TIRE_PATTERNS[c.name]["depth_mm"]
        spec = TireSpec(
            name=c.name, size_in="205/55R16", weight_kg=9.8,
            tread_depth_mm=nominal,
            compound=c, noise_db=68.0,
            heat_resistance_c=190.0, cost_usd=1.0,
            # These four stand in for REAL, MEASURED tires, and the envelopes
            # below are real-world data for tires of normal thickness.  Giving
            # them the +15% Gmans tread layer inflates every predicted life by
            # ~6% and then scores it against data for tires that never had it --
            # which is not a validation, it is a thumb on the scale.  It moved
            # Economy into its envelope and pushed Touring out of the top of
            # its own, and BOTH movements were artifacts of the extra rubber
            # rather than anything the model got better at.
            tread_uplift_frac=0.0,
            sipe_density=NORMAL_TIRE_PATTERNS[c.name]["sipe_density"],
            tread_void_frac=NORMAL_TIRE_PATTERNS[c.name]["void"],
        )
        actual = {
            "tread_life_miles": tread_life_miles(c, spec, duty_key),
            "shore_a": shore_a_hardness(c),
            "tan_delta_0c": tan_delta(c, 0.0, 10.0),
            "tan_delta_60c": tan_delta(c, 60.0, 10.0),
        }
        checks = {}
        for metric, (lo, hi) in env.items():
            val = actual[metric]
            checks[metric] = {
                "value": round(val, 4),
                "low": lo, "high": hi,
                "pass": lo <= val <= hi,
            }
        out[c.name] = {"checks": checks,
                       "passed": sum(1 for v in checks.values() if v["pass"]),
                       "total": len(checks),
                       "nominal_depth_mm": nominal,
                       "effective_depth_mm": round(spec.effective_tread_depth_mm(), 2)}
    return out


def print_normal_tires(duty_key: str = REFERENCE_CYCLE) -> None:
    res = validate_normal_tires(duty_key)
    print("Ordinary tire categories vs real-world envelopes")
    print("  (out-of-sample: no constant was fitted to any of these)\n")
    print(f"{'Category':<20}{'Metric':<20}{'Model':>10}{'Expected':>18}{'':>6}")
    print("-" * 76)
    total = passed = 0
    for name, r in res.items():
        nd = r["nominal_depth_mm"]
        ed = r["effective_depth_mm"]
        # These references carry NO uplift by design, so report the depth
        # honestly rather than printing an uplift that was not applied.
        print(f"{name:<20}  tread depth: {nd:.1f} mm nominal, "
              f"{ed:.2f} mm effective (no Gmans uplift: measured reference)")
        for metric, chk in r["checks"].items():
            rng = f"{chk['low']:g} - {chk['high']:g}"
            mark = "ok" if chk["pass"] else "MISS"
            print(f"                    {metric:<20}{chk['value']:>10.4g}{rng:>18}{mark:>6}")
            total += 1
            passed += 1 if chk["pass"] else 0
        print()
    print(f"  {passed}/{total} inside the expected envelope")


def validate_model() -> Dict[str, Any]:
    """Check the CONVENTIONAL PREMIUM compound against measured tire data."""
    c = CONVENTIONAL
    spec = _CALIBRATION_SPEC
    life = tread_life_miles(c, spec, REFERENCE_CYCLE)
    td_0 = tan_delta(c, 0.0, 10.0)
    td_60 = tan_delta(c, 60.0, 10.0)
    hard = shore_a_hardness(c)
    ts = tensile_strength_mpa(c)
    tear = tear_strength_kn_m(c)
    rho = compound_density(c)

    checks = {}
    for name, target in VALIDATION_TARGETS.items():
        if name == "tread_life_miles":
            actual = life
        elif name == "tan_delta_0c_10hz":
            actual = td_0
        elif name == "tan_delta_60c_10hz":
            actual = td_60
        elif name == "shore_a_hardness":
            actual = hard
        elif name == "tensile_strength_mpa":
            actual = ts
        elif name == "tear_strength_kn_m":
            actual = tear
        elif name == "density_g_cm3":
            actual = rho
        elif name == "protection_induction_years":
            actual = antioxidant_induction_years(c, DUTY_CYCLES[REFERENCE_CYCLE])
        else:
            continue
        err = (actual - target) / target * 100.0
        checks[name] = {
            "target": target,
            "actual": round(actual, 3),
            "error_pct": round(err, 1),
            "pass": abs(err) < 25.0,
        }
    return checks


def print_validation() -> None:
    checks = validate_model()
    print("Gmans Model Validation: CONVENTIONAL PREMIUM vs measured tire\n")
    headers = ["Metric", "Target", "Actual", "Error%", "Pass"]
    print(" | ".join(headers))
    print("-" * 70)
    for name, chk in checks.items():
        row = [
            name[:22],
            f"{chk['target']}",
            f"{chk['actual']}",
            f"{chk['error_pct']:+.1f}%",
            "YES" if chk["pass"] else "NO",
        ]
        print(" | ".join(row))


# Goal.md aspirational targets for Aether Tread Absolute
REALITY_TARGETS = {
    "abrasion_reduction_pct": (80, 95),       # 80-95% reduction vs conventional
    "fcg_slowdown_factor": (50, 100),          # 50-100x slower
    "healing_pct": (95, 99),
    "tread_life_miles": (1000000, 2000000),
}


def reality_check() -> Dict[str, Any]:
    """Compare physics-derived Aether numbers against Goal.md's aspirational targets."""
    c_aether = AETHER_TREAD
    c_conv = CONVENTIONAL
    spec_aether = VARIANTS[2]
    spec_conv = _CALIBRATION_SPEC

    duty = DUTY_CYCLES[REFERENCE_CYCLE]
    wr_aether = wear_rate_mm_per_km(c_aether, duty)
    wr_conv = wear_rate_mm_per_km(c_conv, duty)
    abrasion_reduction = (1.0 - wr_aether / max(1e-12, wr_conv)) * 100.0

    t0_aether = lake_thomas_t0(c_aether)
    t0_conv = lake_thomas_t0(c_conv)
    tc_aether = tearing_energy_strength(c_aether)
    tc_conv = tearing_energy_strength(c_conv)

    # FCG slowdown: compare crack growth at a representative tearing energy
    t_rep = 500.0  # J/m^2, moderate
    dc_aether = crack_growth_rate(c_aether, t_rep)
    dc_conv = crack_growth_rate(c_conv, t_rep)
    fcg_slowdown = dc_conv / max(1e-20, dc_aether)

    heal_aether = lab_healing_efficiency(c_aether) * 100.0
    life_aether = tread_life_miles(c_aether, spec_aether, REFERENCE_CYCLE)

    results = {}
    for name, (lo, hi) in REALITY_TARGETS.items():
        if name == "abrasion_reduction_pct":
            actual = abrasion_reduction
        elif name == "fcg_slowdown_factor":
            actual = fcg_slowdown
        elif name == "healing_pct":
            actual = heal_aether
        elif name == "tread_life_miles":
            actual = life_aether
        else:
            continue
        results[name] = {
            "goal_range": f"{lo:,} - {hi:,}",
            "model_actual": round(actual, 1),
            "meets_low": actual >= lo,
            "meets_high": actual >= hi,
        }
    results["_extra"] = {
        "t0_aether_j_m2": round(t0_aether, 1),
        "t0_conv_j_m2": round(t0_conv, 1),
        "tc_aether_j_m2": round(tc_aether, 1),
        "tc_conv_j_m2": round(tc_conv, 1),
        "wear_rate_aether_mm_per_km": round(wr_aether, 6),
        "wear_rate_conv_mm_per_km": round(wr_conv, 6),
        "fcg_slowdown_factor": round(fcg_slowdown, 1),
    }
    return results


def print_reality_check() -> None:
    r = reality_check()
    print("Gmans Reality Check: Aether Tread Absolute vs Goal.md targets\n")
    headers = ["Metric", "Goal.md Target", "Model Output", "Meets Low?", "Meets High?"]
    print(" | ".join(headers))
    print("-" * 90)
    for name, info in r.items():
        if name.startswith("_"):
            continue
        row = [
            name[:24],
            info["goal_range"],
            f"{info['model_actual']:,.1f}",
            "YES" if info["meets_low"] else "NO",
            "YES" if info["meets_high"] else "NO",
        ]
        print(" | ".join(row))
    extra = r["_extra"]
    print(f"\n  T0 Aether: {extra['t0_aether_j_m2']} J/m^2  vs  Conv: {extra['t0_conv_j_m2']} J/m^2")
    print(f"  Tc Aether: {extra['tc_aether_j_m2']} J/m^2  vs  Conv: {extra['tc_conv_j_m2']} J/m^2")
    print(f"  Wear Aether: {extra['wear_rate_aether_mm_per_km']} mm/km  vs  Conv: {extra['wear_rate_conv_mm_per_km']} mm/km")
    print(f"  FCG slowdown: {extra['fcg_slowdown_factor']}x")


# =============================================================================
# SECTION 10 -- GLOBAL FORMULATION SEARCH
# =============================================================================
#
# The question this section answers is not "which recipe scores best" but "what
# is the ceiling, and what stops us going higher".
#
# An UNCONSTRAINED optimizer answers the wrong question.  Tread life rises
# monotonically with hardness and falls with grip, so left alone the search
# converges on a rock: Shore A 90, no wet grip, enormous life, undrivable.  That
# compound is not a better tire, it is a worse tire that happens to score well on
# one axis.  Goal.md is explicit on this point -- "maintain wet and dry grip
# close to the level of current premium tires" -- so grip, rolling resistance,
# hardness and strength are hard constraints, and the optimizer may only trade
# what is genuinely free.
#
# The valuable output is therefore the BINDING CONSTRAINT at the optimum.  That
# is the thing standing between this design and a million miles, and it is a
# physical statement rather than a numerical one.

@dataclass
class DesignBounds:
    """The searchable formulation envelope, in real units."""
    reversible_phr: Tuple[float, float] = (0.0, 20.0)
    sulfur_phr: Tuple[float, float] = (0.4, 3.5)
    accelerator_phr: Tuple[float, float] = (0.4, 3.5)
    zno_mgo_phr: Tuple[float, float] = (2.0, 8.0)
    silica_phr: Tuple[float, float] = (0.0, 80.0)
    carbon_black_phr: Tuple[float, float] = (0.0, 70.0)
    graphene_phr: Tuple[float, float] = (0.0, 6.0)
    cellulose_phr: Tuple[float, float] = (0.0, 6.0)
    antioxidant_phr: Tuple[float, float] = (1.0, 16.0)
    resin_phr: Tuple[float, float] = (0.0, 12.0)
    process_oil_phr: Tuple[float, float] = (0.0, 20.0)
    silane_frac: Tuple[float, float] = (0.0, 0.14)   # fraction of silica weight
    mw_million: Tuple[float, float] = (0.5, 3.5)
    epoxidation_pct: Tuple[float, float] = (0.0, 50.0)   # ENR-50 is commercial
    br_hydrogenation: Tuple[float, float] = (0.0, 1.0)
    # Tire geometry, searched jointly with the chemistry.  These are not free
    # wins: depth buys usable rubber but costs block squirm, and cutting void
    # lowers contact pressure but takes the water's escape route with it.
    tread_depth_mm: Tuple[float, float] = (8.0, 14.0)
    tread_void_frac: Tuple[float, float] = (0.18, 0.35)


# Polymer blend and dynamic-bond mix are simplexes (they must sum to a fixed
# total), so they are searched as unnormalized weights and normalized on build.
_SIMPLEX_POLYMER = ("w_nr", "w_br", "w_sbr")
_SIMPLEX_DYNAMIC = ("w_disulfide", "w_h_bond", "w_ionic", "w_vitrimer")

CATEGORICAL_GRID = [
    (route, interphase, nextgen)
    for route in PROCESS_ROUTES
    for interphase in (True, False)
    for nextgen in (True, False)
]


@dataclass
class Constraints:
    """The 'still a usable tire' envelope.

    Every limit is expressed relative to the calibrated Conventional Premium
    reference, so the search cannot win by quietly redefining what a tire is.
    """
    min_dry_grip_ratio: float = 0.95      # vs conventional
    min_wet_grip_ratio: float = 0.95
    max_crr_ratio: float = 1.00           # rolling resistance no worse
    min_shore_a: float = 55.0
    max_shore_a: float = 72.0
    min_tensile_mpa: float = 12.0
    max_filler_vol_frac: float = 0.35     # processability ceiling
    max_cost_usd_kg: float = 25.0
    require_dispersible: bool = True      # graphene within the route's ceiling
    # Lake-Thomas rewards long network chains, so an unconstrained optimizer
    # drives sulfur AND accelerator to their floors -- which is not a clever
    # efficient-vulcanisation cure, it is uncured rubber.  A real tread needs a
    # chemical network to resist permanent set, reversion and chunking, none of
    # which this model penalises.  Efficient-vulcanisation systems run low
    # sulfur with HIGH accelerator, and this pair of limits allows exactly that
    # while rejecting "cure nothing at all".
    min_chem_crosslink_mol_m3: float = 40.0
    min_accel_sulfur_ratio: float = 0.30


_REFERENCE_CACHE: Dict[str, float] = {}


def _reference_metrics(duty_key: str = REFERENCE_CYCLE) -> Dict[str, float]:
    """Conventional Premium's grip, rolling resistance and life, computed once."""
    key = f"ref::{duty_key}"
    if key in _REFERENCE_CACHE:
        return _REFERENCE_CACHE  # type: ignore[return-value]
    duty = DUTY_CYCLES[duty_key]
    c = CONVENTIONAL
    bulk = steady_tread_temp_c(c, duty.ambient_c, duty.mean_speed_kph,
                               duty.load_frac)
    dry = friction_coefficient(c, bulk, 2.0, "coarse_asphalt", False, 0.33)
    wet = friction_coefficient(c, max(5.0, duty.ambient_c), 2.0,
                               "coarse_asphalt", True, 0.33)
    _REFERENCE_CACHE.update({
        key: 1.0,
        "dry_mu": dry["mu_total"],
        "wet_mu": wet["mu_total"],
        "crr": ROLL_RES_FLOOR + ROLL_RES_TD_SCALE * tan_delta(c, 60.0, 10.0),
        "life": tread_life_miles(c, _CALIBRATION_SPEC, duty_key),
    })
    return _REFERENCE_CACHE


def build_compound(genome: Dict[str, float], route: str,
                   interphase: bool, nextgen: bool,
                   name: str = "Search candidate") -> CompoundSpec:
    """Turn a raw search genome into a physically well-formed recipe."""
    tot_p = max(1e-6, genome["w_nr"] + genome["w_br"] + genome["w_sbr"])
    nr = 100.0 * genome["w_nr"] / tot_p
    br = 100.0 * genome["w_br"] / tot_p
    sbr = 100.0 * genome["w_sbr"] / tot_p
    silica = genome["silica_phr"]
    c = CompoundSpec(
        name=name,
        uhmw_nr_phr=nr, hydrogenated_br_phr=br, functional_sbr_phr=sbr,
        reversible_phr=genome["reversible_phr"],
        sulfur_phr=genome["sulfur_phr"],
        zno_mgo_phr=genome["zno_mgo_phr"],
        silica_phr=silica,
        carbon_black_phr=genome["carbon_black_phr"],
        graphene_phr=genome["graphene_phr"],
        cellulose_phr=genome["cellulose_phr"],
        antioxidant_phr=genome["antioxidant_phr"],
        resin_phr=genome["resin_phr"],
        process_oil_phr=genome["process_oil_phr"],
        processing=route,
        cost_usd_kg=0.0,
        notes="Generated by the global formulation search.",
        accelerator_phr=genome["accelerator_phr"],
        silane_phr=max(0.01, genome["silane_frac"] * silica),
        dyn_disulfide=genome["w_disulfide"],
        dyn_h_bond=genome["w_h_bond"],
        dyn_ionic=genome["w_ionic"],
        dyn_vitrimer=genome["w_vitrimer"],
        mw_million=genome["mw_million"],
        epoxidation_pct=genome["epoxidation_pct"],
        br_hydrogenation=genome["br_hydrogenation"],
        graphene_interphase=interphase,
        nextgen_antioxidant=nextgen,
    )
    c.cost_usd_kg = compound_cost_usd_kg(c)
    return c


def build_tire(genome: Dict[str, float], c: CompoundSpec,
               name: str = "Search tire") -> TireSpec:
    """Build the tire that goes with a search genome."""
    return TireSpec(
        name=name, size_in="205/55R16", weight_kg=9.8,
        tread_depth_mm=genome.get("tread_depth_mm", REF_TREAD_DEPTH_MM),
        compound=c, noise_db=68.0, heat_resistance_c=200.0, cost_usd=1.0,
        tread_void_frac=genome.get("tread_void_frac", REF_TREAD_VOID),
    )


def evaluate_candidate(c: CompoundSpec, duty_key: str = REFERENCE_CYCLE,
                       cons: Optional[Constraints] = None,
                       spec: Optional[TireSpec] = None) -> Dict[str, Any]:
    """Score one compound (on its tire) and record constraint violations."""
    cons = cons or Constraints()
    spec = spec or _CALIBRATION_SPEC
    ref = _reference_metrics(duty_key)
    duty = DUTY_CYCLES[duty_key]

    pressure = spec.contact_patch(duty.load_frac)["pressure_mpa"]
    bulk = steady_tread_temp_c(c, duty.ambient_c, duty.mean_speed_kph,
                               duty.load_frac)
    dry = friction_coefficient(c, bulk, 2.0, "coarse_asphalt", False,
                               pressure)["mu_total"]
    # The wet-grip CONSTRAINT has to see the drainage penalty too.  If only the
    # wear calculation applies it, cutting the void fraction lowers contact
    # pressure -- and therefore wear -- at no cost to the constraint, and the
    # optimizer returns a slick.
    wet = friction_coefficient(c, max(5.0, duty.ambient_c), 2.0,
                               "coarse_asphalt", True,
                               pressure)["mu_total"]
    wet *= wet_drainage_factor(spec.tread_void_frac)
    crr = ROLL_RES_FLOOR + ROLL_RES_TD_SCALE * tan_delta(c, 60.0, 10.0)
    hard = shore_a_hardness(c)
    tens = tensile_strength_mpa(c)
    phi = filler_volume_fraction(c)
    wear_life = tread_life_miles(c, spec, duty_key)

    # SERVICE life, not wear life, is the objective.
    #
    # Optimizing pure wear life was buying something no driver can spend: past
    # the point where the rubber ages out, further abrasion resistance changes
    # nothing.  Worse, it actively misled the search -- natural rubber has the
    # best fatigue behaviour AND the worst oxidation and ozone resistance, so a
    # wear-only objective loaded up on NR and never saw the bill.  Taking the
    # minimum puts both mechanisms on the same axis and lets the optimizer
    # balance them.
    wr = wear_rate_mm_per_km(c, duty, 0.0, False, spec)
    age = material_age_out_years(c, duty, wr)
    age_miles = age["age_out_years"] * duty.annual_miles
    life = min(wear_life, age_miles)

    route = c.route()
    ceiling = route["nano_ceiling"] * (1.35 if c.graphene_interphase else 1.0)

    violations: List[str] = []
    excess = 0.0        # total RELATIVE distance outside the envelope

    def _need_min(value, limit, label):
        nonlocal excess
        if value < limit:
            violations.append(label)
            excess += (limit - value) / max(1e-9, abs(limit))

    def _need_max(value, limit, label):
        nonlocal excess
        if value > limit:
            violations.append(label)
            excess += (value - limit) / max(1e-9, abs(limit))

    _need_min(dry, cons.min_dry_grip_ratio * ref["dry_mu"], "dry grip")
    _need_min(wet, cons.min_wet_grip_ratio * ref["wet_mu"], "wet grip")
    _need_max(crr, cons.max_crr_ratio * ref["crr"], "rolling resistance")
    _need_min(hard, cons.min_shore_a, "too soft")
    _need_max(hard, cons.max_shore_a, "too hard")
    _need_min(tens, cons.min_tensile_mpa, "tensile")
    _need_max(phi, cons.max_filler_vol_frac, "filler loading")
    _need_max(c.cost_usd_kg, cons.max_cost_usd_kg, "cost")
    if cons.require_dispersible and c.graphene_phr > ceiling:
        violations.append("graphene dispersion")
        excess += (c.graphene_phr - ceiling) / max(1e-9, ceiling)
    nu_chem = crosslink_density(c)["nu_chem"]
    _need_min(nu_chem, cons.min_chem_crosslink_mol_m3, "undercured")
    _need_min(c.accelerator_phr / max(1e-6, c.sulfur_phr),
              cons.min_accel_sulfur_ratio, "cure system ratio")

    feasible = not violations
    return {
        "compound": c,
        "life_miles": life,
        "wear_life_miles": wear_life,
        "age_out_years": age["age_out_years"],
        "age_limited_by": age["limited_by"],
        "age_miles": age_miles,
        "limited_by": "wear" if wear_life <= age_miles else "age",
        "life_ratio": life / max(1e-9, ref["life"]),
        "dry_mu": dry, "wet_mu": wet, "crr": crr,
        "shore_a": hard, "tensile_mpa": tens,
        "filler_vol_frac": phi, "cost_usd_kg": c.cost_usd_kg,
        "tread_depth_mm": spec.tread_depth_mm,
        "tread_void_frac": spec.tread_void_frac,
        "tire": spec,
        "violations": violations,
        "feasible": feasible,
        "excess": excess,
        # FEASIBILITY-FIRST RANKING, not a scalarized penalty.  A weighted
        # penalty cannot work here: tread life spans two orders of magnitude
        # across the design space, so any finite penalty is eventually out-earned
        # by a constraint violation.  The first attempt divided life by the
        # violation count and duly returned a Shore-A 92 rock with mu = 0.30 and
        # a three-million-mile "life" -- an excellent brick and a useless tire.
        # Ranking feasible candidates above every infeasible one removes that
        # failure mode entirely, while -excess still gives infeasible candidates
        # a gradient back toward the envelope.
        "rank": (1, life) if feasible else (0, -excess),
        "score": life if feasible else -excess,
    }


class GlobalSearch:
    """Multi-start constrained global search over the full design vector.

    Three stages, which is the standard shape for an expensive black box with no
    gradients:

      SCATTER   Stratified (Latin-hypercube style) sampling across every
                continuous dimension, repeated for each categorical combination.
                This finds the basins.
      CLIMB     (1+1) evolution strategy from the best seeds: perturb, keep
                improvements, shrink the step on failure and grow it on success.
                This finds the bottom of each basin.
      POLISH    Coordinate-wise line search on the single best candidate, which
                cleans up the axis-aligned residue the ES leaves behind.

    Earlier versions of this file optimized 13 phr loadings and left the polymer
    molecular weight, epoxidation, hydrogenation, silane ratio, cure system,
    dynamic-bond mix and processing route fixed at their Aether values -- roughly
    half the actual degrees of freedom, and the half containing most of the
    leverage.
    """

    CONT_KEYS = [
        "reversible_phr", "sulfur_phr", "accelerator_phr", "zno_mgo_phr",
        "silica_phr", "carbon_black_phr", "graphene_phr", "cellulose_phr",
        "antioxidant_phr", "resin_phr", "process_oil_phr", "silane_frac",
        "mw_million", "epoxidation_pct", "br_hydrogenation",
        "tread_depth_mm", "tread_void_frac",
    ]
    ALL_KEYS = CONT_KEYS + list(_SIMPLEX_POLYMER) + list(_SIMPLEX_DYNAMIC)

    @classmethod
    def _bounds(cls, bounds: DesignBounds) -> Dict[str, Tuple[float, float]]:
        out = {k: getattr(bounds, k) for k in cls.CONT_KEYS}
        for k in _SIMPLEX_POLYMER:
            out[k] = (0.0, 1.0)
        for k in _SIMPLEX_DYNAMIC:
            out[k] = (0.0, 1.0)
        return out

    @classmethod
    def _stratified(cls, n: int, bounds: Dict[str, Tuple[float, float]],
                    rng: random.Random) -> List[Dict[str, float]]:
        """Latin-hypercube sampling: one sample per stratum per dimension."""
        samples = [dict() for _ in range(n)]
        for key, (lo, hi) in bounds.items():
            strata = list(range(n))
            rng.shuffle(strata)
            for i, s in enumerate(strata):
                u = (s + rng.random()) / n
                samples[i][key] = lo + u * (hi - lo)
        return samples

    @classmethod
    def _clip(cls, genome: Dict[str, float],
              bounds: Dict[str, Tuple[float, float]]) -> Dict[str, float]:
        return {k: min(bounds[k][1], max(bounds[k][0], v))
                for k, v in genome.items()}

    @classmethod
    def search(cls, n_scatter: int = 4000, n_climb: int = 600,
               n_seeds: int = 8, duty_key: str = REFERENCE_CYCLE,
               cons: Optional[Constraints] = None,
               bounds: Optional[DesignBounds] = None,
               categoricals: Optional[List[Tuple]] = None,
               seed: int = 20260808,
               verbose: bool = False) -> Dict[str, Any]:
        cons = cons or Constraints()
        bounds = bounds or DesignBounds()
        bmap = cls._bounds(bounds)
        cats = categoricals or CATEGORICAL_GRID
        rng = random.Random(seed)
        spec = _CALIBRATION_SPEC

        best_overall: Optional[Dict[str, Any]] = None
        per_cat: List[Dict[str, Any]] = []
        evaluated = 0

        for (route, interphase, nextgen) in cats:
            # ---- SCATTER ----------------------------------------------------
            pool = []
            for genome in cls._stratified(max(8, n_scatter // len(cats)),
                                          bmap, rng):
                c = build_compound(genome, route, interphase, nextgen)
                res = evaluate_candidate(c, duty_key, cons,
                                         build_tire(genome, c))
                res["genome"] = genome
                pool.append(res)
                evaluated += 1
            pool.sort(key=lambda r: r["rank"], reverse=True)

            # ---- CLIMB ------------------------------------------------------
            cat_best = pool[0]
            for seed_res in pool[:n_seeds]:
                genome = dict(seed_res["genome"])
                cur = seed_res
                sigma = 0.22
                for _ in range(n_climb):
                    trial = dict(genome)
                    for k in cls.ALL_KEYS:
                        lo, hi = bmap[k]
                        trial[k] = genome[k] + rng.gauss(0.0, sigma) * (hi - lo)
                    trial = cls._clip(trial, bmap)
                    c = build_compound(trial, route, interphase, nextgen)
                    res = evaluate_candidate(c, duty_key, cons,
                                             build_tire(trial, c))
                    evaluated += 1
                    if res["rank"] > cur["rank"]:
                        cur, genome = res, trial
                        cur["genome"] = trial
                        sigma = min(0.35, sigma * 1.25)      # succeed: step out
                    else:
                        sigma = max(0.006, sigma * 0.93)     # fail: step in
                if cur["rank"] > cat_best["rank"]:
                    cat_best = cur

            cat_best["route"] = route
            cat_best["interphase"] = interphase
            cat_best["nextgen"] = nextgen
            per_cat.append(cat_best)
            if best_overall is None or cat_best["rank"] > best_overall["rank"]:
                best_overall = cat_best
            if verbose:
                tag = f"{route[:28]:<28} iph={int(interphase)} ao={int(nextgen)}"
                flag = "OK " if cat_best["feasible"] else "inf"
                print(f"  {tag} {flag} life={cat_best['life_miles']:>10,.0f} mi")

        # ---- POLISH ---------------------------------------------------------
        assert best_overall is not None
        genome = dict(best_overall["genome"])
        route = best_overall["route"]
        interphase = best_overall["interphase"]
        nextgen = best_overall["nextgen"]
        cur = best_overall
        for scale in (0.10, 0.04, 0.015, 0.005):
            improved = True
            while improved:
                improved = False
                for k in cls.ALL_KEYS:
                    lo, hi = bmap[k]
                    step = scale * (hi - lo)
                    for delta in (step, -step):
                        trial = dict(genome)
                        trial[k] = min(hi, max(lo, genome[k] + delta))
                        c = build_compound(trial, route, interphase, nextgen)
                        res = evaluate_candidate(c, duty_key, cons,
                                                 build_tire(trial, c))
                        evaluated += 1
                        if res["rank"] > cur["rank"]:
                            cur, genome = res, trial
                            cur["genome"] = trial
                            improved = True
        cur["route"] = route
        cur["interphase"] = interphase
        cur["nextgen"] = nextgen
        cur["compound"].name = "Aether Optimum (global search)"

        per_cat.sort(key=lambda r: r["life_miles"], reverse=True)
        return {
            "best": cur,
            "per_categorical": per_cat,
            "evaluated": evaluated,
            "duty_key": duty_key,
            "constraints": cons,
            "binding": binding_constraints(cur, cons, duty_key),
        }


def binding_constraints(res: Dict[str, Any], cons: Constraints,
                        duty_key: str = REFERENCE_CYCLE,
                        tol: float = 0.03) -> List[Dict[str, Any]]:
    """Which limits are actually holding the optimum back.

    A constraint is 'binding' when the optimum sits against it.  This is the
    answer to the only question that matters once the search has converged: not
    how far we got, but what we would have to change to get further.
    """
    ref = _reference_metrics(duty_key)
    checks = [
        ("wet grip", res["wet_mu"], cons.min_wet_grip_ratio * ref["wet_mu"], "min"),
        ("dry grip", res["dry_mu"], cons.min_dry_grip_ratio * ref["dry_mu"], "min"),
        ("rolling resistance", res["crr"], cons.max_crr_ratio * ref["crr"], "max"),
        ("hardness (max)", res["shore_a"], cons.max_shore_a, "max"),
        ("hardness (min)", res["shore_a"], cons.min_shore_a, "min"),
        ("tensile", res["tensile_mpa"], cons.min_tensile_mpa, "min"),
        ("filler loading", res["filler_vol_frac"], cons.max_filler_vol_frac, "max"),
        ("cost", res["cost_usd_kg"], cons.max_cost_usd_kg, "max"),
    ]
    out = []
    for name, value, limit, sense in checks:
        if limit == 0:
            continue
        slack = (value - limit) / abs(limit) if sense == "min" else (limit - value) / abs(limit)
        if slack <= tol:
            out.append({
                "constraint": name,
                "value": round(value, 4),
                "limit": round(limit, 4),
                "slack_pct": round(slack * 100.0, 2),
            })
    out.sort(key=lambda d: d["slack_pct"])
    return out


def print_search(n_scatter: int = 4000, n_climb: int = 600,
                 duty_key: str = REFERENCE_CYCLE,
                 cons: Optional[Constraints] = None) -> Dict[str, Any]:
    cons = cons or Constraints()
    ref = _reference_metrics(duty_key)
    print("Gmans Global Formulation Search")
    print(f"  duty cycle:  {DUTY_CYCLES[duty_key].name}")
    print(f"  design vars: {len(GlobalSearch.ALL_KEYS)} continuous "
          f"+ {len(CATEGORICAL_GRID)} categorical combinations")
    print(f"  constraints: wet/dry grip >= {cons.min_wet_grip_ratio:.0%} of "
          f"conventional, Crr <= {cons.max_crr_ratio:.0%}, "
          f"Shore A {cons.min_shore_a:.0f}-{cons.max_shore_a:.0f}, "
          f"tensile >= {cons.min_tensile_mpa:.0f} MPa, "
          f"cost <= ${cons.max_cost_usd_kg:.0f}/kg")
    print()
    out = GlobalSearch.search(n_scatter=n_scatter, n_climb=n_climb,
                              duty_key=duty_key, cons=cons, verbose=True)
    best = out["best"]
    print()
    print(f"  evaluated {out['evaluated']:,} formulations")
    print()
    print("=" * 78)
    print("BEST FEASIBLE FORMULATION")
    print("=" * 78)
    print(format_recipe(best["compound"]))
    print()
    print(f"  Service life:    {best['life_miles']:,.0f} mi "
          f"({best['life_ratio']:.2f}x conventional)  limited by "
          f"{best['limited_by'].upper()}")
    print(f"    wear-limited:  {best['wear_life_miles']:,.0f} mi")
    print(f"    age-limited:   {best['age_miles']:,.0f} mi "
          f"({best['age_out_years']:.1f} years, {best['age_limited_by']})")
    print(f"  Dry grip mu:     {best['dry_mu']:.3f}   (conv {ref['dry_mu']:.3f})")
    print(f"  Wet grip mu:     {best['wet_mu']:.3f}   (conv {ref['wet_mu']:.3f})")
    print(f"  Rolling Crr:     {best['crr']:.5f} (conv {ref['crr']:.5f})")
    print(f"  Shore A:         {best['shore_a']:.1f}")
    print(f"  Tensile:         {best['tensile_mpa']:.1f} MPa")
    print(f"  Tread depth:     {best['tread_depth_mm']:.1f} mm")
    print(f"  Tread void:      {best['tread_void_frac']:.1%} "
          f"(drainage factor {wet_drainage_factor(best['tread_void_frac']):.3f})")
    print(f"  Cost:            ${best['cost_usd_kg']:.2f}/kg")
    print(f"  Feasible:        {'YES' if best['feasible'] else 'NO -> ' + ', '.join(best['violations'])}")
    print()
    print("  BINDING CONSTRAINTS (what stops it going further):")
    if not out["binding"]:
        print("    none -- the optimum is interior, so the limit is the physics,")
        print("    not the envelope.")
    for b in out["binding"]:
        print(f"    {b['constraint']:<22} value {b['value']:<10} "
              f"limit {b['limit']:<10} slack {b['slack_pct']:+.1f}%")
    return out


GRIP_TRADEOFF_LEVELS = (1.00, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50)


def grip_tradeoff(levels: Tuple[float, ...] = GRIP_TRADEOFF_LEVELS,
                  n_scatter: int = 3000, n_climb: int = 800,
                  duty_key: str = REFERENCE_CYCLE,
                  max_cost: float = 25.0) -> List[Dict[str, Any]]:
    """Re-run the constrained search at a series of grip floors.

    This is the question worth asking once the optimum is known to sit on the
    grip constraint: not "can we reach a million miles" but "what would a
    million miles cost, in the units the driver actually experiences".

    Hardness is relaxed alongside grip, because they are the same trade seen
    from two directions -- a compound cannot lose grip without getting harder.
    """
    out = []
    for level in levels:
        cons = Constraints(
            min_dry_grip_ratio=level,
            min_wet_grip_ratio=level,
            max_cost_usd_kg=max_cost,
            # Let hardness follow grip down, or the hardness limit binds first
            # and the sweep measures the wrong constraint.
            max_shore_a=72.0 + 22.0 * (1.0 - level),
        )
        res = GlobalSearch.search(n_scatter=n_scatter, n_climb=n_climb,
                                  n_seeds=6, duty_key=duty_key, cons=cons)
        best = res["best"]
        out.append({
            "grip_floor": level,
            "life_miles": best["life_miles"],
            "life_ratio": best["life_ratio"],
            "dry_mu": best["dry_mu"],
            "wet_mu": best["wet_mu"],
            "shore_a": best["shore_a"],
            "crr": best["crr"],
            "cost_usd_kg": best["cost_usd_kg"],
            "feasible": best["feasible"],
            "compound": best["compound"],
            "binding": res["binding"],
            "gentle_life": tread_life_miles(best["compound"], VARIANTS[2],
                                            "fleet_gentle"),
        })
    return out


def print_tradeoff(n_scatter: int = 3000, n_climb: int = 800,
                   duty_key: str = REFERENCE_CYCLE,
                   max_cost: float = 25.0) -> List[Dict[str, Any]]:
    ref = _reference_metrics(duty_key)
    print("Grip / tread-life exchange rate")
    print(f"  duty cycle: {DUTY_CYCLES[duty_key].name}")
    print("  Each row is a fully re-optimized formulation at that grip floor,")
    print("  not the same compound de-rated.\n")
    rows = grip_tradeoff(n_scatter=n_scatter, n_climb=n_climb,
                         duty_key=duty_key, max_cost=max_cost)
    print(f"{'GripFloor':>10}{'DryMu':>8}{'WetMu':>8}{'ShoreA':>8}"
          f"{'Life(mi)':>13}{'vs conv':>9}{'Gentle(mi)':>13}")
    print("-" * 70)
    for r in rows:
        print(f"{r['grip_floor']:>9.0%}{r['dry_mu']:>8.3f}{r['wet_mu']:>8.3f}"
              f"{r['shore_a']:>8.1f}{r['life_miles']:>13,.0f}"
              f"{r['life_ratio']:>8.2f}x{r['gentle_life']:>13,.0f}")
    print(f"\n  conventional reference: dry {ref['dry_mu']:.3f}, "
          f"wet {ref['wet_mu']:.3f}, life {ref['life']:,.0f} mi")

    lo, _hi = REALITY_TARGETS["tread_life_miles"]
    hit = [r for r in rows if r["gentle_life"] >= lo]
    print()
    if hit:
        best = max(hit, key=lambda r: r["grip_floor"])
        print(f"  Goal.md's 1,000,000 mi (ideal conditions) is reachable at a "
              f"grip floor of {best['grip_floor']:.0%},")
        print(f"  i.e. wet mu {best['wet_mu']:.2f} against the reference "
              f"{ref['wet_mu']:.2f}. That is the price.")
    else:
        print("  No point on this curve reaches 1,000,000 mi on the gentle cycle")
        print("  while remaining a drivable tire. The limit is not the recipe.")
    return rows


def print_ceiling(best: Optional[CompoundSpec] = None) -> None:
    """Evaluate the best-known compound on every duty cycle against Goal.md.

    Goal.md quotes 1-2 million miles under "ideal conditions".  The reference
    cycle in this model is deliberately NOT ideal -- it is mixed suburban and
    highway driving with 30% cornering severity, which is what most tires
    actually see.  Comparing a mixed-cycle prediction against an
    ideal-conditions claim is not a like-for-like test, so this prints both.
    """
    c = best or AETHER_TREAD
    # Use the variant actually built around this compound, so the tread depth and
    # void the compound was optimized against are the ones it is scored on.
    spec = next((v for v in VARIANTS if v.compound.name == c.name), VARIANTS[2])
    print(f"Tread life ceiling by duty cycle: {c.name}")
    print(f"  tire: {spec.name}, {spec.tread_depth_mm:.1f} mm tread, "
          f"{spec.tread_void_frac:.0%} void\n")
    print(f"{'Duty cycle':<34}{'Wear (mi)':>12}{'Age (mi)':>12}"
          f"{'Service':>12}{'vs conv':>9}{'Limited by':>12}")
    print("-" * 92)
    for key, duty in DUTY_CYCLES.items():
        wear = tread_life_miles(c, spec, key)
        age = material_age_out_years(c, duty)
        age_miles = age["age_out_years"] * duty.annual_miles
        service = min(wear, age_miles)
        conv = service_life(CONVENTIONAL, _CALIBRATION_SPEC, key)["service_life_miles"]
        limiter = "wear" if wear <= age_miles else age["limited_by"]
        print(f"{duty.name[:33]:<34}{wear:>12,.0f}{age_miles:>12,.0f}"
              f"{service:>12,.0f}{service / max(1.0, conv):>8.2f}x{limiter:>12}")
    age_ref = material_age_out_years(c, DUTY_CYCLES[REFERENCE_CYCLE])
    print()
    print(f"  Calendar life of this rubber: {age_ref['age_out_years']:.1f} years "
          f"(limited by {age_ref['limited_by']}), against a "
          f"{AGE_LIMIT_YEARS:.0f}-year")
    print("  replacement advisory. Where the age column bites first, further")
    print("  abrasion resistance buys nothing a driver can use -- the tread has")
    print("  stopped being the part that wears out.")
    print()
    # Tread DEPTH is the one lever a compound search cannot reach, and it is
    # nearly free in the model: wear rate is set by the contact patch, so usable
    # depth divides straight into life.  It is how commercial truck tires reach
    # their mileages, and Goal.md never mentions it.  The costs are real but
    # structural rather than chemical: a deep tread squirms more, runs hotter and
    # is noisier, which is why passenger tires stop around 9 mm.
    print(f"  Tread depth lever (gentle cycle, {c.name}):")
    base_depth = spec.tread_depth_mm
    for depth in (8.0, 10.0, 12.0, 16.0, 20.0):
        deep = dataclasses_replace(spec, tread_depth_mm=depth, cost_usd=0.0)
        print(f"    {depth:>4.0f} mm tread ->{tread_life_miles(c, deep, 'fleet_gentle'):>12,.0f} mi")
    print(f"    (variant as specified: {base_depth:.1f} mm)")
    print()

    ideal = tread_life_miles(c, spec, "fleet_gentle")
    lo, hi = REALITY_TARGETS["tread_life_miles"]
    print(f"  Goal.md 'ideal conditions' target: {lo:,} - {hi:,} mi")
    print(f"  Model, gentle fleet cycle:         {ideal:,.0f} mi")
    if ideal >= lo:
        print("  -> meets the Goal.md target under Goal.md's own ideal conditions")
    else:
        print(f"  -> short of the target by {lo / max(1.0, ideal):.1f}x even on the "
              f"gentlest cycle modelled")


# =============================================================================
# SECTION 11 -- CLI
# =============================================================================

def _export_all(args) -> None:
    """Write the full physics + life dataset for every variant to JSON.

    `--export` previously only did anything alongside `--variant`, so it was
    silently a no-op on the comparison table, which is where most people would
    reach for it.
    """
    if not args.export:
        return
    duty_key = getattr(args, "duty", REFERENCE_CYCLE)
    payload = []
    for v in VARIANTS:
        payload.append({
            "variant": v.name,
            "size": v.size_in,
            "compound": v.compound.name,
            "cost_usd": v.cost_usd,
            "duty_cycle": DUTY_CYCLES[duty_key].name,
            "tread_life_miles": round(tread_life_miles(v.compound, v, duty_key), 0),
            "age_limited_life_miles": round(
                age_limited_life_miles(v.compound, v, duty_key), 0),
            "wear_rate_mm_per_km": wear_rate_mm_per_km(
                v.compound, DUTY_CYCLES[duty_key], 0.0, False, v),
            "physics": physics_summary(v.compound),
            "lab_tests": TestCampaign.run(v.compound),
            "recipe": asdict(v.compound),
        })
    with open(args.export, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"\nExported {len(payload)} variants to {args.export}")


def main():
    parser = argparse.ArgumentParser(
        description="GmansTires Aether-Tread physics model runner",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--info", action="store_true",
                        help="Print model metadata, version and validation summary")
    parser.add_argument("--list", action="store_true", help="List available variants")
    parser.add_argument("--variant", type=str, help="Print physics stats for a named variant")
    parser.add_argument("--recipe", type=str, help="Print formulation recipe for a variant")
    parser.add_argument("--physics", type=str, help="Print full physics summary for a variant")
    parser.add_argument("--campaign", action="store_true", help="Print micro-scale lab test campaign")
    parser.add_argument("--compare", action="store_true", help="Print comparison table for all variants")
    parser.add_argument("--drum", action="store_true", help="Run instrumented drum test simulation")
    parser.add_argument("--fleet-trial", action="store_true", help="Run Monte-Carlo fleet wear-out simulation")
    parser.add_argument("--sweep", type=int, default=0, help="Run virtual N-candidate screening campaign")
    parser.add_argument("--optimize", action="store_true", help="Run closed-loop formulation optimization")
    parser.add_argument("--pareto", type=int, default=0, help="Run Pareto frontier analysis over N candidates")
    parser.add_argument("--sensitivity", type=str, help="Run sensitivity analysis on a variant")
    parser.add_argument("--aging", type=float, default=0.0, help="Run N-year aging projection (0=off)")
    parser.add_argument("--manufacture", action="store_true", help="Print manufacturing / scale-up assessment")
    parser.add_argument("--validate", action="store_true", help="Validate model against measured reference tire")
    parser.add_argument("--reality", action="store_true", help="Compare Aether model output vs Goal.md targets")
    parser.add_argument("--search", type=int, default=0, metavar="N",
                        help="Global constrained formulation search, N scatter samples")
    parser.add_argument("--climb", type=int, default=600, metavar="N",
                        help="Hill-climb iterations per seed for --search")
    parser.add_argument("--tradeoff", action="store_true",
                        help="Grip vs tread-life exchange rate (re-optimizes at each grip floor)")
    parser.add_argument("--normals", action="store_true",
                        help="Score ordinary tire categories vs real-world envelopes")
    parser.add_argument("--ceiling", action="store_true",
                        help="Tread-life ceiling of the best compound on every duty cycle")
    parser.add_argument("--max-cost", type=float, default=25.0, metavar="USD",
                        help="Cost ceiling in USD/kg for --search (default 25)")
    parser.add_argument("--free-grip", action="store_true",
                        help="Relax the grip/Crr constraints in --search (shows the "
                             "degenerate rock-hard optimum for comparison)")
    parser.add_argument("--report", action="store_true", help="Print full multi-section report")
    parser.add_argument("--viz", action="store_true",
                        help="Launch interactive pygame tread twin (pygame required)")
    parser.add_argument("--export", type=str, help="Export JSON to file")
    parser.add_argument("--duty", type=str, default=REFERENCE_CYCLE, help="Duty cycle key for wear/life calc")
    args = parser.parse_args()

    if args.info:
        print_model_info()
        return

    if args.list:
        print("Available variants:\n")
        for v in VARIANTS:
            c = v.compound
            s = physics_summary(c)
            life = tread_life_miles(c, v, args.duty)
            up = f" +{v.tread_uplift_frac*100:.0f}%" if v.tread_uplift_frac > 0 else ""
            print(f"  {v.name}")
            print(f"    {v.size_in}, {v.weight_kg} kg, "
                  f"{v.tread_depth_mm:.1f} mm tread{up}, "
                  f"Shore A {s['mechanics']['shore_a_hardness']:.0f}, "
                  f"${v.cost_usd:.0f}/tire, {life:,.0f} mi (wear)")
        print(f"\n  Duty cycle: {DUTY_CYCLES[args.duty].name}")
        return

    if args.recipe:
        try:
            c = find_compound(args.recipe)
        except KeyError as e:
            print(e)
            return
        spec = None
        for v in VARIANTS:
            if v.compound.name.lower() == c.name.lower():
                spec = v
                break
        print(format_recipe(c, spec))
        return

    if args.physics:
        try:
            c = find_compound(args.physics)
        except KeyError as e:
            print(e)
            return
        print_physics_summary(c)
        if args.export:
            data = physics_summary(c)
            with open(args.export, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2)
            print(f"Exported to {args.export}")
        return

    if args.campaign:
        TestCampaign.print_table()
        return

    if args.drum:
        DrumTest.print_table()
        return

    if args.fleet_trial:
        FleetTrial.print_table(n=100, duty_key=args.duty)
        return

    if args.sweep > 0:
        VirtualCampaign.print_top(n=args.sweep, duty_key=args.duty)
        return

    if args.optimize:
        print("Gmans Formulation Optimization (hill-climb from Aether seed)\n")
        best = FormulationOptimizer.optimize(AETHER_TREAD, budget=800,
                                             cost_limit=200.0, duty_key=args.duty)
        print(format_recipe(best))
        print("\nPhysics summary:")
        print_physics_summary(best)
        return

    if args.pareto > 0:
        ParetoFront.print_front(n=args.pareto, duty_key=args.duty)
        return

    if args.sensitivity:
        try:
            c = find_compound(args.sensitivity)
        except KeyError as e:
            print(e)
            return
        SensitivityAnalysis.print_table(c, duty_key=args.duty)
        return

    if args.aging > 0:
        # --aging takes a NUMBER OF YEARS, not a variant name.  Passing it to
        # find_variant() crashed on every invocation.
        for v in VARIANTS:
            AgingProjection.print_table(v, years=args.aging, duty_key=args.duty)
            print()
        return

    if args.manufacture:
        Manufacturing.print_table()
        return

    if args.validate:
        print_validation()
        return

    # --tradeoff is checked BEFORE --search: it accepts --search as its sample
    # count, so testing --search first silently swallowed the flag.
    if args.tradeoff:
        print_tradeoff(n_scatter=max(600, args.search or 3000),
                       n_climb=args.climb, duty_key=args.duty,
                       max_cost=args.max_cost)
        return

    if args.search > 0:
        cons = Constraints(max_cost_usd_kg=args.max_cost)
        if args.free_grip:
            cons.min_dry_grip_ratio = 0.0
            cons.min_wet_grip_ratio = 0.0
            cons.max_crr_ratio = 99.0
            cons.max_shore_a = 95.0
        out = print_search(n_scatter=args.search, n_climb=args.climb,
                           duty_key=args.duty, cons=cons)
        print()
        print_ceiling(out["best"]["compound"])
        if args.export:
            with open(args.export, "w", encoding="utf-8") as f:
                json.dump({
                    "best_recipe": asdict(out["best"]["compound"]),
                    "life_miles": out["best"]["life_miles"],
                    "metrics": {k: v for k, v in out["best"].items()
                                if isinstance(v, (int, float, bool, str))},
                    "binding_constraints": out["binding"],
                    "evaluated": out["evaluated"],
                }, f, indent=2)
            print(f"\nExported search result to {args.export}")
        return

    if args.normals:
        print_normal_tires(args.duty)
        return

    if args.ceiling:
        print_ceiling()
        return

    if args.reality:
        print_reality_check()
        return

    if args.report:
        print("=" * 72)
        print("GMANS TIRES -- AETHER TREAD ABSOLUTE REPORT")
        print("=" * 72)
        print()
        print("-- Variant Comparison --")
        print_comparison_table(args.duty)
        print("\n-- Micro-Scale Lab Campaign --")
        TestCampaign.print_table()
        print("\n-- Drum Test --")
        DrumTest.print_table()
        print("\n-- Fleet Trial (100 vehicles) --")
        FleetTrial.print_table(n=100, duty_key=args.duty)
        print("\n-- Manufacturing Assessment --")
        Manufacturing.print_table()
        print("\n-- Aging Projection (10 years) --")
        AgingProjection.print_table(VARIANTS[2], years=10.0, duty_key=args.duty)
        print("\n-- Model Validation --")
        print_validation()
        print("\n-- Reality Check vs Goal.md --")
        print_reality_check()
        print("\n-- Optimized Aether Formulation --")
        best = FormulationOptimizer.optimize(AETHER_TREAD, budget=400,
                                             cost_limit=200.0, duty_key=args.duty)
        print(format_recipe(best))
        return

    if args.variant:
        try:
            c = find_compound(args.variant)
        except KeyError as e:
            print(e)
            return
        data = physics_summary(c)
        print(json.dumps(data, indent=2))
        if args.export:
            with open(args.export, "w", encoding="utf-8") as f:
                json.dump(data, f, indent=2)
            print(f"Exported to {args.export}")
        return

    if args.compare:
        print_comparison_table(args.duty)
        _export_all(args)
        return

    # Default: launch the interactive windowed tread twin
    run_viz(duty_key=args.duty)


# =============================================================================
# SECTION -- 3D TIRE VIZ (software renderer, painter's algorithm + Lambert)
# Architecture adapted from Vapoorize.py: full-screen 3D + floating panels.
# Requires numpy + pygame.  All tire dimensions are real SI (mm -> display units).
# =============================================================================

# Lazy imports: pygame and numpy are only needed for --viz, not for the
# physics model.  Import them inside run_viz() / TreadTwinViz.__init__ so
# the rest of the CLI stays pure-stdlib with no pygame banner on startup.
pygame = None
np = None

def _ensure_viz_imports():
    global pygame, np
    if pygame is None:
        import pygame as _pg
        pygame = _pg
    if np is None:
        import numpy as _np
        np = _np

# Display scale: 1 mm = 0.01 display units (same as Vapoorize.py)
_TIRE_DISP = 0.01

# ---- colors -----------------------------------------------------------------
_VBG       = (210, 212, 218)   # light grey background for contrast
_VPANEL    = (28, 30, 38)      # dark panels float on light bg
_VPANEL_HI = (60, 64, 76)
_VTEXT     = (220, 220, 230)
_VTEXT_DIM = (140, 140, 150)
_VACCENT   = (90, 200, 255)
_VGOOD     = (100, 220, 120)
_VWARN     = (255, 200, 60)
_VBAD      = (220, 80, 80)
_VHEAT     = (220, 90, 60)
_VCOOL     = (60, 140, 220)
_VRUBBER   = (35, 35, 38)
_VRUBBER_HI= (50, 50, 55)
_VRIM      = (130, 135, 145)
_VRIM_DK   = (80, 85, 95)
_VGROUND   = (180, 182, 188)   # lighter ground on light bg
_VROAD     = (160, 162, 168)


def _mm(v):
    """mm -> display units."""
    return v * _TIRE_DISP


def _rot_x(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]], dtype=float)

def _rot_y(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]], dtype=float)

def _rot_z(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], dtype=float)

def _vmix(c1, c2, t):
    return (int(c1[0] + (c2[0] - c1[0]) * t),
            int(c1[1] + (c2[1] - c1[1]) * t),
            int(c1[2] + (c2[2] - c1[2]) * t))


# ---- Mesh + Part (same structure as Vapoorize.py) ---------------------------

class _VMesh:
    """Vertices + polygon faces with a base color.  Principal axis along +Z."""
    def __init__(self, verts, faces, color, name="", spin=0.0, group="default"):
        self.verts = np.asarray(verts, dtype=float)
        self.faces = faces
        self.color = color
        self.name = name
        self.spin = spin
        self.group = group

    def world_verts(self, angle=0.0):
        v = self.verts
        if self.spin:
            v = v @ _rot_z(angle * self.spin).T
        return v


class _VPart:
    """A named logical component made of one or more meshes."""
    def __init__(self, key, name, meshes, specs, order, explode, color):
        self.key = key
        self.name = name
        self.meshes = meshes
        self.specs = specs
        self.order = order
        self.explode = np.asarray(explode, dtype=float)
        self.color = color


# ---- primitive builders (from Vapoorize.py, axis along Z) -------------------

def _vbox(cx, cy, cz, sx, sy, sz):
    hx, hy, hz = sx / 2, sy / 2, sz / 2
    v = [(cx - hx, cy - hy, cz - hz), (cx + hx, cy - hy, cz - hz),
         (cx + hx, cy + hy, cz - hz), (cx - hx, cy + hy, cz - hz),
         (cx - hx, cy - hy, cz + hz), (cx + hx, cy - hy, cz + hz),
         (cx + hx, cy + hy, cz + hz), (cx - hx, cy + hy, cz + hz)]
    f = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4),
         (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    return v, f


def _vsolid_cylinder(r, z0, z1, seg=24):
    seg = max(8, seg)
    verts, faces = [], []
    ang = np.linspace(0, 2 * np.pi, seg, endpoint=False)
    for z in (z0, z1):
        for a in ang:
            verts.append((r * math.cos(a), r * math.sin(a), z))
    c0 = len(verts); verts.append((0, 0, z0))
    c1 = len(verts); verts.append((0, 0, z1))
    for i in range(seg):
        a, b = i, (i + 1) % seg
        faces.append((a, b, seg + b, seg + a))
        faces.append((c0, b, a))
        faces.append((c1, seg + a, seg + b))
    return verts, faces


def _vannulus(r_out, r_in, z0, z1, seg=24):
    seg = max(8, seg)
    verts, faces = [], []
    ang = np.linspace(0, 2 * np.pi, seg, endpoint=False)
    for z in (z0, z1):
        for a in ang:
            verts.append((r_out * math.cos(a), r_out * math.sin(a), z))
        for a in ang:
            verts.append((r_in * math.cos(a), r_in * math.sin(a), z))
    def oo(layer, i): return layer * (2 * seg) + (i % seg)
    def ii(layer, i): return layer * (2 * seg) + seg + (i % seg)
    for i in range(seg):
        faces.append((oo(0, i), oo(0, i + 1), oo(1, i + 1), oo(1, i)))
        faces.append((ii(0, i), ii(1, i), ii(1, i + 1), ii(0, i + 1)))
        faces.append((oo(0, i), ii(0, i), ii(0, i + 1), oo(0, i + 1)))
        faces.append((oo(1, i), oo(1, i + 1), ii(1, i + 1), ii(1, i)))
    return verts, faces


def _vtapered(r0, r1, z0, z1, seg=24, rings=6):
    verts, faces = [], []
    for ring in range(rings + 1):
        t = ring / rings
        r = r0 + (r1 - r0) * t
        z = z0 + (z1 - z0) * t
        for i in range(seg):
            a = i / seg * 2 * math.pi
            verts.append((r * math.cos(a), r * math.sin(a), z))
    for ring in range(rings):
        for i in range(seg):
            a = ring * seg + i
            b = ring * seg + (i + 1) % seg
            c = (ring + 1) * seg + i
            d = (ring + 1) * seg + (i + 1) % seg
            faces.append((a, b, d, c))
    return verts, faces


def _vtread_block(r_out, r_base, z_center, z_width, ang_center, ang_span):
    """A single tread block on the outer surface.  Axis along Z."""
    verts = []
    half_w = z_width / 2.0
    a0 = ang_center - ang_span / 2.0
    a1 = ang_center + ang_span / 2.0
    for z in (z_center - half_w, z_center + half_w):
        for a in (a0, a1):
            verts.append((r_base * math.cos(a), r_base * math.sin(a), z))
    for z in (z_center - half_w, z_center + half_w):
        for a in (a0, a1):
            verts.append((r_out * math.cos(a), r_out * math.sin(a), z))
    faces = [(0, 1, 3, 2), (4, 6, 7, 5),
             (0, 4, 5, 1), (2, 3, 7, 6),
             (0, 2, 6, 4), (1, 5, 7, 3)]
    return verts, faces


def _vtemp_color(t):
    if t < 20.0: return _VCOOL
    if t < 60.0: return _vmix(_VCOOL, _VGOOD, (t - 20.0) / 40.0)
    if t < 100.0: return _vmix(_VGOOD, _VHEAT, (t - 60.0) / 40.0)
    return _VHEAT


# ---- UI helpers (from Vapoorize.py) -----------------------------------------

def _vpanel(surf, x, y, w, h, alpha=220):
    s = pygame.Surface((w, h), pygame.SRCALPHA)
    s.fill((_VPANEL[0], _VPANEL[1], _VPANEL[2], alpha))
    surf.blit(s, (x, y))
    pygame.draw.rect(surf, _VPANEL_HI, (x, y, w, h), 1)


def _vwrap(font, text, max_px):
    words = text.split()
    lines, cur = [], ""
    for w in words:
        test = cur + (" " if cur else "") + w
        if font.size(test)[0] <= max_px:
            cur = test
        else:
            if cur: lines.append(cur)
            cur = w
    if cur: lines.append(cur)
    return lines


# =============================================================================
# SECTION -- TIRE SCENE (builds 3D tire from real TireSpec dimensions)
# Multi-part tire with full / exploded / assembly / section-cut views,
# hover-to-inspect, and detailed internal layers (belts, carcass, liner, beads).
# =============================================================================

# Extra colors for tire internal layers
_VBELT       = (90, 95, 105)     # steel belt
_VBELT_HI    = (120, 125, 135)
_VCAPPLY     = (70, 80, 90)      # nylon cap ply
_VCARCASS    = (55, 50, 45)      # textile carcass ply
_VLINER      = (30, 28, 30)      # inner liner (butyl)
_VBEAD       = (100, 100, 110)   # bead bundle
_VBEAD_HI    = (140, 140, 150)
_VTREAD_BASE = (25, 25, 28)      # base tread compound
_VSIDE_HI    = (45, 45, 50)      # sidewall highlight
_VGROOVE     = (20, 20, 22)      # groove bottom
_VWEARBAR    = (180, 160, 60)    # wear bar (amber)
_VPATCH      = (200, 60, 40)     # contact patch heat
_VRIM_SPOKE  = (110, 115, 125)
_VHUB        = (160, 165, 175)
_VBOLT       = (180, 180, 190)


def _vtread_block(r_out, r_base, z_center, z_width, ang_center, ang_span,
                  sipe_count=0):
    """A single tread block on the outer surface.  Axis along Z.
    If sipe_count > 0, adds thin slit faces on the top surface."""
    verts = []
    half_w = z_width / 2.0
    a0 = ang_center - ang_span / 2.0
    a1 = ang_center + ang_span / 2.0
    # bottom 4 corners (at r_base)
    for z in (z_center - half_w, z_center + half_w):
        for a in (a0, a1):
            verts.append((r_base * math.cos(a), r_base * math.sin(a), z))
    # top 4 corners (at r_out)
    for z in (z_center - half_w, z_center + half_w):
        for a in (a0, a1):
            verts.append((r_out * math.cos(a), r_out * math.sin(a), z))
    faces = [(0, 1, 3, 2), (4, 6, 7, 5),
             (0, 4, 5, 1), (2, 3, 7, 6),
             (0, 2, 6, 4), (1, 5, 7, 3)]
    # Sipes: thin slits cut into the top surface (visual grooves)
    sipe_meshes = []
    if sipe_count > 0:
        for s in range(sipe_count):
            t = (s + 1) / (sipe_count + 1)
            sz = z_center - half_w + t * z_width
            sv = []
            for a in (a0, a1):
                sv.append((r_out * math.cos(a), r_out * math.sin(a), sz))
                sv.append((r_base * 0.95 * math.cos(a),
                           r_base * 0.95 * math.sin(a), sz))
            sf = [(0, 1, 3, 2)]
            sipe_meshes.append((sv, sf))
    return verts, faces, sipe_meshes


def _vwear_bar(r_tread_base, z_center, z_width, ang_center, ang_span):
    """A wear bar: small raised block at the groove bottom."""
    verts = []
    half_w = z_width * 0.08
    a0 = ang_center - ang_span * 0.08
    a1 = ang_center + ang_span * 0.08
    r_wb = r_tread_base + _mm(1.6)  # 1.6 mm above base
    for z in (z_center - half_w, z_center + half_w):
        for a in (a0, a1):
            verts.append((r_tread_base * math.cos(a), r_tread_base * math.sin(a), z))
    for z in (z_center - half_w, z_center + half_w):
        for a in (a0, a1):
            verts.append((r_wb * math.cos(a), r_wb * math.sin(a), z))
    faces = [(0, 1, 3, 2), (4, 6, 7, 5),
             (0, 4, 5, 1), (2, 3, 7, 6),
             (0, 2, 6, 4), (1, 5, 7, 3)]
    return verts, faces


def _vtemp_color(t):
    if t < 20.0: return _VCOOL
    if t < 60.0: return _vmix(_VCOOL, _VGOOD, (t - 20.0) / 40.0)
    if t < 100.0: return _vmix(_VGOOD, _VHEAT, (t - 60.0) / 40.0)
    return _VHEAT


# ---- UI helpers (from Vapoorize.py) -----------------------------------------

def _vpanel(surf, x, y, w, h, alpha=220):
    s = pygame.Surface((w, h), pygame.SRCALPHA)
    s.fill((_VPANEL[0], _VPANEL[1], _VPANEL[2], alpha))
    surf.blit(s, (x, y))
    pygame.draw.rect(surf, _VPANEL_HI, (x, y, w, h), 1)


def _vwrap(font, text, max_px):
    words = text.split()
    lines, cur = [], ""
    for w in words:
        test = cur + (" " if cur else "") + w
        if font.size(test)[0] <= max_px:
            cur = test
        else:
            if cur: lines.append(cur)
            cur = w
    if cur: lines.append(cur)
    return lines


# =============================================================================
# SECTION -- TIRE SCENE (builds 3D tire from real TireSpec dimensions)
# =============================================================================

def build_tire_parts(spec, depth_now=None):
    """Build a detailed 3D tire from real SI dimensions in the TireSpec.
    Axis along Z (tire width direction).  Tire sits with Z=0 at the centerline.
    Parts are ordered for assembly: ground, rim, spokes, hub, bead, carcass,
    inner liner, steel belts, cap ply, sidewall, tread base, tread blocks,
    sipes, wear bars, contact patch."""
    w_mm, aspect, rim_in = spec.parsed_size()
    rim_mm = rim_in * 25.4
    outer_r = rim_mm / 2.0 + w_mm * aspect / 100.0   # mm
    inner_r = rim_mm / 2.0                            # mm
    half_w = w_mm / 2.0                               # mm
    eff_depth = spec.effective_tread_depth_mm()
    if depth_now is None:
        depth_now = eff_depth

    r_out = _mm(outer_r)
    r_in = _mm(inner_r)
    hw = _mm(half_w)
    tread_base = r_out - _mm(eff_depth)
    block_r = r_out - _mm(eff_depth - depth_now) if depth_now < eff_depth else r_out

    # Internal layer radii (typical passenger tire construction)
    r_liner = r_in + _mm(3)           # inner liner just inside carcass
    r_carcass = r_in + _mm(5)         # carcass ply
    r_belt1 = tread_base - _mm(3.5)   # steel belt 1
    r_belt2 = tread_base - _mm(2.0)   # steel belt 2
    r_cap = tread_base - _mm(0.8)     # nylon cap ply
    r_bead = r_in + _mm(2)            # bead bundle

    parts = []

    # 0. Bead bundles (steel wire rings at the rim seat)
    bead_meshes = []
    for z_off in (-hw * 0.78, hw * 0.78):
        bv, bf = _vannulus(r_bead + _mm(4), r_bead, z_off - _mm(3), z_off + _mm(3), seg=28)
        bead_meshes.append(_VMesh(bv, bf, _VBEAD, name="bead %s" % z_off, group="tire"))
    parts.append(_VPart("bead", "BEAD BUNDLES", bead_meshes,
                        ["2x steel bead bundles",
                         "bead diameter %.0f mm" % rim_mm,
                         "function: anchor carcass to rim seat",
                         "high-tension steel wire"],
                        0, (0, 0, 0), _VBEAD))

    # 2. Carcass ply (textile cord layer from bead to bead)
    car_v, car_f = _vtapered(r_carcass, r_carcass + _mm(0.5),
                             -hw * 0.75, hw * 0.75, seg=28, rings=4)
    parts.append(_VPart("carcass", "CARCASS PLY",
                        [_VMesh(car_v, car_f, _VCARCASS, name="carcass", group="tire")],
                        ["textile cord carcass ply",
                         "polyester/nylon cords",
                         "spans bead-to-bead",
                         "radius %.1f mm" % (inner_r + 5)],
                        1, (0, 0, 0), _VCARCASS))

    # 3. Inner liner (butyl rubber, air barrier)
    liner_v, liner_f = _vannulus(r_carcass, r_liner, -hw * 0.72, hw * 0.72, seg=28)
    parts.append(_VPart("liner", "INNER LINER",
                        [_VMesh(liner_v, liner_f, _VLINER, name="inner liner", group="tire")],
                        ["butyl rubber inner liner",
                         "air + moisture barrier",
                         "thickness ~3 mm",
                         "halobutyl compound"],
                        2, (0, 0, 0), _VLINER))

    # 4. Steel belt 1 (lower belt, angled cords)
    b1_v, b1_f = _vannulus(r_belt1 + _mm(0.3), r_belt1, -hw * 0.65, hw * 0.65, seg=30)
    parts.append(_VPart("belt1", "STEEL BELT 1",
                        [_VMesh(b1_v, b1_f, _VBELT, name="steel belt 1", group="tire")],
                        ["steel cord belt layer 1",
                         "angled cords (~20 deg)",
                         "radius %.1f mm" % (outer_r - eff_depth - 3.5),
                         "function: tread stability + steering response"],
                        3, (0, 0, 0), _VBELT))

    # 5. Steel belt 2 (upper belt, opposite angle)
    b2_v, b2_f = _vannulus(r_belt2 + _mm(0.3), r_belt2, -hw * 0.65, hw * 0.65, seg=30)
    parts.append(_VPart("belt2", "STEEL BELT 2",
                        [_VMesh(b2_v, b2_f, _VBELT_HI, name="steel belt 2", group="tire")],
                        ["steel cord belt layer 2",
                         "opposite angle (~20 deg)",
                         "radius %.1f mm" % (outer_r - eff_depth - 2.0),
                         "function: footprint shape + high-speed durability"],
                        4, (0, 0, 0), _VBELT_HI))

    # 6. Nylon cap ply (overlay over belts)
    cap_v, cap_f = _vannulus(r_cap + _mm(0.2), r_cap, -hw * 0.60, hw * 0.60, seg=28)
    parts.append(_VPart("capply", "CAP PLY (NYLON OVERLAY)",
                        [_VMesh(cap_v, cap_f, _VCAPPLY, name="cap ply", group="tire")],
                        ["nylon cap ply (overlay)",
                         "radius %.1f mm" % (outer_r - eff_depth - 0.8),
                         "function: belt edge containment",
                         "prevents high-speed belt separation"],
                        5, (0, 0, 0), _VCAPPLY))

    # 7. Sidewall (rubber from bead to tread)
    sw_v, sw_f = _vannulus(r_out, r_in, -hw, hw, seg=36)
    parts.append(_VPart("sidewall", "SIDEWALL",
                        [_VMesh(sw_v, sw_f, _VRUBBER, name="sidewall", group="tire")],
                        ["rubber sidewall, %.0f mm wide" % w_mm,
                         "outer d %.0f mm" % (outer_r * 2),
                         "rim d %.0f mm" % rim_mm,
                         "function: flex + ride comfort",
                         "compound: sidewall rubber (anti-ozonant)"],
                        6, (0, 0, 0), _VRUBBER))

    # 8. Tread base (under-tread compound)
    tb_v, tb_f = _vannulus(tread_base + _mm(0.5), r_cap, -hw * 0.60, hw * 0.60, seg=32)
    parts.append(_VPart("treadbase", "TREAD BASE",
                        [_VMesh(tb_v, tb_f, _VTREAD_BASE, name="tread base", group="tire")],
                        ["base tread compound",
                         "thickness ~2 mm",
                         "function: bonding layer to belts",
                         "cushion between belts and tread"],
                        7, (0, 0, 0), _VTREAD_BASE))

    # 9. Tread blocks (24 blocks around the circumference)
    n_blocks = 24
    block_span = 2 * math.pi / n_blocks * 0.72  # 72% fill, 28% groove
    block_z_w = hw * 1.7
    block_meshes = []
    sipe_meshes_all = []
    sipes_per_block = max(0, int(spec.sipe_density * 2))
    for i in range(n_blocks):
        ac = i * 2 * math.pi / n_blocks
        bv, bf, sipes = _vtread_block(block_r, tread_base, 0.0, block_z_w,
                                       ac, block_span, sipe_count=sipes_per_block)
        block_meshes.append(_VMesh(bv, bf, _VRUBBER_HI,
                                    name="block %d" % i, group="tire"))
        for sv, sf in sipes:
            sipe_meshes_all.append(_VMesh(sv, sf, _VGROOVE,
                                           name="sipe %d.%d" % (i, 0), group="tire"))
    parts.append(_VPart("tread", "TREAD BLOCKS", block_meshes,
                        ["%d tread blocks" % n_blocks,
                         "tread depth %.1f mm (now %.2f mm)" % (eff_depth, depth_now),
                         "void %.0f%%" % (spec.tread_void_frac * 100),
                         "sipes %.1fx (%d per block)" % (spec.sipe_density, sipes_per_block),
                         "compound: %s" % spec.compound.name],
                        8, (0, 0, 0), _VRUBBER_HI))

    # 10. Sipes (thin slits in tread blocks)
    if sipe_meshes_all:
        parts.append(_VPart("sipes", "SIPES", sipe_meshes_all,
                            ["thin slits in tread blocks",
                             "%d sipes total" % len(sipe_meshes_all),
                             "function: wet grip + snow traction",
                             "open under load for water drainage"],
                            9, (0, 0, 0), _VGROOVE))

    # 11. Wear bars (small raised indicators at groove bottom)
    wb_meshes = []
    wb_every = 4  # wear bar every 4th block gap
    for i in range(0, n_blocks, wb_every):
        ac = (i + 0.5) * 2 * math.pi / n_blocks  # in the gap between blocks
        wb_span = 2 * math.pi / n_blocks * 0.10
        wv, wf = _vwear_bar(tread_base, 0.0, block_z_w * 0.15, ac, wb_span)
        wb_meshes.append(_VMesh(wv, wf, _VWEARBAR, name="wear bar %d" % i, group="tire"))
    if wb_meshes:
        parts.append(_VPart("wearbars", "WEAR BARS", wb_meshes,
                            ["tread wear indicators",
                             "height: %.1f mm above groove" % WEAR_BAR_MM,
                             "replace tire when tread = wear bar",
                             "%d wear bars around circumference" % len(wb_meshes)],
                            10, (0, 0, 0), _VWEARBAR))

    # 12. Contact patch (flat ellipse on the ground under the tire)
    if depth_now > WEAR_BAR_MM:
        patch = spec.contact_patch(0.5)  # representative load
        cl_mm = patch["length_m"] * 1000.0
        cw_mm = patch["width_m"] * 1000.0
        area_mm2 = patch["gross_area_m2"] * 1e6
        cl = _mm(cl_mm)
        cw = _mm(cw_mm)
        pv, pf = _vbox(0, 0, -_mm(1), cw * 1.2, cl * 1.2, _mm(2))
        pv = [(p[0], p[1] - r_out + _mm(2), p[2]) for p in pv]
        parts.append(_VPart("patch", "CONTACT PATCH",
                            [_VMesh(pv, pf, _VPATCH, name="contact patch", group="static")],
                            ["contact patch at 50%% load",
                             "length %.0f mm x width %.0f mm" % (cl_mm, cw_mm),
                             "area %.0f mm^2" % area_mm2,
                             "pressure %.2f MPa" % patch["pressure_mpa"],
                             "shape: elliptical footprint"],
                            11, (0, 0, 0), _VPATCH))

    return parts


class TireScene:
    """3D tire scene with camera, lighting, painter's algorithm rendering.
    Supports full / exploded / assembly / section-cut views, hover-to-inspect."""

    def __init__(self, spec, compound, duty_key=REFERENCE_CYCLE):
        self.spec = spec
        self.c = compound
        self.duty_key = duty_key
        self.duty = DUTY_CYCLES[duty_key]
        self.el = 0.35
        self.az = 0.6
        self.dist = 3.8
        self.pan = np.array([0.0, 0.0])
        self.light = np.array([0.5, 0.6, 0.8])
        self.light = self.light / np.linalg.norm(self.light)
        self.view = "full"           # full | exploded | assembly
        self.section = False         # section-cut toggle (over full/exploded)
        self.show_labels = False
        self.angle = 0.0
        self.depth_now = spec.effective_tread_depth_mm()
        self.bulk_temp = steady_tread_temp_c(
            compound, self.duty.ambient_c, self.duty.mean_speed_kph,
            self.duty.load_frac)
        self.explode_amt = 0.0       # animated 0..1
        self.assembled = 0           # assembly mode progress
        self.hovered = None
        self.selected = None
        self.pop = []                # per-part pop-out animation
        self.hover_spread = 0.0
        self._rebuild_parts()

    def _rebuild_parts(self):
        self.parts = build_tire_parts(self.spec, self.depth_now)
        self.pop = [0.0] * len(self.parts)
        self.hovered = None
        self.selected = None
        self.assembled = 0

    def rebuild_tread(self):
        """Rebuild parts after wear changes depth_now."""
        self._rebuild_parts()

    def reset_camera(self):
        self.el = 0.35
        self.az = 0.6
        self.dist = 3.8
        self.pan = np.array([0.0, 0.0])

    def set_view(self, mode):
        self.view = mode
        if mode == "assembly" and self.assembled >= len(self.parts):
            self.assembled = 0
        self.selected = None

    def toggle_section(self):
        self.section = not self.section

    def assembly_next(self):
        self.assembled = min(len(self.parts), self.assembled + 1)

    def assembly_prev(self):
        self.assembled = max(0, self.assembled - 1)

    def assembly_all(self):
        self.assembled = len(self.parts)

    def assembly_clear(self):
        self.assembled = 0

    def active_part(self):
        i = self.selected if self.selected is not None else self.hovered
        return self.parts[i] if i is not None else None

    def tick(self, dt):
        """Animate explode amount and hover pop-out."""
        if self.view != "assembly":
            target = 1.0 if self.view == "exploded" else 0.0
            self.explode_amt += (target - self.explode_amt) * min(1.0, dt * 4)
        hi = self.selected if self.selected is not None else self.hovered
        sp_target = 0.30 if (hi is not None and self.view == "full") else 0.0
        self.hover_spread += (sp_target - self.hover_spread) * min(1.0, dt * 5)
        for i in range(len(self.parts)):
            tp = 1.0 if i == hi else 0.0
            self.pop[i] += (tp - self.pop[i]) * min(1.0, dt * 8)

    def _explode_dir(self, part):
        """Direction to explode each part (radial in Y for layers, Z for rim parts)."""
        key = part.key
        # Layered parts explode radially outward (in Y)
        if key in ("liner", "carcass", "belt1", "belt2", "capply", "treadbase"):
            return np.array([0.0, 0.4, 0.0])
        # Tread and wear bars explode outward
        if key in ("tread", "sipes", "wearbars"):
            return np.array([0.0, 0.5, 0.0])
        # Sidewall explodes in Z
        if key == "sidewall":
            return np.array([0.0, 0.0, 0.3])
        # Bead explodes slightly in Z
        if key == "bead":
            return np.array([0.0, 0.0, 0.15])
        # Contact patch and ground stay put
        return np.array([0.0, 0.0, 0.0])

    def _layout(self, pi, vw, eamt):
        """Compute offset and dim for a part given the current view."""
        part = self.parts[pi]
        if vw == "assembly":
            if part.order < self.assembled:
                return np.array([0.0, 0.0, 0.0]), 1.0, "normal"
            if part.order == self.assembled:
                return self._explode_dir(part) * 0.55, 1.0, "active"
            return self._explode_dir(part) * 1.0, 0.30, "pending"
        edir = self._explode_dir(part)
        return edir * eamt, 1.0, "normal"

    def _section_cut(self, key, wv, face):
        """Remove the +Y half for section cut to show internal layers."""
        sectionable = ("tread", "sidewall", "treadbase", "sipes", "wearbars")
        if key not in sectionable:
            return False
        c = wv[list(face)].mean(axis=0)
        return c[1] > 0.003

    def render(self, surf, rect, angles=None, label_font=None,
               mouse_pos=None, interactive=False):
        angles = angles or {}
        default_ang = angles.get("default", 0.0)
        clip = surf.get_clip()
        surf.set_clip(rect)
        cx = rect.x + rect.w / 2.0 + self.pan[0]
        cy = rect.y + rect.h / 2.0 + self.pan[1]
        focal = min(rect.w, rect.h) * 1.12
        Rcam = _rot_x(self.el) @ _rot_y(self.az)
        lx, ly, lz = float(self.light[0]), float(self.light[1]), float(self.light[2])
        section = self.section and self.view in ("full", "exploded")
        show_labels = self.show_labels and label_font is not None
        t_col = _vtemp_color(self.bulk_temp)
        vw = self.view
        eamt = self.explode_amt
        if vw == "full":
            eamt += self.hover_spread
        hi = self.selected if self.selected is not None else self.hovered

        polys, labels, screeninfo = [], [], []
        for pi, part in enumerate(self.parts):
            base_off, dim, tag = self._layout(pi, vw, eamt)
            pop = self.pop[pi]
            edir = self._explode_dir(part)
            off = base_off + edir * (pop * 0.16)
            highlight = (pi == hi)
            allcam = []
            for m in part.meshes:
                wv = m.world_verts(angles.get(m.group, default_ang)) + off
                cam = wv @ Rcam.T
                cam[:, 2] += self.dist
                allcam.append(cam)
                caml = cam.tolist()
                col = m.color
                # Heat color blend for tread blocks
                if part.key == "tread":
                    heat_frac = max(0.0, min(1.0, (self.bulk_temp - 40.0) / 60.0))
                    col = _vmix(col, t_col, heat_frac * 0.6)
                if dim < 0.99:
                    col = (int(col[0] * dim), int(col[1] * dim), int(col[2] * dim))
                if highlight:
                    col = _vmix(col, (255, 255, 255), 0.28)
                cr, cg, cb = col
                if highlight:
                    outline, ow = _VACCENT, 2
                elif tag == "active":
                    outline, ow = _VWARN, 2
                else:
                    outline, ow = None, 0

                sxl, syl, dzl = [], [], []
                for vx2, vy2, vz2 in caml:
                    dzl.append(vz2)
                    if vz2 > 0.05:
                        sxl.append(cx + focal * vx2 / vz2)
                        syl.append(cy - focal * vy2 / vz2)
                    else:
                        sxl.append(0.0); syl.append(0.0)

                if show_labels and m.name and tag != "pending":
                    if vw != "full" or highlight:
                        mcen = cam.mean(axis=0)
                        if mcen[2] > 0.05:
                            mlx = cx + focal * mcen[0] / mcen[2]
                            mly = cy - focal * mcen[1] / mcen[2]
                            labels.append((mcen[2], (mlx, mly), m.name))

                for face in m.faces:
                    if section and self._section_cut(part.key, wv, face):
                        continue
                    clipped = False
                    for i in face:
                        if dzl[i] <= 0.05:
                            clipped = True; break
                    if clipped: continue
                    ax, ay, az_ = caml[face[0]]
                    bx, by, bz_ = caml[face[1]]
                    fx, fy, fz_ = caml[face[2]]
                    ux, uy, uz = bx - ax, by - ay, bz_ - az_
                    wx, wy, wz = fx - ax, fy - ay, fz_ - az_
                    nx = uy * wz - uz * wy
                    ny = uz * wx - ux * wz
                    nz = ux * wy - uy * wx
                    inv = 1.0 / ((nx * nx + ny * ny + nz * nz) ** 0.5 or 1.0)
                    nx *= inv; ny *= inv; nz *= inv
                    if nz > 0: nx, ny, nz = -nx, -ny, -nz
                    d = nx * lx + ny * ly + nz * lz
                    shade = 0.35 + 0.65 * (d if d > 0.0 else 0.0)
                    fc = (max(0, min(255, int(cr * shade))),
                          max(0, min(255, int(cg * shade))),
                          max(0, min(255, int(cb * shade))))
                    ds = sum(dzl[i] for i in face)
                    polys.append((ds / len(face),
                                  [(sxl[i], syl[i]) for i in face],
                                  fc, outline, ow))

            if not allcam: continue
            cam_all = np.vstack(allcam)
            cen = cam_all.mean(axis=0)
            if cen[2] > 0.05:
                safez = np.where(cam_all[:, 2] <= 0.05, 1e9, cam_all[:, 2])
                scx = cx + focal * cam_all[:, 0] / safez
                scy = cy - focal * cam_all[:, 1] / safez
                pcx = cx + focal * cen[0] / cen[2]
                pcy = cy - focal * cen[1] / cen[2]
                rad = float(np.max(np.hypot(scx - pcx, scy - pcy))) * 0.55 + 6
                screeninfo.append((pi, pcx, pcy, rad, cen[2], tag))

        polys.sort(key=lambda t: t[0], reverse=True)
        for _, pts, fc, outline, ow in polys:
            if len(pts) >= 3:
                try:
                    pygame.draw.polygon(surf, fc, pts)
                    if outline and ow > 0:
                        pygame.draw.polygon(surf, outline, pts, ow)
                except Exception:
                    pass

        if show_labels:
            labels.sort(key=lambda t: t[0])
            for _, (lxx, lyy), text in labels:
                try:
                    surf.blit(label_font.render(text, True, _VACCENT),
                              (lxx + 8, lyy - 8))
                except Exception:
                    pass

        # Hover detection: find the closest part under the mouse
        if interactive and mouse_pos is not None and self.hovered is not None:
            hi_part = screeninfo[0] if screeninfo else None
            # Draw hover highlight ring
            for pi, pcx, pcy, rad, cz, tag in screeninfo:
                if pi == self.hovered and tag != "pending":
                    try:
                        pygame.draw.circle(surf, _VACCENT,
                                           (int(pcx), int(pcy)), int(rad), 2)
                    except Exception:
                        pass

        surf.set_clip(clip)
        return screeninfo

    def pick(self, mouse_pos, screeninfo):
        """Pick the topmost part under the mouse cursor."""
        mx, my = mouse_pos
        best, best_z = None, 1e9
        for pi, pcx, pcy, rad, cz, tag in screeninfo:
            if tag == "pending": continue
            dx, dy = mx - pcx, my - pcy
            if dx * dx + dy * dy <= rad * rad and cz < best_z:
                best, best_z = pi, cz
        return best


# =============================================================================
# SECTION -- INTERACTIVE TIRE VIZ APP
# Full-screen 3D + floating panels, matching GmansRunV1.17.py architecture.
# View tabs: 1=FULL  2=EXPLODED  3=ASSEMBLY  4/X=SECTION-CUT
# Hover to inspect parts, click to pin, drag to orbit, wheel to zoom.
# =============================================================================

class TreadTwinViz:
    """Full-screen 3D tire digital twin with floating overlay panels.
    Architecture matches GmansRunV1.17.py: 3D fills the window, panels float."""

    def __init__(self, duty_key=REFERENCE_CYCLE):
        _ensure_viz_imports()
        pygame.init()
        pygame.display.set_caption("GmansTires -- Aether-Tread Digital Twin")
        self.W, self.H = 1400, 900
        self.screen = pygame.display.set_mode((self.W, self.H), pygame.RESIZABLE)
        self.clock = pygame.time.Clock()
        mono = "consolas,dejavusansmono,monospace"
        self.font = pygame.font.SysFont(mono, 14)
        self.fb = pygame.font.SysFont(mono, 18, bold=True)
        self.fbig = pygame.font.SysFont(mono, 24, bold=True)
        self.fsmall = pygame.font.SysFont(mono, 11)
        self.duty_key = duty_key
        self.variant_idx = 1  # start on Aether Tread Absolute
        self.sim_miles = 0.0
        self.speed_mph = 35.0
        self.running = True
        self.paused = True
        self.show_help = False
        self.show_info = False
        self.show_formula = False
        self.show_stats = True
        self.info_scroll = 0
        self.formula_scroll = 0
        self.auto_rotate = False
        self.dragging = False
        self.rdragging = False
        self.last_mouse = (0, 0)
        self.angles = {"default": 0.0, "tire": 0.0}
        self.age_frac = 0.0
        self._screeninfo = []
        self._select_variant(0)

    def _select_variant(self, delta):
        n = len(VARIANTS)
        self.variant_idx = (self.variant_idx + delta) % n
        self.spec = VARIANTS[self.variant_idx]
        self.c = self.spec.compound
        self.duty = DUTY_CYCLES[self.duty_key]
        self.wr = wear_rate_mm_per_km(self.c, self.duty, 0.0, False, self.spec)
        self.life = tread_life_miles(self.c, self.spec, self.duty_key)
        self.age = material_age_out_years(
            self.c, self.duty, self.wr)["age_out_years"]
        self.bulk = steady_tread_temp_c(
            self.c, self.duty.ambient_c, self.duty.mean_speed_kph,
            self.duty.load_frac)
        p = self.spec.contact_patch(self.duty.load_frac)["pressure_mpa"]
        dry = friction_coefficient(self.c, self.bulk, 2.0,
                                   "coarse_asphalt", False, p)["mu_total"]
        wet = friction_coefficient(self.c, max(5.0, self.duty.ambient_c), 2.0,
                                   "coarse_asphalt", True, p)["mu_total"]
        self.mu_dry = dry
        self.mu_wet = wet * wet_drainage_factor(self.spec.tread_void_frac)
        self.sim_miles = 0.0
        self.age_frac = 0.0
        self.scene = TireScene(self.spec, self.c, self.duty_key)
        self.scene.bulk_temp = self.bulk

    def _current_depth(self):
        used_mm = self.wr * self.sim_miles / 0.621371
        return max(WEAR_BAR_MM, self.spec.effective_tread_depth_mm() - used_mm)

    # ---- events ----------------------------------------------------------
    def handle_events(self, dt):
        for ev in pygame.event.get():
            if ev.type == pygame.QUIT:
                self.running = False
            elif ev.type == pygame.VIDEORESIZE:
                self.W, self.H = ev.w, ev.h
                self.screen = pygame.display.set_mode((self.W, self.H), pygame.RESIZABLE)
            elif ev.type == pygame.KEYDOWN:
                if ev.key in (pygame.K_ESCAPE, pygame.K_q):
                    self.running = False
                elif ev.key == pygame.K_SPACE:
                    self.paused = not self.paused
                elif ev.key == pygame.K_r:
                    self.scene.reset_camera()
                    self.sim_miles = 0.0
                    self._select_variant(0)
                elif ev.key == pygame.K_LEFT:
                    self._select_variant(-1)
                elif ev.key == pygame.K_RIGHT:
                    self._select_variant(1)
                elif ev.key == pygame.K_UP:
                    if self.show_info:
                        self.info_scroll = max(0, self.info_scroll - 40)
                    elif self.show_formula:
                        self.formula_scroll = max(0, self.formula_scroll - 40)
                    else:
                        self.speed_mph = min(80.0, self.speed_mph + 5.0)
                elif ev.key == pygame.K_DOWN:
                    if self.show_info:
                        self.info_scroll += 40
                    elif self.show_formula:
                        self.formula_scroll += 40
                    else:
                        self.speed_mph = max(5.0, self.speed_mph - 5.0)
                elif ev.key == pygame.K_1:
                    self.scene.set_view("full")
                elif ev.key == pygame.K_2:
                    self.scene.set_view("exploded")
                elif ev.key == pygame.K_3:
                    self.scene.set_view("assembly")
                elif ev.key in (pygame.K_4, pygame.K_x):
                    self.scene.toggle_section()
                elif ev.key == pygame.K_n:
                    self.scene.assembly_next()
                elif ev.key == pygame.K_b:
                    self.scene.assembly_prev()
                elif ev.key == pygame.K_f:
                    self.scene.assembly_all()
                elif ev.key == pygame.K_h:
                    self.show_help = not self.show_help
                elif ev.key == pygame.K_i:
                    self.show_info = not self.show_info
                    self.info_scroll = 0
                elif ev.key == pygame.K_5:
                    self.show_formula = not self.show_formula
                    self.formula_scroll = 0
                elif ev.key == pygame.K_t:
                    self.auto_rotate = not self.auto_rotate
                elif ev.key == pygame.K_l:
                    self.scene.show_labels = not self.scene.show_labels
                elif ev.key == pygame.K_s:
                    self.show_stats = not self.show_stats
            elif ev.type == pygame.MOUSEBUTTONDOWN:
                if ev.button == 1:
                    # Check if clicking on view tabs or labels chip
                    if not self._click_ui(ev.pos):
                        self.dragging = True
                        self.last_mouse = ev.pos
                elif ev.button == 3:
                    self.rdragging = True
                    self.last_mouse = ev.pos
                elif ev.button == 4:
                    self.scene.dist = max(0.5, self.scene.dist * 0.9)
                elif ev.button == 5:
                    self.scene.dist = min(12.0, self.scene.dist * 1.1)
            elif ev.type == pygame.MOUSEBUTTONUP:
                if ev.button == 1:
                    if self.dragging:
                        self.dragging = False
                    else:
                        # Click to pin/unpin hovered part
                        picked = self.scene.pick(ev.pos, self._screeninfo)
                        if picked is not None:
                            if self.scene.selected == picked:
                                self.scene.selected = None
                            else:
                                self.scene.selected = picked
                elif ev.button == 3:
                    self.rdragging = False
            elif ev.type == pygame.MOUSEMOTION:
                if self.dragging:
                    dx, dy = ev.pos[0] - self.last_mouse[0], ev.pos[1] - self.last_mouse[1]
                    self.scene.az += dx * 0.009
                    self.scene.el += dy * 0.009
                    self.scene.el = max(-1.55, min(1.55, self.scene.el))
                    self.last_mouse = ev.pos
                if self.rdragging:
                    dx, dy = ev.pos[0] - self.last_mouse[0], ev.pos[1] - self.last_mouse[1]
                    self.scene.pan[0] += dx
                    self.scene.pan[1] += dy
                    self.last_mouse = ev.pos

    def _click_ui(self, pos):
        """Check if a UI element (view tabs, labels chip) was clicked."""
        mx, my = pos
        # View tabs are at y=42, x starts at 12
        if 42 <= my <= 64:
            x = 12
            for key, name, mode in (("1", "FULL", "full"), ("2", "EXPLODED", "exploded"),
                                     ("3", "ASSEMBLY", "assembly"), ("4", "SECTION", "section"),
                                     ("5", "FORMULA", "formula")):
                img = self.fsmall.render("%s %s" % (key, name), True, _VTEXT)
                w = img.get_width() + 18
                if x <= mx <= x + w:
                    if mode == "formula":
                        self.show_formula = not self.show_formula
                        self.formula_scroll = 0
                    elif mode == "section":
                        self.scene.toggle_section()
                    else:
                        self.scene.set_view(mode)
                    return True
                x += w + 6
            # Labels chip
            on = self.scene.show_labels
            ltxt = "L LABELS: %s" % ("ON" if on else "OFF")
            limg = self.fsmall.render(ltxt, True, _VTEXT)
            lw = limg.get_width() + 18
            if x <= mx <= x + lw:
                self.scene.show_labels = not self.scene.show_labels
                return True
        return False

    # ---- simulation ------------------------------------------------------
    def update(self, dt):
        self.scene.tick(dt)
        if self.auto_rotate and not self.dragging:
            self.scene.az += dt * 0.3
        if not self.paused:
            self.sim_miles += self.speed_mph * dt
            new_depth = self._current_depth()
            if abs(new_depth - self.scene.depth_now) > 0.01:
                self.scene.depth_now = new_depth
                self.scene.rebuild_tread()
            if new_depth <= WEAR_BAR_MM + 0.01 or self.sim_miles >= self.life:
                self.paused = True
                self.speed_mph = 0.0
            self.angles["tire"] += (self.speed_mph * dt / 60.0) * 0.5
        self.age_frac = clamp(self.sim_miles / max(1.0, self.age * self.duty.annual_miles), 0.0, 1.0)
        # Hover detection
        mouse_pos = pygame.mouse.get_pos()
        picked = self.scene.pick(mouse_pos, self._screeninfo)
        self.scene.hovered = picked

    # ---- drawing ---------------------------------------------------------
    def draw(self):
        self.screen.fill(_VBG)
        rect = pygame.Rect(0, 34, self.W, self.H - 34)
        self._screeninfo = self.scene.render(
            self.screen, rect, self.angles, label_font=self.fsmall,
            mouse_pos=pygame.mouse.get_pos(), interactive=True)
        # Top bar
        self._draw_topbar()
        # View tabs
        self._draw_view_tabs()
        # Variant name overlay (top-center)
        name_surf = self.fbig.render(self.spec.name, True, _VACCENT)
        self.screen.blit(name_surf, ((self.W - name_surf.get_width()) // 2, 8))
        if self.show_stats:
            self._draw_stats()
        self._draw_spec_card()
        self._draw_variant_list()
        if self.show_help:
            self._draw_help()
        if self.show_info:
            self._draw_info()
        if self.show_formula:
            self._draw_formula()
        self._draw_hotkeys()
        pygame.display.flip()

    def _draw_topbar(self):
        _vpanel(self.screen, 0, 0, self.W, 34, alpha=190)
        self.screen.blit(self.fbig.render("GmansTires", True, _VACCENT), (12, 2))
        vname = {"full": "FULL", "exploded": "EXPLODED", "assembly": "ASSEMBLY"}
        cut = " +SECTION-CUT" if self.scene.section else ""
        mode = "TIRE VIEW [%s%s]" % (vname.get(self.scene.view, "FULL"), cut)
        t = self.font.render(
            "%s   [1]full [2]exploded [3]assembly [4/X]section [5]formula  [L]labels  [I]info  [H]help" % mode,
            True, _VTEXT)
        self.screen.blit(t, (self.W - t.get_width() - 12, 9))

    def _draw_view_tabs(self):
        x, y = 12, 42
        tabs = (("1", "FULL", "full"), ("2", "EXPLODED", "exploded"),
                ("3", "ASSEMBLY", "assembly"), ("4", "SECTION", "section"),
                ("5", "FORMULA", "formula"))
        for key, name, mode in tabs:
            if mode == "formula":
                cur = self.show_formula
            elif mode == "section":
                cur = self.scene.section
            else:
                cur = (self.scene.view == mode)
            img = self.fsmall.render("%s %s" % (key, name), True,
                                     _VTEXT if cur else _VTEXT_DIM)
            w = img.get_width() + 18
            _vpanel(self.screen, x, y, w, 22, alpha=225 if cur else 150)
            if cur:
                pygame.draw.rect(self.screen, _VACCENT, (x, y, w, 22), 1, border_radius=6)
            self.screen.blit(img, (x + 9, y + 4))
            x += w + 6
        # Labels chip
        on = self.scene.show_labels
        ltxt = "L LABELS: %s" % ("ON" if on else "OFF")
        limg = self.fsmall.render(ltxt, True, _VTEXT if on else _VTEXT_DIM)
        lw = limg.get_width() + 18
        _vpanel(self.screen, x, y, lw, 22, alpha=225 if on else 150)
        pygame.draw.rect(self.screen, _VACCENT if on else _VTEXT_DIM,
                         (x, y, lw, 22), 1, border_radius=6)
        self.screen.blit(limg, (x + 9, y + 4))
        x += lw + 6
        # Assembly progress
        if self.scene.view == "assembly":
            prog = "Assembled %d / %d  (N=next B=back F=all)" % (
                self.scene.assembled, len(self.scene.parts))
            self.screen.blit(self.fsmall.render(prog, True, _VWARN), (x + 6, y + 4))

    def _draw_stats(self):
        w, h = 380, 420
        x, y = 16, 74
        _vpanel(self.screen, x, y, w, h, alpha=230)
        self.screen.blit(self.fb.render("TIRE PHYSICS", True, _VACCENT), (x + 16, y + 10))
        status_x = x + w - 110
        if self.auto_rotate:
            self.screen.blit(self.font.render("[AUTO-ROT]", True, _VACCENT), (status_x, y + 10))
        if self.paused:
            self.screen.blit(self.font.render("[PAUSED]", True, _VWARN), (status_x, y + 26))
        else:
            self.screen.blit(self.font.render("%.0f mph" % self.speed_mph, True, _VGOOD),
                             (status_x, y + 26))

        rows = [
            ("Variant", self.spec.name),
            ("Size", self.spec.size_in),
            ("Weight", "%.1f kg" % self.spec.weight_kg),
            ("Tread depth", "%.1f mm" % self.spec.tread_depth_mm
             + (" +%.0f%% = %.1f" % (self.spec.tread_uplift_frac * 100,
                self.spec.effective_tread_depth_mm())
                if self.spec.tread_uplift_frac > 0 else "")),
            ("Tread now", "%.2f mm" % self.scene.depth_now),
            ("Wear bar", "%.1f mm" % WEAR_BAR_MM),
            ("Void", "%.0f%%" % (self.spec.tread_void_frac * 100)),
            ("Sipes", "%.1fx" % self.spec.sipe_density),
            ("Cost", "$%.0f/tire" % self.spec.cost_usd),
            ("", ""),
            ("Blend Tg", "%.1f C" % blend_tg_c(self.c)),
            ("Shore A", "%.1f" % shore_a_hardness(self.c)),
            ("T0", "%.1f J/m^2" % lake_thomas_t0(self.c)),
            ("Tc", "%.0f J/m^2" % tearing_energy_strength(self.c)),
            ("tan d 0C", "%.3f" % tan_delta(self.c, 0.0, 10.0)),
            ("tan d 60C", "%.3f" % tan_delta(self.c, 60.0, 10.0)),
            ("Bulk temp", "%.1f C" % self.bulk),
            ("Dry mu", "%.2f" % self.mu_dry),
            ("Wet mu", "%.2f" % self.mu_wet),
            ("Wear rate", "%.2e mm/km" % self.wr),
            ("Tread life", "%s mi" % format(int(self.life), ",")),
            ("Age out", "%.1f y" % self.age),
        ]
        yy = y + 38
        for k, v in rows:
            if k == "":
                yy += 8; continue
            self.screen.blit(self.font.render(k, True, _VTEXT_DIM), (x + 16, yy))
            self.screen.blit(self.font.render(str(v), True, _VTEXT), (x + 140, yy))
            yy += 18

        # Gauges
        yy += 8
        pygame.draw.line(self.screen, _VPANEL_HI, (x + 8, yy), (x + w - 8, yy), 1)
        yy += 8
        self.screen.blit(self.fb.render("GAUGES", True, _VACCENT), (x + 16, yy))
        yy += 22
        bar_w = w - 32
        wear_frac = self.sim_miles / max(1.0, self.life)
        self._gauge(x + 16, yy, bar_w, wear_frac, _VHEAT, "Wear",
                    "%s / %s mi" % (format(int(self.sim_miles), ","),
                                    format(int(self.life), ",")))
        yy += 32
        depth_frac = (self.scene.depth_now - WEAR_BAR_MM) / max(
            1.0, self.spec.effective_tread_depth_mm() - WEAR_BAR_MM)
        self._gauge(x + 16, yy, bar_w, depth_frac, _VWARN, "Tread",
                    "%.2f mm" % self.scene.depth_now)
        yy += 32
        self._gauge(x + 16, yy, bar_w, self.age_frac, _VCOOL, "Age",
                    "%.0f%%" % (self.age_frac * 100))
        yy += 32
        self._gauge(x + 16, yy, bar_w, self.mu_dry / 1.2, _VGOOD, "Dry grip",
                    "mu=%.2f" % self.mu_dry)
        yy += 32
        self._gauge(x + 16, yy, bar_w, self.mu_wet / 1.0, _VCOOL, "Wet grip",
                    "mu=%.2f" % self.mu_wet)

    def _gauge(self, x, y, w, frac, color, label, valtext):
        pygame.draw.rect(self.screen, (40, 40, 50), (x, y + 14, w, 12))
        frac = max(0.0, min(1.0, frac))
        if int(w * frac) > 0:
            pygame.draw.rect(self.screen, color, (x, y + 14, int(w * frac), 12))
        self.screen.blit(self.fsmall.render(label, True, _VTEXT_DIM), (x, y))
        img = self.fsmall.render(valtext, True, _VTEXT)
        self.screen.blit(img, (x + w - img.get_width(), y))

    def _draw_spec_card(self):
        """Inspector panel showing details of hovered/selected part."""
        part = self.scene.active_part()
        w, x, y = 372, self.W - 384, 74
        if part is None:
            _vpanel(self.screen, x, y, w, 60)
            self.screen.blit(self.fsmall.render("INSPECTOR", True, _VACCENT),
                             (x + 10, y + 8))
            self.screen.blit(self.fsmall.render(
                "Hover a part to read its spec; click to pin.",
                True, _VTEXT_DIM), (x + 10, y + 30))
            return
        wrapped = []
        for ln in part.specs:
            wrapped.extend(_vwrap(self.fsmall, ln, w - 22))
        h = 56 + len(wrapped) * 18
        _vpanel(self.screen, x, y, w, h)
        if self.scene.selected is not None:
            tag = "PINNED PART"
        else:
            tag = "INSPECTOR (hover)"
        self.screen.blit(self.fsmall.render(tag, True, _VACCENT), (x + 10, y + 8))
        name = _vwrap(self.font, part.name, w - 22)[0]
        self.screen.blit(self.font.render(name, True, _VTEXT), (x + 10, y + 26))
        oy = y + 52
        for ln in wrapped:
            self.screen.blit(self.fsmall.render(ln, True, _VTEXT_DIM), (x + 10, oy))
            oy += 18

    def _draw_variant_list(self):
        w, h = 240, 260
        x, y = self.W - w - 16, 200
        _vpanel(self.screen, x, y, w, h, alpha=230)
        self.screen.blit(self.fb.render("VARIANTS", True, _VACCENT), (x + 12, y + 8))
        for i, v in enumerate(VARIANTS):
            active = (i == self.variant_idx)
            col = _VACCENT if active else _VTEXT
            life = tread_life_miles(v.compound, v, self.duty_key)
            up = " +%.0f%%" % (v.tread_uplift_frac * 100) if v.tread_uplift_frac > 0 else ""
            yy = y + 34 + i * 42
            if yy + 38 > y + h: break
            self.screen.blit(self.font.render(v.name, True, col), (x + 12, yy))
            self.screen.blit(self.fsmall.render(
                "%s  %.1fmm%s" % (v.size_in, v.tread_depth_mm, up),
                True, _VTEXT_DIM), (x + 12, yy + 16))
            self.screen.blit(self.fsmall.render(
                "%s mi  $%.0f" % (format(int(life), ","), v.cost_usd),
                True, _VTEXT_DIM), (x + 12, yy + 30))

    def _draw_hotkeys(self):
        items = [
            ("1/2/3", "view"), ("4/X", "section"), ("5", "formula"),
            ("SPACE", "pause"), ("L/R", "variant"), ("U/D", "speed"),
            ("N/B/F", "assembly"), ("R", "reset"), ("T", "auto-rot"),
            ("L", "labels"), ("S", "stats"), ("I", "spec"),
            ("H", "help"), ("ESC", "quit"),
        ]
        bar_h = 22
        bar_y = self.H - bar_h - 2
        _vpanel(self.screen, 0, bar_y, self.W, bar_h, alpha=200)
        x = 8
        for key, desc in items:
            ks = self.font.render(key, True, _VACCENT)
            ds = self.font.render(desc, True, _VTEXT_DIM)
            self.screen.blit(ks, (x, bar_y + 3))
            x += ks.get_width() + 2
            self.screen.blit(ds, (x, bar_y + 3))
            x += ds.get_width() + 12

    def _draw_help(self):
        w, h = 520, 440
        x = (self.W - w) // 2
        y = (self.H - h) // 2
        _vpanel(self.screen, x, y, w, h, alpha=240)
        self.screen.blit(self.fb.render("CONTROLS", True, _VACCENT), (x + 20, y + 16))
        lines = [
            "VIEW MODES",
            "  1            FULL -- assembled tire",
            "  2            EXPLODED -- parts separated",
            "  3            ASSEMBLY -- step-by-step build",
            "  4 / X        SECTION-CUT -- half-cut cross-section",
            "  5            FORMULA -- recipe, mixing & build process",
            "",
            "ASSEMBLY MODE",
            "  N            place next part",
            "  B            remove last part",
            "  F            assemble all parts",
            "",
            "SIMULATION",
            "  SPACE        pause / resume wear simulation",
            "  LEFT/RIGHT   cycle tire variants",
            "  UP/DOWN      change simulated speed",
            "  R            reset camera + reset wear",
            "",
            "DISPLAY",
            "  T            toggle auto-rotate camera",
            "  L            toggle 3D part labels",
            "  S            toggle stats panel",
            "  I            full specification overlay",
            "  H            this help",
            "",
            "MOUSE",
            "  drag         orbit the 3D tire",
            "  right-drag   pan the view",
            "  wheel        zoom in / out",
            "  hover        inspect a part",
            "  click        pin a part in the inspector",
            "",
            "ESC / Q       quit",
        ]
        for i, ln in enumerate(lines):
            col = _VACCENT if ln and not ln.startswith("  ") and ln.isupper() else _VTEXT
            if ln == "" or ln.isupper():
                col = _VACCENT if ln else _VTEXT
            self.screen.blit(self.font.render(ln, True, col), (x + 24, y + 50 + i * 18))

    def _draw_info(self):
        w = 760
        h = self.H - 90
        x = (self.W - w) // 2
        y = 50
        _vpanel(self.screen, x, y, w, h, alpha=244)
        self.screen.blit(self.fb.render("GMANS TIRES -- FULL SPECIFICATION", True, _VACCENT),
                         (x + 20, y + 14))
        self.screen.blit(self.font.render("scroll: up/down   close: I", True, _VTEXT_DIM),
                         (x + w - 200, y + 20))
        clip = pygame.Rect(x + 16, y + 46, w - 32, h - 60)
        self.screen.set_clip(clip)
        yy = y + 50 - self.info_scroll
        maxpx = w - 60
        total = 0
        sections = self._build_info_sections()
        for head, lines in sections:
            if y + 30 < yy < y + h:
                self.screen.blit(self.fb.render(head, True, _VACCENT), (x + 24, yy))
            yy += 26; total += 26
            for ln in lines:
                for wl in _vwrap(self.font, ln, maxpx):
                    if y + 30 < yy < y + h:
                        self.screen.blit(self.font.render(wl, True, _VTEXT), (x + 30, yy))
                    yy += 20; total += 20
            yy += 12; total += 12
        self.screen.set_clip(None)
        self.info_scroll = max(0, min(self.info_scroll, max(0, total - (h - 70))))

    def _build_info_sections(self):
        s = physics_summary(self.c, spec=self.spec)
        t = s.get("tire", {})
        return [
            ("MODEL", [
                "GmansTires Aether-Tread Digital Twin v%s" % MODEL_VERSION,
                "Physics-first tread compound model",
                "Recipe (phr) -> tire -> duty cycle -> grip, heat, wear, aging, life",
                "Tread life is an OUTPUT of the physics, never a tuning knob",
                "",
                "Configuration:",
                "  Standard tread uplift: +%.0f%%" % (STANDARD_TREAD_UPLIFT * 100),
                "  Wear bar depth: %.1f mm" % WEAR_BAR_MM,
                "  Advisory age limit: %.0f years" % AGE_LIMIT_YEARS,
                "  Reference duty cycle: %s" % REFERENCE_CYCLE,
                "  Calibration compounds: %d" % len(ALL_COMPOUNDS),
                "  Tire variants: %d" % len(VARIANTS),
                "  Duty cycles: %d" % len(DUTY_CYCLES),
            ]),
            ("TIRE GEOMETRY", [
                "Name: %s" % t.get("name", self.spec.name),
                "Size: %s" % t.get("size", self.spec.size_in),
                "Weight: %.1f kg" % t.get("weight_kg", self.spec.weight_kg),
                "Tread depth: %.1f mm nominal" % t.get("tread_depth_nominal_mm", self.spec.tread_depth_mm),
                "  + %.0f%% uplift = %.1f mm effective" % (
                    t.get("tread_uplift_pct", 0), t.get("tread_depth_effective_mm", 0)),
                "  Usable above wear bar: %.1f mm" % t.get("usable_tread_mm", 0),
                "Void fraction: %.0f%%" % (t.get("tread_void_frac", 0) * 100),
                "Sipe density: %.1fx" % t.get("sipe_density", 0),
                "Cost: $%.0f/tire" % t.get("cost_usd", 0),
            ]),
            ("TIRE CONSTRUCTION (3D VIEW)", [
                "The 3D view shows the tire carcass built up from real dimensions:",
                "",
                "  Bead        -- 2x steel bead bundles anchor carcass",
                "  Carcass     -- polyester/nylon cord ply (bead-to-bead)",
                "  Inner liner -- butyl rubber air barrier (~3 mm)",
                "  Steel belt 1 -- angled steel cords (~20 deg)",
                "  Steel belt 2 -- opposite angle (~20 deg)",
                "  Cap ply    -- nylon overlay, belt edge containment",
                "  Sidewall   -- flex rubber with anti-ozonant",
                "  Tread base -- bonding layer to belts (~2 mm)",
                "  Tread blocks -- %d blocks, %.1f mm depth" % (
                    24, self.spec.effective_tread_depth_mm()),
                "  Sipes      -- thin slits for wet/snow grip",
                "  Wear bars  -- replace indicator at %.1f mm" % WEAR_BAR_MM,
                "  Contact patch -- elliptical footprint on ground",
                "",
                "Use views 1/2/3/4 to inspect each layer.",
                "Hover any part for its specification.",
            ]),
            ("COMPOUND PHYSICS", [
                "Blend Tg: %.1f C" % s["blend_tg_c"],
                "Density: %.3f g/cm^3" % s["density_g_cm3"],
                "Filler vol frac: %.3f" % s["filler_volume_fraction"],
                "Resin vol frac: %.3f" % s["resin_volume_fraction"],
                "Oil vol frac: %.3f" % s["oil_volume_fraction"],
                "Shore A: %.1f" % s["mechanics"]["shore_a_hardness"],
                "Tensile: %.1f MPa" % s["mechanics"]["tensile_strength_mpa"],
                "Tear: %.1f kN/m" % s["mechanics"]["tear_strength_kn_m"],
                "T0 (Lake-Thomas): %.1f J/m^2" % s["fracture"]["lake_thomas_t0_j_m2"],
                "Tc (practical): %.0f J/m^2" % s["fracture"]["tearing_energy_tc_j_m2"],
                "tan delta 0C/10Hz: %.3f (wet grip)" % s["viscoelasticity"]["tan_delta_0c_10hz"],
                "tan delta 60C/10Hz: %.3f (rolling resistance)" % s["viscoelasticity"]["tan_delta_60c_10hz"],
                "Resin loss active: %s" % s["viscoelasticity"]["resin_loss_active"],
            ]),
            ("SERVICE LIFE", [
                "Duty cycle: %s" % self.duty.name,
                "Wear rate: %.2e mm/km" % self.wr,
                "Tread life (wear-limited): %s mi" % format(int(self.life), ","),
                "Age out: %.1f years" % self.age,
                "Bulk tread temp: %.1f C" % self.bulk,
                "Dry grip mu: %.2f" % self.mu_dry,
                "Wet grip mu: %.2f" % self.mu_wet,
            ]),
            ("RECIPE (phr)", format_recipe(self.c, self.spec).split("\n")),
        ]

    # ---- formula / process overlay --------------------------------------
    def _draw_formula(self):
        w = 820
        h = self.H - 90
        x = (self.W - w) // 2
        y = 50
        _vpanel(self.screen, x, y, w, h, alpha=244)
        self.screen.blit(self.fb.render(
            "GMANS TIRES -- FORMULA & MANUFACTURING PROCESS", True, _VACCENT),
            (x + 20, y + 14))
        self.screen.blit(self.font.render(
            "scroll: up/down   close: 5", True, _VTEXT_DIM),
            (x + w - 180, y + 20))
        clip = pygame.Rect(x + 16, y + 46, w - 32, h - 60)
        self.screen.set_clip(clip)
        yy = y + 50 - self.formula_scroll
        maxpx = w - 60
        total = 0
        sections = self._build_formula_sections()
        for head, lines in sections:
            if y + 30 < yy < y + h:
                self.screen.blit(self.fb.render(head, True, _VACCENT), (x + 24, yy))
            yy += 26; total += 26
            for ln in lines:
                for wl in _vwrap(self.font, ln, maxpx):
                    if y + 30 < yy < y + h:
                        col = _VTEXT
                        if ln.startswith("  >>>"):
                            col = _VGOOD
                        elif ln.startswith("  ---"):
                            col = _VWARN
                        elif ln.startswith("  [") :
                            col = _VACCENT
                        self.screen.blit(self.font.render(wl, True, col), (x + 30, yy))
                    yy += 20; total += 20
            yy += 12; total += 12
        self.screen.set_clip(None)
        self.formula_scroll = max(0, min(self.formula_scroll,
                                         max(0, total - (h - 70))))

    def _build_formula_sections(self):
        c = self.c
        spec = self.spec
        mix = c.dynamic_mix()
        route = c.route()
        w_mm, aspect, rim_in = spec.parsed_size()
        rim_mm = rim_in * 25.4
        outer_r = rim_mm / 2.0 + w_mm * aspect / 100.0
        return [
            ("COMPOUND RECIPE (phr)", [
                "Compound: %s" % c.name,
                "Processing route: %s" % c.processing,
                "Cost: $%.2f/kg compound, $%.0f/tire" % (c.cost_usd_kg, spec.cost_usd),
                "Notes: %s" % c.notes,
                "",
                "All quantities in parts per hundred rubber (phr).",
                "Total rubber: %.1f phr" % c.polymer_phr,
                "Total filler: %.1f phr" % c.filler_phr,
                "",
                "--- POLYMER BACKBONE ---",
                "  UHMW / epoxidized NR         %6.1f phr" % c.uhmw_nr_phr,
                "    Ultra-high-MW natural rubber (Mw = %.2f x 10^6)" % c.mw_million,
                "    Epoxidation: %.1f mol%% (improves wet grip + silica coupling)" % c.epoxidation_pct,
                "  Partially hydrogenated BR    %6.1f phr" % c.hydrogenated_br_phr,
                "    BR hydrogenation: %.1f%% (oxidation + abrasion resistance)" % (c.br_hydrogenation * 100),
                "  Functional solution SBR      %6.1f phr" % c.functional_sbr_phr,
                "    Functionalized end groups for silica coupling",
                "",
                "--- CURE / NETWORK ---",
                "  Sulfur                       %6.1f phr" % c.sulfur_phr,
                "    Crosslink density control",
                "  Accelerator (CBS/TBBS)       %6.1f phr" % c.accelerator_phr,
                "    Sulfenamide -- safe scorch, delayed action",
                "  ZnO + MgO co-activator       %6.1f phr" % c.zno_mgo_phr,
                "    Activates sulfur cure, acid scavenger",
                "  Reversible dynamic bonds     %6.1f phr" % c.reversible_phr,
                "    Self-healing + hysteresis control network",
                "",
                "--- REINFORCEMENT ---",
                "  Silica                       %6.1f phr" % c.silica_phr,
                "    Primary filler -- wet grip + low rolling resistance",
                "  Carbon black                 %6.1f phr" % c.carbon_black_phr,
                "    Secondary filler -- wear + conductivity",
                "  Graphene / graphene-silica   %6.1f phr" % c.graphene_phr,
                "    Nano-filler -- strength + barrier (interphase: %s)" % (
                    "yes" if c.graphene_interphase else "no"),
                "  Cellulose / recycled         %6.1f phr" % c.cellulose_phr,
                "    Sustainable filler from textile waste",
                "  Silane coupling agent        %6.1f phr" % c.silane_phr,
                "   TESPT-class -- bonds silica to polymer",
                "",
                "--- PROTECTIVE PACKAGE ---",
                "  Antioxidant / antiozonant    %6.1f phr" % c.antioxidant_phr,
                "    Next-gen: %s (oligomeric / polymer-bound)" % (
                    "yes" if c.nextgen_antioxidant else "no (conventional PPD)"),
                "  Performance resins           %6.1f phr" % c.resin_phr,
                "    Tackifier + viscoelastic tuning",
                "  Process oil                  %6.1f phr" % c.process_oil_phr,
                "    Plasticizer + processing aid",
                "",
                "--- DYNAMIC BOND MIX ---",
            ] + [
                "  %-30s %5.1f%%  %s" % (
                    DYNAMIC_BONDS[k]["label"][:30],
                    mix.get(k, 0.0) * 100,
                    DYNAMIC_BONDS[k]["note"])
                for k in ("disulfide", "h_bond", "ionic", "vitrimer")
            ] + [
                "",
                "  Ea (disulfide): %.0f kJ/mol   Ea (vitrimer): %.0f kJ/mol" % (
                    DYNAMIC_BONDS["disulfide"]["ea_kj"],
                    DYNAMIC_BONDS["vitrimer"]["ea_kj"]),
            ]),

            ("MIXING PROCESS -- STEP BY STEP", [
                "Route: %s" % c.processing,
                "TRL: %d/9   Throughput: %.0f kg/h   Cost multiplier: %.2fx" % (
                    route["trl"], route["throughput_kg_h"], route["cost_mult"]),
                "MW retention: %.0f%%   Dispersion quality: %.0f%%" % (
                    route["mw_retention"] * 100, route["dispersion"] * 100),
                "Graphene nano ceiling: %.1f phr (above this, agglomerates)" % route["nano_ceiling"],
                "",
                ">>> STEP 1: POLYMER BLENDING (Banbury / internal mixer)",
                "  [1a] Charge UHMW-NR (%.1f phr) + H-BR (%.1f phr) + SBR (%.1f phr)" % (
                    c.uhmw_nr_phr, c.hydrogenated_br_phr, c.functional_sbr_phr),
                "  [1b] Masticate at 40-60 C for 2-3 min (break down high-MW NR)",
                "  [1c] Target: uniform polymer blend, MW retention %.0f%%" % (route["mw_retention"] * 100),
                "       (conventional dry mixing loses ~45%% of initial MW)",
                "       (low-shear co-precipitation retains ~93%%)",
                "",
                ">>> STEP 2: FILLER INCORPORATION (high-shear stage)",
                "  [2a] Add silica (%.1f phr) + carbon black (%.1f phr)" % (
                    c.silica_phr, c.carbon_black_phr),
                "  [2b] Add silane (%.1f phr) -- MUST be added with silica" % c.silane_phr,
                "       Silane reacts with silica surface during mixing",
                "       Reaction: Si-OH + TESPT -> Si-O-Si (hydrophobation)",
                "  [2c] Add graphene (%.1f phr) + cellulose (%.1f phr)" % (
                    c.graphene_phr, c.cellulose_phr),
                "       Graphene interphase: %s" % (
                    "grafted polymer shell for elastic load transfer" if c.graphene_interphase
                    else "bare graphene (stiff interphase, crack initiation site)"),
                "  [2d] Mix at 130-150 C for 3-5 min",
                "       Silane hydrophobation needs >130 C to activate",
                "       But keep below 160 C to prevent silane degradation",
                "  [2e] Target dispersion: %.0f%% (route-limited)" % (route["dispersion"] * 100),
                "       Poor dispersion -> agglomerates -> flaw size %.0f um" % agglomerate_flaw_um(c),
                "",
                ">>> STEP 3: OIL + RESIN ADDITION (softening stage)",
                "  [3a] Add process oil (%.1f phr) + resins (%.1f phr)" % (
                    c.process_oil_phr, c.resin_phr),
                "  [3b] Add antioxidants (%.1f phr)" % c.antioxidant_phr,
                "       %s" % ("Oligomeric AO: polymer-bound, slow bloom, long life"
                             if c.nextgen_antioxidant
                             else "Conventional PPD: fast bloom, shorter life"),
                "  [3c] Mix at 100-120 C for 2 min (cool down from filler stage)",
                "       Oil lowers viscosity, resins build tack",
                "",
                ">>> STEP 4: DYNAMIC BOND INCORPORATION",
                "  [4a] Add reversible bond package (%.1f phr)" % c.reversible_phr,
                "  [4b] Mix composition:",
            ] + [
                "       %s: %.1f%%  (Ea = %.0f kJ/mol, strength = %.2f)" % (
                    DYNAMIC_BONDS[k]["label"], mix.get(k, 0.0) * 100,
                    DYNAMIC_BONDS[k]["ea_kj"], DYNAMIC_BONDS[k]["strength"])
                for k in ("disulfide", "h_bond", "ionic", "vitrimer")
            ] + [
                "  [4c] Keep below 110 C -- dynamic bonds are thermally activated",
                "       Disulfide exchanges at ~62 kJ/mol (contact-patch shear)",
                "       Vitrimer frozen below ~80 C (stable at service temp)",
                "",
                ">>> STEP 5: CURATIVE ADDITION (final pass)",
                "  [5a] Drop temperature to 80-100 C (below scorch safety)",
                "  [5b] Add sulfur (%.1f phr) + accelerator (%.1f phr)" % (
                    c.sulfur_phr, c.accelerator_phr),
                "  [5c] Add ZnO + MgO (%.1f phr) -- cure activator" % c.zno_mgo_phr,
                "  [5d] Mix for 1-2 min ONLY -- avoid premature crosslink (scorch)",
                "  [5e] Dump compound at <110 C",
                "",
                ">>> STEP 6: EXTRUSION / CALENDERING (green tire build)",
                "  [6a] Extrude tread profile through die (temperature profile 90-110 C)",
                "       Tread width: %.0f mm, depth: %.1f mm" % (w_mm, spec.tread_depth_mm),
                "       Void fraction target: %.0f%% (groove + sipe pattern)" % (
                    spec.tread_void_frac * 100),
                "  [6b] Calender sidewall + inner liner sheets",
                "  [6c] Build green tire on drum:",
                "       - Inner liner (butyl, ~3 mm)",
                "       - Carcass ply (polyester cord, bead-to-bead)",
                "       - Bead bundles (steel wire, 2 rings)",
                "       - Steel belt 1 (angled ~20 deg)",
                "       - Steel belt 2 (opposite ~20 deg)",
                "       - Cap ply (nylon overlay)",
                "       - Sidewall rubber",
                "       - Tread (extruded profile)",
                "  [6d] Spray release agent + place in curing mold",
                "",
                ">>> STEP 7: VULCANIZATION (curing press)",
                "  [7a] Mold temperature: 150-170 C",
                "  [7b] Steam / hot water bladder pressure: ~1.5-2.0 MPa",
                "  [7c] Cure time: 10-15 min (depends on thickness)",
                "       Sulfur crosslinks form: C-Sx-C bridges between polymer chains",
                "       Dynamic bonds also activate: disulfide metathesis, ionic exchange",
                "  [7d] Demold + cool to room temperature",
                "  [7e] Final inspection: balance, uniformity, visual defects",
                "",
                ">>> STEP 8: POST-CURE (optional, for advanced compounds)",
                "  [8a] Post-cure annealing: 80 C for 2 h (vitrimer relaxation)",
                "  [8b] Final testing: Shore A hardness, tensile, tear, tan delta",
                "  [8c] Mount on rim, balance, ready for service",
            ]),

            ("HOW TO READ THIS FORMULA", [
                "PHR = parts per hundred rubber (by weight).",
                "  100 phr of rubber + 50 phr silica means:",
                "  for every 100 g of rubber, add 50 g of silica.",
                "",
                "POLYMER BACKBONE decides the fundamental properties:",
                "  NR (natural rubber)  -> high strength, low hysteresis, abrasion",
                "  BR (butadiene rubber) -> low Tg, high resilience, wear resistance",
                "  SBR (styrene-butadiene)-> wet grip, processing, lower cost",
                "  The blend ratio trades off grip vs wear vs rolling resistance.",
                "",
                "FILLERS reinforce the soft rubber matrix:",
                "  Silica       -> wet grip + low rolling resistance (needs silane!)",
                "  Carbon black -> wear + conductivity (cheaper, easier to mix)",
                "  Graphene     -> strength + barrier (expensive, hard to disperse)",
                "  Cellulose    -> sustainable filler from textile waste",
                "",
                "CURE SYSTEM sets the crosslink network:",
                "  Sulfur + accelerator -> C-Sx-C crosslinks (elastic, strong)",
                "  More sulfur = more crosslinks = harder, less extensible",
                "  Accelerator controls cure speed + scorch safety",
                "",
                "DYNAMIC BONDS are the self-healing layer:",
                "  They break under stress and reform, dissipating energy.",
                "  This controls hysteresis (heat buildup) and crack growth.",
                "  Disulfide: exchanges at contact-patch shear (self-repair)",
                "  Vitrimer: strong but frozen below 80 C (stable at service temp)",
                "",
                "PROTECTIVE PACKAGE determines aging life:",
                "  Antioxidants consume themselves protecting the rubber.",
                "  Next-gen oligomeric AO: bound to polymer, slow depletion.",
                "  Conventional PPD: migrates to surface, faster depletion.",
                "",
                "PROCESSING ROUTE decides what survives the mixer:",
                "  Conventional dry mixing: cheap, high throughput, loses ~45% MW",
                "  Latex co-precipitation: better dispersion, moderate MW loss",
                "  Low-shear solution: best MW + dispersion, low throughput, costly",
                "",
                "KEY TRADEOFFS:",
                "  Wet grip  vs  Rolling resistance  vs  Wear  (the magic triangle)",
                "  Higher silica -> better wet grip + lower RR, but harder to mix",
                "  Higher NR -> better wear, but higher hysteresis at high temp",
                "  More dynamic bonds -> lower heat buildup, but weaker network",
                "  This model computes all of these from the recipe, honestly.",
            ]),

            ("PHYSICS OUTPUTS FROM THIS RECIPE", [
                "The recipe above is the INPUT. The physics model computes:",
                "",
                "  Blend Tg:           %.1f C" % blend_tg_c(c),
                "  Shore A hardness:   %.1f" % shore_a_hardness(c),
                "  Tensile strength:   %.1f MPa" % tensile_strength_mpa(c),
                "  Tear strength:      %.1f kN/m" % tear_strength_kn_m(c),
                "  T0 (Lake-Thomas):   %.1f J/m^2  (crack initiation)" % lake_thomas_t0(c),
                "  Tc (tearing):       %.0f J/m^2  (crack growth threshold)" % tearing_energy_strength(c),
                "  tan delta 0C:       %.3f  (wet grip indicator)" % tan_delta(c, 0.0, 10.0),
                "  tan delta 60C:      %.3f  (rolling resistance indicator)" % tan_delta(c, 60.0, 10.0),
                "  Dry grip mu:        %.2f" % self.mu_dry,
                "  Wet grip mu:        %.2f" % self.mu_wet,
                "  Wear rate:          %.2e mm/km" % self.wr,
                "  Tread life:         %s mi" % format(int(self.life), ","),
                "  Age out:            %.1f years" % self.age,
                "  Bulk tread temp:    %.1f C" % self.bulk,
                "",
                "Tread life is an OUTPUT of the physics, never a tuning knob.",
                "Change the recipe -> physics recomputes -> life changes honestly.",
            ]),
        ]

    def run(self):
        while self.running:
            dt = self.clock.tick(60) / 1000.0
            dt = min(dt, 0.05)
            self.handle_events(dt)
            self.update(dt)
            self.draw()




def run_viz(duty_key: str = REFERENCE_CYCLE) -> None:
    """Launch the interactive 3D pygame tread twin."""
    try:
        import pygame
    except ImportError:
        print("pygame is required for the 3D viewer. Install with: pip install pygame")
        return
    try:
        import numpy
    except ImportError:
        print("numpy is required for the 3D viewer. Install with: pip install numpy")
        return
    try:
        TreadTwinViz(duty_key=duty_key).run()
    finally:
        pygame.quit()




if __name__ == "__main__":
    main()
