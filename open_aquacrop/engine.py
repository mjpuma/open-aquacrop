"""
open_aquacrop.engine
====================

A dependency-free (Python 3.9+ standard library only) clean-room implementation
of the daily crop-water productivity model described in FAO Irrigation and
Drainage Paper No. 66 (Steduto et al., 2012), "AquaCrop".

This module is an *independent* implementation written from the published
equations. It is not affiliated with, endorsed by, or numerically verified
against the official FAO AquaCrop software. Validation status: ALPHA.
Daily soil-water mass-balance closure is verified by the unit tests; agreement
with official FAO AquaCrop v7.x ``.OUT`` files has NOT yet been benchmarked.

The mathematical specification of every equation implemented here is given in
``docs/FORMULATION.md``. Equation numbers in comments refer to that document.

Units
-----
* water depths and fluxes: mm (mm d-1 for daily fluxes)
* volumetric water content theta: m3 m-3
* depths of soil and roots: m
* temperature: degC; thermal time: growing degree days (degC d)
* biomass and yield: t ha-1 (dry matter); internally g m-2 (1 t ha-1 = 100 g m-2)
* WP*: g m-2 (normalised for ETo and [CO2])

Physical invariants (see AGENTS.md)
-----------------------------------
1. Daily closure: dS = P + I - RO - DP - E - Tr, |error| < 1e-6 mm.
2. Bounds: 0.5 * theta_PWP <= theta_l <= theta_SAT for every compartment l.

A JavaScript port of exactly the same physics lives in ``index.html`` between
the ``BEGIN OAC ENGINE`` / ``END OAC ENGINE`` markers; ``tests/test_js_parity.py``
checks that both implementations produce the same daily trajectories.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

__version__ = "0.1.0"

# ---------------------------------------------------------------------------
# Global constants
# ---------------------------------------------------------------------------

#: Number of vertical soil compartments L (Section 3 of FORMULATION.md).
N_COMPARTMENTS: int = 10
#: Reference atmospheric CO2 concentration for WP* normalisation (Mauna Loa 2000), ppm.
CO2_REF_PPM: float = 369.41
#: Reduction of soil evaporation per unit of organic mulch cover (FAO-66), alpha_m.
MULCH_ALPHA: float = 0.50
#: Maximum soil evaporation coefficient for a fully wet, bare soil surface.
KEX: float = 1.10
#: Decline factor f_K of the Stage-2 falling-rate evaporation curve.
EVAP_DECLINE_FK: float = 4.0
#: Depth at which root deepening starts, as a fraction of Z_min (AquaCrop RootPercentZmin).
ROOT_ZINI_FRACTION: float = 0.70
#: Shape factor of the exponential effect of Tr/Tr,pot on root deepening (KsShapeFactorRoot).
ROOT_KS_SHAPE: float = -6.0
#: Canopy cover (%) below which a dying canopy stops the HI build-up (AquaCrop PercCCxHIfinal).
HI_FINAL_CC_PCT: float = 5.0
#: Water content of the top Z_min, as a fraction of its TAW, that a sown crop needs to
#: germinate (AquaCrop TAWGermination = 20 %).
GERMINATION_TAW_FRACTION: float = 0.20
#: Reduction of the senescence threshold p_sen during an ongoing senescence episode (AquaCrop Beta).
SEN_BETA: float = 0.12
#: Thickness of the soil layer that supplies Stage-1 evaporation (AquaCrop EvapZmin), m.
Z_EVAP_M: float = 0.15
#: Maximum depth of the Stage-2 evaporating layer (AquaCrop EvapZmax), m.
Z_EVAP_MAX_M: float = 0.30
#: Sub-steps of the Stage-2 evaporation within a day (AquaCrop NrOfStepsInDay).
EVAP_STAGE2_STEPS: int = 20
#: Relative water content below which the Stage-2 evaporating layer expands (FractionWtoExpandZ).
EVAP_EXPAND_FRACTION: float = 0.40
#: Thickness of the top soil whose depletion is used for stress when it is relatively
#: wetter than the whole root zone (AquaCrop default ThicknessTopSWC = 10 cm), m.
Z_TOP_SWC_M: float = 0.10
#: Thickness of the topsoil layer used for the antecedent-moisture CN adjustment, m.
Z_CN_M: float = 0.30
#: USDA-SCS initial abstraction ratio Ia = lambda * S.
CN_LAMBDA: float = 0.05
#: Rain (mm) at or below which AquaCrop computes no runoff.
RUNOFF_MIN_RAIN_MM: float = 0.1
#: Shape factor of the cold transpiration stress curve.
COLD_SHAPE: float = 3.0
#: CO2 response coefficients (Vanuytrecht et al., 2012; Raes et al., 2009 Ref. Manual).
CO2_B_STED: float = 0.000138
CO2_B_FACE: float = 0.001165
#: Canopy cover below which a senescing canopy is considered dead.
CC_DEAD: float = 0.001
#: Output schema identifier for food-system shock exchange.
FSC_SCHEMA: str = "fsc-shock-v1"
VALIDATION_STATUS: str = "alpha-unverified-against-FAO-AquaCrop-v7"


# ---------------------------------------------------------------------------
# Parameter containers
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class CropParams:
    """Conservative and cultivar-specific crop parameters (thermal time in GDD)."""

    name: str
    region: str
    photosynthesis: str  # "C3" or "C4"
    t_base: float  # base temperature, degC
    t_upper: float  # upper temperature cut-off, degC
    gdd_emergence: float  # sowing -> emergence (canopy initiation)
    gdd_max_root: float  # sowing -> maximum rooting depth
    gdd_flowering: float  # sowing -> start of flowering / yield formation
    gdd_flowering_duration: float  # length of flowering window
    gdd_senescence: float  # sowing -> start of canopy senescence
    gdd_maturity: float  # sowing -> physiological maturity
    z_root_min: float  # effective rooting depth at sowing, m
    z_root_max: float  # maximum effective rooting depth, m
    cc0: float  # initial canopy cover at emergence (fraction)
    ccx: float  # maximum canopy cover (fraction)
    cgc: float  # canopy growth coefficient, GDD-1
    cdc: float  # canopy decline coefficient, GDD-1
    kc_tr_x: float  # crop transpiration coefficient at full canopy
    wp_star: float  # normalised biomass water productivity, g m-2
    hi0: float  # reference harvest index (fraction)
    wp_yield_factor: float  # WP* multiplier during yield formation (f_yield)
    co2_sink_strength: float  # f_sink in the CO2 response, 0..1
    p_exp_upper: float  # canopy expansion stress thresholds (fraction of TAW)
    p_exp_lower: float
    f_shape_exp: float
    p_sto_upper: float  # stomatal closure (lower threshold = 1)
    f_shape_sto: float
    p_sen_upper: float  # early senescence (lower threshold = 1)
    f_shape_sen: float
    gdd_cold_upper: float  # daily GDD above which no cold transpiration stress
    t_heat_crit: float  # Tmax above which pollination begins to fail, degC
    t_heat_lethal: float  # Tmax at which pollination fails completely, degC
    ece_lower: float  # soil salinity ECe threshold (dS m-1), no stress below
    ece_upper: float  # ECe at which stress is complete
    p_eto_adjust: bool = True  # adjust p thresholds to daily ETo (AquaCrop default), Eq. (12b)
    kc_decline_pct: float = 11.0  # cumulative ageing decline of KcTr,x at maturity, % (AquaCrop v7), Eq. (19a)
    eto_dormancy_mm: float = 50.0  # sum of ETo a dormant (CC0) canopy survives before wilting, Eq. (17c)
    root_shape: float = 1.5  # shape factor of root deepening (AquaCrop fshape_r), Eq. (3)
    gdd_yield_formation: Optional[float] = None  # HI build-up from flowering to HI0, GDD (None: to maturity), Eq. (27)
    tuber: bool = False  # root/tuber crop: HI follows the logistic curve to HI0 (no linear phase), Eq. (27)
    sx_top_q: float = 0.048  # max root water extraction, top quarter of the root zone, m3/m3/d (SxTopQ), Eq. (20)
    sx_bot_q: float = 0.012  # max root water extraction, bottom quarter, m3/m3/d (SxBotQ), Eq. (20)
    hi_increase_pct: float = 0.0  # possible HI increase from stress before flowering, % (AquaCrop dHI_pre), Eq. (27d)
    a_hi: Optional[float] = None  # HI increase from restricted leaf growth after flowering (a_HI; None: off), Eq. (27e)
    b_hi: Optional[float] = None  # HI decrease from stomatal closure during yield formation (b_HI; None: off), Eq. (27f)
    dhi_max_pct: float = 0.0  # allowed total HI increase above HI0 by stress, % (AquaCrop dHI0), Eq. (27g)
    sown: bool = True  # sown from seed: germination waits for a moist enough seedbed, Eq. (2b)
    determinate: bool = True  # canopy stops expanding at mid-flowering (determinate grain crop), Eq. (16a)
    cc_evap_late_pct: float = 50.0  # effect of a withered canopy on soil evaporation, % (CCEffectEvapLate), Eq. (21a)


@dataclass(frozen=True)
class SoilParams:
    """Hydraulic properties of a uniform soil profile."""

    name: str
    theta_sat: float
    theta_fc: float
    theta_pwp: float
    ksat_mm_day: float
    curve_number: float  # CN for average antecedent moisture (AMC II)
    rew_mm: float  # readily evaporable water (Stage 1 limit), mm
    z_max_m: float = 2.0  # total profile depth, m


@dataclass(frozen=True)
class ManagementOptions:
    """Field management.

    irrigation:
        ``"rainfed"``          no irrigation;
        ``"net_requirement"``  refill the root zone to field capacity whenever the
                               relative depletion exceeds ``net_irrigation_threshold``;
        ``"deficit_50"``       each day replace 50 % of the previous day's potential
                               crop evapotranspiration (never more than the
                               current root-zone depletion).
    mulch_cover:        fraction of soil surface covered by organic mulch, f_m.
    wetted_fraction:    fraction of the surface wetted by irrigation, f_w.
    fertility_stress:   0 (none) .. 1 (complete); f_fert = 1 - fertility_stress.
    ece_dsm:            root-zone soil salinity ECe, dS m-1.
    """

    irrigation: str = "rainfed"
    net_irrigation_threshold: float = 0.10
    mulch_cover: float = 0.0
    wetted_fraction: float = 1.0
    fertility_stress: float = 0.0
    ece_dsm: float = 0.0

    def __post_init__(self) -> None:
        if self.irrigation not in IRRIGATION_MODES:
            raise ValueError(f"irrigation must be one of {IRRIGATION_MODES}, got {self.irrigation!r}")
        for name in ("net_irrigation_threshold", "mulch_cover", "wetted_fraction", "fertility_stress"):
            value = getattr(self, name)
            if not 0.0 <= value <= 1.0:
                raise ValueError(f"{name} must lie in [0, 1], got {value}")
        if self.ece_dsm < 0.0:
            raise ValueError("ece_dsm must be non-negative")


IRRIGATION_MODES: Tuple[str, ...] = ("rainfed", "net_requirement", "deficit_50")


@dataclass(frozen=True)
class WeatherDay:
    """One day of forcing. ``eto`` is FAO-56 reference evapotranspiration (mm d-1)."""

    day: int
    doy: int
    tmin: float
    tmax: float
    precip: float
    eto: float


# ---------------------------------------------------------------------------
# Presets (illustrative, derived from published AquaCrop default ranges;
# they are NOT calibrated cultivar files)
# ---------------------------------------------------------------------------

CROP_PRESETS: Dict[str, CropParams] = {
    "maize": CropParams(
        name="maize", region="Temperate summer maize (US Corn Belt type)", photosynthesis="C4",
        t_base=8.0, t_upper=30.0,
        gdd_emergence=80.0, gdd_max_root=1400.0, gdd_flowering=880.0, gdd_flowering_duration=180.0,
        gdd_senescence=1400.0, gdd_maturity=1700.0,
        z_root_min=0.30, z_root_max=1.70,
        cc0=0.0049, ccx=0.96, cgc=0.0125, cdc=0.0090,
        kc_tr_x=1.05, wp_star=33.7, hi0=0.48, wp_yield_factor=1.0, co2_sink_strength=0.0,
        p_exp_upper=0.14, p_exp_lower=0.72, f_shape_exp=2.9,
        p_sto_upper=0.69, f_shape_sto=6.0,
        p_sen_upper=0.69, f_shape_sen=2.7,
        gdd_cold_upper=12.0, t_heat_crit=40.0, t_heat_lethal=45.0,
        ece_lower=2.0, ece_upper=10.0,
    ),
    "wheat": CropParams(
        name="wheat", region="Mediterranean winter wheat (Tunis type)", photosynthesis="C3",
        t_base=0.0, t_upper=26.0,
        gdd_emergence=150.0, gdd_max_root=1000.0, gdd_flowering=1250.0, gdd_flowering_duration=200.0,
        gdd_senescence=1700.0, gdd_maturity=2400.0,
        z_root_min=0.30, z_root_max=1.50,
        cc0=0.0675, ccx=0.96, cgc=0.0050, cdc=0.0040,
        kc_tr_x=1.10, wp_star=15.0, hi0=0.48, wp_yield_factor=1.0, co2_sink_strength=0.5,
        p_exp_upper=0.20, p_exp_lower=0.65, f_shape_exp=5.0,
        p_sto_upper=0.65, f_shape_sto=2.5,
        p_sen_upper=0.70, f_shape_sen=2.5,
        gdd_cold_upper=14.0, t_heat_crit=35.0, t_heat_lethal=40.0,
        ece_lower=6.0, ece_upper=20.0,
    ),
    "rice": CropParams(
        name="rice", region="South Asian kharif rice (aerobic, non-ponded approximation)", photosynthesis="C3",
        t_base=8.0, t_upper=30.0,
        gdd_emergence=50.0, gdd_max_root=900.0, gdd_flowering=1150.0, gdd_flowering_duration=350.0,
        gdd_senescence=1500.0, gdd_maturity=1900.0,
        z_root_min=0.30, z_root_max=0.50,
        cc0=0.0600, ccx=0.95, cgc=0.0090, cdc=0.0070,
        kc_tr_x=1.10, wp_star=19.0, hi0=0.43, wp_yield_factor=1.0, co2_sink_strength=0.5,
        p_exp_upper=0.00, p_exp_lower=0.40, f_shape_exp=3.0,
        p_sto_upper=0.50, f_shape_sto=3.0,
        p_sen_upper=0.55, f_shape_sen=3.0,
        gdd_cold_upper=10.0, t_heat_crit=35.0, t_heat_lethal=40.0,
        ece_lower=3.0, ece_upper=11.5,
    ),
    "sorghum": CropParams(
        name="sorghum", region="Semi-arid tropical sorghum (Sahel / Deccan type)", photosynthesis="C4",
        t_base=8.0, t_upper=30.0,
        gdd_emergence=60.0, gdd_max_root=1100.0, gdd_flowering=1050.0, gdd_flowering_duration=200.0,
        gdd_senescence=1300.0, gdd_maturity=1600.0,
        z_root_min=0.30, z_root_max=1.80,
        cc0=0.0200, ccx=0.80, cgc=0.0120, cdc=0.0080,
        kc_tr_x=1.00, wp_star=33.7, hi0=0.45, wp_yield_factor=1.0, co2_sink_strength=0.0,
        p_exp_upper=0.15, p_exp_lower=0.65, f_shape_exp=3.0,
        p_sto_upper=0.75, f_shape_sto=3.0,
        p_sen_upper=0.75, f_shape_sen=3.0,
        gdd_cold_upper=12.0, t_heat_crit=40.0, t_heat_lethal=45.0,
        ece_lower=6.8, ece_upper=20.0,
    ),
}

SOIL_PRESETS: Dict[str, SoilParams] = {
    "silt_loam": SoilParams(name="silt_loam", theta_sat=0.46, theta_fc=0.31, theta_pwp=0.13,
                            ksat_mm_day=575.0, curve_number=61.0, rew_mm=10.0),
    "sandy_loam": SoilParams(name="sandy_loam", theta_sat=0.41, theta_fc=0.22, theta_pwp=0.10,
                             ksat_mm_day=1200.0, curve_number=46.0, rew_mm=8.0),
    "clay_loam": SoilParams(name="clay_loam", theta_sat=0.50, theta_fc=0.39, theta_pwp=0.23,
                            ksat_mm_day=125.0, curve_number=72.0, rew_mm=11.0),
}

#: Climatologies for ``generate_synthetic_weather`` matched to the crop presets.
#: t_mean/t_amp: annual mean and half-amplitude of daily mean temperature (degC);
#: dtr: mean diurnal temperature range; rain_prob: daily wet-day probability;
#: rain_mean_mm: mean wet-day depth (exponential distribution).
CLIMATE_PRESETS: Dict[str, Dict[str, float]] = {
    "maize": {"latitude": 42.0, "start_doy": 121, "t_mean": 11.5, "t_amp": 14.0, "dtr": 11.0,
              "rain_prob": 0.30, "rain_mean_mm": 10.0},
    "wheat": {"latitude": 36.8, "start_doy": 320, "t_mean": 18.5, "t_amp": 7.5, "dtr": 9.0,
              "rain_prob": 0.22, "rain_mean_mm": 8.0},
    "rice": {"latitude": 17.4, "start_doy": 170, "t_mean": 26.5, "t_amp": 4.0, "dtr": 8.0,
             "rain_prob": 0.50, "rain_mean_mm": 12.0},
    "sorghum": {"latitude": 13.5, "start_doy": 170, "t_mean": 29.0, "t_amp": 4.0, "dtr": 11.0,
                "rain_prob": 0.30, "rain_mean_mm": 12.0},
}

#: Default season length (days) for the preset climates.
SEASON_DAYS: Dict[str, int] = {"maize": 150, "wheat": 200, "rice": 120, "sorghum": 110}


# ---------------------------------------------------------------------------
# Deterministic, cross-language pseudo-random numbers (mulberry32)
# ---------------------------------------------------------------------------


class Mulberry32:
    """32-bit mulberry32 generator.

    Implemented bit-for-bit like the JavaScript version in ``index.html`` so that
    the same ``seed`` produces the same synthetic weather in Python and in the
    browser. (Python's ``random`` Mersenne Twister is not reproducible in JS.)
    """

    _MASK = 0xFFFFFFFF

    def __init__(self, seed: int) -> None:
        self.state = int(seed) & self._MASK

    @staticmethod
    def _imul(a: int, b: int) -> int:
        return (a * b) & 0xFFFFFFFF

    def random(self) -> float:
        self.state = (self.state + 0x6D2B79F5) & self._MASK
        t = self.state
        t = self._imul(t ^ (t >> 15), 1 | t)
        t = ((t + self._imul(t ^ (t >> 7), 61 | t)) & self._MASK) ^ t
        return ((t ^ (t >> 14)) & self._MASK) / 4294967296.0

    def normal(self) -> float:
        """Standard normal deviate (Box-Muller, cosine branch; consumes 2 uniforms)."""
        u1 = 1.0 - self.random()
        u2 = self.random()
        return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)


# ---------------------------------------------------------------------------
# Weather
# ---------------------------------------------------------------------------


def extraterrestrial_radiation(latitude_deg: float, doy: int) -> float:
    """Extraterrestrial radiation Ra (MJ m-2 d-1), FAO-56 Eqs. 21-25."""
    phi = math.radians(latitude_deg)
    dr = 1.0 + 0.033 * math.cos(2.0 * math.pi * doy / 365.0)
    delta = 0.409 * math.sin(2.0 * math.pi * doy / 365.0 - 1.39)
    x = -math.tan(phi) * math.tan(delta)
    ws = math.acos(min(1.0, max(-1.0, x)))
    ra = (24.0 * 60.0 / math.pi) * 0.0820 * dr * (
        ws * math.sin(phi) * math.sin(delta) + math.cos(phi) * math.cos(delta) * math.sin(ws)
    )
    return max(0.0, ra)


def hargreaves_eto(tmin: float, tmax: float, ra_mj: float) -> float:
    """Hargreaves-Samani reference ET (mm d-1), FAO-56 Eq. 52."""
    tmean = 0.5 * (tmin + tmax)
    return max(0.0, 0.0023 * 0.408 * ra_mj * (tmean + 17.8) * math.sqrt(max(0.0, tmax - tmin)))


def generate_synthetic_weather(
    n_days: Optional[int] = None,
    seed: int = 42,
    climate: Union[str, Mapping[str, float]] = "maize",
    rain_anomaly: float = 0.0,
    temp_anomaly: float = 0.0,
    drought_window: Optional[Tuple[int, int]] = None,
    drought_heat_anomaly: float = 0.0,
) -> List[WeatherDay]:
    """Stochastic daily weather from a simple climatology.

    Parameters
    ----------
    n_days:          season length (defaults to ``SEASON_DAYS[climate]`` or 160).
    seed:            mulberry32 seed; identical seeds give identical noise in every
                     scenario, so a baseline and an anomaly run differ *only* by the
                     imposed anomalies.
    climate:         a key of ``CLIMATE_PRESETS`` or a mapping with the same keys.
    rain_anomaly:    fractional change of every rain event (-0.3 = 30 % drier).
    temp_anomaly:    additive shift of Tmin and Tmax, degC.
    drought_window:  (first_day, last_day) inclusive, 0-based day indices with no rain.
    drought_heat_anomaly: extra degC added to Tmin/Tmax inside the drought window
                     (compound hot-dry event).

    ETo is computed with Hargreaves-Samani from Tmin/Tmax and extraterrestrial
    radiation, so temperature anomalies also raise evaporative demand.
    """
    if isinstance(climate, str):
        if climate not in CLIMATE_PRESETS:
            raise KeyError(f"unknown climate preset {climate!r}")
        clim = dict(CLIMATE_PRESETS[climate])
        default_days = SEASON_DAYS.get(climate, 160)
    else:
        clim = dict(climate)
        default_days = 160
    n = int(n_days) if n_days is not None else default_days
    rng = Mulberry32(seed)
    hemisphere = 1.0 if clim["latitude"] >= 0.0 else -1.0
    out: List[WeatherDay] = []
    for i in range(n):
        doy = (int(clim["start_doy"]) + i - 1) % 365 + 1
        # Always draw the same 6 uniforms per day so scenarios stay aligned.
        u_wet = rng.random()
        u_amt = rng.random()
        z_t = rng.normal()
        z_r = rng.normal()
        seasonal = math.sin(2.0 * math.pi * (doy - 105) / 365.0)
        tmean = clim["t_mean"] + hemisphere * clim["t_amp"] * seasonal + 1.5 * z_t + temp_anomaly
        dtr = max(2.0, clim["dtr"] + 1.0 * z_r)
        tmax = tmean + 0.5 * dtr
        tmin = tmean - 0.5 * dtr
        precip = 0.0
        if u_wet < clim["rain_prob"]:
            precip = -clim["rain_mean_mm"] * math.log(1.0 - u_amt)
        precip = max(0.0, precip * (1.0 + rain_anomaly))
        if drought_window is not None and drought_window[0] <= i <= drought_window[1]:
            precip = 0.0
            tmax += drought_heat_anomaly
            tmin += drought_heat_anomaly
        ra = extraterrestrial_radiation(clim["latitude"], doy)
        eto = hargreaves_eto(tmin, tmax, ra)
        out.append(WeatherDay(day=i, doy=doy, tmin=tmin, tmax=tmax, precip=precip, eto=eto))
    return out


def _as_weather(weather: Iterable[Union[WeatherDay, Mapping[str, Any]]]) -> List[WeatherDay]:
    days: List[WeatherDay] = []
    for i, w in enumerate(weather):
        if isinstance(w, WeatherDay):
            days.append(w)
        else:
            days.append(WeatherDay(
                day=int(w.get("day", i)), doy=int(w.get("doy", (i % 365) + 1)),
                tmin=float(w["tmin"]), tmax=float(w["tmax"]),
                precip=float(w.get("precip", 0.0)), eto=float(w["eto"]),
            ))
    return days


# ---------------------------------------------------------------------------
# Elementary process equations (pure functions)
# ---------------------------------------------------------------------------


def _clamp(x: float, lo: float, hi: float) -> float:
    return lo if x < lo else hi if x > hi else x


def growing_degree_days(tmin: float, tmax: float, t_base: float, t_upper: float) -> float:
    """Daily thermal time, AquaCrop Method 3. Eq. (2).

    Tmax is clamped to [t_base, t_upper]; Tmin is capped at t_upper only; the
    mean is floored at t_base.
    """
    tx = _clamp(tmax, t_base, t_upper)
    tn = min(tmin, t_upper)
    return max(0.5 * (tx + tn), t_base) - t_base


def water_stress_coefficient(d_rel: float, p_upper: float, p_lower: float, f_shape: float) -> float:
    """Non-linear stress coefficient Ks (Hsiao et al., 2009, Eq. 6). Eq. (12)."""
    if d_rel <= p_upper:
        return 1.0
    if d_rel >= p_lower:
        return 0.0
    s_rel = (d_rel - p_upper) / (p_lower - p_upper)
    if abs(f_shape) < 1e-9:
        return 1.0 - s_rel
    return _clamp(1.0 - (math.exp(s_rel * f_shape) - 1.0) / (math.exp(f_shape) - 1.0), 0.0, 1.0)


def cc_at_gdd(t: float, cco: float, cgc: float, ccx: float) -> float:
    """Canopy cover on the logistic growth curve t GDD after it left CCo. Eq. (15)."""
    cc = cco * math.exp(cgc * t)
    if cc > ccx / 2.0:
        cc = ccx - 0.25 * (ccx / cco) * ccx * math.exp(-cgc * t)
    return cc


def gdd_on_curve(cc: float, cco: float, ccx: float, cgc: float) -> float:
    """Thermal time on the growth curve (CCo, CGC, CCx) at which it reaches ``cc``;
    the inverse of :func:`cc_at_gdd`. Negative when ``cc`` is below CCo."""
    if cc <= ccx / 2.0:
        return math.log(cc / cco) / cgc
    return math.log(0.25 * ccx * ccx / cco / (ccx - cc)) / cgc


def gdd_final_canopy(c: "CropParams") -> float:
    """Thermal time after which the canopy can no longer expand (AquaCrop tFinalCCx). Eq. (16a).

    Determinate grain crops stop at mid-flowering; other crops at the start of senescence."""
    if c.determinate:
        return min(c.gdd_senescence, c.gdd_flowering + round(c.gdd_flowering_duration / 2.0))
    return c.gdd_senescence


def hi_buildup_parameters(hi_max_pct: int, gdd_yield_formation: float) -> Tuple[float, float, int, float]:
    """AquaCrop HI build-up curve for HI0 (%) reached ``gdd_yield_formation`` GDD after flowering.

    Returns (dHI/dt, HIGC, t_switch, dHI/dt of the linear phase). HIGC is the smallest
    logistic growth coefficient, in steps of 0.001, that brings HI within 2 % of HI0 by the
    end of yield formation (HarvestIndexGrowthCoefficient); t_switch is the last whole GDD
    at which continuing linearly with the current slope would not overshoot HI0
    (GetDaySwitchToLinear). Eq. (27).
    """
    hi_o = 1.0
    hi_max = float(hi_max_pct)
    dhidt = hi_max / gdd_yield_formation
    if hi_max <= hi_o:
        return dhidt, 0.0, 0, 0.0
    t = hi_max / dhidt
    higc = 0.002
    hi_var = hi_o * hi_max / (hi_o + (hi_max - hi_o) * math.exp(-higc * t))
    while hi_var <= 0.98 * hi_max:
        higc += 0.001
        hi_var = hi_o * hi_max / (hi_o + (hi_max - hi_o) * math.exp(-higc * t))
    if hi_var >= hi_max:
        higc -= 0.001
    t_max = int(round(hi_max / dhidt))
    ti, hi_m1 = 0, hi_o
    if t_max > 0:
        while True:
            ti += 1
            hi_i = hi_o * hi_max / (hi_o + (hi_max - hi_o) * math.exp(-higc * ti))
            hi_final = hi_i + (t_max - ti) * (hi_i - hi_m1)
            hi_m1 = hi_i
            if hi_final > hi_max or ti >= t_max:
                break
        t_switch = ti - 1
    else:
        t_switch = 0
    hi_i = hi_o * hi_max / (hi_o + (hi_max - hi_o) * math.exp(-higc * t_switch)) if t_switch > 0 else 0.0
    higc_lin = (hi_max - hi_i) / (t_max - t_switch) if t_max > t_switch else 0.0
    return dhidt, higc, t_switch, higc_lin


def harvest_index_day(t: float, hi_max_pct: int, higc: float, t_switch: int, higc_lin: float,
                      tuber: bool) -> Tuple[float, float]:
    """Reference harvest index (%) ``t`` GDD after the onset of flowering, and the fraction of
    the lag phase completed (AquaCrop HarvestIndexDay). Eq. (27)."""
    hi_o = 1.0
    hi_max = float(hi_max_pct)
    if t <= 0.0:
        return 0.0, 0.0
    if t < t_switch:
        lag = round(100.0 * t / t_switch) / 100.0
        hi = hi_o * hi_max / (hi_o + (hi_max - hi_o) * math.exp(-higc * t))
    else:
        lag = 1.0
        if tuber:
            hi = hi_o * hi_max / (hi_o + (hi_max - hi_o) * math.exp(-higc * t))
            if hi >= 0.9799 * hi_max:
                hi = hi_max
        else:
            hi = hi_o * hi_max / (hi_o + (hi_max - hi_o) * math.exp(-higc * t_switch))
            hi += higc_lin * (t - t_switch)
    hi = min(hi, hi_max)
    if hi <= hi_o + 0.4:
        hi = 0.0
    if hi_max - hi < 0.4:
        hi = hi_max
    return hi, lag


def smax_top_bottom(sx_top_q: float, sx_bot_q: float) -> Tuple[float, float]:
    """Maximum root water extraction at the top and bottom of the root zone from the
    quarter values, so that a linear profile keeps the quarter means (AquaCrop
    DeriveSmaxTopBottom). Eq. (20a)."""
    v1, v2 = sx_top_q, sx_bot_q
    if abs(v1 - v2) < 1e-6:
        return v1, v2
    if sx_top_q < sx_bot_q:
        v1, v2 = sx_bot_q, sx_top_q
    x = 3.0 * v2 / (v1 - v2)
    if x < 0.5:
        v11, v22 = (4.0 / 3.5) * v1, 0.0
    else:
        v11, v22 = (x + 3.5) * v1 / (x + 3.0), (x - 0.5) * v2 / x
    return (v11, v22) if sx_top_q > sx_bot_q else (v22, v11)


def _ks_linear(d_rel: float, p_up: float) -> float:
    """AquaCrop KsAny with shape factor 0 (a near-straight line from p_up to 1)."""
    if 1.0 - p_up < 0.0001:
        p_up = 1.0 - 0.0001
    x = (d_rel - p_up) / (1.0 - p_up)
    if x <= 1.2e-7:
        return 1.0
    if x >= 1.0:
        return 0.0
    return _clamp(1.0 - (math.exp(0.01 * x) - 1.0) / (math.exp(0.01) - 1.0), 0.0, 1.0)


def hi_multiplier_before_flowering(ratio_bm: float, hi_increase_pct: float) -> float:
    """HI multiplier for stress before flowering (AquaCrop BMRange/HImultiplier). Eq. (27d).

    ``ratio_bm`` is the biomass at flowering relative to its potential without water
    stress. Within a range below 1 that grows with ``hi_increase_pct`` the multiplier
    rises along a sine arc to 1 + dHI_pre/100 and falls back to 1 at ratio_bm = 1.
    """
    if hi_increase_pct <= 0.0:
        return 1.0
    rng = min(1.0, (math.log(hi_increase_pct) / 0.0562) / 100.0)
    r_ini, r_end = 1.0 - rng, 1.0
    r_max = r_ini + (2.0 / 3.0) * (r_end - r_ini)
    if ratio_bm <= r_ini or ratio_bm > r_end:
        return 1.0
    if ratio_bm <= r_max:
        x = 1.5 - (ratio_bm - r_ini) / (r_max - r_ini)
    else:
        x = 0.5 + (ratio_bm - r_max) / (r_end - r_max)
    return 1.0 + (1.0 + math.sin(math.pi * x)) * (hi_increase_pct / 200.0)


def hi_multiplier_after_flowering(at1: float, at2: float, tmax1: float, tmax2: float,
                                  a_on: bool, b_on: bool) -> float:
    """Combined multiplier of the leaf-growth (``at1``) and stomatal (``at2``) HI effects,
    each weighted by the length of its period (AquaCrop HItimesAT). Eq. (27g)."""
    if tmax2 <= 0.0 and tmax1 <= 0.0:
        return 1.0
    if tmax2 <= 0.0:
        return at1
    if tmax1 <= 0.0:
        return at2
    if not b_on:
        return at1
    if not a_on:
        return at2
    if tmax1 <= tmax2:
        return at2 * ((tmax1 * at1 + (tmax2 - tmax1)) / tmax2)
    return at1 * ((tmax2 * at2 + (tmax1 - tmax2)) / tmax1)


def natural_senescence_cc(cc_start: float, cdc: float, ccx: float, gdd_since_sen: float) -> float:
    """Late-season canopy decline (AquaCrop v7). Eq. (17a).

    CC = CC_start [1 - 0.05 (exp(3.33 CDC / (CCx + 2.29) * t) - 1)], with t the thermal
    time since the start of senescence and CC_start the canopy cover at that moment.
    """
    k = 3.33 * cdc / (ccx + 2.29)
    return max(0.0, cc_start * (1.0 - 0.05 * (math.exp(k * gdd_since_sen) - 1.0)))


def early_senescence_cc(cc_prev: float, cc_top: float, cdc_adj: float, dgdd: float) -> float:
    """One step of water-stress (early) canopy senescence (AquaCrop v7). Eq. (17b).

    The decline curve CC = CC_top [1 - 0.05 (exp(k t) - 1)], k = 3.33 CDC_adj / (CC_top + 2.29),
    starts from the canopy cover CC_top at the onset of each stress episode; the step
    finds the time on that curve that gives ``cc_prev`` and advances it by ``dgdd``.
    """
    if cdc_adj <= 0.0:
        return cc_prev
    if cc_top < 0.001:
        return 0.0
    k = 3.33 * cdc_adj / (cc_top + 2.29)
    frac = _clamp(cc_prev / cc_top, 0.0, 1.0)
    t = math.log(1.0 + (1.0 - frac) / 0.05) / k
    return max(0.0, cc_top * (1.0 - 0.05 * (math.exp(k * (t + dgdd)) - 1.0)))


def kc_tr_adjusted(kc_tr_x: float, kc_decline_pct: float, ccx_act: float, gdd: float,
                   gdd_full_canopy: float, gdd_maturity: float, co2_ppm: float) -> float:
    """Crop transpiration coefficient after ageing and CO2 effects (AquaCrop v7). Eq. (19a).

    After full canopy, KcTr,x declines along an exponential curve to a cumulative
    ``kc_decline_pct`` % (times the largest canopy cover) at maturity; above 369.41 ppm
    it falls by 5 % per (550 - 369.41) ppm (stomatal closure under elevated CO2).
    """
    kc = kc_tr_x
    if gdd > gdd_full_canopy and gdd_maturity > gdd_full_canopy:
        t_rel = min(1.0, (gdd - gdd_full_canopy) / (gdd_maturity - gdd_full_canopy))
        kc -= (math.exp(t_rel) - 1.0) / (math.e - 1.0) * (kc_decline_pct / 100.0) * ccx_act
    if co2_ppm > CO2_REF_PPM:
        kc *= 1.0 - 0.05 * (co2_ppm - CO2_REF_PPM) / (550.0 - CO2_REF_PPM)
    return max(0.0, kc)


def gdd_to_full_canopy(c: "CropParams") -> float:
    """Thermal time from sowing until CC reaches 0.98 CCx without stress (AquaCrop)."""
    if c.cgc <= 0.0 or c.cc0 <= 0.0 or c.cc0 >= c.ccx:
        return c.gdd_emergence
    g = c.gdd_emergence + round(math.log((0.25 * c.ccx * c.ccx / c.cc0) / (0.02 * c.ccx)) / c.cgc)
    return min(g, c.gdd_maturity)


def adjust_p_to_eto(p: float, eto: float) -> float:
    """Depletion threshold adjusted to evaporative demand (FAO-56 / AquaCrop). Eq. (12b).

    p_adj = p + 0.04 (5 - ETo) log10(10 - 9 p), clipped to [0, 1]. Thresholds rise
    when ETo < 5 mm/d (the crop tolerates more depletion) and fall when ETo > 5 mm/d.
    A threshold of 1 is unchanged.
    """
    return _clamp(p + 0.04 * (5.0 - eto) * math.log10(10.0 - 9.0 * p), 0.0, 1.0)


def cold_stress_coefficient(gdd_day: float, gdd_cold_upper: float) -> float:
    """Cold transpiration stress Ks,cold from daily thermal time. Eq. (13)."""
    if gdd_cold_upper <= 0.0:
        return 1.0
    return water_stress_coefficient(1.0 - gdd_day / gdd_cold_upper, 0.0, 1.0, COLD_SHAPE)


def salinity_stress_coefficient(ece: float, ece_lower: float, ece_upper: float) -> float:
    """Osmotic salinity stress Ks,salt, linear between ECe thresholds. Eq. (14)."""
    if ece <= ece_lower:
        return 1.0
    if ece >= ece_upper:
        return 0.0
    return 1.0 - (ece - ece_lower) / (ece_upper - ece_lower)


def heat_pollination_coefficient(tmax: float, t_crit: float, t_lethal: float) -> float:
    """Daily pollination success under heat, Ks,pol. Eq. (26)."""
    if tmax <= t_crit:
        return 1.0
    if tmax >= t_lethal:
        return 0.0
    return 1.0 - (tmax - t_crit) / (t_lethal - t_crit)


def co2_wp_factor(co2_ppm: float, sink_strength: float) -> float:
    """CO2 adjustment of WP* relative to 369.41 ppm (Vanuytrecht et al., 2012). Eq. (22b)."""
    w = _clamp(1.0 - (550.0 - co2_ppm) / (550.0 - CO2_REF_PPM), 0.0, 1.0)
    b = (1.0 - w) * CO2_B_STED + w * (sink_strength * CO2_B_STED + (1.0 - sink_strength) * CO2_B_FACE)
    return (co2_ppm / CO2_REF_PPM) / (1.0 + (co2_ppm - CO2_REF_PPM) * b)


def micro_advection_cc(cc: float) -> float:
    """CC* = 1.72 CC - CC^2 + 0.30 CC^3 (Raes et al., 2009, Eq. 3.31). Eq. (18)."""
    return _clamp(1.72 * cc - cc * cc + 0.30 * cc ** 3, 0.0, 1.0)


def drainage_tau(ksat_mm_day: float) -> float:
    """Drainage characteristic tau = 0.0866 Ksat^0.35 (Raes et al., 2009, Eq. 3.15)."""
    return _clamp(0.0866 * ksat_mm_day ** 0.35, 0.0, 1.0)


def soil_evaporation_kr(w_rel: float) -> float:
    """Stage-2 evaporation reduction coefficient Kr = (exp(f_K W_rel) - 1)/(exp(f_K) - 1). Eq. (22b)."""
    if w_rel <= 0.00001:
        return 0.0
    if w_rel >= 0.99999:
        return 1.0
    return (math.exp(EVAP_DECLINE_FK * w_rel) - 1.0) / (math.exp(EVAP_DECLINE_FK) - 1.0)


def potential_evaporation(eto: float, cc: float, cc_star: float, ccx: float, ccx_act: float,
                          cc_evap_late_pct: float, late_season: bool, evap_limit_on: bool,
                          crop_on: bool) -> float:
    """AquaCrop potential soil evaporation before mulch and wetted-surface effects. Eqs. (21)-(21a).

    E_pot = Kex (1 - CC*) ETo. While the crop is in the field, a withered canopy still shades the
    soil: E_pot is capped at Kex ETo (1 - CCx,withered f_late) once water-stress senescence has
    occurred, and in the late season it is reduced by CCx f_late M, M rising from 0 at CC = CCx to 1
    at CC = CCx/2, and kept between Kex (1 - CCx*) ETo and that cap.
    """
    e_pot = KEX * (1.0 - cc_star) * eto
    if not crop_on:
        return e_pot
    f_late = cc_evap_late_pct / 100.0
    e_max = KEX * eto * (1.0 - ccx_act * f_late)
    if late_season and ccx > 1e-7:
        if cc > ccx / 2.0:
            mult = 0.0 if cc > ccx else (ccx - cc) / (ccx / 2.0)
        else:
            mult = 1.0
        e_pot *= 1.0 - ccx * f_late * mult
        e_min = max(0.0, KEX * (1.0 - 1.72 * ccx + ccx * ccx - 0.30 * ccx ** 3) * eto)
        e_pot = min(max(e_pot, e_min), e_max)
    if evap_limit_on:
        e_pot = min(e_pot, e_max)
    return e_pot


def curve_number_runoff(precip: float, cn_ii: float, w_rel_top: float) -> float:
    """AquaCrop curve-number runoff with antecedent-moisture correction. Eqs. (6)-(8).

    CN_I and CN_III follow AquaCrop's polynomials in CN_II (DetermineCNIandIII); the
    day's CN is interpolated linearly between them by the weighted relative wetness
    of the top 0.30 m and rounded to an integer; the initial abstraction is 5 % of S.
    """
    if precip <= RUNOFF_MIN_RAIN_MM:
        return 0.0
    cn2 = round(cn_ii)
    cn1 = min(100, max(1, round(0.507 * cn2 - 0.00374 * cn2 ** 2 + 0.0000867 * cn2 ** 3)))
    cn3 = min(100, max(1, round(2.33 * cn2 - 0.0209 * cn2 ** 2 + 0.000076 * cn2 ** 3)))
    cn3 = max(cn3, cn2)
    w = _clamp(w_rel_top, 0.0, 1.0)
    cn = _clamp(float(round(cn1 + (cn3 - cn1) * w)), 1.0, 100.0)
    s = 25400.0 / cn - 254.0
    ia = CN_LAMBDA * s
    if precip <= ia:
        return 0.0
    return (precip - ia) ** 2 / (precip - ia + s)


def cn_wetness_weights(dz: float, n: int, depth: float = 0.30) -> list:
    """AquaCrop weighting factors of the compartments in the top ``depth`` m for the
    relative wetness used by the curve number: w(z) = 1.016 (1 - exp(-4.16 z / depth))."""
    out, prev, cum = [], 0.0, 0.0
    for _ in range(n):
        if cum >= depth:
            out.append(0.0)
            continue
        cum = min(cum + dz, depth)
        wx = 1.016 * (1.0 - math.exp(-4.16 * cum / depth))
        out.append(_clamp(wx - prev, 0.0, 1.0))
        prev = wx
    return out


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------


@dataclass
class SimulationResult:
    """Daily trajectories (list of dicts) and a season summary (dict)."""

    daily: List[Dict[str, Any]]
    summary: Dict[str, Any]

    def to_dict(self) -> Dict[str, Any]:
        return {"daily": self.daily, "summary": self.summary}

    def to_json(self, **kwargs: Any) -> str:
        return json.dumps(self.to_dict(), **kwargs)


# ---------------------------------------------------------------------------
# Engine
# ---------------------------------------------------------------------------


class OpenAquaCropEngine:
    """Daily AquaCrop-type crop-water productivity engine.

    Parameters
    ----------
    crop:            preset name or ``CropParams``.
    soil:            preset name or ``SoilParams``.
    management:      ``ManagementOptions`` (default rainfed, no mulch, no stress).
    co2_ppm:         atmospheric [CO2], ppm.
    initial_rel_wc:  initial water content of every compartment as a fraction of
                     the PWP->FC range (1.0 = field capacity, 0.0 = wilting point).
    n_compartments:  number of soil compartments L (default 10).
    initial_theta:   optional explicit initial volumetric water content of each
                     compartment (length ``n_compartments``, m3 m-3); overrides
                     ``initial_rel_wc``. Each value must lie in
                     [0.5 * theta_PWP, theta_SAT]. Used to carry soil water over
                     between seasons or to impose a measured profile.
    """

    def __init__(
        self,
        crop: Union[str, CropParams] = "maize",
        soil: Union[str, SoilParams] = "silt_loam",
        management: Optional[ManagementOptions] = None,
        co2_ppm: float = CO2_REF_PPM,
        initial_rel_wc: float = 1.0,
        n_compartments: int = N_COMPARTMENTS,
        initial_theta: Optional[Sequence[float]] = None,
    ) -> None:
        self.crop: CropParams = CROP_PRESETS[crop] if isinstance(crop, str) else crop
        self.soil: SoilParams = SOIL_PRESETS[soil] if isinstance(soil, str) else soil
        self.management: ManagementOptions = management or ManagementOptions()
        self.co2_ppm = float(co2_ppm)
        if not 0.0 <= initial_rel_wc <= 1.0:
            raise ValueError("initial_rel_wc must lie in [0, 1]")
        self.initial_rel_wc = float(initial_rel_wc)
        if n_compartments < 1:
            raise ValueError("n_compartments must be >= 1")
        self.n = int(n_compartments)
        self.dz = self.soil.z_max_m / self.n  # compartment thickness, m
        self.z_root_max = min(self.crop.z_root_max, self.soil.z_max_m)
        self.tau = drainage_tau(self.soil.ksat_mm_day)
        self.initial_theta: Optional[List[float]] = None
        if initial_theta is not None:
            prof = [float(x) for x in initial_theta]
            if len(prof) != self.n:
                raise ValueError(f"initial_theta needs {self.n} values, got {len(prof)}")
            lo, hi = 0.5 * self.soil.theta_pwp, self.soil.theta_sat
            if any(not lo - 1e-12 <= x <= hi + 1e-12 for x in prof):
                raise ValueError(f"initial_theta values must lie in [{lo}, {hi}]")
            self.initial_theta = [_clamp(x, lo, hi) for x in prof]

    # -- geometry helpers ----------------------------------------------------

    def _overlap(self, l: int, z_top: float, z_bot: float) -> float:
        """Length (m) of compartment l that lies inside [z_top, z_bot]."""
        a = l * self.dz
        b = (l + 1) * self.dz
        return max(0.0, min(b, z_bot) - max(a, z_top))

    def _layer_water(self, theta: Sequence[float], z: float) -> float:
        """Water (mm) held in the top ``z`` m of the profile."""
        w, ztot = 0.0, 0.0
        for th in theta:
            if ztot >= z - 1e-9:
                break
            frac = min(1.0, (z - ztot) / self.dz)
            w += 1000.0 * th * frac * self.dz
            ztot += frac * self.dz
        return w

    def _extract_evaporation(self, theta: List[float], amount: float, z: float) -> float:
        """Remove up to ``amount`` mm from the top ``z`` m, top down, down to air-dry (0.5 PWP)."""
        lost, ztot, vol = 0.0, 0.0, self.dz * 1000.0
        theta_dry = 0.5 * self.soil.theta_pwp
        for l in range(self.n):
            frac = min(1.0, (z - ztot) / self.dz)
            still = amount - lost
            avail = (theta[l] - theta_dry) * vol * frac
            if avail > 0.0 and still > 0.0:
                take = min(avail, still)
                theta[l] -= take / vol
                lost += take
            ztot += frac * self.dz
            if amount - lost < 1e-6 or ztot >= 0.999999 * z:
                break
        return lost

    def _evap_w_rel(self, theta: Sequence[float], z: float, start_pct: int) -> float:
        """Relative water content of the evaporating layer between air-dry and its upper limit."""
        s = self.soil
        w_sat = 1000.0 * s.theta_sat * z
        w_fc = 1000.0 * s.theta_fc * z
        w_up = start_pct / 100.0 * (w_sat - (w_fc - s.rew_mm)) + (w_fc - s.rew_mm)
        w_lo = 1000.0 * s.theta_pwp * z / 2.0
        return (self._layer_water(theta, z) - w_lo) / (w_up - w_lo)

    def _stage2_start(self, theta: Sequence[float]) -> int:
        """Relative wetness (%) of the top 0.15 m when Stage 2 starts (AquaCrop EvapStartStg2)."""
        s = self.soil
        w_sat = 1000.0 * s.theta_sat * Z_EVAP_M
        w_fc = 1000.0 * s.theta_fc * Z_EVAP_M
        x = self._layer_water(theta, Z_EVAP_M) - (w_fc - s.rew_mm)
        if x <= 1e-7:
            return 0
        return int(round(100.0 * x / (w_sat - (w_fc - s.rew_mm))))

    def root_depth(self, gdd: float) -> float:
        """Unstressed rooting depth after ``gdd`` GDD from sowing (AquaCrop). Eq. (3)."""
        c = self.crop
        if c.z_root_min >= c.z_root_max or gdd >= c.gdd_max_root:
            return min(c.z_root_max, self.z_root_max)
        z_ini = ROOT_ZINI_FRACTION * c.z_root_min
        t0 = c.gdd_emergence / 2.0
        if c.gdd_max_root <= t0:
            zr = z_ini + (c.z_root_max - z_ini) * max(0.0, gdd) / c.gdd_max_root
        elif gdd <= t0:
            zr = z_ini
        else:
            shape = int(round(10.0 * c.root_shape))
            zr = z_ini + (c.z_root_max - z_ini) * ((gdd - t0) / (c.gdd_max_root - t0)) ** (10.0 / shape)
        return min(max(zr, c.z_root_min), self.z_root_max)

    def _root_clock(self, zr: float) -> float:
        """GDD at which the unstressed curve of Eq. (3) reaches ``zr`` (its inverse)."""
        c = self.crop
        z_ini = ROOT_ZINI_FRACTION * c.z_root_min
        t0 = c.gdd_emergence / 2.0
        shape = int(round(10.0 * c.root_shape))
        zf = ((zr - z_ini) / (c.z_root_max - z_ini)) ** (shape / 10.0)
        return zf * (c.gdd_max_root - t0) + t0

    def deepen_roots(self, zr_prev: float, gdd: float, dgdd: float, theta: Sequence[float],
                     tr_ratio: Optional[float]) -> float:
        """Root deepening of one day under stress (AquaCrop AdjustedRootingDepth). Eq. (3b).

        The root clock restarts from the time at which the unstressed curve reaches
        yesterday's depth; the increment is reduced by yesterday's Tr/Tr,pot and by a dry
        soil at the root front, and roots never retreat."""
        c = self.crop
        z_ini = ROOT_ZINI_FRACTION * c.z_root_min
        t_prev, t_now = gdd - dgdd, gdd
        if c.z_root_min < c.z_root_max and zr_prev > z_ini:
            t_zmin = c.gdd_emergence
            if c.gdd_max_root > c.gdd_emergence / 2.0:
                t_zmin = self._root_clock(c.z_root_min)
            if gdd > t_zmin:
                t_prev = self._root_clock(zr_prev)
                t_now = min(t_prev + dgdd, gdd)
        dz = self.root_depth(t_now) - self.root_depth(t_prev)
        if tr_ratio is not None and tr_ratio < 1.0:
            dz *= (math.exp(tr_ratio * ROOT_KS_SHAPE) - 1.0) / (math.exp(ROOT_KS_SHAPE) - 1.0)
        if dz > 0.001:
            s = self.soil
            p_zexp = c.p_sto_upper + (1.0 - c.p_sto_upper) / 2.0
            l = min(self.n - 1, max(0, int(math.ceil((zr_prev + dz) / self.dz - 1e-9)) - 1))
            taw_l = s.theta_fc - s.theta_pwp
            if theta[l] < s.theta_fc - p_zexp * taw_l:
                if theta[l] <= s.theta_pwp:
                    dz = 0.0
                else:
                    dz *= water_stress_coefficient((s.theta_fc - theta[l]) / taw_l, p_zexp, 1.0, c.f_shape_sto)
        return max(zr_prev, zr_prev + dz)

    def _root_zone(self, theta: Sequence[float], zr: float) -> Tuple[float, float]:
        """Total available water TAW and depletion Dr (mm) in the root zone. Eqs. (10)-(11)."""
        s = self.soil
        taw = 0.0
        dr = 0.0
        for l in range(self.n):
            f = self._overlap(l, 0.0, zr) * 1000.0
            if f <= 0.0:
                continue
            taw += (s.theta_fc - s.theta_pwp) * f
            dr += (s.theta_fc - theta[l]) * f
        return taw, max(0.0, dr)

    def _extract_transpiration(self, theta: List[float], zr: float, tr_pot: float, p_sto: float,
                               scor: float) -> float:
        """Root water uptake compartment by compartment (AquaCrop calculate_transpiration).
        Eqs. (20)-(20c). Removes the water from ``theta`` and returns the transpiration (mm)."""
        c, s = self.crop, self.soil
        vol = self.dz * 1000.0
        taw_c = s.theta_fc - s.theta_pwp
        # root-zone limit: linear Ks below the stomatal threshold, Eq. (20b)
        z_lim = zr
        taw, dr = self._root_zone(theta, zr)
        d_rel = dr / taw if taw > 0.0 else 0.0
        if zr > Z_TOP_SWC_M:
            taw_top, dr_top = self._root_zone(theta, Z_TOP_SWC_M)
            if taw_top > 0.0 and dr_top / taw_top < d_rel:
                z_lim, taw, dr, d_rel = Z_TOP_SWC_M, taw_top, dr_top, dr_top / taw_top
        red = 1.0
        if taw > 0.0:
            w_fc = 1000.0 * s.theta_fc * z_lim
            w_thresh = w_fc - p_sto * taw
            if w_fc - dr < 0.999 * w_thresh:
                red = _ks_linear(d_rel, p_sto)
        tr_max = red * tr_pot
        if tr_max <= 0.0:
            return 0.0
        # sink terms: roots fraction W, maximum extraction Smax and water-content factor alpha
        sx_top, sx_bot = smax_top_bottom(c.sx_top_q, c.sx_bot_q)
        theta_crit = s.theta_fc - p_sto * taw_c
        major = [0.0] * self.n
        minor_w = [0.0] * self.n
        s_bot_c = sx_top
        cum = 0.0
        for l in range(self.n):
            wf = self._overlap(l, 0.0, zr) / self.dz
            if wf <= 0.0:
                break
            s_top_c = s_bot_c
            cum += self.dz
            if cum <= zr:
                s_bot_c = sx_bot * scor + (sx_top - sx_bot * scor) * (zr - cum) / zr
            else:
                s_bot_c = sx_bot * scor
            smax = min(0.06, (s_top_c + s_bot_c) / 2.0)
            if theta[l] >= theta_crit:
                alfa = 1.0
            elif theta[l] > s.theta_pwp:
                alfa = water_stress_coefficient((s.theta_fc - theta[l]) / taw_c, p_sto, 1.0, c.f_shape_sto)
            else:
                alfa = 0.0
            major[l] = vol * alfa * wf * smax
            if wf > 1e-5:
                minor_w[l] = vol * wf * smax
        tot_w = sum(minor_w)
        if tot_w <= 0.0:
            return 0.0
        transp, residue = 0.0, 0.0
        for l in range(self.n):
            minor = tr_max * minor_w[l] / tot_w
            want = tr_max - transp
            if minor <= 1e-5 or want <= 1e-5:
                continue
            if minor < major[l]:
                if minor + residue > major[l]:
                    residue -= major[l] - minor
                    sink = major[l]
                else:
                    sink = minor + residue
                    residue = 0.0
            else:
                sink = major[l]
                residue += minor - major[l]
            # never below wilting point (the bound of Eq. 30)
            sink = max(0.0, min(sink, want, (theta[l] - s.theta_pwp) * vol))
            theta[l] -= sink / vol
            transp += sink
        return transp

    def _stress_depletion(self, theta: Sequence[float], zr: float) -> float:
        """Relative depletion that drives the stresses: the root zone, or the top soil when
        that is relatively wetter. Eq. (11b)."""
        taw, dr = self._root_zone(theta, zr)
        d_rel = dr / taw if taw > 0.0 else 0.0
        if zr > Z_TOP_SWC_M:
            taw_top, dr_top = self._root_zone(theta, Z_TOP_SWC_M)
            if taw_top > 0.0:
                d_rel = min(d_rel, dr_top / taw_top)
        return d_rel

    def _cc_no_stress(self, gdd: float) -> float:
        """Canopy cover without any stress after ``gdd`` GDD from sowing (Eqs. 14-15, 17a)."""
        c = self.crop
        if gdd < c.gdd_emergence:
            return 0.0
        if gdd < c.gdd_senescence:
            return min(c.ccx, cc_at_gdd(gdd - c.gdd_emergence, c.cc0, c.cgc, c.ccx))
        cc_sen = min(c.ccx, cc_at_gdd(c.gdd_senescence - c.gdd_emergence, c.cc0, c.cgc, c.ccx))
        return natural_senescence_cc(cc_sen, c.cdc, c.ccx, gdd - c.gdd_senescence)


    def storage(self, theta: Sequence[float]) -> float:
        """Total profile water storage, mm."""
        return sum(theta) * self.dz * 1000.0

    # -- main loop -------------------------------------------------------------

    def simulate(self, weather: Iterable[Union[WeatherDay, Mapping[str, Any]]],
                 record_theta: bool = False) -> SimulationResult:
        """Run the daily model over ``weather`` (day 0 = sowing)."""
        days = _as_weather(weather)
        c, s, m = self.crop, self.soil, self.management
        n, dz = self.n, self.dz
        vol = dz * 1000.0  # mm of water per unit theta in one compartment
        if self.initial_theta is not None:
            theta = list(self.initial_theta)
        else:
            theta = [s.theta_pwp + self.initial_rel_wc * (s.theta_fc - s.theta_pwp)] * n
        theta_min = 0.5 * s.theta_pwp
        f_co2 = co2_wp_factor(self.co2_ppm, c.co2_sink_strength)
        gdd_full = gdd_to_full_canopy(c)
        f_fert = 1.0 - m.fertility_stress
        ks_salt = salinity_stress_coefficient(m.ece_dsm, c.ece_lower, c.ece_upper)
        mulch_factor = 1.0 - MULCH_ALPHA * m.mulch_cover
        cn_weights = cn_wetness_weights(dz, n, Z_CN_M)

        gdd = 0.0
        cc = 0.0
        ccx_act = 0.0
        biomass = 0.0  # g m-2
        k_pol = 1.0
        hi = 0.0
        emerged = False
        matured = False
        canopy_dead = False
        sen_on = False  # inside a water-stress senescence episode
        protected = False  # seedling protected from senescence until CC > 1.25 CC0
        cc_top = 0.0  # canopy cover at the onset of that episode
        sum_eto_stress = 0.0  # ETo summed while the canopy is held dormant at CC0
        cc_late: Optional[float] = None  # canopy cover when late-season senescence starts
        gdd_final = gdd_final_canopy(c)  # end of canopy expansion
        cco_adj = c.cc0  # starting point of the (stretched) growth curve
        ccx_adj: Optional[float] = None  # canopy cover the stretched curve reaches at gdd_final
        germinated = not c.sown  # transplanted crops need no germination
        maturity_day: Optional[int] = None
        w_surf = 0.0  # Stage-1 readily evaporable water store, mm
        evap_z = Z_EVAP_M  # current depth of the Stage-2 evaporating layer, m
        stage2_start = self._stage2_start(theta)  # wetness (%) of the top 0.15 m at the start of Stage 2
        entire_surface = True  # whole soil surface wet (False after a partial-wetting irrigation)
        evap_limit_on = False  # water-stress senescence has occurred: withered canopy limits E_pot
        prev_evap = 0.0
        prev_et_pot = 0.0
        zr_prev: Optional[float] = None  # rooting depth of the previous day
        prev_tr = prev_tr_pot = 0.0  # transpiration and its potential, previous day
        root_scor = 1.0  # root-density correction of the sink when deepening was restricted
        fl_start = c.gdd_flowering
        hi_max_pct = int(round(100.0 * c.hi0))
        gdd_yf = c.gdd_yield_formation if c.gdd_yield_formation else c.gdd_maturity - c.gdd_flowering
        gdd_yf = float(max(1, int(round(gdd_yf))))
        _, higc, t_switch, higc_lin = hi_buildup_parameters(hi_max_pct, gdd_yf)
        hi_final_pct = float(hi_max_pct)  # HI0 unless the canopy dies during yield formation
        gdd_at_flowering: Optional[float] = None
        # water-stress adjustment of HI, Eqs. (27d)-(27g)
        biomass_unlim = 0.0  # biomass without water stress, up to flowering
        ccx_wither_pot = 0.0
        hi_bef: Optional[float] = None
        scor_at1 = scor_at2 = 0.0
        hi_at1 = hi_at2 = 1.0
        hi_mult = 1.0
        hi_tmax1 = (c.gdd_flowering_duration / 2.0 if c.determinate
                    else c.gdd_senescence - c.gdd_flowering)
        hi_tmax2 = gdd_yf
        fl_end = c.gdd_flowering + c.gdd_flowering_duration

        tot = {"precip": 0.0, "irrigation": 0.0, "runoff": 0.0, "deep_percolation": 0.0,
               "evaporation": 0.0, "transpiration": 0.0, "transpiration_pot": 0.0, "eto": 0.0}
        max_err = 0.0
        theta_lo_seen = min(theta)
        theta_hi_seen = max(theta)
        heat_days = 0
        stress_sto_sum = 0.0
        active_days = 0
        daily: List[Dict[str, Any]] = []

        for w in days:
            s0 = self.storage(theta)
            crop_active = not matured

            # 1. Thermal time ------------------------------------------------------
            dgdd = growing_degree_days(w.tmin, w.tmax, c.t_base, c.t_upper)
            gdd_prev = gdd
            if crop_active:
                gdd += dgdd
                if not emerged and gdd >= c.gdd_emergence:
                    emerged = True
                    cc = c.cc0
                    ccx_act = c.cc0
                    protected = True
            if zr_prev is None:
                zr = self.root_depth(gdd)
            elif crop_active and germinated and not canopy_dead:
                tr_ratio = prev_tr / prev_tr_pot if prev_tr_pot > 0.0 else None
                zr = self.deepen_roots(zr_prev, gdd, dgdd, theta, tr_ratio)
                # denser roots when deepening was restricted: extraction stays as for Zr,x, Eq. (20a)
                zr_free = self.root_depth(gdd)
                if round(zr * 1000) < round(zr_free * 1000) and zr > 0.0:
                    sxt, sxb = smax_top_bottom(c.sx_top_q, c.sx_bot_q)
                    root_scor = ((2.0 * (zr_free / zr) * ((sxt + sxb) / 2.0) - sxt) / sxb) if sxb > 0.0 else 1.0
                    if tot["transpiration_pot"] > 0.0:
                        root_scor = max(1.0, root_scor * tot["transpiration"] / tot["transpiration_pot"])
                else:
                    root_scor = 1.0
            else:
                zr = zr_prev

            # 2. Irrigation decision (start-of-day state) -----------------------------
            irr = 0.0
            if crop_active and m.irrigation != "rainfed":
                taw0, dr0 = self._root_zone(theta, zr)
                if m.irrigation == "net_requirement":
                    if taw0 > 0.0 and dr0 > m.net_irrigation_threshold * taw0:
                        irr = dr0
                elif m.irrigation == "deficit_50":
                    irr = min(0.5 * prev_et_pot, dr0)

            # 3. Runoff (rain only) and infiltration -------------------------------------
            w_top = 0.0
            for l in range(n):
                if cn_weights[l] > 0.0:
                    w_top += cn_weights[l] * (max(theta[l], s.theta_pwp) - s.theta_pwp) / (s.theta_fc - s.theta_pwp)
            runoff = curve_number_runoff(w.precip, s.curve_number, w_top)
            infl = w.precip - runoff + irr
            if infl > s.ksat_mm_day:  # infiltration-excess runoff
                runoff += infl - s.ksat_mm_day
                infl = s.ksat_mm_day

            # 4. Infiltration + exponential gravity drainage cascade -----------------------
            theta[0] += infl / vol
            flux = 0.0  # mm passed downward into compartment l
            for l in range(n):
                theta[l] += flux / vol
                th = theta[l]
                if th > s.theta_fc:
                    if th >= s.theta_sat:
                        d_theta = self.tau * (s.theta_sat - s.theta_fc)
                    else:
                        d_theta = (self.tau * (s.theta_sat - s.theta_fc)
                                   * (math.exp(th - s.theta_fc) - 1.0)
                                   / (math.exp(s.theta_sat - s.theta_fc) - 1.0))
                    d_theta = max(d_theta, th - s.theta_sat)  # never exceed saturation
                    d_theta = min(d_theta, th - s.theta_fc)  # never drain below FC
                    new_th = s.theta_sat if th - d_theta > s.theta_sat else th - d_theta
                    flux = (th - new_th) * vol
                    theta[l] = new_th
                else:
                    flux = 0.0
            deep_perc = flux

            # 4b. Germination: a sown crop's thermal clock waits for a moist seedbed. Eq. (2b)
            if crop_active and not germinated:
                z_germ = min(c.z_root_min, self.z_root_max)
                w_act = w_fc = w_wp = 0.0
                for l in range(n):
                    f = self._overlap(l, 0.0, z_germ)
                    w_act += theta[l] * f
                    w_fc += s.theta_fc * f
                    w_wp += s.theta_pwp * f
                if w_act < w_wp + (w_fc - w_wp) * GERMINATION_TAW_FRACTION:
                    gdd = 0.0
                    emerged = False
                    cc = 0.0
                    ccx_act = 0.0
                    protected = False
                    zr = self.root_depth(gdd)
                else:
                    germinated = True

            # 5. Water stress coefficients (post-infiltration root zone) --------------------
            taw, dr = self._root_zone(theta, zr)
            d_rel = dr / taw if taw > 0.0 else 0.0
            d_rel_stress = self._stress_depletion(theta, zr)
            if c.p_eto_adjust:
                p_exp_up = adjust_p_to_eto(c.p_exp_upper, w.eto)
                p_exp_lo = adjust_p_to_eto(c.p_exp_lower, w.eto)
                p_sto_up = adjust_p_to_eto(c.p_sto_upper, w.eto)
                p_sen_up = min(adjust_p_to_eto(c.p_sen_upper, w.eto), 0.98)
            else:
                p_exp_up, p_exp_lo = c.p_exp_upper, c.p_exp_lower
                p_sto_up, p_sen_up = c.p_sto_upper, c.p_sen_upper
            ks_exp = water_stress_coefficient(d_rel_stress, p_exp_up, p_exp_lo, c.f_shape_exp)
            ks_sto = water_stress_coefficient(d_rel_stress, p_sto_up, 1.0, c.f_shape_sto)
            ks_sen = water_stress_coefficient(d_rel_stress, p_sen_up, 1.0, c.f_shape_sen)
            ks_cold = cold_stress_coefficient(dgdd, c.gdd_cold_upper)

            # 6. Green canopy cover ---------------------------------------------------------
            if emerged and crop_active and not canopy_dead:
                if protected and cc > 1.25 * c.cc0:
                    protected = False
                # once an episode has started, senescence continues down to a threshold
                # lowered by beta (AquaCrop Beta = 12 %), Eq. (17d)
                p_sen_trigger = p_sen_up * (1.0 - SEN_BETA) if (sen_on and c.p_eto_adjust) else p_sen_up
                stressed = d_rel_stress > p_sen_trigger and not protected
                if not stressed:
                    sen_on = False
                    sum_eto_stress = 0.0
                cc_prev = cc
                if gdd < gdd_final and not stressed:
                    # canopy expansion along a curve stretched to gdd_final, Eqs. (15)-(16b)
                    cc_pot = min(c.ccx, cc_at_gdd(gdd - c.gdd_emergence, c.cc0, c.cgc, c.ccx))
                    if cc_prev <= cco_adj or (protected and cc_prev <= 1.25 * c.cc0):
                        if protected:
                            cc = cc_pot
                        else:
                            cc = cco_adj * math.exp(c.cgc * dgdd)
                    elif cc_prev < 0.97999 * c.ccx:
                        cgc_adj = c.cgc * ks_exp * ks_salt
                        if cgc_adj > 0.0:
                            t_now = gdd_on_curve(cc_prev, cco_adj, c.ccx, cgc_adj)
                            if t_now > 0.0:
                                ccx_adj = cc_at_gdd(t_now + (gdd_final - gdd) + dgdd, cco_adj, cgc_adj, c.ccx)
                                if abs(cc_prev - 0.97999 * c.ccx) < 0.001:
                                    cc = cc_pot
                                elif cc_prev >= ccx_adj:
                                    cc = cc_prev
                                else:
                                    t_adj = gdd_on_curve(cc_prev, cco_adj, ccx_adj, cgc_adj)
                                    cc = cc_prev if t_adj < 0.0 else cc_at_gdd(t_adj + dgdd, cco_adj, cgc_adj,
                                                                                ccx_adj)
                            else:
                                cc = cc_prev
                        else:
                            cc = cc_prev
                            cco_adj = c.cc0 if cc > cco_adj else cc
                    else:
                        cc = cc_pot
                        cco_adj = c.cc0
                    cc = min(cc, c.ccx)
                    ccx_adj = cc
                    ccx_act = max(ccx_act, cc)
                elif gdd < c.gdd_senescence and not stressed:
                    # mid-season: the canopy holds the cover it reached, Eq. (16c)
                    if ccx_adj is None:
                        ccx_adj = cc_prev
                    cc = min(ccx_adj, c.ccx)
                elif gdd < c.gdd_senescence:
                    # early (water-stress) senescence, Eqs. (17b)-(17c)
                    evap_limit_on = True
                    if not sen_on:
                        cc_top = cc
                        sen_on = True
                    cc_sen = early_senescence_cc(cc, cc_top, c.cdc * (1.0 - ks_sen ** 8), dgdd)
                    if cc_sen <= c.cc0:
                        sum_eto_stress += w.eto
                        dormant = sum_eto_stress <= c.eto_dormancy_mm and gdd < gdd_final
                        cc_sen = c.cc0 if dormant else 0.0
                    cc = min(cc, cc_sen)
                    ccx_adj = cc
                    cco_adj = min(cc, c.cc0)
                else:
                    # late-season senescence, Eq. (17a), plus water-stress decline
                    if cc_late is None:
                        cc_late = cc
                    cc_new = min(cc, natural_senescence_cc(cc_late, c.cdc, c.ccx, gdd - c.gdd_senescence))
                    if stressed:
                        evap_limit_on = True
                        if not sen_on:
                            cc_top = cc
                            sen_on = True
                        cc_new = min(cc_new, early_senescence_cc(cc, cc_top, c.cdc * (1.0 - ks_sen ** 8), dgdd))
                    cc = cc_new
                if cc < CC_DEAD:
                    cc = 0.0
                    canopy_dead = True
            if not crop_active:
                cc = 0.0
            cc_star = micro_advection_cc(cc)

            # 7. Soil evaporation (AquaCrop Stage 1 / Stage 2), Eqs. (21)-(22b) -------------
            if w.precip > 0.0 or (irr > 0.0 and m.irrigation != "net_requirement"):
                w_surf = min(s.rew_mm, max(0.0, w.precip + irr - runoff))
                stage2_start = None
                evap_z = Z_EVAP_M
            crop_on = emerged and crop_active
            e_pot_tot = potential_evaporation(w.eto, cc, cc_star, c.ccx, ccx_act, c.cc_evap_late_pct,
                                              gdd > c.gdd_senescence, evap_limit_on, crop_on)
            e_pot = e_pot_tot * mulch_factor
            if irr > 0.0 and m.wetted_fraction < 1.0:
                entire_surface = False
            if w.precip > 1.0 or (crop_active and m.irrigation == "net_requirement"):
                entire_surface = True
            if not entire_surface:
                w_surf *= m.wetted_fraction
                e_pot = min(e_pot, max(e_pot_tot * m.wetted_fraction, prev_evap))
            evap = 0.0
            if e_pot > 0.0:
                if w_surf > 0.0:  # Stage 1: readily evaporable water from the top 0.15 m
                    want = min(e_pot, w_surf)
                    got = self._extract_evaporation(theta, want, Z_EVAP_M)
                    w_surf -= got
                    if abs(want - got) > 1e-4:
                        w_surf = 0.0
                    evap += got
                    if w_surf < 1e-6:
                        w_surf = 0.0
                        stage2_start = self._stage2_start(theta)
                        evap_z = Z_EVAP_M
                if e_pot - evap > 1e-6:  # Stage 2: falling rate from an expanding layer
                    if stage2_start is None:
                        stage2_start = self._stage2_start(theta)
                    e_rem = e_pot - evap
                    for _ in range(EVAP_STAGE2_STEPS):
                        w_rel = self._evap_w_rel(theta, evap_z, stage2_start)
                        while (w_rel < EVAP_EXPAND_FRACTION * (Z_EVAP_MAX_M - evap_z) / (Z_EVAP_MAX_M - Z_EVAP_M)
                               and evap_z < Z_EVAP_MAX_M - 1e-9):
                            evap_z = round(evap_z + 0.001, 6)
                            w_rel = self._evap_w_rel(theta, evap_z, stage2_start)
                        kr = soil_evaporation_kr(w_rel)
                        evap += self._extract_evaporation(theta, kr * e_rem / EVAP_STAGE2_STEPS, evap_z)
            prev_evap = evap

            # 8. Crop transpiration with compartment-wise root extraction -------------------
            kc_tr = kc_tr_adjusted(c.kc_tr_x, c.kc_decline_pct, ccx_act, gdd, gdd_full, c.gdd_maturity,
                                   self.co2_ppm)
            # transpiration falls with the withered fraction of the canopy, Eq. (19b)
            f_sen_tr = cc / ccx_act if (0.001 < cc < ccx_act and ccx_act > 0.01) else 1.0
            tr_pot = 0.0
            transp = 0.0
            if emerged and crop_active and cc > 0.0:
                tr_pot = w.eto * kc_tr * cc_star * f_sen_tr * ks_cold * ks_salt
                if tr_pot > 0.0 and zr > 0.0001:
                    transp = self._extract_transpiration(theta, zr, tr_pot, p_sto_up, root_scor)

            # 9. Biomass, pollination and harvest index -------------------------------------
            ks_heat = 1.0
            if emerged and crop_active:
                # reference HI of the day (logistic build-up after flowering), Eq. (27)
                flowering_today = False
                if gdd_at_flowering is None and gdd >= fl_start:
                    gdd_at_flowering = gdd
                    flowering_today = True
                t_hi = gdd - gdd_at_flowering if gdd_at_flowering is not None else -1.0
                hi_day, lag = harvest_index_day(t_hi, hi_max_pct, higc, t_switch, higc_lin, c.tuber)
                if t_hi > 0.0:
                    cc_thr = HI_FINAL_CC_PCT
                    if 100.0 * c.cc0 > HI_FINAL_CC_PCT:
                        cc_thr = 100.0 * 1.1 * c.cc0
                    if (hi_final_pct == hi_max_pct and t_hi <= gdd_yf and cc <= cc_thr / 100.0
                            and ccx_act > 0.0 and cc < ccx_act):
                        hi_final_pct = float(round(hi_day))
                    hi_day = min(hi_day, hi_final_pct)
                # WP* declines towards f_yield over the lag phase of yield formation, Eq. (27c)
                f_yield = 1.0
                if hi_day > 0.0:
                    if c.determinate:
                        f_switch = lag
                    else:
                        f_switch = min(1.0, t_hi / (gdd_yf / 3.0))
                    f_yield = 1.0 - (1.0 - c.wp_yield_factor) * f_switch
                if transp > 0.0 and w.eto > 0.0:
                    biomass += c.wp_star * f_co2 * (transp / w.eto) * f_fert * f_yield
                if hi_bef is None:
                    # biomass without water stress, for the HI effect of stress before flowering
                    cc_pot = self._cc_no_stress(gdd)
                    ccx_wither_pot = max(ccx_wither_pot, cc_pot)
                    if cc_pot > 0.0 and w.eto > 0.0:
                        kc_pot = kc_tr_adjusted(c.kc_tr_x, c.kc_decline_pct, c.ccx, gdd, gdd_full,
                                                c.gdd_maturity, self.co2_ppm)
                        f_sen_pot = (cc_pot / ccx_wither_pot
                                     if (0.001 < cc_pot < ccx_wither_pot and ccx_wither_pot > 0.01) else 1.0)
                        tr_nos = w.eto * kc_pot * micro_advection_cc(cc_pot) * f_sen_pot * ks_cold
                        biomass_unlim += c.wp_star * f_co2 * (tr_nos / w.eto) * f_yield
                if gdd_at_flowering is not None and not flowering_today:
                    # water-stress effects on HI from the day after flowering starts, Eqs. (27d)-(27g)
                    if hi_bef is None:
                        b_pot = f_fert * biomass_unlim
                        hi_bef = (hi_multiplier_before_flowering(min(1.0, biomass / b_pot), c.hi_increase_pct)
                                  if b_pot >= 0.0001 * 100.0 else 1.0)
                        if cc <= 0.01:
                            hi_bef = 0.0 if (ccx_act > 0.0 and cc < ccx_act) else 1.0
                    d_rel_hi = self._stress_depletion(theta, zr)
                    y_pos = gdd - fl_start
                    if hi_bef > 0.99 and cc > 0.001 and t_hi > 0.0:
                        if c.a_hi is not None and 0.0 < hi_tmax1 and y_pos <= hi_tmax1:
                            ks_leaf = water_stress_coefficient(d_rel_hi, p_exp_up, p_exp_lo, c.f_shape_exp)
                            scor_at1 += (1.0 + (1.0 - ks_leaf) / c.a_hi) * dgdd / hi_tmax1
                            hi_at1 = (hi_tmax1 / t_hi) * scor_at1
                        if c.b_hi is not None and 0.0 < hi_tmax2 and y_pos <= hi_tmax2:
                            ks_st = water_stress_coefficient(d_rel_hi, p_sto_up, 1.0, c.f_shape_sto)
                            dcor = ks_st ** 0.1 * (1.0 - (1.0 - ks_st) / c.b_hi) if ks_st > 0.001 else 0.0
                            scor_at2 += dcor * dgdd / hi_tmax2
                            hi_at2 = (hi_tmax2 / t_hi) * scor_at2
                    hi_at = hi_multiplier_after_flowering(hi_at1, hi_at2, hi_tmax1, hi_tmax2,
                                                          c.a_hi is not None, c.b_hi is not None)
                    hi_mult = min(hi_bef * hi_at, 1.0 + c.dhi_max_pct / 100.0)
                overlap = max(0.0, min(gdd, fl_end) - max(gdd_prev, fl_start))
                if overlap > 0.0:
                    ks_heat = heat_pollination_coefficient(w.tmax, c.t_heat_crit, c.t_heat_lethal)
                    if ks_heat < 1.0:
                        heat_days += 1
                    k_pol = max(0.0, k_pol - (overlap / c.gdd_flowering_duration) * (1.0 - ks_heat))
                hi = hi_day / 100.0 * k_pol * hi_mult
                active_days += 1
                stress_sto_sum += ks_sto
                if gdd >= c.gdd_maturity:
                    matured = True
                    maturity_day = w.day

            prev_et_pot = (w.eto * kc_tr * cc_star * f_sen_tr + e_pot) if crop_active else 0.0
            prev_tr, prev_tr_pot, zr_prev = transp, tr_pot, zr

            # 10. Mass balance -------------------------------------------------------------------
            s1 = self.storage(theta)
            err = (s1 - s0) - (w.precip + irr - runoff - deep_perc - evap - transp)
            max_err = max(max_err, abs(err))
            theta_lo_seen = min(theta_lo_seen, min(theta))
            theta_hi_seen = max(theta_hi_seen, max(theta))

            tot["precip"] += w.precip
            tot["irrigation"] += irr
            tot["runoff"] += runoff
            tot["deep_percolation"] += deep_perc
            tot["evaporation"] += evap
            tot["transpiration"] += transp
            tot["transpiration_pot"] += tr_pot
            tot["eto"] += w.eto

            rz_rel_wc = 1.0 - d_rel if taw > 0.0 else 1.0
            rec: Dict[str, Any] = {
                "day": w.day, "doy": w.doy, "tmin": w.tmin, "tmax": w.tmax,
                "precip": w.precip, "eto": w.eto, "irrigation": irr, "runoff": runoff,
                "infiltration": infl, "deep_percolation": deep_perc,
                "evaporation": evap, "transpiration": transp, "transpiration_pot": tr_pot,
                "gdd_day": dgdd, "gdd": gdd, "cc": cc, "cc_star": cc_star, "root_depth": zr,
                "taw_rz": taw, "dr_rz": dr, "d_rel": d_rel, "rz_rel_wc": rz_rel_wc,
                "d_rel_stress": d_rel_stress,
                "ks_exp": ks_exp, "ks_sto": ks_sto, "ks_sen": ks_sen, "ks_cold": ks_cold,
                "ks_salt": ks_salt, "ks_heat": ks_heat, "k_pol": k_pol, "hi_water_factor": hi_mult,
                "biomass_t_ha": biomass / 100.0, "hi": hi, "yield_t_ha": biomass * hi / 100.0,
                "storage_mm": s1, "balance_error_mm": err,
            }
            if record_theta:
                rec["theta"] = list(theta)
            daily.append(rec)

        summary: Dict[str, Any] = {
            "crop": c.name, "soil": s.name, "irrigation": m.irrigation,
            "co2_ppm": self.co2_ppm, "n_days": len(days), "matured": matured,
            "maturity_day": maturity_day, "biomass_t_ha": biomass / 100.0,
            "harvest_index": hi, "yield_t_ha": biomass * hi / 100.0,
            "pollination_factor": k_pol, "heat_stress_flowering_days": heat_days,
            "mean_ks_sto": stress_sto_sum / active_days if active_days else 1.0,
            "max_abs_balance_error_mm": max_err,
            "theta_min_observed": theta_lo_seen, "theta_max_observed": theta_hi_seen,
            "totals_mm": tot,
        }
        return SimulationResult(daily=daily, summary=summary)

    # -- food-system coupling -----------------------------------------------------

    def simulate_shock_scenario(
        self,
        weather: Iterable[Union[WeatherDay, Mapping[str, Any]]],
        region_code: str = "GLOBAL",
        commodity: Optional[str] = None,
        baseline_weather: Optional[Iterable[Union[WeatherDay, Mapping[str, Any]]]] = None,
    ) -> Dict[str, Any]:
        """Compare a scenario season against a baseline and emit ``fsc-shock-v1``.

        ``baseline_weather`` should be the climatological (no-anomaly) season for the
        same site; for synthetic studies use ``generate_synthetic_weather`` with the
        same ``seed`` and no anomalies. If omitted, the preset climatology for this
        crop with seed 42 and the scenario's season length is used.

        The fractional production shock is (Y_scen - Y_base) / Y_base, assuming
        unchanged harvested area. It is ``None`` when the baseline yield is zero.
        """
        scen_days = _as_weather(weather)
        if baseline_weather is None:
            climate = self.crop.name if self.crop.name in CLIMATE_PRESETS else "maize"
            base_days = generate_synthetic_weather(n_days=len(scen_days), seed=42, climate=climate)
        else:
            base_days = _as_weather(baseline_weather)
        base = self.simulate(base_days).summary
        scen = self.simulate(scen_days).summary
        y_b = base["yield_t_ha"]
        y_s = scen["yield_t_ha"]
        shock = (y_s - y_b) / y_b if y_b > 0.0 else None
        return {
            "schema": FSC_SCHEMA,
            "model": "open-aquacrop",
            "model_version": __version__,
            "validation_status": VALIDATION_STATUS,
            "region_code": str(region_code),
            "commodity": commodity or self.crop.name,
            "crop": self.crop.name,
            "soil": self.soil.name,
            "management": asdict(self.management),
            "co2_ppm": self.co2_ppm,
            "baseline_yield_t_ha": y_b,
            "scenario_yield_t_ha": y_s,
            "production_shock_fraction": shock,
            "diagnostics": {
                "baseline": _diagnostics(base),
                "scenario": _diagnostics(scen),
                "max_abs_balance_error_mm": max(base["max_abs_balance_error_mm"],
                                                scen["max_abs_balance_error_mm"]),
            },
        }


def _diagnostics(summary: Mapping[str, Any]) -> Dict[str, Any]:
    t = summary["totals_mm"]
    return {
        "yield_t_ha": summary["yield_t_ha"],
        "biomass_t_ha": summary["biomass_t_ha"],
        "harvest_index": summary["harvest_index"],
        "matured": summary["matured"],
        "maturity_day": summary["maturity_day"],
        "pollination_factor": summary["pollination_factor"],
        "heat_stress_flowering_days": summary["heat_stress_flowering_days"],
        "mean_ks_sto": summary["mean_ks_sto"],
        "precip_mm": t["precip"],
        "irrigation_mm": t["irrigation"],
        "runoff_mm": t["runoff"],
        "deep_percolation_mm": t["deep_percolation"],
        "evaporation_mm": t["evaporation"],
        "transpiration_mm": t["transpiration"],
        "eta_mm": t["evaporation"] + t["transpiration"],
        "transpiration_deficit_fraction": (1.0 - t["transpiration"] / t["transpiration_pot"])
        if t["transpiration_pot"] > 0.0 else 0.0,
        "max_abs_balance_error_mm": summary["max_abs_balance_error_mm"],
    }


__all__ = [
    "__version__", "N_COMPARTMENTS", "CO2_REF_PPM", "FSC_SCHEMA", "VALIDATION_STATUS",
    "CropParams", "SoilParams", "ManagementOptions", "WeatherDay", "IRRIGATION_MODES",
    "CROP_PRESETS", "SOIL_PRESETS", "CLIMATE_PRESETS", "SEASON_DAYS",
    "Mulberry32", "generate_synthetic_weather", "extraterrestrial_radiation", "hargreaves_eto",
    "growing_degree_days", "water_stress_coefficient", "adjust_p_to_eto",
    "natural_senescence_cc", "early_senescence_cc", "kc_tr_adjusted", "gdd_to_full_canopy", "cold_stress_coefficient",
    "salinity_stress_coefficient", "heat_pollination_coefficient", "co2_wp_factor",
    "micro_advection_cc", "drainage_tau", "curve_number_runoff", "cn_wetness_weights", "soil_evaporation_kr",
    "potential_evaporation", "hi_buildup_parameters", "harvest_index_day",
    "hi_multiplier_before_flowering", "hi_multiplier_after_flowering", "smax_top_bottom",
    "SimulationResult", "OpenAquaCropEngine",
]
