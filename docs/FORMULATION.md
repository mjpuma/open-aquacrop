# Mathematical formulation of open-aquacrop

*Model version 0.1.0. Validation status: alpha, not yet benchmarked against official FAO AquaCrop v7.x output.*

This document specifies every equation implemented in `open_aquacrop/engine.py`
and mirrored in the JavaScript engine in `index.html`. It is written so that
sections can be lifted into the methods section or appendix of a manuscript.
open-aquacrop is an independent, clean-room implementation of the crop-water
productivity framework published in FAO Irrigation and Drainage Paper No. 66
(Steduto et al., 2012) and the companion papers (Steduto et al., 2009; Raes et al.,
2009; Hsiao et al., 2009). Where the implementation simplifies or departs from the
published AquaCrop algorithms, this is stated explicitly (Section 11).

Notation: the subscript $`t`$ indexes days, $`l = 1,\dots,L`$ indexes soil compartments
from the surface downward. Water depths and fluxes are in mm (mm d$`^{-1}`$),
volumetric water content $`\theta`$ in m$`^3`$ m$`^{-3}`$, depths $`z`$ in m, temperatures
in °C and thermal time in growing degree days (GDD, °C d). Day $`t = 0`$ is the sowing
date. $`\mathrm{clip}(x, a, b) = \min(\max(x, a), b)`$.

---

## 1. State vector and model structure

The model state at the end of day $`t`$ is

```math
\mathbf{S}_t = \left(\boldsymbol{\theta}_t,\; GDD_t,\; CC_t,\; Z_{r,t},\; B_t,\; HI_t\right),
\qquad \boldsymbol{\theta}_t = (\theta_{1,t}, \dots, \theta_{L,t}),
\qquad\qquad (1)
```

where $`\boldsymbol{\theta}_t`$ is the water content of $`L = 10`$ soil compartments,
$`GDD_t`$ cumulative thermal time since sowing, $`CC_t`$ green canopy cover (fraction of
ground), $`Z_{r,t}`$ effective rooting depth, $`B_t`$ cumulative above-ground dry biomass
and $`HI_t`$ the harvest index. Auxiliary states are the actual maximum canopy reached
$`CC_{x,\mathrm{act}}`$, the pollination factor $`K_{\mathrm{pol}}`$, the Stage-1
evaporation store $`W_{\mathrm{surf}}`$ and the depth of the evaporating layer $`Z_e`$.

Each day is computed in the following order: (i) thermal time and phenology,
(ii) root depth, (iii) irrigation decision, (iv) runoff and infiltration,
(v) gravity drainage and the germination check, (vi) stress coefficients, (vii) canopy cover, (viii) soil
evaporation, (ix) transpiration and root water uptake, (x) biomass, pollination and
harvest index, (xi) mass-balance check.

## 2. Thermal time and phenology

Daily thermal time follows AquaCrop's Method 3 (Raes et al., 2009; see also
McMaster & Wilhelm, 1997). The daily maximum is clamped to
$`[T_{\mathrm{base}}, T_{\mathrm{upper}}]`$, the daily minimum is capped at
$`T_{\mathrm{upper}}`$ only, and the resulting mean is not allowed to fall below
$`T_{\mathrm{base}}`$:

```math
T^{*}_{\max,t} = \min\!\left(\max(T_{\max,t},\, T_{\mathrm{base}}),\, T_{\mathrm{upper}}\right),
\qquad
T^{*}_{\min,t} = \min(T_{\min,t},\, T_{\mathrm{upper}}),
```

```math
\Delta GDD_t = \max\!\left(\frac{T^{*}_{\max,t} + T^{*}_{\min,t}}{2},\; T_{\mathrm{base}}\right) - T_{\mathrm{base}},
\qquad GDD_t = GDD_{t-1} + \Delta GDD_t .
\qquad\qquad (2)
```

Thermal time accumulates from sowing until physiological maturity
($`GDD_t \ge GDD_{\mathrm{mat}}`$), after which the crop is harvested and the soil is
simulated as bare fallow. Emergence occurs when $`GDD_t \ge GDD_{\mathrm{em}}`$, at
which point $`CC = CC_0`$.

*Germination.* A sown crop germinates on the first day (after that day's infiltration
and drainage) on which the water held in the top $`Z_{r,0}`$ m reaches 20 % of its
total available water (AquaCrop TAWGermination):

```math
W_{Z_{r,0}} \ge W_{Z_{r,0}}^{PWP} + 0.20\,\big(W_{Z_{r,0}}^{FC} - W_{Z_{r,0}}^{PWP}\big).
\qquad\qquad (2b)
```

Until then $`GDD_t`$ is reset to 0 at the end of each day's check, so thermal time,
emergence and root growth start from germination. Transplanted crops skip the check.

Without stress, the rooting depth follows AquaCrop's power curve in thermal time.
Deepening starts from $`Z_{\mathrm{ini}} = 0.7\,Z_{r,n}`$ (minimum rooting depth
$`Z_{r,n}`$) at $`t_0 = GDD_{\mathrm{em}}/2`$ and reaches $`Z_{r,x}`$ at
$`GDD_{\mathrm{rx}}`$:

```math
Z_r^{\circ}(t) = \min\!\left(Z_{\max},\; \max\!\left(Z_{r,n},\;
Z_{\mathrm{ini}} + (Z_{r,x} - Z_{\mathrm{ini}})
\left(\frac{t - t_0}{GDD_{\mathrm{rx}} - t_0}\right)^{10/n_r}\right)\right),
\qquad n_r = \mathrm{round}(10 f_{\mathrm{shape},r}),
\qquad\qquad (3)
```

for $`t_0 < t < GDD_{\mathrm{rx}}`$, with $`Z_r^{\circ} = Z_{r,n}`$ before $`t_0`$ and
$`\min(Z_{r,x}, Z_{\max})`$ after $`GDD_{\mathrm{rx}}`$. $`f_{\mathrm{shape},r}`$ is the
crop's root shape factor (1.5 by default).

Under stress the roots deepen day by day (AquaCrop `AdjustedRootingDepth`). Once
$`Z_{r,t-1}`$ exceeds $`Z_{\mathrm{ini}}`$ and $`GDD_t`$ has passed the time at which the
curve reaches $`Z_{r,n}`$, the root clock restarts from the time $`\tau`$ at which the
unstressed curve reaches yesterday's depth, $`Z_r^{\circ}(\tau) = Z_{r,t-1}`$. Then

```math
\Delta Z_t = \left[Z_r^{\circ}(\min(\tau + \Delta GDD_t,\, GDD_t)) - Z_r^{\circ}(\tau)\right]
\frac{e^{-6\,T_{r,t-1}/T_{r,t-1}^{\mathrm{pot}}} - 1}{e^{-6} - 1}\;K_{s,\mathrm{front}},
\qquad Z_{r,t} = Z_{r,t-1} + \max(0, \Delta Z_t) .
\qquad\qquad (3b)
```

The middle factor applies only when $`T_r < T_r^{\mathrm{pot}}`$ on the previous day.
$`K_{s,\mathrm{front}}`$ applies only when $`\Delta Z_t > 1`$ mm. It is Eq. (12) evaluated
on the compartment at the new root front, with threshold
$`p_{\mathrm{Zexp}} = p_{\mathrm{sto}} + (1 - p_{\mathrm{sto}})/2`$, lower limit 1 and
shape $`f_{\mathrm{shape,sto}}`$. It is 0 when that compartment is at or below wilting
point. Roots do not deepen before germination or after the canopy has died, and they
never retreat.

## 3. Soil discretisation

The soil profile of depth $`Z_{\max}`$ is divided into $`L = 10`$ compartments of equal
thickness

```math
\Delta z = Z_{\max}/L, \qquad
S_t = 1000\,\Delta z \sum_{l=1}^{L} \theta_{l,t}\quad[\mathrm{mm}].
\qquad\qquad (4)
```

Each compartment has the soil's saturation, field-capacity and permanent wilting
point contents $`\theta_{\mathrm{SAT}} > \theta_{\mathrm{FC}} > \theta_{\mathrm{PWP}}`$
and saturated hydraulic conductivity $`K_{\mathrm{sat}}`$ (mm d$`^{-1}`$). Initial water
content is uniform, $`\theta_{l,0} = \theta_{\mathrm{PWP}} + w_0(\theta_{\mathrm{FC}} - \theta_{\mathrm{PWP}})`$,
$`w_0 \in [0,1]`$. For root-zone quantities a compartment contributes its overlap
length $`\lambda_l(Z_r) = \max(0, \min(l\Delta z, Z_r) - (l-1)\Delta z)`$.

## 4. Irrigation

Irrigation $`I_t`$ is decided from the start-of-day root-zone depletion $`D_{r}`$
(Eq. 11) and applies only between sowing and maturity:

```math
\text{rainfed:}\qquad I_t = 0
```

```math
\text{net requirement (refill to FC):}\qquad I_t = D_{r,t}\ \ \text{if}\ \ D_{r,t} > \phi\,TAW_t,\ \text{otherwise } 0,\qquad \phi = 0.10
```

```math
\text{deficit (50\%):}\qquad I_t = \min\left(0.5\,ET_{c,\mathrm{pot},t-1},\ D_{r,t}\right)\qquad\qquad (5)
```

where $`ET_{c,\mathrm{pot}} = ET_o\,K_{c,\mathrm{Tr},x}\,CC^{*} + E_{\mathrm{pot}}`$ is the
previous day's unstressed crop evapotranspiration.

## 5. Surface runoff, infiltration and drainage

### 5.1 Curve-number runoff with antecedent moisture

Following AquaCrop, the curve number for average antecedent moisture,
$`CN_{II}`$ (rounded to an integer), is converted to dry ($`CN_I`$) and wet
($`CN_{III}`$) conditions with polynomials, each rounded to an integer and
limited to $`[1, 100]`$, with $`CN_{III} \ge CN_{II}`$:

```math
CN_I = 0.507\,CN_{II} - 0.00374\,CN_{II}^2 + 0.0000867\,CN_{II}^3, \qquad
CN_{III} = 2.33\,CN_{II} - 0.0209\,CN_{II}^2 + 0.000076\,CN_{II}^3 .
\qquad\qquad (6)
```

The relative wetness of the top $`D = 0.30`$ m weights each compartment by
$`\omega_l = W(z_l) - W(z_{l-1})`$ with $`W(z) = 1.016\,(1 - e^{-4.16\,z/D})`$, where
$`z_l`$ is the depth of the bottom of compartment $`l`$, capped at $`D`$:
$`w_{\mathrm{top}} = \mathrm{clip}\!\big(\sum_l \omega_l (\max(\theta_l, \theta_{\mathrm{PWP}}) - \theta_{\mathrm{PWP}})/(\theta_{\mathrm{FC}} - \theta_{\mathrm{PWP}}),\,0,1\big)`$.
The day's curve number is interpolated linearly and rounded to an integer:

```math
CN_t = \mathrm{round}\big(CN_I + (CN_{III} - CN_I)\,w_{\mathrm{top}}\big)\qquad\qquad (7)
```

Runoff from rainfall $`P_t`$ is computed when $`P_t > 0.1`$ mm, with AquaCrop's
initial abstraction of 5 % of $`S`$:

```math
S_{\mathrm{CN}} = \frac{25400}{CN_t} - 254, \qquad I_a = 0.05\,S_{\mathrm{CN}}
```

```math
RO^{\mathrm{CN}}_t = \frac{(P_t - I_a)^2}{P_t - I_a + S_{\mathrm{CN}}}\ \ \text{if } P_t > I_a,\ \text{otherwise } 0\qquad\qquad (8)
```

Infiltration is limited by the saturated conductivity of the surface,
$`Inf_t = \min(P_t - RO^{\mathrm{CN}}_t + I_t,\; K_{\mathrm{sat}})`$, and the excess is
added to runoff: $`RO_t = RO^{\mathrm{CN}}_t + \max(0, P_t - RO^{\mathrm{CN}}_t + I_t - K_{\mathrm{sat}})`$.

### 5.2 Exponential gravity drainage and deep percolation

Infiltrated water is added to compartment 1 and routed downward in a single
top-to-bottom cascade. The drainage characteristic of the soil is

```math
\tau = \mathrm{clip}\!\left(0.0866\,K_{\mathrm{sat}}^{0.35},\,0,\,1\right)
\qquad \text{(Raes et al., 2009, Eq. 3.15)}.
\qquad\qquad (9a)
```

After receiving the downward flux $`q_{l-1}`$ from the compartment above
($`q_0 = 0`$; $`\theta_{1}`$ also receives $`Inf_t`$), the drainage ability of compartment
$`l`$ with content $`\theta_l > \theta_{\mathrm{FC}}`$ is

```math
\Delta\theta_l = \tau\,(\theta_{\mathrm{SAT}} - \theta_{\mathrm{FC}})\,
\frac{e^{\theta_l - \theta_{\mathrm{FC}}} - 1}{e^{\theta_{\mathrm{SAT}} - \theta_{\mathrm{FC}}} - 1}
\quad(\theta_l < \theta_{\mathrm{SAT}}), \qquad
\Delta\theta_l = \tau\,(\theta_{\mathrm{SAT}} - \theta_{\mathrm{FC}})\quad(\theta_l \ge \theta_{\mathrm{SAT}}),
\qquad\qquad (9b)
```

constrained so that the compartment neither stays above saturation nor drains below
field capacity:

```math
\Delta\theta_l \leftarrow \min\!\big(\max(\Delta\theta_l,\; \theta_l - \theta_{\mathrm{SAT}}),\; \theta_l - \theta_{\mathrm{FC}}\big),
\qquad
q_l = 1000\,\Delta z\,\Delta\theta_l = \Delta W_{l,t},
\qquad DP_t = q_L .
\qquad\qquad (9c)
```

The flux leaving the bottom compartment is deep percolation $`DP_t`$.

## 6. Root-zone depletion and stress coefficients

Total available water and depletion of the root zone are

```math
TAW_t = 1000 \sum_{l} \lambda_l(Z_{r,t})\,(\theta_{\mathrm{FC}} - \theta_{\mathrm{PWP}}),
\qquad\qquad (10)
```

```math
D_{r,t} = \max\!\Big(0,\; 1000 \sum_{l} \lambda_l(Z_{r,t})\,(\theta_{\mathrm{FC}} - \theta_{l,t})\Big),
\qquad D_{\mathrm{rel},t} = D_{r,t}/TAW_t .
\qquad\qquad (11)
```

The stress coefficients below use the depletion of the top soil instead when that
layer (thickness $`z_{\mathrm{top}} = 0.10`$ m, AquaCrop's default) is relatively wetter
than the whole root zone, e.g. after light rain:

```math
D_{\mathrm{rel},t}^{\mathrm{stress}} = \min\!\left(D_{\mathrm{rel},t},\; \frac{D_{r,t}(z_{\mathrm{top}})}{TAW_t(z_{\mathrm{top}})}\right)
\quad \text{if } Z_{r,t} > z_{\mathrm{top}},
\qquad\qquad (11b)
```

where $`D_{r,t}(z)`$ and $`TAW_t(z)`$ are Eqs. (10)-(11) evaluated over the depth $`z`$.
Irrigation scheduling (Section 4) keeps using the whole root zone.

### 6.1 Water stress

For process $`j \in \{\mathrm{exp}, \mathrm{sto}, \mathrm{sen}\}`$ with upper and lower
depletion thresholds $`p_{\mathrm{upper},j} < p_{\mathrm{lower},j}`$ and shape factor
$`f_{\mathrm{shape},j}`$ (Hsiao et al., 2009, Eq. 6; Raes et al., 2009):

```math
S_{\mathrm{rel},j} = \mathrm{clip}\!\left(\frac{D_{\mathrm{rel},t}^{\mathrm{stress}} - p_{\mathrm{upper},j}}{p_{\mathrm{lower},j} - p_{\mathrm{upper},j}},\,0,\,1\right),
\qquad
K_{s,j,t} = 1 - \frac{e^{S_{\mathrm{rel},j}\,f_{\mathrm{shape},j}} - 1}{e^{f_{\mathrm{shape},j}} - 1}
\in [0, 1],
\qquad\qquad (12)
```

with $`K_{s,j} = 1 - S_{\mathrm{rel},j}`$ when $`f_{\mathrm{shape},j} = 0`$. Canopy expansion
uses $`(p_{\mathrm{upper,exp}}, p_{\mathrm{lower,exp}})`$; stomatal closure and early
senescence use $`p_{\mathrm{lower}} = 1`$.

The thresholds are adjusted each day to evaporative demand (FAO-56 Annex 8;
AquaCrop default, crop flag `p_eto_adjust`), so that the crop tolerates more
depletion when $`ET_{o}`$ is low and less when it is high:

```math
p_{\mathrm{adj}} = \mathrm{clip}\!\Big(p + 0.04\,(5 - ET_{o,t})\,\log_{10}(10 - 9p),\,0,\,1\Big),
\qquad\qquad (12b)
```

applied to $`p_{\mathrm{upper,exp}}`$, $`p_{\mathrm{lower,exp}}`$, $`p_{\mathrm{upper,sto}}`$ and
$`p_{\mathrm{upper,sen}}`$ (the last capped at 0.98, so that senescence remains possible
before the wilting point, as in AquaCrop). A threshold of 1 is unchanged.

### 6.2 Cold transpiration stress

With $`GD_{\mathrm{up}}`$ the daily thermal time above which no cold stress occurs,

```math
K_{s,\mathrm{cold},t} = 1 - \frac{e^{3\,S_c} - 1}{e^{3} - 1},
\qquad S_c = \mathrm{clip}\!\left(1 - \Delta GDD_t / GD_{\mathrm{up}},\, 0,\, 1\right).
\qquad\qquad (13)
```

### 6.3 Salinity (osmotic) stress

For root-zone salinity $`EC_e`$ (dS m$`^{-1}`$) and crop thresholds
$`EC_{e,\mathrm{lower}} < EC_{e,\mathrm{upper}}`$,

```math
K_{s,\mathrm{salt}} = 1 - \mathrm{clip}\!\left(\frac{EC_e - EC_{e,\mathrm{lower}}}{EC_{e,\mathrm{upper}} - EC_{e,\mathrm{lower}}},\,0,\,1\right),
\qquad\qquad (14)
```

which multiplies both the canopy growth coefficient (Eq. 15–16) and potential
transpiration (Eq. 19).

## 7. Green canopy cover

Canopy development is driven by thermal time (Steduto et al., 2009, Eqs. 3–5) and
follows AquaCrop v7. The growth curve that starts from $`CC_o`$ with growth coefficient
$`g`$ and maximum $`C`$ gives, $`t`$ GDD later,

```math
CC(t) = CC_o\,e^{g t}\ \ \text{if this is} \le C/2, \qquad\text{otherwise}\qquad CC(t) = C - \frac{C^2}{4\,CC_o}\,e^{-g t},
\qquad\qquad (15)
```

continuous in value and slope at $`C/2`$; $`\tau(CC; CC_o, C, g)`$ denotes its inverse.
Without stress the canopy follows Eq. (15) with $`CC_o = CC_0`$, $`g = CGC`$ and
$`C = CC_x`$, from emergence.

*End of expansion.* The canopy can expand only until

```math
GDD_{\mathrm{final}} = \min\!\big(GDD_{\mathrm{sen}},\ GDD_{\mathrm{flo}} + \mathrm{round}(L_{\mathrm{flo}}/2)\big)
\qquad\qquad (16a)
```

for determinate grain crops, and until $`GDD_{\mathrm{sen}}`$ for other crops.

*Expansion under water stress.* With $`g_{\mathrm{adj}} = CGC\,K_{s,\mathrm{exp}}\,K_{s,\mathrm{salt}}`$,
AquaCrop stretches the curve so that expansion ends at $`GDD_{\mathrm{final}}`$: it finds
where $`CC_{t-1}`$ lies on the curve $`(CC_o^{\mathrm{adj}}, CC_x, g_{\mathrm{adj}})`$ and
projects it to $`GDD_{\mathrm{final}}`$, which gives the canopy cover that can still be reached,
then advances $`CC_{t-1}`$ by $`\Delta GDD_t`$ on a curve that ends there:

```math
CC_x^{\mathrm{adj}} = CC\big(\tau_1 + GDD_{\mathrm{final}} - GDD_t + \Delta GDD_t;\ CC_o^{\mathrm{adj}}, CC_x, g_{\mathrm{adj}}\big),
\qquad
CC_t = CC\big(\tau_2 + \Delta GDD_t;\ CC_o^{\mathrm{adj}}, CC_x^{\mathrm{adj}}, g_{\mathrm{adj}}\big),
\qquad\qquad (16b)
```

with $`\tau_1 = \tau(CC_{t-1}; CC_o^{\mathrm{adj}}, CC_x, g_{\mathrm{adj}})`$ and
$`\tau_2 = \tau(CC_{t-1}; CC_o^{\mathrm{adj}}, CC_x^{\mathrm{adj}}, g_{\mathrm{adj}})`$. The canopy
keeps $`CC_{t-1}`$ when $`\tau_1 \le 0`$, when $`\tau_2 < 0`$ or when
$`CC_{t-1} \ge CC_x^{\mathrm{adj}}`$. When $`g_{\mathrm{adj}} = 0`$ it keeps $`CC_{t-1}`$ and
$`CC_o^{\mathrm{adj}}`$ becomes $`\min(CC_t, CC_0)`$ (reset to $`CC_0`$ if $`CC_t`$ is above it).
While $`CC_{t-1} \le CC_o^{\mathrm{adj}}`$ the canopy grows as
$`CC_o^{\mathrm{adj}}\,e^{CGC\,\Delta GDD_t}`$; a protected seedling follows the unstressed
curve; and once $`CC_{t-1} \ge 0.97999\,CC_x`$ the canopy follows the unstressed curve and
$`CC_o^{\mathrm{adj}} = CC_0`$. $`CC_t`$ never exceeds $`CC_x`$; $`CC_o^{\mathrm{adj}}`$ starts
at $`CC_0`$.

*Mid-season.* Between $`GDD_{\mathrm{final}}`$ and $`GDD_{\mathrm{sen}}`$ the canopy holds the
cover it last reached, $`CC_x^{\mathrm{adj}}`$, the value of $`CC_t`$ at the end of expansion
or after the last senescence step (16c). It does not regrow after a stress
episode.

Canopy decline follows AquaCrop v7 (Raes et al., 2009; Steduto et al., 2009, Eq. 5 with
the AquaCrop normalisation $`3.33/(CC_x + 2.29)`$).

*Late-season (natural) senescence.* From $`GDD_{\mathrm{sen}}`$ on, with $`CC_{\mathrm{sen}}`$ the
canopy cover on the day senescence starts,

```math
CC_t = \min\!\left(CC_{t-1},\; CC_{\mathrm{sen}}\left[1 - 0.05\left(e^{\,3.33\,CDC\,(GDD_t - GDD_{\mathrm{sen}})/(CC_x + 2.29)} - 1\right)\right]\right).
\qquad\qquad (17a)
```

*Water-stress (early) senescence.* Senescence is triggered on any day with
$`D_{\mathrm{rel}}^{\mathrm{stress}} > p_{\mathrm{sen}}`$, except while the seedling is
protected (from emergence until $`CC > 1.25\,CC_0`$). Once an episode has begun, it
continues while $`D_{\mathrm{rel}}^{\mathrm{stress}} > (1 - \beta)\,p_{\mathrm{sen}}`$, with
$`\beta = 0.12`$ when p is adjusted to ETo (17d).
Each stress episode starts its own decline curve from the canopy
cover $`CC_{\mathrm{top}}`$ at its onset, with the decline coefficient reduced by the degree of
stress, $`CDC_{\mathrm{adj}} = CDC\,(1 - K_{s,\mathrm{sen}}^{8})`$ and
$`k = 3.33\,CDC_{\mathrm{adj}}/(CC_{\mathrm{top}} + 2.29)`$. The step finds the time $`\tau`$ on that
curve that gives $`CC_{t-1}`$ and advances it by $`\Delta GDD_t`$:

```math
\tau = \frac{1}{k}\ln\!\left(1 + \frac{1 - CC_{t-1}/CC_{\mathrm{top}}}{0.05}\right),
\qquad
CC_t = CC_{\mathrm{top}}\left[1 - 0.05\left(e^{\,k(\tau + \Delta GDD_t)} - 1\right)\right].
\qquad\qquad (17b)
```

A day without senescence stress ends the episode. Before $`GDD_{\mathrm{final}}`$ the canopy
may then grow again by Eqs. (15)-(16b). After it, the canopy holds by Eq. (16c). Each
senescence step sets $`CC_x^{\mathrm{adj}} = CC_t`$ and $`CC_o^{\mathrm{adj}} = \min(CC_t, CC_0)`$.
In late season the canopy follows the lower of Eqs. (17a) and (17b).

*Dormancy.* Before $`GDD_{\mathrm{final}}`$, a canopy that would fall below $`CC_0`$ is held at
$`CC_0`$ while the reference evapotranspiration summed over those days stays within
$`\Sigma ET_{o,\mathrm{dorm}}`$ (crop parameter, default 50 mm). Beyond it, or after
$`GDD_{\mathrm{final}}`$, the crop wilts permanently:

```math
CC_t = CC_0 \ \text{ while } \textstyle\sum ET_o \le \Sigma ET_{o,\mathrm{dorm}}, \qquad CC_t = 0 \ \text{ (wilted) otherwise.}
\qquad\qquad (17c)
```

The canopy is considered dead once $`CC_t < 0.001`$. $`CC_{x,\mathrm{act}}`$ denotes the largest
canopy cover reached so far.

## 8. Evapotranspiration partitioning

### 8.1 Micro-advection

```math
CC_t^{*} = \mathrm{clip}\!\left(1.72\,CC_t - CC_t^2 + 0.30\,CC_t^3,\,0,\,1\right)
\qquad\text{(Raes et al., 2009, Eq. 3.31)}.
\qquad\qquad (18)
```

### 8.2 Crop transpiration

The crop transpiration coefficient declines with crop age after full canopy
($`GDD_{\mathrm{full}}`$, the thermal time at which an unstressed canopy reaches
$`0.98\,CC_x`$) by a cumulative $`f_{\mathrm{age}}`$ (crop parameter, AquaCrop v7 default 11 %)
at maturity, and with elevated CO₂ (AquaCrop v7):

```math
K_{c,\mathrm{Tr},t} = \left[K_{c,\mathrm{Tr},x} - \frac{e^{t_{\mathrm{rel}}} - 1}{e - 1}\,\frac{f_{\mathrm{age}}}{100}\,CC_{x,\mathrm{act}}\right]
\left[1 - 0.05\,\frac{\max(0,\,[\mathrm{CO_2}] - 369.41)}{550 - 369.41}\right],
\qquad t_{\mathrm{rel}} = \mathrm{clip}\!\left(\frac{GDD_t - GDD_{\mathrm{full}}}{GDD_{\mathrm{mat}} - GDD_{\mathrm{full}}},0,1\right).
\qquad\qquad (19a)
```

Once part of the canopy has withered, transpiration falls in proportion,
$`f_{\mathrm{sen},t} = CC_t/CC_{x,\mathrm{act}}`$ when $`CC_t < CC_{x,\mathrm{act}}`$ and 1 otherwise
(Eq. 19b), so that

```math
T_{r,\mathrm{pot},t} = ET_{o,t}\,K_{c,\mathrm{Tr},t}\,CC_t^{*}\,f_{\mathrm{sen},t}\,K_{s,\mathrm{cold},t}\,K_{s,\mathrm{salt}} .
\qquad\qquad (19)
```

Water stress acts on transpiration through the root water uptake of Section 8.3.
The stomatal coefficient $`K_{s,\mathrm{sto}}`$ of Eq. (12) is reported as a
diagnostic and drives the harvest-index effects of Eq. (27f).

### 8.3 Root water uptake (compartment-wise sink)

Roots take water compartment by compartment, as in AquaCrop
(`calculate_transpiration`). First the demand is limited by the water left in the
root zone, or in the top soil when that is relatively wetter (Eq. 11b). With
$`p_{\mathrm{sto}}`$ the ETo-adjusted stomatal threshold and $`D_{\mathrm{rel}}`$ the
relative depletion of the zone used,

```math
T_{r,t}^{\max} = T_{r,\mathrm{pot},t}\;K_{\mathrm{lin}}\!\left(D_{\mathrm{rel}}\right),
\qquad
K_{\mathrm{lin}}(D) = 1 - \frac{e^{0.01\,x} - 1}{e^{0.01} - 1},
\quad x = \mathrm{clip}\!\left(\frac{D - p_{\mathrm{sto}}}{1 - p_{\mathrm{sto}}},0,1\right),
\qquad\qquad (20)
```

applied only when the zone holds less than 0.999 times its water content at the
threshold, $`W_{FC} - p_{\mathrm{sto}}\,TAW`$. $`K_{\mathrm{lin}}`$ is AquaCrop's
nearly straight stress line (shape factor 0).

The maximum extraction rate falls linearly with depth through the root zone. Its
top and bottom values $`S_{x,\mathrm{top}}, S_{x,\mathrm{bot}}`$ (m³ m⁻³ d⁻¹) are found from the
crop's quarter values $`S_{x,\mathrm{top}}^{Q}, S_{x,\mathrm{bot}}^{Q}`$ (AquaCrop defaults 0.048
and 0.012). With $`V_1 \ge V_2`$ the larger and smaller quarter values and
$`x = 3V_2/(V_1 - V_2)`$, the larger end is $`(x + 3.5)V_1/(x + 3)`$ and the smaller
$`(x - 0.5)V_2/x`$, or $`4V_1/3.5`$ and 0 when $`x < 0.5`$. The value of compartment
$`l`$ is the mean of the line over its thickness, capped at 0.06. When root deepening
was restricted, $`Z_r < Z_r^{\circ}`$ (Eq. 3), the bottom value is multiplied by

```math
S_{\mathrm{cor}} = \max\!\left(1,\;
\frac{2\,(Z_r^{\circ}/Z_r)\,(S_{x,\mathrm{top}} + S_{x,\mathrm{bot}})/2 - S_{x,\mathrm{top}}}{S_{x,\mathrm{bot}}}
\cdot \frac{\sum T_r}{\sum T_{r,\mathrm{pot}}}\right),
\qquad\qquad (20a)
```

so that a shallower root system extracts about as much as the full one would.
Each compartment then has a water-content factor $`\alpha_l`$. It is 1 above
$`\theta_{\mathrm{crit}} = \theta_{FC} - p_{\mathrm{sto}}(\theta_{FC} - \theta_{\mathrm{PWP}})`$,
$`K_{s}`$ of Eq. (12) on $`(\theta_{FC} - \theta_l)/(\theta_{FC} - \theta_{\mathrm{PWP}})`$ with
thresholds $`p_{\mathrm{sto}}`$, 1 and shape $`f_{\mathrm{shape,sto}}`$ in between, and 0 at or
below wilting point. With $`\omega_l`$ the rooted fraction of compartment $`l`$,

```math
S_l^{\max} = 1000\,\Delta z\,\alpha_l\,\omega_l\,S_{x,l},
\qquad
S_l^{\mathrm{dem}} = T_{r,t}^{\max}\,\frac{\omega_l\,S_{x,l}}{\sum_k \omega_k\,S_{x,k}} .
\qquad\qquad (20b)
```

Going down the profile, each compartment supplies its share $`S_l^{\mathrm{dem}}`$ up to
$`S_l^{\max}`$. A shortfall is carried down as a residue that deeper compartments
supply from their spare capacity $`S_l^{\max} - S_l^{\mathrm{dem}}`$:

```math
T_{r,t} = \sum_l \min\!\left(S_l,\; T_{r,t}^{\max} - \textstyle\sum_{k<l} S_k,\;
1000\,\Delta z\,(\theta_l - \theta_{\mathrm{PWP}})\right),
\qquad\qquad (20c)
```

where $`S_l`$ is the share plus residue, bounded by $`S_l^{\max}`$. The last term
keeps roots from drying any compartment below wilting point. AquaCrop has no such
term, but $`\alpha_l`$ is 0 there anyway.

### 8.4 Soil evaporation

Soil evaporation follows AquaCrop's two-stage scheme. While the crop is in the field
(between emergence and maturity), potential evaporation is reduced by canopy shading:

```math
E_{\mathrm{pot},t}^{\mathrm{tot}} = K_{e,x}\,(1 - CC_t^{*})\,ET_{o,t},\qquad K_{e,x} = 1.10\qquad\qquad (21)
```

A withered canopy still shelters the soil. With $`f_{\mathrm{late}}`$ the crop's
effect of canopy cover on evaporation in the late season (AquaCrop
CCEffectEvapLate, 50 % by default), the cap
$`E_{\max} = K_{e,x}\,ET_{o,t}\,(1 - CC_{x,\mathrm{act}}\,f_{\mathrm{late}})`$ applies on
every day after water-stress senescence has occurred in the season. After
$`GDD_{\mathrm{sen}}`$ the late-season reduction applies as well:

```math
E_{\mathrm{pot},t}^{\mathrm{tot}} \leftarrow \min\!\Big(E_{\max},\ \max\!\big(E_{\min},\ E_{\mathrm{pot},t}^{\mathrm{tot}}\,(1 - CC_x\,f_{\mathrm{late}}\,M_t)\big)\Big),\qquad M_t = \mathrm{clip}\!\left(\frac{2\,(CC_x - CC_t)}{CC_x},\,0,\,1\right)\qquad\qquad (21a)
```

with $`E_{\min} = K_{e,x}\,(1 - CC_x^{*})\,ET_{o,t}`$, where $`CC_x^{*}`$ is $`CC_x`$
corrected for micro-advection (Eq. 18). Organic mulch (cover fraction $`f_m`$,
$`\alpha_m = 0.50`$) then gives $`E_{\mathrm{pot},t} = (1 - \alpha_m f_m)\,E_{\mathrm{pot},t}^{\mathrm{tot}}`$.
After an irrigation that wets only a fraction $`f_w < 1`$ of the surface, and until
rain above 1 mm wets it all again, $`W_{\mathrm{surf}}`$ is multiplied by $`f_w`$ each
day and
$`E_{\mathrm{pot},t} \leftarrow \min\!\big(E_{\mathrm{pot},t},\ \max(f_w E_{\mathrm{pot},t}^{\mathrm{tot}},\ E_{t-1})\big)`$  (21b).

**Stage 1.** Rain, or irrigation other than net-requirement irrigation, refills the
readily evaporable water store,
$`W_{\mathrm{surf}} = \min(REW,\ P_t + I_t - RO_t)`$, and resets the evaporating layer to
$`Z_e = 0.15`$ m. Stage 1 extracts $`\min(E_{\mathrm{pot},t}, W_{\mathrm{surf}})`$ from the
top $`0.15`$ m.

**Stage 2.** When $`W_{\mathrm{surf}}`$ is exhausted, the wetness of the top 0.15 m at
that moment is stored as
$`x_2 = \mathrm{round}\big(100\,(W_{0.15} - (W_{0.15}^{FC} - REW)) / (W_{0.15}^{SAT} - (W_{0.15}^{FC} - REW))\big)`$
(0 if negative), where $`W_z`$ is the water held in the top $`z`$ m and
$`W_z^{FC}`$, $`W_z^{SAT}`$, $`W_z^{PWP}`$ are its values at field capacity, saturation
and wilting point. The remaining demand $`E_{\mathrm{rem}} = E_{\mathrm{pot},t} - E_{1,t}`$
is met in 20 equal sub-steps; in each, the relative water content of the
evaporating layer is

```math
W_{\mathrm{rel}} = \frac{W_{Z_e} - W_{Z_e}^{PWP}/2}{W_{\mathrm{up}} - W_{Z_e}^{PWP}/2},
\qquad
W_{\mathrm{up}} = \frac{x_2}{100}\big(W_{Z_e}^{SAT} - (W_{Z_e}^{FC} - REW)\big) + W_{Z_e}^{FC} - REW,
\qquad\qquad (22)
```

the layer deepens in 1 mm steps, up to $`0.30`$ m, while
$`W_{\mathrm{rel}} < 0.4\,(0.30 - Z_e)/(0.30 - 0.15)`$ (22a), and
$`K_r\,E_{\mathrm{rem}}/20`$ is extracted with

```math
K_r = \frac{e^{f_K W_{\mathrm{rel}}} - 1}{e^{f_K} - 1}\quad (0 \text{ for } W_{\mathrm{rel}} \le 10^{-5},\ 1 \text{ for } W_{\mathrm{rel}} \ge 0.99999),\qquad f_K = 4 .\qquad\qquad (22b)
```

Water is extracted top-down from the compartments in the evaporating layer (a
compartment cut by its lower boundary contributes the same fraction of its water),
never below air-dry $`0.5\,\theta_{\mathrm{PWP}}`$; $`E_t`$ is the amount actually
extracted.

## 9. Biomass, yield formation and harvest index

### 9.1 Normalised water productivity

```math
\Delta B_t = WP^{*}_{\mathrm{adj}}\,\frac{T_{r,t}}{ET_{o,t}}\,f_{\mathrm{fert}}\,f_{\mathrm{yield},t},
\qquad WP^{*}_{\mathrm{adj}} = WP^{*} f_{\mathrm{CO_2}},
\qquad B_t = \sum_{\tau \le t} \Delta B_\tau,
\qquad\qquad (23)
```

with $`WP^*`$ in g m$`^{-2}`$, $`f_{\mathrm{fert}} = 1 - s_{\mathrm{fert}}`$ for a fertility
stress $`s_{\mathrm{fert}} \in [0,1]`$, and $`f_{\mathrm{yield},t}`$ the yield-formation
factor of Eq. (27c).

### 9.2 Atmospheric CO₂

Following Vanuytrecht et al. (2011, 2012) and the AquaCrop reference manual,
relative to $`C_{a,0} = 369.41`$ ppm:

```math
f_{\mathrm{CO_2}} = \frac{C_a / C_{a,0}}
{1 + (C_a - C_{a,0})\left[(1 - w)\,b_{\mathrm{Sted}} + w\left(f_{\mathrm{sink}}\,b_{\mathrm{Sted}} + (1 - f_{\mathrm{sink}})\,b_{\mathrm{FACE}}\right)\right]},
\qquad\qquad (24)
```

```math
w = \mathrm{clip}\!\left(1 - \frac{550 - C_a}{550 - C_{a,0}},\,0,\,1\right),
\qquad b_{\mathrm{Sted}} = 0.000138, \qquad b_{\mathrm{FACE}} = 0.001165,
```

where $`f_{\mathrm{sink}} \in [0, 1]`$ is the crop's sink strength.

### 9.3 Heat-induced pollination failure

Flowering spans $`[GDD_{\mathrm{fl}}, GDD_{\mathrm{fl}} + \Delta GDD_{\mathrm{fl}}]`$. The
fraction of flowering that occurs on day $`t`$ is

```math
\varphi_t = \frac{\max\!\left(0,\; \min(GDD_t,\, GDD_{\mathrm{fl}} + \Delta GDD_{\mathrm{fl}}) - \max(GDD_{t-1},\, GDD_{\mathrm{fl}})\right)}{\Delta GDD_{\mathrm{fl}}} .
\qquad\qquad (25)
```

When $`T_{\max,t} > T_{\mathrm{heat,crit}}`$ pollination of that day's flowers fails
progressively, completely at $`T_{\mathrm{heat,lethal}}`$:

```math
K_{s,\mathrm{pol},t} = 1 - \mathrm{clip}\!\left(\frac{T_{\max,t} - T_{\mathrm{heat,crit}}}{T_{\mathrm{heat,lethal}} - T_{\mathrm{heat,crit}}},\,0,\,1\right),
\qquad
K_{\mathrm{pol},t} = \max\!\left(0,\; K_{\mathrm{pol},t-1} - \varphi_t\,(1 - K_{s,\mathrm{pol},t})\right),
\quad K_{\mathrm{pol},0} = 1 .
\qquad\qquad (26)
```

### 9.4 Harvest index and yield

The reference harvest index follows AquaCrop's logistic build-up, in percent, from
the day flowering starts. Let $`t`$ be the thermal time since then,
$`H = \mathrm{round}(100\,HI_0)`$, $`HI_{\mathrm{ini}} = 1`$ % and $`t_Y`$ the duration of
yield formation in GDD (`YldForm`, or flowering to maturity when not given):

```math
HI^{\circ}(t) = \frac{HI_{\mathrm{ini}}\,H}{HI_{\mathrm{ini}} + (H - HI_{\mathrm{ini}})\,e^{-HIGC\,t}} .
\qquad\qquad (27)
```

$`HIGC`$ is the smallest value in the series 0.002, 0.003, … for which
$`HI^{\circ}(t_Y) > 0.98\,H`$. For grain crops the curve turns linear at $`t_{\mathrm{sw}}`$,
the last whole GDD at which continuing with the current daily slope would not
overshoot $`H`$ by $`t_Y`$. After that,

```math
HI^{\circ}(t) = HI^{\circ}(t_{\mathrm{sw}}) + \frac{H - HI^{\circ}(t_{\mathrm{sw}})}{t_Y - t_{\mathrm{sw}}}\,(t - t_{\mathrm{sw}}) .
\qquad\qquad (27a)
```

Root and tuber crops stay on Eq. (27) and jump to $`H`$ once $`HI^{\circ} \ge 0.9799\,H`$.
In both cases $`HI^{\circ} \le H`$. Values up to $`HI_{\mathrm{ini}} + 0.4`$ count as 0,
and values within 0.4 of $`H`$ count as $`H`$. If the canopy has declined to
$`CC \le 5`$ % (or to $`1.1\,CC_0`$ when $`CC_0 > 5`$ %) during yield formation, the
harvest index is frozen at its rounded value of that day:

```math
HI_t = \frac{\min\!\left(HI^{\circ}(t),\, HI_{\mathrm{final}}\right)}{100}\,K_{\mathrm{pol},t}\,f_{HI,t} ,
\qquad\qquad (27b)
```

where $`f_{HI}`$ is the water-stress factor of Eqs. (27d)-(27g), 1 until the day after
flowering starts.

Over the lag phase of yield formation the water productivity moves towards the
crop's yield-formation factor $`f_{\mathrm{WPy}}`$:

```math
f_{\mathrm{yield},t} = 1 - (1 - f_{\mathrm{WPy}})\,f_{\mathrm{sw},t},
\qquad\qquad (27c)
```

where $`f_{\mathrm{sw}} = \mathrm{round}(100\,t/t_{\mathrm{sw}})/100`$ (1 after $`t_{\mathrm{sw}}`$)
for determinate crops, and $`\min(1,\, 3t/t_Y)`$ otherwise. Before the harvest index
starts, $`f_{\mathrm{yield}} = 1`$.

**Water stress and the harvest index** (AquaCrop). Stress before flowering that
reduced biomass, but not too much, raises HI. On the day after flowering starts, let
$`r = \min(1, B/B^{\circ})`$. Here $`B^{\circ}`$ is the biomass of Eq. (23) computed
alongside with the unstressed canopy of Eqs. (14)-(15) and (17a), its own
$`CC_x`$-withered factor, $`K_{s,\mathrm{cold}}`$ and $`f_{\mathrm{fert}}`$, and no water stress.
With $`\Delta_{\mathrm{pre}}`$ the crop's possible increase (%), the range
$`R = \min(1, \ln(\Delta_{\mathrm{pre}})/5.62)`$, $`r_0 = 1 - R`$ and
$`r_m = r_0 + 2R/3`$:

```math
f_{\mathrm{BEF}} = 1 + \left[1 + \sin\!\left(\pi\,u\right)\right]\frac{\Delta_{\mathrm{pre}}}{200},
\qquad
u = 1.5 - \frac{r - r_0}{r_m - r_0}\ \ (r_0 < r \le r_m),
\qquad
u = 0.5 + \frac{r - r_m}{1 - r_m}\ \ (r_m < r \le 1),
\qquad\qquad (27d)
```

and $`f_{\mathrm{BEF}} = 1`$ for $`r \le r_0`$ or $`\Delta_{\mathrm{pre}} = 0`$. If the canopy has already
withered to $`CC \le 1`$ % at that moment, $`f_{\mathrm{BEF}} = 0`$.

After flowering, while $`f_{\mathrm{BEF}} > 0.99`$ and $`CC > 0.1`$ %, two daily corrections are
averaged over their periods, weighted by $`\Delta GDD_t`$. $`D`$ is the relative depletion
of Eq. (11b) at the end of the day. Restricted leaf growth raises HI over
$`t_1 = \Delta GDD_{\mathrm{fl}}/2`$ for determinate crops ($`GDD_{\mathrm{sen}} - GDD_{\mathrm{fl}}`$
otherwise):

```math
f_{AT1} = \frac{1}{t}\sum_{\tau} \left(1 + \frac{1 - K_{s,\mathrm{exp}}(D)}{a_{HI}}\right)\Delta GDD_\tau .
\qquad\qquad (27e)
```

Stomatal closure lowers it over yield formation, $`t_2 = t_Y`$:

```math
f_{AT2} = \frac{1}{t}\sum_{\tau} K_{s,\mathrm{sto}}(D)^{0.1}\left(1 - \frac{1 - K_{s,\mathrm{sto}}(D)}{b_{HI}}\right)\Delta GDD_\tau .
\qquad\qquad (27f)
```

Each sum runs while $`GDD - GDD_{\mathrm{fl}} \le t_i`$ and then holds its last value. The
coefficients use the ETo-adjusted thresholds of Eq. (12b), and $`K_{s,\mathrm{sto}}`$ is
taken as 0 below 0.001. An effect whose coefficient is not given is left out. For
$`t_1 \le t_2`$:

```math
f_{HI} = \min\!\left(f_{\mathrm{BEF}}\,f_{AT2}\,\frac{t_1 f_{AT1} + (t_2 - t_1)}{t_2},\;
1 + \frac{\Delta HI_{\max}}{100}\right),
\qquad\qquad (27g)
```

with the roles of the two effects swapped when $`t_1 > t_2`$. $`\Delta HI_{\max}`$ is the
crop's allowed increase of HI (%).

and dry yield at the end of the season ($`N`$ = maturity or last simulated day) is

```math
Y = B_N \cdot HI_N .
\qquad\qquad (28)
```

## 10. Mass-balance conservation identity

Every daily step satisfies, to floating-point precision,

```math
\Delta S_t = S_t - S_{t-1} = P_t + I_t - RO_t - DP_t - E_t - T_{r,t},
\qquad
\left|\Delta S_t - (P_t + I_t - RO_t - DP_t - E_t - T_{r,t})\right| < 10^{-6}\ \mathrm{mm},
\qquad\qquad (29)
```

together with the bound

```math
0.5\,\theta_{\mathrm{PWP}} \le \theta_{l,t} \le \theta_{\mathrm{SAT}} \quad \forall\, l, t .
\qquad\qquad (30)
```

Both are enforced by construction (Sections 5–8) and asserted on every day of
every preset crop × soil × management combination by
`tests/test_water_balance.py`; observed closure errors are of order $`10^{-13}`$ mm.

## 11. Simplifications relative to FAO AquaCrop and validation status

The following are deliberate simplifications of the full AquaCrop v7 algorithms
and are the first candidates for revision during benchmarking:

- No capillary rise from a shallow groundwater table, no surface ponding or bunds
  (the rice preset is therefore an aerobic, non-ponded approximation), and no
  soil-salt transport; salinity is a constant root-zone $`EC_e`$.
- The infiltration of a day is routed in a single drainage cascade, limited by
  $`K_{\mathrm{sat}}`$ at the surface, rather than AquaCrop's compartment-by-compartment
  infiltration with surface storage.
- No aeration stress and no temperature stress on biomass ($`K_{s,b}`$).
- Pollination failure is driven by heat only, with a linear response between
  $`T_{\mathrm{heat,crit}}`$ and $`T_{\mathrm{heat,lethal}}`$. AquaCrop also counts water and cold
  stress during flowering and uses a logistic temperature response.
- Soil fertility stress scales $`WP^{*}`$ only (no effect on $`CC_x`$, $`CGC`$ or
  canopy decline).
- The soil profile is uniform: layered soils must be represented by one set of
  hydraulic properties.
- Crop and soil presets are illustrative values within published AquaCrop ranges,
  not calibrated cultivar or soil files.

**Validation status: alpha, not yet verified against FAO AquaCrop v7.x `.OUT`
files.** Daily mass-balance closure (Eq. 29) and state bounds (Eq. 30) are
verified on every run. `benchmarks/fao_benchmark.py` compares the engine with
AquaCrop 6.1 season outputs (FAO Training Handbook Tunis wheat and Brussels
potato) and with daily outputs of the official open-source AquaCrop (KU Leuven,
v7.3 test case and five Tunis, Champion and Hyderabad cases); the current
numbers are in `benchmarks/RESULTS.md`. Canopy cover and transpiration agree
closely in the water-driven cases, but the gaps listed above remain, so no
benchmark is yet claimed to pass and results should be treated as illustrative.

## References

- Allen, R. G., Pereira, L. S., Raes, D., & Smith, M. (1998). *Crop evapotranspiration: Guidelines for computing crop water requirements.* FAO Irrigation and Drainage Paper No. 56. Rome: FAO.
- Hsiao, T. C., Heng, L., Steduto, P., Rojas-Lara, B., Raes, D., & Fereres, E. (2009). AquaCrop—The FAO crop model to simulate yield response to water: III. Parameterization and testing for maize. *Agronomy Journal*, 101(3), 448–459. https://doi.org/10.2134/agronj2008.0218s
- McMaster, G. S., & Wilhelm, W. W. (1997). Growing degree-days: one equation, two interpretations. *Agricultural and Forest Meteorology*, 87(4), 291–300. https://doi.org/10.1016/S0168-1923(97)00027-0
- Raes, D., Steduto, P., Hsiao, T. C., & Fereres, E. (2009). AquaCrop—The FAO crop model to simulate yield response to water: II. Main algorithms and software description. *Agronomy Journal*, 101(3), 438–447. https://doi.org/10.2134/agronj2008.0140s
- Steduto, P., Hsiao, T. C., & Fereres, E. (2007). On the conservative behavior of biomass water productivity. *Irrigation Science*, 25(3), 189–207. https://doi.org/10.1007/s00271-007-0064-1
- Steduto, P., Hsiao, T. C., Raes, D., & Fereres, E. (2009). AquaCrop—The FAO crop model to simulate yield response to water: I. Concepts and underlying principles. *Agronomy Journal*, 101(3), 426–437. https://doi.org/10.2134/agronj2008.0139s
- Steduto, P., Hsiao, T. C., Fereres, E., & Raes, D. (2012). *Crop yield response to water.* FAO Irrigation and Drainage Paper No. 66. Rome: FAO.
- Vanuytrecht, E., Raes, D., & Willems, P. (2011). Considering sink strength to model crop production under elevated atmospheric CO₂. *Agricultural and Forest Meteorology*, 151(12), 1753–1762.
- Vanuytrecht, E., Raes, D., Willems, P., & Geerts, S. (2012). Quantifying field-scale effects of elevated carbon dioxide concentration on crops. *Climate Research*, 54(1), 35–47.
