# Tide Levels Calculator

*Harmonic analysis, astronomical tide prediction and tidal reference levels for Portugal and a global station database*

## Abstract

An astronomical tide prediction combines two types of evidence. Celestial mechanics specifies the frequencies and slowly varying astronomical modulation. Observations at a gauge determine the local amplitudes, phases and vertical reference. This distinction, developed by Doodson(1921), Schureman(1958) and Parker(2007), governs both the structure of the Tide Constituent Database (TCD) and the numerical methods described here. The software implements an inverse problem, the estimation of harmonic constants from time series, and a forward problem, the reconstruction of water levels, turning points and statistical reference levels. Nine independent Rust programs generate astronomical terms, estimate and exchange harmonic constants, maintain databases and compute predictions. The offline calculators `tide_portugal.html` and `tide_kelvin.html` share the Portuguese prediction model. The latter also displays a ten-wheel reconstruction of Kelvin’s (1872) tide-predicting machine calibrated for Cascais. A standalone viewer, `tide_machine.html`, shows the machine’s FreeCAD assembly in 3D.

**Keywords** — harmonic constants, equilibrium arguments, nodal modulation, high and low water, tide gauges, chart datum, Cascais, Madeira, Azores.

## Chapter 1. Physical origin and coastal expression of the tide

### 1.1 Differential attraction and equilibrium response

Hicks(2006), McCully(2006) and Simon(2013) describe the tide as a response to differences in gravitational acceleration across the Earth. For a body of mass $M$ at geocentric distance $R$, let $r$ be distance from the Earth's centre, $\psi$ the angle from the direction of the body and $G$ the gravitational constant. Removing the spatially constant and uniformly accelerating terms from the external potential gives, in the positive potential convention,

$$U=GM\left[\frac{1}{\sqrt{R^2+r^2-2Rr\cos\psi}}-\frac{1}{R}-\frac{r\cos\psi}{R^2}\right],$$

$$U=\frac{GMr^2}{R^3}\frac{3\cos^2\psi-1}{2}+O\left(\frac{GMr^3}{R^4}\right).$$

The leading tide-generating term scales as $M/R^3$. This explains the importance of the nearby Moon despite the much greater mass of the Sun. The two maxima of the degree-two term lie in opposite directions. A rigid Earth covered by a freely adjusting ocean would have an equilibrium displacement approximately $U/g_0$, with $g_0$ the local acceleration of gravity and a spatially uniform adjustment for conservation of water volume. Solid Earth deformation, loading, continents and ocean dynamics modify this idealisation.

At latitude $\phi$, declination $\delta$ and local hour angle $H$, the spherical triangle gives

$$\cos\psi=\sin\phi\sin\delta+\cos\phi\cos\delta\cos H.$$

Squaring this expression produces a slowly varying part and terms in $\cos H$ and $\cos 2H$. These are the physical origins of the long-period, diurnal and semidiurnal bands. Varying distance, declination, orbital orientation and the relative motion of the Sun and Moon split each band into lines. A constituent is one such periodic component with a defined argument. Doodson(1921) decomposes the forcing into combinations of astronomical angles. Simon and Page(2017) give standard constituent identifications. Names such as `M2` and `K1` are labels for particular definitions. The trailing integer usually identifies the species, or approximate cycles per solar day.

#### The tidal tensor and the separation into species

The most useful quantity for predicting relative motion is the gradient of the disturbing potential. Let $\mathbf n$ point from the Earth's centre to the attracting body, and let $\mathbf r$ locate an observer relative to the centre. Differentiating the degree-two term gives the leading differential acceleration

$$\mathbf a_2=\frac{GM}{R^3}\left[3\mathbf n(\mathbf n\cdot\mathbf r)-\mathbf r\right].$$

Along the Earth–body axis the eigenvalue of this linear map is $2GM/R^3$. In each transverse direction it is $-GM/R^3$. The sum of the three eigenvalues vanishes. The opposing radial maxima thus belong to a single quadrupolar field. On the sphere, increasing $\psi$ away from the sub-body point gives the tangential acceleration $a_\psi=-(3GMr/2R^3)\sin 2\psi$. The horizontal component vanishes directly beneath the body and reaches its greatest magnitude at an angular distance of $45^\circ$ in this approximation. Its action over an extended water body is central to the dynamical treatment in chapters 3 and 5 of Pugh and Woodworth(2014).

Write $P_2(x)=(3x^2-1)/2$. Substituting the spherical triangle into this polynomial gives an exact decomposition of the degree-two angular dependence,

$$P_2(\cos\psi)=B_0+B_1\cos H+B_2\cos 2H,$$

$$B_0=P_2(\sin\phi)P_2(\sin\delta),\qquad B_1=\tfrac34\sin 2\phi\sin 2\delta,\qquad B_2=\tfrac34\cos^2\phi\cos^2\delta.$$

For fixed declination, $B_0$ is independent of the hour angle. As declination and distance vary, this term supplies long-period forcing. $B_1$ changes sign across the equator and as the body crosses the celestial equator. It contributes to the inequality of successive high waters. The coefficient $B_2$ is nonnegative. When it is positive the term $B_2\cos 2H$ has two maxima in a full turn of $H$. A vanishing *local* diurnal forcing at the equator is compatible with a diurnal water-level signal arriving from elsewhere. These latitude functions describe the forcing. Multiplying measured station amplitudes by them again would corrupt the calibrated response. Chapter 4 of Hicks(2006) and the account in Gerkema(2019) discuss the distinction between declinational forcing and the resulting tide.

#### The moving seabed and the observed surface

A tide gauge senses the surface relative to its local support. In a simplified elastic, degree-two equilibrium model, a direct potential $U_2$ induces an additional gravitational potential $k_2U_2$ and an upward solid-surface displacement $h_2U_2/g_0$. Here $k_2$ and $h_2$ are body-tide Love numbers. The relative equilibrium height, apart from a spatial constant, is therefore

$$\eta_{\mathrm{eq,rel}}=(1+k_2-h_2)\frac{U_2}{g_0}.$$

The sign of $h_2$ follows from measuring the water relative to the displaced ground. This schematic expression assumes a linear response and omits the gravitational attraction and elastic loading due to the redistributed ocean water. A global dynamical solution couples that load to the water-height field over the ocean. Egbert and Erofeeva(2002) describe the self-attraction and loading term in a dynamical inversion. Weis, Thomas and Sündermann(2008) illustrate direct forcing with astronomical ephemerides. A station fit already contains the coherent part of these effects in the chosen observation frame. The programs do not apply a separate elastic correction to the fitted amplitudes.

#### From orbital motion to spectral lines

For a nearly elliptical orbit with semimajor axis $a$, eccentricity $e$ and mean anomaly $\mathcal M$, the first-order distance law $R/a\simeq1-e\cos\mathcal M$ gives $(a/R)^3\simeq1+3e\cos\mathcal M$. Multiplying a carrier $\cos\theta$ by this distance factor alone gives

$$\cos\theta+\frac{3e}{2}\left[\cos(\theta+\mathcal M)+\cos(\theta-\mathcal M)\right].$$

The resulting side frequencies are separated from the carrier by the anomalistic frequency. The orbital angular velocity also varies, producing phase modulation. The two effects permit unequal sideband amplitudes. For the lunar semidiurnal group these mechanisms help explain the neighbouring elliptic lines `N2` and `L2`. The simple distance expansion cannot supply their local amplitudes. Doodson(1921) developed the astronomical series systematically. Cartwright and Tayler(1971) used an ephemeris-based development, and Cartwright and Edden(1973) published corrected tables. A label shared between catalogues is only the first step in matching an argument, speed, normalisation and phase convention.

### 1.2 Propagation, resonance and distortion

Case(2000) traces the development from equilibrium explanations to the dynamical theory of tides. The response at a port depends on the water body through which the wave has travelled. A linear depth-averaged description with still-water depth $D$, free-surface anomaly $\eta$, horizontal velocity $\mathbf v$, upward unit vector $\mathbf k$, Coriolis parameter $f_c=2\Omega\sin\phi$ and linear drag coefficient $\lambda$ is

$$\frac{\partial\eta}{\partial t}+\nabla\cdot(D\mathbf v)=0,$$

$$\frac{\partial\mathbf v}{\partial t}+f_c\mathbf k\times\mathbf v =-g_0\nabla\eta+\nabla U-\lambda\mathbf v.$$

In constant depth without rotation or drag, the free long-wave speed is $\sqrt{g_0D}$. Shoaling, reflection, basin geometry, resonance and friction change both amplitude and phase. A rotating wave may encircle an amphidromic point where a constituent's amplitude approaches zero and its phase becomes poorly determined. Simon(2013) and Boon(2004) explain why two nearby ports can experience very different high-water times. These equations explain the observed response. The prediction model reconstructs it from station constants. It has no spatial mesh or hydrodynamic boundary solver.

The nonlinear transport term $\nabla\cdot(\eta\mathbf v)$, advective acceleration and nonlinear bed stress transfer variance to other frequencies. The identity

$$\cos a\cos b=\tfrac12\lbrace \cos(a+b)+\cos(a-b)\rbrace$$

explains both overtides, such as `M4` at twice the `M2` frequency, and compound tides, such as `MS4` at the sum of `M2` and `S2`. Their relative phases can shorten the rise and lengthen the fall or produce shoulders and secondary extrema. A water-level maximum need not coincide with slack current. The relation between elevation and velocity depends on the mixture of progressive and standing motion, as discussed by the International Hydrographic Organization(2005) and Parker(2007). This organisation is abbreviated IHO below.

#### Energy, propagation and the relative phase of current and elevation

Consider the linear equations above with fixed bathymetry and constant density $\rho$. Multiplying momentum by $\rho D\mathbf v$ and continuity by $\rho g_0\eta$ gives the depth-integrated mechanical energy per unit horizontal area $\mathcal E$ and its horizontal flux $\mathbf F_E$,

$$\mathcal E=\frac{\rho}{2}\left(D|\mathbf v|^2+g_0\eta^2\right),\qquad \mathbf F_E=\rho g_0 D\eta\mathbf v,$$

$$\partial_t\mathcal E+\nabla\cdot\mathbf F_E=\rho D\mathbf v\cdot\nabla U-\rho D\lambda|\mathbf v|^2.$$

The Coriolis term vanishes from the energy balance because the acceleration is perpendicular to velocity. It still controls propagation and spatial structure. In a periodic state the cycle mean of the storage term vanishes. A region can dissipate energy supplied through its boundary even when local astronomical work is small. This is one reason why the local generating potential alone cannot determine a port's range. Egbert and Ray(2000) inferred appreciable deep-ocean dissipation from satellite altimetry and dynamical constraints. Garrett and Kunze(2007) describe how flow over topography converts part of the depth-uniform tide into internal waves in a stratified ocean.

The distinction can be made quantitative in a straight channel. With $c=\sqrt{g_0D}$ and $k=\omega/c$, a right-going free wave of elevation amplitude $A$ has

$$\eta=A\cos(kx-\omega t),\qquad v_x=\frac{c}{D}A\cos(kx-\omega t).$$

Elevation and velocity then peak together, and $\langle F_{E,x}\rangle=\rho g_0 cA^2/2$. Add an equally strong reflected wave. The elevation amplitudes add at a closed end, while the two velocities cancel there,

$$\eta=2A\cos kx\cos\omega t,\qquad v_x=2A\frac{c}{D}\sin kx\sin\omega t.$$

Away from nodes the oscillations are in temporal quadrature and the mean energy flux is zero. Between these limiting cases, partial reflection and friction change the phase difference continuously. Chapter 6 of Boon(2004) and sections 3.4.3 and 7.7 of Parker(2007) explain the consequence for tidal streams. Slack water must be established from a current record or a current model. An elevation maximum at a nearby gauge is insufficient information.

#### Basin modes, rotation and cotidal phase

Take a channel of length $L_b$ closed at $x=0$ and forced at $x=L_b$ with complex elevation $\hat\eta_b$. A frictionless nonrotating solution satisfying zero normal velocity at the head is

$$\hat\eta(x)=\hat\eta_b\frac{\cos(kx)}{\cos(kL_b)}.$$

The first resonant limit occurs near $kL_b=\pi/2$, or a free period $4L_b/c$. With $g_0=9.81\thinspace{}\mathrm{m}\thinspace{}\mathrm{s}^{-2}$, a depth of 4,000 m gives $c\simeq198.1\thinspace{}\mathrm{m}\thinspace{}\mathrm{s}^{-1}$ and a depth of 40 m gives $c\simeq19.81\thinspace{}\mathrm{m}\thinspace{}\mathrm{s}^{-1}$. In the second idealisation the `M2` quarter wavelength is approximately 221 km. Friction, variable depth and radiation through the mouth limit amplification and shift the phase. This scale calculation illustrates how similar incident tides can generate different harbour responses. It provides no fitted resonance length for Cascais. See chapter 6 of Gerkema(2019) and chapters 5–6 of Pugh and Woodworth(2014).

With uniform rotation and depth, the free plane-wave branch of the linear system has dispersion relation

$$\omega^2=f_c^2+g_0D(k_x^2+k_y^2).$$

A coastline permits another kind of solution. Put the boundary along $x$, water at $y>0$ and $f_c>0$. With zero cross-shore velocity, the alongshore momentum and continuity equations permit propagation at $c$, while $f_cv_x=-g_0\partial_y\eta$ gives

$$\eta=A\exp(-y/R_d)\cos(kx-\omega t),\qquad R_d=c/|f_c|.$$

This coastal Kelvin wave travels with the coast to its right in the Northern Hemisphere. Reversing the sign of $f_c$ reverses the allowed propagation direction for decay into the same ocean. The coastal solution helps explain why a simple cutoff inferred from the plane-wave dispersion relation cannot be applied to an entire coastal tide.

For one frequency, a chart of complex amplitudes $Z(\mathbf x)=A(\mathbf x)e^{-\mathrm i g(\mathbf x)}$ has contours of constant $A$ and cotidal lines of constant $g$ at a common phase reference. Near a simple amphidromic zero of $Z$, both real and imaginary parts vanish. The phase at the zero is undefined and can wind through a full turn around it. Simon(2013) describes the distinct patterns of different constituents. Interpolating wrapped phases directly can create a fictitious lag, particularly around such a zero. The editor map displays station positions. Subordinate predictions use explicit parent corrections and perform no spatial interpolation between nearby map symbols.

#### Nonlinear distortion and the direction of asymmetry

Write the total water depth as $D+\eta$. The size of nonlinear mass transport relative to the linear term scales as $A/D$ for comparable horizontal scales. Advective acceleration relative to local acceleration scales as $U_c/(\omega L_c)$ for a current scale $U_c$ and variation length $L_c$. Quadratic bed stress introduces a further acceleration proportional to $|\mathbf v|\mathbf v/(D+\eta)$. A product of two equal-frequency oscillations can generate both a steady contribution and a second harmonic. The frequency relation alone cannot establish whether a fitted constituent arose locally, propagated in, or contains an unresolved contribution at a nearby frequency. Friedrichs and Aubrey(1988) show how friction and intertidal storage influence tidal asymmetry in shallow estuaries. In sections 2.3.2–2.3.5, Parker(2007) treats the associated overtides, compound tides and mean effects.

For an instructive two-term reduction let $\theta$ be the local `M2` phase, take $A>0$, and retain a weak `M4` of amplitude $B$. Assuming an exactly doubled astronomical argument, define $\alpha=2g_{M2}-g_{M4}$ and express all angles inside the equations in radians. Then

$$\eta=A\cos\theta+B\cos(2\theta+\alpha),\qquad \frac{d\eta}{d\theta}=-A\sin\theta-2B\sin(2\theta+\alpha).$$

Expanding the derivative near $\theta=0$ and $\pi$ gives the angular shifts of the high and low from a pure `M2` turn,

$$\delta\theta_H\simeq-2(B/A)\sin\alpha,\qquad \delta\theta_L\simeq+2(B/A)\sin\alpha.$$

The high-to-low duration changes by approximately $4(B/A)\sin\alpha/\omega_{M2}$, with the opposite change in the low-to-high duration. The two elevations at the turns both acquire the first-order increment $B\cos\alpha$. Consequently the midpoint of the two extrema can move even while the period mean of the two cosines remains zero. This supplies a concrete mechanism for a difference between mean tide level and the harmonic intercept.

At Cascais the browser values $A=0.989191$ m, $B=0.010365$ m and $\alpha=303.545^\circ$ imply a high about 2.07 min later and a low about 2.07 min earlier in this unmodulated reduction. The predicted quarter-diurnal response also contains `MS4` and other terms. The executable solves the derivative of the complete model. A distortion of elevation alone cannot establish net sediment transport or even the asymmetry of the local current.

### 1.3 Frequencies, beats and tidal character

The following frequencies come from the Portuguese TCD. For speed $\sigma$ in degrees per mean solar hour, the period is $P=360/\sigma$ hours. Annual nodal modulation changes the effective amplitude and argument of a constituent. The catalogue speed remains fixed in a database.

| Code | Component | Speed (°/h) | Period (h) |
| --- | --- | ---: | ---: |
| M2 | Principal lunar semidiurnal | 28.9841042 | 12.42060 |
| S2 | Principal solar semidiurnal | 30.0000000 | 12.00000 |
| N2 | Larger lunar elliptic semidiurnal | 28.4397295 | 12.65835 |
| K2 | Lunisolar semidiurnal | 30.0821373 | 11.96723 |
| K1 | Lunisolar diurnal | 15.0410686 | 23.93447 |
| O1 | Principal lunar diurnal | 13.9430356 | 25.81934 |
| P1 | Principal solar diurnal | 14.9589314 | 24.06589 |
| Q1 | Larger lunar elliptic diurnal | 13.3986609 | 26.86836 |
| M4 | First overtide of M2 | 57.9682084 | 6.21030 |
| MS4 | Compound of M2 and S2 | 58.9841042 | 6.10334 |
| M6 | Second overtide of M2 | 86.9523126 | 4.14020 |
| MF | Lunar fortnightly | 1.0980331 | 327.85897 |
| MM | Lunar monthly | 0.5443747 | 661.30920 |
| SSA | Solar semiannual | 0.0821373 | 4382.90521 |
| SA | Solar annual | 0.0410686 | 8765.82109 |

The lunar semidiurnal period is about 12 h 25 min. A pair of successive `M2` cycles therefore extends about 50 min beyond a solar day. The spacing of `M2` and `S2` gives a beat period $360/|\sigma_{S2}-\sigma_{M2}|$ of about 354.37 h or 14.77 days. Ignoring annual modulation for this illustration, the envelope amplitude of the pair at phase separation $\Delta$ is

$$A_{\mathrm{env}}=\sqrt{A_M^2+A_S^2+2A_M A_S\cos\Delta}.$$

Approximate spring and neap ranges are $2(A_M+A_S)$ and $2|A_M-A_S|$. At Cascais they are 2.6675 and 1.2892 m using the full-precision amplitudes. The spring and neap ranges calculated from the browser model’s 2020–2038 events are 2.8126 and 1.2655 m. The two estimates differ in both the constituent set and the method of selecting tides. The largest range need not fall exactly at new or full moon. Local phase response gives an age of the tide. Lunar perigee, declinational inequality and the approximately 18.6-year regression of the lunar nodes introduce further variation. Schureman(1958) and Parker(2007) distinguish these modulations from a secular change of mean level.

### 1.4 What the beat period predicts

For a fixed epoch and two lines define $\Theta_M=\omega_M t+\varphi_M$ and $\Theta_S=\omega_S t+\varphi_S$. The identity in Section 1.3 follows from writing the sum as the real part of

$$e^{\mathrm i\Theta_M}\left(A_M+A_Se^{\mathrm i(\Theta_S-\Theta_M)}\right).$$

The quantity in parentheses has both a modulus and an argument. Thus interference modulates **timing as well as range**. For $\Delta=\Theta_S-\Theta_M$ the phase added to the lunar carrier is

$$\chi=\mathrm{atan2}\left(A_S\sin\Delta,A_M+A_S\cos\Delta\right).$$

The instantaneous phase rate is $\omega_M+d\chi/dt$. A change of envelope amplitude contributes separately to the condition for an extremum. It follows that even the two-line tide need not have highs exactly one lunar semidiurnal period apart. In the equal-amplitude limit the envelope can pass through zero, where its phase ceases to be defined. A fitted phase becomes particularly sensitive to noise as the carrier amplitude decreases.

The mean astronomical `M2` and `S2` arguments agree modulo $360^\circ$ at mean syzygy in the simplified expansion without nodal correction. The local envelope reaches its maximum when the local phases agree. In degrees and hours the corresponding two-line delay from alignment is

$$t_{\mathrm{age}}=\frac{(g_{S2}-g_{M2})\bmod360^\circ}{\sigma_{S2}-\sigma_{M2}}.$$

At Cascais, $g_{S2}=91.04928^\circ$ and $g_{M2}=65.18924^\circ$ give 25.455 h. This is a conventional two-constituent measure of age, modulo one spring–neap cycle. The approximation refers to mean arguments. Actual lunar quarters, perigee, nodal modulation, additional constituents and the criterion used to choose a spring range alter the event-based delay. In chapter VIII, section 1.1.2, Simon(2013) discusses this distinction. The signed lags in `statistics.exe` use the four-turn windows in Section 7.3.

| Two lines | Absolute speed difference (°/h) | Beat (days) | Interpretation |
|---|---:|---:|---|
| M2 and S2 | 1.0158958 | 14.7653 | Principal spring–neap envelope |
| K1 and O1 | 1.0980330 | 13.6608 | Modulation of the diurnal band |
| M2 and N2 | 0.5443747 | 27.5546 | Anomalistic lunar modulation |
| K1 and P1 | 0.0821372 | 182.6213 | Close diurnal pair |
| K2 and S2 | 0.0821373 | 182.6211 | Close semidiurnal pair |

These are differences of catalogue speeds. A slowly varying envelope of two sinusoids does not by itself add a low-frequency term to the *linear* height spectrum. Rectification, multiplication, or observing the sequence of successive ranges can expose a difference frequency. An independent long-period height term must have its own coefficient. Confusing the 14.7653-day beat with the 13.6608-day lunar fortnightly period would conflate two different mechanisms.

### 1.5 Admittance, satellites and the nodal cycle

In a linear frequency-domain description, write a complex elevation $\hat\eta_j$ as the product of a complex forcing coefficient $\hat U_j/g_0$ and a complex response $Y(\omega_j)$. The modulus of $Y$ describes amplification and its argument describes phase rotation under the chosen Fourier convention. Munk and Cartwright(1966) treat tidal prediction through the frequency response to astronomical forcing. In a spatially distributed ocean, the response at a port can depend on remote forcing. An empirical admittance is defined relative to a stated reference input, and division by a small local forcing can be ill conditioned.

Suppose a primary line has satellites with complex forcing ratios $r_ke^{\mathrm i\beta_k}$ and small angular-frequency offsets $\delta\omega_k$. If the nearby lines share approximately the same response, their sum factors into a carrier and a slowly varying complex quantity,

$$Q(t)=1+\sum_k r_ke^{\mathrm i(\delta\omega_k t+\beta_k)} =f(t)e^{\mathrm i u(t)}.$$

Thus $f=|Q|$ and $u=\arg Q$. A correction to amplitude and phase is an economical representation of a group of close frequencies. The regression of the lunar nodes produces important sideband spacings near one cycle in 18.61 years. The motion of lunar perigee supplies further long modulations. Haigh, Eliot and Pattiaratchi(2011) show that the modulation of high tidal levels depends on the local mix of constituents. A 19-year analysis is useful for sampling the nodal cycle, although the other arguments do not simultaneously return to their initial phases.

The annual factors below are the minima and maxima of the 19 **stored annual rows** from 2020 through 2038 and the value for 2026 in the Portuguese database. These dimensionless factors illustrate the variation that a single universal correction would miss. The last column gives nominal amplitudes in metres from the browser fit.

| Tidal line | Minimum $f$ | $f$ in 2026 | Maximum $f$ | Cascais $A$ (m) |
|---|---:|---:|---:|---:|
| M2 | 0.9636 | 0.9674 | 1.0378 | 0.989191 |
| S2 | 1.0000 | 1.0000 | 1.0000 | 0.344584 |
| K1 | 0.8818 | 1.1031 | 1.1120 | 0.069859 |
| O1 | 0.8059 | 1.1668 | 1.1814 | 0.059824 |
| K2 | 0.7464 | 1.2815 | 1.3131 | 0.097657 |
| M4 | 0.9285 | 0.9358 | 1.0770 | 0.010365 |

The table gives corrections to individual terms. Taking the maximum of every column simultaneously would lose the date and phase relationships needed for an actual high water. The constant factor for `S2` is a property of this definition. Changes in the observed `S2` amplitude can still arise from ocean dynamics or atmospheric forcing. The rapidly varying response of an estuary can also violate the shared-response approximation for a satellite group. In section 2.3.4, Parker(2007) discusses the effects of nonlinearity on node factors. Section 9.3 specifies the separate basic, compound and satellite calculations in `congen.exe`.

## Chapter 2. Observations, vertical reference and interpretation

### 2.1 From a gauge reading to an analysable series

The Intergovernmental Oceanographic Commission(1985, 1994, 2002), hereafter IOC, treats the gauge, clock, benchmarks, levelling history and data checks as parts of one measuring system. Record the sensor type, stilling-well or pressure response where relevant, sampling and averaging windows, time standard, units, gauge zero, calibration history and benchmark ties. A sensor replacement can introduce a step. An error in clock time produces a phase error proportional to frequency. A positive timing error of one minute corresponds in magnitude to $28.9841042/60=0.4831^\circ$ at `M2`. A datum shift enters the constant term directly.

A useful decomposition of a measured height is

$$y(t)=Z_0+\eta_{\mathrm{astro}}(t)+b(t-t_{\ast})+\eta_{\mathrm{met}}(t) +\eta_{\mathrm{river}}(t)+\eta_{\mathrm{wave}}(t)+\epsilon(t).$$

This bookkeeping model allows interactions and covariance. Pressure and wind may excite basin oscillations or amplify water levels during high tide. The equilibrium inverse-barometer approximation $\Delta\eta\approx-\Delta p/(\rho g_0)$ gives about 1 cm of rise per 1 hPa decrease for seawater of density $1025\thinspace{}\mathrm{kg\thinspace{}m^{-3}}$. It neglects wind stress, coastal geometry and adjustment time. Vieira, Antunes and Taborda(2012) examine meteorological residuals at Cascais. Antunes, Luís and Matias(2010) document a short-period atmospheric disturbance in southern Portugal. These terms are outside the prediction routines. A fitted annual harmonic may nevertheless contain seasonal meteorological energy.

For analysis, inspect impossible values, flat runs, spikes, jumps, duplicate timestamps, irregular intervals, changes of time basis and gaps. Preserve the observed times. Zero filling introduces artificial steps and frequency leakage. A detrended series with times $t_i$, levels $y_i$ and arithmetic means $\bar t,\bar y$ is formed in the Portuguese preprocessing workflow by

$$\hat b=\frac{\sum_i(t_i-\bar t)(y_i-\bar y)}{\sum_i(t_i-\bar t)^2},\qquad y_i^{\ast}=y_i-\hat b(t_i-\bar t).$$

This subtraction preserves the unweighted sample mean. The Cascais workflow then shifts the detrended series to a mean of 2.3000 m above ZH (Section 10.5). A sample mean can differ from a time-weighted mean when the record has gaps. The slope can absorb part of an unresolved long period. Document the original record and interval before interpreting a trend. For harmonic fitting, use a headerless series of UTC Unix seconds and heights in metres. In the Portuguese analysis, each `*.detrended.txt` series was matched to its station metadata and constituent definitions. The station catalogue specifies the mean level and reference plane. Reproducing a stored prediction therefore requires more than the fitted oscillatory coefficients.

### 2.2 Gauge zero, chart datum and mean level

The National Oceanic and Atmospheric Administration (NOAA) distinguishes a vertical origin, a time mean, averages of turning points and elevations tied to survey marks in its datum manuals. NOAA(2000a, 2003) also explains how benchmark ties preserve a datum when a gauge changes. For an upward-positive physical elevation $z$ and datum elevation $z_D$, the reported height is $h_D=z-z_D$. Changing the origin to $D'$ gives

$$h_{D'}=h_D+(z_D-z_{D'}).$$

A common constant shift leaves tidal ranges and oscillatory amplitudes unchanged. It changes all absolute levels and the interpretation of a fixed-height threshold. A local chart datum, an ellipsoid, a geoid and an adopted national height datum require surveyed transformations. A phase correction cannot transform between them.

The Portuguese record label `ZH` denotes hydrographic zero (*Zero Hidrográfico*). Antunes(2008) illustrates the changing local mean and range along the Tagus estuary relative to an adopted plane. The Instituto Hidrográfico(2012, 2025) describes the vertical references and time conventions of its tide tables. The distinction matters at Cascais.

| Cascais reference | Height (m) |
| --- | ---: |
| Separation in the Cascais chart reference description | 2.08 |
| Mean shown in the University of Lisbon compilation | 2.31 |
| `Z0` in `portugal.tcd` | 2.30 |
| Integrated prediction for 2020–2038 | 2.30 |

The first value is the separation of hydrographic zero below the adopted Cascais 1938 mean. The second is the characteristic level in the 2024 University of Lisbon compilation. The third is the additive level used by this solution above the station’s ZH. The last is the time mean of the computed curve, rounded to millimetres.

The Faculty of Sciences, University of Lisbon(2024) also gives Cascais mean spring high and low waters of 3.65 and 0.97 m and mean neap high and low waters of 2.93 and 1.68 m. The numerical proximity of two elevations does not establish a common epoch or reduction method. Antunes(2012, 2014b) discusses why revising a vertical reference requires an explicit treatment of epoch and physical realisation. Applying 2.08 m as a blanket adjustment to the database would change every absolute prediction and would double-count an origin already represented by the station constant.

### 2.3 Regional evidence and limits of transfer

Reis and Martins(2005) describe the characterisation of a port through its constituent set, range and local morphology. Martins and Reis(2007) examine changes in estimated mean and seasonal components across record segments at Leixões. In their Table 1, Antunes and Godinho(2011) report Cascais amplitudes of 0.991, 0.346, 0.212 and 0.098 m for `M2`, `S2`, `N2` and `K2` in a 23-constituent solution. The current Cascais fit gives 0.989191, 0.344584, 0.211780 and 0.097657 m respectively. These are distinct analyses. Direct phase comparisons first require the same epoch, phase sign, meridian, astronomical basis and nodal convention. Godinho(2011) studies the temporal stability of `M2` and `S2` at Cascais. Their evolution is one reason to test a solution on observations withheld from the fit.

Martins, Serpa and Reis(2004, 2005) consider the renewal of harmonic constants as port morphology, dredging and sedimentation change. An amplitude and a lag form a vector. To compare several independent estimates of one line, define $z_k=A_k e^{-\mathrm i g_k}$ with angles in radians. A weighted complex mean $\bar z=\sum w_k z_k/\sum w_k$ gives amplitude $|\bar z|$ and lag $-\arg\bar z$ modulo a full turn. It avoids averaging 359° and 1° to give 180°. Widely scattered phases may reflect small amplitudes or unresolved neighbouring lines. The numerical fit in Chapter 10 instead estimates one simultaneous solution for each input record.

V. F. C. Antunes(2012) describes physical height marks at Viana do Castelo. C. Antunes(2011, 2019) and Mendes, Barbosa and Carinhas(2020) discuss long records and vertical land motion. In a common upward-positive reference frame the rate of relative sea-level change is the rate of sea-surface elevation change minus the rate of land elevation change. Harmonic reconstruction alone cannot separate them. Antunes(2010, 2016) examines changes in the estimated rate of mean-level rise, and Antunes(2014a) considers extreme events. Coastal flood assessment also requires terrain, exposure, waves and joint probabilities. Rocha, Antunes and Catita(2016, 2019, 2020) address the mainland coast. Sousa, Antunes and Catita(2016) examine the Lisbon waterfront. Adding an independently estimated extreme surge to the highest predicted tide does not assign that sum a return period.

### 2.4 What an observation represents

The measuring system acts on the tide before the least-squares fit sees a number. The Intergovernmental Oceanographic Commission(1985, 1994, 2002) treats gauge installation, sampling, quality control and datum continuity. For a linearised instrument with impulse response $K$, write an idealised sample at recorded time $t_i$ as

$$y_i=b_i+\int_{-\infty}^{\infty}K(s)\thinspace{}h(t_i-\delta_i-s)\thinspace{}ds+\epsilon_i,\qquad \int K(s)\thinspace{}ds=1.$$

Here $b_i$ is an additive levelling error, $\delta_i$ is the amount by which the recorded clock is ahead of physical time and $\epsilon_i$ includes measurement noise. A constant $b_i$ can be absorbed by an intercept. A jump changes the spectrum, and a drifting $\delta_i$ gradually changes constituent phases. For an $e^{\mathrm i\omega t}$ input the complex gain of the instrument is $\int K(s)e^{-\mathrm i\omega s}\thinspace{}ds$. This expression separates amplitude loss from delay.

An arithmetic mean over a uniform continuous interval of duration $\Delta$ centred on its timestamp multiplies a line by $\mathrm{sinc}(\omega\Delta/2)$, with $\mathrm{sinc}\thinspace{}x=\sin(x)/x$ and value 1 at zero. If the timestamp marks the *end* of the same interval, the gain also contains $e^{-\mathrm i\omega\Delta/2}$. For a one-hour averaging period the amplitude ratios at the stored speeds are 0.98937 for `M2`, 0.95789 for `M4` and 0.90676 for `M6`. End-labelling adds a half-hour delay, equivalent to about $14.49^\circ$ at `M2`. An instantaneous hourly reading and an hourly average therefore require separate interpretation. The fitter accepts the submitted pairs as point values. It cannot infer an averaging kernel from the timestamp spacing.

For exact uniform samples at frequency $f_s$, a cosine of frequency $f$ is indistinguishable at those samples from a cosine at $f+nf_s$ for any integer $n$. Reflection through zero frequency also changes the phase sign. With one sample at the same UTC hour each day, `M2` at $28.9841042/15=1.9322736$ cycles per day appears at about 0.0677264 cycles per day. Its alias period is 14.7653 days. `S2` then appears constant. An apparent fortnightly oscillation in this daily sample can originate entirely in the semidiurnal carrier. Filtering before decimation addresses this mechanism. Subtracting a trend afterwards cannot recover the missing information. In chapters 2–3, Parker(2007) distinguishes sampling effects from physical modulation.

### 2.5 Meteorological residuals, mean levels and dependence

For an observed record and an astronomical reconstruction brought to the same clock, units and vertical reference, define the instantaneous **observed residual** as $r(t)=y(t)-\hat h(t)$. A slowly varying mean, pressure, wind stress, river discharge, waves, unresolved tides, instrument errors and errors of the harmonic model can all enter $r$. The distinction is particularly important for `SA` and `SSA`. In section 3.7.1, Parker(2007) discusses the atmospheric contribution at annual and semiannual periods. A fitted line at a known astronomical frequency can contain other processes at that frequency.

A static pressure perturbation $\Delta p$ over an ocean in hydrostatic adjustment suggests the inverse-barometer scale

$$\Delta\eta_{\mathrm{IB}}\simeq-\frac{\Delta p}{\rho g_0}.$$

At $\rho=1025\thinspace{}\mathrm{kg}\thinspace{}\mathrm{m}^{-3}$, a pressure decrease of 1 hPa corresponds to an elevation increase of approximately 9.95 mm. The idealisation neglects wind stress, basin boundaries, finite propagation speed and the spatial reference for the pressure anomaly. In a uniform shallow channel a steady along-channel wind stress $\tau_w$ balanced by hydrostatic pressure gradient would instead give $\partial_x\eta\simeq\tau_w/(\rho g_0D)$. These scales illustrate why an exposed shelf and a sheltered river reach can have different residuals. The tide executables accept no pressure or wind field. Neither adjustment is added during prediction.

#### Pressure correction of the Cascais observations

The observations in `cascais/harmgen_levels.txt` have already been corrected for the estimated equilibrium pressure response. For pressure $p$ in hPa, the correction has the opposite sign to the sea-level response above.

$$h_{\mathrm{corrected}}=h_{\mathrm{observed}}+\frac{100(p-p_{\mathrm{ref}})}{\rho g_0}.$$

The default reference is the mean of the hourly means for each pressure source. The run used $\rho=1025\thinspace{}\mathrm{kg}\thinspace{}\mathrm{m}^{-3}$ and $g_0=9.80665\thinspace{}\mathrm{m}\thinspace{}\mathrm{s}^{-2}$. The historical UHSLC record uses hourly ERA5 mean sea-level pressure at 38.75° N, 9.50° W. Each local gauge series uses its own barometer. During preprocessing, pressure was interpolated between readings from the same source up to three hours apart. Gaps in the water levels were preserved.

| Water-level source | Accepted observations | With pressure correction |
| --- | ---: | ---: |
| UHSLC_RQ | 362,920 | 362,920 |
| Cascais_radar | 1,341,973 | 1,340,149 |
| Cascais | 1,970,387 | 1,968,013 |
| **Total** | **3,675,280** | **3,671,082** |

The preprocessing run excluded 4,198 accepted observations that lacked matching pressure. The distributed series contains the remaining 3,671,082 corrected observations. Use it directly in `cascais/script.py`. Applying the correction again would count the estimated pressure response twice. Automated screening cannot rule out every measurement error. Wind effects and other meteorological residuals can remain after correction.

#### Timing of a storm surge

The timing of a storm matters. In a cycle window $W_i$, define the signed skew surge by

$$S_i=\max_{t\in W_i}y(t)-\max_{t\in W_i}\hat h(t).$$

The two maxima may occur at different instants. In general $S_i\leq\max_{t\in W_i}r(t)$, since $y(t)\leq\max_{W_i}\hat h+\max_{W_i}r$ throughout the window. A pure shift in time can produce large positive and negative instantaneous residuals with almost zero skew surge if both crests remain inside the window. Horsburgh and Wilson(2007) show how tide–surge interaction affects the timing of residual maxima. Williams et al.(2016) study the relationship between skew surge and tidal high water for flood estimation. Their results concern a specific quantity and evidence base. Any transfer of dependence assumptions to a particular Portuguese station requires local observations.

For a river-influenced station a time-dependent response could be expressed as $Z_j(t)=Z_{j0}+Z_{j1}q_r(t)$, with $q_r$ a centred discharge covariate and complex coefficients. The product with the tidal carrier introduces energy on both sides of the astronomical line. Matte, Jay and Zaron(2013) develop an analysis for nonstationary river tides. Haigh et al.(2020) review mechanisms that alter tides as bathymetry, coastlines and mean levels evolve. The station model in this publication holds local harmonic constants fixed. Its annual astronomical rows describe predictable orbital modulation. A change in the estuary must be investigated in observations and, where justified, represented by a different calibration.

## Chapter 3. Mathematical specification of the prediction routines

Schureman(1958) develops the classical separation into local constants and astronomical arguments. IHO(2006) describes exchange of harmonic constituents with nodal corrections. The equations below specify the conventions actually used by Tide Levels Calculator. They are particularly important when importing data from packages with different phase signs, year origins or time meridians.

### 3.1 Independent variable, phase and vertical calibration

Let $t$ be an integer Unix time in seconds and $t_y$ the UTC timestamp of 1 January of year $y$ at 00:00. Put $\tau_y=t-t_y$. Days use 86,400 model seconds. Leap years change $t_y$, and leap seconds have no separate sample. For constituent $j$ the database supplies

- $\sigma_j$ — Angular speed (degrees per hour).
- $A_j$ — Positive local amplitude (station height or current unit).
- $g_j$ — Stored epoch or lag (degrees, subtracted inside the cosine).
- $E_{jy}$ — Annual equilibrium argument including the phase correction, conventionally $V_0+u$ (degrees).
- $f_{jy}$ — Annual nodal amplitude multiplier (dimensionless).
- $Z_0$ — Harmonic reference level or current datum offset (output quantity in native units before conversion).
- $q$ — Reference time meridian, signed time east of Greenwich (seconds after decoding signed HHMM).
- $d,m,b$ — Common subordinate time shift, multiplier and level addition (seconds, dimensionless, native units).

Use $d=0$, $m=1$ and $b=0$ at a reference station. For a common correction satisfying the simple-offset test of `Predictor::new`, use its stored values directly. Define

$$\omega_j=\frac{\pi\sigma_j}{648000},\qquad a_{jy}=m A_j f_{jy},\qquad \theta_{jy}(t)=\omega_j(\tau_y+q-d)+\frac{\pi}{180}(E_{jy}-g_j).$$

The native oscillatory sum, its unblended water level and its derivatives are

$$p_y(t)=\sum_{j:A_j>0} a_{jy}\cos\theta_{jy}(t),\qquad h_y(t)=m Z_0+b+p_y(t),$$

$$p_y^{(r)}(t)=\sum_j a_{jy}\omega_j^r \cos\left(\theta_{jy}(t)+\frac{r\pi}{2}\right).$$

In particular, $p_y'=-\sum a\omega\sin\theta$ and $p_y''=-\sum a\omega^2\cos\theta$. The degree-to-radian and hour-to-second conversions are both essential. To express the same prediction at Greenwich, use the lag $g_{G,j}=(g_j-\sigma_j q/3600)\bmod 360^\circ$. All Portuguese reference meridians in this edition are zero, including those in the Azores. Civil time at an Azorean port is a separate issue. The program applies the stored annual argument once. Adding a second nodal phase correction would duplicate $u$.

For conversion to feet divide metres by 0.3048. For conversion to metres multiply feet by 0.3048. Convert offsets and predictions consistently. Ordinary signed current harmonics in knots use the additive form above. For a hydraulic record in `knots^2` the program first computes the oscillatory sum, applies $\mathrm{sgn}(p)\sqrt{|p|}$, then adds the current datum in knots. Because the transform is monotone, the extremum search can work on the underlying sum. A current sign describes a direction on a specified axis. It is not a water height or a two-dimensional velocity field.

#### Complex representation and the sign of a clock error

A useful way to audit the phase convention is to write one native reference term as

$$\mathrm{Re}\left\lbrace A_j e^{-\mathrm i g_j^{\ast}}\thinspace{}f_{jy}e^{\mathrm i E_{jy}^{\ast}} e^{\mathrm i\omega_j(\tau_y+q)}\right\rbrace,$$

where a star on a degree-valued angle here means conversion to radians. A change of angular origin applied equally to $E$ and $g$ leaves their difference unchanged. Reversing the sign of a phase, adding a meridian with the wrong sign, or combining a phase from one system with an argument from another changes the physical prediction. Foreman, Cherniawsky and Ballantyne(2009) describe harmonic analysis with explicit astronomical variation. Here the TCD annual rows and harmonic meridian completely specify the rotation applied to each fitted coefficient.

Assume that a sample measured at $t$ is labelled $t'=t+\delta$ and fitted against the displaced timestamps. For a single fixed-frequency component wholly inside one annual solution,

$$A\cos(\omega t-g^{\ast})=A\cos\lbrace \omega t'-(g^{\ast}+\omega\delta)\rbrace.$$

A clock advanced by one hour therefore advances the fitted lag by $28.9841042^\circ$ for `M2` and $15.0410686^\circ$ for `K1`. In contrast, evaluating an existing model an hour late advances its *argument*. The maximum absolute discrepancy of one unmodulated sinusoid over a cycle is

$$\max_t|h(t+\delta)-h(t)|=2A|\sin(\omega\delta/2)|.$$

For the stored Cascais `M2` amplitude, a one-hour evaluation error alone can produce 0.495 m of discrepancy. A shift of the additive station level would have the same sign at every phase. This distinction makes phase residuals across several lines useful for diagnosing time errors. The test should use wrapped differences, adequate amplitudes and a common astronomical convention. A frequency-dependent hydrodynamic response can also generate a systematic phase pattern.

#### Turning a vector current into a signed record

Pawlowicz, Beardsley and Lentz(2002) treat vector observations through positive and negative rotary components. In an east–north coordinate system, one horizontal current constituent can be written

$$u_E+\mathrm i u_N=C_+ e^{\mathrm i\omega t}+C_- e^{-\mathrm i\omega t}.$$

The major semiaxis is $|C_+|+|C_-|$ and the signed minor semiaxis is $|C_+|-|C_-|$ with positive rotation counterclockwise. For a unit direction $\mathbf d=(\sin\gamma,\cos\gamma)$ at true bearing $\gamma$ clockwise from north, the scalar projection is $u_\parallel=u_E\sin\gamma+u_N\cos\gamma$. A zero projection on one axis can coexist with flow across it. The scalar current prediction in `tide.exe` uses the stored signed series and direction metadata. Reconstructing an ellipse would require the orthogonal information as well. The annual tide tables, water-level statistics and both Portuguese browser calculators omit current ellipses.

### 3.2 Transition between annual solutions

Annual tables discretise a slowly changing astronomical correction. Evaluating adjacent years independently can introduce a jump at midnight. The prediction routines in `tide.rs`, `table.rs`, `statistics.rs` and both Portuguese browser calculators blend the two solutions for one hour on each side of an internal UTC year boundary $T$. Set $B=3600$ s, $x=(t-T)/B$ and denote the earlier and later harmonic sums evaluated at the **same instant** by $L$ and $R$. Each uses its own year origin, even on the opposite side of $T$.

$$w(x)=\frac12+\frac{15x-10x^3+3x^5}{16},\qquad w_x=\frac{15}{16}(x^2-1)^2,\qquad w_{xx}=\frac{15}{4}x(x^2-1).$$

For $-1\le x\le1$ let $\Delta=R-L$. The product rule gives

$$p = L+w\Delta,$$

$$p' = L'+w\Delta'+B^{-1}w_x\Delta,$$

$$p'' = L''+w\Delta''+2B^{-1}w_x\Delta'+B^{-2}w_{xx}\Delta .$$

The endpoint weights are 0 and 1, with first and second weight derivatives zero at both ends. The construction therefore preserves continuity through the second derivative. Outside the window, or where the adjacent year is unavailable at the data boundary, the applicable year's single model is used. Interpolating phases numerically across $360^\circ$ would give different results.

**Cascais at 2026-01-01 00:00:00 UTC.** For M2 the browser fit gives $A=0.989191364$ m and $g=65.18924282^\circ$. The 2026 argument is $66.36^\circ$ and $f=0.9674$. The contribution at the start of that year is $0.989191364(0.9674)\cos(1.17075718^\circ)=0.956744$ m. Advancing the 2025 row ($E=324.92^\circ$, $f=0.9636$) by 8,760 hours at 28.9841042°/h gives 0.953151 m. Summing all 145 terms and adding $Z_0=2.3000$ m gives 3.446200768 m from the 2025 row and 3.437923065 m from the 2026 row. Equal weights at midnight give **3.442061916 m**.

### 3.3 Locating turning points

A local maximum has a change of sign of $p'$ from positive to negative. A local minimum has the reverse change. Curvature distinguishes ordinary simple turns. Near a flat shoulder a sign bracket is more informative than a test against a small absolute derivative. Event finding is independent of the requested time-series sample interval.

The Rust predictor precomputes upper bounds on derivative magnitudes. Define the following maxima over available annual rows and bounds on the dimensional derivatives of the blend weight.

$$D_r=\max_y\sum_j|a_{jy}|\thinspace{}|\omega_j|^r,\quad W_1=\frac{15}{16B},\quad W_2=\frac{2.5}{\sqrt3 B^2},\quad W_3=\frac{7.5}{B^3}.$$

Applying the product rule and bounding a difference by the sum of magnitudes yields the search bounds with the program's safety margin,

$$M_2=1.1(D_2+4W_1D_1+2W_2D_0),$$

$$M_3=1.1(D_3+6W_1D_2+6W_2D_1+2W_3D_0).$$

Use consistent units for slopes and bounds. At a search point let $u=|p'|$, $k=-\mathrm{sgn}(p')p''$ and $r=\sqrt{k^2+2M_3u}$. A Lipschitz bound gives $s_1=u/M_2$. The positive root of $-u+ks+M_3s^2/2=0$ gives a second step,

$$s_2=\begin{cases} 2u/(r+k), & k\ge0,\cr (r-k)/M_3, & k<0 . \end{cases} \qquad s=\min\lbrace 900,\max\lbrace 1,\lfloor0.8\max(s_1,s_2)\rfloor\rbrace \rbrace.$$

The first expression for $s_2$ reduces subtractive cancellation. A non-finite step falls back to one second in the Rust search. The algorithm advances until it brackets the next sign reversal, then bisects to an exact integer root or the first whole second on the far side of the crossing. An initially zero slope is advanced to obtain a direction. The one-second numerical resolution describes this discretisation alone. Timing uncertainty from the physical model can be much larger, especially for shallow or double turns.

### 3.4 High and low water corrections at subordinate stations

A subordinate record has a parent station and corrections for maximum and minimum events. A signed offset of `-01:30` means $-5400$ s. The magnitude of a packed HHMM value $v$ converts to $3600\lfloor |v|/100\rfloor+60(|v|\bmod100)$, then takes the original sign. A zero multiplier in the legacy offset representation means unity. A reference event $(t_i,h_i)$ of type $e$ maps to

$$T_i=t_i+d_e,\qquad H_i=m_e h_i+b_e,\qquad e\in\lbrace \mathrm{high},\mathrm{low}\rbrace.$$

When the two corrections coincide and compatible slack and hydraulic conditions hold, the program absorbs them into the harmonic model in Section 3.1. Otherwise it corrects and sorts individual events. For $T_L\le t < T_R$, set

$$\alpha=\frac{t-T_L}{T_R-T_L},\qquad v=t_L+\mathrm{trunc}\big[\alpha(t_R-t_L)\big].$$

For the uncorrected reference curve $h_{\mathrm{ref}}$ the interpolated result is

$$h_{\mathrm{sub}}(t)=H_L+(H_R-H_L) \frac{h_{\mathrm{ref}}(v)-h_L}{h_R-h_L}.$$

If the original endpoint heights coincide, replace the fraction by $\alpha$. This construction preserves both corrected endpoint heights and follows the shape of the parent tide in stretched or compressed time. It assumes that the intervening shape is transferable. Strong estuarine distortion, different river flows or reordered corrected events call for local observations. At Ericeira the reference is Cascais. Both levels are scaled by 1.05. High water is delayed by 60 s and low water has no time shift. Scaling a displayed value already rounded to centimetres can yield a different last digit from scaling the underlying prediction.

**Exact scope of the common correction.** The Rust predictor first resolves the parent, applies optional inference to that reference and converts level additions into compatible native units. Both time additions, both level additions and both effective multipliers must match for the common-transform path. An explicit flood or ebb correction must equal the common delay and the common level addition must then be zero. Hydraulic current records also require a unit multiplier for this path. These tests are made on decoded values. An absent slack correction has a different meaning from an explicitly specified zero delay.

For an ordinary reference with a constant multiplier and delay, a single annual row gives $h_c(t)=m h_{\mathrm{ref}}(t-d)+b$ when the shifted argument uses the same annual coefficients. The implementation absorbs the delay into the phase and selects the annual row and blend weight from the requested timestamp. Near a year boundary, shifting the input to an already blended parent function would also shift the blend window. Section 3.1 gives the operational expression in that case.

**Ericeira at 03:00 UTC on 1 January 2026.** The first high and following low in the Cascais browser prediction occur at 00:09:52 and 06:28:50. Their corrected times at Ericeira are 00:10:52 and 06:28:50. Counting seconds from midnight, the requested time maps to

$$v=592+\mathrm{trunc}\left[(23330-592)\frac{10800-652}{23330-652}\right]=10766.$$

The program therefore evaluates the parent at 02:59:26. Since both multipliers are 1.05 and both additions vanish, the height interpolation reduces to $1.05h_{\mathrm{ref}}(v)$. At the mapped instant the parent has 2.51488347 m, giving 2.640628 m at Ericeira. Multiplying the *simultaneous* parent result of 2.509654 m by 1.05 would give 2.635136 m. The 5.5 mm difference at this instant arises from the time mapping alone. At a different slope the discrepancy will change.

### 3.5 Thresholds and currents

For a fixed level $c$ the event routine brackets and bisects a zero of $h(t)-c$ between successive turns. For hydraulic flow use $\mathrm{sgn}(c-Z_0)(c-Z_0)^2$ as the target in the underlying quantity, with the effective datum substituted if adjusted. For unequal subordinate corrections first invert the endpoint transformation,

$$c_{\mathrm{ref}}=h_L+(h_R-h_L)\frac{c-H_L}{H_R-H_L},$$

$$T_c=T_L+\mathrm{trunc}\left[(T_R-T_L)\frac{t_c-t_L}{t_R-t_L}\right].$$

Here $t_c$ is the crossing found on the parent. Equal corrected endpoints provide no distinct target through this inverse. An exact endpoint can be returned. Positive-going and negative-going crossings are classified separately. For currents the zero crossing is slack. Explicit flood and ebb time corrections take precedence where provided. Missing slack corrections can be obtained from the corrected crossing construction. For a maximum still below zero, the code uses the minimum-side level correction and the ebb time if present. A minimum still above zero uses the maximum-side correction and the flood time if present. These cases distinguish a weak turn within one direction of flow from a true reversal.

### 3.6 Optional inference of missing minor constituents

The default is inference off. With `-in y` the programs require nonzero `M2`, `S2`, `O1` and `K1`, suitable speed separations and complete arrays. Only a named slot with **both amplitude and epoch zero** is eligible. For a group with anchors $l,h$, coefficient $c_j$ and divisor $C$, the implemented rule is

$$A_j=A_l\thinspace{}c_j/C,\qquad g_j=g_l+\frac{\sigma_j-\sigma_l}{\sigma_h-\sigma_l}(g_h-g_l).$$

If the anchor phase difference exceeds $180^\circ$ in magnitude, add $360^\circ$ to the smaller phase first. Frequencies outside the anchor interval imply extrapolation. These are prescribed ratios and phase estimates, without independent local fits.

Use the divisor 0.9085 for the M2 and S2 anchors and 0.3771 for the O1 and K1 anchors.

| Semidiurnal term | Coefficient | Diurnal term | Coefficient |
| --- | ---: | --- | ---: |
| N2 | 0.1759 | OO1 | 0.0163 |
| NU2 | 0.0341 | M1 | 0.0209 |
| MU2 | 0.0219 | J1 | 0.0297 |
| 2N2 | 0.0235 | RHO1 | 0.0142 |
| LDA2 | 0.0066 | Q1 | 0.0730 |
| T2 | 0.0248 | 2Q1 | 0.0097 |
| R2 | 0.0035 | P1 | 0.1755 |
| L2 | 0.0251 | PI1 | 0.0103 |
| K2 | 0.1151 | PHI1 | 0.0076 |
| KJ2 | 0.0064 | PSI1 | 0.0042 |

The Portuguese tables later in this document report stored pairs only. Inference changes the active solution for eligible stations and should be recorded with any exported results.

### 3.7 A constituent-by-constituent reconstruction

Use the 145-term browser model for Cascais at 01:00 UTC on 1 January 2026. The earlier annual row has zero weight at this end of the transition. The time since the annual origin is 3,600 s, the meridian and delay are zero, and $Z_0=2.3000$ m above ZH. Each row below uses $a=Af$ and $\theta=(E+\sigma-g)\bmod360^\circ$ for this particular hour. The last column is $a\cos\theta$. Computations retain the full stored precision before display rounding.

| Line | $A$ (m) | $g$ (°) | $E$ (°) | $f$ | $\theta$ (°) | Term (m) |
|---|---:|---:|---:|---:|---:|---:|
| M2 | 0.98919136 | 65.189243 | 66.36 | 0.9674 | 30.1549 | +0.827441 |
| S2 | 0.34458355 | 91.049281 | 0.00 | 1.0000 | 298.9507 | +0.166798 |
| N2 | 0.21178045 | 47.791154 | 59.66 | 0.9674 | 40.3086 | +0.156233 |
| K2 | 0.09765685 | 88.634799 | 208.93 | 1.2815 | 150.3773 | −0.108790 |
| K1 | 0.06985899 | 54.315321 | 14.26 | 1.1031 | 334.9857 | +0.069833 |
| O1 | 0.05982409 | 314.420072 | 50.65 | 1.1668 | 110.1730 | −0.024072 |
| P1 | 0.02178045 | 44.260374 | 349.33 | 1.0000 | 320.0286 | +0.016692 |
| Q1 | 0.01763402 | 261.527809 | 43.96 | 1.1668 | 155.8309 | −0.018772 |

The eight terms sum to $+1.085363377$ m. The other 137 terms contribute $-0.032576896$ m. Adding $Z_0$ gives **3.352786481 m**. The first and second time derivatives of the full expansion are approximately $-0.219924\thinspace{}\mathrm{m}\thinspace{}\mathrm{h}^{-1}$ and $-0.256416\thinspace{}\mathrm{m}\thinspace{}\mathrm{h}^{-2}$. The surface is falling after the high at 00:09:52. The search in Section 3.3 uses seconds.

Run the following command in the Portuguese database directory described in Section 4.3.

```bat
tide.exe -l "Cascais" -mr -um -z -s 01:00 ^
  -b "2026-01-01 01:00" -e "2026-01-01 02:00"
```

At Unix time `1767229200`, `tide.exe` gives `3.353068` m. The database stores amplitudes to four decimal places and phase lags to two. The browser calculation above keeps the fitted precision.

### 3.8 What is lost when the printed list is used as a model

Let $\mathcal O$ denote the omitted constituents of a reference-station reconstruction with the same datum, clock and retained constants. Within one annual solution the discrepancy obeys

$$|\Delta h(t)|\leq\sum_{j\in\mathcal O}A_j f_{jy},\qquad |\Delta h^{(r)}(t)|\leq\sum_{j\in\mathcal O}A_j f_{jy}|\omega_j|^r.$$

For heights in the year transition, the convex blend preserves the larger of the neighbouring height bounds. Derivatives there require the additional product terms in Section 3.2. The bounds assume no refitting. They show why a threshold on individual amplitude gives no equivalent threshold on total error. A small overtide can have disproportionate influence on curvature because the second derivative weights it by $\omega_j^2$.

For a reproducible truncation experiment, take the UTC hours from 01:00 on 1 January 2026 through 23:00 on 31 December 2026 inclusive. These 8,759 instants use the 2026 coefficients without a nonzero contribution from a neighbouring year. The full sum uses all 145 active Cascais lines in the browser model. Each reduced sum uses exactly the same annual arguments, factors, intercept and phases for the lines retained, with inference off. The share of squared amplitude is $100\sum_{\mathrm{kept}} A_j^2/\sum_{\mathrm{all}} A_j^2$. The RMS and maximum absolute differences use the full, unrounded calculation as the comparison series.

| Retained set | Lines | Share (%) | RMS (m) | Maximum (m) | Bound (m) |
|---|---:|---:|---:|---:|---:|
| M2 | 1 | 83.7495 | 0.31159 | 0.79110 | 1.23069 |
| M2 and S2 | 2 | 93.9123 | 0.19515 | 0.66883 | 0.88611 |
| Lines of Section 3.7 | 8 | 99.3586 | 0.06095 | 0.20625 | 0.36686 |
| Fitted $A>0.01$ m | 16 | 99.9624 | 0.01504 | 0.06330 | 0.14183 |

The largest hourly difference for the 16 listed terms occurs at 14:00 UTC on 27 December 2026. The bound uses the 2026 factors. The larger bound in Section 15.2 covers all 501 annual rows. These differences measure the effect of omitting constituents with the retained coefficients at full precision. Rounding the printed values introduces a separate error. Larger differences may occur between hourly samples.

## Chapter 4. Compilation, databases and reproducible execution

### 4.1 Software architecture and material examined

Each Rust source file is its own crate root with a `main` function. The programs use the Rust standard library, embedded modules and data, and platform interfaces where needed. There is no shared application library to build, no external Cargo dependency resolution and no requirement to install XTide or libtcd for these executables. Equivalent prediction functions occur in several independent files. When reviewing numerical behaviour, compare the routines and the databases used by each binary. Flater and contributors(2025, 2026) provide the upstream command and design context. The executable-specific interfaces below follow the Rust implementations.

The annual series represented by Instituto Hidrográfico(1973) and Instituto Hidrográfico(2025) illustrates how published annual tables document the station, vertical reference and time standard for a particular edition. A digitised sequence of tabulated turns is a sparse event series and cannot simply be treated as regularly sampled gauge data.

#### Repository layout

All repository paths are relative to the root of the downloaded archive.

| Folder | Contents |
| --- | --- |
| `android/` | Android application (`tide-levels-pt.apk`) and source archive (`code.zip`) |
| `cascais/` | Pressure-corrected observations, Harmgen fitting script, fitted constants and analysis report |
| `executables/linux/` and `executables/windows/` | Eight command-line programs for each platform and the Windows station editor |
| `harmonics/` | Portuguese and world input databases, merger, merged database and text exports |
| `kelvin/` | Two offline tide calculators, the standalone machine viewer (`tide_machine.html`), the FreeCAD and IFC models, a photograph, a film and an illustrated study |
| `portugal/` | Portuguese database, station constants, subordinate corrections and database builder |
| `rust/` | Rust source files and build scripts |
| `tables/` | Portuguese database, Windows and Linux table generators and launchers, and the 2027–2030 PDF |

#### What to compare at each step

A reproducible comparison begins with the physical quantity on each side. The same tide can be represented as an unrounded harmonic sum, an event list, a calendar cell or a statistic integrated over an interval. The following checks distinguish errors introduced in the fitted model, the time standard, the stored fields and the final presentation.

| Program | Quantity to compare | Conditions for agreement |
|:---|:---|:---|
| `tide.exe` | Instantaneous level or signed current, turning time, mark crossing | Select the same station record, UTC instants, units and inference setting. Compare numeric series separately from rounded event listings. |
| `table.exe` | Daily high and low waters of one calendar year | Apply the same civil zone or UTC, then check the date of the rounded minute, including turns near midnight. |
| `statistics.exe` | Time averages, turning-point averages and durations for heights | Match the interval, grid spacing, zone and event grouping. The standard reference period covers 2020–2038 inclusive. |
| `tide_editor.exe` | Stored reference data and parent–child relationships | Reopen the saved database and inspect the physical values after quantisation, including the fixed meridian, the civil zone and the units. |
| `congen.exe` | Speeds, annual arguments and node factors | Match the astronomical definitions, epoch, year range and ordering. Compare angles modulo a complete turn. |
| `harmgen.exe` | Regression coefficients and residuals | Reproduce the input instants, basis and rank decisions. Distinguish the fitted intercept from any specified output mean and use the fitting convention at year changes. |
| `restore_tide_db.exe` | Text constants and subordinate XML | Compare decoded quantities at the precision written to each field. Resolve parents by identity. |
| `rewrite_tide_db.exe` | Re-encoded version 2 records | Check field rounding, metadata and link remapping after references are written first. A byte comparison also measures encoding choices. |
| `build_tide_db.exe` | Compiled catalogue and station records | Check name matching, annual coverage, datum and units, then decode the result and count both reference and subordinate stations. |
| `tide_portugal.html` | Embedded station model, computed events and stored statistics | Match the embedded edition and compare in UTC over shared years. The statistics refer to the reference period even when the displayed prediction spans one month. |
| `tide_kelvin.html` | Selected station’s prediction and the ten-crank pen trace | Select Cascais and compare the two curves at the UTC instants in Section 14.3. |
| `tide_machine.html` | Component shapes and positions in the FreeCAD assembly | Isolate a component and compare it with the same part in `kelvin_drive.FCStd` from the same viewing direction. |
| `kelvin_drive.FCStd` | Handwheel angle, cord length and pen height | Select the Cascais demonstration setting. Section 14.3 gives the pen reading at zero and one handwheel revolution. |

The most informative order for diagnosing a discrepancy is to compare one annual argument and factor, then one constituent contribution, then the total height at the same instant, then an extremum and finally its printed label. A mismatch that first appears at the last step can be explained by rounding or zone conversion without changing the harmonic constants.

### 4.2 Building the Rust programs

#### Linux and macOS

Install a current stable Rust compiler and the native C toolchain for your system. On Debian or Ubuntu, the `build-essential` package supplies the C compiler and linker. On macOS, install the Xcode Command Line Tools with `xcode-select --install` if needed. The Rust sources use the standard library and build directly with `rustc`.

From the **repository root**, run the same commands on either platform.

```sh
cd rust
rustc --version
sh compile.sh
```

The script writes eight executables beside the sources: `tide`, `table`, `statistics`, `congen`, `harmgen`, `build_tide_db`, `restore_tide_db` and `rewrite_tide_db`. The ninth program, `tide_editor`, uses the Windows graphical interface. The script selects the linker flags for the host and optimises for its CPU. Compiler or linker warnings fail the build. Installation begins only after all eight builds pass. A successful summary shows eight sources found, eight strict builds passed, eight executables installed and zero errors.

After compilation, run the station check from `rust/`. The parentheses keep the directory change local to the check.

```sh
(cd ../portugal && ../rust/tide -ma -l "Cascais")
```

The output should identify **Cascais, Portugal**, show `portugal.tcd` and report the datum as `ZH`. To follow the later examples on Linux or macOS, run the compiled programs from `portugal/` using the prefix `../rust/` and omit the Windows `.exe` suffix. On Linux the prebuilt programs are also available under `executables/linux/`.

#### Windows x86-64 with MSYS2 UCRT64

The tested build uses Rust edition 2021, target `x86_64-pc-windows-gnu`, `rustc 1.100.1` and GCC 16.2.0. These identify the toolchain used for the checks here. Edition 2021 alone does not specify a minimum compatible compiler. The MSYS2 environment description explains the UCRT64 prefix. Install the Rust package and GCC package for that same environment.

1. Install MSYS2 and open **MSYS2 UCRT64**. Perform a full package update. If the update closes the terminal, reopen UCRT64 and repeat the update until complete.

   ```bash
   pacman -Syu
   pacman -S --needed mingw-w64-ucrt-x86_64-rust \
     mingw-w64-ucrt-x86_64-gcc
   ```

2. Open **Windows Command Prompt** in `rust/`. Set `UCRT64_BIN` to the directory containing the UCRT64 builds of `rustc.exe` and `gcc.exe`. Enter its path without quotation marks at the prompt.

   ```bat
   set /p "UCRT64_BIN=UCRT64 binary directory: "
   set "PATH=%UCRT64_BIN%;%PATH%"
   where rustc
   where gcc
   rustc -Vv
   gcc -dumpmachine
   gcc -dumpfullversion
   ```

3. Close running copies of the executables before rebuilding. Run `compile.bat` and inspect the exit status and final counts. For a build from a single Rust file, go directly to step 4.

   ```bat
   call compile.bat
   echo %ERRORLEVEL%
   ```

   The batch file checks `UCRT64_BIN` and `RUST_UCRT64_BIN` before trying the default MSYS2 installation. It checks for `rustc.exe` and `gcc.exe`, prepends the chosen directory to `PATH` and switches to its own directory. Every `*.rs` there is a build target. Products are first staged in a temporary directory. Installation begins after successful compilation of the full set. Check the installed count as well as the compiled count, since file locks or write permissions can affect individual replacements. A successful build of this version reported nine sources, nine strict builds, nine installed programs and zero errors.

4. For a single isolated build use the equivalent compiler options. Change the source and output names together for any other program. The caret must be the final character on each continued line.

   ```bat
   "%UCRT64_BIN%\rustc.exe" --edition=2021 -D warnings ^
     --target x86_64-pc-windows-gnu -C linker=gcc ^
     -C link-arg=-Wl,--fatal-warnings -C opt-level=3 ^
     -C codegen-units=1 ^
     -C lto=fat -C target-cpu=native ^
     -C target-feature=-fma ^
     -C prefer-dynamic=no -C panic=unwind -C strip=symbols ^
     "tide.rs" -o "tide.exe"
   ```

   `-D warnings` and the GNU linker flag make diagnostics fatal. One code-generation unit, high optimisation and fat link-time optimisation favour release performance. The target feature flag disables FMA in the ordinary target feature set. Explicit runtime-selected numerical kernels can have their own feature requirements. `prefer-dynamic=no` requests static linking where available. Windows system libraries still provide operating-system services. Unwinding and symbol stripping are separate build policies. The Rust compiler code-generation reference describes these options. For deployment to older CPUs, select a compatible baseline in place of `native` and repeat the numerical checks on the target machines.

5. In the same Command Prompt, add the freshly built programs to the current session’s search path. Switch to `portugal/` and check that the output identifies Cascais and `portugal.tcd`.

   ```bat
   set "PATH=%CD%;%PATH%"
   cd /d "..\portugal"
   tide.exe -ma -l "Cascais"
   ```

### 4.3 Isolating the input data

The programs search the **current working directory** for TCD files. The Portuguese examples in Chapters 5–7 use `portugal/portugal.tcd`. To run the prebuilt programs, open a fresh Windows Command Prompt at the repository root and run the commands below. If you compiled the programs and completed Section 4.2, you can skip the first two lines.

```bat
set "PATH=%CD%\executables\windows;%PATH%"
cd /d portugal
dir /b *.tcd
tide.exe --version
tide.exe -l "Cascais" -ma
```

For the combined world and Portuguese edition, use `harmonics/harmonics.tcd`. The `harmonics/` folder holds three databases with overlapping station names. From that folder, `table` and `statistics` accept `--database harmonics.tcd`. For a program that searches every local TCD, place a copy of the merged file by itself in a working directory before running it. The PDF tables use the separate Portuguese database in `tables/portugal.tcd`.

| Data product | Records | Definitions | Annual rows |
| --- | ---: | ---: | --- |
| portugal.tcd | 81 | 175 | 1700–2100 |
| world.tcd | 4,998 | 154 | 1700–2100 |
| harmonics.tcd | 5,079 | 197 | 1700–2100 |

The Portuguese database supports reference and offset predictions. Both browser calculators contain annual tables for 1700–2200, so comparisons with `portugal.tcd` use the shared years 1700–2100. The merged edition includes the Portuguese and world stations, including current records.

The merge procedure compares constituent names without regard to case and gives the Portuguese definitions priority. For 175 Portuguese and 154 world definitions, 132 shared names give $175+154-132=197$. Shared names can have different speeds or annual corrections. The merged edition is a choice of astronomical basis. Predictions at world stations can change relative to the source edition. For a study that requires the original global calibration, isolate `world.tcd` and document its identity. Never interpret the year coverage as a measure of forecast skill or as the length of the observations.

### 4.4 Civil dates, elapsed time and edge conditions

The command-line predictors use the station's civil zone by default, including daylight saving under the embedded IANA(2026) rules, version `2026b`. The host computer's local clock zone is immaterial to a named station. `-z` selects UTC for interpreting and displaying times. A civil time equals its UTC instant plus the zone offset in force at that instant. An input during a spring gap has no corresponding instant. Where a repeated hour gives two instants the Rust date resolver chooses the earlier one. UTC disambiguates the second occurrence. Local midnights can be 23 or 25 elapsed hours apart.

Numerical intervals are generally half-open $[t_b,t_e)$. The right endpoint can still be evaluated for integration, event bracketing or rounding. Leave a margin inside the database's UTC limits for time-zone conversion, adjacent turns and astronomical context. At historical dates the civil labels depend on the zone information available. Future political changes to time rules would require refreshed data. Store UTC times as well as the station zone and original display settings for a reproducible series.

## Chapter 5. `tide.exe` — general prediction and event analysis

### 5.1 Data selection and output contract

`tide.rs` implements the general water-level and current predictor. Tide Levels Calculator combines the TCD reader, harmonic model, calendar logic, graph renderers and astronomical event calculations in this file. It reads TCD versions 1 and 2, searches the current directory without recursion and recognises the extension without regard to case. An exact collated match takes priority over an initial substring. For duplicate names, the first matching entry in sorted file order is used. A station retains its own database's annual tables and reference links. Use `-m l` to list stations. Use `-l` with a station name or an initial substring. Inspect `-ma` to confirm the station, position, source file, type, meridian, datum, confidence field and units.

#### Modes, formats and output files

The table lists 55 case-sensitive combinations. A dash means unsupported. Plain text is the default. An explicit `-m` overrides the format’s default mode.

```text
Options accept attached or separate values, e.g. -ms or -m s.
Flags accept y or n. Explicit -m p produces an event table in PNG and SVG.

Mode                      t   c   h   i   l   p   v
 a  Station information   t   c   h   -   l   -   -
 b  Banner                t   -   h   -   -   p   v
 c  Daily calendar        t   c   h   i   l   p   v
 C  Weekly calendar       t   c   h   i   l   p   v
 g  Graph                 t   c   h   -   -   p   v
 k  Tide clock            t   -   h   -   -   p   v
 l  Station list          t   c   h   -   l   -   -
 m  Timestamped series    t   c   h   -   l   p   v
 p  Event predictions     t   c   h   i   l   p   v
 r  Unix time series      t   c   h   -   -   -   -
 s  Station statistics    t   c   h   -   l   -   -

Format defaults when -m is omitted
 -f t  Text       -m p
 -f c  CSV        -m p
 -f h  HTML       -m p
 -f i  iCalendar  -m c
 -f l  LaTeX      -m c
 -f p  PNG        -m g
 -f v  SVG        -m g

With no -o, PNG and inferred LaTeX/SVG use station-based filenames in the current directory. Existing names receive a numeric suffix. Other formats use stdout. Use -o - to pipe a single document or redirect PNG. 
For multiple stations, text and CSV share the output stream. Documents use individual files, with a station suffix on any supplied filename. Explicit single-document paths replace an existing file of the same type. Graph CSV uses the regular sample step. Calendar CSV uses daily fields or seven Sunday-to-Saturday columns. iCalendar timestamps are UTC.
```

For example, `tide.exe -l "Cascais" -f v` saves a graph as `cascais.svg`. With `-m p -f v` the same station produces an SVG event table on standard output. Add `-o events.svg` to save that table. The corresponding automatic filenames for PNG and LaTeX are `cascais.png` and `cascais.tex`. Section 5.3 gives complete commands.

#### Prediction options and record layout

- `-b "YYYY-MM-DD HH:MM"` and `-e "YYYY-MM-DD HH:MM"` — Start and exclusive end. The time of day is required. The start defaults to the current instant. Reversed dates trigger a warning and exchange of bounds.
- `-pi DAYS` — When the end is omitted, the clock defaults to one day and other predictions to four days. Each day contributes 86,400 s.
- `-s HH:MM` — Positive sampling interval, initially one hour. This controls series output.
- `-u x`, `-um`, `-uft` — Native units, metres or feet for heights. Keep current predictions in current units.
- `-z`, `-in y` — Select UTC, or opt into the inference rule of Section 3.6. These controls are independent.
- `-em pSsMm` — Suppress phase, sunrise, sunset, moonrise and moonset respectively. A subset suppresses only those events. `x` leaves them enabled.
- `-ml 2.5m` — Mark crossings of a level with an explicit unit. Accepted short unit labels include `m`, `ft`, `kt` and `kt^2`. Use a unit compatible with the record.
- `-df`, `-tf`, `-ou` — Select date and time formats or omit units on individual levels. By default, event times round to the nearest minute before assignment to a date. A time format that includes seconds, such as `%T`, retains the computed second. Unix timestamps remain integer seconds.
- `-o FILE` — Append plain text or CSV to a file. HTML, iCalendar, LaTeX, PNG and SVG are complete documents. Repeat `-l` to select several stations. A single `-o -` stream can carry only one complete document.

Regular levels have six decimal places. Event and regular series CSV records begin with the station name and replace commas within that name with vertical bars. Weekly calendar CSV encloses multiline cells in quotation marks. Text mode `-mr -ft` produces the two whitespace-separated fields useful for numerical checks. Civil time can repeat during an autumn clock change. Unix time remains unambiguous. The series path accumulates up to 32,768 timestamps per prediction batch.

### 5.2 Cascais event and series experiments

Use the working directory described in Section 4.3. Each command is independent of the current date.

```bat
tide.exe -m l
tide.exe -l"Cascais" -ma
tide.exe -l "Cascais" -mp -fc -em pSsMm -z -um ^
  -b "2026-01-01 00:00" -e "2026-01-02 00:00"
```

| UTC on 1 January 2026 | Event | Level above ZH (m) |
|---|---|---:|
| 00:10 | High water | 3.45 |
| 06:29 | Low water | 1.21 |
| 12:41 | High water | 3.43 |
| 18:49 | Low water | 1.18 |

**Comparison with a published table.** The tide table for 2026 in Instituto Hidrográfico(2025), pp. 2-48 to 2-49, gives 00:09, 06:26, 12:39 and 18:47 in zone zero for the same day. Its heights are 3.1, 0.9, 3.1 and 0.9 m. The Rust predictions are one to three displayed minutes later and 0.28–0.35 m higher. The official notes describe a one-year analysis spanning 31 December 2004 to 1 January 2006 and a 2.08 m mean. The present solution uses a different time series and a 2.30 m intercept. The 0.22 m difference in the two means explains part of the level separation. Differences in the oscillatory solutions and publication rounding also matter. This comparison is between two predictions. It cannot measure the error relative to an observed water level.

The first falling range computed from the displayed numbers is about 2.24 m. The second fall is about 2.25 m. Add a 2.50 m threshold, export four raw samples and inspect the spring transition in station time.

```bat
tide.exe -l "Cascais" -mp -fc -em pSsMm -ml2.5m -z ^
  -um -b "2026-01-01 00:00" -e "2026-01-02 00:00"
tide.exe -l "Cascais" -mr -ft -s00:15 -z -um ^
  -b "2026-01-01 00:00" -e "2026-01-01 01:00"
tide.exe -l "Cascais" -mm -s00:30 -um ^
  -b "2026-03-29 00:00" -e "2026-03-30 00:00"
```

The first two crossings are falling at 03:01 UTC and rising at 09:57 UTC. The raw series has no station field in text mode.

```text
1767225600 3.441992
1767226500 3.444879
1767227400 3.430713
1767228300 3.399998
```

The largest sampled value occurs at 00:15, five displayed minutes after the predicted high. A maximum of a grid and a maximum of a continuous harmonic sum answer different questions. On 29 March the local clock advances from the 00:30 sample to 02:00 after only 30 elapsed minutes. The local calendar day contains 46 half-hour samples.

```bat
tide.exe -l "Cascais" -mg -fv -z -um ^
  -b "2026-01-01 00:00" -e "2026-01-03 00:00" -o curve.svg
tide.exe -l "Cascais" -mc -fh -um ^
  -b "2026-01-01 00:00" -e "2026-02-01 00:00" ^
  -o calendar.html
tide.exe -l "Cascais" -ms -z -um ^
  -b "2026-01-01 00:00" -e "2026-01-02 00:00"
```

### 5.3 Graphics, calendars and time scales

The interval graph shares one axis and one set of levels across PNG, SVG and the SVG embedded in an HTML page. For width $W$ pixels, integer column coordinate $0\leq x\leq W$ and elapsed span $D=t_1-t_0$ seconds, the plotting time is

$$t_x=t_0+\mathrm{round}\left(\frac{xD}{W}\right).$$

The right boundary closes the plotted curve. Events and numerical samples use the half-open interval $[t_0,t_1)$. The vertical scale includes predicted extrema, the selected mark level and zero for currents. On long spans, extrema between columns contribute to the displayed range. Where labels would overlap, the plot displays a subset. Use `-mp` for a chronological record of every selected event. The regular series plot in `-mm` joins levels sampled at the specified interval and ends at the last sample. Graph CSV contains the corresponding series at the interval selected by `-s`.

The clock displays the level at the selected start time, the curve and the next turning events within the interval. Its default start is the current instant. HTML plots include a movable cursor that responds to pointer input and the left and right arrow keys. The readout shows station time and zone, or UTC with `-z`. All styles, scripts and graphics are embedded in the document.

The text graph uses an aspect parameter $a$ and height $H$ to select a nominal time step of $\max(1,\mathrm{round}(56160/(2.5Ha)))$ seconds per character. The text banner uses $0.6a$ in place of $2.5a$ and derives its width from the interval. Minimum dimensions are 10 characters for text and 64 pixels for graphics. Graph images use the specified dimensions. Event and calendar images expand where necessary to display the rows.

- `-gw`, `-gh` and `-cw`, `-ch` — Pixel width and height for graphs and clocks. The clock defaults to 84 by 312. The interval graph defaults to 960 by 312.
- `-tw`, `-th`, `-ga` — Text width and height, initially 79 by 24, and graph aspect. The aspect controls vertical padding in interval graphics.
- `-gs d`, `-gs l`, `-gs s` — Filled curve, line alone, or semitransparent fill with a line. `-lw` controls line width and `-to` the opacity of the translucent style.
- `-gt`, `-tl`, `-el` — Finer depth labelling, grid lines above the curve, and additional zero and midrange reference lines.
- `-df`, `-tf`, `-hf`, `-cf` — Date, event time, graph hour and calendar day formats. The defaults are `%Y-%m-%d`, `%H:%M`, `%H` and `%a %d`. In a Windows batch file double a literal percent sign.
- `-lb`, `-pb`, `-pw`, `-ph`, `-pm` — Calendar line and page breaks, and LaTeX paper width, height and margin settings.
- `-ns y`, `-nf y` — Compatibility switches for suppressing all astronomical annotations and selecting line-only plotting.

The following examples select the daily LaTeX calendar, two curve formats, a chronological event table and a seven-day interactive chart. The first three commands use automatic filenames. Compile the calendar with pdfLaTeX.

```bat
tide.exe -l "Cascais" -f l
tide.exe -l "Cascais" -f p
tide.exe -l "Cascais" -f v
tide.exe -l "Cascais" -mp -fv -o events.svg
tide.exe -l "Cascais" -mg -fh -pi 7 -ml 2.5m -o graph.html
```

The PNG writer encodes RGB pixels in lossless stored DEFLATE blocks. SVG retains vector drawing commands. The help topics `graphics`, `calendar` and `examples` describe the colour controls, paper settings and example commands. Apparent line thickness and plotted pixel resolution do not alter the underlying event search.

### 5.4 Short statistics and astronomical annotations

The `-ms` envelope takes the largest, over years, of the sums of the six largest absolute modulated amplitudes in each year. It applies the hydraulic transform where needed, centres the result on the effective datum and corrects upper and lower limits separately for general subordinate records. These are heuristic display limits. For Cascais the upper estimate is 4.08 m, below the 4.154 m high found by the longer search. The interval section reports actual solved extrema, their count and the arithmetic mean of their heights. Its short MLLW estimate uses minima from completed blocks of 89,428 seconds beginning at the requested start. One solar day leaves insufficient data for this estimate. The fuller method in Chapter 7 uses approximate lunar transits.

The Sun and Moon events decorate calendars and plots. They do not enter the harmonic height sum. The routines use Julian date $J=2440587.5+t/86400$, local sidereal time, right ascension $\alpha$, declination $\delta$ and station latitude $\phi$. For hour angle $H=\mathrm{LST}-\alpha$ they solve

$$\sin a=\sin\phi\sin\delta+\cos\phi\cos\delta\cos H,\qquad a=-0.83^\circ.$$

The solar and lunar position routines differ. The lunar calculation includes a topocentric correction. A rising or setting crossing is classified by the change of altitude. At high latitudes a requested crossing can be absent. The constant apparent-horizon convention cannot model terrain or local refraction.

For lunar quarters, `flmoon` uses $K=n+j/4$ with phase index $j=0,1,2,3$ for new, first quarter, full and last quarter, and $T=K/1236.85$. The nominal Julian date is

$$\alpha_J=166.56^\circ+132.87^\circ T-0.009173^\circ T^2,$$

$$J_{\mathrm{mean}}=2415020.75933+29.53058868K+0.0001178T^2-0.000000155T^3,$$

$$J_0=J_{\mathrm{mean}}+0.00033\sin\alpha_J.$$

The routine adds phase-specific trigonometric corrections in days using solar anomaly $M$, lunar anomaly $M'$ and argument of latitude $F$. The polynomials below give angles in degrees.

$$M =359.2242+29.10535608K-0.0000333T^2-0.00000347T^3,$$

$$M'=306.0253+385.81691806K+0.0107306T^2+0.00001236T^3,$$

$$F =21.2964+390.67050646K-0.0016528T^2-0.00000239T^3 .$$

For reproducibility, each row in the following table multiplies the sine of the argument. Sum the applicable column and add it to $J_0$. For first quarter add another $0.0028-0.0004\cos M+0.0003\cos M'$ days. For last quarter subtract the same quantity.

| Argument | New or full moon (d) | Quarter (d) |
|---|---:|---:|
| $M$ | $0.1734-0.000393T$ | $0.1721-0.0004T$ |
| $2M$ | 0.0021 | 0.0021 |
| $M'$ | −0.4068 | −0.6280 |
| $2M'$ | 0.0161 | 0.0089 |
| $3M'$ | −0.0004 | −0.0004 |
| $2F$ | 0.0104 | 0.0079 |
| $M+M'$ | −0.0051 | −0.0119 |
| $M-M'$ | −0.0074 | −0.0047 |
| $2F+M$ | 0.0004 | 0.0003 |
| $2F-M$ | −0.0004 | −0.0004 |
| $2F+M'$ | −0.0006 | −0.0006 |
| $2F-M'$ | 0.0010 | 0.0021 |
| $M+2M'$ | 0.0005 | 0.0003 |
| $M-2M'$ | 0 | 0.0004 |
| $2M+M'$ | 0 | −0.0003 |

The phase calendar also supplies the centres of spring and neap windows and a time scale for the lunar-day approximation. The tidal phases $g_j$ in the database have a completely different function.

## Chapter 6. `table.exe` — annual tide tables in PDF

`table.exe` writes predicted high and low waters for one or more stations and calendar years to **one PDF**. Each station occupies four A4 pages per year. The Rust program calculates the tides, draws the pages and builds the bookmarks directly. It runs offline with a local TCD database.

### 6.1 Generating a table

Open PowerShell at the repository root. Add the prebuilt Windows programs to the session’s search path and switch to `portugal/`. The database covers **1700–2100 inclusive**.

```powershell
$env:Path = (Resolve-Path -LiteralPath '.\executables\windows').Path + ';' + $env:Path
Set-Location -LiteralPath '.\portugal'
```

The following command generates the 2027 table for Cascais in local time and metres.

```powershell
table.exe -l "Cascais" -y 2027
```

This creates `table_cascais_2027.pdf`. The 365 days contain **705 high waters and 706 low waters**. The counts can differ because a calendar year can begin and end at different points in the tidal cycle.

For a combined volume, give a year or an inclusive range and repeat `-l` for each station. The default selection follows the reference ports listed in *Tabela de Marés 2027*, Volume I. Each command below creates a separate PDF.

```powershell
table.exe 2027
table.exe --year 2027 --include-offsets
table.exe 2027 -l "Cascais" -l "Leixoes" -o selected.pdf
table.exe -l "Cascais" --startyear 2027 --endyear 2030
table.exe -l "Cascais" -l "Horta" -s 2027 -e 2029 -o ports.pdf
```

| Output file | Stations | Years | A4 pages |
|:---|:---|:---|---:|
| `tide_tables_2027.pdf` | 18 Volume I reference ports | 2027 | 72 |
| `tide_tables_2027_with_offsets.pdf` | The same 18 ports and their 57 subordinate stations | 2027 | 300 |
| `selected.pdf` | Leixões and Cascais | 2027 | 8 |
| `tide_tables_2027-2030.pdf` | Cascais | 2027–2030 | 16 |
| `ports.pdf` | Cascais and Horta | 2027–2029 | 24 |

**The program refuses to overwrite an existing PDF.** Default filenames omit the clock and units. Combined volumes also omit the station names. Use `-o` to give each edition a distinct filename and quote paths containing spaces. This example saves a second Cascais edition in UTC and feet.

```powershell
table.exe 2027 -l "Cascais" -z -u ft --title "Port of Cascais" -o "Cascais 2027 UTC ft.pdf"
```

### 6.2 Finding stations and previewing a volume

Use `--list` alone to display the water-level catalogue. Add `-l` to filter it by name. Each row gives the station name, record type, time zone and source file. The catalogue excludes current stations. **Include the year with `--list` to preview the stations in printing order.** A preview writes no file.

| Command | Selection in `portugal.tcd` | Stations | Pages per year |
|:---|:---|---:|---:|
| `table.exe --list` | Complete catalogue in alphabetical order | 81 | — |
| `table.exe 2027 --list` | Volume I reference ports | 18 | 72 |
| `table.exe 2027 --include-offsets --list` | Volume I reference ports and their subordinates | 75 | 300 |
| `table.exe 2027 --all-stations --list` | All 22 reference stations and all 59 subordinates | 81 | 324 |

A **reference station** supplies the harmonic constants. A **subordinate station** uses its reference station’s tides with the time and height corrections stored in the database. The `--include-offsets` option adds the associated stations to the volume. A subordinate selected by name always receives its corrections.

```powershell
table.exe 2027 -l "Cascais" --include-offsets --list
table.exe 2027 -l "Cascais" --include-offsets -o cascais_and_offsets.pdf
table.exe 2027 -l "Ericeira" -o ericeira.pdf
```

The first command lists Cascais and Ericeira. The second prints both stations on eight pages. The third prints only Ericeira on four pages. Naming Ericeira explicitly as well as including it through Cascais produces one Ericeira table per year.

Station matching accepts full names, names before the first comma, unique prefixes and Volume I section numbers. For example, `201.6` selects Cascais, and `Leixoes` matches `Leixões`. If a name is ambiguous, list the candidates and use the full database name.

```powershell
table.exe --database portugal.tcd --list -l "Lajes"
table.exe 2027 -l "Lajes, Pico, Acores" -o lajes_pico_2027.pdf
```

### 6.3 Command reference

| Option | Effect |
|:---|:---|
| `YEAR`, `-y YYYY`, `--year YYYY` | Give a single year once. With `-l` and no year, the program uses the current year in the selected time basis. |
| `-s YYYY`, `--startyear YYYY`, `--start-year YYYY` | First year of an inclusive range. Supply both endpoints and omit the single year. |
| `-e YYYY`, `--endyear YYYY`, `--end-year YYYY` | Last year. It may equal the first year. Each selected station’s database must cover the entire range. |
| `-l NAME`, `--location NAME`, `--station NAME` | Select a station. Repeat for additional stations. Duplicate selections count once. |
| `--include-offsets`, `--offsets` | Include the subordinate stations attached to the selected reference ports. |
| `-a`, `--all-stations` | Include every water-level reference station and its subordinates. Use without `-l`. The default annual filename is `tide_tables_2027_all_stations.pdf` for 2027. |
| `--database FILE`, `--db FILE` | Restrict the search to a TCD file in the working directory. Repeat for multiple files. By default the program reads all `.tcd` files directly in that directory. |
| `--list` | List the catalogue or preview a selection. Omit `-o` and `--title`. |
| `--local`, `+z`, `-z n` | Use each station’s local civil time, including daylight saving where applicable. This is the default. |
| `-z`, `--utc` | Use UTC for all tide times and lunar phases. |
| `-u m`, `-u ft`, `--units m`, `--units ft` | Print heights in metres by default or select feet. |
| `--infer`, `-in y`, `-in n` | Use `--infer` or `-in y` to infer missing constituents where possible. `-in n` keeps inference off, the default. |
| `--title TEXT` | Set the printed heading for a single station. Its coordinates, tidal constants and datum stay the same. |
| `-o FILE`, `--output FILE` | Create a PDF at the specified path. The filename must end in `.pdf`. |
| `-h`, `--help`, `--version` | Show command examples with `--help` or report the embedded IANA time-zone data version with `--version`. |

The published PDF (`tables/tables_portugal_2027-30.pdf`) covers all 81 Portuguese stations from 2027 through 2030, with constituent inference and subordinate offsets enabled. From `tables/`, the launchers are `portugal.bat` on Windows and `bash portugal.sh` on Linux. Both use `portugal.tcd` and preserve an existing PDF. To generate a second copy, use a fresh filename. For example, on Linux:

```sh
./table --startyear 2027 --endyear 2030 --database portugal.tcd --infer --include-offsets --output portugal-new.pdf
```

On Windows use `.\table.exe` with the same arguments.

### 6.4 Reading and navigating the PDF

The PDF requests **continuous, single-column scrolling** and **fit to width**, starting at the top of page 1. Bookmarks also fit the destination page to the window width. A viewer may override these preferences.

For $N$ distinct stations and calendar years $y_0$ through $y_1$, the page count is $4N(y_1-y_0+1)$. Leap years have the same four-page layout. Multi-year volumes group bookmarks by year and then station. Single-year volumes with several stations start with station bookmarks. Volume I ports follow their published order, with additional selections in alphabetical order. Automatically included subordinates follow their reference port in database order.

In `ports.pdf`, the 2027 tables start on page 1 for Cascais and page 5 for Horta. The 2028 tables start on pages 9 and 13, and the 2029 tables on pages 17 and 21. Check each page’s time-zone heading before comparing events. Cascais uses `Europe/Lisbon` and Horta uses `Atlantic/Azores`. Choose `-z` to compare both ports on one clock.

Each page covers three months. Read days 1–16 down the first column of a month and continue with day 17 at the top of the second. The six half-month columns have a 92-point pitch and the daily rows are 42 points high. Event spacing contracts on days with more than four turns. Symbols mark new moon, first quarter, full moon and last quarter.

The PDF writer streams each page to disk using standard Helvetica for text and vector paths for the lunar symbols. If a character in a station name falls outside the font’s WinAnsi encoding, generate that station separately with a compatible Latin-script heading using `--title`.

### 6.5 Time, rounding and height conventions

The prediction engine solves for high and low waters at one-second resolution. For an event at Unix second $t$, the calendar adds 30 seconds, applies the clock offset in force at that instant and extracts the displayed minute and date. A turn at 23:59:40 can therefore print at 00:00 on the next day, even across a year boundary. Its height still comes from the solved instant. When a local clock repeats an hour, `a` and `b` identify the first and second occurrences. Events remain in chronological order.

To include turns that can round into the displayed year, the engine searches the UTC interval

$$[t_y-o_{\max}-30,\thickspace{}t_{y+1}-o_{\min}-30),$$

where $t_y$ and $t_{y+1}$ are the UTC starts of successive calendar years and $o_{\max}$ and $o_{\min}$ are the largest and smallest possible clock offsets in seconds. The displayed date determines which events appear in the table.

Heights are relative to each station’s datum and printed to one decimal place. A value that rounds to negative zero prints as `0.0`. Retain the higher-precision event series for numerical analysis. The tables are independent astronomical predictions and exclude weather effects. Instituto Hidrográfico (2012, 2025) provides the hydrographic context for the Portuguese annual tables.

## Chapter 7. `statistics.exe` — tidal datums, ranges and exposure

### 7.1 Estimands and analysis design

`statistics.rs` constructs a predicted water-level series and an independent list of solved turning points. It excludes current stations. NOAA(2000a, 2003) supplies datum terminology and methods used in hydrographic practice. The estimators described here are those of Tide Levels Calculator. They operate on predictions over user-selected intervals. Formal datum determination involves observations, quality control, benchmark connections, an adopted datum epoch and, where applicable, transfer from a control gauge. The name of a reported level alone confers no official status.

```bat
statistics.exe --database portugal.tcd --list ^
  -l Cascais
statistics.exe -l "Cascais" -um
statistics.exe -l "Cascais" --harmonics --extremes -um
statistics.exe -l "Cascais" -y2026 --monthly ^
  --exceedance 0.25 --threshold 3.0 -z -um -fj ^
  -o levels.json
statistics.exe -l "Cascais" --epoch 40 --annual -um ^
  -fc -o annual.csv
statistics.exe -l "Cascais" -b 2026-03-01 ^
  -e 2026-04-01 -s00:05 --detailed --threshold 2.5 -um
```

- `-l`, `--location`, `--all`, `--list` — Repeat station selections, process every water-level station, or inspect candidate sources. A unique prefix or town can suffice. Resolve ambiguities with a full name and explicit local database.
- `--database FILE` — Restrict selection to one or more local filenames. The search does not descend into folders.
- `--epoch 19` — Default interval from 1 January 2020 through 31 December 2038, normally station civil time.
- `--epoch 40`, `--noaa` — 1 January 2000 to 1 January 2040 exclusive. This reproduces the span used for NOAA's published astronomical extreme convention. It does not import NOAA station data.
- `-y YYYY`, `-b DATE -e DATE` — One calendar year or a paired inclusive start and exclusive end. Dates accept an optional time. Choose one interval specification.
- `-z`, `-s HH:MM`, `-u x|m|ft`, `-in y|n` — UTC, regular-grid interval, units and optional inference. Defaults are local, 10 min, native units and no inference.
- `--summary`, `--annual`, `--monthly` — Main reference levels, individual calendar years, or a twelve-month climatology pooling the same month across years.
- `--harmonics`, `--extremes` — Reference harmonics and ratios, or ten highest highs, lowest lows and greatest successive ranges.
- `--exceedance STEP`, `--threshold LEVEL` — Positive height increments for a curve, or specified thresholds for durations and crossing counts. Thresholds may be repeated.
- `--detailed` — All sections including distribution and timing diagnostics. Default increment 0.10 in the chosen units and default threshold at the predicted mean.
- `-ft`, `-fc`, `-fj`, `-o FILE` — Text, long-form CSV or JSON, to standard output or a new file. CSV fields are `Station, Section, Row, Field, Value`. JSON contains an array of station objects. Missing results are distinguished from zero.

The selection algorithm ranks case-insensitive exact names, accent-folded names, the first comma-delimited place name and prefixes in that order. Listing accepts a substring. For a named analysis without an explicit file restriction, equivalent town or full-name candidates in other databases can resolve to the first source if each lies within the implemented proximity tolerance. With coordinates in degrees relative to the first candidate, that test is

$$\sqrt{(\Delta\phi)^2+(\Delta\lambda\cos\phi_0)^2}<0.05^\circ .$$

This is a local coordinate heuristic used for choosing among releases. It cannot establish that two sensors share a benchmark. Inspect `--list` and restrict `--database` when stations have moved or been renamed.

### 7.2 Time means and event means

For duration $D=t_e-t_b$ construct knots $(t_i,h_i)$ at the regular samples, intervening extrema and interval endpoints. Integrate the piecewise-linear curve by the trapezoidal rule,

$$\mathrm{MSL}=\frac{1}{D}\sum_i\frac{h_i+h_{i+1}}{2}(t_{i+1}-t_i).$$

A segment crossing a civil month boundary is split by interpolation. Calendar means therefore weight elapsed seconds, including daylight-saving changes. The sample distribution uses the regular grid with the end excluded. The code allocates turning points to periods by their event instants and spring/neap pairs by their representative times.

For high-water heights $H_i$ and low-water heights $L_j$,

$$\mathrm{MHW}=\frac{\sum_i H_i}{N_H},\qquad \mathrm{MLW}=\frac{\sum_j L_j}{N_L},\qquad \mathrm{MTL}=\frac{\mathrm{MHW}+\mathrm{MLW}}{2}.$$

The harmonic intercept $Z_0$, the integrated MSL and the midpoint MTL need not agree. The finite interval may omit fractions of cycles. Shallow-water effects can distort peaks and troughs asymmetrically. A subordinate station has corrected levels and a time-warped curve. Its harmonic diagnostics describe its parent. The report reserves the independent `Z0` level for a reference station.

### 7.3 Daily inequalities and spring–neap selection

To approximate local lunar days, let $a,b$ be successive lunar-quarter times in Unix seconds, $j$ the phase index at $a$ and $\lambda$ east-positive longitude in degrees. The function `tidal_days` locates integer crossings of

$$u(t)=\frac{t}{86400}+\frac{\lambda}{360}-\frac12-\frac{j}{4} -\frac{t-a}{4(b-a)}.$$

It interpolates crossing times within each phase segment and rounds to seconds. Only complete intervals between successive approximate transits are retained. The highest high and lowest low in each contribute to MHHW and MLLW. With at least two of the relevant type, the second highest high and second lowest low contribute to MLHW and MHLW. The second-order selection is important if there are extra turns. The diurnal tide level is $(\mathrm{MHHW}+\mathrm{MLLW})/2$.

For lunar phase time $P_i$, the search window extends from $(P_{i-1}+P_i)/2$ up to $(P_i+P_{i+1})/2$. Incomplete windows are discarded. For each four consecutive alternating extrema spanning at most 27 hours, compute

$$H_{\ast}=(H_1+H_2)/2,\qquad L_{\ast}=(L_1+L_2)/2,\qquad R_{\ast}=H_{\ast}-L_{\ast}.$$

Require a positive range. Select the greatest $R_{\ast}$ around new and full moon and the least around first and last quarter. Average the selected highs and lows separately to obtain MHWS, MLWS, MHWN and MLWN. Signed phase lag in hours is $(\lfloor(t_1+t_4)/2\rfloor-P_i)/3600$. The eligibility check excludes diurnal form factors and, when complete lunar days are available, requires more than half of those days to have at least two highs and two lows. These operational definitions accommodate local delay. An average of all high waters on the dates of syzygy would give a different statistic.

### 7.4 Ranges, classification and harmonic diagnostics

| Symbol | Calculation | Physical interpretation |
| --- | --- | --- |
| ATR | $\max H-\min L$ | Extreme span over the interval |
| Mn | $\mathrm{MHW}-\mathrm{MLW}$ | Mean tidal range |
| Mn/2 | $\mathrm{Mn}/2$ | Half the mean range |
| Gt | $\mathrm{MHHW}-\mathrm{MLLW}$ | Great diurnal range |
| DHQ | $\mathrm{MHHW}-\mathrm{MHW}$ | High-water inequality |
| DLQ | $\mathrm{MLW}-\mathrm{MLLW}$ | Low-water inequality |
| MSR | $\mathrm{MHWS}-\mathrm{MLWS}$ | Mean spring range |
| MNR | $\mathrm{MHWN}-\mathrm{MLWN}$ | Mean neap range |
| MSR/MNR | $\mathrm{MSR}/\mathrm{MNR}$ | Spring–neap modulation |
| Successive range | $\lvert h_{i+1}-h_i\rvert$ | Individual rise or fall |

Extreme events can be years apart. A successive range uses an adjacent high and low with their own elapsed duration. The spring-to-neap ratio requires a defined, nonzero denominator.

The form factor and the fractional squared-amplitude share are

$$F=\frac{A_{K1}+A_{O1}}{A_{M2}+A_{S2}},\qquad s_j=100\thinspace{}\frac{A_j^2}{\sum_k A_k^2}.$$

The form factor is unavailable without the required anchors. The program uses semidiurnal for $F<0.25$, mixed mainly semidiurnal for $0.25\le F<1.5$, mixed mainly diurnal for $1.5\le F<3$ and diurnal for $F\ge3$. Mean spring range in metres gives the separate size classes microtidal below 2, mesotidal from 2 to below 4, macrotidal from 4 to below 6 and hypertidal from 6 upwards.

The harmonic table ranks terms by amplitude, gives their speed, period, Greenwich lag, ratio to `M2`, share, cumulative share and database or inferred origin. For well-separated sinusoids covering many cycles the variance contribution is approximately $A_j^2/2$. For a finite gappy record cross-products and annual modulation invalidate an exact partition by $s_j$. The source also computes $(2g_{M2}-g_{M4})\bmod360^\circ$ and ratios including `M4/M2`, `MS4/M2` and `M6/M2`. For Cascais, the packed database gives an `M2`–`M4` relative phase of 303.55° and an `M4/M2` amplitude ratio of about 0.0105. These describe distortion. They do not determine the discharge asymmetry of an estuary by themselves.

### 7.5 Distributions and exceedance durations

For $N$ values $x_i$ let $\bar x=N^{-1}\sum x_i$ and $\mu_k=N^{-1}\sum(x_i-\bar x)^k$. Population variance, standard deviation, quadratic mean, skewness and excess kurtosis are $\mu_2$, $\sqrt{\mu_2}$, $\sqrt{\mu_2+\bar x^2}$, $\mu_3/\mu_2^{3/2}$ and $\mu_4/\mu_2^2-3$. The last two require positive variance. The percentile at fractional probability $p$ linearly interpolates the sorted samples at zero-based index $(N-1)p$. Individual-event distributions and equally spaced height distributions answer different sampling questions. Vertical rates use consecutive regular samples, $3600(h_{i+1}-h_i)/\Delta t$ in height units per hour.

For a threshold $c$ bracketed by adjacent knots, linear interpolation gives

$$t_c=t_i+\frac{c-h_i}{h_{i+1}-h_i}(t_{i+1}-t_i),\qquad P_{>}(c)=\frac{100}{D}\int_{t_b}^{t_e}\mathbf 1_{h(t)>c}\thinspace{}dt .$$

The threshold report counts upward and downward transitions, times strictly above and below, time equal to the level on flat segments and durations of continuous runs clipped at both interval boundaries. Annualisation uses 365.2425 days. The multi-level calculation accumulates the proportional duration of each sloping segment across a grid of levels. The resulting duration curve is descriptive of the selected deterministic series. For precise times at one mark use Chapter 5's harmonic crossing solver. Refine the statistics grid to check the convergence of integrated quantities.

### 7.6 Numerical results for Cascais

The default 19-year analysis covers 2020-01-01 00:00 through 2039-01-01 00:00 exclusive in `Europe/Lisbon`. It contains 999,360 ten-minute samples, 13,410 high waters, 13,409 low waters, 6,704 complete approximate lunar days, 470 selected springs and 469 neaps. Inference was disabled. The form factor 0.097 and mean spring range 2.813 m classify the station as semidiurnal and mesotidal. The two numerical columns give elevations relative to ZH and to the predicted MSL, respectively.

| Code | Predicted level or reference | ZH (m) | MSL (m) |
| --- | --- | ---: | ---: |
| HAT | Highest astronomical tide (estimate) | 4.154 | 1.854 |
| MHWS | Mean high water springs | 3.709 | 1.409 |
| MHHW | Mean higher high water | 3.418 | 1.118 |
| MHW | Mean high water | 3.342 | 1.042 |
| MLHW | Mean lower high water | 3.267 | 0.967 |
| MHWN | Mean high water neaps | 2.941 | 0.641 |
| DTL | Diurnal tide level | 2.319 | 0.019 |
| MTL | Mean tide level | 2.305 | 0.005 |
| MSL | Mean sea level (time weighted) | 2.300 | 0.000 |
| Z0 | Harmonic mean level | 2.300 | -0.000 |
| MLWN | Mean low water neaps | 1.675 | -0.625 |
| MHLW | Mean higher low water | 1.314 | -0.986 |
| MLW | Mean low water | 1.267 | -1.033 |
| MLLW | Mean lower low water | 1.221 | -1.079 |
| MLWS | Mean low water springs | 0.896 | -1.404 |
| LAT | Lowest astronomical tide (estimate) | 0.475 | -1.825 |
| Zero | Station datum (ZH) | 0.000 | -2.300 |

HAT occurred at 03:44:48 UTC on 13 February 2032 and LAT at 09:30:48 UTC on 3 March 2037. The 3.679 m extreme span exceeds the greatest successive range of 3.659 m. The smallest successive range was 0.595 m. Mean range was 2.075 m, great diurnal range 2.197 m, mean neap range 1.265 m, DHQ 0.075 m and DLQ 0.047 m. Differences are formed before display rounding. The reported MSL exceeds $Z_0$ by approximately 0.00000528 m. That small numerical difference has no implication of micrometre observational accuracy.

The HAT and LAT labels are reserved for spans of at least 19 calendar years. Shorter searches describe the highest and lowest predicted waters of the requested interval. Astronomical modulation, changing constituent sets and the chosen endpoints affect even a long-period extreme. A maximum over 19 years need not equal a maximum over 40 years.

### 7.7 The time spent at a level and the distribution of turns

Consider a single sinusoid $h=Z_0+A\cos\theta$ observed uniformly in time over an integer number of periods. The phase is uniform on $[0,2\pi)$. Two phases in a cycle map to each interior level. Changing variables using $|dh/d\theta|=A|\sin\theta|$ gives the continuous time-density and exceedance fraction for $Z_0-A < c < Z_0+A$,

$$p_h(c)=\frac{1}{\pi\sqrt{A^2-(c-Z_0)^2}},\qquad \Pr(h>c)=\frac{1}{\pi}\arccos\left(\frac{c-Z_0}{A}\right).$$

The exceedance fraction is one at or below the lower endpoint and zero at or above the upper endpoint, because each isolated turn has zero duration. The density is large near either turn, where the surface changes slowly. The mean is $Z_0$ and the variance is $A^2/2$. By contrast, the list of turning heights contains only $Z_0+A$ and $Z_0-A$. Its variance with equal counts is $A^2$. The distinction persists for a many-line tide, although the simple density no longer applies. Chapter 5 of Boon(2004) and the handbook by NOAA(2003) provide the hydrographic context for choosing the population of observations underlying a datum.

For a differentiable multi-line signal on a finite interval of duration $D$, the change of variables generalises at regular levels to

$$p_D(c)=\frac{1}{D}\sum_{t_i:\ h(t_i)=c}\frac{1}{|h'(t_i)|}.$$

Each monotone part of the curve contributes one inverse slope where it crosses $c$. A segment exactly equal to $c$ over a finite duration gives a separate point mass. This explains the distinction in `statistics.exe` between time above, below and equal to a level. The implementation obtains durations from linear segments and does not divide by an almost zero analytical derivative at a turning point.

The trapezoidal rule is exact for each linear segment of the integration mesh. For a twice differentiable continuous reference tide on a segment of length $\Delta t_i$ with $|h''|\leq K_i$, the absolute integral error relative to that smooth tide is at most $K_i\Delta t_i^3/12$. The corresponding mean error is bounded by the sum of those terms divided by $D$. This is a local quadrature result. The integer time mapping of an unequal-offset station can introduce small steps, so convergence with sample spacing should be checked directly there. The program inserts solved turns to preserve peaks in the mesh, and excludes these extra knots from the regular-sample percentiles. It limits a request to 25 million regular samples.

### 7.8 A threshold experiment in Cascais

Use a threshold of 2.50 m above ZH, station Cascais, UTC, and the interval from 00:00 on 1 January 2026 up to 00:00 on 2 January. The following commands interrogate the same tide in two ways. At an interactive Windows command prompt `%T` requests hours, minutes and seconds. Use `%%T` in a batch script.

```bat
tide.exe -l "Cascais" -mp -fc -em pSsMm -z -um -tf "%T" ^
  -ml 2.5m -b "2026-01-01 00:00" -e "2026-01-02 00:00"
statistics.exe -l "Cascais" -z -um -fc --threshold 2.5 ^
  -b 2026-01-01 -e 2026-01-02 -s 00:10
```

The first command reports the falling crossings at 03:01:06 and 15:24:48 and the rising crossings at 09:56:47 and 22:10:20. The level already exceeds the threshold at midnight and finishes above it. The three portions above the threshold, clipped to this UTC day, have lengths of 10,866 s, 19,681 s and 6,580 s. Their sum is 37,127 s, or 10.313056 h using the integer crossing seconds. Counts of rises and continuous periods above a level can differ because a period may begin before the analysis does.

Repeat the statistics command with different grid intervals. The full model and its event search are held fixed. The following values come from the numerical fields in the CSV report.

| Grid | Time-weighted MSL (m) | Time above (h) | Time above (%) |
|---|---:|---:|---:|
| 01:00 | 2.283875 | 10.297617 | 42.90674 |
| 00:30 | 2.283273 | 10.309020 | 42.95425 |
| 00:10 | 2.282982 | 10.312436 | 42.96848 |
| 00:05 | 2.282962 | 10.312946 | 42.97061 |
| 00:01 | 2.282956 | 10.313066 | 42.97111 |

The one-hour mesh differs from the integer-crossing sum by about 55.6 s over this day, and the ten-minute mesh by about 2.2 s. The integer times themselves are rounded to the resolution of the solver. Convergence of these two estimates tests numerical integration. It does not show that the real water surface crossed the mark within those tolerances. The one-day MSL is also lower than the 19-year value in Section 7.6. A solar day samples less than two complete `M2` cycles and only a fraction of longer modulations.

### 7.9 Astronomical extremes, envelopes and probability

For one fixed set of annual factors, the triangle inequality gives an absolute upper bound $Z_0+\sum_j A_jf_j$ and a lower bound $Z_0-\sum_j A_jf_j$ at a reference water-level station. Simultaneous alignment of all phases is a separate constraint. The phases evolve on a trajectory fixed by the same time variable, and astronomical arguments and compound frequencies impose additional relationships. The bound is usually loose. The six-amplitude estimate in `tide.exe -ms` is a plotting and reporting heuristic and has no guarantee of enclosing the full tide.

The HAT and LAT estimates in `statistics.exe` use actual computed high and low waters in the selected span. The long-epoch check compares the civil end date and time to the start advanced by 19 calendar years. A boundary sample can be the greatest value of a clipped short trace while being ineligible as a high-water event. Similarly, a continuous maximum between grid points can exceed every sampled level. A study of annual high-water records must state whether its maxima refer to turns, grid observations, or the complete continuous interval including both boundaries.

Haigh, Eliot and Pattiaratchi(2011) demonstrate the role of long lunar modulations in the timing of high tidal levels. A maximum over a prescribed deterministic epoch supplies an envelope estimate for that calculation. Assigning a return period to an observed flood requires a stochastic model of the relevant meteorological and other contributions as well as a joint treatment of their occurrence with the astronomical tide. The annualised hours in Section 7.5 rescale duration and give no flood recurrence probability.

## Chapter 8. `tide_editor.exe` — station inspection and database editing

`tide_editor.rs` is a native Windows application. It enumerates local TCD files and includes an optional explicit file. The default database path is `harmonics.tcd` in the working directory. Start with a separate copy of the database when editing. A station name can be present in more than one open file. As in the binary utilities described by PFM Software and Flater(2015), the database identity and the record index together determine which record a link addresses.

```bat
tide_editor.exe portugal.tcd
```

1. Filter by name, country or station identifier and by reference or subordinate type. Search for `Cascais`, select the record and centre the map. The list and the map refer to the same selection. Check the active database, coordinates and station ID before opening the editor.
2. Open the reference record. Inspect the reference plane, datum offset, units, time meridian, civil zone, source, restrictions, dates, confidence and harmonic rows. A change to the longitude used for mapping does not rephase a fitted record. A change of meridian requires a consistent change of stored lags.
3. Inspect the subordinate list, for example Ericeira. Verify the parent, the high and low time additions, scale factors and level additions. For currents, check true directions and flood and ebb corrections. Changing the parent changes the physical interpretation of every offset.
4. Save an intentional change with **OK**. The editor writes the station at that point. Cancelling a newly opened dialog cannot undo a previous completed write. Before deleting a reference, review the dependent list. Confirming the cascade also deletes its subordinate records. Reparent valid dependents first if they must survive.
5. Close the editing session normally, then inspect metadata and recompute a short series in a clean prediction directory. Check both the edited station and affected children, including a spring and a neap. A printable station report is available for a record audit.

The reader buffers packed fields and can defer full record decoding. The version 2 writer checks for 1–255 constituents and 1–10,000 annual rows. A catalogue beyond those limits cannot be saved by this editor. Ordered parallel batches, a virtual list and substring indexes reduce work for large catalogues. The offline Natural Earth 1:10 million land polygons use spatial bounding trees, clipping hierarchies, multiple detail levels and raster caches. Background file and geometry workers prepare results for native GDI rendering. The map provides geographic context at a generalised scale. A plotted coastline is unsuitable for locating a benchmark or determining navigable depth.

Writable version 2 sessions create a recovery image with `.running` appended to the filename. A version 1 database or one with an existing recovery image opens read-only under the session checks. A file can also be opened explicitly in read-only mode internally. Replacement is staged and record references are remapped when numbering changes. Normal completion removes the recovery image owned by that session. The revert path restores it. After an interrupted session preserve both files and establish which contains the intended edits before attempting recovery. The recovery image is temporary. Keep an independent archival copy and a record of the changes, especially when editing datum or harmonic values.

## Chapter 9. `congen.exe` — constructing the astronomical basis

### 9.1 Inputs and epoch selection

`congen.rs` implements the generator credited to Flater(1997). It converts a definition list into angular speeds, equilibrium arguments and nodal factors following the harmonic conventions of Schureman(1958) and Zetler(1982) for the National Ocean Survey. `congen_input.txt` documents the field order and warns of historical naming collisions between harmonic systems. Use definitions, arguments and fitted constants from a compatible convention. In particular, an `-IOS` suffix can distinguish a different definition from a similarly named term. For the following examples, copy `portugal/congen_input.txt` into the working directory. Use a separate working directory for the conversion examples in Chapters 9–13 and choose unused output names.

```bat
congen.exe -b 1700 -e 2100 -a2 ^
  < congen_input.txt > astronomy.txt
congen.exe -b 2020 -e 2038 -a1 -tcd basis.tcd ^
  < congen_input.txt
congen.exe -sp98test > schureman_checks.txt
```

Read definitions on standard input. `-b` and `-e` are **inclusive** years from 1 through 4000 with defaults 1970 and 2037. `-a1`, the default, differentiates the astronomical polynomials at the start of 1900. `-a2` uses the start of the integer midpoint year $\lfloor(y_b+y_e)/2\rfloor$. The last of the two flags controls the result. `-a0` is rejected. `-tcd` writes a version 2 astronomical database without stations. `-sp98test` produces diagnostic tables for comparison with Special Publication 98. It does not construct station records.

The national database covers 1700–2100. The final switch, -a2, selects the midpoint speed epoch of 1900. Harmonic analysis uses the same epoch. The browser covers 1700–2200 and uses -a1 to retain the 1900 speeds throughout. The original C++ Congen and the independent Rust implementation agree on all 175 speeds and all annual arguments and nodal factors at the printed precision for each interval.

### 9.2 Fundamental angles

The time variable $T=(t+2209032000)/3155760000$ is measured in Julian centuries. Define

$$P(T)=c_0+c_1 T+c_2 T^2+c_3 T^3,\qquad P'(T)=c_1+2c_2 T+3c_3 T^2 .$$

The following coefficients reproduce `v_terms` and `midyear_terms`. In this table $d(a,b,c)=a+b/60+c/3600$ degrees. The symbol $L$ denotes the solar time angle used in the definition file's `T` column. It is distinct from the century variable. The final component of the start-of-year vector is the constant 1.

| Argument | $c_0$ (°) | $c_1$ |
| --- | --- | --- |
| $L$ | 0 | $36525(360)$ |
| Lunar mean longitude $s$ | $d(270,26,14.72)$ | $1336(360)+1108411.2/3600$ |
| Solar mean longitude $h$ | $d(279,41,48.04)$ | $129602768.13/3600$ |
| Lunar perigee $p$ | $d(334,19,40.87)$ | $11(360)+392515.94/3600$ |
| Solar perigee $p_1$ | $d(281,13,15)$ | $6189.03/3600$ |
| Lunar ascending node $N$ | $d(259,10,57.12)$ | $-(5(360)+482912.63/3600)$ |

| Argument | $c_2$ | $c_3$ |
| --- | --- | --- |
| $L$ | 0 | 0 |
| Lunar mean longitude $s$ | $9.09/3600$ | $0.0068/3600$ |
| Solar mean longitude $h$ | $1.089/3600$ | 0 |
| Lunar perigee $p$ | $-37.24/3600$ | $-0.045/3600$ |
| Solar perigee $p_1$ | $1.63/3600$ | $0.012/3600$ |
| Lunar ascending node $N$ | $7.58/3600$ | $0.008/3600$ |

Let $\mathbf V=(L,s,h,p,p_1,1)$ at the start of each UTC year. Evaluate $(N,p,p_1)$ for slow corrections at the midpoint of the two consecutive year starts, so leap years contribute their actual duration. With obliquity $\epsilon=d(23,27,8.26)$ and lunar inclination to the ecliptic $i=d(5,8,43.3546)$, the routines compute the inclination $I$ to the equator and auxiliary angles as follows. Trigonometric arguments and inverse-trigonometric results in this section are expressed in degrees.

$$\cos I =\cos\epsilon\cos i-\sin\epsilon\sin i\cos N,$$

$$\sin\nu=\sin i\sin N/\sin I,$$

$$\xi=N-\mathrm{atan2}\left(\frac{\sin\epsilon\sin N}{\sin I}, \cos N\cos\nu+\sin N\sin\nu\cos\epsilon\right),$$

$$\nu'=\mathrm{atan2}(\sin 2I\sin\nu,\sin 2I\cos\nu+0.3347),$$

$$2\nu''=\mathrm{atan2}(\sin^2 I\sin 2\nu,\sin^2 I\cos 2\nu+0.0727).$$

With $P=p-\xi$, put

$$Q=\mathrm{atan2}(0.483\sin P,\cos P),$$

$$R=\mathrm{atan2}(\sin 2P,\cot^2(I/2)/6-\cos 2P),$$

$$Q_a=(2.31+1.435\cos 2P)^{-1/2},$$

$$R_a=(1-12\tan^2(I/2)\cos 2P+36\tan^4(I/2))^{-1/2}.$$

### 9.3 Basic, compound and satellite definitions

A `Basic` record supplies six coefficients $\mathbf v$ for $\mathbf V$, six auxiliary coefficients, and a nodal formula number. Internally $\mathbf U=(\xi,\nu,\nu',2\nu'',Q,R,P-Q)$ has seven elements. The seventh coefficient is zero for a parsed basic record and is available for internal bases. With $u_Q$ the coefficient of $Q$, the implementation uses

$$E_y=\left(\mathbf v\cdot\mathbf V(t_y)+\mathbf u\cdot\mathbf U(t_{\mathrm{mid},y})\right)\bmod360^\circ,$$

$$\sigma=\frac{\mathbf v\cdot\mathbf V'(T_{\mathrm{epoch}})+u_Qp'(T_{\mathrm{epoch}})}{876600}.$$

The denominator is the number of hours in 36,525 days. Define $s_I=\sin I$, $c=\cos(I/2)$, $s=\sin(I/2)$ and $a=\sin 2I$ for the next table only. The supported nodal formulas in `factor` are

| Formula ID | Nodal factor |
|---:|---|
| 1 | $1$ |
| 73 | $(2/3-s_I^2)/0.5021$ |
| 74 | $s_I^2/0.1578$ |
| 75 | $s_I c^2/0.38$ |
| 76 | $a/0.7214$ |
| 77 | $s_I s^2/0.0164$ |
| 78 | $c^4/0.9154$ |
| 79 | $s_I^2/0.1565$ |
| 144 | $(1-10s^2+15s^4)c^2/0.5873$ |
| 149 | $c^6/0.8758$ |
| 206 | $f_{75}/Q_a$ |
| 215 | $f_{78}/R_a$ |
| 227 | $\sqrt{0.8965a^2+0.6001a\cos\nu+0.1006}$ |
| 235 | $\sqrt{19.0444s_I^4+2.7702s_I^2\cos(2\nu)+0.0981}$ |

For example, the internal `M2` base has $V=2L-2s+2h$ in the longitude notation, $u=2\xi-2\nu$ and factor 78. The `S2` base has $V=2L$, zero auxiliary phase and factor 1. The `K1` base uses $L+h-90^\circ-\nu'$ and factor 227.

A `Compound` record supplies signed coefficients $b_k$ in the order `O1 K1 P1 M2 S2 N2 L2 K2 Q1 NU2 S1 M1-DUTCH LDA2`. Trailing zero coefficients may be omitted. For annual rows,

$$\sigma=\sum_k b_k\sigma_k,\qquad E_y=\left(\sum_k b_k E_{ky}\right)\bmod360^\circ,\qquad f_y=\prod_k f_{ky}^{|b_k|}.$$

The absolute powers are important for difference frequencies. `M4` has twice the speed, twice the argument modulo 360° and the square of the `M2` nodal factor. Its local amplitude and lag are fitted independently.

A `Doodson` record gives the six primary coefficients and a satellite count, followed by satellite rows. For raw fields $(d_p,d_N,d_{p_1},\alpha,r)$ the code uses $\beta=d_p p-d_N N+d_{p_1}p_1+360^\circ\alpha$. The negative sign implements the node convention of the parser. Rows with `R` in the ratio token are excluded in this implementation. The complex correction is

$$C=1+\sum_k r_k\cos\beta_k,\quad S=\sum_k r_k\sin\beta_k,$$

$$f=\sqrt{C^2+S^2},\quad E=(\mathbf v\cdot\mathbf V+\mathrm{atan2}(S,C))\bmod360^\circ .$$

The primary speed here is $\mathbf v\cdot\mathbf V'/876600$. The parser limits the declared satellite count to 4,096. Text output gives speeds to seven decimals, arguments to two and factors to four, in constituent-major order. The blocks contain one value per year per constituent and end with `*END*` delimiters. Keep the order when constructing reference records.

### 9.4 Reconciling astronomical notation with the input grammar

Doodson(1921) uses integer combinations of fundamental angles to organise the potential into families. In the traditional six-digit representation the first digit gives the coefficient of mean lunar time $\tau$, and subtracting five from each remaining digit gives the signed coefficients of $s,h,p,N',p_1$ in that order. Here $N'$ denotes the negative node longitude in that basis. At the level of angular rates, $\dot\tau=\dot L+\dot h-\dot s$. The angle $\tau$ here is astronomical and must be distinguished from the elapsed seconds $\tau_y$ in Chapter 3. Fixed phase offsets must be supplied separately.

| Code | Doodson number | Variable part of the phase | Basic phase in `congen.exe` before $u$ |
|---|---|---|---|
| M2 | 255.555 | $2\tau$ | $2L-2s+2h$ |
| S2 | 273.555 | $2\tau+2s-2h$ | $2L$ |
| K1 | 165.555 | $\tau+s$ | $L+h-90^\circ$ |
| O1 | 145.555 | $\tau-s$ | $L-2s+h+90^\circ$ |

For example, `273.555` has the multipliers $(2,2,-2,0,0,0)$. Substitution gives the solar semidiurnal speed. The quarter-turn constants for `K1` and `O1` have zero derivative, which is why an agreement of frequencies alone cannot validate a phase convention. The input field called `Doodson` expects the program's already expanded primary coefficients in the order $L,s,h,p,p_1,\text{constant}$, followed by satellite definitions. Passing the six printed digits to these fields would generate a different constituent. The four named lines in this example are selected through the built-in bases by `Compound` entries in the supplied definition list.

A useful test of the order of operations is `M4`. At the displayed precision the 2026 `M2` argument is $66.36^\circ$. Twice that is $132.72^\circ$, while the stored `M4` argument is $132.71^\circ$. The compound operation takes place before rounding each annual output. Similarly, the factor of the overtide is computed from the internal factor of the parent. Recovering a compound from an already rounded exchange file can move the final digit. The prediction routines use the stored row for each line.

### 9.5 Changing the astronomical basis

Suppose two catalogues give the same speed but annual quantities $(f_y,E_y)$ and $(f'_y,E'_y)$ for a shared name. With a fixed time origin and common meridian, the two predicted contributions agree at all times in a year precisely when their complex coefficients agree,

$$A f_y e^{\mathrm i(E_y^{\ast}-g^{\ast})}=A' f'_y e^{\mathrm i(E_y^{\prime\ast}-g^{\prime\ast})}.$$

For positive factors one can set $A'=A f_y/f'_y$ and $g'=g+E'_y-E_y$ modulo $360^\circ$. A single stationary pair works across all years only if the required amplitude ratio and phase difference remain constant. If the speeds differ, a phase matched at one instant also drifts as $\Delta\sigma\thinspace{}\Delta t$ in degrees for elapsed hours $\Delta t$. The equality criterion concerns nonzero individual lines and assumes the other terms are unchanged.

This is why the case-insensitive name matching in the merged catalogue has physical consequences. It selects a common astronomical definition with Portuguese precedence. It cannot generally preserve a different multi-year world calibration solely by renaming a constituent. The underlying data source is part of the specification of a prediction, even when two station records print the same local constants.

## Chapter 10. `harmgen.exe` — recovering constants from observations

### 10.1 Meaning of the fitted coefficients

`harmgen.rs` implements the estimator credited to Flater(1998). It reads the astronomical **definition file**, a time series and the name of an output SQL script. Each observation consists of a signed integer Unix timestamp and a finite numeric value separated by whitespace. Use one pair per line without headings, delimiters other than whitespace, time-zone suffixes or missing-value sentinels. An unpaired token, an empty series, a non-finite value or a date outside years 1–4000 is rejected. Unordered data are sorted by timestamp for fitting. Repeated observations still contribute weight. The parser cannot infer whether a finite sentinel such as 9999 means missing data.

Parker(2007) and Pawlowicz, Beardsley and Lentz(2002) discuss the linear harmonic inverse problem and constituent resolvability. For $K$ requested constituents, form an $N\times(2K+1)$ matrix. With $\phi_{ij}=\omega_j(t_i-t_{y_i})+E_{j,y_i}\pi/180$ in the full-precision convention,

$$X_{i0}=1,\qquad X_{i,2j-1}=f_{j,y_i}\cos\phi_{ij},\qquad X_{i,2j}=f_{j,y_i}\sin\phi_{ij},\quad 1\le j\le K .$$

The least-squares estimator and polar conversion are

$$\widehat{\beta}=\arg\min_{\beta}\Vert X\beta-\mathbf y\Vert_2^2.$$

$$A_j=\sqrt{C_j^2+S_j^2},\qquad g_j=\left[\frac{180}{\pi}\mathrm{atan2}(S_j,C_j)\right]\bmod360^\circ .$$

Here $\beta=(Z_0,C_1,S_1,\ldots,C_K,S_K)^{\mathsf T}$ is the coefficient vector and $C\cos\phi+S\sin\phi=A\cos(\phi-g)$ in consistent angular units. The positive sine coefficient gives the subtracted lag in the predictor. Phase becomes unstable as amplitude approaches zero. The intercept is fitted jointly. `--datum_override` changes the datum value written to SQL while retaining the fitted harmonics. `--datum` names the vertical reference. Neither option performs a geodetic transformation.

The default compatibility path rounds speed to seven decimals and factors to four. It transports the argument to the Unix origin with the original speed, normalises it to 16 decimals and reconstructs the annual phase with the rounded speed. For $H_y=t_y/3600$ hours and rounded speed $\tilde\sigma$, the effective initial angle in degrees is

$$\widetilde E_y=\tilde\sigma H_y+\mathrm{round}_{16}\big[(E_y-\sigma H_y)\bmod360^\circ\big].$$

`--full-precision` retains the internal astronomical values. Fitting uses per-year rows directly. The prediction-time blend of Chapter 3 is a separate operation. Consequently a reconstructed TCD curve can differ slightly from the unquantised fit even with the same observations.

### 10.2 Resolution, conditioning and solver selection

For frequencies $\sigma_j,\sigma_k$ in degrees per hour and duration $T_h$ in hours, the relative rotation count is $R_{jk}=|\sigma_j-\sigma_k|T_h/360$. The usual Rayleigh separation scale is one cycle. The program orders the speeds and warns below 0.99 rotations for adjacent frequencies and for a term relative to the constant. It uses 8,765.82 hours per average Gregorian year. A warning does not discard a term. The 1-, 5- and 9-year definition files supply different candidate sets. A long calendar span alone cannot overcome severe gaps, aliases or a poorly conditioned sampling pattern.

At uniform interval $\Delta t$ hours the nominal Nyquist frequency is $1/(2\Delta t)$ cycles per hour. Energy above it may alias into the fit. Block averaging further attenuates a harmonic by $\sin(\omega\Delta t/2)/(\omega\Delta t/2)$ with consistent time units. Inspect the sampling history before attributing very small fitted components to local physics.

The solver builds the normal matrix and right-hand side in blocks. On regular grids, products of sines and cosines reduce to trigonometric sums. For phase increment $d$ reduced to the principal interval, the identity used in `trig_sum` is

$$\sum_{k=0}^{n-1}e^{\mathrm i(\phi+kd)} =n\frac{\mathrm{sinc}(nd/2)}{\mathrm{sinc}(d/2)} e^{\mathrm i[\phi+(n-1)d/2]},\qquad \mathrm{sinc}(x)=\frac{\sin x}{x}.$$

For $|x|<10^{-4}$ it uses $1-x^2/6+x^4/120$. Compensated corrections account for gaps in suitable grids. Direct phase evaluation, annual rotations and periodically re-anchored recurrences reduce repeated trigonometric work. CPU feature tests choose available vector kernels. The memory budget controls numerical workspace, separate from the observation storage and program overhead.

When conditioning and residual checks permit, scaled Cholesky factorisation solves $X^\mathsf{T}X\beta=X^\mathsf{T}y$ with correction checks. Forming normal equations squares the condition number in the full-rank two-norm case. The alternative path reduces tall blocks by QR, combines triangular factors and uses a triangular solve or a one-sided Jacobi singular value decomposition. A deficient system can yield minimum-norm coefficients with non-unique physical interpretations. Preserve the reported rank, solver and warnings. The reported residual is

$$\mathrm{RMS}_{\mathrm{fit}}=\sqrt{\frac{1}{N}\sum_i(y_i-X_i\widehat{\beta})^2}.$$

It is a training residual. It supplies neither an independent forecast error nor a coefficient confidence interval.

### 10.3 Reproducible Cascais fit and export

The current fit uses `cascais/waterlevels/cascais.detrended.txt` and `cascais/congen_9yrs.txt`. The definition filename identifies the constituent set. The fit uses the full observation interval.

To reproduce the fit, open Windows Command Prompt at the repository root and choose an unused SQL output name.

```bat
cd /d cascais
harmgen.exe --name "Cascais, Portugal" ^
  --country Portugal ^
  --timezone ":Europe/Lisbon" --units meters --datum ZH ^
  --datum_override 2.30 ^
  --restriction "Non-commercial use only" ^
  --no-intermediate ^
  --coordinates 38.69319444 -9.41530555 --threads 4 ^
  congen_9yrs.txt waterlevels\cascais.detrended.txt cascais_fit.sql
```

The observation interval in `cascais/cascais.report.txt` runs from 1 January 1959 at 00:00 UTC through 26 December 2026 at 23:48 UTC. The fit log in `cascais/results_sql/cascais.harmgen.log` records **3,671,082 observations**, 145 constituents and rank 291 of 291. Conditioned Cholesky gave a residual RMS of **0.063292677 m**. The series retains its gaps and variable sampling intervals.

The Cascais export (`cascais/cascais.output`) places 145 fitted constituents and 30 empty slots in the 175-entry catalogue. The fitted M2 pair is 0.989191364 m and 65.18924282°. The S2 pair is 0.344583550 m and 91.04928115°. Both offline calculators retain the 145 fitted pairs. The rebuilt TCD stores 130 nonzero amplitudes after rounding, and 16 terms exceed the 0.01 m threshold used in Section 15.5.

#### Harmgen options

- `--name`, `--original_name`, `--station_id_context`, `--station_id` — Station identity and source identifiers.
- `--coordinates LAT LON`, `--timezone`, `--country` — Decimal north-positive latitude and east-positive longitude, display zone and country.
- `--units`, `--min_dir`, `--max_dir` — `meters`, `feet` or `knots`, and true current bearings when relevant.
- `--source`, `--notes`, `--comments`, `--legalese`, `--restriction`, `--xfields` — Provenance, user guidance, rights and additional metadata.
- `--threads N`, `--memory-mib N` — Worker choice, zero for automatic, and numerical workspace, default 128 MiB.
- `--no-intermediate` — Suppress the fixed working files `oct_input` and `oct_output`. Separate simultaneous runs if these files are enabled.
- `--maxconstituents`, `--minamplitude`, `--force` — Compatibility switches. The Rust fitter retains the requested constituent set. Select the input definitions explicitly.

The SQL file contains a temporary constants table with name, amplitude and phase and statements for a Harmbase2 database. Generating it executes no database commands. The fitting script in `cascais/script.py` extracts the constants, uses the station metadata and renders the master constituent order with zero placeholders where needed. `build_tide_db.exe` accepts that harmonic-text representation. Passing the SQL script directly to the TCD builder would use the wrong file grammar.

### 10.4 Resolution is a property of the sampling times

Godin(1972) and section 3.3 of Parker(2007) motivate the synodic or Rayleigh separation test by the time required for two lines to move through a full relative cycle. To see the limitation of that test, consider the two complex unit-amplitude regressors $\exp(\mathrm i\omega_1t)$ and $\exp(\mathrm i\omega_2t)$. Normalise the inner product over an uninterrupted interval of duration $T$ centred on $t_c$. With $\Delta\omega=\omega_2-\omega_1$,

$$\rho_{12}=\frac1T\int_{t_c-T/2}^{t_c+T/2}e^{\mathrm i\Delta\omega t}\thinspace{}dt =e^{\mathrm i\Delta\omega t_c}\mathrm{sinc}\left(\frac{\Delta\omega T}{2}\right).$$

The first zero occurs at $T_R=2\pi/|\Delta\omega|$. The two-column normalised Gram matrix has diagonal entries 1 and off-diagonal entries $\rho_{12}$ and its conjugate. Its eigenvalues are $1\pm|\rho_{12}|$. The corresponding two-column design has condition number $\sqrt{(1+|\rho_{12}|)/(1-|\rho_{12}|)}$. Almost coincident lines can therefore produce nearly interchangeable fits even when the predicted sum looks smooth.

| Pair | $T_R$ (days) | Coherence at 30 days | At 90 days | At 365 days |
|---|---:|---:|---:|---:|
| M2 and S2 | 14.765 | 0.01562 | 0.01541 | 0.00992 |
| M2 and N2 | 27.555 | 0.08046 | 0.07234 | 0.01680 |
| K1 and P1 | 182.621 | 0.95620 | 0.64573 | 0.00066 |
| K2 and S2 | 182.621 | 0.95620 | 0.64573 | 0.00066 |

The table uses the magnitude of the continuous-window inner product, with fixed catalogue speeds. For a 30-day `K1`–`P1` fit the idealised two-column condition number is about 6.68. A real cosine–sine design also contains sum-frequency terms, an intercept, annual rotations and other columns. The condition number of the complete system must be studied separately. Full numerical rank is compatible with large correlated errors in individual constants.

For arbitrary observations with nonnegative weights $w_i$ and positive total weight, define the normalised spectral window

$$W(\nu)=\frac{\sum_i w_i e^{\mathrm i\nu(t_i-t_c)}}{\sum_i w_i}.$$

With fixed complex exponentials the magnitude of the pairwise coherence is $|W(\omega_2-\omega_1)|$. A periodic missing-data pattern can give a large sidelobe even for widely separated lines. Longer elapsed coverage may coexist with a poorer window. The operational fitter uses equal observation weights. The weighted expression is a diagnostic generalisation. Repeated time tags increase the relative weight of that instant without creating a new independent phase. Foreman, Cherniawsky and Ballantyne(2009) and Codiga(2011) discuss the analysis of uneven records and the role of astronomical corrections.

### 10.5 The mean, detrending and omitted constituents

The first column of $X$ is constant. Consequently the ordinary least-squares normal equation for the intercept gives

$$\widehat Z_0=\bar y-\sum_j\left(\widehat C_j\overline{f_j\cos\phi_j} +\widehat S_j\overline{f_j\sin\phi_j}\right).$$

The harmonic columns need not have zero sample means. A record starting near high water, or missing more low waters than high waters, illustrates the mechanism. In the Portuguese processing sequence, consider three distinct quantities.

1. The source conversion removes a linear slope about the mean timestamp. This step preserves the sample mean. For Cascais the script also recentres the series on 2.3000 m above ZH.
2. The fit solves a free intercept along with all requested sine and cosine coefficients. Its residual RMS describes that fitted system.
3. The export can assign a station-specific reference level. For prediction, the additive value comes from the station entry in `portugal/constants.txt` as packed into the TCD. For example, the Leixões analysis input has arithmetic mean 2.23134 m while the exported reference level is 2.2200 m. For Cascais the detrended mean and the exported level agree by design.

The Cascais preprocessing and fit report (`cascais/cascais.report.txt`) gives the values at each step. The trend is the slope fitted to the available pressure-corrected samples over this interval.

| Cascais quantity | Value |
| --- | ---: |
| Mean of the pressure-corrected input | 2.264891 m ZH |
| Linear trend removed | +2.268861 mm/year |
| Mean after detrending and recentring | 2.300000 m ZH |
| Intercept estimated freely by Harmgen | 2.301349 m ZH |
| Fixed additive level for predictions | 2.300000 m ZH |

Replacing a fitted intercept by $Z_{\mathrm{out}}$ leaves all oscillatory coefficients fixed. If the original residual has zero mean and all other conventions are unchanged, the mean squared residual increases by $(Z_{\mathrm{out}}-\widehat Z_0)^2$. The new residual mean for observed minus predicted height is $\widehat Z_0-Z_{\mathrm{out}}$. This calculation isolates the effect of the override. Changes to packed precision, constituents and year blending can add further differences.

The distinction also matters for trends. Let $d$ contain centred observation times and define $P_d=d(d^\mathsf T d)^{-1}d^\mathsf T$ when $d$ has nonzero norm. The mean-preserving detrend is $(I-P_d)\mathbf y$. A simultaneous least-squares fit of a trend and the harmonic design $X$ would minimise

$$\left\Vert (I-P_d)\mathbf y-(I-P_d)X\beta\right\Vert_2^2.$$

Detrending the observations alone and fitting the original $X$ can give different coefficients whenever $d^\mathsf T X$ is nonzero. Annual and long-period components are particularly sensitive on short or irregular records. The displayed equation describes a diagnostic alternative. The Portuguese workflow fits its already detrended input, and `harmgen.exe` has no independent trend column in the stated design.

To examine omissions, let the true sampled signal be $X\beta+Z\gamma+\epsilon$, with $Z$ containing lines excluded from the fit. Under full column rank of $X$ and zero-mean noise,

$$\mathrm{E}[\widehat\beta]-\beta=(X^\mathsf T X)^{-1}X^\mathsf T Z\gamma.$$

This identity explains why a reduced fit generally changes even the retained constants. Section 3.8 deliberately *deletes* existing terms without re-estimation, whereas the reduced analysis in Chapter 16 fits a smaller basis anew. These answer different questions. Prescribed inference in Section 3.6 is a third operation because it supplies missing constants using anchor relationships.

### 10.6 Coefficient, phase and prediction uncertainty

Pawlowicz, Beardsley and Lentz(2002) and Codiga(2011) address uncertainty estimates in harmonic analysis. For a fixed, full-rank design and independent equal-variance errors of variance $s^2$, the coefficient covariance is $s^2(X^\mathsf T X)^{-1}$. With residual vector $\mathbf e$, an estimate under this model is $s^2=\mathbf e^\mathsf T\mathbf e/(N-p)$, where $p$ is the number of estimated parameters and $N>p$. The divisor differs from the $N$ used by the fitter for the descriptive RMS. For correlated or unequal-variance errors with covariance $\Sigma$, the ordinary least-squares covariance becomes

$$V_\beta=(X^\mathsf T X)^{-1}X^\mathsf T\Sigma X(X^\mathsf T X)^{-1}.$$

The algebra indicates the quantity to estimate. Serially correlated surge, seasonal residuals and instrument drift make an independent-error assumption questionable. For example, thousands of samples inside one storm do not constitute thousands of independent realisations of storm forcing. A residual-spectrum estimate or a block resampling design must respect the dependence structure and sampling window. The numerical rank check alone supplies no such uncertainty model.

For one line, let $V_{CS}$ be the covariance of its cosine and sine coefficients. The local transformation to amplitude and phase in radians has Jacobian

$$J=\begin{pmatrix} C/A & S/A \cr -S/A^2 & C/A^2 \end{pmatrix}, \qquad V_{A,g^{\ast}}\simeq J V_{CS}J^\mathsf T.$$

The second row becomes singular as $A$ approaches zero. For weak constituents an uncertainty region in the $(C,S)$ plane can include the origin, where phase has no definition. In that case a symmetric interval around one wrapped phase can be misleading. A reported phase to two decimal places describes storage precision.

For a fixed reference model with prediction row $\mathbf x_{\ast}^\mathsf T$ in the same basis as the fitted coefficients, coefficient uncertainty contributes $\mathbf x_{\ast}^\mathsf T V_\beta\mathbf x_{\ast}$ to the prediction variance. The off-diagonal terms matter for poorly separated lines. For a fixed exported datum remove the fitted-intercept contribution and model any datum uncertainty separately. With an annual blend use the correspondingly blended prediction row. This calculation addresses uncertainty in the estimated harmonic signal. Predicting an actual observation also requires the variability of the unresolved processes and any dependence on the estimated signal. Neither the Rust fitter nor the browser supplies these confidence intervals.

### 10.7 Why small residuals can coexist with poor timing

For fixed $t$, a first-order perturbation of a single term $Af\cos\theta$ with $\theta=\omega\tau+E^{\ast}-g^{\ast}$ gives

$$\delta h_j\simeq f\cos\theta\thinspace{}\delta A+A\cos\theta\thinspace{}\delta f -Af\sin\theta\thinspace{}(\tau\thinspace{}\delta\omega+\delta E^{\ast}-\delta g^{\ast}+\omega\thinspace{}\delta\tau).$$

A phase error has little first-order effect on height near that component's crest, and a large effect near mid-tide. At a simple turn of the complete smooth tide, $h'(t_{\ast})=0$ and $h''(t_{\ast})\ne0$. At a regular threshold crossing, $h(t_c)=c$ and $h'(t_c)\ne0$. Linearising their respective defining equations gives

$$\delta t_{\ast}\simeq-\frac{\delta h'(t_{\ast})}{h''(t_{\ast})},\qquad \delta t_c\simeq\frac{\delta c-\delta h(t_c)}{h'(t_c)}.$$

The distinct denominators identify different vulnerable events. A weakly curved double high is difficult to time. A threshold close to a maximum can change from two crossings to none under a very small level perturbation. At the 03:01:06 UTC falling crossing in Cascais (Section 7.8), the model slope is about $-0.555\thinspace{}\mathrm{m}\thinspace{}\mathrm{h}^{-1}$. Raising only the threshold by 0.01 m would advance that crossing by approximately 65 s in a first-order calculation. Applying the same constant shift to both the level and the threshold leaves the crossing unchanged.

For equally spaced samples with spacing $\Delta t$, the nearest grid point to an interior crest is at most $\Delta t/2$ away. If the magnitude of curvature on that interval is bounded by $K$, the crest loss is at most $K\Delta t^2/8$. For an unmodulated Cascais `M2` alone the exact worst loss is $A[1-\cos(\omega\Delta t/2)]$, about 31.47 mm on an hourly grid and 0.88 mm on a ten-minute grid. The full tide has different curvature. This illustrates the reason for locating turns by derivative brackets independently of the output sample interval.

## Chapter 11. `restore_tide_db.exe` — export of model tables and station records

`restore_tide_db.rs` decodes a version 1 or 2 TCD and exports its astronomical arrays and reference records to text. Subordinate records, when present, go to a companion XML file. Depner(2003) describes the early binary format. PFM Software and Flater(2015) document the later libtcd interface and the distinction between record types. The local decoder uses the revision and the widths declared by the actual file.

For this example, place a copy of `portugal.tcd` in the current working directory. Retain the two exported files for Chapter 13.

```bat
restore_tide_db.exe portugal.tcd unpacked
```

The two operands are an input path and an **output stem**. The resulting paths end in `unpacked.txt` and `unpacked.xml`. An input without the extension is retried with `.tcd` if necessary. With just one operand the program treats it as an output stem and looks for `harmonics.tcd` **beside the executable**. This differs from the directory search of the prediction programs. Use explicit input paths to avoid ambiguity. Output suffixes are appended literally. A stem ending in `.txt` would produce `.txt.txt`. Existing output can be overwritten. If the source has no subordinates, an existing XML file of that stem is removed. Use an unused stem.

### 11.1 Binary representation and validation

The header provides a revision, header length, record count, year interval, constituent count, table dimensions, scaling factors and field widths. A checksum protects the ASCII header. The reader checks CRC-32 and accepts the legacy additive checksum for applicable version 1 data. This does not certify the physical correctness or integrity of every station value. Indexed lookup tables supply units, directions, restrictions, legal notices, datums, countries and time-zone names. Packed arrays follow the lookup area. For an unsigned code $u$ with a stored integer offset $o$ and scale $s$, the decoded value is $(u+o)/s$. For signed fields of width $b$ the signed integer is $u$ if $u<2^{b-1}$ and $u-2^b$ otherwise, before scaling.

The following widths and scales describe the Portuguese edition. A decoder should read the header for other editions. Field resolution quantifies storage granularity alone.

| Field | Bits | Scale | Increment |
|---|---:|---:|---|
| Constituent speed | 31 | 10,000,000 | 0.0000001°/h |
| Annual equilibrium argument | 16 | 100 | 0.01° |
| Annual node factor | 15 | 10,000 | 0.0001 |
| Local amplitude | 19 | 10,000 | 0.0001 m |
| Local phase lag | 16 | 100 | 0.01° |
| Latitude and longitude | 25 and 26 | 100,000 | 0.00001° |
| Reference datum offset | 28 | 10,000 | 0.0001 m |
| Subordinate level addition | 17 | 1,000 | 0.001 m |
| Subordinate multiplier | 16 | 1,000 | 0.001 |
| Time correction | 13 | signed HHMM | 1 min |
| Station reference | 18 | record index | 1 record |
| Constituent identifier | 8 | table index | 1 slot |

A type 1 station stores the mean offset and datum, harmonic meridian, dates, confidence and a sparse sequence of constituent indices, amplitudes and epochs. Type 2 refers to a parent by record index and stores maximum/minimum corrections, directions and optional flood/ebb times. A direction value of 361 denotes an unspecified direction in this representation. The absent slack time sentinel is 2560. Do not interpret that sentinel as a signed duration.

### 11.2 Inspection of the exported files

The reference export begins with the number and order of constituents, their speeds, first year, argument block and node-factor block. Structured comments beginning at `# BEGIN HOT COMMENTS` carry fields such as country, restrictions, position, datum and confidence. The following lines hold station name, meridian and zone, numeric offset and units, then one amplitude–epoch row **per catalogue slot**. `x 0 0` occupies an empty slot. Deleting these placeholders changes the positional association of all subsequent terms.

The XML root encloses `subordinatestation` records with explicit reference names. Equal compatible corrections can be represented as `simpleoffsets`. Other records contain `offsets` with `max` and `min` groups and optional slack corrections. A typical maximum group from the Portuguese data expresses a 15-minute delay and a 10 mm reduction.

```xml
<max>
  <timeadd value="+00:15"/>
  <leveladd value="-0.010" units="meters"/>
  <levelmultiply value="1.000"/>
</max>
```

The export uses Latin-1 encoding and Windows line endings on Windows. The reference export writes coordinates to five decimal places, datum and amplitudes to four, and phases to two. The XML representation retains five decimal places for coordinates and three for level corrections. Cascais has coordinates $(38.69319,-9.41531)$ at TCD precision.

## Chapter 12. `rewrite_tide_db.exe` — direct database migration

`rewrite_tide_db.rs` reads an existing TCD and writes a version 2 database using the numerical and metadata conventions of a legacy text round trip. It works in memory without the intermediate text files of Chapter 11. The one-operand default again resolves `harmonics.tcd` beside the executable. Prefer explicit input and output operands.

```bat
rewrite_tide_db.exe portugal.tcd reencoded.tcd
restore_tide_db.exe reencoded.tcd rewritten
```

The output receives a `.tcd` suffix if needed. The program rejects an identical canonical input and output path. A new destination receives the source's constituent names, annual extent and quantised astronomy. An existing version 2 destination can receive appended records if its ordered constituent list, year span, rounded speeds, arguments and nodal factors agree. A version 1 destination is read-only. Repeated execution against a populated destination can duplicate stations. Use a fresh name for an isolated migration.

The migration first inserts the reference records and retains an old-to-new index map. It then remaps each subordinate to its new parent and inherits the parent's level units. A missing parent triggers a diagnostic and omission of the affected child. The conversion rounds speeds, phases, factors, coordinates and level corrections to their text representation. It remaps lookup values, clears extra fields, and can incorporate a legal notice into a station name. Preserve the original source and restrictions independently.

Reference names exceeding 88 characters after transformation are rejected. The subordinate migration skips a transformed name when 26 plus its XML-form character count reaches 90. Therefore compare source and destination by station name, type, count, parent, units and restrictions, even after a successful exit. The Portuguese example wrote 81 records. A successful record count cannot demonstrate byte identity. This utility expects compatible astronomy when appending. The separate merge workflow in Chapter 4 resolves different constituent dictionaries.

## Chapter 13. `build_tide_db.exe` — assembly from text, XML and NAVO data

`build_tide_db.rs` combines master harmonic text, additional station blocks, subordinate XML and supported NAVO inputs into a TCD. Its first operand is the destination. The first input defines the astronomical basis for a new file, and subordinate references must already exist when their XML records are read.

```text
build_tide_db output.tcd master.txt [child.txt ...]
              [offsets.xml ...] [input.nvo ...]
```

```bat
build_tide_db.exe rebuilt.tcd unpacked.txt unpacked.xml
restore_tide_db.exe rebuilt.tcd again
statistics.exe --database rebuilt.tcd -l "Cascais" -um
```

### 13.1 Reading the inputs

1. **Target and master.** A missing suffix is supplied. The builder checks for a destination also named as an input. An existing version 2 database supplies its own tables for additional records. A version 1 output is rejected. XML cannot supply the initial astronomical basis. Use a fresh destination when the intention is a complete rebuild. The record structure follows the database model documented by PFM Software and Flater(2015).
2. **Astronomy.** The text reader accepts UTF-8 and has a legacy byte fallback. It checks the number of terms, finite speeds, matching names and year counts in the two annual blocks, and their terminators. The master parser accepts 1–255 constituents and 1–10,000 annual rows. These storage limits are independent of the smaller year range accepted by `congen.exe`. A node factor must be positive.
3. **Reference stations.** The structured comments configure metadata. The parser reads the station name, signed meridian, civil zone, $Z_0$ and units, then three tokens per constituent. In station rows the first token is a label, while the **position** selects the slot. Finite negative amplitudes become positive by adding 180° to the epoch. Epochs are reduced modulo 360°. An unrecognised level unit can cause a record to be skipped with a diagnostic.
4. **Subordinates.** The XML reader recognises the line-oriented TCD interchange structure. Keep the explicit attribute and group layout produced by the exporter. Use exact parent names and supply the parent before its dependents. An explicit unresolved reference is reported and the child skipped. Time adjustments use signed hours and minutes, level adjustments carry units and multipliers are dimensionless. The parser also recognises directions, `floodbegins` and `ebbbegins` where present. Validate these timestamp fields against the exported schema before importing current data.
5. **NAVO.** A first file with the `.nvo` suffix selects the embedded NAVO basis. The reader converts signed degree-minute coordinates, checks the minute fields, reads a datum offset, year and term count and maps named amplitude–phase triples. Unknown terms produce a diagnostic. The NAVO path sets metres, `GMT0` and Mean Lower Low Water in the station metadata. Verify that the incoming file actually uses those conventions.
6. **Encoding.** The writer builds the lookup tables, checks representability and reference types, scales and packs the annual arrays and sparse station records, and emits the header with checksum. Inspect diagnostic output as well as the final written count. A successful write can coexist with skipped records.

### 13.2 Portuguese production workflow

The Portuguese builder reads `portugal/constants.txt`, `portugal/congen_input.txt` and `portugal/offsets.xml`. It assembles 22 reference stations and 59 subordinate stations for 1700–2100. Albufeira, Nazare and Sagres are reference stations.

#### Rebuilding the databases

The archive contains the fitted constants and compiled databases, so you can run predictions immediately. To rebuild, run each script from the folder indicated.

1. **Fit Cascais.** In `cascais/`, run `python script.py` on Windows or `python3 script.py` on Linux. The script detrends `harmgen_levels.txt`, centres the record and fits the station. Review `cascais.report.txt` and `cascais.output`.
2. **Update the station record if the fit changed.** In `portugal/constants.txt`, replace only the Cascais station block with the corresponding station record from `cascais/cascais.output`. Preserve the catalogue order, all 175 constituent slots and the other 21 station records. The fitting script writes its own output files and leaves the national catalogue unchanged.
3. **Build Portugal.** In `portugal/`, run `python script.py` on Windows. This builder calls the bundled `congen.exe`, `build_tide_db.exe` and `restore_tide_db.exe`. It checks station records and parent links before publishing `portugal.tcd`, `portugal.txt` and `portugal.xml`.
4. **Merge the databases.** After a Portuguese rebuild, copy the verified `portugal/portugal.tcd` to `harmonics/portugal.tcd`. In `harmonics/`, run `python script.py` on Windows or `python3 script.py` on Linux. The merger reads its local `portugal.tcd` and `world.tcd`, validates the result and writes `harmonics.tcd` and its text and XML exports. From the same folder, `run.bat` can refresh the exports of all three databases on Windows.

To update the Portuguese PDF after a national rebuild, copy `portugal/portugal.tcd` to `tables/portugal.tcd` and follow Section 6.3. The two tide calculators in `kelvin/` embed their own coefficients and statistics. A browser update also requires recalculating the Cascais and Ericeira statistics and the Kelvin crank settings.

### 13.3 Round-trip experiment

Decoding the Portuguese edition after a text and XML round trip or binary migration yields the same 22 reference and 59 subordinate records. The checks include coordinates, station identities, harmonic constants, datum elevations, parent names, signed delays, effective multipliers and height additions. Creation dates in database headers can differ.

## Chapter 14. Offline Portuguese tide calculators and Kelvin machine viewer

Use `tide_portugal.html` for Portuguese tide predictions, `tide_kelvin.html` to view a station prediction alongside the mechanical pen trace, and `tide_machine.html` to inspect the FreeCAD assembly. All three open locally in a modern browser with JavaScript enabled and work offline. The two calculators embed the same 81 station records, astronomical tables and time-zone rules.

### 14.1 Use and interpretation

1. Open either tide calculator and search for a place or region. The calculator opens at Cascais in station local time, with heights in metres above ZH. The region filters distinguish mainland Portugal, Madeira and the Azores. Search normalises accents and case.
2. Select **Start date** to open the calendar. Choose a day and a duration of 1, 3, 7 or 14 days, 1, 3 or 6 months, or a year. The default begins today in the selected clock and ends immediately before the corresponding date one calendar month later. If the target month lacks that day, its last day is the exclusive endpoint. A custom selection includes both displayed dates and allows up to 366 days.
3. Select a daily row to examine the water-level curve, turning points and daily range. The daily range is the highest event minus the lowest event assigned to that day. It need not be the difference between adjacent high and low waters. Pointer, touch and keyboard inspection allow intermediate predicted levels to be read. The current level is calculated from the model. The `+1d` notation identifies the next day.
4. The default **Local / DST** setting applies the station’s daylight saving rules automatically. Select **UTC** for Universal Time. The chart shows the UTC offset for the day. The clock setting determines which events fall on each date. Choose metres or feet for heights. Letters `a` and `b` identify repeated clock times. For a check, select 1 January 2026 in UTC. The first high at Cascais rounds to 00:10. Switch to Ericeira to see the corrected high at 00:11.
5. Open the station statistics to inspect the long-period reference levels and ranges. Export the event table as CSV for further analysis. The file includes station, region, type, reference, date, time, zone, UTC offset, event type, three-decimal height, unit and datum. Fields are quoted, double quotes escaped, and the UTF-8 file starts with a byte-order mark.

### 14.2 Implementation and numerical consistency

The embedded `DATA` object contains 175 catalogue names and speeds, 501 years, 81 stations and the three zone histories `Europe/Lisbon`, `Atlantic/Madeira` and `Atlantic/Azores`. A main station stores its coordinates, geographical zone, fixed harmonic meridian in seconds east of Greenwich, restrictions, $Z_0$ and sparse triples of zero-based constituent index, amplitude and phase. A child stores a reference index and two triples of seconds, multiplier and addition. The `eq` and `nf` strings contain Base64-encoded little-endian unsigned 16-bit integers. For constituent index $i$ and UTC year $y$,

$$k=501i+(y-1700),\qquad E_{iy}=\mathrm{EQ}[k]/100,\qquad f_{iy}=\mathrm{NF}[k]/10000.$$

The model caches annual arrays, evaluates the sum, blends the year boundary and solves extrema with the adaptive bracket of Chapter 3. Away from the blend it uses tighter derivative bounds. For unequal corrections it searches two extra days on either side to bracket the requested curve. A day trace samples the interpolated prediction at four-minute spacing. The table events come from the separate root search. Near the outermost available years a curve can lack a neighbouring event or a necessary UTC value.

The reference levels in both calculators use the `statistics.rs` method for 2020–2038 in station time. For Cascais and its subordinate station Ericeira, the calculation uses the same full-precision fit and annual tables as the browser. Changing the displayed month leaves the statistics fixed. The compact scale includes HAT, MHWS, MHW, MSL, MLW, MLWS and LAT. Detailed statistics also include daily inequality and neap levels.

To check the two calculators, compare their embedded station arrays and use the same UTC times in both. The arrays agree, including all 145 Cascais amplitude–lag pairs. The following values use the unrounded predictions.

| UTC instant | Cascais (m ZH) | Ericeira (m ZH) | Check |
| --- | ---: | ---: | --- |
| 1 Jan 2026, 03:00:00 | 2.509654 | 2.640628 | Time mapping between successive turns |
| 13 Feb 2032, 03:44:49 | 4.153480 | — | Cascais HAT |
| 13 Feb 2032, 03:45:49 | — | 4.361154 | Ericeira HAT, delayed by 60 s |
| 3 Mar 2037, 09:30:50 | 0.474364 | 0.498082 | Both stations reach LAT together |

The 60-second high-water delay and 1.05 height multiplier at Ericeira are unchanged. Chapter 3 explains why multiplying the simultaneous Cascais level by 1.05 can give a different answer between turns.

### 14.3 Kelvin’s tide predictor and the Cascais demonstration

The reconstruction follows the ten-register predictor preserved at the Science Museum in London. Its Cascais setting demonstrates how ten oscillations add to a tide. Each eccentric crank drives a pulley carriage in vertical guides. A single cord passes alternately over and under the ten pulleys, with eleven vertical spans and ten semicircular wraps. Moving a pulley 1 mm changes its two adjacent spans by 2 mm in total. The pen takes up the change in cord length, with 30 mm of pen travel representing one metre of tide height.

#### Inspecting the drive and recorder

Open `kelvin_drive.FCStd` in FreeCAD. Under **Operating settings**, the saved **Mode** is **Cascais demonstration**. Select **Handwheel** and edit **Drive Degrees** on the **Data** tab. An input of 160° advances the prediction three hours. At zero, **Frame, clock and tide height** shows the epoch and a height of 2.319610 m above ZH. The same document contains the **Twelve-hour tide cycle** Assembly study. The IFC model (`kelvin_drive.ifc`) provides a static view of the machine.

Open `tide_machine.html` to inspect individual components. Drag to orbit, Shift-drag to pan and scroll to zoom. Select a component and choose **Isolate** to see it on its own. Switch between **Solid**, **Mesh** and **Solid + mesh** to inspect its surfaces.

In `tide_kelvin.html`, select **Enlarge machine**, then **Recessed bevel wheels** to inspect the gearing. Follow a crank through one turn and watch the pulley move vertically while the pen records the sum. The machine photograph (`kelvin_tide_machine.jpg`) and film (`video.mp4`) give two further views. The illustrated study (`README.md`) describes the historical instrument and an earlier experiment using a 131-constituent Cascais reference.

#### Comparing the two Cascais predictions

In `tide_kelvin.html`, choose **Cascais**, **UTC** and **1 January 2027**. Read the station curve and the machine pen at the same instant. One handwheel revolution represents 6 hours 45 minutes of predicted time. The table gives both heights to six decimal places, in metres above ZH. Selecting another station changes the main curve. The mechanical pen continues to trace Cascais.

| UTC on 1 January 2027 | Handwheel travel | Cascais station, 145 terms (m ZH) | Ten-crank pen (m ZH) |
| --- | ---: | ---: | ---: |
| 00:00 | 0 turns | 2.310609 | 2.319610 |
| 06:45 | 1 turn | 2.517406 | 2.563602 |

The following crank radii and angles are the settings in the archived FreeCAD model and `tide_kelvin.html` at 00:00 UTC on 1 January 2027. The angle locates each eccentric pin in the mechanism. Section 15.5 gives the corresponding Greenwich phase lags used by the station predictor.

| Pulley from the fixed end | Cascais crank | Radius (mm) | Installed angle (°) |
| ---: | --- | ---: | ---: |
| 1 | K1 | 1.14520 | 219.24380 |
| 2 | SA | 0.62400 | 38.29047 |
| 3 | N2 | 3.08223 | 155.87869 |
| 4 | M2 | 14.39881 | 257.88252 |
| 5 | O1 | 1.03126 | 344.18718 |
| 6 | S2 | 5.16000 | 91.17000 |
| 7 | MU2 | 0.54915 | 229.26611 |
| 8 | K2 | 1.82557 | 238.02092 |
| 9 | 2N2 | 0.44864 | 232.09489 |
| 10 | NU2 | 0.57974 | 344.03493 |

Across **105,120 five-minute samples** from 1 January 2027 at 00:00 through 31 December at 23:55 UTC, the ten-crank pen differed from the 145-term Cascais station curve by **76.89 mm RMS** in tide height. The largest sampled difference was **247.52 mm**, with the pen higher on 31 December at 20:45 UTC. This compares two predictions. Assessing either against the sea requires independent gauge observations.

## Chapter 15. Portuguese reference constants and subordinate corrections

### 15.1 Selection, provenance and precision

The national catalogue reported by Tide Levels Calculator contains 55 mainland stations, 7 in Madeira and 19 in the Azores. There are 16 mainland references, one in Madeira and five in the Azores. Station labels are preserved exactly as stored so that they can be used in commands, including the spellings `Leixoes`, `Nazare` and `Faro-Olhao`. The identifiers R01–R22 and S01–S59 are cross-references within this paper. Use names for command-line selection.

The 22 station fits summarised in Section 15.3 used **5,562,127 time–height pairs**. For Cascais, both browser calculators use the 145 fitted amplitude–lag pairs in `cascais/cascais.output`. At the other 21 reference stations the coefficients match the fits at TCD precision.

The browser catalogue contains **2,015 active pairs**. A total of **343 pairs** across 29 distinct constituents have nominal amplitudes strictly greater than 0.01 m. The tables omit 1,672 smaller or equal pairs, including L2 at Ponta Delgada exactly at the boundary (0.0100 m). Selection uses the embedded amplitudes before nodal modulation or display rounding. The rebuilt national TCD contains 2,000 active pairs because 15 Cascais amplitudes round to zero. No inferred terms enter these counts.

### 15.2 Reference station register

Coordinates are decimal degrees from the binary edition, positive north and east. $Z_0$ is in metres above the station's ZH. **Active** counts positive amplitudes embedded in the two tide calculators. **Listed** counts those above the threshold. The last column of the second table gives a conservative upper bound in millimetres on the height contribution omitted by using the listed subset with its original coefficients. The bound covers 1700–2200 and is rounded upwards to 0.1 mm.

$$B_{\mathrm{omit}}=1000\max_y\sum_{0 < A_j\le0.01\thinspace{}\mathrm m} A_j |f_{jy}|.$$

The bound follows from $|\cos\theta|\le1$ and remains valid under the convex year blend for a reference station. It is not an observational uncertainty estimate. At Cascais the retained terms account for approximately 99.9624% of the sum of squared amplitudes. The conservative bound on the omitted height at Cascais is 142.5 mm. Coherent addition and the effect of small, fast terms on the derivative make a hard cutoff inappropriate for reproducing exact turning times.

| ID | Station name in TCD | Lat (°) | Lon (°) | $Z_0$ (m) |
| --- | --- | ---: | ---: | ---: |
| R01 | Leixoes, Portugal | 41.18667 | -8.70450 | 2.2200 |
| R02 | Cascais, Portugal | 38.69319 | -9.41531 | 2.3000 |
| R03 | Setubal, Portugal | 38.49483 | -8.90283 | 2.2200 |
| R04 | Sines, Portugal | 37.95230 | -8.88820 | 2.2200 |
| R05 | Viana do Castelo, Portugal | 41.68500 | -8.83967 | 2.2200 |
| R06 | Aveiro, Portugal | 40.64333 | -8.74950 | 2.2200 |
| R07 | Figueira da Foz, Portugal | 40.14833 | -8.85617 | 2.2200 |
| R08 | Peniche, Portugal | 39.34983 | -9.37467 | 2.2200 |
| R09 | Lisboa, Portugal | 38.71033 | -9.12550 | 2.4200 |
| R10 | Sesimbra, Portugal | 38.43950 | -9.11150 | 2.2200 |
| R11 | Lagos, Portugal | 37.09883 | -8.66833 | 2.2200 |
| R12 | Faro-Olhao, Portugal | 36.97817 | -7.86617 | 2.2200 |
| R13 | Vila Real de Santo Antonio, Portugal | 37.19450 | -7.41150 | 2.2200 |
| R14 | Funchal, Madeira | 32.64400 | -16.91300 | 1.5760 |
| R15 | Angra do Heroismo, Terceira, Azores | 38.64983 | -27.22233 | 1.0873 |
| R16 | Ponta Delgada, Sao Miguel, Azores | 37.73560 | -25.67140 | 1.0719 |
| R17 | Horta, Faial, Azores | 38.53317 | -28.62067 | 1.0763 |
| R18 | Santa Cruz, Flores, Azores | 39.45467 | -31.12417 | 1.0387 |
| R19 | Vila do Porto, Santa Maria, Azores | 36.94167 | -25.15000 | 1.1000 |
| R20 | Albufeira, Algarve, Portugal | 37.08333 | -8.25167 | 2.2200 |
| R21 | Nazare, Portugal | 39.58600 | -9.07400 | 2.2200 |
| R22 | Sagres, Algarve, Portugal | 37.00333 | -8.93833 | 2.2200 |

| ID | Active | Listed | Bound (mm) |
| --- | ---: | ---: | ---: |
| R01 | 135 | 18 | 192.0 |
| R02 | 145 | 16 | 142.5 |
| R03 | 25 | 16 | 32.7 |
| R04 | 121 | 16 | 134.0 |
| R05 | 139 | 18 | 217.1 |
| R06 | 27 | 15 | 28.8 |
| R07 | 23 | 14 | 27.2 |
| R08 | 133 | 21 | 202.9 |
| R09 | 28 | 20 | 25.4 |
| R10 | 112 | 18 | 64.9 |
| R11 | 142 | 16 | 186.6 |
| R12 | 24 | 16 | 21.3 |
| R13 | 27 | 15 | 28.7 |
| R14 | 145 | 16 | 160.8 |
| R15 | 126 | 12 | 130.9 |
| R16 | 126 | 13 | 104.3 |
| R17 | 131 | 12 | 141.0 |
| R18 | 125 | 11 | 121.7 |
| R19 | 92 | 13 | 46.3 |
| R20 | 25 | 14 | 37.1 |
| R21 | 136 | 18 | 201.6 |
| R22 | 28 | 15 | 44.5 |

### 15.3 Time-series evidence and fitted rank

The dates below delimit available input in UTC. Gaps can occur within each interval. The definition labels identify the one-, five- and nine-year candidate sets used in the analysis. They describe the constituent set and do not limit the length of the record. The Cascais example uses `cascais/congen_9yrs.txt` and the full observation interval in `cascais/cascais.report.txt`.

| ID | First UTC date | Last UTC date | Pairs |
| --- | --- | --- | ---: |
| R01 | 2012-09-22 | 2026-05-14 | 95,257 |
| R02 | 1959-01-01 | 2026-12-26 | 3,671,082 |
| R03 | 2019-01-01 | 2025-12-31 | 61,368 |
| R04 | 2014-09-20 | 2026-05-31 | 82,851 |
| R05 | 2012-08-01 | 2026-05-31 | 85,531 |
| R06 | 2019-01-01 | 2025-12-31 | 61,368 |
| R07 | 2019-01-01 | 2025-12-31 | 61,368 |
| R08 | 2014-09-20 | 2024-04-10 | 70,487 |
| R09 | 2019-01-01 | 2025-12-31 | 61,368 |
| R10 | 1970-01-01 | 1970-12-30 | 8,736 |
| R11 | 1986-01-01 | 2000-04-04 | 90,581 |
| R12 | 2019-01-01 | 2025-12-31 | 61,368 |
| R13 | 2019-01-01 | 2025-12-31 | 61,368 |
| R14 | 1976-10-06 | 2013-12-31 | 247,359 |
| R15 | 1957-07-04 | 1983-12-31 | 108,276 |
| R16 | 1978-05-19 | 2026-10-31 | 332,648 |
| R17 | 1984-01-01 | 1986-06-30 | 19,103 |
| R18 | 1976-07-09 | 2009-11-24 | 169,320 |
| R19 | 1970-01-01 | 1970-12-30 | 8,735 |
| R20 | 2019-01-01 | 2025-12-31 | 61,368 |
| R21 | 2014-09-20 | 2026-05-31 | 89,977 |
| R22 | 2019-01-01 | 2025-12-31 | 52,608 |

| ID | Definition | Fitted terms | Rank | RMS (mm) |
| --- | --- | ---: | ---: | ---: |
| R01 | 1yr | 140 | 281/281 | 176.93 |
| R02 | 9yrs | 145 | 291/291 | 63.29 |
| R03 | 1yr | 140 | 281/281 | 4.45 |
| R04 | 1yr | 140 | 281/281 | 70.64 |
| R05 | 9yrs | 145 | 291/291 | 189.85 |
| R06 | 1yr | 140 | 281/281 | 4.14 |
| R07 | 5yrs | 144 | 289/289 | 5.52 |
| R08 | 9yrs | 145 | 291/291 | 165.17 |
| R09 | 1yr | 140 | 281/281 | 5.79 |
| R10 | 1yr | 140 | 281/281 | 7.62 |
| R11 | 9yrs | 145 | 291/291 | 121.55 |
| R12 | 1yr | 140 | 281/281 | 7.27 |
| R13 | 5yrs | 144 | 289/289 | 4.27 |
| R14 | 9yrs | 145 | 291/291 | 69.67 |
| R15 | 9yrs | 145 | 291/291 | 80.92 |
| R16 | 9yrs | 145 | 291/291 | 76.42 |
| R17 | 1yr | 140 | 281/281 | 71.56 |
| R18 | 9yrs | 145 | 291/291 | 130.96 |
| R19 | 1yr | 140 | 281/281 | 3.36 |
| R20 | 5yrs | 144 | 289/289 | 5.97 |
| R21 | 9yrs | 145 | 291/291 | 160.50 |
| R22 | 5yrs | 144 | 289/289 | 5.44 |

These logs report full column rank at the solver's numerical tolerance for all 22 fits. The fitted count, the number stored in a given product and the number listed in Section 15.5 can differ. Cascais has 145 fitted terms, 145 in the browser, 130 in the rebuilt database and 16 above the listing threshold. Residual RMS is presented in millimetres to compare the fits with their own inputs. The inputs have differing origin, sampling, preprocessing and potential dependence on prior tide models. A small training residual cannot establish superiority of one station's forecasts over another's.

### 15.4 Predicted characteristic levels across Portugal

The values below reproduce the browser's 2020–2038 reference statistics in station time. Heights are metres above the **respective** ZH, rounded to 0.001 m. The ranking of astronomical ranges can be compared directly. To compare absolute water elevations between ports, first reconcile the local vertical references.

| ID | Port | HAT | MHW | MSL | MLW | LAT |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| R01 | Leixoes | 4.174 | 3.309 | 2.220 | 1.135 | 0.317 |
| R02 | Cascais | 4.153 | 3.342 | 2.300 | 1.267 | 0.474 |
| R03 | Setubal | 4.107 | 3.294 | 2.220 | 1.145 | 0.380 |
| R04 | Sines | 4.129 | 3.265 | 2.220 | 1.190 | 0.372 |
| R05 | Viana do Castelo | 4.190 | 3.304 | 2.220 | 1.145 | 0.320 |
| R06 | Aveiro | 3.988 | 3.234 | 2.220 | 1.195 | 0.483 |
| R07 | Figueira da Foz | 4.135 | 3.311 | 2.220 | 1.138 | 0.340 |
| R08 | Peniche | 4.169 | 3.296 | 2.220 | 1.155 | 0.337 |
| R09 | Lisboa | 4.534 | 3.642 | 2.420 | 1.206 | 0.388 |
| R10 | Sesimbra | 4.070 | 3.255 | 2.220 | 1.197 | 0.467 |
| R11 | Lagos | 4.154 | 3.292 | 2.220 | 1.165 | 0.288 |
| R12 | Faro-Olhao | 4.089 | 3.255 | 2.220 | 1.168 | 0.374 |
| R13 | Vila Real de Santo Antonio | 4.029 | 3.264 | 2.220 | 1.216 | 0.510 |
| R14 | Funchal | 2.985 | 2.334 | 1.576 | 0.830 | 0.219 |
| R15 | Angra do Heroismo | 1.990 | 1.561 | 1.087 | 0.619 | 0.251 |
| R16 | Ponta Delgada | 2.055 | 1.585 | 1.072 | 0.566 | 0.140 |
| R17 | Horta | 1.931 | 1.516 | 1.076 | 0.646 | 0.275 |
| R18 | Santa Cruz | 1.806 | 1.446 | 1.039 | 0.637 | 0.328 |
| R19 | Vila do Porto | 2.041 | 1.613 | 1.100 | 0.588 | 0.201 |
| R20 | Albufeira | 4.150 | 3.283 | 2.220 | 1.174 | 0.356 |
| R21 | Nazare | 4.110 | 3.257 | 2.220 | 1.191 | 0.407 |
| R22 | Sagres | 4.148 | 3.284 | 2.220 | 1.172 | 0.356 |

| ID | Port | MHWS | MHWN | MLWN | MLWS |
| --- | --- | ---: | ---: | ---: | ---: |
| R01 | Leixoes | 3.691 | 2.888 | 1.564 | 0.752 |
| R02 | Cascais | 3.709 | 2.941 | 1.675 | 0.896 |
| R03 | Setubal | 3.654 | 2.897 | 1.554 | 0.782 |
| R04 | Sines | 3.642 | 2.852 | 1.602 | 0.819 |
| R05 | Viana do Castelo | 3.688 | 2.885 | 1.573 | 0.760 |
| R06 | Aveiro | 3.575 | 2.854 | 1.574 | 0.852 |
| R07 | Figueira da Foz | 3.692 | 2.888 | 1.559 | 0.758 |
| R08 | Peniche | 3.675 | 2.872 | 1.575 | 0.784 |
| R09 | Lisboa | 4.036 | 3.193 | 1.664 | 0.812 |
| R10 | Sesimbra | 3.630 | 2.835 | 1.599 | 0.836 |
| R11 | Lagos | 3.682 | 2.861 | 1.594 | 0.777 |
| R12 | Faro-Olhao | 3.614 | 2.861 | 1.590 | 0.795 |
| R13 | Vila Real de Santo Antonio | 3.609 | 2.878 | 1.589 | 0.885 |
| R14 | Funchal | 2.602 | 2.027 | 1.133 | 0.559 |
| R15 | Angra do Heroismo | 1.733 | 1.373 | 0.811 | 0.445 |
| R16 | Ponta Delgada | 1.774 | 1.379 | 0.768 | 0.381 |
| R17 | Horta | 1.683 | 1.336 | 0.824 | 0.487 |
| R18 | Santa Cruz | 1.591 | 1.290 | 0.800 | 0.490 |
| R19 | Vila do Porto | 1.804 | 1.397 | 0.806 | 0.398 |
| R20 | Albufeira | 3.661 | 2.866 | 1.596 | 0.798 |
| R21 | Nazare | 3.627 | 2.845 | 1.600 | 0.827 |
| R22 | Sagres | 3.663 | 2.865 | 1.596 | 0.793 |

### 15.5 Harmonic constants and Greenwich phase lags for amplitudes above 0.01 m

Each table is ordered by decreasing amplitude, with catalogue order breaking ties. The speed and period repeat for a given definition to permit a single station table to be used independently. Speeds are degrees per mean solar hour and periods are in hours. Amplitudes are unmodulated values in metres, and phase lags are in degrees. Compute the instantaneous phase with the year-specific $E_{jy}$ and the sign convention in Chapter 3. Long-period, shallow-water and compound terms are included when they meet the same criterion. The prediction equations require the annual arguments and nodal factors for each prediction year.

#### R01 · Leixoes, Portugal

$Z_0=2.2200$ m above ZH. The table includes 18 of 135 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.0361 | 75.41 | 28.9841042 | 12.42060 |
| S2 | 0.3577 | 104.48 | 30.0000000 | 12.00000 |
| N2 | 0.2253 | 57.00 | 28.4397295 | 12.65835 |
| K2 | 0.0960 | 99.48 | 30.0821373 | 11.96723 |
| K1 | 0.0681 | 61.49 | 15.0410686 | 23.93447 |
| O1 | 0.0638 | 319.30 | 13.9430356 | 25.81934 |
| NU2 | 0.0414 | 63.70 | 28.5125831 | 12.62600 |
| MU2 | 0.0388 | 32.79 | 27.9682084 | 12.87176 |
| SSA | 0.0388 | 71.80 | 0.0821373 | 4382.90521 |
| SA | 0.0362 | 237.28 | 0.0410686 | 8765.82109 |
| 2N2 | 0.0329 | 40.47 | 27.8953548 | 12.90537 |
| L2 | 0.0232 | 94.31 | 29.5284789 | 12.19162 |
| T2 | 0.0231 | 113.84 | 29.9589333 | 12.01645 |
| P1 | 0.0216 | 50.98 | 14.9589314 | 24.06589 |
| Q1 | 0.0197 | 267.89 | 13.3986609 | 26.86836 |
| MKS2 | 0.0128 | 298.36 | 29.0662415 | 12.38550 |
| MPS2 | 0.0108 | 338.13 | 28.9430356 | 12.43823 |
| MNS2 | 0.0106 | 5.73 | 27.4238337 | 13.12727 |

#### R02 · Cascais, Portugal

$Z_0=2.3000$ m above ZH. The table includes 16 of 145 active terms in both browser calculators. It shows extra digits for Cascais to help compare the fit with the rounded national TCD. Use the full Cascais export (`cascais/cascais.output`) for calculations.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.989191364 | 65.189243 | 28.9841042 | 12.42060 |
| S2 | 0.344583550 | 91.049281 | 30.0000000 | 12.00000 |
| N2 | 0.211780453 | 47.791154 | 28.4397295 | 12.65835 |
| K2 | 0.097656855 | 88.634799 | 30.0821373 | 11.96723 |
| K1 | 0.069858988 | 54.315321 | 15.0410686 | 23.93447 |
| O1 | 0.059824092 | 314.420072 | 13.9430356 | 25.81934 |
| SA | 0.041310114 | 240.771854 | 0.0410686 | 8765.82109 |
| NU2 | 0.039839209 | 52.772552 | 28.5125831 | 12.62600 |
| MU2 | 0.037737551 | 22.587995 | 27.9682084 | 12.87176 |
| 2N2 | 0.030734078 | 28.552886 | 27.8953548 | 12.90537 |
| L2 | 0.021993888 | 74.261739 | 29.5284789 | 12.19162 |
| P1 | 0.021780447 | 44.260374 | 14.9589314 | 24.06589 |
| SSA | 0.020314248 | 97.139310 | 0.0821373 | 4382.90521 |
| T2 | 0.019705990 | 85.289091 | 29.9589333 | 12.01645 |
| Q1 | 0.017634016 | 261.527809 | 13.3986609 | 26.86836 |
| M4 | 0.010365133 | 186.833131 | 57.9682084 | 6.21030 |

#### R03 · Setubal, Portugal

$Z_0=2.2200$ m above ZH. The table includes 16 of 25 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.0240 | 74.04 | 28.9841042 | 12.42060 |
| S2 | 0.3530 | 105.01 | 30.0000000 | 12.00000 |
| N2 | 0.2130 | 58.60 | 28.4397295 | 12.65835 |
| K2 | 0.1000 | 101.04 | 30.0821373 | 11.96723 |
| K1 | 0.0690 | 59.46 | 15.0410686 | 23.93447 |
| O1 | 0.0600 | 320.60 | 13.9430356 | 25.81934 |
| SA | 0.0439 | 210.95 | 0.0410686 | 8765.82109 |
| NU2 | 0.0410 | 55.83 | 28.5125831 | 12.62600 |
| 2N2 | 0.0350 | 48.18 | 27.8953548 | 12.90537 |
| L2 | 0.0290 | 84.50 | 29.5284789 | 12.19162 |
| MU2 | 0.0290 | 65.10 | 27.9682084 | 12.87176 |
| P1 | 0.0230 | 50.98 | 14.9589314 | 24.06589 |
| Q1 | 0.0210 | 268.17 | 13.3986609 | 26.86836 |
| T2 | 0.0190 | 103.07 | 29.9589333 | 12.01645 |
| LDA2 | 0.0130 | 55.75 | 29.4556253 | 12.22177 |
| M4 | 0.0120 | 224.98 | 57.9682084 | 6.21030 |

#### R04 · Sines, Portugal

$Z_0=2.2200$ m above ZH. The table includes 16 of 121 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.9881 | 62.92 | 28.9841042 | 12.42060 |
| S2 | 0.3495 | 89.62 | 30.0000000 | 12.00000 |
| N2 | 0.2114 | 45.87 | 28.4397295 | 12.65835 |
| K2 | 0.0990 | 86.66 | 30.0821373 | 11.96723 |
| K1 | 0.0698 | 55.15 | 15.0410686 | 23.93447 |
| O1 | 0.0614 | 314.00 | 13.9430356 | 25.81934 |
| NU2 | 0.0394 | 48.92 | 28.5125831 | 12.62600 |
| MU2 | 0.0388 | 20.98 | 27.9682084 | 12.87176 |
| SSA | 0.0360 | 72.49 | 0.0821373 | 4382.90521 |
| SA | 0.0359 | 178.08 | 0.0410686 | 8765.82109 |
| 2N2 | 0.0307 | 27.62 | 27.8953548 | 12.90537 |
| L2 | 0.0221 | 75.87 | 29.5284789 | 12.19162 |
| P1 | 0.0221 | 45.67 | 14.9589314 | 24.06589 |
| Q1 | 0.0193 | 262.93 | 13.3986609 | 26.86836 |
| T2 | 0.0192 | 86.60 | 29.9589333 | 12.01645 |
| M4 | 0.0119 | 168.35 | 57.9682084 | 6.21030 |

#### R05 · Viana do Castelo, Portugal

$Z_0=2.2200$ m above ZH. The table includes 18 of 139 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.0285 | 76.04 | 28.9841042 | 12.42060 |
| S2 | 0.3570 | 105.47 | 30.0000000 | 12.00000 |
| N2 | 0.2254 | 58.19 | 28.4397295 | 12.65835 |
| K2 | 0.0982 | 101.39 | 30.0821373 | 11.96723 |
| K1 | 0.0677 | 62.01 | 15.0410686 | 23.93447 |
| O1 | 0.0634 | 320.07 | 13.9430356 | 25.81934 |
| SSA | 0.0424 | 70.44 | 0.0821373 | 4382.90521 |
| NU2 | 0.0404 | 62.69 | 28.5125831 | 12.62600 |
| MU2 | 0.0391 | 31.02 | 27.9682084 | 12.87176 |
| SA | 0.0338 | 247.48 | 0.0410686 | 8765.82109 |
| 2N2 | 0.0328 | 38.72 | 27.8953548 | 12.90537 |
| T2 | 0.0262 | 114.24 | 29.9589333 | 12.01645 |
| P1 | 0.0205 | 52.07 | 14.9589314 | 24.06589 |
| Q1 | 0.0201 | 269.35 | 13.3986609 | 26.86836 |
| L2 | 0.0190 | 88.89 | 29.5284789 | 12.19162 |
| MPS2 | 0.0127 | 341.70 | 28.9430356 | 12.43823 |
| R2 | 0.0106 | 151.78 | 30.0410667 | 11.98360 |
| OP2 | 0.0106 | 19.08 | 28.9019669 | 12.45590 |

#### R06 · Aveiro, Portugal

$Z_0=2.2200$ m above ZH. The table includes 15 of 27 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.9700 | 78.04 | 28.9841042 | 12.42060 |
| S2 | 0.3340 | 107.10 | 30.0000000 | 12.00000 |
| N2 | 0.2040 | 59.30 | 28.4397295 | 12.65835 |
| K2 | 0.0920 | 105.32 | 30.0821373 | 11.96723 |
| K1 | 0.0600 | 61.44 | 15.0410686 | 23.93447 |
| O1 | 0.0570 | 316.80 | 13.9430356 | 25.81934 |
| M4 | 0.0390 | 256.20 | 57.9682084 | 6.21030 |
| NU2 | 0.0380 | 61.23 | 28.5125831 | 12.62600 |
| SA | 0.0379 | 211.03 | 0.0410686 | 8765.82109 |
| 2N2 | 0.0330 | 39.15 | 27.8953548 | 12.90537 |
| L2 | 0.0280 | 93.45 | 29.5284789 | 12.19162 |
| MU2 | 0.0260 | 32.23 | 27.9682084 | 12.87176 |
| T2 | 0.0190 | 102.19 | 29.9589333 | 12.01645 |
| P1 | 0.0180 | 60.43 | 14.9589314 | 24.06589 |
| Q1 | 0.0160 | 277.62 | 13.3986609 | 26.86836 |

#### R07 · Figueira da Foz, Portugal

$Z_0=2.2200$ m above ZH. The table includes 14 of 23 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.0360 | 74.24 | 28.9841042 | 12.42060 |
| S2 | 0.3640 | 104.10 | 30.0000000 | 12.00000 |
| N2 | 0.2200 | 56.80 | 28.4397295 | 12.65835 |
| K2 | 0.1010 | 99.12 | 30.0821373 | 11.96723 |
| K1 | 0.0690 | 62.54 | 15.0410686 | 23.93447 |
| O1 | 0.0600 | 318.20 | 13.9430356 | 25.81934 |
| SA | 0.0577 | 210.63 | 0.0410686 | 8765.82109 |
| NU2 | 0.0390 | 58.37 | 28.5125831 | 12.62600 |
| MU2 | 0.0360 | 36.58 | 27.9682084 | 12.87176 |
| 2N2 | 0.0290 | 39.32 | 27.8953548 | 12.90537 |
| L2 | 0.0260 | 78.67 | 29.5284789 | 12.19162 |
| P1 | 0.0230 | 51.41 | 14.9589314 | 24.06589 |
| T2 | 0.0210 | 101.78 | 29.9589333 | 12.01645 |
| M4 | 0.0150 | 216.90 | 57.9682084 | 6.21030 |

#### R08 · Peniche, Portugal

$Z_0=2.2200$ m above ZH. The table includes 21 of 133 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.0204 | 69.14 | 28.9841042 | 12.42060 |
| S2 | 0.3520 | 97.27 | 30.0000000 | 12.00000 |
| N2 | 0.2224 | 50.64 | 28.4397295 | 12.65835 |
| K2 | 0.0931 | 92.28 | 30.0821373 | 11.96723 |
| K1 | 0.0753 | 55.86 | 15.0410686 | 23.93447 |
| O1 | 0.0640 | 315.39 | 13.9430356 | 25.81934 |
| SSA | 0.0407 | 79.21 | 0.0821373 | 4382.90521 |
| NU2 | 0.0406 | 55.88 | 28.5125831 | 12.62600 |
| MU2 | 0.0395 | 24.32 | 27.9682084 | 12.87176 |
| SA | 0.0325 | 205.57 | 0.0410686 | 8765.82109 |
| 2N2 | 0.0324 | 34.32 | 27.8953548 | 12.90537 |
| T2 | 0.0277 | 103.56 | 29.9589333 | 12.01645 |
| P1 | 0.0244 | 45.42 | 14.9589314 | 24.06589 |
| Q1 | 0.0200 | 261.07 | 13.3986609 | 26.86836 |
| L2 | 0.0190 | 82.19 | 29.5284789 | 12.19162 |
| MSP2 | 0.0142 | 178.10 | 29.0251729 | 12.40303 |
| MKS2 | 0.0131 | 287.40 | 29.0662415 | 12.38550 |
| OP2 | 0.0126 | 14.24 | 28.9019669 | 12.45590 |
| R2 | 0.0122 | 156.01 | 30.0410667 | 11.98360 |
| 2SM2 | 0.0112 | 246.88 | 31.0158958 | 11.60695 |
| MNS2 | 0.0110 | 357.19 | 27.4238337 | 13.12727 |

#### R09 · Lisboa, Portugal

$Z_0=2.4200$ m above ZH. The table includes 20 of 28 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.1470 | 79.34 | 28.9841042 | 12.42060 |
| S2 | 0.3920 | 109.50 | 30.0000000 | 12.00000 |
| N2 | 0.2380 | 63.11 | 28.4397295 | 12.65835 |
| K2 | 0.1100 | 104.53 | 30.0821373 | 11.96723 |
| K1 | 0.0690 | 59.84 | 15.0410686 | 23.93447 |
| SA | 0.0676 | 210.68 | 0.0410686 | 8765.82109 |
| O1 | 0.0610 | 321.72 | 13.9430356 | 25.81934 |
| M4 | 0.0570 | 243.28 | 57.9682084 | 6.21030 |
| NU2 | 0.0450 | 67.54 | 28.5125831 | 12.62600 |
| L2 | 0.0400 | 68.74 | 29.5284789 | 12.19162 |
| MS4 | 0.0310 | 288.60 | 58.9841042 | 6.10334 |
| 2N2 | 0.0280 | 41.80 | 27.8953548 | 12.90537 |
| MU2 | 0.0260 | 70.88 | 27.9682084 | 12.87176 |
| P1 | 0.0240 | 50.59 | 14.9589314 | 24.06589 |
| T2 | 0.0210 | 113.56 | 29.9589333 | 12.01645 |
| MN4 | 0.0210 | 224.71 | 57.4238337 | 6.26917 |
| Q1 | 0.0180 | 284.24 | 13.3986609 | 26.86836 |
| M6 | 0.0170 | 280.78 | 86.9523126 | 4.14020 |
| LDA2 | 0.0170 | 61.40 | 29.4556253 | 12.22177 |
| 2SM2 | 0.0120 | 284.98 | 31.0158958 | 11.60695 |

#### R10 · Sesimbra, Portugal

$Z_0=2.2200$ m above ZH. The table includes 18 of 112 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.9788 | 64.59 | 28.9841042 | 12.42060 |
| S2 | 0.3480 | 89.75 | 30.0000000 | 12.00000 |
| N2 | 0.2135 | 48.07 | 28.4397295 | 12.65835 |
| K2 | 0.1018 | 89.25 | 30.0821373 | 11.96723 |
| K1 | 0.0690 | 54.40 | 15.0410686 | 23.93447 |
| O1 | 0.0621 | 314.50 | 13.9430356 | 25.81934 |
| MU2 | 0.0408 | 19.97 | 27.9682084 | 12.87176 |
| NU2 | 0.0358 | 50.84 | 28.5125831 | 12.62600 |
| L2 | 0.0340 | 86.32 | 29.5284789 | 12.19162 |
| 2N2 | 0.0297 | 34.37 | 27.8953548 | 12.90537 |
| P1 | 0.0232 | 44.45 | 14.9589314 | 24.06589 |
| MM | 0.0230 | 115.07 | 0.5443747 | 661.30920 |
| T2 | 0.0196 | 94.42 | 29.9589333 | 12.01645 |
| Q1 | 0.0172 | 259.37 | 13.3986609 | 26.86836 |
| SA | 0.0141 | 87.20 | 0.0410686 | 8765.82109 |
| MSF | 0.0123 | 75.10 | 1.0158958 | 354.36705 |
| M4 | 0.0111 | 166.67 | 57.9682084 | 6.21030 |
| R2 | 0.0106 | 104.54 | 30.0410667 | 11.98360 |

#### R11 · Lagos, Portugal

$Z_0=2.2200$ m above ZH. The table includes 16 of 142 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.0102 | 57.46 | 28.9841042 | 12.42060 |
| S2 | 0.3640 | 83.38 | 30.0000000 | 12.00000 |
| N2 | 0.2157 | 41.35 | 28.4397295 | 12.65835 |
| K2 | 0.1029 | 80.32 | 30.0821373 | 11.96723 |
| K1 | 0.0697 | 48.99 | 15.0410686 | 23.93447 |
| O1 | 0.0613 | 309.11 | 13.9430356 | 25.81934 |
| SA | 0.0433 | 173.63 | 0.0410686 | 8765.82109 |
| NU2 | 0.0418 | 44.56 | 28.5125831 | 12.62600 |
| MU2 | 0.0401 | 17.89 | 27.9682084 | 12.87176 |
| SSA | 0.0341 | 121.38 | 0.0821373 | 4382.90521 |
| 2N2 | 0.0312 | 23.34 | 27.8953548 | 12.90537 |
| P1 | 0.0220 | 39.06 | 14.9589314 | 24.06589 |
| T2 | 0.0217 | 82.85 | 29.9589333 | 12.01645 |
| L2 | 0.0213 | 67.17 | 29.5284789 | 12.19162 |
| Q1 | 0.0182 | 259.35 | 13.3986609 | 26.86836 |
| M4 | 0.0150 | 164.18 | 57.9682084 | 6.21030 |

#### R12 · Faro-Olhao, Portugal

$Z_0=2.2200$ m above ZH. The table includes 16 of 24 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.9910 | 62.84 | 28.9841042 | 12.42060 |
| S2 | 0.3510 | 92.50 | 30.0000000 | 12.00000 |
| N2 | 0.2090 | 48.69 | 28.4397295 | 12.65835 |
| K2 | 0.0980 | 87.73 | 30.0821373 | 11.96723 |
| SA | 0.0842 | 192.29 | 0.0410686 | 8765.82109 |
| K1 | 0.0640 | 53.75 | 15.0410686 | 23.93447 |
| O1 | 0.0600 | 315.28 | 13.9430356 | 25.81934 |
| M4 | 0.0400 | 221.70 | 57.9682084 | 6.21030 |
| NU2 | 0.0390 | 47.75 | 28.5125831 | 12.62600 |
| MU2 | 0.0330 | 52.69 | 27.9682084 | 12.87176 |
| MS4 | 0.0320 | 269.83 | 58.9841042 | 6.10334 |
| L2 | 0.0260 | 42.72 | 29.5284789 | 12.19162 |
| 2N2 | 0.0250 | 32.45 | 27.8953548 | 12.90537 |
| P1 | 0.0240 | 46.76 | 14.9589314 | 24.06589 |
| T2 | 0.0200 | 92.48 | 29.9589333 | 12.01645 |
| LDA2 | 0.0110 | 22.89 | 29.4556253 | 12.22177 |

#### R13 · Vila Real de Santo Antonio, Portugal

$Z_0=2.2200$ m above ZH. The table includes 15 of 27 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.9740 | 64.53 | 28.9841042 | 12.42060 |
| S2 | 0.3380 | 92.20 | 30.0000000 | 12.00000 |
| N2 | 0.2020 | 49.64 | 28.4397295 | 12.65835 |
| K2 | 0.0950 | 89.92 | 30.0821373 | 11.96723 |
| K1 | 0.0630 | 54.28 | 15.0410686 | 23.93447 |
| O1 | 0.0600 | 311.53 | 13.9430356 | 25.81934 |
| SA | 0.0525 | 143.97 | 0.0410686 | 8765.82109 |
| NU2 | 0.0400 | 53.84 | 28.5125831 | 12.62600 |
| L2 | 0.0390 | 65.31 | 29.5284789 | 12.19162 |
| 2N2 | 0.0240 | 40.72 | 27.8953548 | 12.90537 |
| P1 | 0.0240 | 50.61 | 14.9589314 | 24.06589 |
| M4 | 0.0230 | 122.33 | 57.9682084 | 6.21030 |
| T2 | 0.0210 | 89.74 | 29.9589333 | 12.01645 |
| MU2 | 0.0200 | 38.99 | 27.9682084 | 12.87176 |
| LDA2 | 0.0140 | 62.60 | 29.4556253 | 12.22177 |

#### R14 · Funchal, Madeira

$Z_0=1.5760$ m above ZH. The table includes 16 of 145 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.7184 | 45.77 | 28.9841042 | 12.42060 |
| S2 | 0.2642 | 67.94 | 30.0000000 | 12.00000 |
| N2 | 0.1521 | 30.41 | 28.4397295 | 12.65835 |
| K2 | 0.0741 | 64.22 | 30.0821373 | 11.96723 |
| K1 | 0.0595 | 47.12 | 15.0410686 | 23.93447 |
| SA | 0.0560 | 179.68 | 0.0410686 | 8765.82109 |
| O1 | 0.0449 | 304.87 | 13.9430356 | 25.81934 |
| NU2 | 0.0279 | 34.13 | 28.5125831 | 12.62600 |
| MU2 | 0.0276 | 359.49 | 27.9682084 | 12.87176 |
| 2N2 | 0.0216 | 13.55 | 27.8953548 | 12.90537 |
| P1 | 0.0181 | 38.49 | 14.9589314 | 24.06589 |
| L2 | 0.0161 | 55.43 | 29.5284789 | 12.19162 |
| T2 | 0.0149 | 67.96 | 29.9589333 | 12.01645 |
| Q1 | 0.0139 | 250.23 | 13.3986609 | 26.86836 |
| SSA | 0.0122 | 44.20 | 0.0821373 | 4382.90521 |
| M4 | 0.0101 | 134.65 | 57.9682084 | 6.21030 |

#### R15 · Angra do Heroismo, Terceira, Azores

$Z_0=1.0873$ m above ZH. The table includes 12 of 126 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.4473 | 64.57 | 28.9841042 | 12.42060 |
| S2 | 0.1635 | 83.91 | 30.0000000 | 12.00000 |
| N2 | 0.0980 | 49.36 | 28.4397295 | 12.65835 |
| K2 | 0.0459 | 81.43 | 30.0821373 | 11.96723 |
| K1 | 0.0413 | 73.85 | 15.0410686 | 23.93447 |
| SA | 0.0336 | 219.31 | 0.0410686 | 8765.82109 |
| O1 | 0.0214 | 330.14 | 13.9430356 | 25.81934 |
| SSA | 0.0208 | 11.79 | 0.0821373 | 4382.90521 |
| MU2 | 0.0186 | 17.51 | 27.9682084 | 12.87176 |
| NU2 | 0.0176 | 53.92 | 28.5125831 | 12.62600 |
| 2N2 | 0.0145 | 31.31 | 27.8953548 | 12.90537 |
| P1 | 0.0128 | 65.84 | 14.9589314 | 24.06589 |

#### R16 · Ponta Delgada, Sao Miguel, Azores

$Z_0=1.0719$ m above ZH. The table includes 13 of 126 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.4839 | 63.54 | 28.9841042 | 12.42060 |
| S2 | 0.1753 | 84.00 | 30.0000000 | 12.00000 |
| N2 | 0.1058 | 48.86 | 28.4397295 | 12.65835 |
| SA | 0.0504 | 190.48 | 0.0410686 | 8765.82109 |
| K2 | 0.0490 | 80.43 | 30.0821373 | 11.96723 |
| K1 | 0.0432 | 68.80 | 15.0410686 | 23.93447 |
| O1 | 0.0253 | 322.00 | 13.9430356 | 25.81934 |
| MU2 | 0.0198 | 17.16 | 27.9682084 | 12.87176 |
| NU2 | 0.0198 | 52.83 | 28.5125831 | 12.62600 |
| SSA | 0.0163 | 28.43 | 0.0821373 | 4382.90521 |
| 2N2 | 0.0158 | 28.75 | 27.8953548 | 12.90537 |
| P1 | 0.0131 | 60.79 | 14.9589314 | 24.06589 |
| T2 | 0.0105 | 87.21 | 29.9589333 | 12.01645 |

#### R17 · Horta, Faial, Azores

$Z_0=1.0763$ m above ZH. The table includes 12 of 131 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.4136 | 59.46 | 28.9841042 | 12.42060 |
| S2 | 0.1526 | 78.32 | 30.0000000 | 12.00000 |
| N2 | 0.0906 | 44.90 | 28.4397295 | 12.65835 |
| SA | 0.0456 | 206.68 | 0.0410686 | 8765.82109 |
| K2 | 0.0425 | 75.66 | 30.0821373 | 11.96723 |
| K1 | 0.0416 | 84.12 | 15.0410686 | 23.93447 |
| SSA | 0.0217 | 15.47 | 0.0821373 | 4382.90521 |
| O1 | 0.0198 | 326.46 | 13.9430356 | 25.81934 |
| MU2 | 0.0184 | 13.67 | 27.9682084 | 12.87176 |
| NU2 | 0.0166 | 45.12 | 28.5125831 | 12.62600 |
| 2N2 | 0.0136 | 28.05 | 27.8953548 | 12.90537 |
| P1 | 0.0129 | 76.00 | 14.9589314 | 24.06589 |

#### R18 · Santa Cruz, Flores, Azores

$Z_0=1.0387$ m above ZH. The table includes 11 of 125 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.3859 | 61.01 | 28.9841042 | 12.42060 |
| S2 | 0.1375 | 80.27 | 30.0000000 | 12.00000 |
| N2 | 0.0846 | 45.48 | 28.4397295 | 12.65835 |
| SA | 0.0431 | 268.10 | 0.0410686 | 8765.82109 |
| K2 | 0.0383 | 76.93 | 30.0821373 | 11.96723 |
| K1 | 0.0339 | 99.93 | 15.0410686 | 23.93447 |
| SSA | 0.0179 | 21.88 | 0.0821373 | 4382.90521 |
| MU2 | 0.0160 | 15.55 | 27.9682084 | 12.87176 |
| NU2 | 0.0158 | 49.58 | 28.5125831 | 12.62600 |
| O1 | 0.0131 | 332.55 | 13.9430356 | 25.81934 |
| 2N2 | 0.0128 | 25.72 | 27.8953548 | 12.90537 |

#### R19 · Vila do Porto, Santa Maria, Azores

$Z_0=1.1000$ m above ZH. The table includes 13 of 92 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.4839 | 63.87 | 28.9841042 | 12.42060 |
| S2 | 0.1890 | 84.14 | 30.0000000 | 12.00000 |
| N2 | 0.1088 | 52.95 | 28.4397295 | 12.65835 |
| K2 | 0.0514 | 85.98 | 30.0821373 | 11.96723 |
| K1 | 0.0340 | 65.88 | 15.0410686 | 23.93447 |
| O1 | 0.0291 | 308.64 | 13.9430356 | 25.81934 |
| NU2 | 0.0210 | 54.75 | 28.5125831 | 12.62600 |
| MU2 | 0.0160 | 10.99 | 27.9682084 | 12.87176 |
| 2N2 | 0.0148 | 42.02 | 27.8953548 | 12.90537 |
| P1 | 0.0111 | 56.97 | 14.9589314 | 24.06589 |
| Q1 | 0.0110 | 256.72 | 13.3986609 | 26.86836 |
| L2 | 0.0107 | 15.63 | 29.5284789 | 12.19162 |
| T2 | 0.0107 | 84.24 | 29.9589333 | 12.01645 |

#### R20 · Albufeira, Algarve, Portugal

$Z_0=2.2200$ m above ZH. The table includes 14 of 25 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.0040 | 55.74 | 28.9841042 | 12.42060 |
| S2 | 0.3590 | 83.20 | 30.0000000 | 12.00000 |
| N2 | 0.2140 | 39.10 | 28.4397295 | 12.65835 |
| K2 | 0.1010 | 80.62 | 30.0821373 | 11.96723 |
| SA | 0.0695 | 171.16 | 0.0410686 | 8765.82109 |
| K1 | 0.0680 | 48.63 | 15.0410686 | 23.93447 |
| O1 | 0.0610 | 310.02 | 13.9430356 | 25.81934 |
| NU2 | 0.0400 | 42.49 | 28.5125831 | 12.62600 |
| MU2 | 0.0390 | 14.97 | 27.9682084 | 12.87176 |
| 2N2 | 0.0320 | 21.42 | 27.8953548 | 12.90537 |
| L2 | 0.0240 | 69.12 | 29.5284789 | 12.19162 |
| P1 | 0.0240 | 37.10 | 14.9589314 | 24.06589 |
| T2 | 0.0200 | 81.03 | 29.9589333 | 12.01645 |
| M4 | 0.0170 | 156.41 | 57.9682084 | 6.21030 |

#### R21 · Nazare, Portugal

$Z_0=2.2200$ m above ZH. The table includes 18 of 136 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 0.9844 | 70.24 | 28.9841042 | 12.42060 |
| S2 | 0.3427 | 98.43 | 30.0000000 | 12.00000 |
| N2 | 0.2145 | 52.29 | 28.4397295 | 12.65835 |
| K2 | 0.0916 | 92.71 | 30.0821373 | 11.96723 |
| K1 | 0.0676 | 60.25 | 15.0410686 | 23.93447 |
| O1 | 0.0606 | 318.07 | 13.9430356 | 25.81934 |
| NU2 | 0.0388 | 59.44 | 28.5125831 | 12.62600 |
| MU2 | 0.0383 | 28.16 | 27.9682084 | 12.87176 |
| SSA | 0.0377 | 76.54 | 0.0821373 | 4382.90521 |
| 2N2 | 0.0313 | 35.54 | 27.8953548 | 12.90537 |
| SA | 0.0302 | 209.49 | 0.0410686 | 8765.82109 |
| T2 | 0.0225 | 111.73 | 29.9589333 | 12.01645 |
| P1 | 0.0212 | 49.13 | 14.9589314 | 24.06589 |
| L2 | 0.0203 | 86.81 | 29.5284789 | 12.19162 |
| Q1 | 0.0188 | 269.77 | 13.3986609 | 26.86836 |
| MPS2 | 0.0142 | 336.59 | 28.9430356 | 12.43823 |
| MKS2 | 0.0129 | 295.45 | 29.0662415 | 12.38550 |
| MNS2 | 0.0113 | 0.87 | 27.4238337 | 13.12727 |

#### R22 · Sagres, Algarve, Portugal

$Z_0=2.2200$ m above ZH. The table includes 15 of 28 active terms.

| Constituent | Amplitude (m) | Lag (°) | Speed (°/h) | Period (h) |
| --- | ---: | ---: | ---: | ---: |
| M2 | 1.0050 | 56.74 | 28.9841042 | 12.42060 |
| S2 | 0.3610 | 84.10 | 30.0000000 | 12.00000 |
| N2 | 0.2160 | 40.50 | 28.4397295 | 12.65835 |
| K2 | 0.1000 | 81.72 | 30.0821373 | 11.96723 |
| K1 | 0.0690 | 47.85 | 15.0410686 | 23.93447 |
| O1 | 0.0630 | 310.10 | 13.9430356 | 25.81934 |
| SA | 0.0616 | 196.79 | 0.0410686 | 8765.82109 |
| NU2 | 0.0410 | 43.04 | 28.5125831 | 12.62600 |
| MU2 | 0.0390 | 16.19 | 27.9682084 | 12.87176 |
| 2N2 | 0.0340 | 23.72 | 27.8953548 | 12.90537 |
| L2 | 0.0240 | 72.31 | 29.5284789 | 12.19162 |
| P1 | 0.0220 | 41.03 | 14.9589314 | 24.06589 |
| Q1 | 0.0200 | 269.81 | 13.3986609 | 26.86836 |
| T2 | 0.0200 | 82.13 | 29.9589333 | 12.01645 |
| M4 | 0.0140 | 163.21 | 57.9682084 | 6.21030 |

### 15.6 Subordinate stations

The 59 records below use corrections attributed in the database to Instituto Hidrográfico(2012), *Tide Tables for 2013*, volume I. The table gives high-water and low-water delays in **signed minutes**, effective multipliers and additions in **metres** in that order. Apply multiplication before addition. The high- and low-water triples are identical at 24 stations. The remaining 35 require distinct corrections. A negative delay advances the event. An elevation correction can include a change of vertical reference as well as an amplitude effect. An independent set of local constituent phases cannot in general be recovered by assigning a single phase shift to such a child.

#### Mainland Portugal

| ID | Offset station | Reference |
| --- | --- | --- |
| S01 | Caminha, Portugal | R05 Viana do Castelo |
| S02 | Ancora, Portugal | R05 Viana do Castelo |
| S03 | Esposende, Portugal | R05 Viana do Castelo |
| S04 | Povoa de Varzim, Portugal | R05 Viana do Castelo |
| S05 | Vila do Conde, Portugal | R05 Viana do Castelo |
| S06 | Barra do Douro, Portugal | R01 Leixoes |
| S07 | Capitania do Douro, Portugal | R01 Leixoes |
| S08 | Crestuma, Porto, Portugal | R01 Leixoes |
| S09 | S. Martinho do Porto, Portugal | R07 Figueira da Foz |
| S10 | Ericeira, Portugal | R02 Cascais |
| S11 | Paco de Arcos, Lisboa, Portugal | R09 Lisboa |
| S12 | Pedroucos, Lisboa, Portugal | R09 Lisboa |
| S13 | Trafaria, Lisboa, Portugal | R09 Lisboa |
| S14 | Cacilhas, Lisboa, Portugal | R09 Lisboa |
| S15 | Alfeite, Lisboa, Portugal | R09 Lisboa |
| S16 | Montijo, Lisboa, Portugal | R09 Lisboa |
| S17 | Seixal, Lisboa, Portugal | R09 Lisboa |
| S18 | Parque Nacoes, Lisboa, Portugal | R09 Lisboa |
| S19 | Alcochete, Lisboa, Portugal | R09 Lisboa |
| S20 | Ponta da Erva, Lisboa, Portugal | R09 Lisboa |
| S21 | Povoa St Iria, Lisboa, Portugal | R09 Lisboa |
| S22 | Vila Franca Xira, Lisboa, Portugal | R09 Lisboa |
| S23 | Carregado, Lisboa, Portugal | R09 Lisboa |
| S24 | Baliza 4, Setubal, Portugal | R03 Setubal |
| S25 | Outao, Setubal, Portugal | R03 Setubal |
| S26 | Cais Comercial, Setubal, Portugal | R03 Setubal |
| S27 | Desmagnetiz, Setubal, Portugal | R03 Setubal |
| S28 | Setenave, Setubal, Portugal | R03 Setubal |
| S29 | Pinheiro, Setubal, Portugal | R03 Setubal |
| S30 | Belixe, Algarve, Portugal | R11 Lagos |
| S31 | Baleeira, Algarve, Portugal | R11 Lagos |
| S32 | Portimao (interior), Portugal | R11 Lagos |
| S33 | Portimao (exterior), Portugal | R11 Lagos |
| S34 | Ancao, Algarve, Portugal | R12 Faro-Olhao |
| S35 | Cais comercial, Faro, Portugal | R12 Faro-Olhao |
| S36 | Cais da Lota, Olhao, Portugal | R12 Faro-Olhao |
| S37 | Armona, Algarve, Portugal | R12 Faro-Olhao |
| S38 | Tavira, Algarve, Portugal | R12 Faro-Olhao |
| S39 | Cacela, Algarve, Portugal | R12 Faro-Olhao |

| ID | HW min | HW factor | HW add | LW min | LW factor | LW add |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| S01 | +15 | 1.000 | -0.010 | +60 | 1.000 | +0.455 |
| S02 | -6 | 0.940 | 0.000 | -6 | 0.940 | 0.000 |
| S03 | +5 | 1.000 | -0.005 | +35 | 1.000 | +0.365 |
| S04 | +1 | 1.000 | 0.000 | 0 | 1.010 | 0.000 |
| S05 | 0 | 0.950 | 0.000 | +3 | 0.950 | 0.000 |
| S06 | -2 | 1.000 | -0.080 | +8 | 1.000 | +0.075 |
| S07 | +16 | 1.000 | -0.015 | +37 | 1.000 | +0.245 |
| S08 | +60 | 1.000 | +0.160 | +112 | 1.000 | +0.380 |
| S09 | +8 | 1.030 | 0.000 | +8 | 1.030 | 0.000 |
| S10 | +1 | 1.050 | 0.000 | 0 | 1.050 | 0.000 |
| S11 | -27 | 0.880 | -0.285 | -16 | 0.850 | +0.025 |
| S12 | -19 | 0.930 | -0.195 | -18 | 0.910 | 0.000 |
| S13 | -15 | 0.920 | -0.225 | -11 | 0.880 | 0.000 |
| S14 | -11 | 1.000 | 0.000 | -15 | 0.970 | 0.000 |
| S15 | +3 | 0.990 | +0.025 | -16 | 1.010 | 0.000 |
| S16 | +1 | 1.060 | +0.085 | -15 | 1.020 | -0.035 |
| S17 | +2 | 1.020 | +0.035 | -13 | 0.980 | +0.030 |
| S18 | 0 | 1.080 | +0.115 | -12 | 1.050 | -0.055 |
| S19 | -3 | 1.130 | +0.210 | -1 | 1.100 | -0.085 |
| S20 | +10 | 1.150 | +0.295 | +6 | 1.140 | -0.065 |
| S21 | +13 | 1.070 | +0.190 | +7 | 1.150 | 0.000 |
| S22 | +32 | 1.020 | +0.300 | +56 | 1.140 | +0.165 |
| S23 | +72 | 0.840 | +0.140 | +107 | 1.080 | +0.315 |
| S24 | -15 | 1.110 | -0.065 | -7 | 1.110 | +0.075 |
| S25 | -3 | 1.110 | -0.055 | 0 | 1.110 | +0.030 |
| S26 | +7 | 1.110 | -0.065 | +4 | 1.110 | -0.050 |
| S27 | +11 | 1.110 | +0.025 | +6 | 1.110 | -0.075 |
| S28 | +16 | 1.110 | +0.080 | +7 | 1.110 | -0.095 |
| S29 | +35 | 1.110 | 0.000 | +35 | 1.110 | 0.000 |
| S30 | +9 | 1.220 | 0.000 | +9 | 1.220 | 0.000 |
| S31 | 0 | 1.020 | 0.000 | 0 | 1.030 | 0.000 |
| S32 | +23 | 1.050 | 0.000 | +23 | 1.050 | 0.000 |
| S33 | 0 | 1.000 | 0.000 | 0 | 1.000 | 0.000 |
| S34 | +6 | 1.000 | -0.055 | +5 | 1.000 | +0.010 |
| S35 | +22 | 1.000 | +0.020 | +5 | 1.000 | -0.050 |
| S36 | +1 | 1.000 | -0.040 | +11 | 1.000 | -0.075 |
| S37 | -20 | 1.000 | -0.015 | -6 | 1.000 | +0.025 |
| S38 | -10 | 1.000 | -0.010 | -8 | 1.000 | +0.025 |
| S39 | -37 | 1.000 | -0.005 | +25 | 1.000 | +0.120 |

#### Madeira

| ID | Offset station | Reference |
| --- | --- | --- |
| S40 | Porto Moniz, Madeira, Portugal | R14 Funchal |
| S41 | Porto Cruz, Madeira, Portugal | R14 Funchal |
| S42 | Machico, Madeira, Portugal | R14 Funchal |
| S43 | Porto Santo, Madeira, Portugal | R14 Funchal |
| S44 | Desertas, Madeira, Portugal | R14 Funchal |
| S45 | Selvagem, Madeira, Portugal | R14 Funchal |

| ID | HW min | HW factor | HW add | LW min | LW factor | LW add |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| S40 | +13 | 1.090 | 0.000 | +13 | 1.090 | 0.000 |
| S41 | +16 | 1.110 | 0.000 | +16 | 1.110 | 0.000 |
| S42 | 0 | 0.980 | 0.000 | 0 | 0.980 | 0.000 |
| S43 | +4 | 1.060 | 0.000 | +8 | 1.060 | 0.000 |
| S44 | 0 | 1.000 | 0.000 | 0 | 1.000 | 0.000 |
| S45 | +1 | 1.080 | 0.000 | +1 | 1.080 | 0.000 |

#### Azores

| ID | Offset station | Reference |
| --- | --- | --- |
| S46 | Praia Vitoria, Terceira, Acores | R15 Angra do Heroismo |
| S47 | Santa Cruz, Graciosa, Acores | R15 Angra do Heroismo |
| S48 | Topo, S. Jorge, Acores | R17 Horta |
| S49 | Norte Grande, S. Jorge, Acores | R17 Horta |
| S50 | Velas, S. Jorge, Acores | R17 Horta |
| S51 | Madalena, Pico, Acores | R17 Horta |
| S52 | Calheta, S. Jorge, Acores | R17 Horta |
| S53 | St. Antonio, Pico, Acores | R17 Horta |
| S54 | Lajes, Pico, Acores | R17 Horta |
| S55 | Porto do Cais, Pico, Acores | R17 Horta |
| S56 | Castelo Branco, Faial, Acores | R17 Horta |
| S57 | Salao, Faial, Acores | R17 Horta |
| S58 | Lajes, Flores, Acores | R18 Santa Cruz |
| S59 | Corvo, Acores | R18 Santa Cruz |

| ID | HW min | HW factor | HW add | LW min | LW factor | LW add |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| S46 | +11 | 1.100 | 0.000 | +11 | 1.100 | 0.000 |
| S47 | +11 | 1.080 | 0.000 | +11 | 1.080 | 0.000 |
| S48 | +5 | 1.070 | 0.000 | +5 | 1.070 | 0.000 |
| S49 | +25 | 1.110 | 0.000 | +25 | 1.110 | 0.000 |
| S50 | +7 | 1.080 | 0.000 | +7 | 1.080 | 0.000 |
| S51 | -1 | 1.040 | 0.000 | +2 | 1.050 | 0.000 |
| S52 | +6 | 1.070 | 0.000 | +6 | 1.070 | 0.000 |
| S53 | 0 | 1.130 | 0.000 | 0 | 1.130 | 0.000 |
| S54 | 0 | 1.030 | 0.000 | 0 | 1.030 | 0.000 |
| S55 | +28 | 1.050 | 0.000 | +28 | 1.050 | 0.000 |
| S56 | -18 | 0.950 | 0.000 | -18 | 0.950 | 0.000 |
| S57 | -6 | 1.020 | 0.000 | -6 | 1.020 | 0.000 |
| S58 | 0 | 1.000 | 0.000 | 0 | 1.000 | 0.000 |
| S59 | +3 | 1.000 | 0.000 | +3 | 1.000 | 0.000 |

## Chapter 16. Verification, uncertainty and reproducibility

### 16.1 Distinguishing three kinds of evidence

The numerical checks reported above concern three different questions. A fit comparison tests whether an existing input produces the stored parameters. A database comparison tests the encoding of those parameters and links. A cross-program comparison tests the numerical evaluation of the same model. Each can succeed while the model still disagrees with a gauge on a storm day. Parker(2007), IOC(2002) and the Portuguese studies in Chapter 2 motivate a separate observational validation.

For a hold-out study, choose a later independent interval before fitting. Screen clock and datum changes, record all preprocessing, and keep the validation observations out of detrending and model selection. Align UTC instants and units. For nonnegative weights $w_i$ of positive total and comparison errors $e_i=\hat h_i-y_i$, positive values mean the prediction is high. This is the opposite sign to the observed residual in Section 2.5. Compute

$$\mathrm{bias}=\frac{\sum w_i e_i}{\sum w_i},\quad \mathrm{MAE}=\frac{\sum w_i|e_i|}{\sum w_i},\quad \mathrm{RMSE}=\sqrt{\frac{\sum w_i e_i^2}{\sum w_i}} .$$

Report the weighting scheme, sample count, gaps, standard deviation, residual spectrum and errors by season and tidal range. Pair observed and predicted highs with highs and lows with lows, use a stated maximum matching window and report unmatched turns separately. A measured surge in the residual is physically meaningful. Removing it changes the validation question. Use independent observations for offset stations as well as their parents.

For phase comparison use the wrapped difference

$$\Delta g=\mathrm{atan2}\big(\sin(g_1-g_2),\cos(g_1-g_2)\big).$$

For a single constituent, an angular lag difference in degrees corresponds to $\Delta t=\Delta g/\sigma$ hours. This is ambiguous by whole periods. A multi-constituent extremum has no single equivalent phase delay. Linearising the water level at a simple turn $t_{\ast}$ gives a first-order event-time perturbation $\delta t_{\ast}\approx-\delta h'(t_{\ast})/h''(t_{\ast})$. Small curvature explains the sensitivity of the time of a broad high water to minor constituents.

**Portuguese time references.** The harmonic meridian is Greenwich for all 22 reference stations. For Angra do Heroísmo the decimal year gives elapsed UTC seconds from 1 January using the actual year length. The resulting times coincide with the University of Hawaii Sea Level Center(2026) hourly record for station 215. All 108,276 corresponding levels agree within 1 mm and 108,244 are identical. The 1984, 1985 and 1986 gauge segments provide an independent test below.

Vila do Porto uses a 1970 series with an empirical 3,600-second time alignment. The original clock and observation provenance remain uncertain. A reduced harmonic fit compared with the 2013 tables supports the one-hour alignment among the tested whole-hour alternatives. The calibration applies only to this series. Civil daylight saving is independent of both input conventions.

**Prediction comparison.** The predictions in Instituto Hidrográfico(2012, 2022, 2025, 2027) provide a timing comparison for 19 ports per edition. The Azores tables for 2013 and 2023 use fixed UT−1 and those for 2026 and 2027 use UT. The Flores comparison uses Santa Cruz in 2013 and Lajes thereafter. In 2026, mean absolute differences across all matched high and low waters were 2.95 minutes at Angra do Heroísmo and 5.66 minutes at Vila do Porto. Table comparisons measure model agreement. Gauge records provide the physical test.

The station-specific $Z_0$ in the harmonic constants defines the mean reference above ZH. Adopted mean levels in published tables may represent earlier epochs. For example, the 2026 Cascais notes specify 2.08 m above ZH while the model uses a fixed $Z_0$ of 2.3000 m above the same datum. Report raw height bias separately from the mean absolute deviation of the paired height differences around their station-year mean. This centring isolates variations in tidal height for comparison and leaves the predicted water levels unchanged. Mean tide level, the midpoint between mean high and mean low water, may itself differ from $Z_0$.

#### A clock test that does not depend on the mean level

A time error can be absorbed almost completely into free phases. For a harmonic with argument $\omega t-g$, refitting to labels $t'=t+\delta$ gives $g'=g+\omega\delta$ with the same amplitude when the other factors are constant. The residual sum of squares alone then cannot identify the correct clock. An external phase reference breaks this ambiguity. The sign of $\delta$ in this experiment denotes time **added to the original observation labels**.

The Azores comparison in Tide Levels Calculator removes the recorded source alignment, then fits an intercept and ten constituents under each candidate clock. The lines are M2, S2, K1, O1, N2, K2, P1, Q1, M4 and MS4. The civil-time alternative interprets each label in `Atlantic/Azores` and discards repeated or missing local times for which a unique instant cannot be assigned. For each fitted curve $h_\delta$ and each published 2013 turning time $T_k$ converted to UTC from Instituto Hidrográfico(2012), estimate the slope in metres per hour and its root mean square over $N$ turns,

$$d_k(\delta)=\frac{3600}{60}\big[h_\delta(T_k+30)-h_\delta(T_k-30)\big], \qquad S(\delta)=\sqrt{\frac{1}{N}\sum_{k=1}^N d_k(\delta)^2}.$$

Times in the differences are seconds. A constant vertical displacement disappears. A small slope is expected close to either turn, so the sign of the central second difference is also checked against the type of the published event. A small score on a nearly flat curve alone would be weak evidence. The following scores use the same fitting basis and reference events for each clock within a station.

| Interpretation of source labels | Angra do Heroísmo (m/h) | Vila do Porto (m/h) |
|:---|---:|---:|
| Add −2 h | 0.21635 | 0.27565 |
| Add −1 h | 0.12566 | 0.23071 |
| Use as UTC | 0.01323 | 0.12811 |
| Add 1 h | 0.12129 | 0.01762 |
| Add 2 h | 0.21362 | 0.14183 |
| Interpret as civil time | 0.13087 | 0.01762 |

At Angra the fixed-clock fits use 108,276 observations and the civil fit uses 108,262. For Vila do Porto all fits use 8,735. There the 1970 civil conversion and the fixed addition of one hour give identical instants. The fitted M2 amplitude remains 0.484123 m to six decimals while its lag moves from $34.88488^\circ$ to $63.86898^\circ$, precisely the expected advance of about $28.9841^\circ$. The test cannot distinguish the two equivalent interpretations of that record. Applying the same hour again to the station phase, prediction time or summer display would count it twice.

#### Temporal validation against a gauge

The complementary experiment holds the constants fixed and evaluates the annual Angra curve at gauge time $t$ and at $t\pm3600$ s. Here the shift is applied to the **prediction argument**. Observations from University of Hawaii Sea Level Center(2026) follow the last fitted sample. Missing observations and times within one hour of a year boundary are excluded. Each retained hourly observation receives equal weight. No station-year mean is subtracted. All four error columns are in metres.

| Year | Pairs | Bias at UTC | RMSE at −1 h | RMSE at UTC | RMSE at +1 h |
|---:|---:|---:|---:|---:|---:|
| 1984 | 8,061 | −0.0034 | 0.1788 | 0.0826 | 0.2003 |
| 1985 | 7,727 | −0.0904 | 0.2106 | 0.1255 | 0.2195 |
| 1986 | 599 | −0.0164 | 0.1854 | 0.0665 | 0.2128 |

The unshifted curve has the smallest RMSE in each segment. The substantial mean difference in 1985 warrants examining benchmark history, data coverage and low-frequency sea-level variability before attributing the error to the astronomical constituents. The unequal coverage, especially in 1986, precludes a trend inference from these three numbers.

**Earlier Cascais fit.** A UTide comparison using the Python implementation of the method described by Codiga(2011) used the previous 2007–2026 record. It selected 24,000 indices spaced through the detrended record, fitted ten lines by ordinary least squares to the first 19,200 with no trend and predicted the remaining 4,800. The test RMSE was 0.08499 m. Relative to the earlier 131-term station record, the reduced fit gave M2 differences of +0.00050 m and $+0.29844^\circ$. This tests sensitivity to fitting method, sampling and constituent selection together. Preprocessing used the complete record, so this split offers less independence than the later Angra observations. Its RMSE and the full solution's fitting residual describe different populations.

#### Separating vertical bias from differences in tidal variation

For normalised weights $p_i=w_i/\sum_k w_k$, expanding the square around the weighted mean error $\bar e$ gives the exact identity

$$\mathrm{RMSE}^2=\bar e^2+\mathrm{RMSE}_{\mathrm{centred}}^2, \qquad \mathrm{RMSE}_{\mathrm{centred}}^2=\sum_i p_i(e_i-\bar e)^2 .$$

This is a population second moment with the same weights on both sides. A sample variance divided by $N-1$ would require a correction. For the previously reported 2026 Cascais comparison, the nearest predicted turn must be less than three hours away and of the same kind. Accepted indices must increase strictly. All 1,411 published events have a match, with no extra events inside the comparison year. The median time difference is +1 min, the mean absolute difference 1.61 min and the 95th percentile of the absolute difference 4 min.

At these paired turns, predicted minus published height has mean +0.2666 m, raw RMSE 0.2706 m, centred RMSE 0.0465 m and centred mean absolute difference 0.0378 m. The rounded figures satisfy the identity within rounding error. An event-weighted mean samples crests and troughs, whereas $Z_0$ refers to the harmonic zero-frequency term. Unequal ranges, time rounding, model choice and the distribution of turns can therefore make the paired bias differ from the 0.2200 m difference between the two adopted reference levels. Neither statistic supplies a replacement for the fitted Cascais mean.

The UTide and published-table comparisons above predate the current 1959–2026 fit. The updated fit includes observations from 2026. A separate assessment of forecast error requires observations held out from preprocessing and fitting.

### 16.2 Practical diagnostics

- **Cascais heights differ between programs** — Check the selected station, UTC instant, datum and units. In Tide Kelvin, use the main station curve for this check. The pen always uses ten Cascais cranks.

- **A station is absent or the wrong source appears** — Examine the current directory and filename extension, list all candidates, inspect `-ma` and isolate one TCD. Confirm that a current record was not requested in a height-only tool.
- **A nearly uniform time displacement occurs** — Compare the numerical Unix times first. Check UTC versus civil dates, DST, the fitted time meridian, degree/hour versus radian/second conversion and the sign of the epoch.
- **Annual discontinuity or drift occurs** — Compare the speed epoch, annual array order, UTC year origins, phase wrapping, nodal correction and two-hour transition.
- **A nearly constant vertical discrepancy occurs** — Check the physical benchmark, datum name, $Z_0$, metres versus feet, offset additions and any prior tide-gauge zero correction.
- **A child differs between turns** — Check the correct parent and record index, the two distinct delays, multiplier convention, order of scaling and addition, and the interpolation time map.
- **The curve is plausible but the extremes differ** — Compare interval endpoints, actual turns versus grid samples, complete lunar-day selection, phase-window selection, inference and precision before rounding.
- **The database contains fewer stations than expected** — Read build diagnostics, verify exact parent names and units, observe text length limits and inspect long subordinate names after metadata expansion.
- **The browser and a newly built TCD disagree** — Compare the browser's embedded edition, the database fingerprint, UTC basis, unit, station, inference flag and the distinction between long-term statistics and current-period events.

## Chapter 17. Glossary and notation

Terminology follows NOAA(2000b), Hicks(2006), IHO(2005) and Simon(2013), with program-specific meanings identified in Chapters 3 and 7. A symbol can have a local meaning in an astronomical polynomial. Its definition in that equation takes precedence.

### 17.1 Physical and astronomical terms

- **Admittance** — Complex ratio of a response to a specified forcing at a given frequency. Its magnitude gives the gain in the chosen units and its argument gives the phase shift under the stated convention.
- Amplitude $A_j$ — Half the peak-to-trough excursion of one unmodulated sinusoid. The local annual amplitude is $A_jf_{jy}$ before subordinate scaling.
- **Amphidrome** — Point around which the phase of a particular tidal constituent rotates and at which its amplitude ideally vanishes.
- Angular speed $\sigma_j$, $\omega_j$ — Rate of phase advance in degrees per hour or radians per second. Frequency in cycles per hour is $\sigma_j/360$.
- **Apogee and perigee** — Most distant and nearest portions of the lunar orbit relative to Earth. Their changing distance modulates the lunar forcing.
- **Astronomical tide** — Deterministic tidal component represented by astronomical arguments and station response coefficients.
- **Beat period** — Time for two phases to gain one complete relative revolution. It is the inverse of the frequency difference in cycles per unit time.
- **Barotropic and baroclinic tides** — The first describes the depth-coherent motion associated with the surface tide. The second includes vertical shear and displacement of density surfaces in a stratified ocean.
- **Complex amplitude** — In the convention $\mathrm{Re}(Ce^{\mathrm i\theta})$, the coefficient $C=Ae^{-\mathrm i g}$ carries both the magnitude $A$ and the lag $g$.
- **Compound tide** — Constituent whose speed is a combination of other speeds, often arising from nonlinear interactions.
- **Constituent** — Identified periodic component with a defined frequency, astronomical argument and local response.
- **Cotidal line** — Locus of equal phase for one specified constituent. A corange line joins locations of equal range or constituent magnitude under a stated convention.
- **Declination** — Angular distance north or south of the celestial equator. Lunar declination contributes to unequal successive tides.
- **Diurnal inequality** — Systematic difference in height or velocity between successive highs, lows or current maxima during a tidal day.
- **Doodson representation** — Integer combinations of fundamental astronomical arguments used to identify spectral lines. Input systems require a specified ordering and convention.
- **Ebb and flood** — Outgoing and incoming current under the adopted local directional convention. Falling and rising are water-level tendencies.
- **Epoch** — In a TCD constituent record, a phase lag. In a datum study, a reference interval. In a speed computation, the date at which the derivative is evaluated.
- Equilibrium argument $E_{jy}$ — Angular phase at the annual origin including the specified astronomical correction.
- Form factor $F$ — Ratio of the summed `K1` and `O1` amplitudes to the summed `M2` and `S2` amplitudes.
- **Harmonic constant** — A station-specific amplitude or phase of a defined constituent. A prediction also needs the time-dependent astronomical basis and a vertical reference.
- **Hydraulic current** — Flow represented through a signed squared-speed quantity and converted by a signed square root.
- Lag $g_j$, adapted epoch $\kappa'$ — Angle subtracted from the advancing astronomical phase. Its stated time meridian must accompany a transferred constant.
- **Internal tide** — An internal gravity wave at a tidal frequency, often generated where the depth-averaged tide crosses sloping bathymetry in stratified water.
- **Inverse barometer response** — Hydrostatic sea-level change of opposite sign to a pressure anomaly, measured relative to a suitable mean pressure.
- **Kelvin wave** — A rotating long wave guided by a boundary, with cross-shore pressure gradient balancing the Coriolis acceleration of alongshore flow.
- **Long-period tide** — Component with period substantially longer than one day, including fortnightly, monthly, semiannual and annual terms.
- **Lunar day** — Interval between successive lunar meridian passages, averaging about 24 h 50 min. The detailed statistics use approximate local transits.
- **Neap and spring tides** — Lower and higher range portions of the fortnightly cycle associated with quadrature and syzygy respectively. A spring tide can occur in any season.
- **Node and nodal cycle** — Intersection of the lunar orbital plane and ecliptic, and the roughly 18.6-year cycle of the line of nodes.
- Nodal factor $f$, correction $u$ — Slowly varying amplitude multiplier and phase correction applied to the mean constituent.
- **Overtide** — Constituent at an integer multiple of another frequency, for example `M4` relative to `M2`.
- **Quadrature and syzygy** — Sun and Moon approximately 90° apart in apparent longitude, or approximately aligned at new or full moon.
- **Range** — Vertical difference between defined high and low levels. A range is a difference of elevations and is unaffected by a common datum shift.
- **Residual** — Observed value minus a model prediction. It can contain hydrodynamic, atmospheric, datum, processing and instrument contributions.
- **Satellite and sideband** — A satellite is a nearby astronomical term grouped with a principal line. A sideband is a spectral line displaced from a carrier, for example by periodic amplitude or phase modulation.
- **Skew surge** — Difference between the highest observed and highest predicted level within the same tidal cycle. The two maxima may occur at different times.
- **Slack water** — Instant of current reversal or zero signed speed in the one-axis model. It need not occur at high or low water.
- **Storm surge** — Meteorologically driven departure of water level from the expected tide, particularly from wind and atmospheric pressure.
- **Tidal species** — Frequency band corresponding broadly to zero, one, two or more cycles per mean solar day.
- **Turning point** — Local high or low of a curve found from a sign reversal of its derivative.

### 17.2 Vertical levels and ranges

- **CD, ZH** — Chart datum and the Portuguese hydrographic zero used as the named station datum. Verify the actual local realisation.
- $Z_0$ — Harmonic intercept, the station's additive height above its adopted zero.
- **HW, LW** — Individual high and low water, each with a time and height.
- **HAT, LAT** — Highest and lowest astronomical tide estimates over the selected long interval.
- **MSL** — Mean sea level from elapsed-time integration of the predicted curve. Observed MSL is computed from gauge records and can differ.
- **MHW, MLW** — Arithmetic means of all included high waters and low waters respectively.
- **MHHW, MLLW** — Mean higher high water and mean lower low water, using the primary extrema on complete approximate lunar days.
- **MLHW, MHLW** — Mean lower high water and mean higher low water, using secondary extrema when available.
- **MHWS, MLWS** — Mean high and low water springs from the selected high-range lunar windows.
- **MHWN, MLWN** — Mean high and low water neaps from the selected low-range lunar windows.
- **MTL, DTL** — Mean tide level and diurnal tide level, the midpoints of MHW/MLW and MHHW/MLLW respectively.
- **Mn, Gt, ATR** — Mean tidal range, great diurnal range and extreme astronomical span.
- **MSR, MNR** — Mean spring and mean neap ranges.
- **DHQ, DLQ** — Mean high- and low-water inequalities in the daily classification.
- **Benchmark** — Fixed physical survey point with a documented elevation relative to a datum.
- **Gauge zero** — Origin of the instrument readings, which requires a measured tie to the reporting datum.
- **Relative sea level** — Sea-surface elevation relative to land at a specified site. Vertical land movement contributes to its trend.

### 17.3 Computation and data exchange

- **Aliasing** — Misidentification of a frequency because the observation times cannot distinguish it from another frequency.
- **Civil time, DST, UTC** — Local clock time under a zone's rules, daylight saving time, and Coordinated Universal Time. The annual coefficients are indexed by UTC.
- **Condition number** — Ratio of largest to smallest singular value for a full-column-rank design in the Euclidean norm. A large value signals sensitivity of some combinations of coefficients.
- **Covariance** — Expected product of deviations from the respective means. Correlated errors in fitted sine and cosine coefficients affect the uncertainties in both amplitude and phase.
- **CRC-32** — A 32-bit cyclic redundancy check used for header error detection.
- **Exceedance** — Duration or fraction of elapsed time with predicted level strictly above a specified threshold.
- **Gram matrix** — Matrix of the inner products between all pairs of design columns. Off-diagonal entries measure their overlap on the actual sampling schedule.
- **Inference** — Estimation of an absent harmonic slot from prescribed amplitude ratios and the lags of known constituents.
- **Knot** — A nautical mile per hour when used for speed. In the integration algorithm a knot is a time–height pair joining adjacent segments.
- **Least squares** — Coefficient estimation by minimising the sum of squared residuals.
- **Offset station** — A subordinate location predicted from a linked reference station using time and level corrections.
- **Phase wrapping** — Reduction of angles modulo 360° or mapping a difference into the principal signed interval.
- **QR, TSQR, SVD** — Orthogonal–triangular factorisation, its tall-skinny block reduction, and singular value decomposition.
- **Rank** — Number of independent coefficient directions retained by the numerical solver. Full rank alone cannot ensure small uncertainty.
- **Rayleigh separation** — Approximate duration needed for two harmonic arguments to drift one full cycle apart.
- **Reference station** — Record with a directly usable harmonic solution, datum offset and time meridian.
- **RMS, RMSE, MAE** — Root mean square, root mean squared error and mean absolute error. State the comparison quantity and interval.
- **Spectral window** — Fourier transform of the weighted sampling pattern. Its value at a frequency difference governs how strongly the corresponding complex regressors overlap.
- **Stationarity** — In the weak sense, a time-invariant mean and covariance depending only on time separation. In tidal work, stability of the local response after known astronomical modulation is a separate modelling assumption.
- **TCD** — Tide Constituent Database, containing shared astronomical tables and typed station records.
- Time meridian $q$ — Fixed time displacement of the phase convention relative to Greenwich. It is independent of seasonal clock changes.
- **Unix time** — Elapsed model seconds since 1970-01-01 00:00:00 UTC.
- $d_e,m_e,b_e$ — Signed time addition, dimensionless multiplier and signed level addition for an event of type $e$.

## Chapter 18. References

Publication years identify the editions cited. The Portuguese annual tables are identified by their title-page imprint, with the prediction year and any different copyright year stated separately. Titles originally in Portuguese are rendered in English. The two Tide Levels Calculator citations identify the version of the implementation and data examined for this monograph.

### 18.1 Tidal theory, measurement and harmonic analysis

- Boon, J. D. (2004). *Secrets of the Tide. Tide and tidal current analysis and applications, storm surges and sea level trends*. Horwood Publishing, later Woodhead reprint.
- Cartwright, D. E. and Tayler, R. J. (1971). [New computations of the tide-generating potential](https://doi.org/10.1111/j.1365-246X.1971.tb01803.x). *Geophysical Journal of the Royal Astronomical Society*, 23(1), 45–73.
- Cartwright, D. E. and Edden, A. C. (1973). [Corrected tables of tidal harmonics](https://doi.org/10.1111/j.1365-246X.1973.tb03420.x). *Geophysical Journal of the Royal Astronomical Society*, 33(3), 253–264.
- Case, J. (2000). Understanding tides, from ancient beliefs to present-day solutions to the Laplace equations. Review of D. E. Cartwright's *Tides, a Scientific History*. *SIAM News*, 33(2).
- Codiga, D. L. (2011). [Unified tidal analysis and prediction using the UTide MATLAB functions](https://www.po.gso.uri.edu/~codiga/utide/2011Codiga-UTide-Report.pdf). Technical Report 2011-01, Graduate School of Oceanography, University of Rhode Island, Narragansett. Methodological reference for the independent analysis.
- Doodson, A. T. (1921). [The harmonic development of the tide-generating potential](https://doi.org/10.1098/rspa.1921.0088). *Proceedings of the Royal Society of London, Series A*, 100, 305–329. [Hydrographic Review reprint](https://journals.lib.unb.ca/index.php/ihr/article/view/26780).
- Egbert, G. D. and Ray, R. D. (2000). [Significant dissipation of tidal energy in the deep ocean inferred from satellite altimeter data](https://doi.org/10.1038/35015531). *Nature*, 405, 775–778.
- Egbert, G. D. and Erofeeva, S. Y. (2002). [Efficient inverse modeling of barotropic ocean tides](https://journals.ametsoc.org/view/journals/atot/19/2/1520-0426_2002_019_0183_eimobo_2_0_co_2.xml). *Journal of Atmospheric and Oceanic Technology*, 19(2), 183–204.
- Foreman, M. G. G., Cherniawsky, J. Y. and Ballantyne, V. A. (2009). [Versatile harmonic tidal analysis: improvements and applications](https://doi.org/10.1175/2008JTECHO615.1). *Journal of Atmospheric and Oceanic Technology*, 26(4), 806–817.
- Friedrichs, C. T. and Aubrey, D. G. (1988). [Non-linear tidal distortion in shallow well-mixed estuaries: a synthesis](https://doi.org/10.1016/0272-7714%2888%2990082-0). *Estuarine, Coastal and Shelf Science*, 27(5), 521–545.
- Garrett, C. and Kunze, E. (2007). [Internal tide generation in the deep ocean](https://doi.org/10.1146/annurev.fluid.39.050905.110227). *Annual Review of Fluid Mechanics*, 39, 57–87.
- Gerkema, T. (2019). [An Introduction to Tides](https://doi.org/10.1017/9781316998793). Cambridge University Press, Cambridge.
- Godin, G. (1972). *The Analysis of Tides*. Liverpool University Press, Liverpool.
- Haigh, I. D., Eliot, M. and Pattiaratchi, C. (2011). [Global influences of the 18.61 year nodal cycle and 8.85 year cycle of lunar perigee on high tidal levels](https://doi.org/10.1029/2010JC006645). *Journal of Geophysical Research, Oceans*, 116, C06025.
- Haigh, I. D. et al. (2020). [The tides they are a-changin’: a comprehensive review of past and future nonastronomical changes in tides, their driving mechanisms, and future implications](https://doi.org/10.1029/2018RG000636). *Reviews of Geophysics*, 58(1), e2018RG000636.
- Hicks, S. D. (2006). *Understanding Tides*. National Ocean Service, Center for Operational Oceanographic Products and Services, December.
- Horsburgh, K. J. and Wilson, C. (2007). [Tide-surge interaction and its role in the distribution of surge residuals in the North Sea](https://doi.org/10.1029/2006JC004033). *Journal of Geophysical Research, Oceans*, 112, C08003.
- Intergovernmental Oceanographic Commission (1985). *Manual on Sea Level Measurement and Interpretation*, vol. I, Basic Procedures. UNESCO, Manuals and Guides 14.
- Intergovernmental Oceanographic Commission (1994). *Manual on Sea Level Measurement and Interpretation*, vol. II, Emerging Technologies. UNESCO, Manuals and Guides 14.
- Intergovernmental Oceanographic Commission (2002). *Manual on Sea Level Measurement and Interpretation*, vol. III, Reappraisals and Recommendations as of the Year 2000. UNESCO, Manuals and Guides 14.
- International Hydrographic Organization (2005). [Manual on Hydrography](https://iho.int/capacity-building-publications), C-13, first edition with corrections to February 2011, chapter 5, Water Levels and Flow.
- International Hydrographic Organization (2006). *Harmonic Constants Product Specification. Harmonic Constituents with Nodal Corrections*, edition 1.0, November.
- Matte, P., Jay, D. A. and Zaron, E. D. (2013). [Adaptation of classical tidal harmonic analysis to nonstationary tides, with application to river tides](https://doi.org/10.1175/JTECH-D-12-00016.1). *Journal of Atmospheric and Oceanic Technology*, 30(3), 569–589.
- McCully, J. G. (2006). *Beyond the Moon. A Conversational, Common Sense Guide to Understanding the Tides*. World Scientific.
- Munk, W. H. and Cartwright, D. E. (1966). [Tidal spectroscopy and prediction](https://doi.org/10.1098/rsta.1966.0024). *Philosophical Transactions of the Royal Society of London, Series A*, 259, 533–581.
- National Oceanic and Atmospheric Administration (2000a). *Tidal Datums and Their Applications*. National Ocean Service, Special Publication NOS CO-OPS 1, June.
- National Oceanic and Atmospheric Administration (2000b). *Tide and Current Glossary*. National Ocean Service, Silver Spring, January.
- National Oceanic and Atmospheric Administration (2003). [Computational Techniques for Tidal Datums Handbook](https://www.tidesandcurrents.noaa.gov/publications/Computational_Techniques_for_Tidal_Datums_handbook.pdf). Special Publication NOS CO-OPS 2, September. See also the [operational datum definitions](https://tidesandcurrents.noaa.gov/datum_options.html).
- Parker, B. B. (2007). [Tidal Analysis and Prediction](https://www.tidesandcurrents.noaa.gov/publications/Tidal_Analysis_and_Predictions.pdf). NOAA Special Publication NOS CO-OPS 3, July.
- Pawlowicz, R., Beardsley, B. and Lentz, S. (2002). [Classical tidal harmonic analysis including error estimates in MATLAB using T_TIDE](https://doi.org/10.1016/S0098-3004%2802%2900013-4). *Computers & Geosciences*, 28, 929–937.
- Pugh, D. and Woodworth, P. (2014). [Sea-Level Science: Understanding Tides, Surges, Tsunamis and Mean Sea-Level Changes](https://doi.org/10.1017/CBO9781139235778). Cambridge University Press, Cambridge.
- Schureman, P. (1958). [Manual of Harmonic Analysis and Prediction of Tides](https://tidesandcurrents.noaa.gov/publications/SpecialPubNo98.pdf). U.S. Coast and Geodetic Survey, Special Publication 98. Revised 1940 edition, reprinted with corrections.
- Simon, B. (2013). *Coastal Tides*, with the participation of J. Gonella. Institut océanographique, Fondation Albert Ier, Prince de Monaco. ISBN 978-2-903581-83-1.
- Simon, B. and Page, J. (2017). *Tidal Constituents*. Standard list prepared for the IHO Tidal Committee, subsequently the Tide, Water Level and Current Working Group, updated 8 May.
- Weis, P., Thomas, M. and Sündermann, J. (2008). [Broad frequency tidal dynamics simulated by a high-resolution global ocean tide model forced by ephemerides](https://doi.org/10.1029/2007JC004556). *Journal of Geophysical Research, Oceans*, 113, C10029.
- Williams, J., Horsburgh, K. J., Williams, J. A. and Proctor, R. N. F. (2016). [Tide and skew surge independence: new insights for flood risk](https://doi.org/10.1002/2016GL069522). *Geophysical Research Letters*, 43, 6410–6417.
- Woodworth, P. L. (2020). Tide prediction machines at the Liverpool Tidal Institute. *History of Geo- and Space Sciences*, 11, 15–29. doi:10.5194/hgss-11-15-2020.
- Zetler, B. D. (1982). *Computer Applications to Tides in the National Ocean Survey*. Supplement to Special Publication 98, U.S. National Ocean Survey, January.

### 18.2 Portuguese hydrography, geodesy and regional case studies

- Antunes, C. (2008). *Relationships between tidal references in the Tagus estuary*. Faculty of Sciences, University of Lisbon, geodetic reference diagram.
- Antunes, C. (2010). Monitoring mean sea-level variation. First Hydrographic Engineering Meeting, Lisbon.
- Antunes, C. (2011). Monitoring sea level change at Cascais tide gauge. *Journal of Coastal Research*, Special Issue 64, ICS proceedings. Related national presentation on present mean-level variation at Cascais.
- Antunes, C. (2012). Implications of rising mean sea level for the revision of vertical reference systems. Third National Meeting on Applied Geodesy, LNEC.
- Antunes, C. (2014a). Extreme events and sea-level variation. Third Hydrographic Engineering Meeting, Lisbon.
- Antunes, C. (2014b). Rising mean sea level and the need to revise vertical references. Third Hydrographic Engineering Meeting, Lisbon.
- Antunes, C. (2016). Mean sea-level rise at Cascais, a revision of the current rate. Fourth Hydrographic Engineering Meeting, Lisbon.
- Antunes, C. (2019). [Assessment of sea level rise at west coast of Portugal mainland and its projection for the 21st century](https://doi.org/10.3390/jmse7030061). *Journal of Marine Science and Engineering*, 7, 61. Companion plot of monthly Cascais means and the ten-year moving average, February.
- Antunes, C. and Godinho, J. M. (2011). [Study of harmonic tidal analysis applied to the Cascais tide gauge](https://webpages.ciencias.ulisboa.pt/~cmantunes/artigos/CNCG2011_Artigo_Analise%20da%20mare_CA_.pdf). Seventh National Conference on Cartography and Geodesy, Porto.
- Antunes, C., Luís, J. and Matias, L. (2010). *Meteotsunami in southern Portugal, 6–7 July 2010*. University of Lisbon and University of Algarve, event report.
- Antunes, C., Rocha, C. and Catita, C. (2019). [Coastal flood assessment due to sea level rise and extreme storm events, a case study of the Atlantic coast of Portugal's mainland](https://doi.org/10.3390/geosciences9050239). *Geosciences*, 9, 239.
- Antunes, V. F. C. (2012). On the metal plates with embossed figures in the lower district of Viana do Castelo. Vol. 46, 195–234.
- Faculty of Sciences, University of Lisbon (2024). *Tide predictions and characteristic levels for the principal ports of Portugal*. Geospatial Engineering, DEGGE and Instituto Dom Luiz.
- Godinho, J. R. P. M. (2011). *Temporal variation of the principal harmonic constituents of the Cascais tide*. Master's thesis in Geographical Engineering, Faculty of Sciences, University of Lisbon.
- University of Hawaii Sea Level Center (2026). [JASL/UHSLC research quality hourly tide gauge data](https://uhslc.soest.hawaii.edu/erddap/tabledap/global_hourly_rqds.html). Stations 209 (Cascais, series 209a) and 215 (Angra do Heroísmo). Data accessed in December 2026.
- Instituto Hidrográfico (1973). *Tide tables for Portuguese ports for 1974*. Lisbon.
- Instituto Hidrográfico (2012). *Tide tables for 2013*, vol. I, Portugal. Lisbon. Cited source of the distributed subordinate corrections. Companion vol. II.
- Instituto Hidrográfico (2026). *Tide tables for 2026*, vol. I, Portugal. Lisbon.
- Instituto Hidrográfico (2027). *Tide tables for 2027*, vol. I, Portugal. PN40, Lisbon, copyright 2026. Companion vol. II.
- Martins, L. and Reis, J. (2007). Mean level, tide and harmonic analysis. Fifth Portuguese Conference on Coastal and Port Engineering, Lisbon.
- Martins, L., Serpa, M. and Reis, J. M. (2004). [Method of renewing harmonic constants at the Hydrographic Institute](https://www.hidrografico.pt/documents/413/20041201_Hidromar_85.pdf#page=12). *Hidromar*, 85, December.
- Martins, L., Serpa, M. and Reis, J. M. (2005). [Renewal of harmonic constants, criteria and procedures used at the Hydrographic Institute](https://www.hidrografico.pt/documents/494/20050101_Anais_IH_17.pdf#page=61). *Anais do Instituto Hidrográfico*, 17, 2003–2004 issue, copyright 2005.
- Mendes, V. B., Barbosa, S. M. and Carinhas, D. (2020). [Vertical land motion in the Iberian Atlantic coast and its implications for sea level change evaluation](https://doi.org/10.1515/jag-2020-0012). *Journal of Applied Geodesy*, 14(3), 361–378.
- Reis, J. M. and Martins, L. (2005). Characterising the tide of a port. Fourth Portuguese Conference on Coastal and Port Engineering, Angra do Heroísmo.
- Rocha, C., Antunes, C. and Catita, C. (2016). Study and analysis of coastal vulnerability under sea-level rise scenarios. Fourth Hydrographic Engineering Meeting, Lisbon.
- Rocha, C., Antunes, C. and Catita, C. (2020). [Coastal vulnerability assessment due to sea level rise, the case study of the Atlantic coast of mainland Portugal](https://doi.org/10.3390/w12020360). *Water*, 12, 360.
- Sousa, M., Antunes, C. and Catita, C. (2016). Vulnerability of Lisbon's waterfront to flooding due to rising sea level. Fourth Hydrographic Engineering Meeting, Lisbon.
- Vieira, R., Antunes, C. and Taborda, R. (2012). Characterisation of meteorological surge at Cascais over the preceding 50 years. Second Hydrographic Engineering Meeting, Lisbon.

### 18.3 Software, formats and reproducibility sources

- Depner, J. C. (2003). *Draft format for the Oceanographic and Atmospheric Master Library Tide Constituent Database*. U.S. Naval Oceanographic Office, 6 June. Historical design document.
- Flater, D. (1997). *Congen and libcongen*. Astronomical constituent generation software, version 1.7.
- Flater, D. (1998). *Harmgen*. Version 3.1.3. See the [harmonic data documentation](https://flaterco.com/xtide/harmonics.html).
- Flater, D. and contributors (2025). [XTide release history](https://flaterco.com/xtide/changelog.html), version 2.15.6, 16 June. See the [design notes](https://flaterco.com/xtide/design.html) and [command documentation](https://flaterco.com/xtide/xtide.html).
- Flater, D. and contributors (2026). [XTide 2.16 release](https://flaterco.com/xtide/news.html), 20 January. See the [upstream contributors](https://flaterco.com/xtide/credits.html).
- Internet Assigned Numbers Authority (2026). [Time Zone Database releases](https://www.iana.org/time-zones/releases), edition 2026b, 22 April. Zone rules used by the prediction applications.
- PFM Software and Flater, D. (2015). [Tide Constituent Database and libtcd interface](https://flaterco.com/xtide/libtcd.html), version 2.2.7, 9 August.

### 18.4 Technical documentation and cartographic data

- Free Software Foundation. [GNU GPL version 3 or later](https://www.gnu.org/licenses/gpl-3.0.html). See also the [GNU licence directory](http://www.gnu.org/licenses/).
- [Natural Earth](https://www.naturalearthdata.com/). Land polygons at 1:10 million scale used by the station editor.
- [MSYS2](https://www.msys2.org/) project. [Environments](https://www.msys2.org/docs/environments/), [system updates](https://www.msys2.org/docs/updating/), [UCRT64 Rust](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-rust) and [UCRT64 GCC](https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-gcc). Continuously maintained technical references.
- Rust project. [The rustc book, code-generation options](https://doc.rust-lang.org/stable/rustc/codegen-options/). Continuously maintained reference for the compiler options in the Windows build.

### 18.5 Atmospheric data

- Copernicus Climate Change Service. [ERA5 mean sea-level pressure](https://doi.org/10.24381/cds.adbb2d47), retrieved through [Open-Meteo](https://open-meteo.com/). Hourly pressure at 38.75° N, 9.50° W was used for the inverse-barometer correction of the historical Cascais record.

## Chapter 19. Licensing and original authorship

### 19.1 Original authors and maintainers

**David Flater and the other authors and contributors to XTide and its companion programs developed and maintained the original routines on which Tide Levels Calculator is based.** The Rust programs and both Portuguese browser calculators adapt these routines. The following credits refer to the original software.

- **XTide 2.** David Flater wrote and maintained the prediction software. The original XTide 2 copyright notice dates from 1998. The XTide contributor credits acknowledge, among others, Jan C. Depner for constituent inference, Geoffrey T. Dairiki for root finding, John Thorstensen for the solar and lunar calculations and Jack Greenbaum for the original SVG support. The central harmonic prediction method follows Schureman(1958).
- **Congen and Harmgen.** David Flater developed Congen and libcongen for astronomical constituent generation and Harmgen for the estimation of harmonic constants. Flater(1997) credits Edward P. Wallner for guidance and spherical trigonometry routines. Flater(1998) acknowledges the assistance of Charles Read and Björn Brill in developing Harmgen.
- **Tide Constituent Database and tideEditor.** Jan C. Depner designed the TCD format and schema and wrote the original libtcd library, tcd-utils programs and tideEditor. David Flater subsequently maintained these components. Egil Kvaleberg contributed the Qt 5 migration and other additions to tideEditor. The TCD and libtcd documentation describes the database design and its history.

### 19.2 Scope of the licence

The XTide, Congen, Harmgen and tideEditor routines and their adaptations in this project are distributed under the GNU General Public License, version 3, or any later version at the recipient's option (`GPL-3.0-or-later`). This includes the XTide prediction routines adapted for `tide_portugal.html` and `tide_kelvin.html`. The Three.js library embedded in `tide_kelvin.html` and `tide_machine.html` carries its own MIT licence notice.

The original TCD format and schema, libtcd library and tcd-utils programs are in the public domain. They retain that status. The harmonic constants, station records and subordinate corrections carry their own terms of use. The software licence does not alter those data restrictions.

### 19.3 GNU General Public License notice

> This program is free software: you can redistribute it and/or modify
> it under the terms of the GNU General Public License as published by
> the Free Software Foundation, either version 3 of the License, or
> (at your option) any later version.
>
> This program is distributed in the hope that it will be useful,
> but WITHOUT ANY WARRANTY; without even the implied warranty of
> MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
> GNU General Public License for more details.
>
> You should have received a copy of the GNU General Public License
> along with this program.  If not, see the GNU licence directory in Section 18.4.
