// ============================================================================
// harmgen.rs
//
// Derive harmonic constants from dated water-level observations using
// constituent astronomy and least-squares fitting.
//
// The complete harmonic model is fitted by double-precision least squares using
// Congen astronomical arguments, annual equilibrium phases and nodal factors.
// Analytical trigonometric sums, stable sinc series and compensated gap corrections
// form regular-grid Gram matrices; shared direct phases, annual coefficient rotations and
// periodically re-anchored SIMD recurrences evaluate observation projections.
// Scaled, condition-screened Cholesky solves use iterative refinement and direct-
// basis certification. Difficult systems use blocked Householder TSQR, triangular
// factor merging, screened back-substitution and one-sided Jacobi SVD for minimum-
// norm solutions. Reduced angles, exact power-of-two scaling, compensated sums,
// fused multiply-add and hypot/atan2 conversion control roundoff without removing data.
//
// Credits and original licence:
// Original Harmgen: David Flater, copyright (C) 1998.
// Mathematical contributions: Charles Read and Björn Brill.
// Includes a Rust adaptation of Congen/libcongen by David Flater.
// David Flater website and upstream documentation: https://flaterco.com/xtide/
// Upstream downloads: https://flaterco.com/xtide/files.html
// Original package licence: GNU General Public License, version 3 or later
// (GPL-3.0-or-later). Full licence: https://www.gnu.org/licenses/gpl-3.0.html
// Public-domain components retain their original status.
// This file is a Rust adaptation, not an upstream release by those authors.
//
// Windows build (single standalone executable; no Cargo or external crates):
// Install the matching MSYS2 UCRT64 Rust and GCC toolchain. In Windows CMD,
// open this source folder and run (adjust C:\msys64 if installed elsewhere):
//   set "PATH=C:\msys64\ucrt64\bin;%PATH%"
//   rustc --edition=2021 --target x86_64-pc-windows-gnu -C linker=gcc -C opt-level=3 -C codegen-units=1 -C lto=fat -C target-cpu=native -C prefer-dynamic=no -C panic=unwind -C strip=symbols "harmgen.rs" -o "harmgen.exe"
// Only standard Windows system libraries are required at runtime; supply
// the input data needed by the program separately.
//
// Linux and macOS builds
// Run from this directory with rustc and a native linker installed
// (Xcode Command Line Tools on macOS). On x86 and x86_64, add
// -C target-feature=-fma to match compile.sh exactly.
//
//   case "$(uname -s)" in
//     Linux)  linker_warnings=-Wl,--fatal-warnings ;;
//     Darwin) linker_warnings=-Wl,-fatal_warnings ;;
//   esac
//   rustc --edition=2021 -D warnings -C "link-arg=$linker_warnings" \
//     -C opt-level=3 -C codegen-units=1 -C lto=fat -C target-cpu=native \
//     -C prefer-dynamic=no -C panic=unwind -C strip=symbols \
//     harmgen.rs -o harmgen
// ============================================================================

#![deny(unsafe_op_in_unsafe_fn, unreachable_pub)]

mod congen_core {
    use std::f64::consts::PI;
    const RAD: f64 = PI / 180.0;
    const DEG: f64 = 180.0 / PI;
    // Obliquity of the ecliptic and inclination of the lunar orbit, in degrees.
    const OMEGA: f64 = 23.0 + 27.0 / 60.0 + 8.26 / 3600.0;
    const INC: f64 = 5.0 + 8.0 / 60.0 + 43.3546 / 3600.0;

    /// Speed in degrees per hour, plus one equilibrium argument (degrees) and
    /// dimensionless nodal factor per year, starting with the first requested year.
    pub(super) struct Constituent {
        pub(super) name: String,
        pub(super) speed: f64,
        pub(super) equilibrium_argument: Vec<f64>,
        pub(super) f: Vec<f64>,
    }

    impl Constituent {
        fn new(name: String, speed: f64, first: u16, last: u16) -> Self {
            let years = usize::from(last - first) + 1;
            Self {
                name,
                speed,
                equilibrium_argument: Vec::with_capacity(years),
                f: Vec::with_capacity(years),
            }
        }
    }

    /// Unix seconds at midnight UTC on January 1 in the Gregorian calendar.
    pub(super) const fn start_year(year: u16) -> i64 {
        let y = year as i64 - 1;
        -62135596800 + y * 31536000 + (y / 4 - y / 100 + y / 400) * 86400
    }
    /// Average consecutive year boundaries so leap years contribute their extra day.
    fn mid_year(year: u16) -> i64 {
        (start_year(year) + start_year(year + 1)) / 2
    }
    /// Julian centuries of 36,525 days since noon on December 31, 1899.
    fn centuries(t: i64) -> f64 {
        (t + 2209032000) as f64 / 3155760000.0
    }
    /// Evaluate the six terms of the equilibrium argument or their rates per Julian century.
    /// The final term carries the constant phase offset and has zero derivative.
    fn v_terms(t: i64, derivative: bool) -> [f64; 6] {
        const C0: [f64; 6] = [
            0.0,
            270.0 + 26.0 / 60.0 + 14.72 / 3600.0,
            279.0 + 41.0 / 60.0 + 48.04 / 3600.0,
            334.0 + 19.0 / 60.0 + 40.87 / 3600.0,
            281.0 + 13.0 / 60.0 + 15.0 / 3600.0,
            1.0,
        ];
        const C1: [f64; 6] = [
            36525.0 * 360.0,
            1336.0 * 360.0 + 1108411.2 / 3600.0,
            129602768.13 / 3600.0,
            11.0 * 360.0 + 392515.94 / 3600.0,
            6189.03 / 3600.0,
            0.0,
        ];
        const C2: [f64; 6] = [
            0.0,
            9.09 / 3600.0,
            1.089 / 3600.0,
            -37.24 / 3600.0,
            1.63 / 3600.0,
            0.0,
        ];
        const C3: [f64; 6] = [
            0.0,
            0.0068 / 3600.0,
            0.0,
            -0.045 / 3600.0,
            0.012 / 3600.0,
            0.0,
        ];
        let t1 = centuries(t);
        let t2 = t1 * t1;
        std::array::from_fn(|i| {
            if derivative {
                C1[i] + 2.0 * t1 * C2[i] + 3.0 * t2 * C3[i]
            } else {
                C0[i] + t1 * C1[i] + t2 * C2[i] + t2 * t1 * C3[i]
            }
        })
    }
    /// Lunar node, lunar perigee and solar perigee terms used in the nodal corrections.
    fn midyear_terms(t: i64) -> [f64; 3] {
        const C0: [f64; 3] = [
            259.0 + 10.0 / 60.0 + 57.12 / 3600.0,
            334.0 + 19.0 / 60.0 + 40.87 / 3600.0,
            281.0 + 13.0 / 60.0 + 15.0 / 3600.0,
        ];
        const C1: [f64; 3] = [
            -(5.0 * 360.0 + 482912.63 / 3600.0),
            11.0 * 360.0 + 392515.94 / 3600.0,
            6189.03 / 3600.0,
        ];
        const C2: [f64; 3] = [7.58 / 3600.0, -37.24 / 3600.0, 1.63 / 3600.0];
        const C3: [f64; 3] = [0.008 / 3600.0, -0.045 / 3600.0, 0.012 / 3600.0];
        let t1 = centuries(t);
        let t2 = t1 * t1;
        std::array::from_fn(|i| C0[i] + t1 * C1[i] + t2 * C2[i] + t2 * t1 * C3[i])
    }
    /// Keep astronomical arguments in degrees until the trigonometric operation.
    fn sind(x: f64) -> f64 {
        (x * RAD).sin()
    }
    fn cosd(x: f64) -> f64 {
        (x * RAD).cos()
    }
    fn tand(x: f64) -> f64 {
        (x * RAD).tan()
    }
    fn atan2d(y: f64, x: f64) -> f64 {
        y.atan2(x) * DEG
    }
    fn cos_i(n: f64) -> f64 {
        cosd(OMEGA) * cosd(INC) - sind(OMEGA) * sind(INC) * cosd(n)
    }
    fn sin_i(n: f64) -> f64 {
        let t = cos_i(n);
        (1.0 - t * t).sqrt()
    }
    fn sin_nu(n: f64) -> f64 {
        sind(INC) * sind(n) / sin_i(n)
    }
    fn cos_nu(n: f64) -> f64 {
        let t = sin_nu(n);
        (1.0 - t * t).sqrt()
    }
    fn inclination(n: f64) -> f64 {
        DEG * cos_i(n).acos()
    }
    fn nu(n: f64) -> f64 {
        DEG * sin_nu(n).asin()
    }
    fn xi(n: f64) -> f64 {
        n - atan2d(
            sind(OMEGA) * sind(n) / sin_i(n),
            cosd(n) * cos_nu(n) + sind(n) * sin_nu(n) * cosd(OMEGA),
        )
    }
    fn nu_prime(n: f64) -> f64 {
        let t = sind(inclination(n) * 2.0);
        atan2d(t * sin_nu(n), t * cos_nu(n) + 0.3347)
    }
    fn twice_nu_double_prime(n: f64) -> f64 {
        let mut t = sin_i(n);
        let t2 = nu(n) * 2.0;
        t *= t;
        atan2d(t * sind(t2), t * cosd(t2) + 0.0727)
    }
    fn q(p: f64) -> f64 {
        atan2d(0.483 * sind(p), cosd(p))
    }
    fn qa(p: f64) -> f64 {
        1.0 / (2.31 + 1.435 * cosd(2.0 * p)).sqrt()
    }
    fn r(p: f64, i: f64) -> f64 {
        let c = 1.0 / tand(i / 2.0);
        atan2d(sind(2.0 * p), c * c / 6.0 - cosd(2.0 * p))
    }
    fn ra(p: f64, i: f64) -> f64 {
        let mut t = tand(i / 2.0);
        t *= t;
        1.0 / (1.0 - 12.0 * t * cosd(2.0 * p) + 36.0 * t * t).sqrt()
    }
    /// Select the nodal amplitude formula by its input code. Unknown codes reject the definition.
    fn factor(formula: u8, i: f64, p: f64, n: f64) -> Option<f64> {
        Some(match formula {
            1 => 1.0,
            73 => {
                let t = sind(i);
                (2.0 / 3.0 - t * t) / 0.5021
            }
            74 => {
                let t = sind(i);
                t * t / 0.1578
            }
            75 => {
                let t = cosd(i / 2.0);
                sind(i) * t * t / 0.38
            }
            76 => sind(2.0 * i) / 0.7214,
            77 => {
                let t = sind(i / 2.0);
                sind(i) * t * t / 0.0164
            }
            78 => {
                let mut t = cosd(i / 2.0);
                t *= t;
                t * t / 0.9154
            }
            79 => {
                let t = sind(i);
                t * t / 0.1565
            }
            144 => {
                let mut s = sind(i / 2.0);
                s *= s;
                let c = cosd(i / 2.0);
                (1.0 - 10.0 * s + 15.0 * s * s) * c * c / 0.5873
            }
            149 => cosd(i / 2.0).powf(6.0) / 0.8758,
            206 => factor(75, i, p, n)? / qa(p),
            215 => factor(78, i, p, n)? / ra(p, i),
            227 => {
                let t = sind(2.0 * i);
                (0.8965 * t * t + 0.6001 * t * cosd(n) + 0.1006).sqrt()
            }
            235 => {
                let mut t = sind(i);
                t *= t;
                (19.0444 * t * t + 2.7702 * t * cosd(2.0 * n) + 0.0981).sqrt()
            }
            _ => return None,
        })
    }
    /// Format a phase in degrees, displaying values that round to 360 as zero.
    pub(super) fn normalize(mut degrees: f64, decimals: usize) -> String {
        degrees %= 360.0;
        if degrees < 0.0 {
            degrees += 360.0;
        }
        let mut s = format!(
            "{:width$.precision$}",
            degrees.abs(),
            width = 4 + decimals,
            precision = decimals
        );
        if s.starts_with("36") {
            s.replace_range(..2, "  ");
        }
        s
    }

    fn dot<const N: usize>(a: [f64; N], b: [f64; N]) -> f64 {
        let mut s = a[N - 1] * b[N - 1];
        for i in (0..N - 1).rev() {
            s += a[i] * b[i];
        }
        s
    }
    /// Evaluate the speed at the chosen epoch and combine each year's initial
    /// astronomical argument with its midyear nodal correction.
    fn basic(
        name: String,
        v: [f64; 6],
        u: [f64; 7],
        formula: u8,
        first: u16,
        last: u16,
        epoch: u16,
    ) -> Option<Constituent> {
        let speeds = v_terms(start_year(epoch), true);
        // A Julian century contains 876,600 hours. The perigee term also contributes to speed.
        let speed = (dot(speeds, v) + speeds[3] * u[4]) / 876600.0;
        let mut c = Constituent::new(name, speed, first, last);
        for year in first..=last {
            let m = midyear_terms(mid_year(year));
            let n = m[0];
            let i = inclination(n);
            let x = xi(n);
            let nn = nu(n);
            let p = m[1] - x;
            let qt = q(p);
            let terms = [
                x,
                nn,
                nu_prime(n),
                twice_nu_double_prime(n),
                qt,
                r(p, i),
                p - qt,
            ];
            c.equilibrium_argument
                .push(dot(v_terms(start_year(year), false), v) + dot(terms, u));
            c.f.push(factor(formula, i, p, nn)?);
        }
        Some(c)
    }
    /// Relative amplitude and phase coefficients for a Doodson satellite term.
    struct Satellite {
        p: f64,
        n: f64,
        p1: f64,
        alpha: f64,
        r: f64,
    }
    /// Sum the satellite vectors with the principal term. The resultant angle
    /// corrects the phase and its magnitude supplies the nodal factor.
    fn doodson(
        name: String,
        v: [f64; 6],
        satellites: &[Satellite],
        first: u16,
        last: u16,
        epoch: u16,
    ) -> Constituent {
        let speed = dot(v_terms(start_year(epoch), true), v) / 876600.0;
        let mut c = Constituent::new(name, speed, first, last);
        for y in first..=last {
            let m = midyear_terms(mid_year(y));
            // Start with a unit vector along the real axis for the principal term.
            let mut cs = 1.0;
            let mut ss = 0.0;
            for s in satellites {
                let angle = s.p * m[1] + s.n * m[0] + s.p1 * m[2] + s.alpha;
                cs += s.r * cosd(angle);
                ss += s.r * sind(angle);
            }
            c.equilibrium_argument
                .push(dot(v_terms(start_year(y), false), v) + atan2d(ss, cs));
            c.f.push((ss * ss + cs * cs).sqrt());
        }
        c
    }
    /// The thirteen positions correspond to the coefficients of a Compound definition.
    fn bases(first: u16, last: u16, epoch: u16) -> Vec<Constituent> {
        let definitions: [([f64; 6], [f64; 7], u8); 13] = [
            (
                [1., -2., 1., 0., 0., 90.],
                [2., -1., 0., 0., 0., 0., 0.],
                75,
            ),
            (
                [1., 0., 1., 0., 0., -90.],
                [0., 0., -1., 0., 0., 0., 0.],
                227,
            ),
            ([1., 0., -1., 0., 0., 90.], [0., 0., 0., 0., 0., 0., 0.], 1),
            ([2., -2., 2., 0., 0., 0.], [2., -2., 0., 0., 0., 0., 0.], 78),
            ([2., 0., 0., 0., 0., 0.], [0., 0., 0., 0., 0., 0., 0.], 1),
            ([2., -3., 2., 1., 0., 0.], [2., -2., 0., 0., 0., 0., 0.], 78),
            (
                [2., -1., 2., -1., 0., 180.],
                [2., -2., 0., 0., 0., -1., 0.],
                215,
            ),
            ([2., 0., 2., 0., 0., 0.], [0., 0., 0., -1., 0., 0., 0.], 235),
            (
                [1., -3., 1., 1., 0., 90.],
                [2., -1., 0., 0., 0., 0., 0.],
                75,
            ),
            (
                [2., -3., 4., -1., 0., 0.],
                [2., -2., 0., 0., 0., 0., 0.],
                78,
            ),
            ([1., 0., 0., 0., 0., 0.], [0., 0., 0., 0., 0., 0., 0.], 1),
            (
                [1., -1., 1., 1., 0., -90.],
                [0., -1., 0., 0., 0., 0., -1.],
                206,
            ),
            (
                [2., -1., 0., 1., 0., 180.],
                [2., -2., 0., 0., 0., 0., 0.],
                78,
            ),
        ];
        definitions
            .into_iter()
            .map(|(v, u, f)| basic(String::new(), v, u, f, first, last, epoch).unwrap())
            .collect()
    }
    /// Track a byte position within one input line so numeric prefixes and
    /// trailing markers can be read separately.
    struct Scanner<'a> {
        s: &'a str,
        pos: usize,
        eof: bool,
    }
    impl<'a> Scanner<'a> {
        fn new(s: &'a str) -> Self {
            Self {
                s,
                pos: 0,
                eof: false,
            }
        }
        fn skip(&mut self) {
            while self.pos < self.s.len() && self.s.as_bytes()[self.pos].is_ascii_whitespace() {
                self.pos += 1;
            }
            if self.pos == self.s.len() {
                self.eof = true;
            }
        }
        fn word(&mut self) -> Option<&'a str> {
            self.skip();
            let p = self.pos;
            if self.eof {
                return None;
            }
            while self.pos < self.s.len() && !self.s.as_bytes()[self.pos].is_ascii_whitespace() {
                self.pos += 1;
            }
            self.eof = self.pos == self.s.len();
            Some(&self.s[p..self.pos])
        }
        /// Read a finite decimal prefix, including an optional exponent. Leave
        /// any following marker for the caller to interpret.
        fn number(&mut self) -> Option<f64> {
            self.skip();
            if self.eof {
                return None;
            }
            let p = self.pos;
            let b = self.s.as_bytes();
            if matches!(b[self.pos], b'+' | b'-') {
                self.pos += 1;
            }
            let mut digits = 0;
            while self.pos < b.len() && b[self.pos].is_ascii_digit() {
                self.pos += 1;
                digits += 1;
            }
            if self.pos < b.len() && b[self.pos] == b'.' {
                self.pos += 1;
                while self.pos < b.len() && b[self.pos].is_ascii_digit() {
                    self.pos += 1;
                    digits += 1;
                }
            }
            if digits == 0 {
                return None;
            }
            if self.pos < b.len() && matches!(b[self.pos], b'e' | b'E') {
                self.pos += 1;
                if self.pos < b.len() && matches!(b[self.pos], b'+' | b'-') {
                    self.pos += 1;
                }
                let ep = self.pos;
                while self.pos < b.len() && b[self.pos].is_ascii_digit() {
                    self.pos += 1;
                }
                if self.pos == ep {
                    self.eof = self.pos == b.len();
                    return None;
                }
            }
            self.eof = self.pos == b.len();
            let x = self.s[p..self.pos].parse::<f64>().ok()?;
            if x.is_finite() {
                Some(x)
            } else {
                None
            }
        }
        /// Accept a comment marker attached directly to the last numeric token.
        fn numeric_word(&mut self) -> Option<&'a str> {
            let word = self.word()?;
            if let Some((number, _)) = word.split_once('#') {
                self.pos = self.s.len();
                self.eof = true;
                Some(number)
            } else {
                Some(word)
            }
        }
        fn coefficients<const N: usize>(&mut self, line: usize) -> Result<[f64; N], usize> {
            let mut values = [0.0; N];
            for v in &mut values {
                *v = self.number().ok_or(line)?;
                if self.eof {
                    return Err(line);
                }
            }
            Ok(values)
        }

        fn unsigned(&mut self) -> Option<u32> {
            self.numeric_word()?.parse().ok()
        }
    }
    /// Expand the three legacy definition formats in input order. Errors identify
    /// the one-based source line, including continuation lines for satellites.
    pub(super) fn parse_legacy_input(
        input: &str,
        first_year: u16,
        last_year: u16,
        epoch: u16,
    ) -> Result<Vec<Constituent>, usize> {
        if first_year == 0
            || first_year > last_year
            || last_year > 4000
            || epoch == 0
            || epoch > 4000
        {
            return Err(1);
        }
        let mut lines = input
            .split_inclusive('\n')
            .map(|line| match line.strip_suffix('\n') {
                Some(s) => s.strip_suffix('\r').unwrap_or(s),
                None => line,
            })
            .enumerate();
        let mut result = Vec::new();
        let mut compound_bases: Option<Vec<Constituent>> = None;
        while let Some((line_idx, line)) = lines.next() {
            let mut line_no = line_idx + 1;
            let line = line.trim_start();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut s = Scanner::new(line);
            let name = s.word().ok_or(line_no)?.to_owned();
            let kind = s.word().ok_or(line_no)?;
            if s.eof {
                return Err(line_no);
            }
            match kind {
                "Basic" => {
                    let v = s.coefficients::<6>(line_no)?;
                    let mut u = [0.; 7];
                    u[..6].copy_from_slice(&s.coefficients::<6>(line_no)?);
                    let formula =
                        u8::try_from(s.unsigned().ok_or(line_no)?).map_err(|_| line_no)?;
                    result.push(
                        basic(name, v, u, formula, first_year, last_year, epoch).ok_or(line_no)?,
                    );
                }
                "Compound" => {
                    let mut coeff = [0.; 13];
                    for c in &mut coeff {
                        s.skip();
                        if s.eof || s.s[s.pos..].starts_with('#') {
                            break;
                        }
                        let value = s
                            .numeric_word()
                            .ok_or(line_no)?
                            .parse::<f64>()
                            .map_err(|_| line_no)?;
                        if !value.is_finite() {
                            return Err(line_no);
                        }
                        *c = value;
                    }
                    s.skip();
                    if !s.eof && !s.s[s.pos..].starts_with('#') {
                        return Err(line_no);
                    }
                    // All compound definitions share the same
                    // base calculations for this year range.
                    let bases =
                        compound_bases.get_or_insert_with(|| bases(first_year, last_year, epoch));
                    let mut c = Constituent {
                        name,
                        speed: 0.,
                        equilibrium_argument: vec![0.; (last_year - first_year + 1) as usize],
                        f: vec![1.; (last_year - first_year + 1) as usize],
                    };
                    // Speeds and phases use signed coefficients. Amplitude factors multiply
                    // with the absolute powers, even for terms subtracted from the phase.
                    for (x, b) in coeff.iter().zip(bases.iter()) {
                        c.speed += b.speed * x;
                        for j in 0..c.f.len() {
                            c.equilibrium_argument[j] += b.equilibrium_argument[j] * x;
                            c.f[j] *= b.f[j].powf(x.abs());
                        }
                    }
                    result.push(c);
                }
                "Doodson" => {
                    let v = s.coefficients::<6>(line_no)?;
                    let ns = s.unsigned().ok_or(line_no)?;
                    let mut satellites = Vec::new();
                    for _ in 0..ns {
                        // A satellite can start on the next line.
                        // Its remaining fields stay together.
                        let dp = loop {
                            if s.eof {
                                let (idx, line) = lines.next().ok_or(line_no + 1)?;
                                line_no = idx + 1;
                                s = Scanner::new(line);
                            }
                            if let Some(x) = s.number() {
                                break x;
                            } else if !s.eof {
                                return Err(line_no);
                            }
                        };
                        let dn = s.number().ok_or(line_no)?;
                        if s.eof {
                            return Err(line_no);
                        }
                        let dp1 = s.number().ok_or(line_no)?;
                        if s.eof {
                            return Err(line_no);
                        }
                        let alpha = s.number().ok_or(line_no)?;
                        if s.eof {
                            return Err(line_no);
                        }
                        let raw = s.word().ok_or(line_no)?;
                        let ratio = Scanner::new(raw).number().ok_or(line_no)?;
                        // Consume entries marked R without including them in the vector sum.
                        if !raw.contains('R') {
                            // Reverse the node convention and convert
                            // the phase from turns to degrees.
                            satellites.push(Satellite {
                                p: dp,
                                n: -dn,
                                p1: dp1,
                                alpha: alpha * 360.0,
                                r: ratio,
                            });
                        }
                    }
                    result.push(doodson(name, v, &satellites, first_year, last_year, epoch));
                }
                _ => return Err(line_no),
            }
        }
        Ok(result)
    }
}

mod fitting {
    use super::{year_of, Observation};
    use std::collections::BTreeMap;
    use std::f64::consts::{PI, TAU};
    use std::sync::{mpsc, Arc};

    const RESET: usize = 256;
    const MIN_RUN: usize = 32;
    const MAX_GRAM_CONDITION: f64 = 10_000.0;

    /// Store the sine and cosine of each annual phase alongside the nodal multiplier.
    pub(super) struct YearModel {
        pub(super) start: i64,
        pub(super) phase: Vec<(f64, f64)>,
        pub(super) factor: Vec<f64>,
    }
    /// Constituent speeds are in degrees per hour. Year indices are relative to `first_year`.
    pub(super) struct Model {
        pub(super) first_year: u16,
        pub(super) speed: Vec<f64>,
        pub(super) years: Vec<YearModel>,
    }
    /// The mean level comes first, followed by a cosine and sine coefficient for each term.
    pub(super) struct Fit {
        pub(super) coefficients: Vec<f64>,
        pub(super) rank: usize,
        pub(super) rms: f64,
        pub(super) solver: &'static str,
        pub(super) workers: usize,
    }

    /// Accumulate the low-order part lost to rounding, accounting for either addend being larger.
    #[inline]
    fn add_compensated(sum: &mut f64, error: &mut f64, value: f64) {
        let current = *sum;
        let next = current + value;
        *error += if current.abs() >= value.abs() {
            (current - next) + value
        } else {
            (value - next) + current
        };
        *sum = next;
    }

    #[derive(Default)]
    struct ScalarSum {
        value: f64,
        error: f64,
    }
    impl ScalarSum {
        #[inline]
        fn add(&mut self, value: f64) {
            add_compensated(&mut self.value, &mut self.error, value);
        }
        fn total(self) -> f64 {
            self.value + self.error
        }
    }

    fn compensated_sum(values: &[f64]) -> f64 {
        let mut sum = ScalarSum::default();
        for &value in values {
            sum.add(value);
        }
        sum.total()
    }

    /// Independent compensated sums for the entries of a matrix or vector.
    struct Sum {
        value: Vec<f64>,
        error: Vec<f64>,
    }
    impl Sum {
        fn new(n: usize) -> Self {
            Self {
                value: vec![0.0; n],
                error: vec![0.0; n],
            }
        }
        fn add(&mut self, i: usize, x: f64) {
            add_compensated(&mut self.value[i], &mut self.error[i], x);
        }
        /// Carry the worker's rounding corrections into the merged result.
        fn merge(&mut self, other: Self) {
            for (i, (v, e)) in other.value.into_iter().zip(other.error).enumerate() {
                self.add(i, v);
                self.add(i, e);
            }
        }
        fn finish(self) -> Vec<f64> {
            self.value
                .into_iter()
                .zip(self.error)
                .map(|(v, e)| v + e)
                .collect()
        }
    }
    /// Index the packed lower triangle, where the column j never exceeds the row i.
    #[inline]
    fn index(i: usize, j: usize) -> usize {
        i * (i + 1) / 2 + j
    }
    /// Reduce whole hours before adding the fractional part to retain sub-hour precision.
    #[inline]
    fn reduced_angle(speed: f64, hours: f64, fraction: f64, whole_hours: bool) -> f64 {
        let mut degrees = (speed * hours) % 360.0;
        if !whole_hours {
            degrees = (degrees + speed * fraction) % 360.0;
        }
        degrees * (PI / 180.0)
    }
    #[inline]
    fn rotation(speed: f64, seconds: i64) -> f64 {
        let hours = (seconds / 3600) as f64;
        let fraction = (seconds % 3600) as f64 / 3600.0;
        reduced_angle(speed, hours, fraction, false)
    }
    /// Return sine and cosine after adding the annual equilibrium phase.
    #[inline]
    fn phase_at(y: &YearModel, speed: f64, k: usize, t: i64) -> (f64, f64) {
        let (s, c) = rotation(speed, t - y.start).sin_cos();
        let (sp, cp) = y.phase[k];
        (s * cp + c * sp, c * cp - s * sp)
    }

    struct Step {
        seconds: i64,
        rotation: Vec<StepRotation>,
    }
    struct Span {
        begin: usize,
        end: usize,
        step: Option<usize>,
    }
    /// Either sum independent runs or start with a complete
    /// grid and correct its gaps and repeats.
    enum GramPlan {
        Runs,
        Grid {
            count: usize,
            step: usize,
            missing: Vec<i64>,
            extra: Vec<i64>,
        },
    }
    struct Task {
        begin: usize,
        end: usize,
        year: usize,
        spans: Vec<Span>,
        gram: GramPlan,
        cost: usize,
    }
    struct Plan {
        tasks: Vec<Task>,
        steps: Vec<Step>,
        block: usize,
        qr_block: usize,
    }

    /// Share one set of constituent rotations across all runs with the same sample spacing.
    fn step_id(
        seconds: i64,
        cache: &mut BTreeMap<i64, usize>,
        steps: &mut Vec<Step>,
        model: &Model,
    ) -> usize {
        *cache.entry(seconds).or_insert_with(|| {
            let id = steps.len();
            steps.push(Step {
                seconds,
                rotation: model
                    .speed
                    .iter()
                    .map(|&s| StepRotation::new(rotation(s, seconds).sin_cos()))
                    .collect(),
            });
            id
        })
    }

    /// Partition sorted observations by year and block size, then choose how to
    /// form the Gram matrix for each task.
    fn make_plan(
        data: &[Observation],
        model: &Model,
        p: usize,
        block: usize,
        qr_block: usize,
    ) -> Plan {
        let task_rows = 16_384usize.max(qr_block);
        let mut tasks = Vec::new();
        let mut steps = Vec::new();
        let mut cache = BTreeMap::new();
        let mut begin = 0;
        while begin < data.len() {
            let year = usize::from(
                year_of(data[begin].time).expect("validated timestamp") - model.first_year,
            );
            // A task uses a single set of annual factors, even if a regular run spans New Year.
            let limit = model.years.get(year + 1).map_or(i64::MAX, |y| y.start);
            let mut end = begin + 1;
            let bound = begin.saturating_add(task_rows).min(data.len());
            while end < bound && data[end].time < limit {
                end += 1;
            }
            let mut spans = Vec::new();
            let mut pending = begin;
            let mut i = begin;
            // Keep short or irregular stretches for direct evaluation between regular runs.
            while i + MIN_RUN <= end {
                let dt = data[i + 1].time - data[i].time;
                let mut j = i + 2;
                while j < end && data[j].time - data[j - 1].time == dt {
                    j += 1;
                }
                if j - i >= MIN_RUN {
                    if pending < i {
                        spans.push(Span {
                            begin: pending,
                            end: i,
                            step: None,
                        });
                    }
                    let id = step_id(dt, &mut cache, &mut steps, model);
                    spans.push(Span {
                        begin: i,
                        end: j,
                        step: Some(id),
                    });
                    pending = j;
                }
                i = j;
            }
            if pending < end {
                spans.push(Span {
                    begin: pending,
                    end,
                    step: None,
                });
            }
            let run_cost: usize = spans
                .iter()
                .map(|s| {
                    if s.step.is_some() {
                        48
                    } else {
                        s.end - s.begin
                    }
                })
                .sum();
            let mut gram = GramPlan::Runs;
            let mut gram_cost = run_cost;
            // A nearly complete grid can cost less than many separate trigonometric sums.
            if run_cost > 96 && end - begin >= 128 {
                let mut dt = i64::MAX;
                let mut duplicates = 0;
                for pair in data[begin..end].windows(2) {
                    let d = pair[1].time - pair[0].time;
                    if d == 0 {
                        duplicates += 1;
                    } else {
                        dt = dt.min(d);
                    }
                }
                if dt != i64::MAX {
                    let count = ((data[end - 1].time - data[begin].time) / dt + 1) as usize;
                    let unique = end - begin - duplicates;
                    let missing = count.saturating_sub(unique);
                    let correction = missing.saturating_add(duplicates);
                    // Require exact alignment. Missing samples and duplicates can then be
                    // subtracted and added without resampling the observations.
                    let on_grid = count >= unique
                        && correction <= (end - begin) / 4
                        && correction + 48 < run_cost
                        && data[begin..end]
                            .iter()
                            .all(|d| (d.time - data[begin].time) % dt == 0);
                    if on_grid {
                        let id = step_id(dt, &mut cache, &mut steps, model);
                        let mut missing_times = Vec::with_capacity(missing);
                        let mut extra = Vec::with_capacity(duplicates);
                        for pair in data[begin..end].windows(2) {
                            if pair[0].time == pair[1].time {
                                extra.push(pair[1].time);
                            } else {
                                let mut t = pair[0].time + dt;
                                while t < pair[1].time {
                                    missing_times.push(t);
                                    t += dt;
                                }
                            }
                        }
                        gram_cost = correction + 48;
                        gram = GramPlan::Grid {
                            count,
                            step: id,
                            missing: missing_times,
                            extra,
                        };
                    }
                }
            }
            let cost = (end - begin)
                .saturating_mul(4)
                .saturating_add(gram_cost.saturating_mul(p));
            tasks.push(Task {
                begin,
                end,
                year,
                spans,
                gram,
                cost,
            });
            begin = end;
        }
        Plan {
            tasks,
            steps,
            block,
            qr_block,
        }
    }

    enum CacheIndex {
        Grid { first: i64, step: i64 },
        Offsets(Vec<u32>),
    }
    /// Reuse uncorrected phase columns for times at the same offset from January 1.
    struct TrigCache {
        index: CacheIndex,
        rows: usize,
        columns: Vec<f64>,
    }
    impl TrigCache {
        fn position(&self, seconds: i64) -> Option<usize> {
            match &self.index {
                CacheIndex::Grid { first, step } => {
                    let elapsed = seconds - first;
                    if elapsed < 0 || elapsed % step != 0 {
                        return None;
                    }
                    let i = (elapsed / step) as usize;
                    if i < self.rows {
                        Some(i)
                    } else {
                        None
                    }
                }
                CacheIndex::Offsets(offsets) => u32::try_from(seconds)
                    .ok()
                    .and_then(|s| offsets.binary_search(&s).ok()),
            }
        }
        fn column(&self, i: usize) -> &[f64] {
            &self.columns[i * self.rows..(i + 1) * self.rows]
        }
    }

    struct CacheLayout {
        index: CacheIndex,
        rows: usize,
        bytes: usize,
    }
    /// Choose a dense grid or a list of distinct offsets only when reuse justifies the memory.
    fn cache_layout(
        data: &[Observation],
        model: &Model,
        plan: &Plan,
        budget: usize,
    ) -> Option<CacheLayout> {
        if data.len() < 4096 || budget == 0 {
            return None;
        }
        let k = model.speed.len();
        let mut first = i64::MAX;
        let mut last = 0;
        let mut reference = None;
        let mut step = 0i64;
        for task in &plan.tasks {
            let start = model.years[task.year].start;
            for d in &data[task.begin..task.end] {
                let offset = d.time - start;
                first = first.min(offset);
                last = last.max(offset);
                let base = *reference.get_or_insert(offset);
                // The greatest common divisor of offset differences gives an exact grid spacing.
                let mut difference = (offset - base).abs();
                while difference != 0 {
                    let next = step % difference;
                    step = difference;
                    difference = next;
                }
            }
        }
        step = step.max(1);
        let rows = ((last - first) / step + 1) as usize;
        let bytes = rows.checked_mul(k)?.checked_mul(16)?;
        if rows <= data.len() / 4 && bytes <= budget {
            return Some(CacheLayout {
                index: CacheIndex::Grid { first, step },
                rows,
                bytes,
            });
        }
        if model.years.len() < 4 || data.len().checked_mul(4)? > budget {
            return None;
        }
        // Sparse offsets can still recur across years even if the dense grid is too large.
        let mut offsets = Vec::with_capacity(data.len());
        for task in &plan.tasks {
            let start = model.years[task.year].start;
            offsets.extend(
                data[task.begin..task.end]
                    .iter()
                    .map(|d| (d.time - start) as u32),
            );
        }
        offsets.sort_unstable();
        offsets.dedup();
        let rows = offsets.len();
        let bytes = rows
            .checked_mul(k)?
            .checked_mul(16)?
            .checked_add(rows.checked_mul(4)?)?;
        if rows > data.len() / 4 || bytes > budget {
            return None;
        }
        offsets.shrink_to_fit();
        let bytes = rows
            .checked_mul(k)?
            .checked_mul(16)?
            .checked_add(offsets.capacity().checked_mul(size_of::<u32>())?)?;
        if bytes > budget {
            return None;
        }
        Some(CacheLayout {
            index: CacheIndex::Offsets(offsets),
            rows,
            bytes,
        })
    }
    /// Give each worker disjoint cosine/sine column pairs so cache filling needs no locks.
    fn build_cache(
        layout: CacheLayout,
        model: &Model,
        workers: usize,
    ) -> Result<TrigCache, String> {
        let rows = layout.rows;
        let k = model.speed.len();
        let mut columns = vec![0.0; rows * k * 2];
        let batch = k.div_ceil(workers);
        std::thread::scope(|scope| {
            for (batch_id, chunk) in columns.chunks_mut(batch * rows * 2).enumerate() {
                let index = &layout.index;
                std::thread::Builder::new()
                    .spawn_scoped(scope, move || {
                        for (local, pair) in chunk.chunks_exact_mut(rows * 2).enumerate() {
                            let speed = model.speed[batch_id * batch + local];
                            let (c, s) = pair.split_at_mut(rows);
                            for i in 0..rows {
                                let seconds = match index {
                                    CacheIndex::Grid { first, step } => first + step * i as i64,
                                    CacheIndex::Offsets(offsets) => i64::from(offsets[i]),
                                };
                                let (si, co) = rotation(speed, seconds).sin_cos();
                                c[i] = co;
                                s[i] = si;
                            }
                        }
                    })
                    .map_err(|error| format!("Cannot start harmonic cache worker: {error}"))?;
            }
            Ok::<(), String>(())
        })?;
        Ok(TrigCache {
            index: layout.index,
            rows,
            columns,
        })
    }

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Basis {
        Canonical,
        Annual,
    }

    struct Workspace {
        columns: Vec<f64>,
        rhs: Vec<f64>,
        hours: Vec<f64>,
        fractions: Vec<f64>,
        indices: Vec<usize>,
        stride: usize,
        p: usize,
    }
    /// The first column holds the intercept. Every constituent owns a
    /// consecutive cosine/sine pair, padded to the workspace stride.
    fn column_pairs(
        columns: &mut [f64],
        stride: usize,
    ) -> impl Iterator<Item = (usize, (&mut [f64], &mut [f64]))> {
        columns[stride..]
            .chunks_exact_mut(2 * stride)
            .map(move |pair| pair.split_at_mut(stride))
            .enumerate()
    }

    impl Workspace {
        fn new(p: usize) -> Self {
            Self {
                columns: Vec::new(),
                rhs: Vec::new(),
                hours: Vec::new(),
                fractions: Vec::new(),
                indices: Vec::new(),
                stride: 0,
                p,
            }
        }
        fn reserve(&mut self, n: usize) {
            if n > self.stride {
                self.stride = n.div_ceil(32) * 32;
                self.columns.resize(self.stride * self.p, 0.0);
                self.rhs.resize(self.stride, 0.0);
                self.hours.resize(self.stride, 0.0);
                self.fractions.resize(self.stride, 0.0);
                self.indices.resize(self.stride, usize::MAX);
            }
        }
        fn column(&self, i: usize, n: usize) -> &[f64] {
            &self.columns[i * self.stride..i * self.stride + n]
        }
        fn time_indices(
            &mut self,
            times: impl Iterator<Item = i64>,
            start: i64,
            cache: Option<&TrigCache>,
        ) -> bool {
            let mut whole_hours = true;
            for (i, time) in times.enumerate() {
                let seconds = time - start;
                self.hours[i] = (seconds / 3600) as f64;
                self.fractions[i] = (seconds % 3600) as f64 / 3600.0;
                whole_hours &= seconds % 3600 == 0;
                self.indices[i] = cache
                    .and_then(|c| c.position(seconds))
                    .unwrap_or(usize::MAX);
            }
            whole_hours
        }
        /// Fill the intercept and uncorrected cosine/sine
        /// columns from cache or direct evaluation.
        fn fill_canonical(
            &mut self,
            n: usize,
            model: &Model,
            cache: Option<&TrigCache>,
            whole_hours: bool,
        ) {
            self.columns[..n].fill(1.0);
            let contiguous = n > 0
                && self.indices[0] != usize::MAX
                && self.indices[..n]
                    .iter()
                    .enumerate()
                    .all(|(i, &v)| v == self.indices[0] + i);
            for (k, (c, s)) in column_pairs(&mut self.columns, self.stride) {
                if let Some(cache) = cache {
                    if contiguous {
                        let begin = self.indices[0];
                        c[..n].copy_from_slice(&cache.column(2 * k)[begin..begin + n]);
                        s[..n].copy_from_slice(&cache.column(2 * k + 1)[begin..begin + n]);
                        continue;
                    }
                }
                let w = model.speed[k];
                for i in 0..n {
                    if let Some(cache) = cache.filter(|_| self.indices[i] != usize::MAX) {
                        c[i] = cache.column(2 * k)[self.indices[i]];
                        s[i] = cache.column(2 * k + 1)[self.indices[i]];
                    } else {
                        let (si, co) =
                            reduced_angle(w, self.hours[i], self.fractions[i], whole_hours)
                                .sin_cos();
                        c[i] = co;
                        s[i] = si;
                    }
                }
            }
        }
        /// Rotate and scale each pair of columns by the year's phase and nodal factor.
        fn annual(&mut self, n: usize, y: &YearModel) {
            for (k, (c, s)) in column_pairs(&mut self.columns, self.stride) {
                let (sp, cp) = y.phase[k];
                let f = y.factor[k];
                for i in 0..n {
                    let co = c[i];
                    let si = s[i];
                    c[i] = f * (co * cp - si * sp);
                    s[i] = f * (si * cp + co * sp);
                }
            }
        }
        fn fill_direct(&mut self, n: usize, y: &YearModel, model: &Model, whole_hours: bool) {
            self.columns[..n].fill(1.0);
            for (k, (c, s)) in column_pairs(&mut self.columns, self.stride) {
                let w = model.speed[k];
                let (sp, cp) = y.phase[k];
                let f = y.factor[k];
                for i in 0..n {
                    let (si, co) =
                        reduced_angle(w, self.hours[i], self.fractions[i], whole_hours).sin_cos();
                    c[i] = f * (co * cp - si * sp);
                    s[i] = f * (si * cp + co * sp);
                }
            }
        }
        fn fill(
            &mut self,
            data: &[Observation],
            y: &YearModel,
            model: &Model,
            scale: f64,
            cache: Option<&TrigCache>,
            basis: Basis,
        ) {
            let n = data.len();
            self.reserve(n);
            for (i, d) in data.iter().enumerate() {
                self.rhs[i] = d.height / scale;
            }
            let whole_hours = self.time_indices(data.iter().map(|d| d.time), y.start, cache);
            if cache.is_none() && basis == Basis::Annual {
                self.fill_direct(n, y, model, whole_hours);
            } else {
                self.fill_canonical(n, model, cache, whole_hours);
                if basis == Basis::Annual {
                    self.annual(n, y);
                }
            }
        }
        fn fill_times(
            &mut self,
            times: &[i64],
            y: &YearModel,
            model: &Model,
            cache: Option<&TrigCache>,
        ) {
            let n = times.len();
            self.reserve(n);
            let whole_hours = self.time_indices(times.iter().copied(), y.start, cache);
            if cache.is_none() {
                self.fill_direct(n, y, model, whole_hours);
            } else {
                self.fill_canonical(n, model, cache, whole_hours);
                self.annual(n, y);
            }
        }
        fn gram(&self, g: &mut Sum, n: usize, weight: f64, kernel: Kernel) {
            for i in 0..self.p {
                let c = self.column(i, n);
                for j in 0..=i {
                    g.add(index(i, j), weight * (kernel.dot)(c, self.column(j, n)));
                }
            }
        }
    }

    /// Use the even Taylor series near zero, including the limiting value at zero.
    #[inline]
    fn sinc(x: f64) -> f64 {
        if x.abs() < 1e-4 {
            let q = x * x;
            1.0 - q / 6.0 + q * q / 120.0
        } else {
            x.sin() / x
        }
    }
    /// Sum a regular sequence of unit vectors about its midpoint. The input pair
    /// is (sine, cosine) and the result is (cosine sum, sine sum).
    fn trig_sum(phase: (f64, f64), d: f64, n: usize) -> (f64, f64) {
        let mut step = d % TAU;
        if step > PI {
            step -= TAU;
        }
        if step < -PI {
            step += TAU;
        }
        let half = step * 0.5;
        let count = n as f64;
        let ratio = count * sinc(count * half) / sinc(half);
        let (s, c) = ((count - 1.0) * half).sin_cos();
        (
            ratio * (phase.1 * c - phase.0 * s),
            ratio * (phase.0 * c + phase.1 * s),
        )
    }
    /// Accumulate the lower triangle of the design matrix's cross-product for a regular run.
    fn regular_gram(
        g: &mut Sum,
        first: i64,
        n: usize,
        dt: i64,
        y: &YearModel,
        model: &Model,
        phases: &mut Vec<(f64, f64)>,
    ) {
        phases.clear();
        phases.extend(
            model
                .speed
                .iter()
                .enumerate()
                .map(|(k, &w)| phase_at(y, w, k, first)),
        );
        g.add(0, n as f64);
        for i in 0..phases.len() {
            let ci = 2 * i + 1;
            let si = ci + 1;
            let fi = y.factor[i];
            let (s_i, c_i) = phases[i];
            let (c, s) = trig_sum(phases[i], rotation(model.speed[i], dt), n);
            g.add(index(ci, 0), fi * c);
            g.add(index(si, 0), fi * s);
            for j in 0..=i {
                let cj = 2 * j + 1;
                let sj = cj + 1;
                let f = 0.5 * fi * y.factor[j];
                let (s_j, c_j) = phases[j];
                // Product-to-sum identities reduce each pair of harmonics to the sum and
                // difference frequencies. A term paired with itself has a constant difference.
                let plus = (s_i * c_j + c_i * s_j, c_i * c_j - s_i * s_j);
                let minus = (s_i * c_j - c_i * s_j, c_i * c_j + s_i * s_j);
                let (cp, sp) = trig_sum(plus, rotation(model.speed[i] + model.speed[j], dt), n);
                let (cm, sm) = if i == j {
                    (n as f64, 0.0)
                } else {
                    trig_sum(minus, rotation(model.speed[i] - model.speed[j], dt), n)
                };
                g.add(index(ci, cj), f * (cm + cp));
                g.add(index(si, sj), f * (cm - cp));
                g.add(index(si, cj), f * (sp + sm));
                if i != j {
                    g.add(index(ci, sj), f * (sp - sm));
                }
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    fn has_avx2_fma() -> bool {
        std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma")
    }

    /// Select scalar or vector operations once so the inner loops need no CPU feature checks.
    #[derive(Clone, Copy)]
    struct Kernel {
        dot: fn(&[f64], &[f64]) -> f64,
        axpy: fn(&mut [f64], &[f64], f64),
    }

    impl Kernel {
        fn new() -> Self {
            #[cfg(target_arch = "x86_64")]
            if has_avx2_fma() {
                return Self {
                    dot: simd::dot,
                    axpy: simd::axpy,
                };
            }
            Self {
                dot: scalar_dot,
                axpy: scalar_axpy,
            }
        }
    }

    fn scalar_dot(a: &[f64], b: &[f64]) -> f64 {
        assert_eq!(a.len(), b.len());
        let mut s = [0.0; 4];
        let n = a.len();
        let end = n / 4 * 4;
        let mut i = 0;
        while i < end {
            s[0] += a[i] * b[i];
            s[1] += a[i + 1] * b[i + 1];
            s[2] += a[i + 2] * b[i + 2];
            s[3] += a[i + 3] * b[i + 3];
            i += 4;
        }
        let mut total = (s[0] + s[1]) + (s[2] + s[3]);
        for j in end..n {
            total += a[j] * b[j];
        }
        total
    }

    fn scalar_axpy(dst: &mut [f64], src: &[f64], alpha: f64) {
        assert_eq!(dst.len(), src.len());
        for (d, s) in dst.iter_mut().zip(src) {
            *d += alpha * s;
        }
    }

    #[cfg(target_arch = "x86_64")]
    mod simd {
        use std::arch::x86_64::*;

        pub(super) fn dot(a: &[f64], b: &[f64]) -> f64 {
            assert_eq!(a.len(), b.len());
            // SAFETY: Kernel::new selects this kernel only on CPUs with AVX2 and FMA.
            unsafe { dot_inner(a, b) }
        }

        pub(super) fn axpy(dst: &mut [f64], src: &[f64], alpha: f64) {
            assert_eq!(dst.len(), src.len());
            // SAFETY: Kernel::new selects this kernel only on CPUs with AVX2 and FMA.
            unsafe { axpy_inner(dst, src, alpha) }
        }

        #[target_feature(enable = "avx2,fma")]
        unsafe fn dot_inner(a: &[f64], b: &[f64]) -> f64 {
            // SAFETY: the slices have equal length. Each vector access stays
            // within a complete group of four elements, with a scalar tail.
            unsafe {
                let n = a.len();
                let ap = a.as_ptr();
                let bp = b.as_ptr();
                let mut s0 = _mm256_setzero_pd();
                let mut s1 = s0;
                let mut s2 = s0;
                let mut s3 = s0;
                let mut i = 0;
                while i + 16 <= n {
                    s0 =
                        _mm256_fmadd_pd(_mm256_loadu_pd(ap.add(i)), _mm256_loadu_pd(bp.add(i)), s0);
                    s1 = _mm256_fmadd_pd(
                        _mm256_loadu_pd(ap.add(i + 4)),
                        _mm256_loadu_pd(bp.add(i + 4)),
                        s1,
                    );
                    s2 = _mm256_fmadd_pd(
                        _mm256_loadu_pd(ap.add(i + 8)),
                        _mm256_loadu_pd(bp.add(i + 8)),
                        s2,
                    );
                    s3 = _mm256_fmadd_pd(
                        _mm256_loadu_pd(ap.add(i + 12)),
                        _mm256_loadu_pd(bp.add(i + 12)),
                        s3,
                    );
                    i += 16;
                }
                let mut s = _mm256_add_pd(_mm256_add_pd(s0, s1), _mm256_add_pd(s2, s3));
                while i + 4 <= n {
                    s = _mm256_fmadd_pd(_mm256_loadu_pd(ap.add(i)), _mm256_loadu_pd(bp.add(i)), s);
                    i += 4;
                }
                let mut v = [0.0; 4];
                _mm256_storeu_pd(v.as_mut_ptr(), s);
                let mut result = (v[0] + v[1]) + (v[2] + v[3]);
                while i < n {
                    result = a[i].mul_add(b[i], result);
                    i += 1;
                }
                result
            }
        }

        #[target_feature(enable = "avx2,fma")]
        unsafe fn axpy_inner(dst: &mut [f64], src: &[f64], alpha: f64) {
            // SAFETY: the slices have equal length. Each vector access stays
            // within a complete group of four elements, with a scalar tail.
            unsafe {
                let n = dst.len();
                let dp = dst.as_mut_ptr();
                let sp = src.as_ptr();
                let a = _mm256_set1_pd(alpha);
                let mut i = 0;
                while i + 4 <= n {
                    let d = _mm256_loadu_pd(dp.add(i));
                    let s = _mm256_loadu_pd(sp.add(i));
                    _mm256_storeu_pd(dp.add(i), _mm256_fmadd_pd(a, s, d));
                    i += 4;
                }
                while i < n {
                    dst[i] = alpha.mul_add(src[i], dst[i]);
                    i += 1;
                }
            }
        }
    }

    /// Cholesky factor of the column-scaled Gram matrix, with scales for the solve.
    struct Cholesky {
        l: Vec<f64>,
        scale: Vec<f64>,
        p: usize,
    }

    impl Cholesky {
        /// Return no factor if a column vanishes, a pivot
        /// fails or the condition bound is too large.
        fn new(gram: &[f64], p: usize, kernel: Kernel) -> Option<Self> {
            let scale: Vec<_> = (0..p).map(|i| gram[index(i, i)].sqrt()).collect();
            if scale.iter().any(|s| !s.is_finite() || *s <= 0.0) {
                return None;
            }
            let mut l = vec![0.0; p * p];
            let mut row_norm = vec![0.0; p];
            for i in 0..p {
                for j in 0..=i {
                    let g = gram[index(i, j)] / scale[i] / scale[j];
                    row_norm[i] += g.abs();
                    if i != j {
                        row_norm[j] += g.abs();
                    }
                    let v = g - (kernel.dot)(&l[i * p..i * p + j], &l[j * p..j * p + j]);
                    if i == j {
                        if !v.is_finite() || v <= 0.0 {
                            return None;
                        }
                        l[i * p + i] = v.sqrt();
                    } else {
                        l[i * p + j] = v / l[j * p + j];
                    }
                }
            }
            // Absolute triangular inverse bounds screen unsafe normal equations.
            let mut r = vec![0.0; p];
            let mut c = vec![0.0; p];
            for i in 0..p {
                let mut v = 1.0;
                for j in 0..i {
                    v += l[i * p + j].abs() * r[j];
                }
                r[i] = v / l[i * p + i];
            }
            for i in (0..p).rev() {
                let mut v = 1.0;
                for j in i + 1..p {
                    v += l[j * p + i].abs() * c[j];
                }
                c[i] = v / l[i * p + i];
            }
            let max = |a: &[f64]| a.iter().copied().fold(0.0, f64::max);
            let bound = max(&row_norm) * max(&r) * max(&c);
            if !bound.is_finite() || bound > MAX_GRAM_CONDITION {
                return None;
            }
            Some(Self { l, scale, p })
        }

        /// Scale the right-hand side, solve both triangular systems and undo the column scaling.
        fn solve(&self, rhs: &[f64], kernel: Kernel) -> Vec<f64> {
            let p = self.p;
            let mut x = vec![0.0; p];
            for i in 0..p {
                x[i] = (rhs[i] / self.scale[i] - (kernel.dot)(&self.l[i * p..i * p + i], &x[..i]))
                    / self.l[i * p + i];
            }
            for i in (0..p).rev() {
                let mut v = x[i];
                for j in i + 1..p {
                    v -= self.l[j * p + i] * x[j];
                }
                x[i] = v / self.l[i * p + i];
            }
            for (x, s) in x.iter_mut().zip(&self.scale) {
                *x /= s;
            }
            x
        }
    }

    /// Triangular block and transformed observations passed between QR reduction levels.
    struct Reduced {
        columns: Vec<f64>,
        rows: usize,
        p: usize,
        rhs: Vec<f64>,
    }

    fn column_norm(a: &[f64], kernel: Kernel) -> f64 {
        let squared = (kernel.dot)(a, a);
        if squared.is_finite() && squared > 0.0 {
            return squared.sqrt();
        }
        // Rescale before squaring when the direct sum of squares overflows or underflows.
        let scale = a.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if scale == 0.0 {
            return 0.0;
        }
        scale * a.iter().map(|x| (x / scale).powi(2)).sum::<f64>().sqrt()
    }

    // Householder reduction of a bounded column-major block.
    fn reduce(
        columns: &mut [f64],
        stride: usize,
        rows: usize,
        p: usize,
        rhs: &mut [f64],
        kernel: Kernel,
    ) -> Reduced {
        let rank_rows = rows.min(p);
        for j in 0..rank_rows {
            let (left, right) = columns.split_at_mut((j + 1) * stride);
            let col = &mut left[j * stride + j..j * stride + rows];
            let norm = column_norm(col, kernel);
            if norm == 0.0 {
                continue;
            }
            let alpha = -norm.copysign(col[0]);
            let denom = col[0] - alpha;
            let tau = (alpha - col[0]) / alpha;
            col[0] = 1.0;
            for v in &mut col[1..] {
                *v /= denom;
            }
            for other in right.chunks_exact_mut(stride).take(p - j - 1) {
                let product = -tau * (kernel.dot)(col, &other[j..rows]);
                (kernel.axpy)(&mut other[j..rows], col, product);
            }
            let product = -tau * (kernel.dot)(col, &rhs[j..rows]);
            (kernel.axpy)(&mut rhs[j..rows], col, product);
            col[0] = alpha;
            col[1..].fill(0.0);
        }
        let mut output = vec![0.0; rank_rows * p];
        for j in 0..p {
            output[j * rank_rows..(j + 1) * rank_rows]
                .copy_from_slice(&columns[j * stride..j * stride + rank_rows]);
        }
        Reduced {
            columns: output,
            rows: rank_rows,
            p,
            rhs: rhs[..rank_rows].to_vec(),
        }
    }

    // Merge triangular factors without constructing the stacked dense matrix.
    fn combine(mut a: Reduced, mut b: Reduced, kernel: Kernel) -> Reduced {
        let p = a.p;
        if a.rows < p && b.rows == p {
            std::mem::swap(&mut a, &mut b);
        }
        if a.rows == p {
            let m = b.rows;
            for j in 0..p {
                let len = (j + 1).min(m);
                let (left, right) = b.columns.split_at_mut((j + 1) * m);
                let reflector = &mut left[j * m..j * m + len];
                let leading = a.columns[j * p + j];
                let norm = leading.hypot(column_norm(reflector, kernel));
                if norm == 0.0 {
                    continue;
                }
                let alpha = -norm.copysign(leading);
                let denom = leading - alpha;
                let tau = (alpha - leading) / alpha;
                for v in reflector.iter_mut() {
                    *v /= denom;
                }
                for (offset, other) in right.chunks_exact_mut(m).enumerate() {
                    let k = j + 1 + offset;
                    let top = &mut a.columns[k * p + j];
                    let product = tau * (*top + (kernel.dot)(reflector, &other[..len]));
                    *top -= product;
                    (kernel.axpy)(&mut other[..len], reflector, -product);
                }
                let product = tau * (a.rhs[j] + (kernel.dot)(reflector, &b.rhs[..len]));
                a.rhs[j] -= product;
                (kernel.axpy)(&mut b.rhs[..len], reflector, -product);
                a.columns[j * p + j] = alpha;
                reflector.fill(0.0);
            }
            return a;
        }
        let rows = a.rows + b.rows;
        let mut columns = vec![0.0; rows * p];
        for j in 0..p {
            columns[j * rows..j * rows + a.rows]
                .copy_from_slice(&a.columns[j * a.rows..(j + 1) * a.rows]);
            columns[j * rows + a.rows..(j + 1) * rows]
                .copy_from_slice(&b.columns[j * b.rows..(j + 1) * b.rows]);
        }
        a.rhs.extend(b.rhs);
        reduce(&mut columns, rows, rows, p, &mut a.rhs, kernel)
    }

    /// Use back substitution only if the triangular system passes the condition estimate.
    fn triangular_solution(r: &Reduced, original_dim: usize) -> Option<Vec<f64>> {
        let p = r.p;
        if r.rows != p {
            return None;
        }
        let mut row_norm = vec![0.0; p];
        let mut col_norm = 0.0_f64;
        for j in 0..p {
            let mut sum = 0.0;
            for i in 0..=j {
                let value = r.columns[j * p + i].abs();
                row_norm[i] += value;
                sum += value;
            }
            col_norm = col_norm.max(sum);
        }
        let norm = col_norm.sqrt() * row_norm.into_iter().fold(0.0, f64::max).sqrt();
        let mut inv_row = vec![0.0; p];
        let mut inv_col = vec![0.0; p];
        for i in (0..p).rev() {
            let diagonal = r.columns[i * p + i].abs();
            if !diagonal.is_finite() || diagonal == 0.0 {
                return None;
            }
            let mut value = 1.0;
            for j in i + 1..p {
                value += r.columns[j * p + i].abs() * inv_row[j];
            }
            inv_row[i] = value / diagonal;
        }
        for j in 0..p {
            let mut value = 1.0;
            for i in 0..j {
                value += r.columns[j * p + i].abs() * inv_col[i];
            }
            inv_col[j] = value / r.columns[j * p + j].abs();
        }
        let inverse = inv_row.into_iter().fold(0.0, f64::max).sqrt()
            * inv_col.into_iter().fold(0.0, f64::max).sqrt();
        let condition = norm * inverse;
        let limit = 1e6_f64.min(0.1 / (original_dim as f64 * f64::EPSILON));
        if !condition.is_finite() || condition > limit {
            return None;
        }
        let mut x = r.rhs.clone();
        for j in (0..p).rev() {
            x[j] /= r.columns[j * p + j];
            let coefficient = x[j];
            for i in 0..j {
                x[i] -= r.columns[j * p + i] * coefficient;
            }
        }
        if x.iter().all(|v| v.is_finite()) {
            Some(x)
        } else {
            None
        }
    }

    // One-sided Jacobi SVD of the reduced system; retain all coefficient slots.
    fn solve_reduced(
        r: &mut Reduced,
        dimension: usize,
        kernel: Kernel,
    ) -> Result<(Vec<f64>, usize, &'static str), String> {
        let mut magnitude = 0.0_f64;
        for &value in &r.columns {
            if !value.is_finite() {
                return Err("Non-finite reduced harmonic system".into());
            }
            magnitude = magnitude.max(value.abs());
        }
        if r.rhs.iter().any(|value| !value.is_finite()) {
            return Err("Non-finite reduced harmonic system".into());
        }
        if let Some(x) = triangular_solution(r, dimension) {
            return Ok((x, r.p, "TSQR / triangular solve"));
        }
        let m = r.p;
        let rows = r.rows;
        // A power-of-two scale keeps squared column norms in range during Jacobi rotations.
        let safe_max = f64::MAX.sqrt() / (r.columns.len() as f64).sqrt() * 0.25;
        let matrix_scale =
            if magnitude > safe_max || (magnitude > 0.0 && magnitude < f64::MIN_POSITIVE.sqrt()) {
                let bits = magnitude.to_bits();
                let exponent = bits & 0x7ff0_0000_0000_0000;
                if exponent == 0 {
                    f64::from_bits(1_u64 << (63 - bits.leading_zeros()))
                } else {
                    f64::from_bits(exponent)
                }
            } else {
                1.0
            };
        if matrix_scale != 1.0 {
            for value in &mut r.columns {
                *value /= matrix_scale;
            }
        }
        let mut vectors = vec![0.0; m * m];
        for j in 0..m {
            vectors[j * m + j] = 1.0;
        }
        let rotate = rotation_kernel();
        let tol = f64::EPSILON * dimension as f64;
        let mut converged = false;
        for _ in 0..(64 + m) {
            let max_norm = r
                .columns
                .chunks_exact(rows)
                .map(|c| column_norm(c, kernel))
                .fold(0.0, f64::max);
            let tiny = max_norm * tol * 0.01;
            let mut changed = false;
            for p in 0..m {
                for q in p + 1..m {
                    let (left, right) = r.columns.split_at_mut(q * rows);
                    let a = &mut left[p * rows..(p + 1) * rows];
                    let b = &mut right[..rows];
                    let aa = (kernel.dot)(a, a);
                    let bb = (kernel.dot)(b, b);
                    let ab = (kernel.dot)(a, b);
                    let na = aa.sqrt();
                    let nb = bb.sqrt();
                    if na <= tiny || nb <= tiny || ab.abs() <= 8.0 * f64::EPSILON * na * nb {
                        continue;
                    }
                    let zeta = (bb - aa) / (2.0 * ab);
                    let t = if zeta == 0.0 {
                        1.0
                    } else {
                        zeta.signum() / (zeta.abs() + zeta.hypot(1.0))
                    };
                    let c = 1.0 / (1.0 + t * t).sqrt();
                    let s = c * t;
                    rotate(a, b, c, s);
                    let (left, right) = vectors.split_at_mut(q * m);
                    rotate(&mut left[p * m..(p + 1) * m], &mut right[..m], c, s);
                    changed = true;
                }
            }
            if !changed {
                converged = true;
                break;
            }
        }
        let sigma: Vec<_> = r
            .columns
            .chunks_exact(rows)
            .map(|c| column_norm(c, kernel))
            .collect();
        let cutoff = sigma.iter().copied().fold(0.0, f64::max) * tol;
        if !converged {
            converged = (0..m).all(|p| {
                (p + 1..m).all(|q| {
                    sigma[p] <= cutoff
                        || sigma[q] <= cutoff
                        || (kernel.dot)(
                            &r.columns[p * rows..(p + 1) * rows],
                            &r.columns[q * rows..(q + 1) * rows],
                        )
                        .abs()
                            <= 1e-12 * sigma[p] * sigma[q]
                })
            });
        }
        if !converged || sigma.iter().any(|s| !s.is_finite()) {
            return Err("Reduced SVD did not converge".into());
        }
        let mut result = vec![0.0; m];
        let mut rank = 0;
        // Discard unresolved singular directions while preserving every coefficient slot.
        for j in 0..m {
            if sigma[j] > cutoff {
                rank += 1;
                let coefficient = (kernel.dot)(&r.columns[j * rows..(j + 1) * rows], &r.rhs)
                    / sigma[j]
                    / sigma[j];
                (kernel.axpy)(&mut result, &vectors[j * m..(j + 1) * m], coefficient);
            }
        }
        if matrix_scale != 1.0 {
            for value in &mut result {
                *value /= matrix_scale;
            }
        }
        if result.iter().any(|value| !value.is_finite()) {
            return Err("Non-finite harmonic solution".into());
        }
        Ok((result, rank, "TSQR / Jacobi SVD"))
    }

    fn rotation_kernel() -> fn(&mut [f64], &mut [f64], f64, f64) {
        #[cfg(target_arch = "x86_64")]
        if has_avx2_fma() {
            return qr_simd::rotate;
        }
        rotate_columns
    }

    fn rotate_columns(a: &mut [f64], b: &mut [f64], c: f64, s: f64) {
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter_mut().zip(b) {
            let old = *x;
            *x = c * old - s * *y;
            *y = s * old + c * *y;
        }
    }

    #[cfg(target_arch = "x86_64")]
    mod qr_simd {
        use std::arch::x86_64::*;

        pub(super) fn rotate(a: &mut [f64], b: &mut [f64], c: f64, s: f64) {
            assert_eq!(a.len(), b.len());
            // SAFETY: rotation_kernel selects this kernel only on CPUs with AVX2 and FMA.
            unsafe { rotate_inner(a, b, c, s) }
        }

        #[target_feature(enable = "avx2,fma")]
        unsafe fn rotate_inner(a: &mut [f64], b: &mut [f64], c: f64, s: f64) {
            // SAFETY: the slices have equal length. Each vector access stays
            // within a complete group of four elements, with a scalar tail.
            unsafe {
                let n = a.len();
                let ap = a.as_mut_ptr();
                let bp = b.as_mut_ptr();
                let cv = _mm256_set1_pd(c);
                let sv = _mm256_set1_pd(s);
                let mut i = 0;
                while i + 4 <= n {
                    let x = _mm256_loadu_pd(ap.add(i));
                    let y = _mm256_loadu_pd(bp.add(i));
                    _mm256_storeu_pd(ap.add(i), _mm256_fmsub_pd(cv, x, _mm256_mul_pd(sv, y)));
                    _mm256_storeu_pd(bp.add(i), _mm256_fmadd_pd(sv, x, _mm256_mul_pd(cv, y)));
                    i += 4;
                }
                while i < n {
                    let old = a[i];
                    a[i] = c.mul_add(old, -s * b[i]);
                    b[i] = s.mul_add(old, c * b[i]);
                    i += 1;
                }
            }
        }
    }

    /// Precompute rotations for advancing through a regular run of observations.
    struct StepRotation {
        delta: (f64, f64),
        #[cfg(target_arch = "x86_64")]
        quad: (f64, f64),
    }

    impl StepRotation {
        fn new(delta: (f64, f64)) -> Self {
            #[cfg(target_arch = "x86_64")]
            let quad = {
                let (s, c) = delta;
                let c2 = c.mul_add(c, -s * s);
                let s2 = 2.0 * c * s;
                let c4 = c2.mul_add(c2, -s2 * s2);
                let s4 = 2.0 * c2 * s2;
                let norm = c4.hypot(s4);
                (s4 / norm, c4 / norm)
            };
            Self {
                delta,
                #[cfg(target_arch = "x86_64")]
                quad,
            }
        }
    }

    type Projector = fn(&[f64], (f64, f64), &StepRotation) -> (f64, f64);

    fn projector_kernel() -> Projector {
        #[cfg(target_arch = "x86_64")]
        if has_avx2_fma() {
            return projection_simd::project;
        }
        project_scalar
    }

    /// Project heights onto cosine and sine by rotating the phase one sample at a time.
    fn project_scalar(heights: &[f64], phase: (f64, f64), step: &StepRotation) -> (f64, f64) {
        let (mut si, mut co) = phase;
        let (sd, cd) = step.delta;
        let mut c = [0.0; 4];
        let mut s = [0.0; 4];
        for (i, &height) in heights.iter().enumerate() {
            c[i % 4] += height * co;
            s[i % 4] += height * si;
            let next = co * cd - si * sd;
            si = si * cd + co * sd;
            co = next;
        }
        (compensated_sum(&c), compensated_sum(&s))
    }

    #[cfg(target_arch = "x86_64")]
    mod projection_simd {
        use super::{compensated_sum, StepRotation};
        use std::arch::x86_64::*;

        pub(super) fn project(
            heights: &[f64],
            phase: (f64, f64),
            step: &StepRotation,
        ) -> (f64, f64) {
            // SAFETY: projector_kernel selects this kernel only on CPUs with AVX2 and FMA.
            unsafe { project_inner(heights, phase, step) }
        }

        #[target_feature(enable = "avx2,fma")]
        unsafe fn project_inner(
            heights: &[f64],
            phase: (f64, f64),
            step: &StepRotation,
        ) -> (f64, f64) {
            // SAFETY: each load and store spans four initialized lanes. The
            // two accumulators occupy disjoint groups before the scalar tail.
            unsafe {
                let (sd, cd) = step.delta;
                let mut cs = [0.0; 4];
                let mut ss = [0.0; 4];
                ss[0] = phase.0;
                cs[0] = phase.1;
                for j in 1..4 {
                    cs[j] = cs[j - 1].mul_add(cd, -ss[j - 1] * sd);
                    ss[j] = ss[j - 1].mul_add(cd, cs[j - 1] * sd);
                }
                let c4 = _mm256_set1_pd(step.quad.1);
                let s4 = _mm256_set1_pd(step.quad.0);
                let mut co = _mm256_loadu_pd(cs.as_ptr());
                let mut si = _mm256_loadu_pd(ss.as_ptr());
                let mut ac0 = _mm256_setzero_pd();
                let mut as0 = ac0;
                let mut ac1 = ac0;
                let mut as1 = ac0;
                // Each vector consumes four adjacent heights. Alternate accumulators
                // for the two halves of each eight-sample block.
                let mut accumulate =
                    |block: &[f64; 4], a_cos: &mut __m256d, a_sin: &mut __m256d| {
                        let h = _mm256_loadu_pd(block.as_ptr());
                        *a_cos = _mm256_fmadd_pd(h, co, *a_cos);
                        *a_sin = _mm256_fmadd_pd(h, si, *a_sin);
                        let next = _mm256_fmsub_pd(co, c4, _mm256_mul_pd(si, s4));
                        si = _mm256_fmadd_pd(si, c4, _mm256_mul_pd(co, s4));
                        co = next;
                    };
                let (quads, tail) = heights.as_chunks::<4>();
                let (blocks, rest) = quads.as_chunks::<2>();
                for [first, second] in blocks {
                    accumulate(first, &mut ac0, &mut as0);
                    accumulate(second, &mut ac1, &mut as1);
                }
                if let Some(last) = rest.first() {
                    accumulate(last, &mut ac0, &mut as0);
                }
                let mut c = [0.0; 11];
                let mut s = [0.0; 11];
                _mm256_storeu_pd(c.as_mut_ptr(), ac0);
                _mm256_storeu_pd(c.as_mut_ptr().add(4), ac1);
                _mm256_storeu_pd(s.as_mut_ptr(), as0);
                _mm256_storeu_pd(s.as_mut_ptr().add(4), as1);
                if !tail.is_empty() {
                    _mm256_storeu_pd(cs.as_mut_ptr(), co);
                    _mm256_storeu_pd(ss.as_mut_ptr(), si);
                    for (j, &height) in tail.iter().enumerate() {
                        c[8 + j] = height * cs[j];
                        s[8 + j] = height * ss[j];
                    }
                }
                (compensated_sum(&c), compensated_sum(&s))
            }
        }
    }

    /// All workers perform the same operation on their own assigned blocks.
    #[derive(Clone)]
    enum Job {
        Normal,
        Residual(Arc<Vec<f64>>, Basis),
        Qr,
    }
    enum Reply {
        Normal(Sum, Sum),
        Residual(Sum),
        Qr(Option<Reduced>),
        Failed,
    }
    struct Pool {
        senders: Vec<mpsc::Sender<Job>>,
        replies: mpsc::Receiver<(usize, Reply)>,
    }
    impl Pool {
        /// Reorder replies by worker index so scheduling cannot change the summation order.
        fn exchange(&self, job: &Job) -> Result<Vec<Reply>, String> {
            for tx in &self.senders {
                tx.send(job.clone())
                    .map_err(|_| "Harmonic worker stopped")?;
            }
            let mut replies: Vec<Option<Reply>> = (0..self.senders.len()).map(|_| None).collect();
            for _ in 0..replies.len() {
                let (i, reply) = self.replies.recv().map_err(|_| "Harmonic worker stopped")?;
                if matches!(reply, Reply::Failed) {
                    return Err("Harmonic worker failed".into());
                }
                let slot = replies.get_mut(i).ok_or("Invalid harmonic worker index")?;
                if slot.is_some() {
                    return Err("Duplicate harmonic worker reply".into());
                }
                *slot = Some(reply);
            }
            replies
                .into_iter()
                .map(|r| r.ok_or_else(|| "Missing harmonic worker reply".into()))
                .collect()
        }
        fn normal(&self, p: usize) -> Result<(Vec<f64>, Vec<f64>), String> {
            let mut g = Sum::new(index(p, 0));
            let mut b = Sum::new(p);
            for reply in self.exchange(&Job::Normal)? {
                match reply {
                    Reply::Normal(gg, bb) => {
                        g.merge(gg);
                        b.merge(bb);
                    }
                    _ => return Err("Unexpected harmonic worker reply".into()),
                }
            }
            Ok((g.finish(), b.finish()))
        }
        fn residual(
            &self,
            x: &[f64],
            n: usize,
            scale: f64,
            basis: Basis,
        ) -> Result<(Vec<f64>, f64), String> {
            let p = x.len();
            let mut result = Sum::new(p + 1);
            for reply in self.exchange(&Job::Residual(Arc::new(x.to_vec()), basis))? {
                match reply {
                    Reply::Residual(r) => result.merge(r),
                    _ => return Err("Unexpected harmonic worker reply".into()),
                }
            }
            let mut values = result.finish();
            let rms = (values.pop().unwrap() / n as f64).sqrt() * scale;
            Ok((values, rms))
        }
        fn qr(&self, kernel: Kernel) -> Result<Reduced, String> {
            let mut level = Vec::new();
            for reply in self.exchange(&Job::Qr)? {
                match reply {
                    Reply::Qr(Some(r)) => level.push(r),
                    Reply::Qr(None) => {}
                    _ => return Err("Unexpected harmonic worker reply".into()),
                }
            }
            // Merge factors pairwise, carrying an unpaired factor forward to the next level.
            while level.len() > 1 {
                let mut next = Vec::with_capacity(level.len().div_ceil(2));
                let mut iter = level.into_iter();
                while let Some(a) = iter.next() {
                    next.push(match iter.next() {
                        Some(b) => combine(a, b, kernel),
                        None => a,
                    });
                }
                level = next;
            }
            level.pop().ok_or_else(|| "No observations for QR".into())
        }
    }

    struct Worker<'a> {
        data: &'a [Observation],
        model: &'a Model,
        plan: &'a Plan,
        cache: Option<&'a TrigCache>,
        assignment: Vec<usize>,
        ws: Workspace,
        kernel: Kernel,
        projector: Projector,
        scale: f64,
        phases: Vec<(f64, f64)>,
        values: Vec<f64>,
    }
    /// Apply annual phase and amplitude corrections once per projected column pair.
    fn add_annual(target: &mut Sum, canonical: &[f64], y: &YearModel) {
        target.add(0, canonical[0]);
        for k in 0..y.factor.len() {
            let c = canonical[2 * k + 1];
            let s = canonical[2 * k + 2];
            let (sp, cp) = y.phase[k];
            target.add(2 * k + 1, y.factor[k] * (cp * c - sp * s));
            target.add(2 * k + 2, y.factor[k] * (sp * c + cp * s));
        }
    }
    /// Move the annual rotation onto the coefficients so cached columns can be reused.
    fn annual_coefficients(coefficients: &[f64], y: &YearModel) -> Option<Vec<f64>> {
        let mut result = Vec::with_capacity(coefficients.len());
        result.push(coefficients[0]);
        for k in 0..y.factor.len() {
            let a = coefficients[2 * k + 1];
            let b = coefficients[2 * k + 2];
            let (sp, cp) = y.phase[k];
            result.push(y.factor[k] * (a * cp + b * sp));
            result.push(y.factor[k] * (b * cp - a * sp));
        }
        if result.iter().all(|v| v.is_finite()) {
            Some(result)
        } else {
            None
        }
    }
    fn load_values(values: &mut Vec<f64>, data: &[Observation], scale: f64) -> f64 {
        values.clear();
        let mut datum = ScalarSum::default();
        for d in data {
            let height = d.height / scale;
            values.push(height);
            datum.add(height);
        }
        datum.total()
    }

    impl Worker<'_> {
        /// Form each task's Gram matrix and project its observations onto the harmonic basis.
        fn normal(&mut self) -> Reply {
            let p = self.ws.p;
            let mut gram = Sum::new(index(p, 0));
            let mut rhs = Sum::new(p);
            for &id in &self.assignment {
                let task = &self.plan.tasks[id];
                let y = &self.model.years[task.year];
                let mut canonical_rhs = Sum::new(p);
                if let GramPlan::Grid {
                    count,
                    step,
                    missing,
                    extra,
                } = &task.gram
                {
                    regular_gram(
                        &mut gram,
                        self.data[task.begin].time,
                        *count,
                        self.plan.steps[*step].seconds,
                        y,
                        self.model,
                        &mut self.phases,
                    );
                    // Subtract absent rows and add repeated rows
                    // to recover the observed sample weights.
                    for (times, weight) in [(missing, -1.0), (extra, 1.0)] {
                        for block in times.chunks(self.plan.block) {
                            self.ws.fill_times(block, y, self.model, self.cache);
                            self.ws.gram(&mut gram, block.len(), weight, self.kernel);
                        }
                    }
                }
                // Even when the grid supplies the Gram matrix,
                // the projection uses actual heights.
                for span in &task.spans {
                    let step = span.step.map(|i| &self.plan.steps[i]);
                    let numeric_gram = step.is_none() && matches!(task.gram, GramPlan::Runs);
                    if matches!(task.gram, GramPlan::Runs) {
                        if let Some(step) = step {
                            regular_gram(
                                &mut gram,
                                self.data[span.begin].time,
                                span.end - span.begin,
                                step.seconds,
                                y,
                                self.model,
                                &mut self.phases,
                            );
                        }
                    }
                    for block in self.data[span.begin..span.end].chunks(self.plan.block) {
                        let n = block.len();
                        if numeric_gram {
                            self.ws.fill(
                                block,
                                y,
                                self.model,
                                self.scale,
                                self.cache,
                                Basis::Annual,
                            );
                            for i in 0..p {
                                rhs.add(
                                    i,
                                    (self.kernel.dot)(self.ws.column(i, n), &self.ws.rhs[..n]),
                                );
                            }
                            self.ws.gram(&mut gram, n, 1.0, self.kernel);
                        } else if let Some(cache) = self.cache {
                            let datum = load_values(&mut self.values, block, self.scale);
                            self.ws.reserve(n);
                            self.ws.time_indices(
                                block.iter().map(|d| d.time),
                                y.start,
                                Some(cache),
                            );
                            let indices = &self.ws.indices[..n];
                            let consecutive = indices
                                .iter()
                                .enumerate()
                                .all(|(i, &v)| v == indices[0] + i);
                            canonical_rhs.add(0, datum);
                            for k in 0..self.model.speed.len() {
                                let c = cache.column(2 * k);
                                let s = cache.column(2 * k + 1);
                                let (co, si) = if consecutive {
                                    let begin = indices[0];
                                    (
                                        (self.kernel.dot)(&c[begin..begin + n], &self.values),
                                        (self.kernel.dot)(&s[begin..begin + n], &self.values),
                                    )
                                } else {
                                    let mut co = ScalarSum::default();
                                    let mut si = ScalarSum::default();
                                    for (&i, &h) in indices.iter().zip(&self.values) {
                                        co.add(c[i] * h);
                                        si.add(s[i] * h);
                                    }
                                    (co.total(), si.total())
                                };
                                canonical_rhs.add(2 * k + 1, co);
                                canonical_rhs.add(2 * k + 2, si);
                            }
                        } else if let Some(step) = step {
                            let datum = load_values(&mut self.values, block, self.scale);
                            canonical_rhs.add(0, datum);
                            for k in 0..self.model.speed.len() {
                                // Recompute the starting phase periodically
                                // to limit drift in the rotation recurrence.
                                for begin in (0..n).step_by(RESET) {
                                    let end = (begin + RESET).min(n);
                                    let phase =
                                        rotation(self.model.speed[k], block[begin].time - y.start)
                                            .sin_cos();
                                    let (co, si) = (self.projector)(
                                        &self.values[begin..end],
                                        phase,
                                        &step.rotation[k],
                                    );
                                    canonical_rhs.add(2 * k + 1, co);
                                    canonical_rhs.add(2 * k + 2, si);
                                }
                            }
                        } else {
                            self.ws
                                .fill(block, y, self.model, self.scale, None, Basis::Canonical);
                            for i in 0..p {
                                canonical_rhs.add(
                                    i,
                                    (self.kernel.dot)(self.ws.column(i, n), &self.ws.rhs[..n]),
                                );
                            }
                        }
                    }
                }
                add_annual(&mut rhs, &canonical_rhs.finish(), y);
            }
            Reply::Normal(gram, rhs)
        }
        /// Project the residuals back onto the design columns and accumulate their squared norm.
        fn residual(&mut self, coefficients: &[f64], basis: Basis) -> Reply {
            let p = self.ws.p;
            let mut acc = Sum::new(p + 1);
            let mut year = None;
            let mut rotated = None;
            for &id in &self.assignment {
                let task = &self.plan.tasks[id];
                let y = &self.model.years[task.year];
                if basis == Basis::Canonical && year != Some(task.year) {
                    rotated = annual_coefficients(coefficients, y);
                    year = Some(task.year);
                }
                let transformed = if basis == Basis::Canonical {
                    rotated.as_deref()
                } else {
                    None
                };
                let active_basis = if transformed.is_some() {
                    Basis::Canonical
                } else {
                    Basis::Annual
                };
                let x = transformed.unwrap_or(coefficients);
                let mut projections = Sum::new(p);
                for span in &task.spans {
                    for block in self.data[span.begin..span.end].chunks(self.plan.block) {
                        let n = block.len();
                        self.ws
                            .fill(block, y, self.model, self.scale, self.cache, active_basis);
                        let stride = self.ws.stride;
                        for (i, &x) in x.iter().enumerate() {
                            (self.kernel.axpy)(
                                &mut self.ws.rhs[..n],
                                &self.ws.columns[i * stride..i * stride + n],
                                -x,
                            );
                        }
                        for i in 0..p {
                            projections.add(
                                i,
                                (self.kernel.dot)(self.ws.column(i, n), &self.ws.rhs[..n]),
                            );
                        }
                        acc.add(p, (self.kernel.dot)(&self.ws.rhs[..n], &self.ws.rhs[..n]));
                    }
                }
                let projections = projections.finish();
                if active_basis == Basis::Canonical {
                    add_annual(&mut acc, &projections, y);
                } else {
                    for (i, v) in projections.into_iter().enumerate() {
                        acc.add(i, v);
                    }
                }
            }
            Reply::Residual(acc)
        }
        /// Reduce successive blocks without storing the full observation matrix.
        fn qr(&mut self) -> Reply {
            let p = self.ws.p;
            let mut levels: Vec<Option<Reduced>> = Vec::new();
            for &id in &self.assignment {
                let task = &self.plan.tasks[id];
                let y = &self.model.years[task.year];
                for block in self.data[task.begin..task.end].chunks(self.plan.qr_block) {
                    let n = block.len();
                    self.ws
                        .fill(block, y, self.model, self.scale, self.cache, Basis::Annual);
                    let mut r = reduce(
                        &mut self.ws.columns,
                        self.ws.stride,
                        n,
                        p,
                        &mut self.ws.rhs[..n],
                        self.kernel,
                    );
                    let mut level = 0;
                    loop {
                        if level == levels.len() {
                            levels.push(Some(r));
                            break;
                        }
                        match levels[level].take() {
                            Some(a) => {
                                r = combine(a, r, self.kernel);
                                level += 1;
                            }
                            None => {
                                levels[level] = Some(r);
                                break;
                            }
                        }
                    }
                }
            }
            Reply::Qr(
                levels
                    .into_iter()
                    .rev()
                    .flatten()
                    .reduce(|a, b| combine(a, b, self.kernel)),
            )
        }
    }

    /// Assign expensive tasks first to the least loaded worker, then restore time order locally.
    fn assignments(plan: &Plan, workers: usize) -> Vec<Vec<usize>> {
        let mut order: Vec<_> = (0..plan.tasks.len()).collect();
        order.sort_by_key(|&i| std::cmp::Reverse(plan.tasks[i].cost));
        let mut load = vec![0usize; workers];
        let mut assignments = vec![Vec::new(); workers];
        for i in order {
            let worker = (0..workers).min_by_key(|&j| load[j]).unwrap();
            load[worker] = load[worker].saturating_add(plan.tasks[i].cost);
            assignments[worker].push(i);
        }
        for tasks in &mut assignments {
            tasks.sort_unstable();
        }
        assignments
    }

    /// Try the normal equations first when there are enough observations.
    /// Use block QR if conditioning or iterative refinement rules out Cholesky.
    fn solve(
        pool: &Pool,
        model: &Model,
        data: &[Observation],
        scale: f64,
        workers: usize,
        kernel: Kernel,
        cached: bool,
    ) -> Result<Fit, String> {
        let p = 2 * model.speed.len() + 1;
        if data.len() >= p {
            let (g, b) = pool.normal(p)?;
            if let Some(chol) = Cholesky::new(&g, p, kernel) {
                let norms = |v: &[f64]| {
                    v.iter().zip(&chol.scale).fold(
                        (0.0_f64, 0.0_f64),
                        |(raw, scaled), (value, column_scale)| {
                            let value = value.abs();
                            (
                                raw.max(value),
                                scaled.max(value * (column_scale / chol.scale[0])),
                            )
                        },
                    )
                };
                let within_tolerance = |correction: f64, solution: f64| {
                    correction.is_finite()
                        && solution.is_finite()
                        && correction <= 128.0 * f64::EPSILON * solution.max(1.0)
                };
                let mut x = chol.solve(&b, kernel);
                if cached && x.iter().all(|v| v.is_finite()) {
                    let (gradient, _) = pool.residual(&x, data.len(), scale, Basis::Canonical)?;
                    let dx = chol.solve(&gradient, kernel);
                    if dx.iter().all(|v| v.is_finite()) {
                        for (v, d) in x.iter_mut().zip(dx) {
                            *v += d;
                        }
                    }
                }
                // A direct-basis check protects refinement from recurrence drift.
                for _ in 0..4 {
                    if x.iter().any(|v| !v.is_finite()) {
                        break;
                    }
                    let (gradient, rms) = pool.residual(&x, data.len(), scale, Basis::Annual)?;
                    let dx = chol.solve(&gradient, kernel);
                    if dx.iter().any(|v| !v.is_finite()) || !rms.is_finite() {
                        break;
                    }
                    let (correction, scaled_correction) = norms(&dx);
                    let (solution, scaled_solution) = norms(&x);
                    // Require convergence both in the original
                    // coordinates and after column scaling.
                    let converged = within_tolerance(correction, solution)
                        && within_tolerance(scaled_correction, scaled_solution);
                    if converged {
                        for v in &mut x {
                            *v *= scale;
                        }
                        if x.iter().all(|v| v.is_finite()) {
                            return Ok(Fit {
                                coefficients: x,
                                rank: p,
                                rms,
                                solver: "conditioned Cholesky",
                                workers,
                            });
                        }
                        break;
                    }
                    for (v, d) in x.iter_mut().zip(dx) {
                        *v += d;
                    }
                }
            }
        }
        // QR works from the design columns directly, avoiding the squared condition
        // number of the normal equations.
        let mut r = pool.qr(kernel)?;
        let (mut x, rank, solver) = solve_reduced(&mut r, data.len().max(p), kernel)?;
        drop(r);
        let (_, rms) = pool.residual(&x, data.len(), scale, Basis::Annual)?;
        for v in &mut x {
            *v *= scale;
        }
        if !rms.is_finite() || x.iter().any(|v| !v.is_finite()) {
            return Err("Non-finite harmonic solution".into());
        }
        Ok(Fit {
            coefficients: x,
            rank,
            rms,
            solver,
            workers,
        })
    }

    /// Fit all constituents to time-ordered observations within the numerical workspace budget.
    pub(super) fn fit(
        data: &[Observation],
        model: &Model,
        threads: usize,
        memory_mib: usize,
    ) -> Result<Fit, String> {
        let k = model.speed.len();
        let p = k
            .checked_mul(2)
            .and_then(|n| n.checked_add(1))
            .ok_or("Too many constituents")?;
        if data.is_empty()
            || k == 0
            || model.years.is_empty()
            || model.speed.iter().any(|v| !v.is_finite())
            || data.iter().any(|d| !d.height.is_finite())
            || model.years.iter().any(|y| {
                y.phase.len() != k
                    || y.factor.len() != k
                    || y.phase
                        .iter()
                        .any(|(s, c)| !s.is_finite() || !c.is_finite())
                    || y.factor.iter().any(|v| !v.is_finite())
            })
        {
            return Err("Invalid harmonic observations or astronomical parameters".into());
        }
        let squared = p.checked_mul(p).ok_or("Too many constituents")?;
        let budget = memory_mib
            .checked_mul(1024 * 1024)
            .ok_or("Invalid memory budget")?;
        let normal_rows = ((65_536 / p).clamp(128, 2048) / 32) * 32;
        let qr_rows = 1024usize.max(p.saturating_mul(4));
        let stride = normal_rows.max(qr_rows).saturating_add(31) / 32 * 32;
        let blocks = data.len() / qr_rows + model.years.len() + 2;
        let levels = (usize::BITS - blocks.leading_zeros()) as usize;
        // Include both the working columns and the triangular factors awaiting a merge.
        let per_worker = p
            .checked_add(5)
            .and_then(|v| v.checked_mul(stride))
            .and_then(|v| v.checked_mul(16))
            .and_then(|v| {
                squared
                    .checked_mul(64 + 8 * levels)
                    .and_then(|s| v.checked_add(s))
            })
            .ok_or("Numerical workspace is too large")?;
        if per_worker > budget {
            let required_mib = per_worker.div_ceil(1_048_576);
            return Err(format!(
                "Numerical workspace needs at least {required_mib} MiB for all {k} constituents; increase --memory-mib"
            ));
        }
        let plan = make_plan(data, model, p, normal_rows, qr_rows);
        // Reserve room for at least one worker before allocating the shared phase cache.
        let cache_budget = (budget / 4).min(budget.saturating_sub(per_worker));
        let layout = cache_layout(data, model, &plan, cache_budget);
        let cache_bytes = layout.as_ref().map_or(0, |v| v.bytes);
        let available = std::thread::available_parallelism().map_or(1, std::num::NonZero::get);
        let requested = if threads == 0 { available } else { threads };
        let workers = requested
            .min(plan.tasks.len())
            .min((budget - cache_bytes) / per_worker)
            .max(1);
        let cache = layout
            .map(|layout| build_cache(layout, model, workers.min(available).max(1)))
            .transpose()?;
        let groups = assignments(&plan, workers);
        // Normalize observations for the solve. Report
        // coefficients and RMS in the original units.
        let scale = data.iter().map(|d| d.height.abs()).fold(0.0, f64::max);
        let scale = if scale > 0.0 { scale } else { 1.0 };
        let kernel = Kernel::new();
        let projector = projector_kernel();
        std::thread::scope(|scope| {
            let (reply_tx, reply_rx) = mpsc::channel();
            let mut senders = Vec::with_capacity(workers);
            for (id, assignment) in groups.into_iter().enumerate() {
                let (tx, rx) = mpsc::channel();
                senders.push(tx);
                let reply_tx = reply_tx.clone();
                let mut worker = Worker {
                    data,
                    model,
                    plan: &plan,
                    cache: cache.as_ref(),
                    assignment,
                    ws: Workspace::new(p),
                    kernel,
                    projector,
                    scale,
                    phases: Vec::with_capacity(k),
                    values: Vec::with_capacity(plan.block),
                };
                std::thread::Builder::new()
                    .spawn_scoped(scope, move || {
                        while let Ok(job) = rx.recv() {
                            let reply = std::panic::catch_unwind(std::panic::AssertUnwindSafe(
                                || match job {
                                    Job::Normal => worker.normal(),
                                    Job::Residual(x, basis) => worker.residual(&x, basis),
                                    Job::Qr => worker.qr(),
                                },
                            ))
                            .unwrap_or(Reply::Failed);
                            let failed = matches!(reply, Reply::Failed);
                            if reply_tx.send((id, reply)).is_err() || failed {
                                break;
                            }
                        }
                    })
                    .map_err(|error| format!("Cannot start harmonic worker: {error}"))?;
            }
            drop(reply_tx);
            let pool = Pool {
                senders,
                replies: reply_rx,
            };
            solve(&pool, model, data, scale, workers, kernel, cache.is_some())
        })
    }
}

use congen_core::{normalize, parse_legacy_input, start_year, Constituent};
use std::fmt::Write as FmtWrite;
use std::io::{self, BufRead, BufReader, BufWriter, Write as IoWrite};
use std::path::{Path, PathBuf};

const VERSION: &str = "harmgen 3.1.3";
const AVG_SECONDS_YEAR: f64 = 31_556_952.0;
const AVG_SECONDS_MONTH: f64 = 2_629_746.0;
const YEAR_ONE: i64 = start_year(1);

#[cfg(windows)]
#[repr(C)]
#[derive(Default)]
struct CalendarTime {
    sec: i32,
    min: i32,
    hour: i32,
    day: i32,
    month: i32,
    year: i32,
    weekday: i32,
    yearday: i32,
    isdst: i32,
}
#[cfg(windows)]
#[link(name = "ucrt")]
extern "C" {
    fn _localtime64_s(out: *mut CalendarTime, timestamp: *const i64) -> i32;
    fn strftime(
        buffer: *mut i8,
        length: usize,
        format: *const i8,
        time: *const CalendarTime,
    ) -> usize;
}

fn text_bytes(text: &str) -> Vec<u8> {
    if cfg!(windows) {
        text.replace('\n', "\r\n").into_bytes()
    } else {
        text.as_bytes().to_vec()
    }
}
fn stderr(text: &str) {
    let _ = io::stderr().lock().write_all(&text_bytes(text));
}
fn write_text(path: impl AsRef<Path>, text: &str) -> Result<(), String> {
    write_output(path.as_ref(), |out| out.write_all(&text_bytes(text)))
}
fn same_path(a: &Path, b: &Path) -> bool {
    #[cfg(windows)]
    {
        a.as_os_str().eq_ignore_ascii_case(b.as_os_str())
    }
    #[cfg(not(windows))]
    {
        a == b
    }
}
/// Resolve the destination or its existing parent, retaining permissions for replacement.
fn output_target(path: &Path) -> io::Result<(PathBuf, Option<std::fs::Permissions>)> {
    match std::fs::symlink_metadata(path) {
        Ok(_) => {
            let metadata = std::fs::metadata(path)?;
            if !metadata.is_file() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Output is not a regular file",
                ));
            }
            let permissions = metadata.permissions();
            if permissions.readonly() {
                return Err(io::Error::new(
                    io::ErrorKind::PermissionDenied,
                    "Output file is read-only",
                ));
            }
            Ok((std::fs::canonicalize(path)?, Some(permissions)))
        }
        Err(error) if error.kind() == io::ErrorKind::NotFound => {
            let name = path.file_name().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "Output has no file name")
            })?;
            if !path
                .as_os_str()
                .to_string_lossy()
                .ends_with(name.to_string_lossy().as_ref())
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Output must name a file",
                ));
            }
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            let parent = std::fs::canonicalize(parent)?;
            if !parent.is_dir() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "Output parent is not a directory",
                ));
            }
            Ok((parent.join(name), None))
        }
        Err(error) => Err(error),
    }
}

/// Clean up an unfinished temporary file if writing or publishing fails.
struct TemporaryOutput {
    path: PathBuf,
    committed: bool,
}
impl Drop for TemporaryOutput {
    fn drop(&mut self) {
        if !self.committed {
            let _ = std::fs::remove_file(&self.path);
        }
    }
}
/// Stage the complete output beside the destination so a write error leaves the old file intact.
fn write_output(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<std::fs::File>) -> io::Result<()>,
) -> Result<(), String> {
    let result = (|| -> io::Result<()> {
        let (target, permissions) = output_target(path)?;
        let parent = target.parent().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "Output has no parent directory",
            )
        })?;
        let mut created = None;
        let pid = std::process::id();
        for index in 0..128 {
            let temporary = parent.join(format!(".harmgen-{pid}-{index}.tmp"));
            if same_path(&temporary, &target) {
                continue;
            }
            match std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&temporary)
            {
                Ok(file) => {
                    created = Some((
                        TemporaryOutput {
                            path: temporary,
                            committed: false,
                        },
                        file,
                    ));
                    break;
                }
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {}
                Err(error) => return Err(error),
            }
        }
        let (mut temporary, file) = created.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::AlreadyExists,
                "Cannot create temporary output file",
            )
        })?;
        let mut out = BufWriter::with_capacity(128 * 1024, file);
        if let Some(permissions) = permissions {
            out.get_ref().set_permissions(permissions)?;
        }
        write(&mut out)?;
        out.flush()?;
        out.get_ref().sync_all()?;
        drop(out);
        std::fs::rename(&temporary.path, target)?;
        temporary.committed = true;
        Ok(())
    })();
    result.map_err(|error| file_error(path, &error))
}
/// Check for collisions between inputs, final output and any requested intermediate files.
fn validate_outputs(options: &Options) -> Result<(), String> {
    let inputs: Vec<_> = [
        Path::new(&options.constituent_file),
        Path::new(&options.observation_file),
    ]
    .into_iter()
    .map(|path| std::fs::canonicalize(path).map_err(|error| file_error(path, &error)))
    .collect::<Result<_, _>>()?;
    let mut outputs = vec![Path::new(&options.output_file)];
    if !options.no_intermediate {
        outputs.extend([Path::new("oct_input"), Path::new("oct_output")]);
    }
    let mut resolved: Vec<PathBuf> = Vec::with_capacity(outputs.len());
    for path in outputs {
        let (target, _) = output_target(path).map_err(|error| file_error(path, &error))?;
        if inputs.iter().any(|input| same_path(input, &target)) {
            return Err(format!(
                "{}: Output path overlaps an input file",
                path.display()
            ));
        }
        if resolved.iter().any(|output| same_path(output, &target)) {
            return Err(format!("{}: Output paths overlap", path.display()));
        }
        resolved.push(target);
    }
    Ok(())
}
fn file_error(path: &Path, error: &io::Error) -> String {
    let message = match error.kind() {
        io::ErrorKind::NotFound => "No such file or directory".to_owned(),
        io::ErrorKind::PermissionDenied => "Permission denied".to_owned(),
        _ => error.to_string(),
    };
    format!("{}: {}", path.display(), message)
}
fn read_text(path: impl AsRef<Path>) -> Result<String, String> {
    let bytes = std::fs::read(path.as_ref()).map_err(|e| file_error(path.as_ref(), &e))?;
    Ok(match String::from_utf8(bytes) {
        Ok(s) => s,
        Err(e) => e.into_bytes().into_iter().map(char::from).collect(),
    })
}

fn year_of(timestamp: i64) -> Result<u16, String> {
    if timestamp < YEAR_ONE || timestamp >= start_year(4001) {
        return Err("Observation timestamp is outside years 1 through 4000".into());
    }
    let mut y = ((timestamp - YEAR_ONE) / 31_556_952 + 1) as u16;
    if timestamp < start_year(y) {
        y -= 1;
    } else if timestamp >= start_year(y + 1) {
        y += 1;
    }
    Ok(y)
}
fn date(timestamp: i64) -> String {
    let y = year_of(timestamp).unwrap_or(1970);
    let mut days = (timestamp - start_year(y)) / 86400;
    let leap = y.is_multiple_of(4) && (!y.is_multiple_of(100) || y.is_multiple_of(400));
    let month_days = [
        31,
        if leap { 29 } else { 28 },
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ];
    let mut m = 0;
    while m < 11 && days >= month_days[m] {
        days -= month_days[m];
        m += 1;
    }
    format!("{y:04}-{:02}-{:02}", m + 1, days + 1)
}
fn current_local_time() -> String {
    let t = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs() as i64;
    #[cfg(windows)]
    // SAFETY: the UCRT receives a valid calendar structure, a terminated
    // format string and the exact capacity of the output buffer.
    unsafe {
        let mut tm = CalendarTime::default();
        if _localtime64_s(&mut tm, &t) == 0 {
            let mut result = [0u8; 256];
            let count = strftime(
                result.as_mut_ptr().cast(),
                result.len(),
                c"%Y-%m-%d %H:%M %Z".as_ptr(),
                &tm,
            );
            if count != 0 {
                return String::from_utf8_lossy(&result[..count]).into_owned();
            }
        }
    }
    format!(
        "{} {:02}:{:02} UTC",
        date(t),
        (t / 3600).rem_euclid(24),
        (t / 60).rem_euclid(60)
    )
}

struct Observation {
    time: i64,
    height: f64,
}
/// Read Unix timestamp and height pairs. A line break may occur between the two tokens.
fn observations(path: &Path) -> Result<Vec<Observation>, String> {
    let file = std::fs::File::open(path).map_err(|e| file_error(path, &e))?;
    let mut reader = BufReader::with_capacity(128 * 1024, file);
    let mut line = String::new();
    let mut result = Vec::new();
    let mut pending = None;
    let mut line_number = 0;
    loop {
        line.clear();
        let count = reader
            .read_line(&mut line)
            .map_err(|e| file_error(path, &e))?;
        if count == 0 {
            break;
        }
        line_number += 1;
        for token in line.split_ascii_whitespace() {
            let error = || format!("Error at line {line_number} of time series file");
            if let Some(time) = pending.take() {
                let height: f64 = token.parse().map_err(|_| error())?;
                if !height.is_finite() {
                    return Err(error());
                }
                result.push(Observation { time, height });
            } else {
                let time: i64 = token.parse().map_err(|_| error())?;
                if time < YEAR_ONE || time >= start_year(4001) {
                    return Err("Observation timestamp is outside years 1 through 4000".into());
                }
                pending = Some(time);
            }
        }
    }
    if pending.is_some() {
        return Err("Incomplete final observation in time series file".into());
    }
    if result.is_empty() {
        return Err("No data found in time series file".into());
    }
    result.shrink_to_fit();
    Ok(result)
}

struct Options {
    name: String,
    original_name: String,
    station_id_context: String,
    station_id: String,
    coordinates: Option<(f64, f64)>,
    timezone: String,
    country: String,
    units: String,
    min_dir: Option<u32>,
    max_dir: Option<u32>,
    legalese: String,
    notes: String,
    comments: String,
    source: String,
    restriction: String,
    xfields: String,
    datum: String,
    datum_override: Option<f64>,
    maxconstituents: u32,
    minamplitude: f64,
    full_precision: bool,
    no_intermediate: bool,
    threads: usize,
    memory_mib: usize,
    constituent_file: String,
    observation_file: String,
    output_file: String,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            name: "New unnamed station from Harmgen".into(),
            original_name: String::new(),
            station_id_context: String::new(),
            station_id: String::new(),
            coordinates: None,
            timezone: ":UTC".into(),
            country: String::new(),
            units: "meters".into(),
            min_dir: None,
            max_dir: None,
            legalese: String::new(),
            notes: String::new(),
            comments: String::new(),
            source: VERSION.into(),
            restriction: "Do not distribute".into(),
            xfields: String::new(),
            datum: "Unspecified".into(),
            datum_override: None,
            maxconstituents: 0,
            minamplitude: 0.,
            full_precision: false,
            no_intermediate: false,
            threads: 0,
            memory_mib: 128,
            constituent_file: String::new(),
            observation_file: String::new(),
            output_file: String::new(),
        }
    }
}
const USAGE: &str = "Usage: harmgen [--name \"Station name\"]
               [--original_name \"Original station name\"]
               [--station_id_context \"Organization assigning ID\"]
               [--station_id \"ID\"]
               [--coordinates N.NNNNN N.NNNNN]    -90..90 °N  -180..180 °E
               [--timezone \"Zoneinfo time zone spec\"]
               [--country \"Country\"]
               [--units meters|feet|knots]
               [--min_dir N]                       0..359 ° true
               [--max_dir N]                       0..359 ° true
               [--legalese \"1-line legal notice\"]
               [--notes \"Warnings to users\"]
               [--comments \"Info about this station\"]
               [--source \"Harmgen using data from XYZ\"]
               [--restriction \"Public domain\"]
               [--xfields \"EtCetera:  Et cetera.\"]
               [--datum \"Lowest Astronomical Tide\"]
               [--datum_override N.NN]
               [--full-precision]
               [--threads N]                     0 = automatic
               [--memory-mib N]                  numerical workspace, default 128
               [--no-intermediate]
               [--maxconstituents N]              accepted; no filtering
               [--minamplitude N.NN]             accepted; no filtering
               [--force]                          accepted; retain all constituents
               congen-input-file.txt
               time-series-input-file.txt
               output-file.sql
";
/// Parse fitting controls and station metadata before the three positional file arguments.
fn parse_options(args: &[String]) -> Result<Options, ()> {
    let mut result = Options::default();
    let mut at = 0;
    while at < args.len() {
        let key = args[at].as_str();
        if key == "--force" || key == "--full-precision" || key == "--no-intermediate" {
            if key == "--full-precision" {
                result.full_precision = true;
            }
            if key == "--no-intermediate" {
                result.no_intermediate = true;
            }
            at += 1;
            continue;
        }
        let field = match key {
            "--name" => Some(&mut result.name),
            "--original_name" => Some(&mut result.original_name),
            "--station_id_context" => Some(&mut result.station_id_context),
            "--station_id" => Some(&mut result.station_id),
            "--timezone" => Some(&mut result.timezone),
            "--country" => Some(&mut result.country),
            "--units" => Some(&mut result.units),
            "--legalese" => Some(&mut result.legalese),
            "--notes" => Some(&mut result.notes),
            "--comments" => Some(&mut result.comments),
            "--source" => Some(&mut result.source),
            "--restriction" => Some(&mut result.restriction),
            "--xfields" => Some(&mut result.xfields),
            "--datum" => Some(&mut result.datum),
            _ => None,
        };
        if let Some(field) = field {
            at += 1;
            *field = args.get(at).ok_or(())?.clone();
            at += 1;
            continue;
        }
        match key {
            "--threads" | "--memory-mib" => {
                at += 1;
                let value: usize = args.get(at).ok_or(())?.trim().parse().map_err(|_| ())?;
                if key == "--threads" {
                    result.threads = value;
                } else {
                    if value == 0 {
                        return Err(());
                    }
                    result.memory_mib = value;
                }
            }
            "--coordinates" => {
                at += 1;
                let lat: f64 = args.get(at).ok_or(())?.trim().parse().map_err(|_| ())?;
                at += 1;
                let lon: f64 = args.get(at).ok_or(())?.trim().parse().map_err(|_| ())?;
                if !(-90.0..=90.0).contains(&lat) || !(-180.0..=180.0).contains(&lon) {
                    return Err(());
                }
                result.coordinates = Some((lat, lon));
            }
            "--min_dir" | "--max_dir" | "--maxconstituents" => {
                at += 1;
                let val: u32 = args.get(at).ok_or(())?.trim().parse().map_err(|_| ())?;
                if key == "--maxconstituents" {
                    result.maxconstituents = val;
                } else {
                    if val >= 360 {
                        return Err(());
                    }
                    if key == "--min_dir" {
                        result.min_dir = Some(val);
                    } else {
                        result.max_dir = Some(val);
                    }
                }
            }
            "--datum_override" | "--minamplitude" => {
                at += 1;
                let val: f64 = args.get(at).ok_or(())?.trim().parse().map_err(|_| ())?;
                if !val.is_finite() {
                    return Err(());
                }
                if key == "--datum_override" {
                    result.datum_override = Some(val);
                } else {
                    result.minamplitude = val;
                }
            }
            _ => break,
        }
        at += 1;
    }
    if args.len() - at != 3 {
        return Err(());
    }
    result.constituent_file = args[at].clone();
    result.observation_file = args[at + 1].clone();
    result.output_file = args[at + 2].clone();
    Ok(result)
}

fn sql_quote(text: &str) -> String {
    if text.is_empty() {
        "DEFAULT".into()
    } else {
        format!("'{}'", text.replace('\'', "''"))
    }
}
/// Reproduce the precision of the intermediate text format in memory.
fn quantize(value: f64, precision: usize) -> f64 {
    format!("{value:.precision$}").parse().unwrap_or(value)
}

/// Convert constituent-major tables to annual models and optionally write the fitting input.
fn prepare_data(
    constituents: &[Constituent],
    data: &[Observation],
    first_year: u16,
    last_year: u16,
    full_precision: bool,
    intermediate: bool,
) -> Result<fitting::Model, String> {
    let path = Path::new("oct_input");
    let eol = if cfg!(windows) { "\r\n" } else { "\n" };
    let nc = constituents.len();
    let ny = usize::from(last_year - first_year + 1);
    let mut years: Vec<_> = (first_year..=last_year)
        .map(|year| fitting::YearModel {
            start: start_year(year),
            phase: Vec::with_capacity(nc),
            factor: Vec::with_capacity(nc),
        })
        .collect();
    let speeds: Vec<_> = constituents
        .iter()
        .map(|c| {
            if full_precision {
                c.speed
            } else {
                quantize(c.speed, 7)
            }
        })
        .collect();
    let write = |out: &mut BufWriter<std::fs::File>| -> io::Result<()> {
        write!(out, "{nc}{eol}")?;
        for &s in &speeds {
            if full_precision {
                write!(out, "{s:.17e}{eol}")?;
            } else {
                write!(out, "{s:.7}{eol}")?;
            }
        }
        write!(out, "{}{eol}", data.len())?;
        for d in data {
            let year = year_of(d.time).expect("validated observation") - first_year + 1;
            if full_precision {
                write!(
                    out,
                    "{:.17e} {:.17e} {year}{eol}",
                    d.time as f64 / 3600.0,
                    d.height
                )?;
            } else {
                write!(
                    out,
                    "{:.16} {:.16} {year}{eol}",
                    d.time as f64 / 3600.0,
                    d.height
                )?;
            }
        }
        write!(out, "{ny}{eol}")?;
        for c in constituents {
            for f in &c.f {
                if full_precision {
                    write!(out, "{f:.17e} ")?;
                } else {
                    write!(out, "{f:.4} ")?;
                }
            }
        }
        write!(out, "{eol}")?;
        for c in constituents {
            for (j, y) in years.iter().enumerate() {
                // The intermediate format measures time from the Unix epoch, so shift
                // the January 1 phase back to that origin.
                let eq = c.equilibrium_argument[j] - c.speed * (y.start as f64 / 3600.0);
                write!(out, "{} ", normalize(eq, 16))?;
            }
        }
        write!(out, "{eol}")
    };
    if intermediate {
        write_output(path, write)?;
    }
    // Use annual reference phases rather than large absolute-time arguments.
    for (k, c) in constituents.iter().enumerate() {
        for (j, y) in years.iter_mut().enumerate() {
            let hours = y.start as f64 / 3600.0;
            let phase = if full_precision {
                c.equilibrium_argument[j].rem_euclid(360.0).to_radians()
            } else {
                let eq = normalize(c.equilibrium_argument[j] - c.speed * hours, 16);
                let eq = eq
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| "Invalid equilibrium argument")?;
                // Match the legacy angular-speed and nodal-factor rounding.
                speeds[k] * (std::f64::consts::PI / 180.0) * hours
                    + eq * std::f64::consts::PI / 180.0
            };
            let (sin, cos) = phase.sin_cos();
            y.phase.push((sin, cos));
            y.factor.push(if full_precision {
                c.f[j]
            } else {
                quantize(c.f[j], 4)
            });
        }
    }
    Ok(fitting::Model {
        first_year,
        speed: speeds,
        years,
    })
}

/// Warn when the observation span covers less than about one beat cycle
/// between adjacent speeds or between a slow term and the constant datum.
fn rayleigh_check(constituents: &[Constituent], first: i64, last: i64) -> String {
    let length = (last - first) as f64 / AVG_SECONDS_YEAR;
    let rot = 8765.82 / 360.0;
    let mut warning = String::new();
    for c in constituents {
        if c.speed.abs() * rot * length < 0.99 {
            writeln!(
                warning,
                "The time series of length {length:.6} average Gregorian years \
                 may not resolve {} ({:.7} deg/hr) from the datum.",
                c.name, c.speed
            )
            .unwrap();
        }
    }
    for pair in constituents.windows(2) {
        let delta = (pair[1].speed - pair[0].speed).abs() * rot;
        if delta * length < 0.99 {
            writeln!(
                warning,
                "The time series may not separate {} ({:.7} deg/hr) and {} ({:.7} deg/hr): \
                 delta = {delta:.6} rotations/year.",
                pair[0].name, pair[0].speed, pair[1].name, pair[1].speed
            )
            .unwrap();
        }
    }
    warning
}

struct Constant<'a> {
    name: &'a str,
    amplitude: f64,
    phase: f64,
}

/// Emit the station and fitted constants with the diagnostics for this observation span.
fn sql(
    options: &Options,
    constants: &[Constant<'_>],
    datum: f64,
    data: &[Observation],
    bad: bool,
    rank: usize,
) -> String {
    let first = data[0].time;
    let last = data[data.len() - 1].time;
    let n = data.len();
    let original_count = constants.len();
    let mut comments = format!(
        "Harmonic constants derived by {VERSION} {}\n\
         using {n} observations from {} to {}\n\
         number of constituents tried = {original_count}",
        current_local_time(),
        date(first),
        date(last)
    );
    if bad {
        comments
            .push_str("\nRayleigh resolution warnings were reported; all constituents retained");
    }
    if rank < 2 * original_count + 1 {
        write!(
            comments,
            "\nnumerical rank = {rank}/{}; minimum-norm solution, \
             individual constants may not be identifiable",
            2 * original_count + 1
        )
        .unwrap();
    }
    if options.full_precision {
        comments.push_str("\nfull-precision astronomical parameters");
    }
    if !options.comments.is_empty() {
        comments.push_str("\n\n");
        comments.push_str(&options.comments);
    }
    let mut out = String::from(concat!(
        "-- Harmonic constants derived by Harmgen.  This is an SQL script that\n",
        "-- adds the new station to an existing Harmbase2 database:\n",
        "--     psql harmbase2 < this-script.sql\n",
        "\n",
        "-- Load the new harmonic constants into a temporary table.\n",
        "create temp table tempconstants (name text,\n",
        "                                 phase double precision,\n",
        "                                 amp double precision);\n",
        "copy tempconstants (name, amp, phase) from stdin CSV;\n",
    ));
    for c in constants {
        if c.name
            .bytes()
            .any(|b| matches!(b, b',' | b'"' | b'\r' | b'\n'))
        {
            write!(out, "\"{}\"", c.name.replace('"', "\"\"")).unwrap();
        } else {
            out.push_str(c.name);
        }
        writeln!(out, ", {:.17e}, {}", c.amplitude, normalize(c.phase, 16)).unwrap();
    }
    out.push_str(
        "\\.\n\n-- Create the new station.\nwith newindex as (\n  insert into data_sets (name,\n",
    );
    for field in [
        "original_name",
        "station_id_context",
        "station_id",
        "lat",
        "lng",
        "timezone",
        "country",
        "units",
        "min_dir",
        "max_dir",
        "legalese",
        "notes",
        "comments",
        "source",
        "restriction",
        "xfields",
        "meridian",
        "datumkind",
        "datum",
        "months_on_station",
    ] {
        writeln!(out, "\t\t\t {field},").unwrap();
    }
    out.push_str("\t\t\t last_date_on_station)\n");
    let coordinate = |latitude: bool| {
        options
            .coordinates
            .map(|(lat, lon)| format!("{:.5}", if latitude { lat } else { lon }))
            .unwrap_or("DEFAULT".into())
    };
    let values = [
        sql_quote(&options.name),
        sql_quote(&options.original_name),
        sql_quote(&options.station_id_context),
        sql_quote(&options.station_id),
        coordinate(true),
        coordinate(false),
        sql_quote(&options.timezone),
        sql_quote(&options.country),
        sql_quote(&options.units),
        options
            .min_dir
            .map(|v| v.to_string())
            .unwrap_or("DEFAULT".into()),
        options
            .max_dir
            .map(|v| v.to_string())
            .unwrap_or("DEFAULT".into()),
        sql_quote(&options.legalese),
        sql_quote(&options.notes),
        sql_quote(&comments),
        sql_quote(&options.source),
        sql_quote(&options.restriction),
        sql_quote(&options.xfields),
        "'0:00'".into(),
        sql_quote(&options.datum),
        format!("{:.17e}", options.datum_override.unwrap_or(datum)),
        format!(
            "{}",
            ((last - first) as f64 / AVG_SECONDS_MONTH + 0.5).floor() as u32
        ),
    ];
    writeln!(out, "    values ({},", values[0]).unwrap();
    for v in &values[1..] {
        writeln!(out, "\t    {v},").unwrap();
    }
    writeln!(out, "\t    'J{}')", last.div_euclid(86400) + 2440588).unwrap();
    out.push_str(concat!(
        "    returning index)\n",
        "  insert into constants (index, name, phase, amp)\n",
        "    select index, name, phase, amp from newindex cross join tempconstants;\n",
        "\n",
        "-- End of script\n",
    ));
    out
}

/// Derive the astronomical year range from the observations and fit every requested term.
fn run(options: &Options) -> Result<(), String> {
    validate_outputs(options)?;
    let definition = read_text(&options.constituent_file)?;
    let mut data = observations(Path::new(&options.observation_file))?;
    let first = data.iter().map(|d| d.time).min().unwrap();
    let last = data.iter().map(|d| d.time).max().unwrap();
    let first_year = year_of(first)?;
    let last_year = year_of(last)?;
    let mut constituents = parse_legacy_input(&definition, first_year, last_year, 1900)
        .map_err(|line| format!("Error on line {line} of {}", options.constituent_file))?;
    if constituents.is_empty() {
        return Err("No constituents found!".into());
    }
    let original_count = constituents.len();
    // Sorting by speed puts the closest frequencies next to each other for the Rayleigh check.
    constituents.sort_by(|a, b| a.speed.total_cmp(&b.speed));
    let warning = rayleigh_check(&constituents, first, last);
    let bad = !warning.is_empty();
    if bad {
        stderr(&warning);
    }
    if options.maxconstituents > 0 || options.minamplitude != 0.0 {
        stderr("Constituent filtering options are ignored; all constituents are retained.\n");
    }
    let model = prepare_data(
        &constituents,
        &data,
        first_year,
        last_year,
        options.full_precision,
        !options.no_intermediate,
    )?;
    if !options.full_precision {
        for d in &mut data {
            // Decimal rounding cannot change f64 values of magnitude >= 1.
            if d.height.abs() < 1.0 {
                d.height = quantize(d.height, 16);
            }
        }
    }
    // The fitting plan needs chronological samples, including any repeated timestamps.
    if data.windows(2).any(|w| w[0].time > w[1].time) {
        data.sort_unstable_by_key(|d| d.time);
    }
    let fit = fitting::fit(&data, &model, options.threads, options.memory_mib)?;
    stderr(&format!(
        "{}: {} observations, {} constituents, {} workers; rank {}/{}; residual RMS {:.9e}\n",
        fit.solver,
        data.len(),
        original_count,
        fit.workers,
        fit.rank,
        2 * original_count + 1,
        fit.rms
    ));
    if fit.rank < 2 * original_count + 1 {
        stderr("Warning: rank-deficient harmonic system; \
             minimum-norm coefficients are reported for every constituent. Individual amplitudes and phases may not be uniquely determined.\n");
    }
    // Convert each cosine/sine pair into amplitude and phase lag in degrees.
    let datum = fit.coefficients[0];
    let mut constants = Vec::with_capacity(original_count);
    let mut fitted = (!options.no_intermediate).then(|| format!("{datum:.17e}\n"));
    for (i, c) in constituents.iter().enumerate() {
        let cos = fit.coefficients[2 * i + 1];
        let sin = fit.coefficients[2 * i + 2];
        let amplitude = cos.hypot(sin);
        let phase = sin.atan2(cos).to_degrees();
        if !amplitude.is_finite() || !phase.is_finite() {
            return Err("Non-finite harmonic constant".into());
        }
        if let Some(output) = &mut fitted {
            writeln!(output, "{amplitude:.17e} {phase:.17e}").unwrap();
        }
        constants.push(Constant {
            name: &c.name,
            amplitude,
            phase,
        });
    }
    if let Some(fitted) = fitted {
        write_text("oct_output", &fitted)?;
    }
    let output = sql(options, &constants, datum, &data, bad, fit.rank);
    write_text(&options.output_file, &output)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Ok(options) = parse_options(&args) else {
        stderr(&format!("This is {VERSION}\n\n{USAGE}"));
        std::process::exit(-1);
    };
    if let Err(message) = run(&options) {
        if !message.is_empty() {
            stderr(&format!("{message}\n"));
        }
        std::process::exit(-1);
    }
}
