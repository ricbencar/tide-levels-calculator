// ============================================================================
// congen.rs
//
// Calculate tidal constituent speeds, equilibrium arguments, and nodal
// factors for the requested years.
//
// Basic, Compound and Doodson definitions are read from standard input and evaluated
// with double-precision astronomical calculations. Solar and lunar arguments,
// the lunar node and orbital inclination determine annual equilibrium phases and
// nodal amplitude factors. Compound constituents combine the base constituents;
// Doodson satellite terms contribute phase and amplitude corrections.
// The selected epoch controls the constituent speeds, while each requested year
// receives its own astronomical coefficients. Results are written as harmonic text
// or as a version 2 TCD containing constituent tables without station records.
// A separate diagnostic mode reproduces the implemented Schureman reference tables.
//
// Credits and original licence:
// Original Congen/libcongen: David Flater, copyright (C) 1997.
// Astronomical methods draw on Paul Schureman; contributions by Ed Wallner.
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
//   rustc --edition=2021 --target x86_64-pc-windows-gnu -C linker=gcc -C opt-level=3 -C codegen-units=1 -C lto=fat -C target-cpu=native -C prefer-dynamic=no -C panic=unwind -C strip=symbols "congen.rs" -o "congen.exe"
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
//     congen.rs -o congen
// ============================================================================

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
    pub(super) fn start_year(year: u16) -> i64 {
        let y = year as i64 - 1;
        -62135596800 + y * 31536000 + (y / 4 - y / 100 + y / 400) * 86400
    }
    /// Average consecutive year boundaries so leap years contribute their extra day.
    pub(super) fn mid_year(year: u16) -> i64 {
        (start_year(year) + start_year(year + 1)) / 2
    }
    /// Julian centuries of 36,525 days since noon on December 31, 1899.
    fn centuries(t: i64) -> f64 {
        (t + 2209032000) as f64 / 3155760000.0
    }
    /// Evaluate the six terms of the equilibrium argument or their rates per Julian century.
    /// The final term carries the constant phase offset and has zero derivative.
    pub(super) fn v_terms(t: i64, derivative: bool) -> [f64; 6] {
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
        evaluate(t, derivative, C0, C1, C2, C3)
    }
    /// Lunar node, lunar perigee and solar perigee terms used in the nodal corrections.
    pub(super) fn midyear_terms(t: i64, derivative: bool) -> [f64; 3] {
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
        evaluate(t, derivative, C0, C1, C2, C3)
    }

    /// Evaluate the cubic polynomials and their analytic derivatives with the same coefficients.
    fn evaluate<const N: usize>(
        t: i64,
        derivative: bool,
        c0: [f64; N],
        c1: [f64; N],
        c2: [f64; N],
        c3: [f64; N],
    ) -> [f64; N] {
        let t1 = centuries(t);
        let t2 = t1 * t1;
        std::array::from_fn(|i| {
            if derivative {
                c1[i] + 2.0 * t1 * c2[i] + 3.0 * t2 * c3[i]
            } else {
                c0[i] + t1 * c1[i] + t2 * c2[i] + t2 * t1 * c3[i]
            }
        })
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
    pub(super) fn inclination(n: f64) -> f64 {
        DEG * cos_i(n).acos()
    }
    pub(super) fn nu(n: f64) -> f64 {
        DEG * sin_nu(n).asin()
    }
    pub(super) fn xi(n: f64) -> f64 {
        n - atan2d(
            sind(OMEGA) * sind(n) / sin_i(n),
            cosd(n) * cos_nu(n) + sind(n) * sin_nu(n) * cosd(OMEGA),
        )
    }
    pub(super) fn nu_prime(n: f64) -> f64 {
        let t = sind(inclination(n) * 2.0);
        atan2d(t * sin_nu(n), t * cos_nu(n) + 0.3347)
    }
    pub(super) fn twice_nu_double_prime(n: f64) -> f64 {
        let mut t = sin_i(n);
        let t2 = nu(n) * 2.0;
        t *= t;
        atan2d(t * sind(t2), t * cosd(t2) + 0.0727)
    }
    pub(super) fn q(p: f64) -> f64 {
        atan2d(0.483 * sind(p), cosd(p))
    }
    pub(super) fn qa(p: f64) -> f64 {
        1.0 / (2.31 + 1.435 * cosd(2.0 * p)).sqrt()
    }
    pub(super) fn r(p: f64, i: f64) -> f64 {
        let c = 1.0 / tand(i / 2.0);
        atan2d(sind(2.0 * p), c * c / 6.0 - cosd(2.0 * p))
    }
    pub(super) fn ra(p: f64, i: f64) -> f64 {
        let mut t = tand(i / 2.0);
        t *= t;
        1.0 / (1.0 - 12.0 * t * cosd(2.0 * p) + 36.0 * t * t).sqrt()
    }
    /// Select the nodal amplitude formula by its input code. Unknown codes reject the definition.
    pub(super) fn factor(formula: u8, i: f64, p: f64, n: f64) -> Option<f64> {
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
    /// Format a signed angle using the positive representative at the half-turn boundary.
    pub(super) fn snormalize(mut degrees: f64, decimals: usize) -> String {
        degrees %= 360.0;
        if degrees <= -180.0 {
            degrees += 360.0;
        } else if degrees > 180.0 {
            degrees -= 360.0;
        }
        let sign = if degrees.is_sign_negative() { "-" } else { " " };
        let value = format!("{}{:.*}", sign, decimals, degrees.abs());
        let mut s = format!("{:>width$}", value, width = 5 + decimals);
        if s.starts_with("-18") {
            s.replace_range(..1, " ");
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
            let m = midyear_terms(mid_year(year), false);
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
            let m = midyear_terms(mid_year(y), false);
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
            self.skip();
            if self.eof {
                return None;
            }
            let b = self.s.as_bytes();
            if b[self.pos] == b'-' {
                return None;
            }
            if b[self.pos] == b'+' {
                self.pos += 1;
            }
            let start = self.pos;
            while self.pos < b.len() && b[self.pos].is_ascii_digit() {
                self.pos += 1;
            }
            self.eof = self.pos == b.len();
            if self.pos == start {
                return None;
            }
            let n = self.s[start..self.pos].parse::<u32>().ok()?;
            Some(n)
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
                        match s.number() {
                            Some(v) => *c = v,
                            None => break,
                        }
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
                    if ns > 4096 {
                        return Err(line_no);
                    }
                    let mut satellites = Vec::with_capacity(ns as usize);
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

mod tcd {
    use std::{collections::BTreeMap, fs, path::Path};

    /// Constituent-only TCD image. This format has no station records.
    /// Constituent indices align names and speeds with rows of annual data.
    /// Column zero corresponds to `start_year`.
    pub(super) struct Database {
        start_year: i32,
        number_of_years: usize,
        constituents: Vec<String>,
        speeds: Vec<f64>,
        equilibrium: Vec<Vec<f64>>,
        node_factors: Vec<Vec<f64>>,
        level_units: Vec<String>,
        dir_units: Vec<String>,
        restrictions: Vec<String>,
        tzfiles: Vec<String>,
        countries: Vec<String>,
        datums: Vec<String>,
        legaleses: Vec<String>,
    }

    /// Compute the reflected CRC-32 of the entire padded ASCII header.
    fn crc32(bytes: &[u8]) -> u32 {
        let mut crc = !0u32;
        for &byte in bytes {
            crc ^= u32::from(byte);
            for _ in 0..8 {
                crc = (crc >> 1) ^ (0xedb88320u32 & (0u32.wrapping_sub(crc & 1)));
            }
        }
        !crc
    }

    /// Level units distinguish heights, current speeds and signed squared speeds.
    fn default_level_unit() -> Vec<String> {
        vec![
            "Unknown".into(),
            "feet".into(),
            "meters".into(),
            "knots".into(),
            "knots^2".into(),
        ]
    }
    fn default_dir_unit() -> Vec<String> {
        vec!["Unknown".into(), "degrees true".into(), "degrees".into()]
    }
    fn default_restriction() -> Vec<String> {
        vec!["Public Domain".into(), "DoD/DoD Contractors Only".into()]
    }
    fn default_legalese() -> Vec<String> {
        vec!["NULL".into()]
    }
    /// Datum index zero denotes an unknown vertical reference.
    fn default_datum() -> Vec<String> {
        vec![
            "Unknown".into(),
            "Mean Sea Level".into(),
            "Mean Low Water".into(),
            "Mean Lower Low Water".into(),
            "Mean High Water".into(),
            "Mean Higher High Water".into(),
            "Mean Lower High Water".into(),
            "Mean Higher Low Water".into(),
            "Mean Low Water Springs".into(),
            "Mean Lower Low Water Springs".into(),
            "Mean Low Water Neaps".into(),
            "Mean High Water Neaps".into(),
            "Mean High Water Springs".into(),
            "Mean Higher High Water Springs".into(),
            "Indian Spring Low Water".into(),
            "Equatorial Spring Low Water".into(),
            "Lowest Normal Low Water".into(),
            "Lowest Low Water".into(),
            "Lowest Possible Low Water".into(),
            "Lowest Astronomical Tide".into(),
            "International Great Lakes Datum(1955)".into(),
            "Lower Low Water, Large Tide".into(),
            "Lowest Normal Tide".into(),
            "Higher High Water, Large Tide".into(),
            "Mean Water Level".into(),
            "Higher High Water, Mean Tide".into(),
            "Lower Low Water, Mean Tide".into(),
            "Mean Tide Level".into(),
            "World Geodetic System (1984)".into(),
            "National Geodetic Vertical Datum".into(),
            "Gulf Coast Low Water Datum".into(),
            "Approximate Level of Mean Sea Level".into(),
            "Approximate Level of Mean Low Water".into(),
            "Approximate Level of Mean Lower Low Water".into(),
            "Approximate Level of Mean High Water".into(),
            "Approximate Level of Mean Higher High Water".into(),
            "Approximate Level of Mean Lower High Water".into(),
            "Approximate Level of Mean Higher Low Water".into(),
            "Approximate Level of Mean Low Water Springs".into(),
            "Approximate Level of Mean Lower Low Water Springs".into(),
            "Approximate Level of Mean Low Water Neaps".into(),
            "Approximate Level of Mean High Water Neaps".into(),
            "Approximate Level of Mean High Water Springs".into(),
            "Approximate Level of Mean Higher High Water Springs".into(),
            "Approximate Level of Indian Spring Low Water".into(),
            "Approximate Level of Equatorial Spring Low Water".into(),
            "Approximate Level of Lowest Normal Low Water".into(),
            "Approximate Level of Lowest Low Water".into(),
            "Approximate Level of Lowest Possible Low Water".into(),
            "Approximate Level of Lowest Astronomical Tide".into(),
            "Approximate Level of International Great Lakes Datum (1955)".into(),
            "Approximate Level of Lower Low Water, Large Tide".into(),
            "Approximate Level of Lowest Normal Tide".into(),
            "Approximate Level of Higher High Water, Large Tide".into(),
            "Approximate Level of Mean Water Level".into(),
            "Approximate Level of Higher High Water, Mean Tide".into(),
            "Approximate Level of Lower Low Water, Mean Tide".into(),
            "Approximate Level of Mean Tide Level".into(),
            "Approximate Level of World Geodetic System (1984)".into(),
            "Approximate Level of National Geodetic Vertical Datum".into(),
            "Approximate Level of Gulf Coast Low Water Datum".into(),
        ]
    }
    /// Station records store country indices. Preserve the legacy names and ordering.
    fn default_country() -> Vec<String> {
        vec![
            "Unknown".into(),
            "Afghanistan".into(),
            "Albania".into(),
            "Algeria".into(),
            "Andorra".into(),
            "Angola".into(),
            "Anguilla".into(),
            "Antarctica".into(),
            "Antigua & Barbuda".into(),
            "Argentina".into(),
            "Armenia".into(),
            "Aruba".into(),
            "Australia".into(),
            "Austria".into(),
            "Azerbaijan".into(),
            "Bahamas".into(),
            "Bahrain".into(),
            "Bangladesh".into(),
            "Barbados".into(),
            "Belarus".into(),
            "Belgium".into(),
            "Belize".into(),
            "Benin".into(),
            "Bermuda".into(),
            "Bhutan".into(),
            "Bolivia".into(),
            "Bosnia & Herzegovina".into(),
            "Botswana".into(),
            "Bouvet Island".into(),
            "Brazil".into(),
            "Britain (UK)".into(),
            "British Indian Ocean Territory".into(),
            "Brunei".into(),
            "Bulgaria".into(),
            "Burkina Faso".into(),
            "Burundi".into(),
            "Cambodia".into(),
            "Cameroon".into(),
            "Canada".into(),
            "Cape Verde".into(),
            "Cayman Islands".into(),
            "Central African Rep.".into(),
            "Chad".into(),
            "Chile".into(),
            "China".into(),
            "Christmas Island".into(),
            "Cocos (Keeling) Islands".into(),
            "Colombia".into(),
            "Comoros".into(),
            "Congo (Dem. Rep.)".into(),
            "Congo (Rep.)".into(),
            "Cook Islands".into(),
            "Costa Rica".into(),
            "Cote d'Ivoire".into(),
            "Croatia".into(),
            "Cuba".into(),
            "Cyprus".into(),
            "Czech Republic".into(),
            "Denmark".into(),
            "Djibouti".into(),
            "Dominica".into(),
            "Dominican Republic".into(),
            "East Timor".into(),
            "Ecuador".into(),
            "Egypt".into(),
            "El Salvador".into(),
            "Equatorial Guinea".into(),
            "Eritrea".into(),
            "Estonia".into(),
            "Ethiopia".into(),
            "Faeroe Islands".into(),
            "Falkland Islands".into(),
            "Fiji".into(),
            "Finland".into(),
            "France".into(),
            "French Guiana".into(),
            "French Polynesia".into(),
            "French Southern & Antarctic Lands".into(),
            "Gabon".into(),
            "Gambia".into(),
            "Georgia".into(),
            "Germany".into(),
            "Ghana".into(),
            "Gibraltar".into(),
            "Greece".into(),
            "Greenland".into(),
            "Grenada".into(),
            "Guadeloupe".into(),
            "Guam".into(),
            "Guatemala".into(),
            "Guinea".into(),
            "Guinea-Bissau".into(),
            "Guyana".into(),
            "Haiti".into(),
            "Heard Island & McDonald Islands".into(),
            "Honduras".into(),
            "Hong Kong".into(),
            "Hungary".into(),
            "Iceland".into(),
            "India".into(),
            "Indonesia".into(),
            "Iran".into(),
            "Iraq".into(),
            "Ireland".into(),
            "Israel".into(),
            "Italy".into(),
            "Jamaica".into(),
            "Japan".into(),
            "Jordan".into(),
            "Kazakhstan".into(),
            "Kenya".into(),
            "Kiribati".into(),
            "Korea (North)".into(),
            "Korea (South)".into(),
            "Kuwait".into(),
            "Kyrgyzstan".into(),
            "Laos".into(),
            "Latvia".into(),
            "Lebanon".into(),
            "Lesotho".into(),
            "Liberia".into(),
            "Libya".into(),
            "Liechtenstein".into(),
            "Lithuania".into(),
            "Luxembourg".into(),
            "Macau".into(),
            "Macedonia".into(),
            "Madagascar".into(),
            "Malawi".into(),
            "Malaysia".into(),
            "Maldives".into(),
            "Mali".into(),
            "Malta".into(),
            "Marshall Islands".into(),
            "Martinique".into(),
            "Mauritania".into(),
            "Mauritius".into(),
            "Mayotte".into(),
            "Mexico".into(),
            "Micronesia".into(),
            "Moldova".into(),
            "Monaco".into(),
            "Mongolia".into(),
            "Montserrat".into(),
            "Morocco".into(),
            "Mozambique".into(),
            "Myanmar (Burma)".into(),
            "Namibia".into(),
            "Nauru".into(),
            "Nepal".into(),
            "Netherlands".into(),
            "Netherlands Antilles".into(),
            "New Caledonia".into(),
            "New Zealand".into(),
            "Nicaragua".into(),
            "Niger".into(),
            "Nigeria".into(),
            "Niue".into(),
            "Norfolk Island".into(),
            "Northern Mariana Islands".into(),
            "Norway".into(),
            "Oman".into(),
            "Pakistan".into(),
            "Palau".into(),
            "Palestine".into(),
            "Panama".into(),
            "Papua New Guinea".into(),
            "Paraguay".into(),
            "Peru".into(),
            "Philippines".into(),
            "Pitcairn".into(),
            "Poland".into(),
            "Portugal".into(),
            "Puerto Rico".into(),
            "Qatar".into(),
            "Reunion".into(),
            "Romania".into(),
            "Russia".into(),
            "Rwanda".into(),
            "Samoa (American)".into(),
            "Samoa (Western)".into(),
            "San Marino".into(),
            "Sao Tome & Principe".into(),
            "Saudi Arabia".into(),
            "Senegal".into(),
            "Seychelles".into(),
            "Sierra Leone".into(),
            "Singapore".into(),
            "Slovakia".into(),
            "Slovenia".into(),
            "Solomon Islands".into(),
            "Somalia".into(),
            "South Africa".into(),
            "South Georgia & the South Sandwich Islands".into(),
            "Spain".into(),
            "Sri Lanka".into(),
            "St Helena".into(),
            "St Kitts & Nevis".into(),
            "St Lucia".into(),
            "St Pierre & Miquelon".into(),
            "St Vincent".into(),
            "Sudan".into(),
            "Suriname".into(),
            "Svalbard & Jan Mayen".into(),
            "Swaziland".into(),
            "Sweden".into(),
            "Switzerland".into(),
            "Syria".into(),
            "Taiwan".into(),
            "Tajikistan".into(),
            "Tanzania".into(),
            "Thailand".into(),
            "Togo".into(),
            "Tokelau".into(),
            "Tonga".into(),
            "Trinidad & Tobago".into(),
            "Tunisia".into(),
            "Turkey".into(),
            "Turkmenistan".into(),
            "Turks & Caicos Is".into(),
            "Tuvalu".into(),
            "Uganda".into(),
            "Ukraine".into(),
            "United Arab Emirates".into(),
            "United States".into(),
            "Uruguay".into(),
            "US minor outlying islands".into(),
            "Uzbekistan".into(),
            "Vanuatu".into(),
            "Vatican City".into(),
            "Venezuela".into(),
            "Vietnam".into(),
            "Virgin Islands (UK)".into(),
            "Virgin Islands (US)".into(),
            "Wallis & Futuna".into(),
            "Western Sahara".into(),
            "Yemen".into(),
            "Yugoslavia".into(),
            "Zambia".into(),
            "Zimbabwe".into(),
        ]
    }
    /// Keep legacy zone spellings so older station metadata can reuse these entries.
    fn default_tzfile() -> Vec<String> {
        vec![
            "Unknown".into(),
            ":Africa/Abidjan".into(),
            ":Africa/Accra".into(),
            ":Africa/Addis_Ababa".into(),
            ":Africa/Algiers".into(),
            ":Africa/Asmera".into(),
            ":Africa/Bamako".into(),
            ":Africa/Bangui".into(),
            ":Africa/Banjul".into(),
            ":Africa/Bissau".into(),
            ":Africa/Blantyre".into(),
            ":Africa/Brazzaville".into(),
            ":Africa/Bujumbura".into(),
            ":Africa/Cairo".into(),
            ":Africa/Casablanca".into(),
            ":Africa/Ceuta".into(),
            ":Africa/Conakry".into(),
            ":Africa/Dakar".into(),
            ":Africa/Dar_es_Salaam".into(),
            ":Africa/Djibouti".into(),
            ":Africa/Douala".into(),
            ":Africa/El_Aaiun".into(),
            ":Africa/Freetown".into(),
            ":Africa/Gaborone".into(),
            ":Africa/Harare".into(),
            ":Africa/Johannesburg".into(),
            ":Africa/Kampala".into(),
            ":Africa/Khartoum".into(),
            ":Africa/Kigali".into(),
            ":Africa/Kinshasa".into(),
            ":Africa/Lagos".into(),
            ":Africa/Libreville".into(),
            ":Africa/Lome".into(),
            ":Africa/Luanda".into(),
            ":Africa/Lubumbashi".into(),
            ":Africa/Lusaka".into(),
            ":Africa/Malabo".into(),
            ":Africa/Maputo".into(),
            ":Africa/Maseru".into(),
            ":Africa/Mbabane".into(),
            ":Africa/Mogadishu".into(),
            ":Africa/Monrovia".into(),
            ":Africa/Nairobi".into(),
            ":Africa/Ndjamena".into(),
            ":Africa/Niamey".into(),
            ":Africa/Nouakchott".into(),
            ":Africa/Ouagadougou".into(),
            ":Africa/Porto-Novo".into(),
            ":Africa/Sao_Tome".into(),
            ":Africa/Timbuktu".into(),
            ":Africa/Tripoli".into(),
            ":Africa/Tunis".into(),
            ":Africa/Windhoek".into(),
            ":America/Adak".into(),
            ":America/Anchorage".into(),
            ":America/Anguilla".into(),
            ":America/Antigua".into(),
            ":America/Araguaina".into(),
            ":America/Aruba".into(),
            ":America/Asuncion".into(),
            ":America/Atka".into(),
            ":America/Barbados".into(),
            ":America/Belem".into(),
            ":America/Belize".into(),
            ":America/Boa_Vista".into(),
            ":America/Bogota".into(),
            ":America/Boise".into(),
            ":America/Buenos_Aires".into(),
            ":America/Cambridge_Bay".into(),
            ":America/Cancun".into(),
            ":America/Caracas".into(),
            ":America/Catamarca".into(),
            ":America/Cayenne".into(),
            ":America/Cayman".into(),
            ":America/Chicago".into(),
            ":America/Chihuahua".into(),
            ":America/Cordoba".into(),
            ":America/Costa_Rica".into(),
            ":America/Cuiaba".into(),
            ":America/Curacao".into(),
            ":America/Danmarkshavn".into(),
            ":America/Dawson".into(),
            ":America/Dawson_Creek".into(),
            ":America/Denver".into(),
            ":America/Detroit".into(),
            ":America/Dominica".into(),
            ":America/Edmonton".into(),
            ":America/Eirunepe".into(),
            ":America/El_Salvador".into(),
            ":America/Ensenada".into(),
            ":America/Fortaleza".into(),
            ":America/Glace_Bay".into(),
            ":America/Godthab".into(),
            ":America/Goose_Bay".into(),
            ":America/Grand_Turk".into(),
            ":America/Grenada".into(),
            ":America/Guadeloupe".into(),
            ":America/Guatemala".into(),
            ":America/Guayaquil".into(),
            ":America/Guyana".into(),
            ":America/Halifax".into(),
            ":America/Havana".into(),
            ":America/Hermosillo".into(),
            ":America/Indiana/Knox".into(),
            ":America/Indiana/Marengo".into(),
            ":America/Indianapolis".into(),
            ":America/Indiana/Vevay".into(),
            ":America/Inuvik".into(),
            ":America/Iqaluit".into(),
            ":America/Jamaica".into(),
            ":America/Jujuy".into(),
            ":America/Juneau".into(),
            ":America/Kentucky/Monticello".into(),
            ":America/La_Paz".into(),
            ":America/Lima".into(),
            ":America/Los_Angeles".into(),
            ":America/Louisville".into(),
            ":America/Maceio".into(),
            ":America/Managua".into(),
            ":America/Manaus".into(),
            ":America/Martinique".into(),
            ":America/Mazatlan".into(),
            ":America/Mendoza".into(),
            ":America/Menominee".into(),
            ":America/Merida".into(),
            ":America/Mexico_City".into(),
            ":America/Miquelon".into(),
            ":America/Monterrey".into(),
            ":America/Montevideo".into(),
            ":America/Montreal".into(),
            ":America/Montserrat".into(),
            ":America/Nassau".into(),
            ":America/New_York".into(),
            ":America/Nipigon".into(),
            ":America/Nome".into(),
            ":America/Noronha".into(),
            ":America/North_Dakota/Center".into(),
            ":America/Panama".into(),
            ":America/Pangnirtung".into(),
            ":America/Paramaribo".into(),
            ":America/Phoenix".into(),
            ":America/Port-au-Prince".into(),
            ":America/Port_of_Spain".into(),
            ":America/Porto_Velho".into(),
            ":America/Puerto_Rico".into(),
            ":America/Rainy_River".into(),
            ":America/Rankin_Inlet".into(),
            ":America/Recife".into(),
            ":America/Regina".into(),
            ":America/Rio_Branco".into(),
            ":America/Santiago".into(),
            ":America/Santo_Domingo".into(),
            ":America/Sao_Paulo".into(),
            ":America/Scoresbysund".into(),
            ":America/Shiprock".into(),
            ":America/St_Johns".into(),
            ":America/St_Kitts".into(),
            ":America/St_Lucia".into(),
            ":America/St_Thomas".into(),
            ":America/St_Vincent".into(),
            ":America/Swift_Current".into(),
            ":America/Tegucigalpa".into(),
            ":America/Thule".into(),
            ":America/Thunder_Bay".into(),
            ":America/Tijuana".into(),
            ":America/Tortola".into(),
            ":America/Vancouver".into(),
            ":America/Whitehorse".into(),
            ":America/Winnipeg".into(),
            ":America/Yakutat".into(),
            ":America/Yellowknife".into(),
            ":Antarctica/Casey".into(),
            ":Antarctica/Davis".into(),
            ":Antarctica/DumontDUrville".into(),
            ":Antarctica/Mawson".into(),
            ":Antarctica/McMurdo".into(),
            ":Antarctica/Palmer".into(),
            ":Antarctica/South_Pole".into(),
            ":Antarctica/Syowa".into(),
            ":Antarctica/Vostok".into(),
            ":Arctic/Longyearbyen".into(),
            ":Asia/Aden".into(),
            ":Asia/Almaty".into(),
            ":Asia/Amman".into(),
            ":Asia/Anadyr".into(),
            ":Asia/Aqtau".into(),
            ":Asia/Aqtobe".into(),
            ":Asia/Ashgabat".into(),
            ":Asia/Baghdad".into(),
            ":Asia/Bahrain".into(),
            ":Asia/Baku".into(),
            ":Asia/Bangkok".into(),
            ":Asia/Beirut".into(),
            ":Asia/Bishkek".into(),
            ":Asia/Brunei".into(),
            ":Asia/Calcutta".into(),
            ":Asia/Choibalsan".into(),
            ":Asia/Chongqing".into(),
            ":Asia/Colombo".into(),
            ":Asia/Damascus".into(),
            ":Asia/Dhaka".into(),
            ":Asia/Dili".into(),
            ":Asia/Dubai".into(),
            ":Asia/Dushanbe".into(),
            ":Asia/Gaza".into(),
            ":Asia/Harbin".into(),
            ":Asia/Hong_Kong".into(),
            ":Asia/Hovd".into(),
            ":Asia/Irkutsk".into(),
            ":Asia/Jakarta".into(),
            ":Asia/Jayapura".into(),
            ":Asia/Jerusalem".into(),
            ":Asia/Kabul".into(),
            ":Asia/Kamchatka".into(),
            ":Asia/Karachi".into(),
            ":Asia/Kashgar".into(),
            ":Asia/Katmandu".into(),
            ":Asia/Krasnoyarsk".into(),
            ":Asia/Kuala_Lumpur".into(),
            ":Asia/Kuching".into(),
            ":Asia/Kuwait".into(),
            ":Asia/Macau".into(),
            ":Asia/Magadan".into(),
            ":Asia/Makassar".into(),
            ":Asia/Manila".into(),
            ":Asia/Muscat".into(),
            ":Asia/Nicosia".into(),
            ":Asia/Novosibirsk".into(),
            ":Asia/Omsk".into(),
            ":Asia/Oral".into(),
            ":Asia/Phnom_Penh".into(),
            ":Asia/Pontianak".into(),
            ":Asia/Pyongyang".into(),
            ":Asia/Qatar".into(),
            ":Asia/Qyzylorda".into(),
            ":Asia/Rangoon".into(),
            ":Asia/Riyadh".into(),
            ":Asia/Saigon".into(),
            ":Asia/Sakhalin".into(),
            ":Asia/Samarkand".into(),
            ":Asia/Seoul".into(),
            ":Asia/Shanghai".into(),
            ":Asia/Singapore".into(),
            ":Asia/Taipei".into(),
            ":Asia/Tashkent".into(),
            ":Asia/Tbilisi".into(),
            ":Asia/Tehran".into(),
            ":Asia/Thimphu".into(),
            ":Asia/Tokyo".into(),
            ":Asia/Ulaanbaatar".into(),
            ":Asia/Urumqi".into(),
            ":Asia/Vientiane".into(),
            ":Asia/Vladivostok".into(),
            ":Asia/Yakutsk".into(),
            ":Asia/Yekaterinburg".into(),
            ":Asia/Yerevan".into(),
            ":Atlantic/Azores".into(),
            ":Atlantic/Bermuda".into(),
            ":Atlantic/Canary".into(),
            ":Atlantic/Cape_Verde".into(),
            ":Atlantic/Faeroe".into(),
            ":Atlantic/Jan_Mayen".into(),
            ":Atlantic/Madeira".into(),
            ":Atlantic/Reykjavik".into(),
            ":Atlantic/South_Georgia".into(),
            ":Atlantic/Stanley".into(),
            ":Atlantic/St_Helena".into(),
            ":Australia/Adelaide".into(),
            ":Australia/Brisbane".into(),
            ":Australia/Broken_Hill".into(),
            ":Australia/Darwin".into(),
            ":Australia/Hobart".into(),
            ":Australia/Lindeman".into(),
            ":Australia/Lord_Howe".into(),
            ":Australia/Melbourne".into(),
            ":Australia/Perth".into(),
            ":Australia/Sydney".into(),
            ":Etc/GMT".into(),
            ":Etc/GMT-1".into(),
            ":Etc/GMT+1".into(),
            ":Etc/GMT-10".into(),
            ":Etc/GMT+10".into(),
            ":Etc/GMT-11".into(),
            ":Etc/GMT+11".into(),
            ":Etc/GMT-12".into(),
            ":Etc/GMT+12".into(),
            ":Etc/GMT-13".into(),
            ":Etc/GMT-14".into(),
            ":Etc/GMT-2".into(),
            ":Etc/GMT+2".into(),
            ":Etc/GMT-3".into(),
            ":Etc/GMT+3".into(),
            ":Etc/GMT-4".into(),
            ":Etc/GMT+4".into(),
            ":Etc/GMT-5".into(),
            ":Etc/GMT+5".into(),
            ":Etc/GMT-6".into(),
            ":Etc/GMT+6".into(),
            ":Etc/GMT-7".into(),
            ":Etc/GMT+7".into(),
            ":Etc/GMT-8".into(),
            ":Etc/GMT+8".into(),
            ":Etc/GMT-9".into(),
            ":Etc/GMT+9".into(),
            ":Etc/UCT".into(),
            ":Etc/UTC".into(),
            ":Europe/Amsterdam".into(),
            ":Europe/Andorra".into(),
            ":Europe/Athens".into(),
            ":Europe/Belfast".into(),
            ":Europe/Belgrade".into(),
            ":Europe/Berlin".into(),
            ":Europe/Bratislava".into(),
            ":Europe/Brussels".into(),
            ":Europe/Bucharest".into(),
            ":Europe/Budapest".into(),
            ":Europe/Chisinau".into(),
            ":Europe/Copenhagen".into(),
            ":Europe/Dublin".into(),
            ":Europe/Gibraltar".into(),
            ":Europe/Helsinki".into(),
            ":Europe/Istanbul".into(),
            ":Europe/Kaliningrad".into(),
            ":Europe/Kiev".into(),
            ":Europe/Lisbon".into(),
            ":Europe/Ljubljana".into(),
            ":Europe/London".into(),
            ":Europe/Luxembourg".into(),
            ":Europe/Madrid".into(),
            ":Europe/Malta".into(),
            ":Europe/Minsk".into(),
            ":Europe/Monaco".into(),
            ":Europe/Moscow".into(),
            ":Europe/Oslo".into(),
            ":Europe/Paris".into(),
            ":Europe/Prague".into(),
            ":Europe/Riga".into(),
            ":Europe/Rome".into(),
            ":Europe/Samara".into(),
            ":Europe/San_Marino".into(),
            ":Europe/Sarajevo".into(),
            ":Europe/Simferopol".into(),
            ":Europe/Skopje".into(),
            ":Europe/Sofia".into(),
            ":Europe/Stockholm".into(),
            ":Europe/Tallinn".into(),
            ":Europe/Tirane".into(),
            ":Europe/Uzhgorod".into(),
            ":Europe/Vaduz".into(),
            ":Europe/Vatican".into(),
            ":Europe/Vienna".into(),
            ":Europe/Vilnius".into(),
            ":Europe/Warsaw".into(),
            ":Europe/Zagreb".into(),
            ":Europe/Zaporozhye".into(),
            ":Europe/Zurich".into(),
            ":Indian/Antananarivo".into(),
            ":Indian/Chagos".into(),
            ":Indian/Christmas".into(),
            ":Indian/Cocos".into(),
            ":Indian/Comoro".into(),
            ":Indian/Kerguelen".into(),
            ":Indian/Mahe".into(),
            ":Indian/Maldives".into(),
            ":Indian/Mauritius".into(),
            ":Indian/Mayotte".into(),
            ":Indian/Reunion".into(),
            ":Pacific/Apia".into(),
            ":Pacific/Auckland".into(),
            ":Pacific/Chatham".into(),
            ":Pacific/Easter".into(),
            ":Pacific/Efate".into(),
            ":Pacific/Enderbury".into(),
            ":Pacific/Fakaofo".into(),
            ":Pacific/Fiji".into(),
            ":Pacific/Funafuti".into(),
            ":Pacific/Galapagos".into(),
            ":Pacific/Gambier".into(),
            ":Pacific/Guadalcanal".into(),
            ":Pacific/Guam".into(),
            ":Pacific/Honolulu".into(),
            ":Pacific/Johnston".into(),
            ":Pacific/Kiritimati".into(),
            ":Pacific/Kosrae".into(),
            ":Pacific/Kwajalein".into(),
            ":Pacific/Majuro".into(),
            ":Pacific/Marquesas".into(),
            ":Pacific/Midway".into(),
            ":Pacific/Nauru".into(),
            ":Pacific/Niue".into(),
            ":Pacific/Norfolk".into(),
            ":Pacific/Noumea".into(),
            ":Pacific/Pago_Pago".into(),
            ":Pacific/Palau".into(),
            ":Pacific/Pitcairn".into(),
            ":Pacific/Ponape".into(),
            ":Pacific/Port_Moresby".into(),
            ":Pacific/Rarotonga".into(),
            ":Pacific/Saipan".into(),
            ":Pacific/Tahiti".into(),
            ":Pacific/Tarawa".into(),
            ":Pacific/Tongatapu".into(),
            ":Pacific/Truk".into(),
            ":Pacific/Wake".into(),
            ":Pacific/Wallis".into(),
            ":Pacific/Yap".into(),
        ]
    }

    /// Reject embedded terminators and characters that cannot fit in one Latin-1 byte.
    fn encode_latin1(s: &str) -> Result<Vec<u8>, String> {
        s.chars()
            .map(|c| {
                if c == '\0' {
                    Err("A text field contains a zero byte".into())
                } else {
                    u8::try_from(c as u32)
                        .map_err(|_| format!("Character {c:?} cannot be represented in ISO-8859-1"))
                }
            })
            .collect()
    }
    /// Number of bits needed to store the largest unsigned value in a field.
    fn bit_count(n: usize) -> usize {
        (usize::BITS - n.leading_zeros()) as usize
    }
    fn nearest(n: f64) -> i64 {
        n.round() as i64
    }
    fn fixed_scaled(n: f64, scale: f64) -> i64 {
        nearest(n * scale)
    }
    /// Append fields most significant bit first, sharing bytes across field boundaries.
    #[derive(Default)]
    struct Pack {
        data: Vec<u8>,
        pos: usize,
    }
    impl Pack {
        fn raw(&mut self, n: usize, value: i64) {
            self.data.resize((self.pos + n).div_ceil(8), 0);
            for i in (0..n).rev() {
                self.data[self.pos / 8] |= (((value as u64 >> i) & 1) as u8) << (7 - self.pos % 8);
                self.pos += 1;
            }
        }
    }
    /// Zero-fill the reserved slots so each name has a terminator and a fixed stride.
    fn make_table(
        out: &mut Vec<u8>,
        values: &[String],
        slots: usize,
        width: usize,
        end: bool,
    ) -> Result<(), String> {
        if values.len() + usize::from(end) > slots {
            return Err("Too many table entries".into());
        }
        let start = out.len();
        out.resize(start + slots * width, 0);
        for (i, s) in values
            .iter()
            .map(String::as_str)
            .chain(if end { Some("__END__") } else { None })
            .enumerate()
        {
            let b = encode_latin1(s)?;
            if b.len() >= width {
                return Err("String table entry exceeds fixed width".into());
            }
            out[start + i * width..start + i * width + b.len()].copy_from_slice(&b);
        }
        Ok(())
    }
    /// Format the current UTC time using March-based 400-year Gregorian cycles.
    fn timestamp() -> String {
        let secs = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_secs();
        let z = secs as i64 / 86400 + 719468;
        let era = z.div_euclid(146097);
        let doe = z - era * 146097;
        let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
        let y = yoe + era * 400;
        let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
        let mp = (5 * doy + 2) / 153;
        let d = doy - (153 * mp + 2) / 5 + 1;
        let m = mp + if mp < 10 { 3 } else { -9 };
        let y = y + i64::from(m <= 2);
        format!(
            "{y:04}-{m:02}-{d:02} {:02}:{:02}:{:02} UTC",
            secs / 3600 % 24,
            secs / 60 % 60,
            secs % 60
        )
    }
    impl Database {
        /// Initialize the standard lookup tables and check
        /// that all constituent rows share a year range.
        pub(super) fn new(
            start_year: i32,
            number_of_years: usize,
            constituents: Vec<String>,
            speeds: Vec<f64>,
            equilibrium: Vec<Vec<f64>>,
            node_factors: Vec<Vec<f64>>,
        ) -> Result<Self, String> {
            let db = Self {
                start_year,
                number_of_years,
                constituents,
                speeds,
                equilibrium,
                node_factors,
                level_units: default_level_unit(),
                dir_units: default_dir_unit(),
                restrictions: default_restriction(),
                tzfiles: default_tzfile(),
                countries: default_country(),
                datums: default_datum(),
                legaleses: default_legalese(),
            };
            db.validate_arrays()?;
            Ok(db)
        }
        /// Check the constituent and year dimensions before flattening the annual tables.
        fn validate_arrays(&self) -> Result<(), String> {
            let n = self.constituents.len();
            if n == 0 || n > 255 || self.number_of_years == 0 || self.number_of_years > 10000 {
                return Err("Invalid number of constituents or years".into());
            }
            if self.speeds.len() != n || self.equilibrium.len() != n || self.node_factors.len() != n
            {
                return Err("Constituent arrays have inconsistent lengths".into());
            }
            if self
                .speeds
                .iter()
                .any(|v| !v.is_finite() || *v < 0.0 || *v > 214.7483647)
            {
                return Err("Invalid constituent speed".into());
            }
            for (arr, positive) in [(&self.equilibrium, false), (&self.node_factors, true)] {
                if arr.iter().any(|row| {
                    row.len() != self.number_of_years
                        || row
                            .iter()
                            .any(|v| !v.is_finite() || (positive && *v <= 0.0))
                }) {
                    return Err("Invalid annual constituent array".into());
                }
            }
            Ok(())
        }
        /// Assemble a version 2 database. The body determines the sizes and offsets
        /// needed to finish the ASCII header, which precedes it on disk.
        fn to_bytes(&self) -> Result<Vec<u8>, String> {
            let mut h = BTreeMap::<String, String>::new();
            for (k, v) in [
                ("HEADER SIZE", 4096),
                ("MAJOR REV", 2),
                ("MINOR REV", 2),
                ("AMPLITUDE BITS", 19),
                ("AMPLITUDE SCALE", 10000),
                ("EPOCH BITS", 16),
                ("EPOCH SCALE", 100),
                ("RECORD TYPE BITS", 4),
                ("LATITUDE BITS", 25),
                ("LATITUDE SCALE", 100000),
                ("LONGITUDE BITS", 26),
                ("LONGITUDE SCALE", 100000),
                ("RECORD SIZE BITS", 16),
                ("STATION BITS", 18),
                ("DATUM OFFSET BITS", 28),
                ("DATUM OFFSET SCALE", 10000),
                ("DATE BITS", 27),
                ("MONTHS ON STATION BITS", 10),
                ("CONFIDENCE VALUE BITS", 4),
                ("TIME BITS", 13),
                ("LEVEL ADD BITS", 17),
                ("LEVEL ADD SCALE", 1000),
                ("LEVEL MULTIPLY BITS", 16),
                ("LEVEL MULTIPLY SCALE", 1000),
                ("DIRECTION BITS", 9),
            ] {
                h.insert(k.into(), v.to_string());
            }
            h.insert("VERSION".into(), "TCD 2.2".into());
            h.insert("LAST MODIFIED".into(), timestamp());
            for (k, v) in [
                ("NUMBER OF RECORDS", 0),
                ("START YEAR", self.start_year as i64),
                ("NUMBER OF YEARS", self.number_of_years as i64),
            ] {
                h.insert(k.into(), v.to_string());
            }
            let mut body = Vec::new();
            for (name, count_key, values, minbits, minwidth, end) in [
                (
                    "LEVEL UNIT",
                    "LEVEL UNIT TYPES",
                    &self.level_units,
                    0,
                    15,
                    false,
                ),
                (
                    "DIRECTION UNIT",
                    "DIRECTION UNIT TYPES",
                    &self.dir_units,
                    0,
                    15,
                    false,
                ),
                (
                    "RESTRICTION",
                    "RESTRICTION TYPES",
                    &self.restrictions,
                    4,
                    30,
                    true,
                ),
                ("TZFILE", "TZFILES", &self.tzfiles, 10, 30, true),
                ("COUNTRY", "COUNTRIES", &self.countries, 9, 50, true),
                ("DATUM", "DATUM TYPES", &self.datums, 7, 70, true),
                ("LEGALESE", "LEGALESE TYPES", &self.legaleses, 4, 70, true),
                (
                    "CONSTITUENT",
                    "CONSTITUENTS",
                    &self.constituents,
                    0,
                    10,
                    false,
                ),
            ] {
                if values.is_empty() {
                    return Err(format!("Empty {name} table"));
                }
                // Allow space for the end marker or, for constituents, the count itself.
                let bits = bit_count(if end || name == "CONSTITUENT" {
                    values.len()
                } else {
                    values.len() - 1
                })
                .max(minbits);
                if bits > 20 {
                    return Err("String table is too large".into());
                }
                let width = values
                    .iter()
                    .map(|s| s.chars().count() + 1)
                    .max()
                    .unwrap_or(1)
                    .max(minwidth);
                if width > 10000 {
                    return Err("String table entry is too long".into());
                }
                h.insert(format!("{name} BITS"), bits.to_string());
                h.insert(count_key.into(), values.len().to_string());
                h.insert(format!("{name} SIZE"), width.to_string());
                make_table(
                    &mut body,
                    values,
                    if end { 1 << bits } else { values.len() },
                    width,
                    end,
                )?;
            }
            for (prefix, scale, values) in [
                (
                    "SPEED",
                    10000000,
                    self.speeds
                        .iter()
                        .map(|&v| nearest(v * 10000000.0))
                        .collect::<Vec<_>>(),
                ),
                (
                    "EQUILIBRIUM",
                    100,
                    self.equilibrium
                        .iter()
                        .flatten()
                        .map(|&v| fixed_scaled(v, 100.0))
                        .collect(),
                ),
                (
                    "NODE",
                    10000,
                    self.node_factors
                        .iter()
                        .flatten()
                        .map(|&v| fixed_scaled(v, 10000.0))
                        .collect(),
                ),
            ] {
                // Store differences from the minimum so a narrow range needs fewer bits.
                let lo = *values.iter().min().ok_or("Empty numeric array")?;
                let hi = *values.iter().max().unwrap();
                if lo < i32::MIN as i64 || hi > i32::MAX as i64 {
                    return Err("Annual numeric value is out of range".into());
                }
                let bits = bit_count((hi - lo) as usize).max(1);
                let mut p = Pack::default();
                for v in values {
                    p.raw(bits, v - lo);
                }
                body.extend(p.data);
                h.insert(format!("{prefix} BITS"), bits.to_string());
                h.insert(format!("{prefix} SCALE"), scale.to_string());
                h.insert(format!("{prefix} OFFSET"), lo.to_string());
            }
            h.insert("END OF FILE".into(), (4100 + body.len()).to_string());
            use std::fmt::Write as _;

            const HEADER_FIELDS: &[&str] = &[
                "VERSION",
                "MAJOR REV",
                "MINOR REV",
                "LAST MODIFIED",
                "HEADER SIZE",
                "NUMBER OF RECORDS",
                "START YEAR",
                "NUMBER OF YEARS",
                "SPEED BITS",
                "SPEED SCALE",
                "SPEED OFFSET",
                "EQUILIBRIUM BITS",
                "EQUILIBRIUM SCALE",
                "EQUILIBRIUM OFFSET",
                "NODE BITS",
                "NODE SCALE",
                "NODE OFFSET",
                "AMPLITUDE BITS",
                "AMPLITUDE SCALE",
                "EPOCH BITS",
                "EPOCH SCALE",
                "RECORD TYPE BITS",
                "LATITUDE BITS",
                "LATITUDE SCALE",
                "LONGITUDE BITS",
                "LONGITUDE SCALE",
                "RECORD SIZE BITS",
                "STATION BITS",
                "DATUM OFFSET BITS",
                "DATUM OFFSET SCALE",
                "DATE BITS",
                "MONTHS ON STATION BITS",
                "CONFIDENCE VALUE BITS",
                "TIME BITS",
                "LEVEL ADD BITS",
                "LEVEL ADD SCALE",
                "LEVEL MULTIPLY BITS",
                "LEVEL MULTIPLY SCALE",
                "DIRECTION BITS",
                "LEVEL UNIT BITS",
                "LEVEL UNIT TYPES",
                "LEVEL UNIT SIZE",
                "DIRECTION UNIT BITS",
                "DIRECTION UNIT TYPES",
                "DIRECTION UNIT SIZE",
                "RESTRICTION BITS",
                "RESTRICTION TYPES",
                "RESTRICTION SIZE",
                "DATUM BITS",
                "DATUM TYPES",
                "DATUM SIZE",
                "LEGALESE BITS",
                "LEGALESE TYPES",
                "LEGALESE SIZE",
                "CONSTITUENT BITS",
                "CONSTITUENTS",
                "CONSTITUENT SIZE",
                "TZFILE BITS",
                "TZFILES",
                "TZFILE SIZE",
                "COUNTRY BITS",
                "COUNTRIES",
                "COUNTRY SIZE",
                "END OF FILE",
            ];
            let mut ascii = String::with_capacity(4096);
            for &key in HEADER_FIELDS {
                writeln!(ascii, "[{key}] = {}", h.get(key).map_or("", String::as_str)).unwrap();
            }
            ascii.push_str("[END OF ASCII HEADER DATA]\n");
            if ascii.len() > 4096 {
                return Err("ASCII database header exceeds 4096 bytes".into());
            }
            let mut out = ascii.into_bytes();
            out.resize(4096, 0);
            // Include the padding in the checksum and store the result in big-endian order.
            let crc = crc32(&out);
            out.extend(crc.to_be_bytes());
            out.extend(body);
            Ok(out)
        }
        /// Write and sync a sibling file before renaming it over the destination.
        pub(super) fn write(&self, path: impl AsRef<Path>) -> Result<(), String> {
            use std::io::Write;
            static SERIAL: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
            let path = path.as_ref();
            let data = self.to_bytes()?;
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            let nonce = SERIAL.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let temp = parent.join(format!(".tcd-{}-{nonce}.tmp", std::process::id()));
            let mut f = fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&temp)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            let result = (|| {
                f.write_all(&data)?;
                f.sync_all()?;
                drop(f);
                fs::rename(&temp, path)
            })()
            .map_err(|e| format!("{}: {e}", path.display()));
            if result.is_err() {
                let _ = fs::remove_file(temp);
            }
            result
        }
    }
}

const OUTPUT_HEADER: &str = concat!(
    "# ------------- Begin congen output -------------\n",
    "#\n",
    "# Number of constituents",
);

const SPEED_HEADER: &str = concat!(
    "#\n",
    "# Constituent speeds\n",
    "# Format:  identifier [whitespace] speed [CR]\n",
    "# Speed is in degrees per solar hour.\n",
    "# Identifier is just a name for the constituent.  They are for\n",
    "# readability only; the reader assumes that the constituents will be listed\n",
    "# in the same order throughout this file.",
);

const YEAR_HEADER: &str = concat!(
    "#\n",
    "# Starting year for equilibrium arguments and node factors",
);

const EQUILIBRIUM_HEADER: &str = concat!(
    "#\n",
    "# The following table gives equilibrium arguments for each year that\n",
    "# we can predict tides for.  The equilibrium argument is in degrees for\n",
    "# the meridian of Greenwich, at the beginning of each year.\n",
    "#\n",
    "# First line:  how many years in this table [CR]\n",
    "# Remainder of table:  identifier [whitespace] arg [whitespace] arg...\n",
);

const TABLE_INSTRUCTIONS: &str = concat!(
    "# Carriage returns inside the table will be ignored.\n",
    "#\n",
    "# The identifiers are for readability only; the reader assumes that they\n",
    "# are in the same order as defined above.\n",
    "#\n",
    "# DO NOT PUT COMMENT LINES INSIDE THE FOLLOWING TABLE.\n",
    "# DO NOT REMOVE THE \"*END*\" AT THE END.",
);

const NODE_HEADER: &str = concat!(
    "*END*\n",
    "#\n",
    "# Now come the node factors for the middle of each year that we can\n",
    "# predict tides for.\n",
    "#\n",
    "# First line:  how many years in this table [CR]\n",
    "# Remainder of table:  identifier [whitespace] factor [whitespace] factor...\n",
);

const OUTPUT_END: &str = concat!(
    "*END*\n",
    "#\n",
    "# ------------- End congen output -------------",
);

use congen_core::*;
use std::fmt::Write as FmtWrite;
use std::io::{Read, Write};

fn table4row(out: &mut String, y: u16, right: bool) {
    let v = v_terms(start_year(y), false);
    let n = midyear_terms(start_year(y), false)[0];
    write!(
        out,
        "{:4}│{}│{}│{}│{}│{}",
        y,
        normalize(v[1], 2),
        normalize(v[3], 2),
        normalize(v[2], 2),
        normalize(v[4], 2),
        normalize(n, 2)
    )
    .unwrap();
    out.push(if right { '\n' } else { '║' });
}
/// Lay out two blocks of years side by side, preserving the gaps in the printed table.
fn table4(out: &mut String, first: u16) {
    out.push_str(concat!(
        "════╤══════╤══════╤══════╤══════╤══════╦════╤══════╤══════╤══════╤══════╤══════\n",
        "Year│  s   │  p   │  h   │  p₁  │  N   ║Year│  s   │  p   │  h   │  p₁  │  N\n",
        "────┼──────┼──────┼──────┼──────┼──────║────┼──────┼──────┼──────┼──────┼──────\n",
        "    │  °   │  °   │  °   │  °   │  °   ║    │  °   │  °   │  °   │  °   │  °\n",
    ));
    for y in first..first + 52 {
        table4row(out, y, false);
        let right = y + 52;
        if (1900..=1903).contains(&right) || right > 2000 {
            out.push_str("    │      │      │      │      │\n");
        } else {
            table4row(out, right, true);
        }
        if y == 1851 || y == 1951 {
            out.push_str(
                "────┴──────┴──────┴──────┴──────┴──────╨────┴──────┴──────┴──────┴──────┴──────\n",
            );
        } else if (y + 1) % 4 == 0 {
            out.push_str(
                "    │      │      │      │      │      ║    │      │      │      │      │\n",
            );
        }
    }
}
/// Evaluate one row of nodal factors across a decade.
fn table14row(out: &mut String, name: &str, formula: u8, first: u16) {
    out.push_str(name);
    for y in first..first + 10 {
        let m = midyear_terms(mid_year(y), false);
        let i = inclination(m[0]);
        let p = m[1] - xi(m[0]);
        write!(out, "│{:5.3}", factor(formula, i, p, nu(m[0])).unwrap()).unwrap();
    }
    out.push('\n');
}
/// The printed tables add ten to negative base-ten logarithms.
fn mangled_log(x: f64) -> f64 {
    let mut x = x.log10();
    if x < 0.0 {
        x += 10.0;
    }
    x
}
/// Tabulate a function of perigee angle and inclination at the printed intervals.
fn inclination_table(
    out: &mut String,
    indent: &str,
    padding: &str,
    rule: &str,
    cell: impl Fn(&mut String, f64, f64),
) {
    write!(out, "{indent}P\\I").unwrap();
    for i in 18..=29 {
        write!(out, "│{i:4} {padding}").unwrap();
    }
    write!(out, "\n{indent}───").unwrap();
    for _ in 18..=29 {
        out.push_str(rule);
    }
    write!(out, "\n{indent} °").unwrap();
    for _ in 18..=29 {
        write!(out, " │  ° {padding}").unwrap();
    }
    out.push('\n');
    for p in (0..=360).step_by(5) {
        write!(out, "{indent}{p:3}").unwrap();
        for i in 18..=29 {
            cell(out, f64::from(p), f64::from(i));
        }
        out.push('\n');
    }
}

/// Reproduce the astronomical reference tables independently of the input definitions.
fn tables() -> String {
    let mut out = String::new();
    out.push_str(concat!(
        "════════════════════════════════════════════════════════════════════════════════\n",
        "          MEAN LONGITUDE OF SOLAR AND LUNAR ELEMENTS FOR CENTURY YEARS\n",
        "────────────────────────────────────────┬───────┬───────┬───────┬───────┬───────\n",
        "                                        │       │ Solar │       │ Lunar │Moon's\n",
        "       Epoch, Gregorian calendar        │  Sun  │perigee│ Moon  │perigee│ node\n",
        "       Greenwich mean civil time        │   h   │   p₁  │   s   │   p   │   N\n",
        "────────────────────────────────────────┼───────┼───────┼───────┼───────┼───────\n",
        "                                        │   °   │   °   │   °   │   °   │   °\n",
    ));
    for y in (1600..=2000).step_by(100) {
        let v = v_terms(start_year(y), false);
        writeln!(
            out,
            "{}, Jan. 1, 0 hour                    │{}│{}│{}│{}│{}",
            y,
            normalize(v[2], 3),
            normalize(v[4], 3),
            normalize(v[1], 3),
            normalize(v[3], 3),
            normalize(midyear_terms(start_year(y), false)[0], 3)
        )
        .unwrap();
    }
    out.push_str(
        "════════════════════════════════════════╧═══════╧═══════╧═══════╧═══════╧═══════\n",
    );
    out.push_str(concat!(
        "\n",
        "RATE OF CHANGE IN MEAN LONGITUDE OF SOLAR AND LUNAR ELEMENTS (EPOCH, JAN. 1, 1900)\n",
        "                       ────────────────────┬─────────────\n",
        "                             Elements      │Per solar day\n",
        "                       ────────────────────┼─────────────\n",
        "                                           │       °\n",
    ));
    let v = v_terms(start_year(1900), true).map(|v| v / 36525.0);
    writeln!(
        out,
        "                       Sun (h)             │  {:10.7}",
        v[2]
    )
    .unwrap();
    writeln!(
        out,
        "                       Solar perigee (p₁)  │  {:10.7}",
        v[4]
    )
    .unwrap();
    out.push_str("                                           │\n");
    writeln!(
        out,
        "                       Moon (s)            │  {:10.7}",
        v[1]
    )
    .unwrap();
    writeln!(
        out,
        "                       Lunar perigee (p)   │  {:10.7}",
        v[3]
    )
    .unwrap();
    writeln!(
        out,
        "                       Moon's node (N)     │  {:10.7}",
        midyear_terms(start_year(1900), true)[0] / 36525.0
    )
    .unwrap();
    out.push_str("                       ════════════════════╧═════════════\n");
    out.push_str(concat!(
        "\n",
        "    Table 4.--Mean longitude of lunar and solar elements at Jan. 1, 0 hour,\n",
        "           Greenwich mean civil time, of each year from 1800 to 2000\n",
    ));
    table4(&mut out, 1800);
    out.push_str(concat!(
        "\n",
        "    Table 4.--Mean longitude of lunar and solar elements at Jan. 1, 0 hour,\n",
        "      Greenwich mean civil time, of each year from 1800 to 2000--Continued\n",
    ));
    table4(&mut out, 1900);
    out.push_str(concat!(
        "\n",
        "         Table 6.--Values of I, ν, ξ, ν′, and 2ν″ for each degree of N.\n",
        "═══╤══════╤══════╤══════╤══════╤═══════╦═══════╤══════╤══════╤══════╤══════╤═══\n",
        " N │   I  │   ν  │   ξ  │   ν′ │  2ν″  ║    I  │   ν  │   ξ  │   ν′ │  2ν″ │ N\n",
        "───┼──────┼──────┼──────┼──────┼───────║───────┼──────┼──────┼──────┼──────┼───\n",
        " ° │   °  │   °  │   °  │   °  │   °   ║    °  │   °  │   °  │   °  │   °  │ °\n",
    ));
    for n in 0..=180 {
        let x = n as f64;
        let y = 360.0 - x;
        writeln!(
            out,
            "{:3}│{}│{}│{}│{}│{} ║ {}│{}│{}│{}│{}│{:3}",
            n,
            normalize(inclination(x), 2),
            normalize(nu(x), 2),
            normalize(xi(x), 2),
            normalize(nu_prime(x), 2),
            normalize(twice_nu_double_prime(x), 2),
            normalize(inclination(y), 2),
            &snormalize(nu(y), 2)[1..],
            &snormalize(xi(y), 2)[1..],
            &snormalize(nu_prime(y), 2)[1..],
            &snormalize(twice_nu_double_prime(y), 2)[1..],
            360 - n
        )
        .unwrap();
        if n % 3 == 0 && n < 180 {
            out.push_str(
                "   │      │      │      │      │       ║       │      │      │      │      │\n",
            );
        }
    }
    out.push_str(
        "───┴──────┴──────┴──────┴──────┴───────╨───────┴──────┴──────┴──────┴──────┴───\n",
    );
    out.push_str(concat!(
        "\n",
        "                   Table 7.--Log Rₐ for amplitude of constituent L₂\n",
        "═══╤══════╤══════╤══════╤══════╤══════╤══════╤══════╤══════╤══════╤══════╤══════╤══════\n",
    ));
    inclination_table(&mut out, "", " ", "┼──────", |out, p, i| {
        write!(out, "│{:6.4}", mangled_log(ra(p, i))).unwrap();
    });
    out.push_str(
        "───┴──────┴──────┴──────┴──────┴──────┴──────┴──────┴──────┴──────┴──────┴──────┴──────\n",
    );
    out.push_str(concat!(
        "\n",
        "              Table 8.--Values of R for argument of constituent L₂\n",
        "  ═══╤═════╤═════╤═════╤═════╤═════╤═════╤═════╤═════╤═════╤═════╤═════╤═════\n",
    ));
    inclination_table(&mut out, "  ", "", "┼─────", |out, p, i| {
        write!(out, "│{}", &snormalize(r(p, i), 1)[1..]).unwrap();
    });
    out.push_str("  ───┴─────┴─────┴─────┴─────┴─────┴─────┴─────┴─────┴─────┴─────┴─────┴─────\n");
    out.push_str(concat!(
        "\n",
        "                Table 9.--Log Qₐ for amplitude of constituent M₁\n",
        "               ═══╤═══════╦════╤═══════╦════╤═══════╦════╤══════\n",
        "                P │Log Qₐ ║  P │Log Qₐ ║  P │Log Qₐ ║  P │Log Qₐ\n",
        "               ───┼───────║────┼───────║────┼───────║────┼──────\n",
        "                ° │   °   ║  ° │   °   ║  ° │   °   ║  ° │   °\n",
    ));
    for p in 0..=90 {
        writeln!(
            out,
            "               {:3}│{:6.4} ║ {:3}│{:6.4} ║ {:3}│{:6.4} ║ {:3}│{:6.4}",
            p,
            mangled_log(qa(p as f64)),
            180 + p,
            mangled_log(qa((180 + p) as f64)),
            180 - p,
            mangled_log(qa((180 - p) as f64)),
            360 - p,
            mangled_log(qa((360 - p) as f64))
        )
        .unwrap();
        if p % 3 == 0 && p < 90 {
            out.push_str("                  │       ║    │       ║    │       ║    │\n");
        }
    }
    out.push_str("               ───┴───────╨────┴───────╨────┴───────╨────┴──────\n");
    out.push_str(concat!(
        "\n",
        "             Table 10.--Values of Q for argument of constituent M₁\n",
        "═══╤═════╦═══╤═════╦═══╤═════╦═══╤═════╦═══╤═════╦═══╤═════╦═══╤═════╦═══╤═════\n",
        " P │  Q  ║ P │  Q  ║ P │  Q  ║ P │  Q  ║ P │  Q  ║ P │  Q  ║ P │  Q  ║ P │  Q\n",
        "───┼─────║───┼─────║───┼─────║───┼─────║───┼─────║───┼─────║───┼─────║───┼─────\n",
        " ° │  °  ║ ° │  °  ║ ° │  °  ║ ° │  °  ║ ° │  °  ║ ° │  °  ║ ° │  °  ║ ° │  °\n",
    ));
    for p in 0..=45 {
        for k in 0..8 {
            if k > 0 {
                out.push('║');
            }
            let angle = p + k * 45;
            write!(out, "{:3}│{}", angle, normalize(q(angle as f64), 1)).unwrap();
        }
        out.push('\n');
        if p % 3 == 0 && p < 45 {
            out.push_str(
                "   │     ║   │     ║   │     ║   │     ║   │     ║   │     ║   │     ║   │\n",
            );
        }
    }
    out.push_str(
        "───┴─────╨───┴─────╨───┴─────╨───┴─────╨───┴─────╨───┴─────╨───┴─────╨───┴─────\n",
    );
    out.push_str(concat!(
        "\n",
        "    Table 14.--Node factor f for middle of each year, 1850 to 1999\n",
        "    (Not all figures agree with SP 98 to the quoted precision)\n",
    ));
    for y in (1850..2000).step_by(10) {
        out.push_str("═══════════╤═════╤═════╤═════╤═════╤═════╤═════╤═════╤═════╤═════╤═════\n");
        out.push_str("Constituent");
        for year in y..y + 10 {
            write!(out, "│{year:5}").unwrap();
        }
        out.push_str("\n───────────");
        for _ in 0..10 {
            out.push_str("┼─────");
        }
        out.push('\n');
        for (name, formula) in [
            ("J₁         ", 76),
            ("K₁         ", 227),
            ("K₂         ", 235),
            ("", 0),
            ("L₂         ", 215),
            ("M₁         ", 206),
            ("", 0),
            ("M₂         ", 78),
            ("M₃         ", 149),
            ("", 0),
            ("O₁         ", 75),
            ("OO₁        ", 77),
            ("", 0),
            ("Mf         ", 74),
            ("Mm         ", 73),
        ] {
            if formula == 0 {
                out.push_str(
                    "           │     │     │     │     │     │     │     │     │     │\n",
                );
            } else {
                table14row(&mut out, name, formula, y);
            }
        }
    }
    out
}

/// Wrap rows at ten values to match the legacy harmonics text layout.
fn write_years(out: &mut String, values: &[f64], write_value: impl Fn(&mut String, f64)) {
    for row in values.chunks(10) {
        for (i, &v) in row.iter().enumerate() {
            if i != 0 {
                out.push(' ');
            }
            write_value(out, v);
        }
        out.push('\n');
    }
}

/// Use the same constituent order for speeds, equilibrium arguments and nodal factors.
fn text_output(cs: &[Constituent], first: u16, last: u16) -> String {
    let mut o = String::new();
    let ny = last - first + 1;
    writeln!(o, "{OUTPUT_HEADER}\n{}\n{SPEED_HEADER}", cs.len()).unwrap();
    for c in cs {
        let padding = 27usize.saturating_sub(c.name.chars().count());
        writeln!(o, "{}{} {:11.7}", c.name, " ".repeat(padding), c.speed).unwrap();
    }
    writeln!(
        o,
        "{YEAR_HEADER}\n{first}\n{EQUILIBRIUM_HEADER}{TABLE_INSTRUCTIONS}\n{ny}"
    )
    .unwrap();
    for c in cs {
        writeln!(o, "{}", c.name).unwrap();
        write_years(&mut o, &c.equilibrium_argument, |out, v| {
            out.push_str(&normalize(v, 2))
        });
    }
    writeln!(o, "{NODE_HEADER}{TABLE_INSTRUCTIONS}\n{ny}").unwrap();
    for c in cs {
        writeln!(o, "{}", c.name).unwrap();
        write_years(&mut o, &c.f, |out, v| write!(out, "{v:6.4}").unwrap());
    }
    writeln!(o, "{OUTPUT_END}").unwrap();
    o
}
fn parse_year(s: &str) -> Result<u16, String> {
    let year = s
        .trim()
        .parse::<u16>()
        .map_err(|_| format!("Bad year: {s}"))?;
    if !(1..=4000).contains(&year) {
        return Err(format!("Year out of range: {s}"));
    }
    Ok(year)
}
/// Select reference tables, text output or a station-free TCD containing the annual data.
fn run(args: &[String]) -> Result<Vec<u8>, String> {
    let mut first = 1970;
    let mut last = 2037;
    let mut ambitious = false;
    let mut do_tables = false;
    let mut output = None;
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "-a0" => {
                return Err("-a0 is no longer supported; use -a1 (the default) instead.".into())
            }
            "-a1" => ambitious = false,
            "-a2" => ambitious = true,
            "-sp98test" => do_tables = true,
            "-b" | "-e" => {
                let value = args
                    .next()
                    .ok_or_else(|| format!("Year missing after {arg}"))?;
                let year = parse_year(value)?;
                if arg == "-b" {
                    first = year;
                } else {
                    last = year;
                }
            }
            "-tcd" => {
                output = Some(args.next().ok_or("File name missing after -tcd")?);
            }
            _ => {
                return Err(format!(
                    "Unrecognized command line option: {arg}\n\
                     Usage: congen [-b year] [-e year] [-a1|-a2] [-tcd filename] [-sp98test]\n              < congen_input.txt > output.txt"
                ));
            }
        }
    }
    if last < first {
        return Err("End year is before start year".into());
    }
    if do_tables {
        return Ok(tables().into_bytes());
    }
    let mut raw = Vec::new();
    std::io::stdin()
        .read_to_end(&mut raw)
        .map_err(|e| format!("Cannot read input: {e}"))?;
    let mut input: String = raw.into_iter().map(char::from).collect();
    // Treat the DOS end-of-file character as the end of redirected input.
    if let Some(idx) = input.find('\u{1a}') {
        input.truncate(idx);
    }
    // The epoch affects speeds. Annual phases and factors still cover the full range.
    let epoch = if ambitious { (first + last) / 2 } else { 1900 };
    let cs = parse_legacy_input(&input, first, last, epoch)
        .map_err(|line| format!("Error on input line {line}"))?;
    if let Some(path) = output {
        let speeds = cs.iter().map(|c| c.speed).collect();
        let eq: Vec<Vec<f64>> = cs
            .iter()
            .map(|c| {
                c.equilibrium_argument
                    .iter()
                    .map(|v| {
                        normalize(*v, 2)
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| format!("Invalid equilibrium argument for {}", c.name))
                    })
                    .collect::<Result<Vec<f64>, String>>()
            })
            .collect::<Result<Vec<Vec<f64>>, String>>()?;
        let (names, nf) = cs.into_iter().map(|c| (c.name, c.f)).unzip();
        let db = tcd::Database::new(
            first as i32,
            (last - first + 1) as usize,
            names,
            speeds,
            eq,
            nf,
        )?;
        db.write(path)?;
        Ok(Vec::new())
    } else {
        Ok(text_output(&cs, first, last).into_bytes())
    }
}
/// Apply Windows line endings to text written through the standard streams.
fn write_bytes(w: &mut impl Write, s: &[u8]) -> std::io::Result<()> {
    #[cfg(windows)]
    {
        let mut data = Vec::with_capacity(s.len() + s.len() / 80);
        for b in s {
            if *b == b'\n' {
                data.push(b'\r');
            }
            data.push(*b);
        }
        w.write_all(&data)
    }
    #[cfg(not(windows))]
    {
        w.write_all(s)
    }
}
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(out) => {
            if let Err(e) = write_bytes(&mut std::io::stdout().lock(), &out) {
                if e.kind() != std::io::ErrorKind::BrokenPipe {
                    let _ = write_bytes(&mut std::io::stderr(), format!("{e}\n").as_bytes());
                    std::process::exit(-1);
                }
            }
        }
        Err(e) => {
            let _ = write_bytes(&mut std::io::stderr().lock(), format!("{e}\n").as_bytes());
            std::process::exit(-1);
        }
    }
}
