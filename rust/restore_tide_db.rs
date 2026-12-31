// ============================================================================
// restore_tide_db.rs
//
// Export a TCD database as harmonic text and, where needed, XML records
// for subordinate stations.
//
// The embedded reader decodes version 1 and version 2 database headers, lookup
// tables and scaled, bit-packed station records, checking the header checksum.
// Text output contains constituent speeds, annual equilibrium phases, nodal factors
// and reference-station amplitudes, epochs, datum offsets and metadata.
// Subordinate stations are exported separately as XML with reference links and
// time, level and slack corrections. Legacy time-zone names and Latin-1 text are
// handled by the embedded database and export routines. Output follows the text
// format's field precision rather than preserving the original binary encoding.
// If no input path is supplied, harmonics.tcd is read beside the executable.
//
// Credits and original licence:
// Original tcd-utils and libtcd: Jan C. Depner; maintained by David Flater.
// David Flater website and upstream documentation: https://flaterco.com/xtide/
// Upstream downloads: https://flaterco.com/xtide/files.html
// Original tcd-utils and libtcd code is public domain.
// This file is a Rust adaptation, not an upstream release by those authors.
//
// Windows build (single standalone executable; no Cargo or external crates):
// Install the matching MSYS2 UCRT64 Rust and GCC toolchain. In Windows CMD,
// open this source folder and run (adjust C:\msys64 if installed elsewhere):
//   set "PATH=C:\msys64\ucrt64\bin;%PATH%"
//   rustc --edition=2021 --target x86_64-pc-windows-gnu -C linker=gcc -C opt-level=3 -C codegen-units=1 -C lto=fat -C target-cpu=native -C prefer-dynamic=no -C panic=unwind -C strip=symbols "restore_tide_db.rs" -o "restore_tide_db.exe"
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
//     restore_tide_db.rs -o restore_tide_db
// ============================================================================

mod tcd {
    use std::{collections::BTreeMap, fs, path::Path};

    /// Type 1 supplies harmonics. Type 2 identifies a reference station and its corrections.
    #[derive(Default)]
    pub(super) struct Station {
        pub(super) record_type: u8,
        pub(super) latitude: f64,
        pub(super) longitude: f64,
        pub(super) reference_station: i32,
        pub(super) tzfile: usize,
        pub(super) name: String,
        pub(super) country: usize,
        pub(super) source: String,
        pub(super) restriction: usize,
        pub(super) comments: String,
        pub(super) notes: String,
        pub(super) legalese: usize,
        pub(super) station_id_context: String,
        pub(super) station_id: String,
        pub(super) date_imported: u32,
        pub(super) direction_units: usize,
        pub(super) min_direction: i32,
        pub(super) max_direction: i32,
        pub(super) level_units: usize,
        pub(super) datum_offset: f64,
        pub(super) datum: usize,
        pub(super) zone_offset: i32,
        pub(super) expiration_date: u32,
        pub(super) months_on_station: u32,
        pub(super) last_date_on_station: u32,
        pub(super) confidence: u8,
        pub(super) amplitude: Vec<f64>,
        pub(super) epoch: Vec<f64>,
        pub(super) min_time_add: i32,
        pub(super) min_level_add: f64,
        pub(super) min_level_multiply: f64,
        pub(super) max_time_add: i32,
        pub(super) max_level_add: f64,
        pub(super) max_level_multiply: f64,
        pub(super) flood_begins: i32,
        pub(super) ebb_begins: i32,
    }

    /// Constituent indices align names and speeds with rows of annual data.
    /// Column zero corresponds to `start_year`.
    pub(super) struct Database {
        pub(super) start_year: i32,
        pub(super) number_of_years: usize,
        pub(super) constituents: Vec<String>,
        pub(super) speeds: Vec<f64>,
        pub(super) equilibrium: Vec<Vec<f64>>,
        pub(super) node_factors: Vec<Vec<f64>>,
        pub(super) stations: Vec<Station>,
        pub(super) level_units: Vec<String>,
        pub(super) dir_units: Vec<String>,
        pub(super) restrictions: Vec<String>,
        pub(super) tzfiles: Vec<String>,
        pub(super) countries: Vec<String>,
        pub(super) datums: Vec<String>,
        pub(super) legaleses: Vec<String>,
    }

    /// Map each legacy text byte directly to the corresponding Unicode code point.
    pub(super) fn latin1(bytes: &[u8]) -> String {
        bytes.iter().map(|&b| char::from(b)).collect()
    }

    /// Reject embedded terminators and characters that cannot fit in one Latin-1 byte.
    pub(super) fn encode_latin1(s: &str) -> Result<Vec<u8>, String> {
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

    /// Format the current UTC time using March-based 400-year Gregorian cycles.
    pub(super) fn timestamp() -> String {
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

    /// Field widths, scale factors and table sizes from the ASCII header.
    struct Header(BTreeMap<String, String>);
    impl Header {
        fn int(&self, key: &str) -> Result<i64, String> {
            self.0
                .get(key)
                .ok_or_else(|| format!("TCD header missing [{key}]"))?
                .parse()
                .map_err(|_| format!("Invalid TCD [{key}]"))
        }
        fn size(&self, key: &str) -> Result<usize, String> {
            usize::try_from(self.int(key)?).map_err(|_| format!("Negative TCD [{key}]"))
        }
        fn bits(&self, key: &str) -> Result<usize, String> {
            let n = self.size(key)?;
            if n > 32 {
                Err(format!("Invalid TCD bit width [{key}]: {n}"))
            } else {
                Ok(n)
            }
        }
        fn scale(&self, key: &str) -> Result<f64, String> {
            let n = self.int(key)?;
            if n <= 0 {
                Err(format!("Invalid TCD scale [{key}]"))
            } else {
                Ok(n as f64)
            }
        }
        /// Reserve one slot per possible index, bounding the allocation before shifting.
        fn slots(&self, key: &str) -> Result<usize, String> {
            let n = self.bits(key)?;
            if n > 20 {
                Err("TCD string table too large".into())
            } else {
                Ok(1usize << n)
            }
        }
    }

    /// Cursor into a packed TCD buffer. Bit zero is the high bit of the first byte.
    struct Bits<'a> {
        data: &'a [u8],
        pos: usize,
        h: &'a Header,
    }
    impl<'a> Bits<'a> {
        /// Read the next field most significant bit first, even across byte boundaries.
        fn unsigned(&mut self, n: usize) -> Result<u32, String> {
            if n > 32
                || self
                    .pos
                    .checked_add(n)
                    .filter(|&p| p <= self.data.len() * 8)
                    .is_none()
            {
                return Err("Truncated TCD bit field".into());
            }
            let mut v = 0u32;
            for _ in 0..n {
                v = (v << 1) | u32::from((self.data[self.pos / 8] >> (7 - self.pos % 8)) & 1);
                self.pos += 1;
            }
            Ok(v)
        }
        fn u(&mut self, key: &str) -> Result<u32, String> {
            self.unsigned(self.h.bits(key)?)
        }
        /// Sign-extend the stored field from its declared width. An empty field represents zero.
        fn i(&mut self, key: &str) -> Result<i32, String> {
            let n = self.h.bits(key)?;
            let x = self.unsigned(n)?;
            Ok(if n == 0 {
                0
            } else {
                ((x << (32 - n)) as i32) >> (32 - n)
            })
        }
        fn uf(&mut self, bits: &str, scale: &str) -> Result<f64, String> {
            Ok(self.u(bits)? as f64 / self.h.scale(scale)?)
        }
        fn sf(&mut self, bits: &str, scale: &str) -> Result<f64, String> {
            Ok(self.i(bits)? as f64 / self.h.scale(scale)?)
        }
        /// Read a NUL-terminated string starting at the current bit position.
        fn string(&mut self) -> Result<String, String> {
            let mut s = Vec::new();
            loop {
                let c = self.unsigned(8)? as u8;
                if c == 0 {
                    return Ok(latin1(&s));
                }
                s.push(c);
                if s.len() > 1_048_576 {
                    return Err("TCD string exceeds limit".into());
                }
            }
        }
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

    /// Advance the byte cursor only after the entire requested range has been checked.
    fn take<'a>(data: &'a [u8], pos: &mut usize, size: usize) -> Result<&'a [u8], String> {
        let end = pos.checked_add(size).ok_or("TCD size overflow")?;
        let v = data.get(*pos..end).ok_or("Truncated TCD database")?;
        *pos = end;
        Ok(v)
    }
    /// Consume all fixed-width slots, even if `__END__` ends the list of names early.
    fn table(
        data: &[u8],
        pos: &mut usize,
        count: usize,
        size: usize,
    ) -> Result<Vec<String>, String> {
        if size == 0 {
            return Err("Zero TCD string width".into());
        }
        let bytes = take(
            data,
            pos,
            count.checked_mul(size).ok_or("TCD table size overflow")?,
        )?;
        let mut table = Vec::new();
        for chunk in bytes.chunks_exact(size) {
            let end = chunk
                .iter()
                .position(|&b| b == 0)
                .ok_or("Unterminated TCD table string")?;
            let value = latin1(&chunk[..end]);
            if value == "__END__" {
                break;
            }
            table.push(value);
        }
        Ok(table)
    }
    /// Revision 1 reserves a trailing byte even when the last field ends on a byte boundary.
    fn packed_size(count: usize, bits: usize, rev: u32) -> Result<usize, String> {
        let n = count.checked_mul(bits).ok_or("TCD array size overflow")?;
        Ok(if rev < 2 { n / 8 + 1 } else { n.div_ceil(8) })
    }

    impl Database {
        pub(super) fn read(path: impl AsRef<Path>) -> Result<Self, String> {
            let data =
                fs::read(path.as_ref()).map_err(|e| format!("{}: {e}", path.as_ref().display()))?;
            Self::from_bytes(&data)
        }
        /// Decode the header and constituent tables before resolving station records.
        fn from_bytes(data: &[u8]) -> Result<Self, String> {
            let end_marker = b"[END OF ASCII HEADER DATA]";
            let end = data
                .windows(end_marker.len())
                .position(|w| w == end_marker)
                .ok_or("TCD ASCII header terminator missing")?;
            let mut pairs = BTreeMap::new();
            for line in latin1(&data[..end]).lines() {
                let (key, value) = line.split_once('=').ok_or("Invalid TCD header line")?;
                let key = key
                    .trim()
                    .strip_prefix('[')
                    .and_then(|k| k.strip_suffix(']'))
                    .ok_or("Invalid TCD header key")?;
                if pairs
                    .insert(key.to_string(), value.trim().to_string())
                    .is_some()
                {
                    return Err(format!("Duplicate TCD header field [{key}]"));
                }
            }
            let h = Header(pairs);
            let rev = match h.0.get("MAJOR REV") {
                Some(value) => value
                    .parse::<u32>()
                    .map_err(|_| "Invalid TCD major revision")?,
                None => 0,
            };
            if rev > 2 {
                return Err(format!("Unsupported TCD major revision {rev}"));
            }
            let header_size = h.size("HEADER SIZE")?;
            if header_size < end + end_marker.len() {
                return Err("Invalid TCD header size".into());
            }
            let mut pos = 0;
            // The checksum covers the header padding. Older files may use a byte sum.
            let ascii = take(data, &mut pos, header_size)?;
            let checksum = u32::from_be_bytes(take(data, &mut pos, 4)?.try_into().unwrap());
            if checksum != crc32(ascii)
                && !(rev < 2 && checksum == ascii.iter().map(|&b| u32::from(b)).sum())
            {
                return Err("TCD header checksum error".into());
            }
            let lookup = |pos: &mut usize, count, width| table(data, pos, count, h.size(width)?);
            let level_units = lookup(&mut pos, h.size("LEVEL UNIT TYPES")?, "LEVEL UNIT SIZE")?;
            let dir_units = lookup(
                &mut pos,
                h.size("DIRECTION UNIT TYPES")?,
                "DIRECTION UNIT SIZE",
            )?;
            // Revision 1 places an obsolete pedigree table between restrictions and time zones.
            let restrictions = lookup(&mut pos, h.slots("RESTRICTION BITS")?, "RESTRICTION SIZE")?;
            if rev < 2 {
                let size = h
                    .slots("PEDIGREE BITS")?
                    .checked_mul(h.size("PEDIGREE SIZE")?)
                    .ok_or("TCD pedigree overflow")?;
                take(data, &mut pos, size)?;
            }
            let tzfiles = lookup(&mut pos, h.slots("TZFILE BITS")?, "TZFILE SIZE")?;
            let countries = lookup(&mut pos, h.slots("COUNTRY BITS")?, "COUNTRY SIZE")?;
            let datums = lookup(&mut pos, h.slots("DATUM BITS")?, "DATUM SIZE")?;
            let legaleses = if rev < 2 {
                vec!["NULL".into()]
            } else {
                lookup(&mut pos, h.slots("LEGALESE BITS")?, "LEGALESE SIZE")?
            };
            let n = h.size("CONSTITUENTS")?;
            let years = h.size("NUMBER OF YEARS")?;
            if n == 0 || years == 0 || n > 65536 || years > 10000 {
                return Err("Invalid TCD constituent/year count".into());
            }
            let start_year =
                i32::try_from(h.int("START YEAR")?).map_err(|_| "Invalid TCD start year")?;
            start_year
                .checked_add(years as i32)
                .ok_or("TCD annual-table year overflow")?;
            let constituents = table(data, &mut pos, n, h.size("CONSTITUENT SIZE")?)?;
            if constituents.len() != n {
                return Err("Incomplete TCD constituent table".into());
            }
            let speed_data = take(data, &mut pos, packed_size(n, h.bits("SPEED BITS")?, rev)?)?;
            let mut bits = Bits {
                data: speed_data,
                pos: 0,
                h: &h,
            };
            let speed_scale = h.int("SPEED SCALE")? as f64;
            if speed_scale <= 0.0 {
                return Err("Invalid TCD speed scale".into());
            }
            let mut speeds = Vec::with_capacity(n);
            for _ in 0..n {
                speeds.push(
                    (i64::from(bits.u("SPEED BITS")?) + h.int("SPEED OFFSET")?) as f64
                        / speed_scale,
                );
            }
            // Each row holds consecutive years for one constituent. Restore the integer
            // offset before dividing by the scale to recover the physical value.
            let mut annual_table = |prefix: &str| -> Result<Vec<Vec<f64>>, String> {
                let key_bits = format!("{prefix} BITS");
                let offset = h.int(&format!("{prefix} OFFSET"))?;
                let scale = h.scale(&format!("{prefix} SCALE"))?;
                let array_data = take(
                    data,
                    &mut pos,
                    packed_size(
                        n.checked_mul(years).ok_or("TCD year array overflow")?,
                        h.bits(&key_bits)?,
                        rev,
                    )?,
                )?;
                let mut bits = Bits {
                    data: array_data,
                    pos: 0,
                    h: &h,
                };
                let mut a = Vec::with_capacity(n);
                for _ in 0..n {
                    let mut row = Vec::with_capacity(years);
                    for _ in 0..years {
                        row.push((i64::from(bits.u(&key_bits)?) + offset) as f64 / scale);
                    }
                    a.push(row);
                }
                Ok(a)
            };
            let equilibrium = annual_table("EQUILIBRIUM")?;
            let node_factors = annual_table("NODE")?;
            let count = h.size("NUMBER OF RECORDS")?;
            if count > data.len() {
                return Err("Invalid TCD record count".into());
            }
            let mut stations = Vec::with_capacity(count);
            for record_number in 0..count {
                let rest = data.get(pos..).ok_or("Truncated TCD station")?;
                let mut first = Bits {
                    data: rest,
                    pos: 0,
                    h: &h,
                };
                let record_size = first.u("RECORD SIZE BITS")? as usize;
                if record_size == 0 {
                    return Err("Zero TCD record length".into());
                }
                let record_data = take(data, &mut pos, record_size)?;
                stations.push(
                    read_station(record_data, &h, n, rev, &dir_units)
                        .map_err(|e| format!("TCD record {record_number}: {e}"))?,
                );
            }
            // A subordinate can refer to a later record,
            // so check links after decoding all stations.
            for (record_number, station) in stations.iter().enumerate() {
                let invalid_index = station.tzfile >= tzfiles.len()
                    || station.country >= countries.len()
                    || station.restriction >= restrictions.len()
                    || station.legalese >= legaleses.len()
                    || station.level_units >= level_units.len()
                    || station.direction_units >= dir_units.len();
                if invalid_index || (station.record_type == 1 && station.datum >= datums.len()) {
                    return Err(format!(
                        "Invalid lookup-table index in TCD record {record_number}"
                    ));
                }
                if station.record_type == 2 {
                    let reference = usize::try_from(station.reference_station)
                        .ok()
                        .and_then(|index| stations.get(index));
                    if !reference.is_some_and(|s| s.record_type == 1) {
                        return Err(format!(
                            "Invalid reference station in TCD record {record_number}"
                        ));
                    }
                }
            }
            Ok(Self {
                start_year,
                number_of_years: years,
                constituents,
                speeds,
                equilibrium,
                node_factors,
                stations,
                level_units,
                dir_units,
                restrictions,
                tzfiles,
                countries,
                datums,
                legaleses,
            })
        }
    }

    /// Decode the common station fields, then the reference harmonics or subordinate offsets.
    fn read_station(
        data: &[u8],
        h: &Header,
        n: usize,
        rev: u32,
        dir_units: &[String],
    ) -> Result<Station, String> {
        let mut b = Bits { data, pos: 0, h };
        // Directions of 361 and slack offsets of 2560 mean that no value was supplied.
        let mut s = Station {
            min_direction: 361,
            max_direction: 361,
            flood_begins: 2560,
            ebb_begins: 2560,
            amplitude: vec![0.0; n],
            epoch: vec![0.0; n],
            direction_units: dir_units
                .iter()
                .position(|s| s == "degrees true")
                .unwrap_or(0),
            ..Station::default()
        };
        b.u("RECORD SIZE BITS")?;
        s.record_type = b.u("RECORD TYPE BITS")? as u8;
        if s.record_type != 1 && s.record_type != 2 {
            return Err(format!("Unsupported record type {}", s.record_type));
        }
        let lat_scale = h.scale("LATITUDE SCALE")?;
        let lon_scale = h.scale("LONGITUDE SCALE")?;
        s.latitude = f64::from(b.i("LATITUDE BITS")?) / lat_scale;
        s.longitude = f64::from(b.i("LONGITUDE BITS")?) / lon_scale;
        if !(-90.0..=90.0).contains(&s.latitude) || !(-180.0..=180.0).contains(&s.longitude) {
            return Err("Invalid station coordinates".into());
        }
        s.tzfile = b.u("TZFILE BITS")? as usize;
        s.name = b.string()?;
        s.reference_station = b.i("STATION BITS")?;
        s.country = b.u("COUNTRY BITS")? as usize;
        if rev < 2 {
            b.u("PEDIGREE BITS")?;
        }
        s.source = b.string()?;
        s.restriction = b.u("RESTRICTION BITS")? as usize;
        s.comments = b.string()?;
        if rev >= 2 {
            s.notes = b.string()?;
            s.legalese = b.u("LEGALESE BITS")? as usize;
            s.station_id_context = b.string()?;
            s.station_id = b.string()?;
            s.date_imported = b.u("DATE BITS")?;
            // The text export has no extension field. Consume it before reading directions.
            b.string()?;
            s.direction_units = b.u("DIRECTION UNIT BITS")? as usize;
            s.min_direction = b.u("DIRECTION BITS")? as i32;
            s.max_direction = b.u("DIRECTION BITS")? as i32;
        }
        s.level_units = b.u("LEVEL UNIT BITS")? as usize;
        if s.record_type == 1 {
            s.datum_offset = b.sf("DATUM OFFSET BITS", "DATUM OFFSET SCALE")?;
            s.datum = b.u("DATUM BITS")? as usize;
            s.zone_offset = b.i("TIME BITS")?;
            s.expiration_date = b.u("DATE BITS")?;
            s.months_on_station = b.u("MONTHS ON STATION BITS")?;
            s.last_date_on_station = b.u("DATE BITS")?;
            s.confidence = b.u("CONFIDENCE VALUE BITS")? as u8;
            // The file lists only the populated terms. Unlisted constituents keep zero values.
            let count = b.u("CONSTITUENT BITS")? as usize;
            if count > n {
                return Err("Too many station constituents".into());
            }
            let mut used = vec![false; n];
            for _ in 0..count {
                let index = b.u("CONSTITUENT BITS")? as usize;
                if index >= n {
                    return Err("Invalid constituent index".into());
                }
                if std::mem::replace(&mut used[index], true) {
                    return Err("Duplicate constituent index in TCD station".into());
                }
                s.amplitude[index] = b.uf("AMPLITUDE BITS", "AMPLITUDE SCALE")?;
                s.epoch[index] = b.uf("EPOCH BITS", "EPOCH SCALE")?;
            }
        } else {
            if rev < 2 {
                s.direction_units = b.u("DIRECTION UNIT BITS")? as usize;
                b.u("LEVEL UNIT BITS")?;
            }
            // Version 1 stores a signed multiplier and a direction for each extremum.
            let mut offset = |direction: &mut i32| -> Result<_, String> {
                let time_add = b.i("TIME BITS")?;
                let level_add = b.sf("LEVEL ADD BITS", "LEVEL ADD SCALE")?;
                let level_multiply = if rev < 2 {
                    b.sf("LEVEL MULTIPLY BITS", "LEVEL MULTIPLY SCALE")?
                } else {
                    b.uf("LEVEL MULTIPLY BITS", "LEVEL MULTIPLY SCALE")?
                };
                if rev < 2 {
                    b.u("LEVEL ADD BITS")?;
                    *direction = b.u("DIRECTION BITS")? as i32;
                }
                Ok((time_add, level_add, level_multiply))
            };
            (s.min_time_add, s.min_level_add, s.min_level_multiply) = offset(&mut s.min_direction)?;
            (s.max_time_add, s.max_level_add, s.max_level_multiply) = offset(&mut s.max_direction)?;
            s.flood_begins = b.i("TIME BITS")?;
            s.ebb_begins = b.i("TIME BITS")?;
        }
        Ok(s)
    }
}

const PRE_NUM: &str =
    "#\n# ------------- Begin congen output -------------\n#\n# Number of constituents\n";
const PRE_SPEED: &str = concat!(
    "#\n",
    "# Constituent speeds\n",
    "# Format:  identifier [whitespace] speed [CR]\n",
    "# Speed is in degrees per solar hour.\n",
    "# Identifier is just a name for the constituent.  They are for\n",
    "# readability only; the reader assumes that the constituents will be listed\n",
    "# in the same order throughout this file.\n",
);
const PRE_YEAR: &str = "#\n# Starting year for equilibrium arguments and node factors\n";
const PRE_EQUILIBRIUM: &str = concat!(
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
    "# DO NOT REMOVE THE \"*END*\" AT THE END.\n",
);
const PRE_NODE: &str = concat!(
    "#\n",
    "# Now come the node factors for the middle of each year that we can\n",
    "# predict tides for.\n",
    "#\n",
    "# First line:  how many years in this table [CR]\n",
    "# Remainder of table:  identifier [whitespace] factor [whitespace] factor...\n",
);
const PRE_DATA: &str = concat!(
    "#\n",
    "# ------------- End congen output -------------\n",
    "#\n",
    "# Harmonic constants.\n",
    "#\n",
    "# First line:  name of location\n",
    "# Second line:  time meridian [whitespace] tzfile\n",
    "# Third line:  DATUM [whitespace] units\n",
    "# Remaining lines:  identifier [whitespace] amplitude [whitespace] epoch\n",
    "#\n",
    "# The DATUM is the mean lower low water or equivalent constant for\n",
    "# calibrating the tide height.\n",
    "#\n",
    "# The time meridian takes the format [-]HH:MM and is hours east of\n",
    "# Greenwich.  For most data sets calibrated to Local Standard Time,\n",
    "# this is your time zone displacement in the _winter_.  Do not include\n",
    "# Daylight Savings Time!  If a data set is calibrated to GMT / UTC,\n",
    "# the meridian should be set to 0:00.\n",
    "#\n",
    "# The tzfile is a reference to a file in the zoneinfo directory as\n",
    "# described in the man page for tzset.\n",
    "#\n",
    "# Epoch is \"modified\" or \"adapted\" epoch in degrees, also known as\n",
    "# Kappa Prime.\n",
    "#\n",
    "# The constituent identifiers are for readability only.  the reader assumes\n",
    "# that they are in the same order as defined above.\n",
    "#\n",
);
use std::{
    fmt::Write as FmtWrite,
    path::{Path, PathBuf},
};
use tcd::{Database, Station};
fn table_value(table: &[String], index: usize) -> &str {
    table.get(index).map(String::as_str).unwrap_or("Unknown")
}
/// Render signed HHMM offsets explicitly, including the sign of sub-hour corrections.
fn time_text(t: i32) -> String {
    let a = t.unsigned_abs();
    format!(
        "{}{:02}:{:02}",
        if t < 0 { "-" } else { "+" },
        a / 100,
        a % 100
    )
}
/// Preserve any existing extension when adding the output suffix.
fn appended(path: &Path, ext: &str) -> PathBuf {
    let mut p = path.as_os_str().to_os_string();
    p.push(ext);
    PathBuf::from(p)
}
fn default_database() -> Result<PathBuf, String> {
    let mut p = std::env::current_exe().map_err(|e| e.to_string())?;
    p.set_file_name("harmonics.tcd");
    Ok(p)
}
/// Try the supplied path first, then the conventional `.tcd` suffix if missing.
fn open_database(path: &Path) -> Result<(Database, PathBuf), String> {
    match Database::read(path) {
        Ok(d) => Ok((d, path.to_owned())),
        Err(first) => {
            if !path
                .extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("tcd"))
            {
                let p = appended(path, ".tcd");
                let db = Database::read(&p).map_err(|e| {
                    format!(
                        "Unable to open {} or {}\n{first}\n{e}",
                        path.display(),
                        p.display()
                    )
                })?;
                Ok((db, p))
            } else {
                Err(first)
            }
        }
    }
}
/// Use the Windows local time for the export banner when available.
fn output_time() -> String {
    #[cfg(windows)]
    {
        #[repr(C)]
        #[derive(Default)]
        struct Tm {
            sec: i32,
            min: i32,
            hour: i32,
            mday: i32,
            mon: i32,
            year: i32,
            wday: i32,
            yday: i32,
            isdst: i32,
        }
        #[link(name = "ucrtbase")]
        unsafe extern "C" {
            fn _time64(p: *mut i64) -> i64;
            fn _localtime64_s(out: *mut Tm, t: *const i64) -> i32;
            fn strftime(out: *mut i8, n: usize, fmt: *const i8, tm: *const Tm) -> usize;
            fn _tzset();
        }
        // SAFETY: _time64 accepts a null destination. The other UCRT calls
        // receive valid pointers and the output buffer's actual capacity.
        unsafe {
            let t = _time64(std::ptr::null_mut());
            let mut tm = Tm::default();
            let mut b = [0u8; 256];
            _tzset();
            if _localtime64_s(&mut tm, &t) == 0 {
                let n = strftime(
                    b.as_mut_ptr().cast(),
                    b.len(),
                    c"%Y-%m-%d %H:%M %Z".as_ptr(),
                    &tm,
                );
                if n > 0 {
                    return tcd::latin1(&b[..n]);
                }
            }
        }
    }
    tcd::timestamp()
}
/// Write metadata as hot comments before the station's positional harmonic data.
fn reference_text(d: &Database, s: &Station, o: &mut String) {
    writeln!(o, "# {}", s.comments.replace('\n', "\n# ")).unwrap();
    writeln!(
        o,
        "# BEGIN HOT COMMENTS\n# country: {}",
        table_value(&d.countries, s.country)
    )
    .unwrap();
    if !s.source.is_empty() {
        writeln!(o, "# source: {}", s.source).unwrap();
    }
    writeln!(
        o,
        "# restriction: {}",
        table_value(&d.restrictions, s.restriction)
    )
    .unwrap();
    if !s.notes.is_empty() {
        writeln!(o, "# note: {}", s.notes.replace('\n', "\n# note: ")).unwrap();
    }
    for (key, value) in [
        ("station_id_context", &s.station_id_context),
        ("station_id", &s.station_id),
    ] {
        if !value.is_empty() {
            writeln!(o, "# {key}: {value}").unwrap();
        }
    }
    if s.date_imported != 0 {
        writeln!(o, "# date_imported: {}", s.date_imported).unwrap();
    }
    for (key, value) in [
        ("max_direction", s.max_direction),
        ("min_direction", s.min_direction),
    ] {
        if value != 361 {
            writeln!(o, "# {key}: {value}").unwrap();
        }
    }
    writeln!(o, "# datum: {}", table_value(&d.datums, s.datum)).unwrap();
    for (key, value) in [
        ("expiration", s.expiration_date),
        ("months_on_station", s.months_on_station),
        ("last_date_on_station", s.last_date_on_station),
    ] {
        if value != 0 {
            writeln!(o, "# {key}: {value}").unwrap();
        }
    }
    writeln!(
        o,
        "# confidence: {}\n# !units: {}\n# !longitude: {:.5}\n# !latitude: {:.5}",
        s.confidence,
        table_value(&d.level_units, s.level_units),
        s.longitude,
        s.latitude
    )
    .unwrap();
    if s.legalese != 0 {
        writeln!(o, "{} - {}", s.name, table_value(&d.legaleses, s.legalese)).unwrap();
    } else {
        writeln!(o, "{}", s.name).unwrap();
    }
    writeln!(
        o,
        "{} {}\n{:.4} {}",
        time_text(s.zone_offset),
        table_value(&d.tzfiles, s.tzfile),
        s.datum_offset,
        table_value(&d.level_units, s.level_units)
    )
    .unwrap();
    // Keep every constituent slot so the next row stays aligned with the speed table.
    for (i, c) in d.constituents.iter().enumerate() {
        let a = s.amplitude[i];
        let e = s.epoch[i];
        if a == 0.0 && e == 0.0 {
            o.push_str("x 0 0\n");
        } else {
            writeln!(o, "{c:<10}     {a:7.4}  {e:6.2}").unwrap();
        }
    }
}
fn xml_attribute(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

/// Separate adjacent hyphens that would conflict with XML comment syntax.
fn xml_comment(value: &str) -> String {
    value.replace("--", "- -")
}

/// Emit the specified corrections for one extremum, omitting unset values.
fn corrections(d: &Database, s: &Station, max: bool, indent: &str, o: &mut String) {
    let (t, a, m, dir) = if max {
        (
            s.max_time_add,
            s.max_level_add,
            s.max_level_multiply,
            s.max_direction,
        )
    } else {
        (
            s.min_time_add,
            s.min_level_add,
            s.min_level_multiply,
            s.min_direction,
        )
    };
    if t != 0 {
        writeln!(o, "{indent}<timeadd value=\"{}\"/>", time_text(t)).unwrap();
    }
    if a != 0.0 {
        writeln!(
            o,
            "{indent}<leveladd value=\"{a:.3}\" units=\"{}\"/>",
            xml_attribute(table_value(&d.level_units, s.level_units))
        )
        .unwrap();
    }
    if m != 0.0 {
        writeln!(o, "{indent}<levelmultiply value=\"{m:.3}\"/>").unwrap();
    }
    if dir != 361 {
        writeln!(
            o,
            "{indent}<direction value=\"{dir:03}\" units=\"{}\"/>",
            xml_attribute(table_value(&d.dir_units, s.direction_units))
        )
        .unwrap();
    }
}
/// Write a subordinate with a reference name that can survive station renumbering.
fn subordinate_text(d: &Database, s: &Station, o: &mut String) {
    if !s.comments.is_empty() {
        writeln!(
            o,
            "<!-- Comments on {}:\n{}\n-->\n",
            xml_comment(&s.name),
            xml_comment(s.comments.strip_suffix('\n').unwrap_or(&s.comments))
        )
        .unwrap();
    }
    let mut name = s.name.replace('"', "'");
    if s.legalese != 0 {
        name.push_str(" - ");
        name.push_str(table_value(&d.legaleses, s.legalese));
    }
    writeln!(
        o,
        concat!(
            "<subordinatestation name=\"{}\"\n",
            "   latitude=\"{:.5}\"\n",
            "   longitude=\"{:.5}\"\n",
            "   timezone=\"{}\"\n",
            "   country=\"{}\"\n",
            "   source=\"{}\"\n",
            "   restriction=\"{}\"",
        ),
        xml_attribute(&name),
        s.latitude,
        s.longitude,
        xml_attribute(table_value(&d.tzfiles, s.tzfile)),
        xml_attribute(table_value(&d.countries, s.country)),
        xml_attribute(&s.source),
        xml_attribute(table_value(&d.restrictions, s.restriction))
    )
    .unwrap();
    if !s.notes.is_empty() {
        writeln!(
            o,
            "   note=\"{}\"",
            xml_attribute(&s.notes.replace('\n', " "))
        )
        .unwrap();
    }
    for (key, value) in [
        ("station_id_context", &s.station_id_context),
        ("station_id", &s.station_id),
    ] {
        if !value.is_empty() {
            writeln!(o, "   {key}=\"{}\"", xml_attribute(value)).unwrap();
        }
    }
    if s.date_imported != 0 {
        writeln!(o, "   date_imported=\"{}\"", s.date_imported).unwrap();
    }
    let r = d
        .stations
        .get(s.reference_station as usize)
        .map(|s| s.name.as_str())
        .unwrap_or("Unknown");
    writeln!(o, "   reference=\"{}\">", xml_attribute(r)).unwrap();
    // A single offset group is sufficient only when both extrema agree and
    // there are no separate direction or slack-water settings.
    if s.max_time_add == s.min_time_add
        && s.max_level_add == s.min_level_add
        && s.max_level_multiply == s.min_level_multiply
        && s.max_direction == 361
        && s.min_direction == 361
        && s.flood_begins == 2560
        && s.ebb_begins == 2560
    {
        o.push_str("<simpleoffsets>\n");
        corrections(d, s, false, "   ", o);
        o.push_str("</simpleoffsets>\n");
    } else {
        o.push_str("<offsets>\n   <max>\n");
        corrections(d, s, true, "      ", o);
        o.push_str("   </max><min>\n");
        corrections(d, s, false, "      ", o);
        o.push_str("   </min>\n");
        if s.flood_begins != 2560 || s.ebb_begins != 2560 {
            o.push_str("   <!-- Slack offsets are only of the timeadd variety. -->\n");
            for (key, value) in [("floodbegins", s.flood_begins), ("ebbbegins", s.ebb_begins)] {
                if value != 2560 {
                    writeln!(o, "   <{key} value=\"{}\"/>", time_text(value)).unwrap();
                }
            }
        }
        o.push_str("</offsets>\n");
    }
    o.push_str("</subordinatestation>\n\n");
}
/// Produce the shared harmonic tables and reference records. Include XML only
/// when there is at least one subordinate station.
fn restored_text(d: &Database, input: &Path) -> (String, Option<String>) {
    let stamp = output_time();
    let mut o = format!(
        "# Output of restore_tide_db.\n# This file was converted from {}\n# at {stamp}\n#\n",
        input.display()
    );
    o.push_str(PRE_NUM);
    writeln!(o, "{}", d.constituents.len()).unwrap();
    o.push_str(PRE_SPEED);
    for (n, s) in d.constituents.iter().zip(&d.speeds) {
        writeln!(o, "{n:<10}                  {s:11.7}").unwrap();
    }
    o.push_str(PRE_YEAR);
    writeln!(o, "{}", d.start_year).unwrap();
    for (preamble, arr, precision) in [
        (PRE_EQUILIBRIUM, &d.equilibrium, 2),
        (PRE_NODE, &d.node_factors, 4),
    ] {
        o.push_str(preamble);
        o.push_str(TABLE_INSTRUCTIONS);
        writeln!(o, "{}", d.number_of_years).unwrap();
        for (c, row) in d.constituents.iter().zip(arr) {
            writeln!(o, "{c}").unwrap();
            // Wrap rows at ten values to match the legacy harmonics text layout.
            for chunk in row.chunks(10) {
                for (i, v) in chunk.iter().enumerate() {
                    if i > 0 {
                        o.push(' ');
                    }
                    if precision == 2 {
                        write!(o, "{v:6.2}").unwrap();
                    } else {
                        write!(o, "{v:06.4}").unwrap();
                    }
                }
                o.push('\n');
            }
        }
        o.push_str("*END*\n");
    }
    o.push_str(PRE_DATA);
    let mut xml = format!(
        "<?xml version=\"1.0\" encoding='ISO-8859-1'?>\n\n<!-- Output of restore_tide_db. -->\n<!-- This file was converted from {} -->\n<!-- at {stamp} -->\n\n<document>\n\n",
        xml_comment(&input.display().to_string())
    );
    let mut subs = false;
    for s in &d.stations {
        if s.record_type == 1 {
            reference_text(d, s, &mut o);
        } else if s.record_type == 2 {
            subs = true;
            subordinate_text(d, s, &mut xml);
        }
    }
    xml.push_str("</document>\n");
    (o, if subs { Some(xml) } else { None })
}
/// Encode the complete export as Latin-1 before opening the destination.
fn write_text(path: &Path, text: &str) -> Result<(), String> {
    #[cfg(windows)]
    let text = text.replace('\n', "\r\n");
    let bytes = tcd::encode_latin1(&text)?;
    std::fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()))
}
fn run_restore(args: &[std::ffi::OsString]) -> Result<(), String> {
    let (input, base) = match args.len() {
        2 => (default_database()?, PathBuf::from(&args[1])),
        n if n >= 3 => (PathBuf::from(&args[1]), PathBuf::from(&args[2])),
        _ => {
            return Err(format!(
                "Usage: {} <INPUT TCD FILE> <OUTPUT FILE>\n       {} <OUTPUT FILE>",
                Path::new(&args[0]).display(),
                Path::new(&args[0]).display()
            ))
        }
    };
    let (d, input) = open_database(&input)?;
    let (txt, xml) = restored_text(&d, &input);
    write_text(&appended(&base, ".txt"), &txt)?;
    // Remove a stale companion file if this export contains only reference stations.
    let xp = appended(&base, ".xml");
    if let Some(xml) = xml {
        write_text(&xp, &xml)?;
    } else if xp.exists() {
        std::fs::remove_file(&xp).map_err(|e| format!("{}: {e}", xp.display()))?;
    }
    Ok(())
}

fn main() {
    let a: Vec<_> = std::env::args_os().collect();
    if let Err(e) = run_restore(&a) {
        eprintln!("{e}");
        std::process::exit(-1);
    }
}
