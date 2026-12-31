// ============================================================================
// build_tide_db.rs
//
// Build a Tide Constituent Database (TCD) from harmonic text records,
// subordinate-station XML, and NAVO inputs.
//
// Constituent tables supply speeds, annual equilibrium phases and nodal factors.
// Reference records provide amplitudes, epochs, datum offsets and station metadata;
// subordinate records supply reference links and time, level and slack corrections.
// Text, XML and NAVO parsers assemble these records and their lookup tables before
// encoding the scaled, bit-packed fields and header checksum of a version 2 TCD.
// The embedded reader supports TCD versions 1 and 2, including legacy zone names.
// New databases are created from the first input; existing version 2 databases
// receive appended stations. Version 1 databases remain read-only as outputs.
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
//   rustc --edition=2021 --target x86_64-pc-windows-gnu -C linker=gcc -C opt-level=3 -C codegen-units=1 -C lto=fat -C target-cpu=native -C prefer-dynamic=no -C panic=unwind -C strip=symbols "build_tide_db.rs" -o "build_tide_db.exe"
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
//     build_tide_db.rs -o build_tide_db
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
        pub(super) xfields: String,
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
        pub(super) major_rev: u32,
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

    /// Field widths, scale factors and table sizes from the ASCII header.
    struct Header(BTreeMap<String, String>);
    impl Header {
        fn text(&self, key: &str) -> &str {
            self.0.get(key).map_or("", String::as_str)
        }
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
                major_rev: rev,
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

    impl Station {
        /// Directions of 361 and slack offsets of 2560 mean that no value was supplied.
        fn empty(n: usize, dir_units: &[String]) -> Self {
            Self {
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
            }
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
        let mut s = Station::empty(n, dir_units);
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
            s.xfields = b.string()?;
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
    /// Remove legacy field padding while preserving leading line breaks and interior spacing.
    fn clip(s: &str) -> &str {
        s.trim_start_matches(' ')
            .trim_end_matches([' ', '\n', '\r'])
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
        fn value(&mut self, h: &Header, key: &str, v: i64) -> Result<(), String> {
            let n = h.bits(key)?;
            if n < 64 && (v < -(1i64 << n.saturating_sub(1)) || (v >= 0 && v as u64 >= 1u64 << n)) {
                return Err(format!("Value {v} does not fit {key}"));
            }
            self.raw(n, v);
            Ok(())
        }
        fn string(&mut self, s: &str) -> Result<(), String> {
            for b in encode_latin1(s)? {
                self.raw(8, i64::from(b));
            }
            self.raw(8, 0);
            Ok(())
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
    /// Pack a version 2 station and fill in its byte count once all variable fields are known.
    fn encode_station(s: &Station, h: &Header) -> Result<Vec<u8>, String> {
        let mut b = Pack::default();
        macro_rules! field {
            ($k:expr,$v:expr) => {
                b.value(h, $k, $v as i64)?
            };
        }
        macro_rules! text {
            ($s:expr) => {
                b.string(clip($s))?
            };
        }
        // Reserve the first two bytes for the final record length.
        field!("RECORD SIZE BITS", 0);
        field!("RECORD TYPE BITS", s.record_type);
        field!("LATITUDE BITS", nearest(s.latitude * 100000.0));
        field!("LONGITUDE BITS", nearest(s.longitude * 100000.0));
        field!("TZFILE BITS", s.tzfile);
        text!(&s.name);
        field!("STATION BITS", s.reference_station);
        field!("COUNTRY BITS", s.country);
        text!(&s.source);
        field!("RESTRICTION BITS", s.restriction);
        text!(&s.comments);
        text!(&s.notes);
        field!("LEGALESE BITS", s.legalese);
        text!(&s.station_id_context);
        text!(&s.station_id);
        field!("DATE BITS", s.date_imported);
        b.string(&s.xfields)?;
        field!("DIRECTION UNIT BITS", s.direction_units);
        field!("DIRECTION BITS", s.min_direction);
        field!("DIRECTION BITS", s.max_direction);
        field!("LEVEL UNIT BITS", s.level_units);
        if s.record_type == 1 {
            field!("DATUM OFFSET BITS", fixed_scaled(s.datum_offset, 10000.0));
            field!("DATUM BITS", s.datum);
            field!("TIME BITS", s.zone_offset);
            field!("DATE BITS", s.expiration_date);
            field!("MONTHS ON STATION BITS", s.months_on_station);
            field!("DATE BITS", s.last_date_on_station);
            field!("CONFIDENCE VALUE BITS", s.confidence);
            // Count and emit the same sparse terms. Half a unit at four decimal places
            // is the smallest amplitude that rounds up to a nonzero value.
            field!(
                "CONSTITUENT BITS",
                s.amplitude.iter().filter(|&&a| a >= 0.00005).count()
            );
            for (i, (&a, &e)) in s.amplitude.iter().zip(&s.epoch).enumerate() {
                if a >= 0.00005 {
                    field!("CONSTITUENT BITS", i);
                    field!("AMPLITUDE BITS", fixed_scaled(a, 10000.0));
                    field!("EPOCH BITS", fixed_scaled(e, 100.0));
                }
            }
        } else {
            field!("TIME BITS", s.min_time_add);
            field!("LEVEL ADD BITS", fixed_scaled(s.min_level_add, 1000.0));
            field!(
                "LEVEL MULTIPLY BITS",
                fixed_scaled(s.min_level_multiply, 1000.0)
            );
            field!("TIME BITS", s.max_time_add);
            field!("LEVEL ADD BITS", fixed_scaled(s.max_level_add, 1000.0));
            field!(
                "LEVEL MULTIPLY BITS",
                fixed_scaled(s.max_level_multiply, 1000.0)
            );
            field!("TIME BITS", s.flood_begins);
            field!("TIME BITS", s.ebb_begins);
        }
        if b.data.len() > u16::MAX as usize {
            return Err("Station record exceeds 65535 bytes".into());
        }
        let size = (b.data.len() as u16).to_be_bytes();
        b.data[..2].copy_from_slice(&size);
        Ok(b.data)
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
                major_rev: 2,
                start_year,
                number_of_years,
                constituents,
                speeds,
                equilibrium,
                node_factors,
                stations: Vec::new(),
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
        pub(super) fn default_station(&self, record_type: u8) -> Station {
            Station {
                record_type,
                reference_station: -1,
                ..Station::empty(self.constituents.len(), &self.dir_units)
            }
        }

        /// Validate before appending so a rejected record never acquires a station index.
        pub(super) fn add_station(&mut self, station: Station) -> Result<(), String> {
            self.validate_station(&station)
                .map_err(|e| format!("{}: {e}", station.name))?;
            self.stations.push(station);
            Ok(())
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
        /// Check text limits, lookup indices and the ranges allowed by each record type.
        pub(super) fn validate_station(&self, s: &Station) -> Result<(), String> {
            for (name, value, max) in [
                ("name", &s.name, 90),
                ("source", &s.source, 90),
                ("comments", &s.comments, 10000),
                ("notes", &s.notes, 10000),
                ("station identifier context", &s.station_id_context, 90),
                ("station identifier", &s.station_id, 90),
                ("extra fields", &s.xfields, 10000),
            ] {
                if encode_latin1(value)?.len() >= max {
                    return Err(format!("{name} exceeds {} characters", max - 1));
                }
            }
            if clip(&s.name).is_empty() {
                return Err("Station name is empty".into());
            }
            if !s.latitude.is_finite()
                || !(-90.0..=90.0).contains(&s.latitude)
                || !s.longitude.is_finite()
                || !(-180.0..=180.0).contains(&s.longitude)
            {
                return Err("Invalid station coordinates".into());
            }
            for (name, index, len) in [
                ("time zone", s.tzfile, self.tzfiles.len()),
                ("country", s.country, self.countries.len()),
                ("restriction", s.restriction, self.restrictions.len()),
                ("legalese", s.legalese, self.legaleses.len()),
                ("direction units", s.direction_units, self.dir_units.len()),
                ("level units", s.level_units, self.level_units.len()),
            ] {
                if index >= len {
                    return Err(format!("Invalid {name} index"));
                }
            }
            let date_ok = |v: u32| {
                v == 0
                    || (v < 1 << 27
                        && (1..=12).contains(&(v / 100 % 100))
                        && (1..=31).contains(&(v % 100)))
            };
            if !date_ok(s.date_imported) {
                return Err("Invalid imported date".into());
            }
            if !(0..=361).contains(&s.min_direction) || !(0..=361).contains(&s.max_direction) {
                return Err("Direction must be 0..361".into());
            }
            let time_ok = |t: i32| (-4096..=4095).contains(&t) && t % 100 < 60;
            let finite_range = |v: f64, lo: f64, hi: f64| v.is_finite() && (lo..=hi).contains(&v);
            match s.record_type {
                1 => {
                    if s.reference_station != -1 {
                        return Err("Reference station must have reference index -1".into());
                    }
                    if !finite_range(s.datum_offset, -13421.7728, 13421.7727)
                        || s.datum >= self.datums.len()
                    {
                        return Err("Invalid datum".into());
                    }
                    if !time_ok(s.zone_offset)
                        || !date_ok(s.expiration_date)
                        || !date_ok(s.last_date_on_station)
                        || s.months_on_station > 1023
                        || s.confidence > 15
                    {
                        return Err(
                            "Invalid reference station date, time offset, duration, or confidence"
                                .into(),
                        );
                    }
                    if s.amplitude.len() != self.constituents.len()
                        || s.epoch.len() != self.constituents.len()
                    {
                        return Err("Incorrect constituent array length".into());
                    }
                    if s.amplitude.iter().any(|&a| !finite_range(a, 0.0, 52.4287))
                        || s.epoch.iter().any(|&e| !finite_range(e, 0.0, 360.0))
                    {
                        return Err("Constituent amplitude or epoch is out of range".into());
                    }
                }
                2 => {
                    let r = usize::try_from(s.reference_station)
                        .ok()
                        .and_then(|i| self.stations.get(i));
                    if !r.is_some_and(|s| s.record_type == 1) {
                        return Err("Subordinate station must reference a reference station".into());
                    }
                    if ![s.min_time_add, s.max_time_add].into_iter().all(time_ok)
                        || ![s.flood_begins, s.ebb_begins]
                            .into_iter()
                            .all(|v| v == 2560 || time_ok(v))
                    {
                        return Err("Invalid subordinate time offset".into());
                    }
                    if ![s.min_level_add, s.max_level_add]
                        .into_iter()
                        .all(|v| finite_range(v, -65.536, 65.535))
                        || ![s.min_level_multiply, s.max_level_multiply]
                            .into_iter()
                            .all(|v| finite_range(v, 0.0, 65.535))
                    {
                        return Err("Invalid subordinate level correction".into());
                    }
                }
                _ => return Err("Station type must be 1 or 2".into()),
            }
            Ok(())
        }
        /// Assemble a version 2 database. The body determines the sizes and offsets
        /// needed to finish the ASCII header, which precedes it on disk.
        fn to_bytes(&self) -> Result<Vec<u8>, String> {
            self.validate_arrays()?;
            if self.stations.len() > 131071 {
                return Err("Too many stations".into());
            }
            for s in &self.stations {
                self.validate_station(s)
                    .map_err(|e| format!("{}: {e}", s.name))?;
            }
            let mut h = Header(BTreeMap::new());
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
                h.0.insert(k.into(), v.to_string());
            }
            h.0.insert("VERSION".into(), "TCD 2.2".into());
            h.0.insert("LAST MODIFIED".into(), timestamp());
            for (k, v) in [
                ("NUMBER OF RECORDS", self.stations.len() as i64),
                ("START YEAR", self.start_year as i64),
                ("NUMBER OF YEARS", self.number_of_years as i64),
            ] {
                h.0.insert(k.into(), v.to_string());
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
                h.0.insert(format!("{name} BITS"), bits.to_string());
                h.0.insert(count_key.into(), values.len().to_string());
                h.0.insert(format!("{name} SIZE"), width.to_string());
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
                h.0.insert(format!("{prefix} BITS"), bits.to_string());
                h.0.insert(format!("{prefix} SCALE"), scale.to_string());
                h.0.insert(format!("{prefix} OFFSET"), lo.to_string());
            }
            for s in &self.stations {
                body.extend(encode_station(s, &h)?);
            }
            h.0.insert("END OF FILE".into(), (4100 + body.len()).to_string());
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
                writeln!(ascii, "[{key}] = {}", h.text(key)).unwrap();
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

use std::{
    fs,
    path::{Path, PathBuf},
    str::FromStr,
};
use tcd::{Database, Station};

fn number<T: FromStr>(s: &str) -> Result<T, String> {
    s.trim().parse().map_err(|_| format!("Invalid number: {s}"))
}
/// Reuse the first matching entry or append a new name without shifting existing indices.
fn lookup(table: &mut Vec<String>, s: &str) -> usize {
    let s = s.trim();
    if let Some(i) = table.iter().position(|v| v == s) {
        i
    } else {
        table.push(s.into());
        table.len() - 1
    }
}
/// Convert HH:MM to signed HHMM. Read the sign separately to preserve offsets like -00:30.
fn time_offset(s: &str) -> Result<i32, String> {
    let s = s.trim();
    let (h, m) = s.split_once(':').ok_or("Expected a time in HH:MM form")?;
    let h: i32 = number(h)?;
    let m: i32 = number(m)?;
    let hour = h.checked_abs().ok_or("Time offset hour overflow")?;
    if !(0..60).contains(&m) || hour > 40 {
        return Err("Time offset out of range".into());
    }
    Ok((hour * 100 + m) * if s.starts_with('-') { -1 } else { 1 })
}
fn read_input(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    // Historic harmonics files use single-byte text; also accept UTF-8 input.
    Ok(match String::from_utf8(bytes) {
        Ok(s) => s.trim_start_matches('\u{feff}').to_owned(),
        Err(e) => tcd::latin1(e.as_bytes()),
    }
    .replace("\r\n", "\n"))
}
/// Iterator over the header, where blank lines and comments have no semantic meaning.
struct DataLines<'a> {
    lines: std::str::Lines<'a>,
}
impl<'a> DataLines<'a> {
    fn next(&mut self) -> Result<&'a str, String> {
        self.lines
            .by_ref()
            .map(str::trim)
            .find(|s| !s.is_empty() && !s.starts_with('#'))
            .ok_or_else(|| "Unexpected end of harmonics header".into())
    }
    /// Read one possibly wrapped row per constituent in the order of the speed table.
    fn annual(&mut self, names: &[String], years: usize) -> Result<Vec<Vec<f64>>, String> {
        let mut rows = Vec::new();
        for name in names {
            if self.next()? != name {
                return Err(format!("Constituent names don't match: expected {name}"));
            }
            let mut row = Vec::new();
            while row.len() < years {
                for token in self.next()?.split_whitespace() {
                    row.push(number::<f64>(token)?);
                }
                if row.len() > years {
                    return Err("Too many annual constituent values".into());
                }
            }
            rows.push(row);
        }
        if self.next()? != "*END*" {
            return Err("Missing annual-table *END* marker".into());
        }
        Ok(rows)
    }
}
/// Establish the constituent and year axes that all imported stations will share.
fn harmonic_database(text: &str) -> Result<Database, String> {
    let mut lines = DataLines {
        lines: text.lines(),
    };
    let n: usize = number(lines.next()?)?;
    if !(1..=255).contains(&n) {
        return Err("Invalid constituent count".into());
    }
    let mut names = Vec::new();
    let mut speeds = Vec::new();
    for _ in 0..n {
        let line = lines.next()?;
        let f: Vec<_> = line.split_whitespace().collect();
        if f.len() != 2 {
            return Err(format!("Invalid constituent speed: {line}"));
        }
        names.push(f[0].to_owned());
        speeds.push(number(f[1])?);
    }
    let start = number(lines.next()?)?;
    let years: usize = number(lines.next()?)?;
    if !(1..=10000).contains(&years) {
        return Err("Invalid year count".into());
    }
    let equilibrium = lines.annual(&names, years)?;
    if number::<usize>(lines.next()?)? != years {
        return Err("Number of years don't match!".into());
    }
    let nodes = lines.annual(&names, years)?;
    Database::new(start, years, names, speeds, equilibrium, nodes)
}
/// Apply recognized metadata from a station's leading comments and retain free text.
fn hot_comment(db: &mut Database, rec: &mut Station, line: &str) -> Result<(), String> {
    let comment = line.strip_prefix('#').unwrap_or(line);
    let text = comment.strip_prefix(' ').unwrap_or(comment);
    if text.contains("BEGIN HOT COMMENTS") {
        return Ok(());
    }
    if let Some((key, value)) = text.split_once(':') {
        let v = value.trim();
        match key {
            "country" => rec.country = lookup(&mut db.countries, v),
            "Source" | "source" => rec.source = v.into(),
            "restriction" => rec.restriction = lookup(&mut db.restrictions, v),
            "note" => {
                rec.notes.push_str(value.strip_prefix(' ').unwrap_or(value));
                rec.notes.push('\n');
            }
            "station_id_context" => rec.station_id_context = v.into(),
            "station_id" => rec.station_id = v.into(),
            "date_imported" => rec.date_imported = number(v)?,
            "max_direction" => rec.max_direction = number(v)?,
            "min_direction" => rec.min_direction = number(v)?,
            "Datum" | "datum" | "Datumkind" | "datumkind" => rec.datum = lookup(&mut db.datums, v),
            "expiration" => rec.expiration_date = number(v)?,
            "used_until" => {
                let f: Vec<_> = v.split('-').collect();
                if f.len() != 3 {
                    return Err("Invalid used_until date".into());
                }
                rec.expiration_date = number::<u32>(f[0])?
                    .checked_mul(10000)
                    .and_then(|y| y.checked_add(number::<u32>(f[1]).ok()?.checked_mul(100)?))
                    .and_then(|y| y.checked_add(number::<u32>(f[2]).ok()?))
                    .ok_or("Invalid used_until date")?;
            }
            "months_on_station" => rec.months_on_station = number(v)?,
            "last_date_on_station" => rec.last_date_on_station = number(v)?,
            "confidence" => rec.confidence = number(v)?,
            "!units" => (),
            "!longitude" => rec.longitude = number(v)?,
            "!latitude" => rec.latitude = number(v)?,
            _ => {
                rec.comments.push_str(text);
                rec.comments.push('\n');
            }
        }
    } else {
        rec.comments.push_str(text);
        rec.comments.push('\n');
    }
    Ok(())
}
/// Reverse a negative amplitude by shifting the phase half a turn, then wrap to degrees.
fn harmonic(mut amplitude: f64, mut epoch: f64, invalid: &str) -> Result<(f64, f64), String> {
    if !amplitude.is_finite() || !epoch.is_finite() {
        return Err(invalid.into());
    }
    if amplitude < 0.0 {
        amplitude = -amplitude;
        epoch += 180.0;
    }
    Ok((amplitude, epoch.rem_euclid(360.0)))
}

/// Import reference stations following the two annual tables. Return the number accepted.
fn process_harmonics(db: &mut Database, text: &str) -> Result<usize, String> {
    let lines: Vec<_> = text.lines().collect();
    let mut p = lines
        .iter()
        .enumerate()
        .filter(|(_, l)| l.trim() == "*END*")
        .nth(1)
        .map(|(i, _)| i + 1)
        .ok_or("Missing two annual-table end markers")?;
    // Skip recognized introductory prose, retaining the entire station comment block.
    let first =
        (p..lines.len()).find(|&i| !lines[i].starts_with('#') && !lines[i].trim().is_empty());
    let Some(first) = first else {
        return Ok(0);
    };
    if let Some(end_intro) = (p..first)
        .find(|&i| lines[i].contains("MERCHANTABILITY"))
        .or_else(|| (p..first).find(|&i| lines[i].contains("same order as defined above.")))
    {
        p = end_intro + 1;
        if p < first && lines[p].trim() == "#" {
            p += 1;
        }
    }
    let mut count = 0;
    while p < lines.len() {
        let mut rec = db.default_station(1);
        rec.confidence = 10;
        rec.restriction = lookup(&mut db.restrictions, "Non-commercial use only");
        rec.datum = lookup(&mut db.datums, "Mean Lower Low Water");
        while p < lines.len() && (lines[p].starts_with('#') || lines[p].trim().is_empty()) {
            hot_comment(db, &mut rec, lines[p])?;
            p += 1;
        }
        if p == lines.len() {
            break;
        }
        rec.name = lines[p].into();
        p += 1;
        let next = |p: &mut usize| -> Result<&str, String> {
            let line = lines.get(*p).copied().ok_or("Truncated station record")?;
            *p += 1;
            Ok(line)
        };
        let zone: Vec<_> = next(&mut p)?.split_whitespace().collect();
        if zone.len() != 2 {
            return Err(format!("Invalid time meridian for {}", rec.name));
        }
        rec.zone_offset = time_offset(zone[0])?;
        rec.tzfile = lookup(&mut db.tzfiles, zone[1]);
        let datum: Vec<_> = next(&mut p)?.split_whitespace().collect();
        if datum.len() != 2 {
            return Err(format!("Invalid datum for {}", rec.name));
        }
        rec.datum_offset = number(datum[0])?;
        let unit = db.level_units.iter().position(|s| s == datum[1]);
        // Harmonic rows are positional. Even a placeholder for an absent term consumes a row.
        for i in 0..db.constituents.len() {
            let vals: Vec<_> = next(&mut p)?.split_whitespace().collect();
            if vals.len() != 3 {
                return Err(format!("Invalid constituent record for {}", rec.name));
            }
            (rec.amplitude[i], rec.epoch[i]) = harmonic(
                number(vals[1])?,
                number(vals[2])?,
                "Non-finite harmonic constant",
            )?;
        }
        if rec.comments.ends_with('\n') {
            rec.comments.pop();
        }
        if let Some(u) = unit {
            rec.level_units = u;
            db.add_station(rec)?;
            count += 1;
        } else {
            eprintln!("Invalid level units for record - {}", rec.name);
        }
    }
    Ok(count)
}
/// Build or extend one database, publishing it only after processing all inputs.
fn run_build(args: &[std::ffi::OsString]) -> Result<(), String> {
    const USAGE: &str = "Usage: build_tide_db output_tcd_filename input_master_harm \
        [input_child_harm...] [input_xml...] [input_nvo...]";
    if args.len() == 2 && (args[1] == "--help" || args[1] == "-h") {
        println!("{USAGE}");
        return Ok(());
    }
    if args.len() < 3 {
        return Err(USAGE.into());
    }
    let mut output = PathBuf::from(&args[1]);
    if !output
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("tcd"))
    {
        output.as_mut_os_string().push(".tcd");
    }
    if output.exists() {
        let destination = fs::canonicalize(&output).map_err(|e| e.to_string())?;
        for path in args.iter().skip(2) {
            if fs::canonicalize(Path::new(path)).ok().as_ref() == Some(&destination) {
                return Err("An input file must not be used as the output database".into());
            }
        }
    }
    let first = read_input(Path::new(&args[2]))?;
    if first.starts_with('<') {
        return Err("Cannot use an XML file as the first input file!".into());
    }
    let mut db = if output.exists() {
        let d = Database::read(&output)?;
        if d.major_rev < 2 {
            return Err(
                "Existing output database is read-only version 1; select a new output file".into(),
            );
        }
        d
    } else {
        eprintln!("\nCreating TCD file from {}", Path::new(&args[2]).display());
        if Path::new(&args[2])
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("nvo"))
        {
            navo_database()?
        } else {
            harmonic_database(&first)?
        }
    };
    let mut count = 0;
    // Reuse the first file for station data. XML references can only resolve to
    // stations already present, so preserve the command-line order.
    let inputs =
        std::iter::once(Ok(first)).chain(args[3..].iter().map(|path| read_input(Path::new(path))));
    for (path, text) in args[2..].iter().zip(inputs) {
        eprintln!("\nProcessing file {}", Path::new(path).display());
        let text = text?;
        count += if Path::new(path)
            .extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case("nvo"))
        {
            process_navo(&mut db, &text)?
        } else if text.starts_with('<') {
            process_xml(&mut db, &text)?
        } else {
            process_harmonics(&mut db, &text)?
        };
    }
    db.write(&output)?;
    eprintln!("{count} records written");
    Ok(())
}
fn main() {
    if let Err(e) = run_build(&std::env::args_os().collect::<Vec<_>>()) {
        eprintln!("{e}");
        std::process::exit(1);
    }
}

/// Extract a double-quoted value from a line in the legacy station XML format.
fn xml_attribute<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let tail = &line[line.find(key)? + key.len()..];
    let tail = &tail[tail.find('"')? + 1..];
    Some(&tail[..tail.find('"')?])
}

fn xml_level_units(db: &Database, rec: &mut Station, line: &str, found: &mut bool) {
    if let Some(unit) = xml_attribute(line, "units=") {
        if let Some(index) = db.level_units.iter().position(|v| v == unit) {
            if *found && rec.level_units != index {
                eprintln!("ERROR!  Conflicting level units in station {}", rec.name);
            }
            rec.level_units = index;
            *found = true;
        } else {
            eprintln!("ERROR parsing units for leveladd on station {}", rec.name);
        }
    } else {
        eprintln!("Missing units for leveladd on station {}", rec.name);
    }
}

/// Apply a correction to both extrema (0), the minimum (1) or the maximum (2).
fn xml_correction(
    db: &Database,
    rec: &mut Station,
    line: &str,
    kind: u8,
    found: &mut bool,
) -> Result<(), String> {
    if let Some(v) = xml_attribute(line, "<timeadd value=") {
        let t = time_offset(v)?;
        if kind != 2 {
            rec.min_time_add = t;
        }
        if kind != 1 {
            rec.max_time_add = t;
        }
    }
    if let Some(v) = xml_attribute(line, "<leveladd value=") {
        let x = number(v)?;
        if kind != 2 {
            rec.min_level_add = x;
        }
        if kind != 1 {
            rec.max_level_add = x;
        }
        xml_level_units(db, rec, line, found);
    }
    if let Some(v) = xml_attribute(line, "<levelmultiply value=") {
        let x = number(v)?;
        if kind != 2 {
            rec.min_level_multiply = x;
        }
        if kind != 1 {
            rec.max_level_multiply = x;
        }
    }
    if kind != 0 {
        if let Some(v) = xml_attribute(line, "<direction value=") {
            let mut direction: i32 = number(v)?;
            if direction < 0 {
                direction += 360;
            }
            direction %= 360;
            if kind == 1 {
                rec.min_direction = direction;
            } else {
                rec.max_direction = direction;
            }
            if let Some(v) = xml_attribute(line, "units=") {
                if let Some(index) = db.dir_units.iter().position(|u| u == v) {
                    rec.direction_units = index;
                } else {
                    eprintln!("ERROR parsing direction units on station {}", rec.name);
                }
            } else {
                eprintln!("Missing units for direction on station {}", rec.name);
            }
        }
    }
    Ok(())
}

/// Resolve a subordinate by reference name. A missing named reference skips this station.
fn xml_station(db: &mut Database, name: &str, lines: &[&str]) -> Result<Option<Station>, String> {
    let mut rec = db.default_station(2);
    rec.name = name.to_string();
    rec.restriction = lookup(&mut db.restrictions, "Non-commercial use only");
    // The default reference index for this record format is zero.
    rec.reference_station = 0;
    let mut found_timezone = false;
    let mut found_level_units = false;
    let mut simple = false;
    let mut group = 0u8;
    for &line in lines {
        if line.contains("<simpleoffsets>") {
            simple = true;
        }
        if !simple && line.contains("<max>") {
            group = 2;
            continue;
        }
        if !simple && line.contains("<min>") {
            group = 1;
            continue;
        }
        // Track the active group across lines so each correction reaches the right extremum.
        if !simple && group != 0 {
            xml_correction(db, &mut rec, line, group, &mut found_level_units)?;
            if line.contains("</max>") || line.contains("</min>") {
                group = 0;
            }
            continue;
        }
        if let Some(v) = xml_attribute(line, "name=") {
            rec.name = v.into();
        } else if let Some(v) = xml_attribute(line, "country=") {
            rec.country = lookup(&mut db.countries, v);
        } else if let Some(v) = xml_attribute(line, "source=") {
            rec.source = v.into();
        } else if let Some(v) = xml_attribute(line, "pedigree=") {
            if rec.source.is_empty() {
                rec.source = v.into();
            }
        } else if let Some(v) = xml_attribute(line, "restriction=") {
            rec.restriction = lookup(&mut db.restrictions, v);
        } else if let Some(v) = xml_attribute(line, "latitude=") {
            rec.latitude = number(v)?;
        } else if let Some(v) = xml_attribute(line, "longitude=") {
            rec.longitude = number(v)?;
        } else if let Some(v) = xml_attribute(line, "timezone=") {
            rec.tzfile = lookup(&mut db.tzfiles, v);
            found_timezone = true;
        } else if let Some(v) = xml_attribute(line, "note=") {
            rec.notes = v.into();
        } else if let Some(v) = xml_attribute(line, "station_id_context=") {
            rec.station_id_context = v.into();
        } else if let Some(v) = xml_attribute(line, "station_id=") {
            rec.station_id = v.into();
        } else if let Some(v) = xml_attribute(line, "date_imported=") {
            rec.date_imported = number(v)?;
        } else if let Some(v) = xml_attribute(line, "reference=") {
            if let Some(index) = db.stations.iter().position(|s| s.name == v) {
                rec.reference_station = index as i32;
                rec.level_units = db.stations[index].level_units;
                if !found_timezone {
                    rec.tzfile = db.stations[index].tzfile;
                }
            } else {
                eprintln!(
                    "Can't find reference station {} for station {}",
                    v, rec.name
                );
                return Ok(None);
            }
        }
        if simple {
            xml_correction(db, &mut rec, line, 0, &mut found_level_units)?;
        } else {
            if let Some(v) = xml_attribute(line, "<floodbegins value=") {
                rec.flood_begins = time_offset(v)?;
            }
            if let Some(v) = xml_attribute(line, "<ebbbegins value=") {
                rec.ebb_begins = time_offset(v)?;
            }
        }
    }
    if group != 0 {
        return Err(format!("Unclosed offset group in station {}", rec.name));
    }
    Ok(Some(rec))
}

/// Associate each station comment block with the following XML station.
fn process_xml(db: &mut Database, text: &str) -> Result<usize, String> {
    let lines: Vec<&str> = text.lines().collect();
    let start = lines
        .iter()
        .position(|line| line.starts_with("<document>"))
        .ok_or("Missing <document> in offsets file")?;
    let mut i = start + 1;
    let mut comments = String::new();
    let mut in_comment = false;
    let mut count = 0;
    while i < lines.len() {
        let line = lines[i];
        i += 1;
        if line.starts_with("<!-- Comments on ") {
            in_comment = true;
        } else if in_comment {
            if line.starts_with("-->") {
                in_comment = false;
            } else {
                comments.push_str(line);
                comments.push('\n');
                if comments.len() >= 10000 {
                    return Err("Station comments are too long".into());
                }
            }
        } else if let Some(name) = xml_attribute(line, "<subordinatestation name=") {
            let end = (i..lines.len())
                .find(|&j| lines[j].contains("</subordinatestation>"))
                .ok_or_else(|| format!("Unclosed subordinate station {name}"))?;
            if let Some(mut rec) = xml_station(db, name, &lines[i..end])? {
                rec.comments = std::mem::take(&mut comments);
                db.add_station(rec)?;
                count += 1;
            }
            i = end + 1;
        }
    }
    if in_comment {
        return Err("Unclosed station comment".into());
    }
    Ok(count)
}

// Generic astronomical definitions used for standalone NAVO input.
fn navo_database() -> Result<Database, String> {
    let names = [
        "J1", "K1", "K2", "L2", "M1", "M2", "M3", "M4", "M6", "M8", "N2", "2N2", "O1", "OO1", "P1",
        "Q1", "2Q1", "R2", "S1", "S2", "S4", "S6", "T2", "LDA2", "MU2", "NU2", "RHO1", "MK3",
        "2MK3", "MN4", "MS4", "2SM2", "MF", "MSF", "MM", "SA", "SSA", "SA-IOS", "MF-IOS", "S1-IOS",
        "OO1-IOS", "R2-IOS", "A7", "2MK5", "2MK6", "2MN2", "2MN6", "2MS6", "2NM6", "2SK5", "2SM6",
        "3MK7", "3MN8", "3MS2", "3MS4", "3MS8", "ALP1", "BET1", "CHI1", "H1", "H2", "KJ2", "ETA2",
        "KQ1", "UPS1", "M10", "M12", "MK4", "MKS2", "MNS2", "EPS2", "MO3", "MP1", "TAU1", "MPS2",
        "MSK6", "MSM", "MSN2", "MSN6", "NLK2", "NO1", "OP2", "OQ2", "PHI1", "KP1", "PI1", "TK1",
        "PSI1", "RP1", "S3", "SIG1", "SK3", "SK4", "SN4", "SNK6", "SO1", "SO3", "THE1", "2PO1",
        "2NS2", "MLN2S2", "2ML2S2", "SKM2", "2MS2K2", "MKL2S2", "M2(KS)2", "2SN(MK)2", "2KM(SN)2",
        "NO3", "2MLS4", "ML4", "N4", "SL4", "MNO5", "2MO5", "MSK5", "3KM5", "2MP5", "3MP5", "MNK5",
        "2NMLS6", "MSL6", "2ML6", "2MNLS6", "3MLS6", "2MNO7", "2NMK7", "2MSO7", "MSKO7", "2MSN8",
        "2(MS)8", "2(MN)8", "2MSL8", "4MLS8", "3ML8", "3MK8", "2MSK8", "2M2NK9", "3MNK9", "4MK9",
        "3MSK9", "4MN10", "3MNS10", "4MS10", "3MSL10", "3M2S10", "4MSK11", "4MNS12", "5MS12",
        "4MSL12", "4M2S12", "M1C", "3MKS2", "OQ2-HORN", "MSK2", "MSP2", "2MP3", "4MS4", "2MNS4",
        "2MSK4", "3MN4", "2MSN4", "3MK5", "3MO5", "3MNS6", "4MS6", "2MNU6", "3MSK6", "MKNU6",
        "3MSN6", "M7", "2MNK8", "2(MS)N10",
    ];
    // Speeds are in degrees per hour, in the same order as the names above.
    let speeds = vec![
        15.5854433,
        15.0410686,
        30.0821373,
        29.5284789,
        14.4966939,
        28.9841042,
        43.4761563,
        57.9682084,
        86.9523126,
        115.9364169,
        28.4397295,
        27.8953548,
        13.9430356,
        16.1391017,
        14.9589314,
        13.3986609,
        12.8542862,
        30.0410667,
        15.0,
        30.0,
        60.0,
        90.0,
        29.9589333,
        29.4556253,
        27.9682084,
        28.5125831,
        13.4715145,
        44.0251729,
        42.9271398,
        57.4238337,
        58.9841042,
        31.0158958,
        1.0980331,
        1.0158958,
        0.5443747,
        0.0410686,
        0.0821373,
        0.0410667,
        1.0980331,
        15.000002,
        16.1391017,
        30.0410667,
        1.6424078,
        73.0092771,
        88.0503457,
        29.5284789,
        86.4079379,
        87.9682084,
        85.8635632,
        75.0410686,
        88.9841042,
        101.9933813,
        115.3920422,
        26.9523126,
        56.9523126,
        116.9523126,
        12.3827651,
        14.4145567,
        14.5695476,
        28.9430375,
        29.0251709,
        30.626512,
        30.626512,
        16.6834764,
        16.6834764,
        144.9205211,
        173.9046253,
        59.0662415,
        29.0662415,
        27.4238337,
        27.4238337,
        42.9271398,
        14.0251729,
        14.0251729,
        28.9430356,
        89.0662415,
        0.4715211,
        30.5443747,
        87.4238337,
        27.8860711,
        14.4966939,
        28.9019669,
        27.3509801,
        15.1232059,
        15.1232059,
        14.9178647,
        14.9178647,
        15.0821353,
        15.0821353,
        45.0,
        12.9271398,
        45.0410686,
        60.0821373,
        58.4397295,
        88.5218668,
        16.0569644,
        43.9430356,
        15.5125897,
        15.9748271,
        26.879459,
        26.9523126,
        27.4966873,
        31.0980331,
        27.8039339,
        28.5947204,
        29.1483788,
        29.373488,
        30.7086493,
        42.3827651,
        57.4966873,
        58.5125831,
        56.879459,
        59.5284789,
        71.3668693,
        71.911244,
        74.0251729,
        74.1073101,
        72.9271398,
        71.9933813,
        72.4649024,
        85.3920422,
        88.5125831,
        87.4966873,
        85.9364169,
        86.4807916,
        100.3509735,
        100.9046319,
        101.911244,
        103.0092771,
        116.4079379,
        117.9682084,
        114.8476675,
        117.4966873,
        115.4648958,
        116.4807916,
        117.0344499,
        118.0503457,
        129.8887361,
        130.4331108,
        130.9774855,
        131.9933813,
        144.3761464,
        145.3920422,
        145.9364169,
        146.4807916,
        146.9523126,
        160.9774855,
        174.3761464,
        174.9205211,
        175.4648958,
        175.9364169,
        14.4920521,
        26.8701754,
        27.3416965,
        28.9019669,
        29.0251729,
        43.0092771,
        55.9364169,
        56.4079379,
        57.8860711,
        58.5125831,
        59.5284789,
        71.911244,
        73.0092771,
        85.3920422,
        85.9364169,
        86.4807916,
        86.8701754,
        87.5788246,
        88.5125831,
        101.4490066,
        116.4900752,
        146.4079379,
    ];
    // Annual equilibrium arguments in degrees, one row per constituent from 1970 through 2037.
    let equilibrium = vec![
        vec![
            270.05, 1.78, 92.97, 197.37, 286.57, 14.27, 100.25, 198.59, 281.78, 4.92, 89.08,
            188.94, 276.5, 5.57, 95.83, 201.0, 292.69, 24.71, 116.8, 222.8, 314.35, 45.25, 135.2,
            237.9, 324.96, 50.25, 134.02, 231.09, 314.52, 39.28, 125.78, 228.0, 317.57, 48.2,
            139.58, 245.48, 337.55, 69.61, 161.44, 266.83, 357.39, 86.88, 174.94, 275.37, 0.02,
            83.38, 166.42, 264.32, 349.74, 76.91, 165.67, 269.74, 0.69, 92.28, 184.25, 290.4,
            22.39, 114.06, 205.13, 309.37, 38.34, 125.78, 211.47, 309.58, 32.69, 115.92, 200.32,
            300.47,
        ],
        vec![
            13.44, 15.49, 17.1, 19.05, 19.16, 18.22, 16.17, 14.11, 10.46, 6.78, 3.66, 2.49, 1.46,
            1.47, 2.36, 4.91, 6.93, 9.21, 11.55, 14.76, 16.66, 18.05, 18.71, 19.41, 18.04, 15.58,
            12.24, 9.48, 5.96, 3.18, 1.46, 1.83, 2.21, 3.38, 5.15, 8.28, 10.6, 12.92, 15.04, 17.76,
            18.89, 19.2, 18.51, 17.7, 14.86, 11.3, 7.56, 5.26, 2.87, 1.58, 1.37, 3.07, 4.49, 6.43,
            8.66, 12.0, 14.26, 16.25, 17.78, 19.6, 19.55, 18.43, 16.21, 14.02, 10.32, 6.69, 3.71,
            2.72,
        ],
        vec![
            207.25, 211.54, 214.77, 218.44, 218.22, 215.87, 211.5, 207.58, 200.89, 194.16, 188.16,
            185.6, 183.05, 182.63, 184.17, 189.26, 193.46, 198.3, 203.3, 209.98, 213.91, 216.6,
            217.6, 218.53, 215.36, 210.34, 204.04, 199.21, 192.68, 187.17, 183.36, 183.61, 183.99,
            186.18, 189.78, 196.26, 201.21, 206.15, 210.62, 216.1, 218.18, 218.42, 216.55, 214.58,
            208.98, 202.4, 195.61, 191.35, 186.43, 183.41, 182.51, 185.62, 188.41, 192.41, 197.15,
            204.13, 208.93, 213.08, 216.1, 219.49, 218.93, 216.23, 211.57, 207.47, 200.72, 194.06,
            188.25, 185.98,
        ],
        vec![
            263.01, 59.88, 245.03, 81.9, 282.66, 98.96, 276.37, 99.71, 297.89, 131.01, 310.2,
            116.37, 313.4, 159.24, 350.38, 135.56, 334.44, 188.11, 26.26, 165.34, 2.18, 212.44,
            49.08, 205.69, 30.36, 229.37, 66.73, 242.79, 59.19, 244.12, 83.71, 275.07, 95.26,
            260.71, 105.01, 306.25, 133.04, 286.91, 131.88, 331.5, 160.87, 324.65, 157.82, 348.14,
            182.73, 3.65, 182.09, 1.96, 202.17, 39.83, 211.34, 17.26, 224.34, 74.18, 246.06, 41.02,
            250.95, 101.09, 279.45, 75.08, 275.5, 118.08, 307.73, 112.34, 296.36, 131.77, 330.9,
            150.45,
        ],
        vec![
            155.31, 48.57, 307.44, 235.19, 158.91, 51.78, 302.47, 198.58, 135.99, 41.87, 291.54,
            170.58, 87.77, 30.23, 291.57, 171.7, 81.59, 31.81, 299.2, 179.73, 85.44, 33.71, 304.99,
            184.05, 79.09, 4.84, 293.81, 176.94, 64.81, 319.81, 251.4, 167.57, 62.96, 316.2,
            237.35, 169.82, 70.23, 323.54, 239.49, 174.78, 77.3, 328.53, 231.31, 159.58, 72.78,
            322.99, 211.44, 102.41, 42.75, 314.62, 206.58, 90.25, 24.65, 317.03, 213.12, 96.21,
            25.29, 323.68, 220.94, 101.49, 16.36, 318.7, 220.3, 96.57, 348.29, 265.7, 200.61,
            88.19,
        ],
        vec![
            165.43, 266.78, 7.96, 84.54, 185.26, 285.75, 26.03, 101.78, 201.83, 301.88, 42.01,
            117.89, 218.36, 319.06, 60.0, 136.77, 238.11, 339.56, 81.04, 158.08, 259.37, 0.47,
            101.33, 177.58, 277.98, 18.2, 118.3, 193.96, 294.03, 34.2, 134.53, 210.71, 311.5,
            52.53, 153.76, 230.77, 332.24, 73.7, 175.08, 251.92, 352.94, 93.71, 194.25, 270.19,
            10.35, 110.42, 210.46, 286.18, 26.41, 126.83, 227.47, 303.98, 45.09, 146.39, 247.82,
            324.92, 66.36, 167.68, 268.83, 345.37, 86.05, 186.5, 286.76, 2.49, 102.54, 202.6,
            302.74, 18.65,
        ],
        vec![
            68.15, 40.17, 11.94, 306.81, 277.89, 248.62, 219.04, 152.67, 122.75, 92.83, 63.01,
            356.84, 327.54, 298.58, 269.99, 205.16, 177.17, 149.34, 121.55, 57.12, 29.05, 0.7,
            332.0, 266.37, 236.97, 207.3, 177.44, 110.93, 81.04, 51.3, 21.8, 316.06, 287.25,
            258.79, 230.64, 166.15, 138.36, 110.55, 82.63, 17.89, 349.41, 320.57, 291.37, 225.29,
            195.53, 165.63, 135.69, 69.27, 39.62, 10.24, 341.21, 275.96, 247.63, 219.59, 191.73,
            127.38, 99.54, 71.53, 43.25, 338.06, 309.08, 279.76, 250.14, 183.74, 153.81, 123.9,
            94.11, 27.98,
        ],
        vec![
            330.86, 173.56, 15.92, 169.08, 10.52, 211.49, 52.06, 203.56, 43.67, 243.77, 84.01,
            235.78, 76.72, 278.11, 119.99, 273.55, 116.22, 319.12, 162.07, 316.15, 158.73, 0.93,
            202.67, 355.16, 195.97, 36.4, 236.59, 27.91, 228.05, 68.39, 269.07, 61.41, 263.0,
            105.05, 307.52, 101.54, 304.48, 147.41, 350.17, 143.85, 345.87, 187.43, 28.5, 180.39,
            20.71, 220.84, 60.93, 212.36, 52.82, 253.66, 94.94, 247.95, 90.18, 292.78, 135.64,
            289.83, 132.72, 335.37, 177.66, 330.75, 172.11, 13.01, 213.52, 4.99, 205.08, 45.2,
            245.48, 37.31,
        ],
        vec![
            136.29, 80.34, 23.88, 253.62, 195.78, 137.24, 78.09, 305.34, 245.5, 185.65, 126.02,
            353.68, 295.07, 237.17, 179.99, 50.32, 354.33, 298.67, 243.11, 114.23, 58.1, 1.4,
            304.0, 172.74, 113.95, 54.61, 354.89, 221.87, 162.08, 102.59, 43.6, 272.12, 214.49,
            157.58, 101.29, 332.31, 276.71, 221.11, 165.25, 35.77, 338.81, 281.14, 222.75, 90.58,
            31.06, 331.26, 271.39, 138.54, 79.23, 20.48, 322.42, 191.93, 135.27, 79.17, 23.46,
            254.75, 199.08, 143.05, 86.5, 316.12, 258.16, 199.51, 140.28, 7.48, 307.62, 247.79,
            188.22, 55.96,
        ],
        vec![
            301.72, 347.12, 31.84, 338.16, 21.04, 62.98, 104.12, 47.12, 87.34, 127.54, 168.03,
            111.57, 153.43, 196.22, 239.98, 187.1, 232.45, 278.23, 324.14, 272.31, 317.47, 1.86,
            45.34, 350.32, 31.93, 72.81, 113.18, 55.82, 96.1, 136.79, 178.14, 122.82, 165.99,
            210.11, 255.05, 203.08, 248.95, 294.81, 340.33, 287.7, 331.75, 14.85, 57.0, 0.77,
            41.42, 81.68, 121.85, 64.73, 105.64, 147.31, 189.89, 135.9, 180.36, 225.57, 271.28,
            219.67, 265.43, 310.74, 355.33, 301.49, 344.22, 26.02, 67.04, 9.97, 50.16, 90.39,
            130.96, 74.61,
        ],
        vec![
            270.11, 282.73, 295.19, 269.98, 281.98, 293.74, 305.31, 279.27, 290.6, 301.93, 313.33,
            287.43, 299.17, 311.15, 323.36, 298.35, 310.97, 323.69, 336.45, 311.7, 324.27, 336.65,
            348.79, 323.25, 334.93, 346.43, 357.8, 331.67, 343.02, 354.47, 6.08, 340.47, 352.54,
            4.84, 17.36, 352.58, 5.32, 18.07, 30.72, 5.78, 18.07, 30.12, 41.94, 16.09, 27.53,
            38.87, 50.2, 24.13, 35.63, 47.33, 59.25, 33.97, 46.36, 58.94, 71.64, 46.95, 59.67,
            72.28, 84.7, 59.45, 71.41, 83.14, 94.67, 68.62, 79.95, 91.28, 102.7, 76.83,
        ],
        vec![
            14.78, 298.69, 222.42, 95.43, 18.7, 301.74, 224.58, 96.76, 19.37, 301.97, 224.65,
            96.96, 19.98, 303.24, 226.73, 99.94, 23.83, 307.83, 231.86, 105.33, 29.17, 312.83,
            236.25, 108.92, 31.88, 314.66, 237.3, 109.39, 32.01, 314.74, 237.63, 110.23, 33.58,
            317.16, 240.95, 114.39, 38.41, 322.43, 246.37, 119.63, 43.2, 326.53, 249.62, 121.99,
            44.71, 327.33, 249.93, 122.07, 44.86, 327.83, 251.03, 123.96, 47.63, 331.48, 255.47,
            128.99, 52.99, 336.87, 260.57, 133.54, 56.77, 339.78, 262.59, 134.75, 57.35, 339.96,
            262.66, 135.0,
        ],
        vec![
            150.7, 249.04, 347.76, 61.72, 161.97, 263.47, 6.5, 85.7, 191.28, 296.92, 41.6, 119.41,
            221.05, 321.4, 60.8, 134.19, 232.56, 330.72, 68.82, 141.65, 240.11, 339.03, 78.68,
            154.01, 256.08, 359.72, 104.77, 185.15, 290.51, 34.64, 137.21, 212.94, 312.88, 52.01,
            150.59, 223.48, 321.6, 59.73, 158.0, 231.24, 330.41, 70.43, 171.62, 248.92, 353.16,
            98.58, 204.31, 283.91, 27.45, 129.41, 230.02, 304.24, 43.13, 141.57, 239.75, 312.48,
            50.65, 149.04, 247.83, 321.92, 62.35, 164.09, 267.37, 346.78, 92.45, 197.99, 302.46,
            20.01,
        ],
        vec![
            58.75, 326.43, 232.65, 163.92, 64.6, 321.07, 212.54, 126.46, 9.82, 253.01, 139.2,
            57.54, 313.57, 213.91, 117.58, 50.97, 318.55, 226.97, 135.62, 71.21, 338.41, 243.83,
            146.63, 73.14, 327.73, 217.24, 102.27, 12.47, 256.52, 144.46, 37.45, 322.6, 224.34,
            129.03, 35.76, 331.1, 239.67, 148.23, 56.16, 350.12, 254.63, 156.14, 53.64, 333.61,
            221.23, 105.09, 348.0, 260.62, 150.48, 45.42, 304.87, 235.22, 140.79, 48.09, 316.39,
            252.38, 160.76, 68.26, 334.17, 264.98, 165.05, 60.75, 311.4, 224.63, 107.73, 351.22,
            238.11, 157.28,
        ],
        vec![
            349.76, 350.0, 350.24, 349.5, 349.73, 349.97, 350.21, 349.46, 349.7, 349.94, 350.18,
            349.43, 349.67, 349.91, 350.15, 349.4, 349.64, 349.88, 350.12, 349.37, 349.61, 349.85,
            350.09, 349.34, 349.58, 349.82, 350.06, 349.31, 349.55, 349.79, 350.03, 349.28, 349.52,
            349.76, 350.0, 349.25, 349.49, 349.73, 349.97, 349.22, 349.46, 349.7, 349.93, 349.19,
            349.43, 349.67, 349.9, 349.16, 349.4, 349.63, 349.87, 349.13, 349.36, 349.6, 349.84,
            349.1, 349.33, 349.57, 349.81, 349.06, 349.3, 349.54, 349.78, 349.03, 349.27, 349.51,
            349.75, 349.0,
        ],
        vec![
            255.38, 265.0, 274.99, 247.16, 258.69, 271.47, 285.78, 263.19, 280.05, 296.96, 312.93,
            288.95, 301.86, 313.49, 324.17, 295.77, 305.42, 314.85, 324.23, 295.27, 305.01, 315.21,
            326.14, 299.68, 313.03, 327.95, 344.28, 322.86, 339.51, 354.92, 8.76, 342.7, 353.92,
            4.32, 14.18, 345.29, 354.69, 4.09, 13.64, 345.1, 355.55, 6.84, 19.31, 354.82, 10.34,
            27.04, 44.04, 21.86, 36.67, 49.91, 61.8, 34.24, 44.4, 54.11, 63.57, 34.52, 43.96,
            53.63, 63.7, 36.0, 47.71, 60.72, 75.29, 52.91, 69.86, 86.67, 102.42, 78.18,
        ],
        vec![
            0.06, 280.95, 202.22, 72.61, 355.41, 279.47, 205.06, 80.68, 8.82, 297.01, 224.25,
            98.48, 22.67, 305.58, 227.54, 97.35, 18.28, 298.99, 219.64, 88.9, 9.92, 291.4, 213.6,
            85.35, 9.98, 296.18, 223.78, 100.58, 28.5, 315.19, 240.31, 112.46, 34.96, 316.64,
            237.78, 107.1, 27.77, 308.45, 229.28, 98.95, 20.68, 303.25, 226.99, 100.72, 27.51,
            315.49, 243.78, 119.8, 45.89, 330.41, 253.58, 124.23, 45.67, 326.66, 247.4, 116.56,
            37.28, 318.22, 239.57, 110.09, 33.07, 317.36, 243.2, 119.04, 47.26, 335.36, 262.38,
            136.36,
        ],
        vec![
            177.81, 177.55, 177.3, 178.03, 177.77, 177.52, 177.26, 177.99, 177.73, 177.48, 177.22,
            177.95, 177.7, 177.44, 177.19, 177.91, 177.66, 177.4, 177.15, 177.88, 177.62, 177.36,
            177.11, 177.84, 177.58, 177.33, 177.07, 177.8, 177.54, 177.29, 177.03, 177.76, 177.51,
            177.25, 177.0, 177.72, 177.47, 177.21, 176.96, 177.69, 177.43, 177.17, 176.92, 177.65,
            177.39, 177.14, 176.88, 177.61, 177.35, 177.1, 176.84, 177.57, 177.32, 177.06, 176.81,
            177.53, 177.28, 177.02, 176.77, 177.5, 177.24, 176.98, 176.73, 177.46, 177.2, 176.95,
            176.69, 177.42,
        ],
        vec![
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
        ],
        vec![
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ],
        vec![
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ],
        vec![
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ],
        vec![
            2.19, 2.45, 2.7, 1.97, 2.23, 2.48, 2.74, 2.01, 2.27, 2.52, 2.78, 2.05, 2.3, 2.56, 2.81,
            2.09, 2.34, 2.6, 2.85, 2.12, 2.38, 2.64, 2.89, 2.16, 2.42, 2.67, 2.93, 2.2, 2.46, 2.71,
            2.97, 2.24, 2.49, 2.75, 3.0, 2.28, 2.53, 2.79, 3.04, 2.31, 2.57, 2.83, 3.08, 2.35,
            2.61, 2.86, 3.12, 2.39, 2.65, 2.9, 3.16, 2.43, 2.68, 2.94, 3.19, 2.47, 2.72, 2.98,
            3.23, 2.5, 2.76, 3.02, 3.27, 2.54, 2.8, 3.05, 3.31, 2.58,
        ],
        vec![
            285.57, 197.44, 109.14, 7.56, 278.81, 189.82, 100.63, 358.22, 268.8, 179.37, 90.02,
            347.75, 258.74, 169.96, 81.43, 340.05, 251.91, 163.88, 75.88, 334.76, 246.58, 158.2,
            69.6, 327.68, 238.61, 149.35, 59.97, 317.47, 228.07, 138.76, 49.63, 307.64, 218.96,
            130.51, 42.27, 301.12, 213.11, 125.1, 37.01, 295.69, 207.23, 118.53, 29.59, 287.37,
            198.06, 108.65, 19.22, 276.78, 187.53, 98.47, 9.64, 267.99, 179.62, 91.45, 3.41,
            262.34, 174.31, 86.16, 357.83, 256.21, 167.42, 78.4, 349.18, 246.75, 157.32, 67.9,
            338.57, 236.33,
        ],
        vec![
            329.97, 172.07, 14.01, 166.96, 8.43, 209.67, 50.71, 202.83, 43.64, 244.44, 85.31,
            237.57, 78.79, 280.24, 121.93, 275.08, 117.17, 319.37, 161.6, 315.02, 157.06, 358.91,
            200.53, 353.15, 194.31, 35.28, 236.12, 28.15, 228.98, 69.9, 270.99, 63.54, 265.08,
            106.86, 308.85, 102.23, 304.45, 146.67, 348.8, 142.01, 343.78, 185.31, 26.6, 178.91,
            19.83, 220.65, 61.44, 213.53, 54.51, 255.68, 97.08, 249.96, 91.82, 293.88, 136.06,
            289.53, 131.72, 333.8, 175.7, 328.61, 170.05, 11.25, 212.26, 4.36, 205.16, 45.97,
            246.87, 39.15,
        ],
        vec![
            225.3, 156.12, 86.78, 341.51, 271.71, 201.67, 131.43, 25.34, 314.87, 244.39, 173.99,
            68.04, 357.98, 288.15, 218.56, 113.5, 44.32, 335.24, 266.19, 161.39, 92.16, 22.73,
            313.07, 207.48, 137.36, 67.05, 356.62, 250.44, 179.98, 109.63, 39.44, 293.77, 224.04,
            154.54, 85.25, 340.42, 271.36, 202.3, 133.16, 28.16, 318.65, 248.9, 178.91, 73.01,
            2.65, 292.19, 221.71, 115.59, 45.29, 335.18, 265.3, 159.97, 90.55, 21.33, 312.24,
            207.49, 138.41, 69.21, 359.83, 254.53, 184.69, 114.61, 44.34, 298.24, 227.76, 157.29,
            86.91, 340.98,
        ],
        vec![
            210.57, 138.38, 66.57, 318.7, 248.42, 179.4, 111.91, 9.26, 304.32, 239.43, 173.59,
            69.56, 0.67, 290.49, 219.37, 110.92, 38.76, 326.4, 253.97, 144.96, 72.9, 1.3, 290.42,
            183.91, 115.45, 48.57, 343.1, 241.63, 176.47, 110.08, 42.12, 296.01, 225.43, 154.02,
            82.08, 333.13, 260.73, 188.33, 116.08, 7.48, 296.13, 225.61, 156.28, 51.75, 345.46,
            280.36, 215.56, 113.32, 46.33, 337.77, 267.86, 160.23, 88.59, 16.51, 304.17, 195.06,
            122.7, 50.56, 338.83, 231.08, 160.99, 92.2, 24.96, 282.53, 217.67, 152.68, 86.63,
            342.34,
        ],
        vec![
            178.87, 282.27, 25.06, 103.59, 204.42, 303.97, 42.2, 115.89, 212.29, 308.66, 45.66,
            120.38, 219.81, 320.53, 62.36, 141.69, 245.04, 348.76, 92.59, 172.84, 276.03, 18.52,
            120.04, 196.99, 296.03, 33.78, 130.54, 203.44, 299.98, 37.38, 135.99, 212.54, 313.71,
            55.91, 158.91, 239.05, 342.84, 86.62, 190.13, 269.68, 11.83, 112.91, 212.76, 287.89,
            25.21, 121.72, 218.02, 291.44, 29.28, 128.41, 228.84, 307.04, 49.58, 152.82, 256.49,
            336.91, 80.62, 183.94, 286.61, 4.98, 105.6, 204.94, 302.97, 16.51, 112.86, 209.29,
            306.45, 21.37,
        ],
        vec![
            317.42, 158.07, 358.82, 150.03, 351.36, 193.27, 35.89, 189.45, 33.21, 236.99, 80.36,
            233.29, 75.26, 276.64, 117.63, 268.64, 109.29, 309.91, 150.52, 301.39, 142.07, 342.88,
            183.96, 335.75, 177.92, 20.82, 224.35, 18.43, 222.09, 65.21, 267.61, 59.58, 260.79,
            101.67, 302.38, 93.26, 293.87, 134.49, 335.12, 126.09, 326.99, 168.22, 9.99, 162.69,
            5.85, 209.54, 53.36, 207.11, 49.95, 252.08, 93.58, 244.89, 85.68, 286.36, 126.98,
            277.84, 118.46, 319.12, 159.89, 311.14, 152.56, 354.58, 197.31, 350.97, 194.76, 38.5,
            241.77, 34.59,
        ],
        vec![
            75.54, 189.51, 303.15, 354.52, 107.24, 219.49, 331.33, 21.05, 132.44, 243.81, 355.34,
            45.32, 157.53, 270.2, 23.36, 75.13, 189.08, 303.25, 57.48, 109.78, 223.64, 337.11,
            90.13, 140.83, 252.92, 4.63, 116.09, 165.63, 277.04, 28.67, 140.62, 191.17, 304.04,
            57.37, 171.12, 223.35, 337.56, 91.77, 205.81, 257.7, 11.01, 123.83, 236.19, 286.28,
            37.89, 149.3, 260.66, 310.31, 62.04, 174.16, 286.72, 337.94, 91.45, 205.33, 319.46,
            11.87, 126.03, 239.96, 353.53, 44.83, 157.47, 269.65, 21.43, 71.11, 182.49, 293.88,
            45.44, 95.48,
        ],
        vec![
            165.43, 266.78, 7.96, 84.54, 185.26, 285.75, 26.03, 101.78, 201.83, 301.88, 42.01,
            117.89, 218.36, 319.06, 60.0, 136.77, 238.11, 339.56, 81.04, 158.08, 259.37, 0.47,
            101.33, 177.58, 277.98, 18.2, 118.3, 193.96, 294.03, 34.2, 134.53, 210.71, 311.5,
            52.53, 153.76, 230.77, 332.24, 73.7, 175.08, 251.92, 352.94, 93.71, 194.25, 270.19,
            10.35, 110.42, 210.46, 286.18, 26.41, 126.83, 227.47, 303.98, 45.09, 146.39, 247.82,
            324.92, 66.36, 167.68, 268.83, 345.37, 86.05, 186.5, 286.76, 2.49, 102.54, 202.6,
            302.74, 18.65,
        ],
        vec![
            194.57, 93.22, 352.04, 275.46, 174.74, 74.25, 333.97, 258.22, 158.17, 58.12, 317.99,
            242.11, 141.64, 40.94, 300.0, 223.23, 121.89, 20.44, 278.96, 201.92, 100.63, 359.53,
            258.67, 182.42, 82.02, 341.8, 241.7, 166.04, 65.97, 325.8, 225.47, 149.29, 48.5,
            307.47, 206.24, 129.23, 27.76, 286.3, 184.92, 108.08, 7.06, 266.29, 165.75, 89.81,
            349.65, 249.58, 149.54, 73.82, 333.59, 233.17, 132.53, 56.02, 314.91, 213.61, 112.18,
            35.08, 293.64, 192.32, 91.17, 14.63, 273.95, 173.5, 73.24, 357.51, 257.46, 157.4,
            57.26, 341.35,
        ],
        vec![
            44.02, 308.69, 212.45, 141.1, 41.32, 298.8, 193.02, 110.38, 359.27, 248.05, 138.8,
            59.06, 316.26, 216.26, 118.39, 48.39, 312.99, 218.12, 123.4, 54.78, 319.15, 222.4,
            123.97, 49.56, 305.83, 198.76, 88.75, 3.66, 253.0, 144.91, 40.12, 324.83, 225.73,
            128.51, 32.59, 323.81, 229.04, 134.25, 39.08, 329.44, 232.11, 132.86, 31.01, 312.34,
            204.03, 93.25, 341.84, 258.36, 151.52, 48.0, 307.42, 235.49, 138.83, 43.26, 308.32,
            239.95, 145.06, 49.61, 313.17, 241.53, 141.35, 38.33, 292.01, 208.93, 97.64, 346.62,
            237.83, 158.63,
        ],
        vec![
            194.57, 93.22, 352.04, 275.46, 174.74, 74.25, 333.97, 258.22, 158.17, 58.12, 317.99,
            242.11, 141.64, 40.94, 300.0, 223.23, 121.89, 20.44, 278.96, 201.92, 100.63, 359.53,
            258.67, 182.42, 82.02, 341.8, 241.7, 166.04, 65.97, 325.8, 225.47, 149.29, 48.5,
            307.47, 206.24, 129.23, 27.76, 286.3, 184.92, 108.08, 7.06, 266.29, 165.75, 89.81,
            349.65, 249.58, 149.54, 73.82, 333.59, 233.17, 132.53, 56.02, 314.91, 213.61, 112.18,
            35.08, 293.64, 192.32, 91.17, 14.63, 273.95, 173.5, 73.24, 357.51, 257.46, 157.4,
            57.26, 341.35,
        ],
        vec![
            255.32, 344.05, 72.77, 174.56, 263.28, 352.0, 80.72, 182.51, 271.23, 359.96, 88.68,
            190.47, 279.19, 7.91, 96.63, 198.42, 287.14, 15.86, 104.59, 206.37, 295.1, 23.82,
            112.54, 214.33, 303.05, 31.77, 120.5, 222.28, 311.01, 39.73, 128.45, 230.24, 318.96,
            47.68, 136.4, 238.19, 326.91, 55.64, 144.36, 246.15, 334.87, 63.59, 152.31, 254.1,
            342.82, 71.55, 160.27, 262.05, 350.78, 79.5, 168.22, 270.01, 358.73, 87.45, 176.18,
            277.96, 6.69, 95.41, 184.13, 285.92, 14.64, 103.36, 192.09, 293.87, 22.59, 111.32,
            200.04, 301.83,
        ],
        vec![
            280.24, 280.0, 279.76, 280.5, 280.27, 280.03, 279.79, 280.54, 280.3, 280.06, 279.82,
            280.57, 280.33, 280.09, 279.85, 280.6, 280.36, 280.12, 279.88, 280.63, 280.39, 280.15,
            279.91, 280.66, 280.42, 280.18, 279.94, 280.69, 280.45, 280.21, 279.97, 280.72, 280.48,
            280.24, 280.0, 280.75, 280.51, 280.27, 280.03, 280.78, 280.54, 280.3, 280.07, 280.81,
            280.57, 280.33, 280.1, 280.84, 280.6, 280.37, 280.13, 280.87, 280.64, 280.4, 280.16,
            280.9, 280.67, 280.43, 280.19, 280.94, 280.7, 280.46, 280.22, 280.97, 280.73, 280.49,
            280.25, 281.0,
        ],
        vec![
            200.47, 199.99, 199.52, 201.01, 200.53, 200.05, 199.58, 201.07, 200.59, 200.12, 199.64,
            201.13, 200.65, 200.18, 199.7, 201.19, 200.72, 200.24, 199.76, 201.26, 200.78, 200.3,
            199.82, 201.32, 200.84, 200.36, 199.88, 201.38, 200.9, 200.42, 199.95, 201.44, 200.96,
            200.48, 200.01, 201.5, 201.02, 200.55, 200.07, 201.56, 201.09, 200.61, 200.13, 201.62,
            201.15, 200.67, 200.19, 201.69, 201.21, 200.73, 200.25, 201.75, 201.27, 200.79, 200.32,
            201.81, 201.33, 200.85, 200.38, 201.87, 201.39, 200.92, 200.44, 201.93, 201.45, 200.98,
            200.5, 201.99,
        ],
        vec![
            357.81, 357.55, 357.3, 358.03, 357.77, 357.52, 357.26, 357.99, 357.73, 357.48, 357.22,
            357.95, 357.7, 357.44, 357.19, 357.91, 357.66, 357.4, 357.15, 357.88, 357.62, 357.36,
            357.11, 357.84, 357.58, 357.33, 357.07, 357.8, 357.54, 357.29, 357.03, 357.76, 357.51,
            357.25, 357.0, 357.72, 357.47, 357.21, 356.96, 357.69, 357.43, 357.17, 356.92, 357.65,
            357.39, 357.14, 356.88, 357.61, 357.35, 357.1, 356.84, 357.57, 357.32, 357.06, 356.81,
            357.53, 357.28, 357.02, 356.77, 357.5, 357.24, 356.98, 356.73, 357.46, 357.2, 356.95,
            356.69, 357.42,
        ],
        vec![
            35.93, 294.7, 193.47, 118.59, 17.36, 276.13, 174.9, 100.02, 358.79, 257.56, 156.33,
            81.45, 340.22, 238.99, 137.76, 62.88, 321.65, 220.42, 119.19, 44.32, 303.09, 201.86,
            100.63, 25.75, 284.52, 183.29, 82.06, 7.18, 265.95, 164.72, 63.49, 348.61, 247.38,
            146.15, 44.92, 330.04, 228.81, 127.58, 26.35, 311.47, 210.24, 109.01, 7.78, 292.9,
            191.67, 90.44, 349.21, 274.34, 173.11, 71.88, 330.64, 255.77, 154.54, 53.31, 312.08,
            237.2, 135.97, 34.74, 293.51, 218.63, 117.4, 16.17, 274.94, 200.06, 98.83, 357.6,
            256.37, 181.49,
        ],
        vec![
            24.29, 23.62, 23.1, 22.79, 22.71, 22.88, 23.28, 23.84, 24.53, 25.26, 25.97, 26.59,
            27.05, 27.31, 27.33, 27.11, 26.66, 26.04, 25.32, 24.61, 23.99, 23.54, 23.31, 23.33,
            23.59, 24.05, 24.67, 25.38, 26.11, 26.79, 27.35, 27.74, 27.91, 27.84, 27.53, 27.01,
            26.35, 25.63, 24.94, 24.38, 24.01, 23.87, 23.98, 24.32, 24.84, 25.5, 26.22, 26.94,
            27.58, 28.09, 28.4, 28.48, 28.31, 27.92, 27.34, 26.65, 25.93, 25.28, 24.79, 24.51,
            24.46, 24.66, 25.07, 25.65, 26.34, 27.06, 27.76, 28.35,
        ],
        vec![
            63.82, 324.38, 225.92, 165.87, 73.36, 321.72, 201.54, 116.84, 20.8, 265.2, 138.89,
            47.46, 309.6, 221.23, 121.11, 46.38, 314.46, 231.4, 139.36, 67.47, 333.09, 248.4,
            153.22, 70.04, 316.35, 216.12, 116.62, 20.31, 250.7, 132.51, 38.21, 331.22, 225.69,
            122.94, 33.55, 336.62, 241.79, 143.3, 52.91, 356.06, 258.68, 150.43, 44.62, 339.91,
            233.95, 106.91, 336.9, 249.79, 157.21, 53.84, 303.46, 228.15, 141.07, 53.99, 316.68,
            246.81, 159.88, 74.5, 335.68, 257.86, 160.17, 70.47, 319.97, 220.3, 93.29, 346.39,
            249.72, 163.79,
        ],
        vec![
            182.3, 181.93, 181.61, 182.36, 182.2, 182.1, 182.04, 182.99, 182.95, 182.9, 182.79,
            183.62, 183.38, 183.07, 182.69, 183.25, 182.78, 182.31, 181.86, 182.43, 182.08, 181.8,
            181.6, 182.44, 182.36, 182.32, 182.29, 183.23, 183.16, 183.03, 182.84, 183.56, 183.22,
            182.82, 182.37, 182.88, 182.42, 181.98, 181.59, 182.25, 182.0, 181.83, 181.71, 182.63,
            182.6, 182.57, 182.51, 183.41, 183.25, 183.03, 182.73, 183.35, 182.93, 182.47, 182.0,
            182.52, 182.1, 181.74, 181.45, 182.21, 182.07, 181.98, 181.93, 182.88, 182.84, 182.78,
            182.66, 183.47,
        ],
        vec![
            299.35, 292.74, 285.22, 315.65, 304.6, 290.8, 273.74, 292.89, 270.5, 248.0, 227.48,
            249.53, 235.45, 224.17, 215.02, 246.81, 240.14, 233.99, 227.99, 261.15, 254.25, 246.22,
            236.52, 263.89, 248.88, 230.53, 209.25, 225.95, 204.01, 184.64, 168.57, 195.07, 184.69,
            176.19, 168.99, 202.0, 195.95, 189.89, 183.44, 215.58, 206.98, 196.45, 183.32, 206.44,
            186.86, 164.8, 142.11, 160.41, 142.29, 127.5, 115.64, 145.5, 137.56, 130.72, 124.49,
            157.91, 151.74, 145.02, 137.3, 167.45, 155.99, 141.7, 124.1, 142.8, 120.24, 97.93,
            77.87, 100.46,
        ],
        vec![
            344.3, 189.05, 33.02, 188.13, 29.68, 229.71, 68.23, 217.67, 54.13, 250.55, 87.67,
            238.28, 78.17, 279.58, 122.35, 278.46, 123.15, 328.32, 173.62, 330.91, 175.4, 18.98,
            221.38, 14.57, 214.01, 51.99, 248.83, 37.4, 234.01, 71.58, 270.53, 63.24, 265.2,
            108.44, 312.67, 109.82, 315.08, 160.32, 5.21, 161.61, 4.76, 206.63, 47.01, 198.08,
            35.57, 232.14, 68.49, 217.62, 55.69, 255.23, 96.31, 251.02, 94.67, 299.21, 144.31,
            301.83, 146.98, 351.62, 195.44, 350.35, 191.66, 31.44, 229.73, 19.01, 215.4, 51.89,
            249.19, 40.03,
        ],
        vec![
            178.11, 25.1, 230.69, 27.52, 228.74, 67.36, 263.56, 51.14, 244.55, 77.93, 272.18,
            61.38, 259.76, 100.75, 304.16, 102.81, 309.69, 157.41, 5.37, 166.13, 12.65, 217.53,
            60.27, 213.7, 51.33, 246.74, 80.63, 227.12, 60.73, 255.56, 92.43, 245.02, 86.98,
            291.24, 137.3, 297.8, 145.69, 353.56, 200.78, 359.95, 204.06, 45.85, 245.05, 34.96,
            229.69, 63.24, 256.53, 43.71, 239.25, 77.06, 277.46, 73.57, 278.58, 125.19, 332.79,
            133.96, 341.65, 188.45, 33.76, 190.23, 31.03, 229.24, 65.09, 212.46, 45.8, 239.26,
            73.73, 223.29,
        ],
        vec![
            60.76, 250.83, 80.73, 259.1, 88.54, 277.75, 106.75, 284.29, 113.07, 301.84, 130.69,
            308.36, 137.55, 326.97, 156.63, 335.19, 165.25, 355.42, 185.62, 4.45, 194.46, 24.28,
            213.88, 31.91, 221.03, 49.97, 238.79, 56.24, 245.03, 73.92, 262.98, 80.94, 270.46,
            100.21, 290.17, 108.96, 299.15, 129.34, 319.44, 138.07, 327.81, 157.3, 346.56, 164.29,
            353.18, 181.97, 10.73, 188.24, 17.19, 206.33, 35.69, 213.99, 43.82, 233.85, 64.0,
            242.88, 73.04, 263.09, 92.96, 271.29, 100.69, 289.87, 118.84, 296.37, 125.14, 313.92,
            142.78, 320.48,
        ],
        vec![
            240.97, 96.3, 311.11, 79.06, 292.5, 145.24, 357.36, 122.83, 334.27, 185.7, 37.34,
            163.21, 15.89, 229.26, 83.35, 211.9, 67.19, 282.81, 138.52, 267.86, 123.01, 337.58,
            191.46, 318.41, 170.9, 22.83, 234.39, 359.58, 211.07, 62.86, 275.15, 41.88, 255.53,
            109.9, 324.88, 94.12, 309.8, 165.47, 20.89, 149.63, 3.94, 217.55, 70.44, 196.48, 48.24,
            259.72, 111.12, 236.49, 88.46, 300.98, 154.19, 281.92, 136.54, 351.72, 207.29, 336.79,
            192.39, 47.65, 262.36, 30.2, 243.52, 96.15, 308.19, 73.61, 285.03, 136.48, 348.18,
            114.13,
        ],
        vec![
            330.86, 173.56, 15.92, 169.08, 10.52, 211.49, 52.06, 203.56, 43.67, 243.77, 84.01,
            235.78, 76.72, 278.11, 119.99, 273.55, 116.22, 319.12, 162.07, 316.15, 158.73, 0.93,
            202.67, 355.16, 195.97, 36.4, 236.59, 27.91, 228.05, 68.39, 269.07, 61.41, 263.0,
            105.05, 307.52, 101.54, 304.48, 147.41, 350.17, 143.85, 345.87, 187.43, 28.5, 180.39,
            20.71, 220.84, 60.93, 212.36, 52.82, 253.66, 94.94, 247.95, 90.18, 292.78, 135.64,
            289.83, 132.72, 335.37, 177.66, 330.75, 172.11, 13.01, 213.52, 4.99, 205.08, 45.2,
            245.48, 37.31,
        ],
        vec![
            345.64, 112.25, 238.34, 264.51, 29.22, 153.24, 276.64, 300.32, 63.04, 185.74, 308.67,
            332.75, 96.7, 221.35, 346.72, 13.48, 140.05, 266.95, 33.93, 61.48, 187.91, 313.76,
            78.92, 104.08, 227.85, 351.06, 113.89, 137.3, 260.06, 23.13, 146.7, 171.64, 296.57,
            62.21, 188.48, 215.93, 342.88, 109.84, 236.53, 263.48, 29.08, 153.96, 278.12, 302.38,
            65.42, 188.17, 310.85, 334.43, 97.68, 221.48, 345.97, 11.91, 137.8, 264.27, 31.11,
            58.82, 185.7, 312.24, 78.23, 104.28, 228.88, 352.79, 116.11, 139.74, 262.43, 25.16,
            148.14, 172.31,
        ],
        vec![
            13.44, 15.49, 17.1, 19.05, 19.16, 18.22, 16.17, 14.11, 10.46, 6.78, 3.66, 2.49, 1.46,
            1.47, 2.36, 4.91, 6.93, 9.21, 11.55, 14.76, 16.66, 18.05, 18.71, 19.41, 18.04, 15.58,
            12.24, 9.48, 5.96, 3.18, 1.46, 1.83, 2.21, 3.38, 5.15, 8.28, 10.6, 12.92, 15.04, 17.76,
            18.89, 19.2, 18.51, 17.7, 14.86, 11.3, 7.56, 5.26, 2.87, 1.58, 1.37, 3.07, 4.49, 6.43,
            8.66, 12.0, 14.26, 16.25, 17.78, 19.6, 19.55, 18.43, 16.21, 14.02, 10.32, 6.69, 3.71,
            2.72,
        ],
        vec![
            165.43, 266.78, 7.96, 84.54, 185.26, 285.75, 26.03, 101.78, 201.83, 301.88, 42.01,
            117.89, 218.36, 319.06, 60.0, 136.77, 238.11, 339.56, 81.04, 158.08, 259.37, 0.47,
            101.33, 177.58, 277.98, 18.2, 118.3, 193.96, 294.03, 34.2, 134.53, 210.71, 311.5,
            52.53, 153.76, 230.77, 332.24, 73.7, 175.08, 251.92, 352.94, 93.71, 194.25, 270.19,
            10.35, 110.42, 210.46, 286.18, 26.41, 126.83, 227.47, 303.98, 45.09, 146.39, 247.82,
            324.92, 66.36, 167.68, 268.83, 345.37, 86.05, 186.5, 286.76, 2.49, 102.54, 202.6,
            302.74, 18.65,
        ],
        vec![
            149.73, 95.83, 40.98, 272.67, 214.93, 155.46, 94.26, 319.45, 255.96, 192.43, 129.68,
            356.17, 296.53, 238.64, 182.35, 55.24, 1.26, 307.88, 254.66, 128.99, 74.77, 19.45,
            322.71, 192.15, 131.99, 70.19, 7.13, 231.35, 168.03, 105.77, 45.06, 273.95, 216.7,
            160.96, 106.44, 340.59, 287.31, 234.03, 180.29, 53.53, 357.7, 300.34, 241.26, 108.27,
            45.92, 342.56, 278.95, 143.8, 82.1, 22.06, 323.78, 194.99, 139.76, 85.6, 32.13, 266.75,
            213.34, 159.31, 104.27, 335.72, 277.71, 217.95, 156.49, 21.5, 317.94, 254.49, 191.93,
            58.68,
        ],
        vec![
            46.4, 3.08, 319.07, 163.6, 117.76, 70.98, 23.39, 224.61, 176.1, 127.58, 79.35, 281.1,
            234.24, 188.31, 143.35, 348.68, 305.3, 262.37, 219.55, 65.93, 22.37, 338.05, 292.8,
            135.99, 88.88, 41.03, 352.68, 193.54, 145.1, 97.06, 49.69, 252.59, 207.03, 162.42,
            118.64, 324.89, 282.04, 239.17, 195.97, 41.55, 356.88, 311.26, 264.68, 106.67, 58.6,
            10.14, 321.59, 162.67, 114.87, 67.81, 21.67, 225.89, 181.63, 138.11, 95.11, 301.7,
            258.75, 215.33, 171.2, 15.57, 329.58, 282.66, 234.95, 76.1, 27.57, 339.07, 290.92,
            132.79,
        ],
        vec![
            136.29, 80.34, 23.88, 253.62, 195.78, 137.24, 78.09, 305.34, 245.5, 185.65, 126.02,
            353.68, 295.07, 237.17, 179.99, 50.32, 354.33, 298.67, 243.11, 114.23, 58.1, 1.4,
            304.0, 172.74, 113.95, 54.61, 354.89, 221.87, 162.08, 102.59, 43.6, 272.12, 214.49,
            157.58, 101.29, 332.31, 276.71, 221.11, 165.25, 35.77, 338.81, 281.14, 222.75, 90.58,
            31.06, 331.26, 271.39, 138.54, 79.23, 20.48, 322.42, 191.93, 135.27, 79.17, 23.46,
            254.75, 199.08, 143.05, 86.5, 316.12, 258.16, 199.51, 140.28, 7.48, 307.62, 247.79,
            188.22, 55.96,
        ],
        vec![
            136.29, 80.34, 23.88, 253.62, 195.78, 137.24, 78.09, 305.34, 245.5, 185.65, 126.02,
            353.68, 295.07, 237.17, 179.99, 50.32, 354.33, 298.67, 243.11, 114.23, 58.1, 1.4,
            304.0, 172.74, 113.95, 54.61, 354.89, 221.87, 162.08, 102.59, 43.6, 272.12, 214.49,
            157.58, 101.29, 332.31, 276.71, 221.11, 165.25, 35.77, 338.81, 281.14, 222.75, 90.58,
            31.06, 331.26, 271.39, 138.54, 79.23, 20.48, 322.42, 191.93, 135.27, 79.17, 23.46,
            254.75, 199.08, 143.05, 86.5, 316.12, 258.16, 199.51, 140.28, 7.48, 307.62, 247.79,
            188.22, 55.96,
        ],
        vec![
            136.29, 80.34, 23.88, 253.62, 195.78, 137.24, 78.09, 305.34, 245.5, 185.65, 126.02,
            353.68, 295.07, 237.17, 179.99, 50.32, 354.33, 298.67, 243.11, 114.23, 58.1, 1.4,
            304.0, 172.74, 113.95, 54.61, 354.89, 221.87, 162.08, 102.59, 43.6, 272.12, 214.49,
            157.58, 101.29, 332.31, 276.71, 221.11, 165.25, 35.77, 338.81, 281.14, 222.75, 90.58,
            31.06, 331.26, 271.39, 138.54, 79.23, 20.48, 322.42, 191.93, 135.27, 79.17, 23.46,
            254.75, 199.08, 143.05, 86.5, 316.12, 258.16, 199.51, 140.28, 7.48, 307.62, 247.79,
            188.22, 55.96,
        ],
        vec![
            59.69, 169.94, 280.68, 329.33, 81.81, 195.56, 310.74, 4.46, 121.86, 239.3, 355.95,
            48.45, 162.32, 274.91, 26.46, 74.44, 184.73, 294.74, 44.67, 91.92, 202.34, 313.33,
            65.16, 115.28, 229.57, 345.31, 102.26, 156.98, 274.19, 30.36, 145.11, 195.65, 307.8,
            59.03, 169.6, 216.93, 326.89, 76.86, 187.03, 234.82, 346.1, 98.33, 211.77, 263.81,
            20.07, 137.33, 254.85, 308.92, 64.56, 178.75, 291.61, 340.55, 91.49, 201.88, 311.93,
            359.05, 109.07, 219.39, 330.22, 19.02, 131.69, 245.66, 1.08, 54.98, 172.45, 289.81,
            46.27, 98.54,
        ],
        vec![
            270.01, 178.29, 87.09, 342.64, 253.36, 165.58, 79.57, 341.27, 258.21, 175.2, 91.1,
            351.21, 263.58, 174.43, 84.11, 338.92, 247.25, 155.28, 63.23, 317.27, 225.72, 134.8,
            44.79, 301.99, 214.87, 129.57, 45.89, 308.96, 225.64, 140.9, 54.35, 312.04, 222.4,
            131.73, 40.34, 294.47, 202.45, 110.43, 18.64, 273.24, 182.63, 93.07, 4.92, 264.45,
            179.83, 96.58, 13.68, 275.86, 190.43, 103.18, 14.34, 270.21, 179.23, 87.65, 355.73,
            249.63, 157.67, 66.02, 334.93, 230.63, 141.57, 54.06, 328.35, 230.3, 147.33, 64.22,
            339.86, 239.68,
        ],
        vec![
            74.59, 267.08, 99.02, 279.79, 109.74, 298.2, 124.92, 299.64, 123.59, 307.48, 132.39,
            308.62, 136.93, 326.75, 157.76, 339.31, 171.76, 4.52, 197.37, 19.74, 212.05, 43.7,
            234.39, 53.47, 241.28, 67.33, 251.85, 65.29, 249.47, 74.99, 262.24, 80.83, 271.16,
            102.54, 294.67, 116.94, 309.76, 142.58, 335.16, 156.92, 348.23, 178.47, 7.29, 184.09,
            9.49, 193.61, 17.4, 191.67, 17.84, 205.77, 35.28, 215.72, 47.43, 239.77, 72.48, 255.01,
            87.76, 280.17, 112.0, 292.61, 122.34, 310.53, 136.97, 311.45, 135.31, 319.3, 144.45,
            320.97,
        ],
        vec![
            345.53, 86.06, 187.73, 264.88, 7.57, 109.7, 210.69, 284.99, 23.82, 122.79, 222.79,
            298.75, 41.06, 143.72, 245.99, 321.92, 62.11, 161.68, 261.57, 337.15, 79.24, 182.02,
            284.75, 1.36, 102.05, 201.45, 300.24, 14.06, 114.4, 215.98, 318.36, 35.47, 137.36,
            238.2, 338.03, 52.18, 152.34, 253.7, 356.16, 73.76, 176.47, 278.23, 18.63, 92.47,
            191.31, 290.81, 31.5, 107.94, 210.32, 312.57, 54.04, 129.05, 228.59, 328.14, 68.6,
            144.99, 247.73, 350.81, 93.44, 169.57, 269.69, 8.79, 107.8, 182.28, 283.34, 25.33,
            127.67, 204.26,
        ],
        vec![
            162.88, 263.72, 4.47, 81.68, 182.16, 282.49, 22.72, 99.46, 199.56, 299.65, 39.78,
            116.6, 216.93, 317.39, 57.99, 135.32, 236.16, 337.07, 77.99, 155.48, 256.29, 356.99,
            97.55, 174.57, 274.86, 15.05, 115.17, 191.86, 291.96, 32.12, 132.38, 209.36, 309.87,
            50.53, 151.3, 228.78, 329.7, 70.61, 171.48, 248.85, 349.5, 90.0, 190.37, 267.22, 7.37,
            107.47, 207.56, 284.29, 24.48, 124.78, 225.21, 302.38, 43.09, 143.9, 244.8, 322.33,
            63.23, 164.06, 264.78, 341.98, 82.43, 182.75, 282.95, 359.69, 99.78, 199.88, 300.02,
            16.85,
        ],
        vec![
            104.78, 199.52, 293.18, 40.19, 129.85, 216.55, 299.77, 34.67, 112.33, 189.89, 269.48,
            7.42, 93.81, 183.22, 275.02, 23.58, 118.25, 213.55, 309.02, 59.23, 153.61, 246.69,
            337.85, 81.47, 166.86, 248.73, 327.54, 59.9, 138.03, 218.83, 303.1, 45.77, 136.19,
            228.72, 322.76, 72.77, 168.19, 263.59, 358.52, 107.51, 199.91, 290.16, 17.57, 116.64,
            197.21, 275.22, 352.57, 86.59, 168.71, 254.33, 343.12, 89.47, 182.65, 277.11, 12.32,
            122.83, 218.1, 312.7, 46.13, 152.82, 242.04, 328.2, 50.86, 145.29, 222.78, 300.53,
            20.61, 119.12,
        ],
        vec![
            105.07, 199.55, 292.82, 39.94, 130.17, 216.98, 299.45, 34.15, 112.75, 190.4, 269.06,
            6.97, 94.04, 183.63, 275.0, 23.27, 118.14, 213.79, 309.26, 59.1, 153.25, 246.61,
            338.23, 81.7, 166.41, 248.39, 328.13, 60.28, 137.43, 218.49, 303.5, 46.1, 136.0,
            228.42, 322.81, 73.09, 168.32, 263.34, 358.23, 107.6, 200.28, 290.17, 17.07, 116.5,
            197.88, 275.41, 351.87, 86.43, 169.23, 254.51, 342.77, 89.25, 182.87, 277.42, 12.3,
            122.52, 217.94, 312.93, 46.41, 152.64, 241.58, 328.27, 51.51, 145.28, 222.07, 300.59,
            21.18, 119.08,
        ],
        vec![
            314.07, 310.48, 305.42, 338.47, 327.88, 313.07, 293.27, 308.97, 281.05, 252.97, 227.88,
            248.01, 232.76, 221.82, 214.22, 249.39, 245.69, 242.83, 240.2, 277.58, 273.5, 267.65,
            259.17, 287.46, 270.78, 249.01, 222.77, 234.76, 207.52, 184.19, 165.9, 192.83, 183.3,
            176.71, 172.17, 209.29, 206.59, 203.87, 200.52, 236.26, 229.5, 219.73, 205.95, 227.71,
            204.05, 176.63, 148.26, 162.68, 141.26, 124.92, 113.09, 145.23, 139.52, 135.54, 132.56,
            170.34, 167.45, 163.67, 158.3, 190.9, 179.69, 164.11, 143.48, 158.51, 130.33, 102.54,
            78.15, 99.11,
        ],
        vec![
            315.54, 309.06, 302.9, 339.93, 331.81, 312.9, 287.36, 304.59, 285.81, 260.07, 228.83,
            243.36, 229.95, 224.03, 216.17, 248.24, 244.52, 244.39, 241.35, 275.69, 271.54, 269.54,
            261.75, 285.81, 266.12, 248.94, 229.03, 239.41, 205.66, 178.67, 164.61, 195.79, 184.38,
            174.89, 171.58, 211.39, 207.36, 201.76, 199.28, 238.25, 230.69, 217.21, 203.44, 231.16,
            209.51, 177.23, 143.32, 157.88, 142.74, 128.31, 112.9, 142.74, 139.64, 137.99, 132.9,
            168.25, 167.0, 165.54, 158.26, 188.04, 179.24, 169.05, 146.89, 155.11, 123.34, 100.62,
            82.95, 102.35,
        ],
        vec![
            107.15, 253.9, 39.8, 62.7, 206.3, 348.73, 130.14, 148.9, 289.17, 69.42, 210.04, 229.46,
            11.79, 155.28, 299.98, 323.87, 110.56, 257.79, 45.18, 70.38, 216.84, 2.33, 146.67,
            167.9, 309.92, 91.01, 231.48, 249.78, 30.13, 170.98, 312.67, 333.53, 117.49, 262.63,
            48.81, 73.85, 221.19, 8.51, 155.42, 179.62, 324.69, 108.56, 251.25, 270.96, 51.77,
            192.1, 332.32, 350.91, 132.05, 274.14, 57.36, 79.88, 225.45, 11.96, 159.1, 184.58,
            331.79, 118.42, 264.16, 286.86, 70.27, 212.52, 353.8, 12.47, 152.71, 292.99, 73.7,
            93.27,
        ],
        vec![
            272.58, 160.68, 47.76, 147.24, 31.56, 274.48, 156.17, 250.68, 131.01, 11.31, 252.04,
            347.35, 230.15, 114.34, 359.97, 100.65, 348.67, 237.35, 126.21, 228.46, 116.2, 2.8,
            248.01, 345.48, 227.9, 109.21, 349.77, 83.73, 324.15, 205.18, 87.21, 184.24, 68.99,
            315.16, 202.57, 304.62, 193.43, 82.22, 330.5, 71.55, 317.62, 202.28, 85.5, 181.16,
            62.13, 302.52, 182.78, 277.09, 158.47, 40.97, 284.83, 23.85, 270.54, 158.35, 46.92,
            149.5, 38.15, 286.11, 172.99, 272.24, 156.33, 39.03, 280.56, 14.96, 255.25, 135.59,
            16.44, 111.92,
        ],
        vec![
            12.68, 118.32, 222.73, 302.98, 43.48, 141.61, 237.53, 309.36, 42.72, 136.05, 230.17,
            303.49, 41.41, 141.69, 244.17, 326.03, 71.57, 177.86, 284.34, 8.06, 113.28, 217.07,
            318.94, 36.11, 133.35, 228.54, 322.34, 33.16, 126.7, 221.37, 317.89, 34.31, 135.48,
            238.71, 343.54, 67.03, 173.45, 279.85, 25.7, 108.02, 211.12, 312.14, 50.8, 124.77,
            219.33, 312.82, 46.07, 117.53, 212.84, 310.23, 49.99, 129.59, 233.5, 338.8, 84.97,
            169.04, 275.29, 20.77, 124.93, 204.86, 304.98, 42.73, 138.33, 209.96, 303.26, 36.66,
            130.99, 204.63,
        ],
        vec![
            12.68, 118.32, 222.73, 302.98, 43.48, 141.61, 237.53, 309.36, 42.72, 136.05, 230.17,
            303.49, 41.41, 141.69, 244.17, 326.03, 71.57, 177.86, 284.34, 8.06, 113.28, 217.07,
            318.94, 36.11, 133.35, 228.54, 322.34, 33.16, 126.7, 221.37, 317.89, 34.31, 135.48,
            238.71, 343.54, 67.03, 173.45, 279.85, 25.7, 108.02, 211.12, 312.14, 50.8, 124.77,
            219.33, 312.82, 46.07, 117.53, 212.84, 310.23, 49.99, 129.59, 233.5, 338.8, 84.97,
            169.04, 275.29, 20.77, 124.93, 204.86, 304.98, 42.73, 138.33, 209.96, 303.26, 36.66,
            130.99, 204.63,
        ],
        vec![
            75.54, 189.51, 303.15, 354.52, 107.24, 219.49, 331.33, 21.05, 132.44, 243.81, 355.34,
            45.32, 157.53, 270.2, 23.36, 75.13, 189.08, 303.25, 57.48, 109.78, 223.64, 337.11,
            90.13, 140.83, 252.92, 4.63, 116.09, 165.63, 277.04, 28.67, 140.62, 191.17, 304.04,
            57.37, 171.12, 223.35, 337.56, 91.77, 205.81, 257.7, 11.01, 123.83, 236.19, 286.28,
            37.89, 149.3, 260.66, 310.31, 62.04, 174.16, 286.72, 337.94, 91.45, 205.33, 319.46,
            11.87, 126.03, 239.96, 353.53, 44.83, 157.47, 269.65, 21.43, 71.11, 182.49, 293.88,
            45.44, 95.48,
        ],
        vec![
            74.67, 188.06, 301.26, 352.41, 105.14, 217.64, 329.95, 20.3, 132.4, 244.5, 356.66,
            47.13, 159.62, 272.33, 25.28, 76.63, 190.01, 303.5, 57.03, 108.67, 221.99, 335.11,
            87.99, 138.8, 251.23, 3.48, 115.61, 165.88, 277.99, 30.2, 142.57, 193.31, 306.11,
            59.15, 172.42, 224.02, 337.54, 91.05, 204.47, 255.89, 8.92, 121.71, 234.26, 284.78,
            36.98, 149.1, 261.19, 311.5, 63.77, 176.2, 288.86, 339.93, 93.06, 206.4, 319.87, 11.57,
            125.06, 238.42, 351.59, 42.7, 155.39, 267.86, 20.15, 70.48, 182.57, 294.68, 46.86,
            97.35,
        ],
        vec![
            316.14, 155.82, 355.72, 146.26, 347.23, 189.22, 32.53, 187.48, 33.12, 238.8, 83.61,
            237.31, 79.41, 280.46, 120.8, 270.97, 110.67, 310.27, 149.85, 299.73, 139.48, 339.5,
            180.02, 331.59, 174.06, 17.92, 223.07, 19.1, 224.54, 68.84, 271.74, 63.65, 264.38,
            104.53, 304.35, 94.25, 293.84, 133.43, 333.09, 123.17, 323.35, 164.14, 5.87, 159.12,
            3.52, 209.01, 54.77, 210.09, 53.86, 256.24, 97.5, 248.22, 88.22, 287.96, 127.57, 277.4,
            117.01, 316.72, 156.66, 307.3, 148.41, 350.59, 194.13, 349.28, 194.99, 40.59, 245.2,
            38.66,
        ],
        vec![
            179.27, 283.03, 26.25, 105.24, 206.46, 306.2, 44.2, 117.13, 212.35, 307.52, 43.71,
            118.16, 217.74, 318.84, 61.13, 140.89, 244.61, 348.66, 92.78, 173.37, 276.95, 19.88,
            121.85, 199.14, 298.23, 35.55, 131.35, 203.01, 298.47, 35.26, 133.79, 210.6, 312.2,
            54.85, 158.26, 238.75, 342.85, 86.94, 190.8, 270.77, 13.37, 114.88, 214.98, 289.99,
            26.67, 122.06, 217.13, 289.62, 27.07, 126.27, 227.06, 305.71, 48.69, 152.31, 256.31,
            337.04, 81.07, 184.76, 287.87, 6.69, 107.7, 207.17, 304.88, 17.58, 112.71, 207.98,
            304.41, 19.14,
        ],
        vec![
            171.42, 265.46, 1.79, 80.98, 186.01, 287.69, 27.77, 107.39, 213.26, 316.77, 57.15,
            135.39, 240.65, 344.69, 83.29, 156.16, 254.93, 354.71, 89.48, 158.18, 254.44, 357.41,
            101.04, 177.85, 278.08, 22.21, 127.95, 206.93, 307.25, 50.09, 155.94, 235.69, 334.38,
            72.87, 174.4, 250.76, 343.89, 75.17, 171.85, 251.12, 352.61, 91.44, 192.16, 273.86,
            18.95, 120.31, 220.96, 301.6, 47.39, 149.54, 248.64, 326.02, 69.46, 168.81, 261.41,
            329.81, 67.36, 168.75, 267.58, 341.9, 83.35, 188.98, 293.02, 10.24, 111.57, 216.61,
            321.8, 39.66,
        ],
        vec![
            335.2, 76.78, 178.2, 254.03, 354.99, 95.72, 196.24, 271.25, 11.54, 111.83, 212.19,
            287.33, 28.03, 128.97, 230.15, 306.18, 47.75, 149.44, 251.15, 327.45, 68.98, 170.32,
            271.42, 346.92, 87.56, 188.02, 288.35, 3.27, 103.57, 203.98, 304.56, 19.99, 121.02,
            222.28, 323.76, 40.02, 141.73, 243.43, 345.05, 61.14, 162.39, 263.41, 4.18, 79.38,
            179.78, 280.09, 20.37, 95.34, 195.81, 296.46, 37.34, 113.1, 214.45, 315.99, 57.66,
            134.01, 235.69, 337.26, 78.64, 154.44, 255.36, 356.05, 96.54, 171.53, 271.81, 12.11,
            112.49, 187.66,
        ],
        vec![
            12.68, 118.32, 222.73, 302.98, 43.48, 141.61, 237.53, 309.36, 42.72, 136.05, 230.17,
            303.49, 41.41, 141.69, 244.17, 326.03, 71.57, 177.86, 284.34, 8.06, 113.28, 217.07,
            318.94, 36.11, 133.35, 228.54, 322.34, 33.16, 126.7, 221.37, 317.89, 34.31, 135.48,
            238.71, 343.54, 67.03, 173.45, 279.85, 25.7, 108.02, 211.12, 312.14, 50.8, 124.77,
            219.33, 312.82, 46.07, 117.53, 212.84, 310.23, 49.99, 129.59, 233.5, 338.8, 84.97,
            169.04, 275.29, 20.77, 124.93, 204.86, 304.98, 42.73, 138.33, 209.96, 303.26, 36.66,
            130.99, 204.63,
        ],
        vec![
            300.13, 110.66, 281.18, 103.03, 273.55, 84.07, 254.6, 76.44, 246.97, 57.49, 228.01,
            49.86, 220.38, 30.91, 201.43, 23.27, 193.8, 4.32, 174.85, 356.69, 167.21, 337.74,
            148.26, 330.1, 140.63, 311.15, 121.68, 303.52, 114.04, 284.57, 95.09, 276.93, 87.46,
            257.98, 68.51, 250.35, 60.87, 231.4, 41.92, 223.76, 34.29, 204.81, 15.34, 197.18, 7.7,
            178.23, 348.75, 170.59, 341.12, 151.64, 322.17, 144.01, 314.54, 125.06, 295.58, 117.43,
            287.95, 98.48, 269.0, 90.84, 261.37, 71.89, 242.42, 64.26, 234.78, 45.31, 215.83,
            37.67,
        ],
        vec![
            255.32, 344.05, 72.77, 174.56, 263.28, 352.0, 80.72, 182.51, 271.23, 359.96, 88.68,
            190.47, 279.19, 7.91, 96.63, 198.42, 287.14, 15.86, 104.59, 206.37, 295.1, 23.82,
            112.54, 214.33, 303.05, 31.77, 120.5, 222.28, 311.01, 39.73, 128.45, 230.24, 318.96,
            47.68, 136.4, 238.19, 326.91, 55.64, 144.36, 246.15, 334.87, 63.59, 152.31, 254.1,
            342.82, 71.55, 160.27, 262.05, 350.78, 79.5, 168.22, 270.01, 358.73, 87.45, 176.18,
            277.96, 6.69, 95.41, 184.13, 285.92, 14.64, 103.36, 192.09, 293.87, 22.59, 111.32,
            200.04, 301.83,
        ],
        vec![
            75.54, 189.51, 303.15, 354.52, 107.24, 219.49, 331.33, 21.05, 132.44, 243.81, 355.34,
            45.32, 157.53, 270.2, 23.36, 75.13, 189.08, 303.25, 57.48, 109.78, 223.64, 337.11,
            90.13, 140.83, 252.92, 4.63, 116.09, 165.63, 277.04, 28.67, 140.62, 191.17, 304.04,
            57.37, 171.12, 223.35, 337.56, 91.77, 205.81, 257.7, 11.01, 123.83, 236.19, 286.28,
            37.89, 149.3, 260.66, 310.31, 62.04, 174.16, 286.72, 337.94, 91.45, 205.33, 319.46,
            11.87, 126.03, 239.96, 353.53, 44.83, 157.47, 269.65, 21.43, 71.11, 182.49, 293.88,
            45.44, 95.48,
        ],
        vec![
            325.87, 131.08, 325.45, 133.44, 346.42, 176.83, 10.17, 171.4, 27.6, 238.77, 75.37,
            218.2, 69.52, 287.75, 129.57, 244.66, 91.95, 313.5, 159.4, 267.06, 112.54, 332.49,
            180.27, 310.41, 149.93, 5.46, 220.49, 15.25, 209.53, 51.42, 266.43, 71.93, 263.81,
            79.37, 292.59, 102.56, 297.15, 98.82, 311.99, 121.17, 320.75, 136.34, 343.2, 149.65,
            1.29, 200.13, 36.68, 194.74, 51.37, 263.75, 88.08, 225.61, 82.3, 300.71, 120.55,
            243.84, 101.69, 320.28, 148.06, 275.05, 127.99, 345.0, 190.83, 333.5, 175.59, 28.99,
            245.35, 41.3,
        ],
        vec![
            119.4, 33.69, 307.43, 208.26, 120.01, 30.27, 298.8, 193.57, 99.32, 5.01, 271.72,
            168.01, 78.12, 349.75, 262.56, 164.16, 78.41, 352.98, 267.63, 170.05, 84.16, 357.61,
            270.11, 169.24, 78.85, 346.71, 253.03, 146.53, 52.51, 319.82, 228.88, 127.53, 39.65,
            312.84, 226.77, 129.1, 43.72, 318.34, 232.72, 134.53, 47.65, 319.69, 230.32, 127.17,
            34.37, 300.29, 205.89, 100.21, 8.19, 277.92, 189.23, 89.72, 3.23, 277.37, 191.89,
            94.47, 9.02, 283.24, 196.87, 97.53, 9.06, 279.06, 187.3, 81.84, 347.5, 253.29, 160.24,
            56.82,
        ],
        vec![
            140.47, 239.05, 338.0, 51.22, 151.71, 253.45, 356.72, 75.16, 180.99, 286.86, 31.79,
            108.85, 210.72, 311.31, 50.95, 123.6, 222.2, 320.6, 58.94, 131.02, 229.72, 328.88,
            68.77, 143.35, 245.66, 349.54, 94.83, 174.46, 280.06, 24.43, 127.23, 202.22, 302.4,
            41.76, 140.58, 212.73, 311.09, 49.45, 147.97, 220.46, 319.87, 60.12, 161.55, 238.11,
            342.59, 88.25, 194.21, 273.07, 16.84, 119.05, 219.9, 293.37, 32.49, 131.17, 229.59,
            301.58, 39.99, 138.61, 237.64, 310.99, 51.66, 153.63, 257.16, 335.82, 81.72, 187.5,
            292.21, 9.01,
        ],
        vec![
            119.51, 314.73, 149.75, 280.95, 115.48, 309.78, 143.87, 274.25, 108.13, 302.01, 135.96,
            266.46, 100.74, 295.25, 130.01, 261.43, 96.63, 291.95, 127.31, 259.02, 94.17, 289.1,
            123.78, 254.64, 88.86, 282.89, 116.81, 247.11, 81.0, 274.99, 109.14, 239.93, 74.53,
            269.39, 104.47, 236.15, 71.5, 266.84, 102.09, 233.58, 68.42, 263.0, 97.35, 227.91,
            61.89, 255.79, 89.66, 220.0, 54.05, 248.28, 82.73, 213.86, 48.8, 243.96, 79.26, 211.05,
            46.36, 241.55, 76.53, 207.7, 42.19, 236.45, 70.52, 200.88, 34.76, 228.64, 62.6, 193.14,
        ],
        vec![
            210.71, 209.99, 209.27, 211.51, 210.8, 210.08, 209.37, 211.61, 210.89, 210.17, 209.46,
            211.7, 210.98, 210.27, 209.55, 211.79, 211.07, 210.36, 209.64, 211.88, 211.17, 210.45,
            209.73, 211.98, 211.26, 210.54, 209.83, 212.07, 211.35, 210.64, 209.92, 212.16, 211.44,
            210.73, 210.01, 212.25, 211.54, 210.82, 210.1, 212.34, 211.63, 210.91, 210.2, 212.44,
            211.72, 211.0, 210.29, 212.53, 211.81, 211.1, 210.38, 212.62, 211.91, 211.19, 210.47,
            212.71, 212.0, 211.28, 210.56, 212.81, 212.09, 211.37, 210.66, 212.9, 212.18, 211.47,
            210.75, 212.99,
        ],
        vec![
            217.49, 221.53, 224.53, 228.95, 228.49, 225.9, 221.29, 218.11, 211.18, 204.22, 197.98,
            196.16, 193.37, 192.72, 194.02, 199.85, 203.82, 208.42, 213.19, 220.61, 224.3, 226.75,
            227.51, 229.19, 225.78, 220.52, 213.98, 209.9, 203.13, 197.38, 193.33, 194.33, 194.47,
            196.43, 199.78, 207.01, 211.73, 216.43, 220.65, 226.88, 228.73, 228.73, 226.62, 225.39,
            219.55, 212.74, 205.7, 202.19, 197.04, 193.77, 192.64, 196.49, 199.04, 202.8, 207.31,
            215.03, 219.6, 223.51, 226.29, 230.42, 229.62, 226.69, 221.79, 218.43, 211.45, 204.55,
            198.5, 196.98,
        ],
        vec![
            351.95, 352.45, 352.94, 351.47, 351.96, 352.46, 352.95, 351.47, 351.97, 352.46, 352.96,
            351.48, 351.98, 352.47, 352.97, 351.49, 351.98, 352.48, 352.97, 351.5, 351.99, 352.48,
            352.98, 351.5, 352.0, 352.49, 352.99, 351.51, 352.0, 352.5, 352.99, 351.52, 352.01,
            352.51, 353.0, 351.52, 352.02, 352.51, 353.01, 351.53, 352.03, 352.52, 353.02, 351.54,
            352.03, 352.53, 353.02, 351.55, 352.04, 352.54, 353.03, 351.55, 352.05, 352.54, 353.04,
            351.56, 352.06, 352.55, 353.04, 351.57, 352.06, 352.56, 353.05, 351.58, 352.07, 352.56,
            353.06, 351.58,
        ],
        vec![
            348.75, 346.96, 345.6, 342.92, 343.07, 344.26, 346.57, 347.9, 351.81, 355.74, 359.12,
            359.55, 0.85, 1.09, 0.45, 357.17, 355.41, 353.39, 351.3, 347.36, 345.72, 344.59,
            344.19, 342.75, 344.37, 347.09, 350.69, 352.71, 356.5, 359.53, 1.51, 0.41, 0.29,
            359.37, 357.86, 354.0, 351.93, 349.87, 348.0, 344.55, 343.68, 343.62, 344.57, 344.65,
            347.75, 351.57, 355.56, 357.13, 359.78, 1.32, 1.79, 359.36, 358.19, 356.51, 354.53,
            350.47, 348.46, 346.72, 345.45, 342.9, 343.21, 344.58, 347.06, 348.52, 352.48, 356.36,
            359.6, 359.86,
        ],
        vec![
            8.05, 7.55, 7.06, 8.53, 8.04, 7.54, 7.05, 8.53, 8.03, 7.54, 7.04, 8.52, 8.02, 7.53,
            7.03, 8.51, 8.02, 7.52, 7.03, 8.5, 8.01, 7.52, 7.02, 8.5, 8.0, 7.51, 7.01, 8.49, 8.0,
            7.5, 7.01, 8.48, 7.99, 7.49, 7.0, 8.48, 7.98, 7.49, 6.99, 8.47, 7.97, 7.48, 6.98, 8.46,
            7.97, 7.47, 6.98, 8.45, 7.96, 7.46, 6.97, 8.45, 7.95, 7.46, 6.96, 8.44, 7.94, 7.45,
            6.96, 8.43, 7.94, 7.44, 6.95, 8.42, 7.93, 7.44, 6.94, 8.42,
        ],
        vec![
            188.05, 187.55, 187.06, 188.53, 188.04, 187.54, 187.05, 188.53, 188.03, 187.54, 187.04,
            188.52, 188.02, 187.53, 187.03, 188.51, 188.02, 187.52, 187.03, 188.5, 188.01, 187.52,
            187.02, 188.5, 188.0, 187.51, 187.01, 188.49, 188.0, 187.5, 187.01, 188.48, 187.99,
            187.49, 187.0, 188.48, 187.98, 187.49, 186.99, 188.47, 187.97, 187.48, 186.98, 188.46,
            187.97, 187.47, 186.98, 188.45, 187.96, 187.46, 186.97, 188.45, 187.95, 187.46, 186.96,
            188.44, 187.94, 187.45, 186.96, 188.43, 187.94, 187.44, 186.95, 188.42, 187.93, 187.44,
            186.94, 188.42,
        ],
        vec![
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
            180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0, 180.0,
        ],
        vec![
            315.25, 154.34, 353.8, 144.14, 345.14, 187.4, 31.18, 186.75, 33.08, 239.47, 84.91,
            239.09, 81.48, 282.58, 122.74, 272.5, 111.62, 310.53, 149.39, 298.59, 137.8, 337.48,
            177.88, 329.58, 172.4, 16.8, 222.6, 19.34, 225.46, 70.35, 273.67, 65.77, 266.47,
            106.34, 305.68, 94.94, 293.81, 132.69, 331.72, 121.33, 321.26, 162.02, 3.97, 157.64,
            2.63, 208.81, 55.29, 211.26, 55.55, 258.27, 99.63, 250.23, 89.86, 289.05, 127.99,
            277.09, 116.01, 315.15, 154.7, 305.16, 146.35, 348.83, 192.87, 348.65, 195.07, 41.37,
            246.59, 40.51,
        ],
        vec![
            13.44, 15.49, 17.1, 19.05, 19.16, 18.22, 16.17, 14.11, 10.46, 6.78, 3.66, 2.49, 1.46,
            1.47, 2.36, 4.91, 6.93, 9.21, 11.55, 14.76, 16.66, 18.05, 18.71, 19.41, 18.04, 15.58,
            12.24, 9.48, 5.96, 3.18, 1.46, 1.83, 2.21, 3.38, 5.15, 8.28, 10.6, 12.92, 15.04, 17.76,
            18.89, 19.2, 18.51, 17.7, 14.86, 11.3, 7.56, 5.26, 2.87, 1.58, 1.37, 3.07, 4.49, 6.43,
            8.66, 12.0, 14.26, 16.25, 17.78, 19.6, 19.55, 18.43, 16.21, 14.02, 10.32, 6.69, 3.71,
            2.72,
        ],
        vec![
            207.25, 211.54, 214.77, 218.44, 218.22, 215.87, 211.5, 207.58, 200.89, 194.16, 188.16,
            185.6, 183.05, 182.63, 184.17, 189.26, 193.46, 198.3, 203.3, 209.98, 213.91, 216.6,
            217.6, 218.53, 215.36, 210.34, 204.04, 199.21, 192.68, 187.17, 183.36, 183.61, 183.99,
            186.18, 189.78, 196.26, 201.21, 206.15, 210.62, 216.1, 218.18, 218.42, 216.55, 214.58,
            208.98, 202.4, 195.61, 191.35, 186.43, 183.41, 182.51, 185.62, 188.41, 192.41, 197.15,
            204.13, 208.93, 213.08, 216.1, 219.49, 218.93, 216.23, 211.57, 207.47, 200.72, 194.06,
            188.25, 185.98,
        ],
        vec![
            270.11, 282.73, 295.19, 269.98, 281.98, 293.74, 305.31, 279.27, 290.6, 301.93, 313.33,
            287.43, 299.17, 311.15, 323.36, 298.35, 310.97, 323.69, 336.45, 311.7, 324.27, 336.65,
            348.79, 323.25, 334.93, 346.43, 357.8, 331.67, 343.02, 354.47, 6.08, 340.47, 352.54,
            4.84, 17.36, 352.58, 5.32, 18.07, 30.72, 5.78, 18.07, 30.12, 41.94, 16.09, 27.53,
            38.87, 50.2, 24.13, 35.63, 47.33, 59.25, 33.97, 46.36, 58.94, 71.64, 46.95, 59.67,
            72.28, 84.7, 59.45, 71.41, 83.14, 94.67, 68.62, 79.95, 91.28, 102.7, 76.83,
        ],
        vec![
            117.36, 134.27, 149.96, 128.43, 140.2, 149.61, 156.8, 126.85, 131.49, 136.09, 141.49,
            113.02, 122.22, 133.78, 147.54, 127.61, 144.43, 161.99, 179.75, 161.68, 178.18, 193.25,
            206.4, 181.79, 190.3, 196.76, 201.84, 170.88, 175.7, 181.64, 189.44, 164.08, 176.53,
            191.03, 207.13, 188.84, 206.54, 224.22, 241.34, 221.88, 236.25, 248.55, 258.49, 230.67,
            236.51, 241.28, 245.8, 215.47, 222.06, 230.73, 241.76, 219.58, 234.76, 251.34, 268.79,
            251.08, 268.61, 285.36, 300.8, 278.94, 290.34, 299.37, 306.25, 276.09, 280.67, 285.34,
            290.95, 262.81,
        ],
        vec![
            210.18, 112.44, 14.16, 300.4, 200.12, 98.35, 354.85, 275.03, 168.75, 62.41, 317.1,
            238.8, 136.88, 36.47, 297.26, 224.27, 126.49, 29.03, 291.65, 219.49, 121.57, 22.99,
            283.46, 208.0, 105.58, 1.41, 255.7, 174.61, 68.56, 323.85, 220.87, 144.94, 45.03,
            306.18, 208.09, 135.83, 38.43, 301.01, 203.36, 130.59, 31.68, 291.69, 190.28, 112.55,
            7.72, 261.61, 155.17, 74.92, 330.86, 228.56, 127.84, 53.75, 315.23, 217.34, 119.83,
            47.82, 310.34, 212.53, 114.13, 40.21, 299.71, 197.67, 93.89, 13.84, 267.47, 161.23,
            56.15, 338.14,
        ],
        vec![
            150.7, 249.04, 347.76, 61.72, 161.97, 263.47, 6.5, 85.7, 191.28, 296.92, 41.6, 119.41,
            221.05, 321.4, 60.8, 134.19, 232.56, 330.72, 68.82, 141.65, 240.11, 339.03, 78.68,
            154.01, 256.08, 359.72, 104.77, 185.15, 290.51, 34.64, 137.21, 212.94, 312.88, 52.01,
            150.59, 223.48, 321.6, 59.73, 158.0, 231.24, 330.41, 70.43, 171.62, 248.92, 353.16,
            98.58, 204.31, 283.91, 27.45, 129.41, 230.02, 304.24, 43.13, 141.57, 239.75, 312.48,
            50.65, 149.04, 247.83, 321.92, 62.35, 164.09, 267.37, 346.78, 92.45, 197.99, 302.46,
            20.01,
        ],
        vec![
            314.86, 128.4, 301.39, 125.84, 296.84, 106.35, 274.12, 92.52, 257.52, 62.46, 228.42,
            48.33, 217.69, 28.56, 200.62, 25.85, 199.35, 13.16, 187.06, 13.11, 186.47, 359.17,
            170.92, 353.67, 162.53, 329.63, 135.2, 312.33, 117.56, 284.12, 92.42, 274.7, 86.07,
            258.5, 71.68, 257.64, 71.51, 245.38, 59.0, 244.44, 56.81, 228.1, 37.97, 218.45, 24.9,
            190.06, 354.91, 172.86, 340.08, 149.06, 319.62, 143.74, 316.5, 129.89, 303.65, 129.86,
            303.66, 117.12, 290.0, 114.29, 285.07, 94.31, 261.8, 79.97, 244.87, 49.91, 216.11,
            36.32,
        ],
        vec![
            188.82, 90.96, 352.73, 277.27, 177.5, 76.47, 333.92, 253.23, 148.12, 42.97, 298.76,
            219.45, 118.3, 18.42, 279.5, 204.61, 106.72, 9.04, 271.42, 197.1, 99.11, 0.67, 261.5,
            184.67, 83.08, 339.92, 235.34, 153.48, 48.59, 304.93, 202.85, 125.62, 26.15, 287.51,
            189.41, 115.02, 17.38, 279.73, 181.93, 107.19, 8.5, 268.96, 168.25, 89.45, 345.69,
            240.75, 135.5, 54.4, 311.34, 209.86, 109.72, 34.01, 295.6, 197.64, 99.93, 25.71,
            288.02, 190.11, 91.79, 16.21, 276.25, 175.0, 72.19, 351.28, 246.1, 141.03, 37.04,
            318.0,
        ],
        vec![
            180.21, 205.47, 230.38, 179.97, 203.96, 227.49, 250.61, 198.54, 221.2, 243.86, 266.66,
            214.85, 238.34, 262.29, 286.73, 236.71, 261.94, 287.39, 312.9, 263.41, 288.54, 313.29,
            337.59, 286.5, 309.86, 332.86, 355.6, 303.35, 326.04, 348.94, 12.17, 320.94, 345.08,
            9.69, 34.72, 345.16, 10.65, 36.13, 61.45, 11.56, 36.14, 60.24, 83.87, 32.18, 55.06,
            77.75, 100.39, 48.25, 71.27, 94.66, 118.5, 67.93, 92.72, 117.87, 143.29, 93.91, 119.34,
            144.55, 169.4, 118.91, 142.83, 166.28, 189.35, 137.24, 159.89, 182.56, 205.4, 153.65,
        ],
        vec![
            338.55, 249.4, 188.18, 76.42, 29.9, 318.45, 247.7, 120.76, 70.32, 14.82, 305.54,
            161.69, 110.92, 69.44, 13.74, 210.69, 163.52, 131.36, 83.74, 275.12, 225.82, 189.56,
            139.21, 346.53, 283.27, 234.0, 182.82, 48.42, 336.24, 272.79, 224.33, 106.25, 39.29,
            318.08, 276.13, 169.59, 110.6, 18.68, 337.69, 229.2, 171.88, 88.48, 34.01, 274.42,
            220.62, 152.95, 82.75, 312.27, 264.21, 213.99, 138.06, 355.2, 315.79, 279.5, 205.52,
            52.89, 16.99, 341.05, 272.99, 119.91, 72.97, 27.73, 329.17, 183.46, 118.85, 65.65,
            16.34, 245.93,
        ],
        vec![
            233.87, 233.44, 260.95, 250.98, 293.18, 310.45, 328.43, 303.27, 341.56, 14.77, 34.21,
            352.15, 30.11, 77.35, 110.37, 49.11, 90.66, 147.22, 188.33, 121.49, 160.92, 213.38,
            251.75, 200.85, 226.33, 265.77, 303.32, 270.7, 287.24, 312.51, 352.78, 336.48, 358.25,
            5.77, 52.53, 47.79, 77.52, 74.32, 122.05, 115.35, 146.74, 152.07, 186.32, 168.52,
            203.44, 224.49, 243.02, 214.32, 254.99, 293.49, 306.29, 265.21, 314.52, 6.96, 21.7,
            330.85, 23.67, 76.46, 97.12, 45.82, 87.61, 131.09, 161.25, 117.33, 141.45, 176.97,
            216.38, 187.76,
        ],
        vec![
            41.82, 304.76, 206.81, 133.91, 32.96, 290.12, 185.47, 105.79, 359.05, 252.28, 146.15,
            67.7, 324.69, 223.58, 124.18, 52.48, 315.35, 218.74, 122.27, 51.9, 314.54, 216.14,
            116.27, 40.95, 297.38, 192.13, 85.75, 5.25, 258.65, 152.97, 48.82, 332.9, 232.49,
            133.66, 36.01, 325.49, 228.98, 132.45, 35.53, 324.17, 225.25, 124.71, 22.3, 304.38,
            198.62, 91.98, 345.15, 265.17, 160.02, 56.58, 315.04, 241.64, 143.32, 46.01, 309.33,
            239.21, 142.58, 45.4, 307.27, 234.11, 132.87, 29.73, 284.81, 204.97, 98.18, 351.46,
            245.51, 167.33,
        ],
        vec![
            276.36, 110.49, 306.38, 92.19, 294.08, 139.75, 349.06, 148.41, 1.9, 215.45, 67.69,
            224.59, 70.62, 272.85, 111.64, 255.04, 89.3, 282.52, 115.46, 256.19, 90.91, 287.73,
            127.47, 278.09, 125.24, 335.73, 188.51, 349.49, 202.7, 54.05, 262.35, 54.2, 255.02,
            92.69, 287.97, 69.02, 262.05, 95.1, 288.93, 71.65, 269.51, 110.58, 315.39, 111.23,
            322.76, 176.04, 29.71, 189.67, 39.96, 246.85, 89.92, 236.72, 73.37, 267.97, 101.35,
            241.58, 74.85, 269.21, 105.47, 251.77, 94.26, 300.55, 150.37, 310.05, 163.64, 17.07,
            228.97, 25.35,
        ],
        vec![
            275.7, 178.2, 107.76, 24.88, 326.14, 240.57, 153.89, 49.07, 340.61, 267.05, 180.37,
            59.86, 354.8, 300.93, 234.55, 101.59, 46.02, 5.96, 310.6, 173.4, 115.46, 69.51, 8.02,
            241.81, 163.71, 97.9, 29.07, 275.95, 185.89, 105.49, 41.6, 309.39, 230.74, 139.42,
            88.55, 13.28, 306.49, 206.77, 157.58, 79.52, 11.99, 276.78, 208.62, 112.91, 42.07,
            316.47, 228.16, 119.49, 55.01, 350.06, 261.33, 146.85, 97.84, 52.97, 331.02, 210.06,
            166.25, 121.85, 44.38, 279.94, 220.48, 160.82, 86.06, 322.31, 239.63, 168.43, 101.9,
            355.08,
        ],
        vec![
            219.94, 329.86, 77.5, 161.43, 261.7, 357.48, 89.03, 156.93, 243.61, 330.21, 58.33,
            129.09, 224.45, 324.32, 68.34, 155.29, 265.04, 16.16, 127.64, 218.04, 327.19, 73.67,
            176.54, 254.65, 348.71, 78.87, 166.38, 232.37, 319.38, 48.54, 141.25, 217.92, 319.47,
            64.89, 173.32, 263.29, 14.67, 126.01, 236.32, 324.12, 69.3, 170.56, 267.36, 339.35,
            68.31, 155.22, 241.68, 308.88, 39.27, 133.64, 232.5, 315.21, 61.9, 171.2, 282.12,
            13.17, 124.23, 233.85, 341.03, 64.34, 163.91, 258.96, 349.9, 57.43, 143.98, 230.72,
            319.24, 30.62,
        ],
        vec![
            257.42, 164.42, 72.46, 327.0, 238.5, 152.13, 67.78, 329.91, 247.88, 165.88, 83.16,
            343.94, 257.77, 169.46, 79.19, 332.32, 239.39, 145.84, 52.11, 303.64, 210.99, 119.58,
            29.86, 287.14, 201.58, 117.89, 35.46, 298.51, 216.32, 133.1, 48.19, 306.16, 217.05,
            126.13, 33.82, 285.55, 191.87, 98.21, 5.02, 257.75, 166.95, 77.99, 351.13, 251.32,
            168.2, 86.05, 4.12, 266.6, 182.79, 97.09, 9.26, 264.38, 172.86, 80.14, 346.68, 237.91,
            144.38, 51.51, 319.77, 214.6, 126.43, 40.41, 316.34, 218.66, 136.68, 54.62, 331.71,
            232.19,
        ],
        vec![
            309.83, 47.12, 142.31, 251.45, 339.72, 63.74, 143.72, 237.66, 313.01, 28.28, 105.0,
            201.66, 285.28, 13.18, 104.98, 216.93, 314.07, 52.46, 151.2, 266.34, 2.92, 97.02,
            187.75, 291.4, 13.78, 92.44, 168.58, 260.7, 336.36, 54.07, 135.16, 237.45, 326.93,
            60.05, 155.96, 270.71, 9.34, 107.94, 205.59, 318.35, 51.24, 140.44, 225.42, 323.25,
            40.77, 116.35, 191.48, 284.75, 3.64, 86.31, 173.25, 281.24, 15.54, 112.27, 210.47,
            326.22, 64.56, 161.57, 256.33, 4.89, 92.49, 175.82, 255.23, 348.81, 64.04, 139.44,
            216.54, 313.79,
        ],
        vec![
            60.81, 171.78, 282.95, 331.7, 83.95, 197.22, 311.81, 4.97, 121.88, 238.85, 354.93,
            46.84, 160.22, 272.55, 24.16, 72.55, 183.53, 294.41, 45.27, 93.35, 204.38, 315.68,
            67.47, 117.26, 231.01, 346.15, 102.57, 156.82, 273.53, 29.11, 143.29, 193.41, 305.42,
            56.85, 167.94, 216.06, 326.92, 77.79, 188.73, 237.02, 348.48, 100.55, 213.56, 265.02,
            20.69, 137.46, 254.51, 308.04, 63.08, 176.74, 289.27, 338.21, 89.49, 200.5, 311.4,
            359.44, 110.32, 221.31, 332.53, 21.38, 133.77, 247.23, 2.05, 55.41, 172.4, 289.27,
            45.16, 96.84,
        ],
        vec![
            233.87, 233.44, 260.95, 250.98, 293.18, 310.45, 328.43, 303.27, 341.56, 14.77, 34.21,
            352.15, 30.11, 77.35, 110.37, 49.11, 90.66, 147.22, 188.33, 121.49, 160.92, 213.38,
            251.75, 200.85, 226.33, 265.77, 303.32, 270.7, 287.24, 312.51, 352.78, 336.48, 358.25,
            5.77, 52.53, 47.79, 77.52, 74.32, 122.05, 115.35, 146.74, 152.07, 186.32, 168.52,
            203.44, 224.49, 243.02, 214.32, 254.99, 293.49, 306.29, 265.21, 314.52, 6.96, 21.7,
            330.85, 23.67, 76.46, 97.12, 45.82, 87.61, 131.09, 161.25, 117.33, 141.45, 176.97,
            216.38, 187.76,
        ],
        vec![
            68.44, 326.66, 252.99, 166.44, 107.92, 24.7, 302.4, 201.49, 139.72, 72.89, 352.21,
            234.26, 171.75, 118.3, 50.38, 272.33, 212.55, 167.66, 107.29, 323.42, 261.55, 212.91,
            150.41, 23.27, 308.34, 247.57, 185.03, 76.74, 353.22, 278.32, 218.24, 125.78, 46.75,
            313.24, 258.77, 177.02, 105.28, 0.61, 306.96, 223.42, 153.81, 58.36, 352.07, 258.33,
            193.09, 114.07, 32.55, 288.14, 228.58, 166.66, 78.81, 321.23, 269.43, 220.57, 133.88,
            5.93, 317.31, 268.77, 188.28, 60.45, 1.56, 304.59, 234.49, 114.84, 38.9, 334.37,
            273.64, 169.1,
        ],
        vec![
            180.21, 205.47, 230.38, 179.97, 203.96, 227.49, 250.61, 198.54, 221.2, 243.86, 266.66,
            214.85, 238.34, 262.29, 286.73, 236.71, 261.94, 287.39, 312.9, 263.41, 288.54, 313.29,
            337.59, 286.5, 309.86, 332.86, 355.6, 303.35, 326.04, 348.94, 12.17, 320.94, 345.08,
            9.69, 34.72, 345.16, 10.65, 36.13, 61.45, 11.56, 36.14, 60.24, 83.87, 32.18, 55.06,
            77.75, 100.39, 48.25, 71.27, 94.66, 118.5, 67.93, 92.72, 117.87, 143.29, 93.91, 119.34,
            144.55, 169.4, 118.91, 142.83, 166.28, 189.35, 137.24, 159.89, 182.56, 205.4, 153.65,
        ],
        vec![
            263.01, 59.88, 245.03, 81.9, 282.66, 98.96, 276.37, 99.71, 297.89, 131.01, 310.2,
            116.37, 313.4, 159.24, 350.38, 135.56, 334.44, 188.11, 26.26, 165.34, 2.18, 212.44,
            49.08, 205.69, 30.36, 229.37, 66.73, 242.79, 59.19, 244.12, 83.71, 275.07, 95.26,
            260.71, 105.01, 306.25, 133.04, 286.91, 131.88, 331.5, 160.87, 324.65, 157.82, 348.14,
            182.73, 3.65, 182.09, 1.96, 202.17, 39.83, 211.34, 17.26, 224.34, 74.18, 246.06, 41.02,
            250.95, 101.09, 279.45, 75.08, 275.5, 118.08, 307.73, 112.34, 296.36, 131.77, 330.9,
            150.45,
        ],
        vec![
            226.24, 78.56, 290.91, 56.24, 269.21, 122.96, 337.84, 106.75, 323.72, 180.73, 36.94,
            164.73, 18.58, 231.6, 84.16, 209.32, 61.64, 273.97, 126.3, 251.43, 103.75, 316.15,
            168.81, 294.84, 148.99, 4.35, 220.87, 350.77, 207.56, 63.31, 277.83, 44.11, 256.92,
            109.38, 321.71, 86.83, 299.16, 151.49, 3.81, 128.95, 341.42, 194.26, 47.81, 175.21,
            31.05, 247.88, 104.97, 234.22, 89.49, 303.57, 156.75, 282.19, 134.58, 346.89, 199.22,
            324.35, 176.68, 29.0, 241.36, 6.75, 219.82, 73.73, 288.81, 57.9, 274.94, 131.87, 347.9,
            115.49,
        ],
        vec![
            121.57, 62.61, 3.68, 230.8, 172.49, 114.97, 58.56, 289.26, 234.95, 180.69, 125.62,
            355.2, 297.76, 239.51, 180.79, 47.74, 348.78, 289.83, 230.89, 97.8, 38.84, 339.97,
            281.35, 149.17, 92.05, 36.13, 341.36, 213.06, 158.56, 103.04, 46.28, 274.35, 215.88,
            157.06, 98.11, 325.02, 266.08, 207.13, 148.17, 15.09, 316.29, 257.85, 200.12, 69.31,
            13.87, 319.43, 265.24, 136.28, 80.27, 23.07, 324.97, 192.2, 133.31, 74.35, 15.39,
            242.32, 183.37, 124.41, 65.5, 292.67, 234.46, 177.1, 120.89, 351.77, 297.53, 243.19,
            187.94, 57.32,
        ],
        vec![
            178.87, 282.27, 25.06, 103.59, 204.42, 303.97, 42.2, 115.89, 212.29, 308.66, 45.66,
            120.38, 219.81, 320.53, 62.36, 141.69, 245.04, 348.76, 92.59, 172.84, 276.03, 18.52,
            120.04, 196.99, 296.03, 33.78, 130.54, 203.44, 299.98, 37.38, 135.99, 212.54, 313.71,
            55.91, 158.91, 239.05, 342.84, 86.62, 190.13, 269.68, 11.83, 112.91, 212.76, 287.89,
            25.21, 121.72, 218.02, 291.44, 29.28, 128.41, 228.84, 307.04, 49.58, 152.82, 256.49,
            336.91, 80.62, 183.94, 286.61, 4.98, 105.6, 204.94, 302.97, 16.51, 112.86, 209.29,
            306.45, 21.37,
        ],
        vec![
            205.75, 313.25, 59.27, 141.7, 242.73, 340.41, 74.54, 144.12, 233.21, 322.22, 52.98,
            125.37, 222.73, 323.46, 67.08, 151.51, 258.9, 7.17, 115.69, 202.35, 309.36, 54.62,
            157.45, 235.81, 332.11, 64.95, 155.02, 222.41, 311.9, 43.75, 138.91, 216.2, 318.12,
            62.68, 169.21, 255.61, 4.04, 112.46, 220.21, 305.21, 49.6, 151.32, 249.79, 323.28,
            54.92, 144.31, 233.15, 301.95, 35.01, 131.56, 231.57, 313.17, 58.57, 165.67, 273.82,
            0.91, 109.14, 216.45, 322.17, 44.18, 144.7, 241.81, 335.39, 44.55, 133.5, 222.67,
            313.86, 26.81,
        ],
        vec![
            320.63, 163.57, 6.16, 158.57, 0.25, 201.46, 42.27, 193.03, 33.37, 233.71, 74.19,
            225.22, 66.39, 268.02, 110.14, 262.95, 105.86, 309.0, 152.19, 305.53, 148.35, 350.78,
            192.76, 344.5, 185.55, 26.22, 226.65, 17.22, 217.6, 58.18, 259.1, 50.69, 252.51, 94.81,
            297.52, 90.79, 293.96, 137.13, 340.13, 133.07, 335.33, 177.12, 18.43, 169.57, 10.14,
            210.51, 50.83, 201.52, 42.22, 243.29, 84.82, 237.08, 79.54, 282.39, 125.48, 278.93,
            122.05, 324.94, 167.48, 319.81, 161.41, 2.55, 203.3, 354.02, 194.36, 34.71, 235.23,
            26.31,
        ],
        vec![
            146.53, 90.34, 33.64, 264.12, 206.05, 147.26, 87.88, 315.88, 255.8, 195.71, 135.84,
            4.24, 305.4, 247.26, 189.84, 60.92, 4.69, 308.79, 252.99, 124.86, 68.49, 11.55, 313.92,
            183.4, 124.37, 64.79, 4.83, 232.56, 172.53, 112.8, 53.58, 282.84, 224.98, 167.82,
            111.29, 343.06, 287.23, 231.38, 175.28, 46.56, 349.36, 291.44, 232.81, 101.39, 41.64,
            341.6, 281.49, 149.39, 89.84, 30.85, 332.54, 202.8, 145.9, 89.57, 33.62, 265.66,
            209.74, 153.48, 96.68, 327.05, 268.86, 209.97, 150.5, 18.45, 318.35, 258.28, 198.47,
            66.96,
        ],
        vec![
            88.98, 205.0, 320.26, 13.58, 126.4, 237.71, 347.5, 35.16, 142.89, 250.59, 358.99,
            47.81, 158.98, 271.67, 25.72, 80.04, 196.01, 312.46, 69.03, 124.54, 240.3, 355.16,
            108.83, 160.24, 270.96, 20.21, 128.34, 175.11, 283.0, 31.85, 142.08, 193.0, 306.24,
            60.75, 176.27, 231.63, 348.16, 104.69, 220.85, 275.46, 29.89, 143.04, 254.7, 303.98,
            52.74, 160.59, 268.22, 315.56, 64.91, 175.73, 288.09, 341.01, 95.94, 211.76, 328.13,
            23.87, 140.29, 256.22, 11.31, 64.43, 177.02, 288.08, 37.64, 85.13, 192.81, 300.57,
            49.15, 98.2,
        ],
        vec![
            248.66, 172.13, 123.37, 346.4, 311.88, 252.19, 193.01, 40.03, 0.92, 316.75, 258.87,
            89.11, 50.09, 20.59, 337.1, 149.04, 114.49, 95.05, 60.19, 226.82, 190.09, 166.2, 128.0,
            309.78, 258.21, 220.43, 180.62, 20.09, 319.26, 267.25, 230.41, 86.72, 31.83, 322.93,
            293.49, 162.17, 115.93, 36.75, 8.41, 234.98, 189.94, 118.6, 75.94, 290.52, 248.15,
            191.82, 132.94, 336.39, 299.85, 261.31, 197.31, 29.16, 2.15, 338.44, 277.16, 99.84,
            76.66, 53.32, 357.69, 179.36, 144.39, 110.87, 63.84, 252.08, 198.8, 156.93, 119.04,
            322.76,
        ],
        vec![
            68.44, 326.66, 252.99, 166.44, 107.92, 24.7, 302.4, 201.49, 139.72, 72.89, 352.21,
            234.26, 171.75, 118.3, 50.38, 272.33, 212.55, 167.66, 107.29, 323.42, 261.55, 212.91,
            150.41, 23.27, 308.34, 247.57, 185.03, 76.74, 353.22, 278.32, 218.24, 125.78, 46.75,
            313.24, 258.77, 177.02, 105.28, 0.61, 306.96, 223.42, 153.81, 58.36, 352.07, 258.33,
            193.09, 114.07, 32.55, 288.14, 228.58, 166.66, 78.81, 321.23, 269.43, 220.57, 133.88,
            5.93, 317.31, 268.77, 188.28, 60.45, 1.56, 304.59, 234.49, 114.84, 38.9, 334.37,
            273.64, 169.1,
        ],
        vec![
            233.87, 233.44, 260.95, 250.98, 293.18, 310.45, 328.43, 303.27, 341.56, 14.77, 34.21,
            352.15, 30.11, 77.35, 110.37, 49.11, 90.66, 147.22, 188.33, 121.49, 160.92, 213.38,
            251.75, 200.85, 226.33, 265.77, 303.32, 270.7, 287.24, 312.51, 352.78, 336.48, 358.25,
            5.77, 52.53, 47.79, 77.52, 74.32, 122.05, 115.35, 146.74, 152.07, 186.32, 168.52,
            203.44, 224.49, 243.02, 214.32, 254.99, 293.49, 306.29, 265.21, 314.52, 6.96, 21.7,
            330.85, 23.67, 76.46, 97.12, 45.82, 87.61, 131.09, 161.25, 117.33, 141.45, 176.97,
            216.38, 187.76,
        ],
        vec![
            143.98, 156.18, 196.14, 160.96, 215.16, 244.19, 273.73, 222.54, 272.16, 316.7, 347.54,
            279.58, 329.28, 28.5, 73.74, 347.46, 41.63, 110.92, 164.78, 73.2, 125.19, 190.02,
            240.54, 164.11, 201.26, 252.2, 301.12, 242.37, 270.26, 306.98, 358.86, 316.95, 350.79,
            10.61, 69.89, 40.36, 82.84, 92.38, 152.77, 121.12, 164.81, 182.19, 228.25, 184.62,
            230.98, 263.37, 293.21, 238.45, 290.62, 340.81, 5.54, 299.17, 0.88, 65.9, 93.34, 17.8,
            83.34, 148.73, 181.82, 105.28, 159.03, 214.24, 255.93, 185.95, 221.39, 268.25, 319.08,
            264.58,
        ],
        vec![
            39.3, 140.22, 268.91, 335.52, 118.44, 236.2, 354.45, 45.05, 183.39, 316.66, 76.22,
            110.04, 248.47, 36.41, 170.37, 185.88, 328.77, 126.78, 269.36, 279.57, 60.29, 213.84,
            353.08, 18.44, 144.31, 283.97, 61.62, 104.66, 221.27, 346.71, 127.31, 187.19, 309.75,
            58.29, 206.3, 278.55, 49.75, 148.02, 297.13, 7.27, 139.68, 245.78, 20.57, 78.72, 213.8,
            334.91, 93.48, 140.5, 281.4, 60.31, 173.76, 209.18, 359.61, 153.35, 269.52, 295.77,
            90.03, 244.14, 5.95, 31.2, 173.67, 317.6, 88.01, 119.83, 243.99, 19.57, 159.12, 206.41,
        ],
        vec![
            31.67, 345.34, 298.87, 140.78, 94.47, 48.71, 3.87, 208.53, 165.55, 122.61, 78.95,
            282.63, 236.93, 190.66, 144.16, 346.1, 299.75, 253.53, 207.34, 49.5, 3.12, 316.61,
            270.14, 112.42, 66.98, 22.55, 339.16, 184.73, 141.58, 97.51, 52.36, 254.82, 208.42,
            161.9, 115.47, 317.6, 271.4, 225.2, 178.89, 20.87, 334.36, 287.98, 242.05, 85.4, 41.4,
            358.3, 315.43, 160.4, 115.9, 70.4, 24.22, 226.16, 179.66, 133.28, 87.04, 289.27,
            243.04, 196.68, 150.2, 352.12, 305.87, 260.24, 215.57, 60.39, 17.48, 334.47, 290.64,
            134.14,
        ],
        vec![
            359.08, 127.74, 255.45, 283.56, 48.38, 171.46, 292.81, 314.43, 73.5, 192.52, 312.32,
            335.24, 98.16, 222.82, 349.08, 18.4, 146.98, 276.15, 45.48, 76.24, 204.57, 331.81,
            97.63, 123.49, 245.89, 6.64, 126.14, 146.79, 266.02, 26.32, 148.16, 173.47, 298.78,
            65.6, 193.63, 224.2, 353.49, 122.75, 251.58, 281.24, 47.96, 173.16, 296.63, 320.07,
            80.28, 199.47, 318.42, 339.69, 100.55, 223.06, 347.34, 14.97, 142.3, 270.69, 39.77,
            70.82, 199.96, 328.49, 96.01, 123.88, 248.43, 11.22, 132.32, 153.75, 272.75, 31.85,
            151.85, 175.03,
        ],
        vec![
            121.57, 62.61, 3.68, 230.8, 172.49, 114.97, 58.56, 289.26, 234.95, 180.69, 125.62,
            355.2, 297.76, 239.51, 180.79, 47.74, 348.78, 289.83, 230.89, 97.8, 38.84, 339.97,
            281.35, 149.17, 92.05, 36.13, 341.36, 213.06, 158.56, 103.04, 46.28, 274.35, 215.88,
            157.06, 98.11, 325.02, 266.08, 207.13, 148.17, 15.09, 316.29, 257.85, 200.12, 69.31,
            13.87, 319.43, 265.24, 136.28, 80.27, 23.07, 324.97, 192.2, 133.31, 74.35, 15.39,
            242.32, 183.37, 124.41, 65.5, 292.67, 234.46, 177.1, 120.89, 351.77, 297.53, 243.19,
            187.94, 57.32,
        ],
        vec![
            163.39, 7.36, 210.49, 4.71, 205.45, 45.09, 244.03, 35.06, 234.0, 72.96, 271.77, 62.9,
            262.45, 103.09, 304.97, 100.23, 304.13, 148.57, 353.16, 149.71, 353.39, 196.1, 37.62,
            190.12, 29.43, 228.26, 67.11, 218.31, 57.21, 256.01, 95.1, 247.25, 88.37, 290.72,
            134.13, 290.51, 135.05, 339.58, 183.7, 339.27, 181.54, 22.56, 222.42, 13.69, 212.49,
            51.41, 250.38, 41.44, 240.29, 79.65, 280.01, 73.84, 276.62, 120.36, 324.72, 121.53,
            325.94, 169.8, 12.76, 166.78, 7.33, 206.82, 45.71, 196.75, 35.71, 234.65, 73.45,
            224.64,
        ],
        vec![
            240.97, 96.3, 311.11, 79.06, 292.5, 145.24, 357.36, 122.83, 334.27, 185.7, 37.34,
            163.21, 15.89, 229.26, 83.35, 211.9, 67.19, 282.81, 138.52, 267.86, 123.01, 337.58,
            191.46, 318.41, 170.9, 22.83, 234.39, 359.58, 211.07, 62.86, 275.15, 41.88, 255.53,
            109.9, 324.88, 94.12, 309.8, 165.47, 20.89, 149.63, 3.94, 217.55, 70.44, 196.48, 48.24,
            259.72, 111.12, 236.49, 88.46, 300.98, 154.19, 281.92, 136.54, 351.72, 207.29, 336.79,
            192.39, 47.65, 262.36, 30.2, 243.52, 96.15, 308.19, 73.61, 285.03, 136.48, 348.18,
            114.13,
        ],
        vec![
            330.86, 173.56, 15.92, 169.08, 10.52, 211.49, 52.06, 203.56, 43.67, 243.77, 84.01,
            235.78, 76.72, 278.11, 119.99, 273.55, 116.22, 319.12, 162.07, 316.15, 158.73, 0.93,
            202.67, 355.16, 195.97, 36.4, 236.59, 27.91, 228.05, 68.39, 269.07, 61.41, 263.0,
            105.05, 307.52, 101.54, 304.48, 147.41, 350.17, 143.85, 345.87, 187.43, 28.5, 180.39,
            20.71, 220.84, 60.93, 212.36, 52.82, 253.66, 94.94, 247.95, 90.18, 292.78, 135.64,
            289.83, 132.72, 335.37, 177.66, 330.75, 172.11, 13.01, 213.52, 4.99, 205.08, 45.2,
            245.48, 37.31,
        ],
        vec![
            151.07, 19.03, 246.3, 349.04, 214.48, 78.98, 302.67, 42.1, 264.87, 127.63, 350.67,
            90.64, 315.06, 180.4, 46.72, 150.26, 18.16, 246.5, 114.97, 219.56, 87.28, 314.23,
            180.26, 281.67, 145.83, 9.26, 232.19, 331.26, 194.09, 57.33, 281.24, 22.35, 248.07,
            114.74, 342.24, 86.7, 315.12, 183.54, 51.62, 155.41, 22.01, 247.67, 112.37, 212.57,
            75.77, 298.59, 161.32, 260.62, 124.09, 348.31, 213.44, 315.88, 182.89, 50.66, 278.93,
            23.74, 252.06, 119.92, 347.07, 89.65, 314.94, 179.29, 42.87, 142.23, 4.98, 227.76,
            90.88, 190.96,
        ],
        vec![
            233.87, 233.44, 260.95, 250.98, 293.18, 310.45, 328.43, 303.27, 341.56, 14.77, 34.21,
            352.15, 30.11, 77.35, 110.37, 49.11, 90.66, 147.22, 188.33, 121.49, 160.92, 213.38,
            251.75, 200.85, 226.33, 265.77, 303.32, 270.7, 287.24, 312.51, 352.78, 336.48, 358.25,
            5.77, 52.53, 47.79, 77.52, 74.32, 122.05, 115.35, 146.74, 152.07, 186.32, 168.52,
            203.44, 224.49, 243.02, 214.32, 254.99, 293.49, 306.29, 265.21, 314.52, 6.96, 21.7,
            330.85, 23.67, 76.46, 97.12, 45.82, 87.61, 131.09, 161.25, 117.33, 141.45, 176.97,
            216.38, 187.76,
        ],
        vec![
            204.74, 47.0, 276.87, 60.06, 303.7, 161.94, 20.48, 146.83, 25.23, 258.54, 118.23,
            227.94, 106.83, 355.47, 230.36, 322.66, 206.89, 106.34, 350.4, 77.65, 319.65, 214.31,
            94.42, 196.02, 62.29, 302.17, 179.91, 298.61, 155.29, 20.91, 261.85, 37.9, 261.25,
            110.82, 0.06, 149.32, 21.99, 221.72, 112.21, 259.2, 132.62, 339.5, 214.82, 348.91,
            224.15, 85.33, 303.94, 66.68, 307.81, 187.14, 41.23, 153.16, 44.7, 299.74, 157.34,
            260.68, 156.39, 51.83, 274.78, 16.57, 259.72, 144.1, 14.77, 122.32, 346.53, 222.16,
            101.86, 225.06,
        ],
        vec![
            39.3, 140.22, 268.91, 335.52, 118.44, 236.2, 354.45, 45.05, 183.39, 316.66, 76.22,
            110.04, 248.47, 36.41, 170.37, 185.88, 328.77, 126.78, 269.36, 279.57, 60.29, 213.84,
            353.08, 18.44, 144.31, 283.97, 61.62, 104.66, 221.27, 346.71, 127.31, 187.19, 309.75,
            58.29, 206.3, 278.55, 49.75, 148.02, 297.13, 7.27, 139.68, 245.78, 20.57, 78.72, 213.8,
            334.91, 93.48, 140.5, 281.4, 60.31, 173.76, 209.18, 359.61, 153.35, 269.52, 295.77,
            90.03, 244.14, 5.95, 31.2, 173.67, 317.6, 88.01, 119.83, 243.99, 19.57, 159.12, 206.41,
        ],
        vec![
            343.55, 291.88, 238.65, 112.06, 54.0, 353.11, 289.59, 152.92, 86.39, 19.81, 314.18,
            179.27, 118.12, 59.8, 4.16, 239.58, 187.8, 136.97, 86.41, 324.21, 272.01, 218.0,
            161.61, 31.28, 329.31, 264.94, 198.93, 61.08, 354.75, 289.76, 226.96, 95.73, 38.48,
            343.76, 291.06, 168.57, 117.93, 67.26, 15.87, 251.87, 197.0, 139.56, 79.3, 305.16,
            240.04, 173.66, 107.0, 329.89, 265.66, 203.89, 144.93, 17.54, 323.67, 271.58, 220.61,
            98.88, 48.01, 356.14, 302.59, 175.6, 117.09, 55.74, 351.85, 214.95, 148.34, 81.86,
            16.47, 241.94,
        ],
        vec![
            178.11, 25.1, 230.69, 27.52, 228.74, 67.36, 263.56, 51.14, 244.55, 77.93, 272.18,
            61.38, 259.76, 100.75, 304.16, 102.81, 309.69, 157.41, 5.37, 166.13, 12.65, 217.53,
            60.27, 213.7, 51.33, 246.74, 80.63, 227.12, 60.73, 255.56, 92.43, 245.02, 86.98,
            291.24, 137.3, 297.8, 145.69, 353.56, 200.78, 359.95, 204.06, 45.85, 245.05, 34.96,
            229.69, 63.24, 256.53, 43.71, 239.25, 77.06, 277.46, 73.57, 278.58, 125.19, 332.79,
            133.96, 341.65, 188.45, 33.76, 190.23, 31.03, 229.24, 65.09, 212.46, 45.8, 239.26,
            73.73, 223.29,
        ],
        vec![
            164.51, 34.52, 263.41, 8.1, 233.64, 97.2, 318.84, 56.21, 275.33, 134.4, 354.33, 93.13,
            316.51, 181.87, 49.08, 155.17, 25.09, 255.71, 126.52, 234.32, 103.94, 332.28, 198.96,
            301.07, 163.87, 24.84, 244.43, 340.74, 200.05, 60.51, 282.7, 24.18, 250.28, 118.12,
            347.39, 94.97, 325.72, 196.46, 66.66, 173.17, 40.9, 266.87, 130.88, 230.27, 90.63,
            309.89, 168.88, 265.87, 126.96, 349.89, 214.81, 318.95, 187.39, 57.08, 287.59, 35.74,
            266.32, 136.18, 4.84, 109.26, 334.48, 197.73, 59.08, 156.25, 15.29, 234.45, 94.59,
            193.68,
        ],
        vec![
            59.84, 18.57, 336.18, 182.65, 136.92, 89.2, 39.56, 238.72, 186.56, 134.36, 83.01,
            283.6, 235.7, 189.78, 145.71, 353.59, 312.23, 271.57, 231.1, 80.69, 39.04, 356.1,
            311.5, 155.4, 106.92, 56.62, 4.93, 203.02, 151.05, 100.24, 51.15, 254.42, 209.24,
            165.81, 123.79, 333.17, 292.64, 252.09, 211.02, 59.31, 15.77, 330.46, 283.2, 124.37,
            73.45, 21.43, 329.15, 167.93, 117.73, 69.39, 23.03, 228.96, 186.12, 144.54, 103.77,
            313.7, 273.01, 231.59, 188.97, 35.18, 349.12, 301.09, 251.16, 90.12, 37.89, 345.77,
            294.63, 135.51,
        ],
        vec![
            315.16, 2.61, 48.95, 357.21, 40.19, 81.2, 120.29, 61.23, 97.8, 134.31, 171.69, 114.06,
            154.89, 197.69, 242.34, 192.01, 239.38, 287.44, 335.69, 287.07, 334.13, 19.91, 64.04,
            9.73, 49.98, 88.39, 125.42, 65.31, 102.06, 139.97, 179.6, 124.65, 168.2, 213.49, 260.2,
            211.36, 259.55, 307.73, 355.38, 305.46, 350.64, 34.05, 75.51, 18.47, 56.28, 92.98,
            129.41, 69.98, 108.51, 148.89, 191.25, 138.97, 184.85, 231.99, 279.95, 231.66, 279.69,
            326.99, 13.11, 321.09, 3.76, 44.45, 83.25, 23.99, 60.48, 97.08, 134.67, 77.33,
        ],
        vec![
            149.73, 95.83, 40.98, 272.67, 214.93, 155.46, 94.26, 319.45, 255.96, 192.43, 129.68,
            356.17, 296.53, 238.64, 182.35, 55.24, 1.26, 307.88, 254.66, 128.99, 74.77, 19.45,
            322.71, 192.15, 131.99, 70.19, 7.13, 231.35, 168.03, 105.77, 45.06, 273.95, 216.7,
            160.96, 106.44, 340.59, 287.31, 234.03, 180.29, 53.53, 357.7, 300.34, 241.26, 108.27,
            45.92, 342.56, 278.95, 143.8, 82.1, 22.06, 323.78, 194.99, 139.76, 85.6, 32.13, 266.75,
            213.34, 159.31, 104.27, 335.72, 277.71, 217.95, 156.49, 21.5, 317.94, 254.49, 191.93,
            58.68,
        ],
        vec![
            211.83, 269.86, 327.03, 248.14, 303.02, 356.73, 49.42, 326.39, 17.94, 69.47, 121.36,
            39.0, 92.6, 147.37, 203.34, 125.45, 183.42, 241.93, 300.59, 224.01, 281.74, 338.51,
            34.13, 313.57, 6.87, 59.24, 110.98, 27.49, 79.12, 131.26, 184.22, 103.29, 158.53,
            214.95, 272.41, 195.66, 254.27, 312.88, 11.06, 293.48, 349.82, 44.97, 98.93, 16.86,
            68.95, 120.56, 172.05, 88.85, 141.28, 194.64, 249.14, 169.87, 226.71, 284.5, 342.93,
            266.62, 325.11, 23.02, 80.03, 0.95, 55.63, 109.16, 161.71, 78.6, 130.11, 181.67,
            233.66, 151.44,
        ],
        vec![
            46.4, 3.08, 319.07, 163.6, 117.76, 70.98, 23.39, 224.61, 176.1, 127.58, 79.35, 281.1,
            234.24, 188.31, 143.35, 348.68, 305.3, 262.37, 219.55, 65.93, 22.37, 338.05, 292.8,
            135.99, 88.88, 41.03, 352.68, 193.54, 145.1, 97.06, 49.69, 252.59, 207.03, 162.42,
            118.64, 324.89, 282.04, 239.17, 195.97, 41.55, 356.88, 311.26, 264.68, 106.67, 58.6,
            10.14, 321.59, 162.67, 114.87, 67.81, 21.67, 225.89, 181.63, 138.11, 95.11, 301.7,
            258.75, 215.33, 171.2, 15.57, 329.58, 282.66, 234.95, 76.1, 27.57, 339.07, 290.92,
            132.79,
        ],
        vec![
            301.72, 347.12, 31.84, 338.16, 21.04, 62.98, 104.12, 47.12, 87.34, 127.54, 168.03,
            111.57, 153.43, 196.22, 239.98, 187.1, 232.45, 278.23, 324.14, 272.31, 317.47, 1.86,
            45.34, 350.32, 31.93, 72.81, 113.18, 55.82, 96.1, 136.79, 178.14, 122.82, 165.99,
            210.11, 255.05, 203.08, 248.95, 294.81, 340.33, 287.7, 331.75, 14.85, 57.0, 0.77,
            41.42, 81.68, 121.85, 64.73, 105.64, 147.31, 189.89, 135.9, 180.36, 225.57, 271.28,
            219.67, 265.43, 310.74, 355.33, 301.49, 344.22, 26.02, 67.04, 9.97, 50.16, 90.39,
            130.96, 74.61,
        ],
        vec![
            39.3, 140.22, 268.91, 335.52, 118.44, 236.2, 354.45, 45.05, 183.39, 316.66, 76.22,
            110.04, 248.47, 36.41, 170.37, 185.88, 328.77, 126.78, 269.36, 279.57, 60.29, 213.84,
            353.08, 18.44, 144.31, 283.97, 61.62, 104.66, 221.27, 346.71, 127.31, 187.19, 309.75,
            58.29, 206.3, 278.55, 49.75, 148.02, 297.13, 7.27, 139.68, 245.78, 20.57, 78.72, 213.8,
            334.91, 93.48, 140.5, 281.4, 60.31, 173.76, 209.18, 359.61, 153.35, 269.52, 295.77,
            90.03, 244.14, 5.95, 31.2, 173.67, 317.6, 88.01, 119.83, 243.99, 19.57, 159.12, 206.41,
        ],
        vec![
            136.29, 80.34, 23.88, 253.62, 195.78, 137.24, 78.09, 305.34, 245.5, 185.65, 126.02,
            353.68, 295.07, 237.17, 179.99, 50.32, 354.33, 298.67, 243.11, 114.23, 58.1, 1.4,
            304.0, 172.74, 113.95, 54.61, 354.89, 221.87, 162.08, 102.59, 43.6, 272.12, 214.49,
            157.58, 101.29, 332.31, 276.71, 221.11, 165.25, 35.77, 338.81, 281.14, 222.75, 90.58,
            31.06, 331.26, 271.39, 138.54, 79.23, 20.48, 322.42, 191.93, 135.27, 79.17, 23.46,
            254.75, 199.08, 143.05, 86.5, 316.12, 258.16, 199.51, 140.28, 7.48, 307.62, 247.79,
            188.22, 55.96,
        ],
        vec![
            315.16, 2.61, 48.95, 357.21, 40.19, 81.2, 120.29, 61.23, 97.8, 134.31, 171.69, 114.06,
            154.89, 197.69, 242.34, 192.01, 239.38, 287.44, 335.69, 287.07, 334.13, 19.91, 64.04,
            9.73, 49.98, 88.39, 125.42, 65.31, 102.06, 139.97, 179.6, 124.65, 168.2, 213.49, 260.2,
            211.36, 259.55, 307.73, 355.38, 305.46, 350.64, 34.05, 75.51, 18.47, 56.28, 92.98,
            129.41, 69.98, 108.51, 148.89, 191.25, 138.97, 184.85, 231.99, 279.95, 231.66, 279.69,
            326.99, 13.11, 321.09, 3.76, 44.45, 83.25, 23.99, 60.48, 97.08, 134.67, 77.33,
        ],
        vec![
            211.83, 269.86, 327.03, 248.14, 303.02, 356.73, 49.42, 326.39, 17.94, 69.47, 121.36,
            39.0, 92.6, 147.37, 203.34, 125.45, 183.42, 241.93, 300.59, 224.01, 281.74, 338.51,
            34.13, 313.57, 6.87, 59.24, 110.98, 27.49, 79.12, 131.26, 184.22, 103.29, 158.53,
            214.95, 272.41, 195.66, 254.27, 312.88, 11.06, 293.48, 349.82, 44.97, 98.93, 16.86,
            68.95, 120.56, 172.05, 88.85, 141.28, 194.64, 249.14, 169.87, 226.71, 284.5, 342.93,
            266.62, 325.11, 23.02, 80.03, 0.95, 55.63, 109.16, 161.71, 78.6, 130.11, 181.67,
            233.66, 151.44,
        ],
        vec![
            107.15, 253.9, 39.8, 62.7, 206.3, 348.73, 130.14, 148.9, 289.17, 69.42, 210.04, 229.46,
            11.79, 155.28, 299.98, 323.87, 110.56, 257.79, 45.18, 70.38, 216.84, 2.33, 146.67,
            167.9, 309.92, 91.01, 231.48, 249.78, 30.13, 170.98, 312.67, 333.53, 117.49, 262.63,
            48.81, 73.85, 221.19, 8.51, 155.42, 179.62, 324.69, 108.56, 251.25, 270.96, 51.77,
            192.1, 332.32, 350.91, 132.05, 274.14, 57.36, 79.88, 225.45, 11.96, 159.1, 184.58,
            331.79, 118.42, 264.16, 286.86, 70.27, 212.52, 353.8, 12.47, 152.71, 292.99, 73.7,
            93.27,
        ],
        vec![
            204.74, 47.0, 276.87, 60.06, 303.7, 161.94, 20.48, 146.83, 25.23, 258.54, 118.23,
            227.94, 106.83, 355.47, 230.36, 322.66, 206.89, 106.34, 350.4, 77.65, 319.65, 214.31,
            94.42, 196.02, 62.29, 302.17, 179.91, 298.61, 155.29, 20.91, 261.85, 37.9, 261.25,
            110.82, 0.06, 149.32, 21.99, 221.72, 112.21, 259.2, 132.62, 339.5, 214.82, 348.91,
            224.15, 85.33, 303.94, 66.68, 307.81, 187.14, 41.23, 153.16, 44.7, 299.74, 157.34,
            260.68, 156.39, 51.83, 274.78, 16.57, 259.72, 144.1, 14.77, 122.32, 346.53, 222.16,
            101.86, 225.06,
        ],
        vec![
            301.72, 347.12, 31.84, 338.16, 21.04, 62.98, 104.12, 47.12, 87.34, 127.54, 168.03,
            111.57, 153.43, 196.22, 239.98, 187.1, 232.45, 278.23, 324.14, 272.31, 317.47, 1.86,
            45.34, 350.32, 31.93, 72.81, 113.18, 55.82, 96.1, 136.79, 178.14, 122.82, 165.99,
            210.11, 255.05, 203.08, 248.95, 294.81, 340.33, 287.7, 331.75, 14.85, 57.0, 0.77,
            41.42, 81.68, 121.85, 64.73, 105.64, 147.31, 189.89, 135.9, 180.36, 225.57, 271.28,
            219.67, 265.43, 310.74, 355.33, 301.49, 344.22, 26.02, 67.04, 9.97, 50.16, 90.39,
            130.96, 74.61,
        ],
        vec![
            262.72, 133.39, 3.98, 222.27, 92.63, 322.87, 193.01, 50.89, 280.92, 150.94, 21.0,
            238.95, 109.18, 339.53, 210.0, 68.39, 299.06, 169.78, 40.52, 259.04, 129.68, 0.23,
            230.67, 88.79, 318.99, 189.1, 59.15, 276.98, 147.01, 17.1, 247.27, 105.35, 335.75,
            206.26, 76.88, 295.38, 166.12, 36.85, 267.54, 125.96, 356.47, 226.86, 97.12, 315.1,
            185.18, 55.21, 285.23, 143.09, 13.21, 243.41, 113.74, 331.99, 202.54, 73.2, 303.91,
            162.46, 33.18, 263.84, 134.42, 352.69, 223.03, 93.25, 323.38, 181.25, 51.27, 281.3,
            151.37, 9.33,
        ],
        vec![
            289.04, 228.8, 169.11, 35.17, 337.56, 281.37, 226.59, 97.77, 44.62, 351.49, 297.86,
            168.08, 112.03, 54.54, 355.81, 221.07, 160.87, 100.38, 39.8, 264.25, 204.19, 144.8,
            86.4, 314.21, 258.58, 204.27, 150.84, 22.66, 329.4, 275.42, 220.25, 88.51, 30.51,
            331.4, 271.51, 136.05, 75.5, 14.96, 314.63, 179.68, 120.63, 62.71, 6.2, 236.0, 182.09,
            128.86, 75.78, 307.2, 252.8, 197.08, 139.9, 6.31, 306.86, 246.77, 186.31, 50.62,
            350.14, 289.97, 230.4, 96.63, 39.24, 343.28, 288.71, 160.01, 106.9, 53.73, 359.97,
            229.98,
        ],
        vec![
            46.09, 154.04, 262.74, 308.89, 60.66, 174.95, 292.29, 348.89, 111.33, 233.88, 354.53,
            48.36, 162.91, 274.89, 24.97, 69.97, 177.98, 285.57, 33.05, 76.92, 185.12, 294.25,
            44.82, 93.69, 209.11, 327.67, 89.05, 148.01, 270.02, 29.56, 145.97, 195.64, 306.81,
            56.33, 164.77, 208.77, 316.29, 63.81, 171.64, 216.34, 325.96, 77.27, 190.93, 243.75,
            3.5, 125.62, 248.35, 305.77, 64.12, 179.33, 291.83, 338.48, 87.53, 195.68, 303.33,
            347.01, 94.62, 202.67, 311.53, 357.93, 110.06, 224.81, 342.66, 39.7, 162.31, 284.66,
            44.87, 98.19,
        ],
        vec![
            318.18, 55.24, 153.19, 226.09, 327.04, 69.88, 174.53, 254.21, 0.95, 107.72, 213.85,
            292.3, 35.31, 136.42, 235.82, 307.52, 44.65, 141.26, 237.73, 308.1, 45.46, 143.86,
            243.73, 319.05, 62.62, 167.87, 274.25, 354.75, 101.35, 207.03, 311.18, 27.1, 127.51,
            226.34, 323.99, 34.51, 131.02, 227.55, 324.47, 35.83, 134.75, 235.29, 337.7, 55.62,
            161.38, 268.02, 14.85, 94.83, 199.98, 303.42, 44.96, 118.36, 216.68, 313.99, 50.67,
            120.79, 217.42, 314.6, 52.73, 125.89, 227.13, 330.27, 75.19, 155.03, 261.82, 8.54,
            114.49, 192.67,
        ],
        vec![
            355.67, 96.78, 197.72, 275.04, 15.53, 115.77, 215.82, 292.32, 32.13, 131.94, 231.83,
            308.46, 48.69, 149.14, 249.85, 327.37, 68.47, 169.68, 270.92, 348.7, 89.76, 190.62,
            291.25, 8.24, 108.4, 208.38, 308.24, 24.64, 124.48, 224.41, 324.51, 41.43, 141.98,
            242.77, 343.77, 61.52, 162.75, 263.98, 5.12, 82.71, 183.48, 284.02, 24.31, 101.0,
            200.93, 300.76, 40.56, 117.02, 217.02, 317.19, 57.6, 134.85, 235.72, 336.79, 77.98,
            155.82, 257.02, 358.11, 99.02, 176.31, 276.75, 16.96, 116.98, 193.46, 293.27, 33.09,
            132.99, 209.65,
        ],
        vec![
            341.1, 183.56, 25.68, 179.58, 20.79, 221.52, 61.85, 214.1, 53.97, 253.83, 93.83,
            246.35, 87.04, 288.2, 129.84, 284.15, 126.58, 329.24, 171.95, 326.78, 169.12, 11.08,
            212.58, 5.82, 206.39, 46.58, 246.53, 38.6, 238.5, 78.61, 279.04, 72.13, 273.48, 115.3,
            317.53, 112.29, 314.99, 157.68, 0.2, 154.63, 356.42, 197.73, 38.56, 191.2, 31.28,
            231.18, 71.02, 223.21, 63.43, 264.02, 105.07, 258.83, 100.81, 303.18, 145.8, 300.74,
            143.38, 345.8, 187.85, 341.68, 182.8, 23.47, 223.74, 15.95, 215.81, 55.68, 255.73,
            48.3,
        ],
        vec![
            301.72, 347.12, 31.84, 338.16, 21.04, 62.98, 104.12, 47.12, 87.34, 127.54, 168.03,
            111.57, 153.43, 196.22, 239.98, 187.1, 232.45, 278.23, 324.14, 272.31, 317.47, 1.86,
            45.34, 350.32, 31.93, 72.81, 113.18, 55.82, 96.1, 136.79, 178.14, 122.82, 165.99,
            210.11, 255.05, 203.08, 248.95, 294.81, 340.33, 287.7, 331.75, 14.85, 57.0, 0.77,
            41.42, 81.68, 121.85, 64.73, 105.64, 147.31, 189.89, 135.9, 180.36, 225.57, 271.28,
            219.67, 265.43, 310.74, 355.33, 301.49, 344.22, 26.02, 67.04, 9.97, 50.16, 90.39,
            130.96, 74.61,
        ],
        vec![
            240.97, 96.3, 311.11, 79.06, 292.5, 145.24, 357.36, 122.83, 334.27, 185.7, 37.34,
            163.21, 15.89, 229.26, 83.35, 211.9, 67.19, 282.81, 138.52, 267.86, 123.01, 337.58,
            191.46, 318.41, 170.9, 22.83, 234.39, 359.58, 211.07, 62.86, 275.15, 41.88, 255.53,
            109.9, 324.88, 94.12, 309.8, 165.47, 20.89, 149.63, 3.94, 217.55, 70.44, 196.48, 48.24,
            259.72, 111.12, 236.49, 88.46, 300.98, 154.19, 281.92, 136.54, 351.72, 207.29, 336.79,
            192.39, 47.65, 262.36, 30.2, 243.52, 96.15, 308.19, 73.61, 285.03, 136.48, 348.18,
            114.13,
        ],
        vec![
            123.61, 322.02, 161.15, 310.63, 152.3, 355.62, 200.56, 355.99, 202.78, 49.61, 255.85,
            50.19, 253.67, 95.48, 295.82, 84.29, 282.76, 120.82, 318.77, 106.17, 304.82, 144.33,
            345.07, 136.63, 340.6, 186.07, 32.55, 188.7, 35.37, 241.22, 85.71, 237.8, 79.01,
            278.87, 117.75, 265.28, 103.26, 301.25, 139.55, 287.75, 127.69, 329.0, 171.95, 325.81,
            171.73, 18.44, 225.32, 21.02, 226.39, 70.25, 272.43, 62.34, 261.77, 100.38, 298.49,
            85.71, 283.78, 122.29, 321.57, 111.26, 313.18, 156.78, 1.95, 157.52, 4.36, 211.13,
            57.23, 211.33,
        ],
        vec![
            226.19, 157.61, 88.69, 343.64, 273.8, 203.49, 132.78, 26.07, 314.9, 243.72, 172.69,
            66.25, 355.9, 286.02, 216.62, 111.97, 43.37, 334.98, 266.66, 162.53, 93.83, 24.75,
            315.21, 209.49, 139.02, 68.18, 357.09, 250.19, 179.06, 108.12, 37.52, 291.65, 221.96,
            152.73, 83.93, 339.73, 271.39, 203.04, 134.53, 30.0, 320.74, 251.02, 180.81, 74.49,
            3.53, 292.39, 221.19, 114.42, 43.6, 333.16, 263.17, 157.96, 88.91, 20.24, 311.82,
            207.8, 139.4, 70.78, 1.79, 256.66, 186.75, 116.37, 45.6, 298.86, 227.68, 156.51, 85.52,
            339.13,
        ],
        vec![
            60.76, 250.83, 80.73, 259.1, 88.54, 277.75, 106.75, 284.29, 113.07, 301.84, 130.69,
            308.36, 137.55, 326.97, 156.63, 335.19, 165.25, 355.42, 185.62, 4.45, 194.46, 24.28,
            213.88, 31.91, 221.03, 49.97, 238.79, 56.24, 245.03, 73.92, 262.98, 80.94, 270.46,
            100.21, 290.17, 108.96, 299.15, 129.34, 319.44, 138.07, 327.81, 157.3, 346.56, 164.29,
            353.18, 181.97, 10.73, 188.24, 17.19, 206.33, 35.69, 213.99, 43.82, 233.85, 64.0,
            242.88, 73.04, 263.09, 92.96, 271.29, 100.69, 289.87, 118.84, 296.37, 125.14, 313.92,
            142.78, 320.48,
        ],
        vec![
            122.85, 64.85, 6.78, 234.56, 176.62, 119.02, 61.92, 291.23, 235.04, 178.87, 122.36,
            351.18, 293.62, 235.7, 177.62, 45.41, 347.4, 289.47, 231.56, 99.47, 41.44, 343.35,
            285.3, 153.33, 95.91, 39.02, 342.64, 212.38, 156.12, 99.41, 42.14, 270.29, 212.29,
            154.2, 96.14, 324.03, 266.11, 208.19, 150.21, 18.01, 319.92, 261.94, 204.24, 72.88,
            16.21, 319.96, 263.83, 133.29, 76.37, 18.91, 321.05, 188.86, 130.77, 72.75, 14.8,
            242.75, 184.81, 126.8, 68.72, 296.52, 238.61, 181.08, 124.07, 353.46, 297.3, 241.1,
            184.51, 53.24,
        ],
        vec![
            345.59, 191.3, 36.12, 191.9, 33.81, 233.76, 71.58, 219.64, 54.22, 248.73, 84.42,
            234.26, 74.03, 275.77, 119.18, 276.13, 121.78, 327.96, 174.29, 332.58, 177.99, 22.37,
            225.32, 18.73, 217.87, 54.88, 250.11, 36.72, 231.56, 67.95, 266.4, 59.18, 261.61,
            105.57, 310.7, 108.83, 315.11, 161.38, 7.25, 164.53, 8.4, 210.71, 51.13, 201.65, 37.9,
            232.68, 67.08, 214.63, 51.79, 251.07, 92.39, 247.68, 92.14, 297.61, 143.71, 302.27,
            148.42, 354.02, 198.66, 354.2, 195.81, 35.43, 232.9, 20.7, 215.17, 49.8, 245.76, 35.95,
        ],
        vec![
            46.4, 3.08, 319.07, 163.6, 117.76, 70.98, 23.39, 224.61, 176.1, 127.58, 79.35, 281.1,
            234.24, 188.31, 143.35, 348.68, 305.3, 262.37, 219.55, 65.93, 22.37, 338.05, 292.8,
            135.99, 88.88, 41.03, 352.68, 193.54, 145.1, 97.06, 49.69, 252.59, 207.03, 162.42,
            118.64, 324.89, 282.04, 239.17, 195.97, 41.55, 356.88, 311.26, 264.68, 106.67, 58.6,
            10.14, 321.59, 162.67, 114.87, 67.81, 21.67, 225.89, 181.63, 138.11, 95.11, 301.7,
            258.75, 215.33, 171.2, 15.57, 329.58, 282.66, 234.95, 76.1, 27.57, 339.07, 290.92,
            132.79,
        ],
        vec![
            301.72, 347.12, 31.84, 338.16, 21.04, 62.98, 104.12, 47.12, 87.34, 127.54, 168.03,
            111.57, 153.43, 196.22, 239.98, 187.1, 232.45, 278.23, 324.14, 272.31, 317.47, 1.86,
            45.34, 350.32, 31.93, 72.81, 113.18, 55.82, 96.1, 136.79, 178.14, 122.82, 165.99,
            210.11, 255.05, 203.08, 248.95, 294.81, 340.33, 287.7, 331.75, 14.85, 57.0, 0.77,
            41.42, 81.68, 121.85, 64.73, 105.64, 147.31, 189.89, 135.9, 180.36, 225.57, 271.28,
            219.67, 265.43, 310.74, 355.33, 301.49, 344.22, 26.02, 67.04, 9.97, 50.16, 90.39,
            130.96, 74.61,
        ],
        vec![
            196.16, 329.68, 102.7, 150.59, 282.23, 53.16, 183.49, 228.9, 358.54, 128.16, 258.01,
            303.82, 74.69, 206.26, 338.56, 27.05, 160.54, 294.35, 68.26, 117.54, 250.89, 23.66,
            155.74, 202.64, 333.32, 103.45, 233.21, 278.35, 48.03, 178.02, 308.51, 355.19, 127.04,
            259.6, 32.78, 81.96, 215.84, 349.71, 123.33, 172.01, 304.52, 76.32, 207.41, 253.4,
            23.36, 153.03, 282.64, 327.95, 98.11, 228.84, 0.25, 47.92, 180.73, 314.11, 87.88,
            137.32, 271.12, 44.58, 177.49, 225.28, 356.8, 127.62, 257.86, 303.22, 72.84, 202.49,
            332.39, 18.29,
        ],
        vec![
            289.04, 228.8, 169.11, 35.17, 337.56, 281.37, 226.59, 97.77, 44.62, 351.49, 297.86,
            168.08, 112.03, 54.54, 355.81, 221.07, 160.87, 100.38, 39.8, 264.25, 204.19, 144.8,
            86.4, 314.21, 258.58, 204.27, 150.84, 22.66, 329.4, 275.42, 220.25, 88.51, 30.51,
            331.4, 271.51, 136.05, 75.5, 14.96, 314.63, 179.68, 120.63, 62.71, 6.2, 236.0, 182.09,
            128.86, 75.78, 307.2, 252.8, 197.08, 139.9, 6.31, 306.86, 246.77, 186.31, 50.62,
            350.14, 289.97, 230.4, 96.63, 39.24, 343.28, 288.71, 160.01, 106.9, 53.73, 359.97,
            229.98,
        ],
        vec![
            237.98, 274.44, 309.51, 284.5, 315.19, 343.29, 8.96, 334.7, 357.59, 20.44, 44.16,
            11.53, 39.38, 69.84, 102.73, 79.53, 115.89, 153.09, 190.53, 169.45, 205.44, 239.8,
            272.01, 243.59, 270.7, 295.59, 318.95, 283.6, 306.68, 331.0, 357.33, 328.09, 359.52,
            33.25, 68.79, 47.45, 84.82, 122.16, 158.86, 136.19, 169.77, 201.04, 229.71, 197.78,
            221.98, 245.01, 267.78, 233.12, 258.13, 285.42, 315.29, 289.56, 324.05, 0.13, 37.2,
            16.54, 53.7, 89.98, 124.76, 99.39, 129.67, 157.35, 182.68, 148.2, 171.02, 193.95,
            217.9, 185.62,
        ],
        vec![
            226.19, 157.61, 88.69, 343.64, 273.8, 203.49, 132.78, 26.07, 314.9, 243.72, 172.69,
            66.25, 355.9, 286.02, 216.62, 111.97, 43.37, 334.98, 266.66, 162.53, 93.83, 24.75,
            315.21, 209.49, 139.02, 68.18, 357.09, 250.19, 179.06, 108.12, 37.52, 291.65, 221.96,
            152.73, 83.93, 339.73, 271.39, 203.04, 134.53, 30.0, 320.74, 251.02, 180.81, 74.49,
            3.53, 292.39, 221.19, 114.42, 43.6, 333.16, 263.17, 157.96, 88.91, 20.24, 311.82,
            207.8, 139.4, 70.78, 1.79, 256.66, 186.75, 116.37, 45.6, 298.86, 227.68, 156.51, 85.52,
            339.13,
        ],
        vec![
            271.27, 108.58, 310.94, 108.48, 334.36, 168.68, 0.17, 123.59, 1.16, 207.19, 37.17,
            143.93, 2.51, 247.07, 91.17, 201.7, 55.59, 310.16, 161.92, 273.63, 123.21, 14.77,
            228.6, 336.46, 172.71, 39.11, 268.31, 18.48, 206.55, 42.07, 274.61, 59.35, 257.12,
            93.45, 318.25, 121.8, 326.61, 164.31, 24.36, 190.23, 35.78, 229.34, 73.68, 229.82,
            83.51, 273.92, 102.44, 220.62, 101.66, 314.77, 148.61, 261.85, 139.58, 15.87, 216.2,
            330.63, 204.04, 86.4, 287.05, 37.27, 254.19, 137.89, 340.19, 83.72, 275.58, 133.17,
            8.44, 123.82,
        ],
        vec![
            88.22, 307.83, 165.88, 297.51, 150.72, 1.11, 208.86, 330.41, 175.16, 19.86, 225.5,
            348.81, 198.93, 51.89, 267.53, 41.16, 260.66, 121.11, 341.82, 117.84, 336.92, 194.18,
            49.07, 176.95, 26.26, 233.17, 78.43, 198.79, 43.75, 250.03, 98.51, 225.49, 79.52,
            296.08, 154.66, 290.38, 151.01, 11.62, 231.51, 5.73, 222.13, 75.97, 286.99, 51.05,
            257.22, 102.12, 306.73, 67.84, 274.89, 124.39, 336.71, 107.53, 324.94, 184.13, 44.43,
            180.92, 41.32, 260.73, 118.46, 249.69, 102.45, 312.38, 159.77, 281.08, 125.75, 330.54,
            176.43, 300.11,
        ],
        vec![
            240.97, 96.3, 311.11, 79.06, 292.5, 145.24, 357.36, 122.83, 334.27, 185.7, 37.34,
            163.21, 15.89, 229.26, 83.35, 211.9, 67.19, 282.81, 138.52, 267.86, 123.01, 337.58,
            191.46, 318.41, 170.9, 22.83, 234.39, 359.58, 211.07, 62.86, 275.15, 41.88, 255.53,
            109.9, 324.88, 94.12, 309.8, 165.47, 20.89, 149.63, 3.94, 217.55, 70.44, 196.48, 48.24,
            259.72, 111.12, 236.49, 88.46, 300.98, 154.19, 281.92, 136.54, 351.72, 207.29, 336.79,
            192.39, 47.65, 262.36, 30.2, 243.52, 96.15, 308.19, 73.61, 285.03, 136.48, 348.18,
            114.13,
        ],
    ];
    #[expect(
        clippy::approx_constant,
        reason = "NAVO node factors are tabulated data with fixed precision"
    )]
    // Dimensionless nodal factors share the same constituent and year order.
    let node_factors = vec![
        vec![
            1.155, 1.1324, 1.0972, 1.0504, 0.9949, 0.9359, 0.8815, 0.8421, 0.8268, 0.8396, 0.8771,
            0.9305, 0.9895, 1.0456, 1.0934, 1.1297, 1.1534, 1.1643, 1.1624, 1.1477, 1.1203, 1.0804,
            1.0298, 0.972, 0.9137, 0.864, 0.8329, 0.8284, 0.8516, 0.8964, 0.9532, 1.012, 1.0653,
            1.1089, 1.1404, 1.1592, 1.1651, 1.1583, 1.1386, 1.1062, 1.0619, 1.008, 0.9491, 0.8928,
            0.8492, 0.8278, 0.8343, 0.8669, 0.9176, 0.9761, 1.0336, 1.0836, 1.1226, 1.1492, 1.163,
            1.164, 1.1522, 1.1276, 1.0904, 1.0419, 0.9854, 0.9265, 0.8739, 0.8378, 0.8269, 0.8441,
            0.8849, 0.9399,
        ],
        vec![
            1.1052, 1.0884, 1.0627, 1.0294, 0.991, 0.9514, 0.9161, 0.8912, 0.8817, 0.8897, 0.9133,
            0.9479, 0.9873, 1.026, 1.06, 1.0864, 1.104, 1.1122, 1.1108, 1.0998, 1.0795, 1.0507,
            1.015, 0.9755, 0.9369, 0.905, 0.8855, 0.8827, 0.8972, 0.9257, 0.9629, 1.0027, 1.0399,
            1.0712, 1.0943, 1.1083, 1.1128, 1.1077, 1.093, 1.0693, 1.0375, 0.9999, 0.9602, 0.9234,
            0.8957, 0.8824, 0.8864, 0.9068, 0.9394, 0.9782, 1.0176, 1.0529, 1.0812, 1.1008, 1.1112,
            1.1119, 1.1031, 1.0849, 1.0578, 1.0235, 0.9845, 0.9453, 0.9113, 0.8886, 0.8818, 0.8925,
            0.9183, 0.9541,
        ],
        vec![
            1.2888, 1.2313, 1.1495, 1.0538, 0.9566, 0.8697, 0.8026, 0.761, 0.7462, 0.7585, 0.7977,
            0.8626, 0.948, 1.0447, 1.1411, 1.2247, 1.2847, 1.314, 1.3089, 1.2699, 1.202, 1.1135,
            1.0157, 0.921, 0.8409, 0.7834, 0.7521, 0.7478, 0.7705, 0.8199, 0.8936, 0.9848, 1.0828,
            1.1755, 1.2511, 1.3, 1.3162, 1.2977, 1.2467, 1.1695, 1.0761, 0.9781, 0.8878, 0.8156,
            0.768, 0.7472, 0.7534, 0.7865, 0.8458, 0.9272, 1.0225, 1.1201, 1.2075, 1.2736, 1.3103,
            1.3131, 1.2815, 1.2195, 1.1347, 1.0379, 0.9415, 0.8573, 0.7941, 0.7567, 0.7464, 0.763,
            0.8065, 0.8751,
        ],
        vec![
            0.8831, 0.6623, 1.122, 1.2746, 1.015, 0.8055, 0.9886, 1.179, 1.1703, 0.9946, 0.8452,
            1.0012, 1.2407, 1.1589, 0.7443, 0.8102, 1.2664, 1.2492, 0.7484, 0.7453, 1.2196, 1.2498,
            0.8975, 0.7985, 1.0789, 1.2102, 1.1077, 0.9196, 0.8915, 1.0966, 1.2402, 1.0587, 0.7049,
            0.9429, 1.3097, 1.1554, 0.6393, 0.8671, 1.2911, 1.1868, 0.7787, 0.8482, 1.1647, 1.2047,
            1.0215, 0.878, 0.9704, 1.1656, 1.204, 0.9582, 0.7337, 1.065, 1.3148, 1.0392, 0.5914,
            1.0009, 1.3288, 1.0909, 0.6859, 0.9409, 1.2309, 1.1616, 0.9271, 0.8837, 1.059, 1.1994,
            1.1385, 0.8768,
        ],
        vec![
            1.9909, 2.1825, 1.5072, 0.9987, 1.5402, 1.7807, 1.4297, 0.8695, 0.8719, 1.3637, 1.6606,
            1.4722, 0.9663, 1.3242, 2.0508, 2.035, 1.2909, 1.3641, 2.1506, 2.1303, 1.3325, 1.1549,
            1.779, 1.8323, 1.2847, 0.7916, 1.085, 1.49, 1.5626, 1.2148, 0.8804, 1.4839, 2.0511,
            1.835, 1.1273, 1.5657, 2.2502, 2.0159, 1.1805, 1.3818, 1.9709, 1.8157, 1.1232, 0.878,
            1.3201, 1.5575, 1.4048, 0.9652, 0.9344, 1.6115, 1.9812, 1.5935, 1.0584, 1.7583, 2.283,
            1.8465, 1.0994, 1.6269, 2.1025, 1.7335, 0.9911, 1.0897, 1.5305, 1.5594, 1.204, 0.7928,
            1.0825, 1.6896,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            0.9502, 0.9604, 0.9751, 0.9929, 1.0117, 1.0295, 1.044, 1.0537, 1.0573, 1.0543, 1.0452,
            1.031, 1.0134, 0.9946, 0.9767, 0.9616, 0.9509, 0.9457, 0.9466, 0.9535, 0.9656, 0.9818,
            1.0002, 1.0188, 1.0356, 1.0485, 1.0559, 1.0569, 1.0515, 1.0402, 1.0245, 1.0062, 0.9875,
            0.9704, 0.9568, 0.9482, 0.9454, 0.9486, 0.9576, 0.9715, 0.9887, 1.0075, 1.0257, 1.0411,
            1.052, 1.0571, 1.0556, 1.0477, 1.0345, 1.0176, 0.9989, 0.9805, 0.9646, 0.9529, 0.9464,
            0.9459, 0.9515, 0.9625, 0.9779, 0.9959, 1.0147, 1.0321, 1.046, 1.0547, 1.0573, 1.0532,
            1.0432, 1.0283,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            1.1702, 1.1428, 1.101, 1.047, 0.9849, 0.9207, 0.8629, 0.8216, 0.8057, 0.819, 0.8582,
            0.915, 0.9789, 1.0415, 1.0965, 1.1395, 1.1683, 1.1818, 1.1794, 1.1613, 1.1282, 1.0814,
            1.0237, 0.9598, 0.897, 0.8444, 0.8121, 0.8074, 0.8315, 0.8786, 0.9394, 1.0038, 1.064,
            1.1146, 1.1524, 1.1754, 1.1828, 1.1743, 1.1503, 1.1115, 1.0601, 0.9994, 0.9349, 0.8748,
            0.829, 0.8068, 0.8135, 0.8475, 0.9011, 0.9643, 1.0279, 1.085, 1.1309, 1.1631, 1.1801,
            1.1813, 1.1668, 1.137, 1.093, 1.0374, 0.9745, 0.9107, 0.8549, 0.8171, 0.8059, 0.8237,
            0.8665, 0.925,
        ],
        vec![
            1.7125, 1.5723, 1.3776, 1.1566, 0.9389, 0.7495, 0.6055, 0.5163, 0.4848, 0.511, 0.595,
            0.7342, 0.92, 1.136, 1.3579, 1.5563, 1.7025, 1.7748, 1.7621, 1.6661, 1.5019, 1.2937,
            1.0705, 0.8609, 0.6876, 0.5643, 0.4973, 0.4881, 0.5367, 0.6425, 0.8012, 1.0014, 1.2229,
            1.4389, 1.6203, 1.7402, 1.7802, 1.7343, 1.6095, 1.4247, 1.2074, 0.9866, 0.7887, 0.6334,
            0.5315, 0.4868, 0.5, 0.5711, 0.6981, 0.8745, 1.0859, 1.309, 1.515, 1.6752, 1.7657,
            1.7725, 1.6945, 1.5439, 1.343, 1.1205, 0.9059, 0.7229, 0.5873, 0.5073, 0.4851, 0.5207,
            0.6138, 0.7613,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.1702, 1.1428, 1.101, 1.047, 0.9849, 0.9207, 0.8629, 0.8216, 0.8057, 0.819, 0.8582,
            0.915, 0.9789, 1.0415, 1.0965, 1.1395, 1.1683, 1.1818, 1.1794, 1.1613, 1.1282, 1.0814,
            1.0237, 0.9598, 0.897, 0.8444, 0.8121, 0.8074, 0.8315, 0.8786, 0.9394, 1.0038, 1.064,
            1.1146, 1.1524, 1.1754, 1.1828, 1.1743, 1.1503, 1.1115, 1.0601, 0.9994, 0.9349, 0.8748,
            0.829, 0.8068, 0.8135, 0.8475, 0.9011, 0.9643, 1.0279, 1.085, 1.1309, 1.1631, 1.1801,
            1.1813, 1.1668, 1.137, 1.093, 1.0374, 0.9745, 0.9107, 0.8549, 0.8171, 0.8059, 0.8237,
            0.8665, 0.925,
        ],
        vec![
            1.1702, 1.1428, 1.101, 1.047, 0.9849, 0.9207, 0.8629, 0.8216, 0.8057, 0.819, 0.8582,
            0.915, 0.9789, 1.0415, 1.0965, 1.1395, 1.1683, 1.1818, 1.1794, 1.1613, 1.1282, 1.0814,
            1.0237, 0.9598, 0.897, 0.8444, 0.8121, 0.8074, 0.8315, 0.8786, 0.9394, 1.0038, 1.064,
            1.1146, 1.1524, 1.1754, 1.1828, 1.1743, 1.1503, 1.1115, 1.0601, 0.9994, 0.9349, 0.8748,
            0.829, 0.8068, 0.8135, 0.8475, 0.9011, 0.9643, 1.0279, 1.085, 1.1309, 1.1631, 1.1801,
            1.1813, 1.1668, 1.137, 1.093, 1.0374, 0.9745, 0.9107, 0.8549, 0.8171, 0.8059, 0.8237,
            0.8665, 0.925,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            1.1702, 1.1428, 1.101, 1.047, 0.9849, 0.9207, 0.8629, 0.8216, 0.8057, 0.819, 0.8582,
            0.915, 0.9789, 1.0415, 1.0965, 1.1395, 1.1683, 1.1818, 1.1794, 1.1613, 1.1282, 1.0814,
            1.0237, 0.9598, 0.897, 0.8444, 0.8121, 0.8074, 0.8315, 0.8786, 0.9394, 1.0038, 1.064,
            1.1146, 1.1524, 1.1754, 1.1828, 1.1743, 1.1503, 1.1115, 1.0601, 0.9994, 0.9349, 0.8748,
            0.829, 0.8068, 0.8135, 0.8475, 0.9011, 0.9643, 1.0279, 1.085, 1.1309, 1.1631, 1.1801,
            1.1813, 1.1668, 1.137, 1.093, 1.0374, 0.9745, 0.9107, 0.8549, 0.8171, 0.8059, 0.8237,
            0.8665, 0.925,
        ],
        vec![
            1.0681, 1.0595, 1.045, 1.0245, 0.9987, 0.97, 0.9428, 0.9229, 0.9151, 0.9216, 0.9406,
            0.9673, 0.9961, 1.0223, 1.0434, 1.0584, 1.0676, 1.0716, 1.0709, 1.0654, 1.0546, 1.0378,
            1.0151, 0.9877, 0.959, 0.9339, 0.9182, 0.9159, 0.9277, 0.9503, 0.9785, 1.0068, 1.0312,
            1.0499, 1.0626, 1.0697, 1.0719, 1.0694, 1.0619, 1.0488, 1.0297, 1.0049, 0.9765, 0.9485,
            0.9265, 0.9156, 0.9189, 0.9354, 0.9609, 0.9897, 1.0168, 1.0392, 1.0555, 1.066, 1.0711,
            1.0715, 1.0671, 1.0575, 1.0421, 1.0207, 0.9941, 0.9654, 0.939, 0.9207, 0.9152, 0.9239,
            0.9445, 0.972,
        ],
        vec![
            1.0323, 1.0313, 1.0276, 1.0197, 1.0065, 0.9889, 0.9703, 0.9556, 0.9497, 0.9546, 0.9687,
            0.9872, 1.005, 1.0187, 1.0271, 1.0311, 1.0323, 1.0324, 1.0324, 1.0321, 1.0303, 1.0252,
            1.0152, 1.0, 0.9816, 0.9639, 0.9521, 0.9503, 0.9592, 0.9756, 0.9944, 1.0109, 1.0226,
            1.0291, 1.0318, 1.0324, 1.0324, 1.0324, 1.0317, 1.0288, 1.0219, 1.0099, 0.9931, 0.9743,
            0.9583, 0.9501, 0.9526, 0.965, 0.9829, 1.0012, 1.016, 1.0256, 1.0305, 1.0322, 1.0324,
            1.0324, 1.0323, 1.0309, 1.0267, 1.0179, 1.0039, 0.9859, 0.9675, 0.954, 0.9498, 0.9564,
            0.9715, 0.9902,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            1.4164, 1.3412, 1.2322, 1.101, 0.9622, 0.8312, 0.7232, 0.6517, 0.6253, 0.6473, 0.715,
            0.82, 0.9495, 1.0883, 1.2209, 1.3324, 1.4111, 1.449, 1.4424, 1.3918, 1.3024, 1.1834,
            1.0474, 0.9095, 0.7858, 0.6907, 0.6358, 0.6281, 0.6684, 0.7517, 0.868, 1.0032, 1.1413,
            1.2671, 1.3672, 1.431, 1.4518, 1.4279, 1.3614, 1.2591, 1.132, 0.9935, 0.8592, 0.7448,
            0.6642, 0.6271, 0.6382, 0.6961, 0.7936, 0.9188, 1.0571, 1.1924, 1.3097, 1.3966, 1.4443,
            1.4478, 1.4069, 1.3256, 1.2122, 1.0787, 0.9401, 0.8118, 0.709, 0.6442, 0.6256, 0.6552,
            0.7297, 0.8397,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            0.8826, 0.9063, 0.9405, 0.9817, 1.0254, 1.0665, 1.1005, 1.1229, 1.1312, 1.1243, 1.1031,
            1.07, 1.0293, 0.9857, 0.9441, 0.909, 0.8843, 0.8724, 0.8744, 0.8904, 0.9184, 0.9558,
            0.9986, 1.0419, 1.0808, 1.1107, 1.1279, 1.1304, 1.1177, 1.0915, 1.055, 1.0125, 0.9691,
            0.9295, 0.8981, 0.878, 0.8715, 0.879, 0.8999, 0.932, 0.972, 1.0155, 1.0577, 1.0937,
            1.119, 1.1307, 1.1272, 1.109, 1.0783, 1.039, 0.9955, 0.953, 0.9162, 0.8888, 0.8738,
            0.8727, 0.8856, 0.9111, 0.9468, 0.9887, 1.0323, 1.0726, 1.1049, 1.1253, 1.1312, 1.1218,
            1.0984, 1.0639,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            0.6696, 0.6731, 0.6793, 0.6872, 0.6961, 0.705, 0.7128, 0.7187, 0.7222, 0.7228, 0.7207,
            0.7159, 0.709, 0.7007, 0.6919, 0.6838, 0.6771, 0.6728, 0.6714, 0.673, 0.6776, 0.6845,
            0.6929, 0.7019, 0.7105, 0.7177, 0.7227, 0.7252, 0.7248, 0.7216, 0.7159, 0.7084, 0.6999,
            0.6912, 0.6835, 0.6776, 0.6743, 0.6741, 0.6769, 0.6824, 0.69, 0.6987, 0.7077, 0.7158,
            0.7223, 0.7265, 0.7279, 0.7264, 0.7222, 0.7158, 0.7078, 0.6991, 0.6907, 0.6835, 0.6786,
            0.6764, 0.6773, 0.6812, 0.6876, 0.6957, 0.7047, 0.7134, 0.721, 0.7267, 0.7299, 0.7302,
            0.7277, 0.7226,
        ],
        vec![
            1.7925, 1.7341, 1.3393, 1.0068, 0.9669, 0.8897, 0.6575, 0.4185, 0.3949, 0.5646, 0.7266,
            0.7753, 0.7871, 1.0713, 1.4984, 1.6677, 1.5771, 1.6627, 1.8922, 1.7991, 1.4033, 1.1684,
            1.1567, 0.9982, 0.6765, 0.4367, 0.4677, 0.5891, 0.6497, 0.6209, 0.6613, 1.0011, 1.3812,
            1.496, 1.4623, 1.6854, 1.944, 1.8209, 1.4646, 1.3462, 1.3397, 1.0971, 0.713, 0.5172,
            0.5671, 0.6105, 0.5706, 0.4901, 0.5853, 0.9344, 1.2392, 1.3041, 1.3492, 1.6836, 1.943,
            1.7996, 1.5254, 1.5242, 1.5037, 1.1836, 0.7799, 0.65, 0.6779, 0.6261, 0.4952, 0.4016,
            0.5564, 0.8675,
        ],
        vec![
            1.2246, 1.2284, 1.2329, 1.2376, 1.2419, 1.2454, 1.2476, 1.2483, 1.2475, 1.2452, 1.2416,
            1.2372, 1.2324, 1.2278, 1.2239, 1.2211, 1.2197, 1.22, 1.2219, 1.225, 1.2292, 1.2338,
            1.2384, 1.2425, 1.2455, 1.2471, 1.2472, 1.2457, 1.2429, 1.2389, 1.2342, 1.2295, 1.2251,
            1.2216, 1.2193, 1.2187, 1.2196, 1.222, 1.2257, 1.2301, 1.2348, 1.2392, 1.2429, 1.2453,
            1.2463, 1.2458, 1.2437, 1.2403, 1.236, 1.2312, 1.2265, 1.2225, 1.2195, 1.2178, 1.2178,
            1.2194, 1.2224, 1.2264, 1.231, 1.2356, 1.2398, 1.243, 1.2449, 1.2453, 1.2441, 1.2414,
            1.2376, 1.233,
        ],
        vec![
            1.4164, 1.3412, 1.2322, 1.101, 0.9622, 0.8312, 0.7232, 0.6517, 0.6253, 0.6473, 0.715,
            0.82, 0.9495, 1.0883, 1.2209, 1.3324, 1.4111, 1.449, 1.4424, 1.3918, 1.3024, 1.1834,
            1.0474, 0.9095, 0.7858, 0.6907, 0.6358, 0.6281, 0.6684, 0.7517, 0.868, 1.0032, 1.1413,
            1.2671, 1.3672, 1.431, 1.4518, 1.4279, 1.3614, 1.2591, 1.132, 0.9935, 0.8592, 0.7448,
            0.6642, 0.6271, 0.6382, 0.6961, 0.7936, 0.9188, 1.0571, 1.1924, 1.3097, 1.3966, 1.4443,
            1.4478, 1.4069, 1.3256, 1.2122, 1.0787, 0.9401, 0.8118, 0.709, 0.6442, 0.6256, 0.6552,
            0.7297, 0.8397,
        ],
        vec![
            1.0323, 1.0313, 1.0276, 1.0197, 1.0065, 0.9889, 0.9703, 0.9556, 0.9497, 0.9546, 0.9687,
            0.9872, 1.005, 1.0187, 1.0271, 1.0311, 1.0323, 1.0324, 1.0324, 1.0321, 1.0303, 1.0252,
            1.0152, 1.0, 0.9816, 0.9639, 0.9521, 0.9503, 0.9592, 0.9756, 0.9944, 1.0109, 1.0226,
            1.0291, 1.0318, 1.0324, 1.0324, 1.0324, 1.0317, 1.0288, 1.0219, 1.0099, 0.9931, 0.9743,
            0.9583, 0.9501, 0.9526, 0.965, 0.9829, 1.0012, 1.016, 1.0256, 1.0305, 1.0322, 1.0324,
            1.0324, 1.0323, 1.0309, 1.0267, 1.0179, 1.0039, 0.9859, 0.9675, 0.954, 0.9498, 0.9564,
            0.9715, 0.9902,
        ],
        vec![
            1.2039, 1.1666, 1.1115, 1.0438, 0.9715, 0.904, 0.8501, 0.8159, 0.8037, 0.8139, 0.8461,
            0.8983, 0.9649, 1.0372, 1.1057, 1.1623, 1.2013, 1.2198, 1.2166, 1.1918, 1.1472, 1.0865,
            1.0159, 0.9442, 0.881, 0.8344, 0.8086, 0.805, 0.8238, 0.8641, 0.9228, 0.9929, 1.0647,
            1.1293, 1.1796, 1.211, 1.2211, 1.2095, 1.1767, 1.1253, 1.0599, 0.9878, 0.9183, 0.8606,
            0.8218, 0.8045, 0.8096, 0.837, 0.885, 0.949, 1.021, 1.0911, 1.1508, 1.1941, 1.2175,
            1.2192, 1.1992, 1.1589, 1.1013, 1.0322, 0.96, 0.8942, 0.8432, 0.8124, 0.8039, 0.8176,
            0.8532, 0.9083,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            1.1052, 1.0884, 1.0627, 1.0294, 0.991, 0.9514, 0.9161, 0.8912, 0.8817, 0.8897, 0.9133,
            0.9479, 0.9873, 1.026, 1.06, 1.0864, 1.104, 1.1122, 1.1108, 1.0998, 1.0795, 1.0507,
            1.015, 0.9755, 0.9369, 0.905, 0.8855, 0.8827, 0.8972, 0.9257, 0.9629, 1.0027, 1.0399,
            1.0712, 1.0943, 1.1083, 1.1128, 1.1077, 1.093, 1.0693, 1.0375, 0.9999, 0.9602, 0.9234,
            0.8957, 0.8824, 0.8864, 0.9068, 0.9394, 0.9782, 1.0176, 1.0529, 1.0812, 1.1008, 1.1112,
            1.1119, 1.1031, 1.0849, 1.0578, 1.0235, 0.9845, 0.9453, 0.9113, 0.8886, 0.8818, 0.8925,
            0.9183, 0.9541,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            0.9977, 1.0038, 1.0105, 1.0148, 1.0143, 1.0082, 0.9986, 0.9895, 0.9856, 0.9889, 0.9976,
            1.0074, 1.0139, 1.015, 1.0111, 1.0045, 0.9982, 0.9947, 0.9954, 0.9999, 1.0065, 1.0126,
            1.0153, 1.0125, 1.0047, 0.9947, 0.9872, 0.986, 0.9918, 1.0016, 1.0105, 1.015, 1.014,
            1.0087, 1.0018, 0.9964, 0.9945, 0.9967, 1.0023, 1.0091, 1.0142, 1.0149, 1.01, 1.0009,
            0.9913, 0.9859, 0.9876, 0.9954, 1.0054, 1.0129, 1.0153, 1.0123, 1.006, 0.9994, 0.9952,
            0.9948, 0.9986, 1.0049, 1.0115, 1.0151, 1.0137, 1.0068, 0.9969, 0.9884, 0.9857, 0.99,
            0.9993, 1.0088,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            1.1762, 1.1454, 1.0996, 1.0424, 0.9792, 0.9163, 0.8617, 0.8238, 0.8094, 0.8214, 0.8574,
            0.9108, 0.9732, 1.0368, 1.0947, 1.1417, 1.1741, 1.1895, 1.1868, 1.1662, 1.1292, 1.0786,
            1.0184, 0.9543, 0.8937, 0.8446, 0.8152, 0.811, 0.8328, 0.8764, 0.9343, 0.9982, 1.0602,
            1.1144, 1.1561, 1.1822, 1.1906, 1.1809, 1.1537, 1.111, 1.0561, 0.9937, 0.93, 0.8728,
            0.8305, 0.8104, 0.8164, 0.8475, 0.8976, 0.9587, 1.0227, 1.0825, 1.1323, 1.1682, 1.1876,
            1.189, 1.1724, 1.1389, 1.091, 1.0325, 0.9688, 0.9067, 0.8542, 0.8197, 0.8096, 0.8257,
            0.865, 0.9205,
        ],
        vec![
            1.21, 1.1743, 1.121, 1.0541, 0.9793, 0.9041, 0.8379, 0.7912, 0.7734, 0.7883, 0.8326,
            0.8975, 0.9723, 1.0475, 1.1154, 1.1701, 1.2075, 1.2253, 1.2222, 1.1984, 1.1555, 1.0965,
            1.0258, 0.9497, 0.8768, 0.817, 0.7806, 0.7753, 0.8024, 0.8558, 0.9258, 1.0019, 1.075,
            1.1383, 1.1868, 1.2169, 1.2266, 1.2154, 1.184, 1.1343, 1.0702, 0.9966, 0.9206, 0.8514,
            0.7995, 0.7746, 0.7822, 0.8205, 0.8816, 0.955, 1.0309, 1.1011, 1.1591, 1.2007, 1.2231,
            1.2247, 1.2055, 1.1668, 1.111, 1.0424, 0.967, 0.8926, 0.8287, 0.7862, 0.7736, 0.7936,
            0.8419, 0.9092,
        ],
        vec![
            1.155, 1.1324, 1.0972, 1.0504, 0.9949, 0.9359, 0.8815, 0.8421, 0.8268, 0.8396, 0.8771,
            0.9305, 0.9895, 1.0456, 1.0934, 1.1297, 1.1534, 1.1643, 1.1624, 1.1477, 1.1203, 1.0804,
            1.0298, 0.972, 0.9137, 0.864, 0.8329, 0.8284, 0.8516, 0.8964, 0.9532, 1.012, 1.0653,
            1.1089, 1.1404, 1.1592, 1.1651, 1.1583, 1.1386, 1.1062, 1.0619, 1.008, 0.9491, 0.8928,
            0.8492, 0.8278, 0.8343, 0.8669, 0.9176, 0.9761, 1.0336, 1.0836, 1.1226, 1.1492, 1.163,
            1.164, 1.1522, 1.1276, 1.0904, 1.0419, 0.9854, 0.9265, 0.8739, 0.8378, 0.8269, 0.8441,
            0.8849, 0.9399,
        ],
        vec![
            0.9458, 0.9774, 1.0136, 1.0397, 1.0464, 1.0329, 1.0077, 0.9848, 0.9779, 0.9913, 1.0172,
            1.0411, 1.0495, 1.0367, 1.006, 0.9689, 0.9408, 0.9341, 0.9515, 0.9841, 1.0171, 1.0372,
            1.0375, 1.0202, 0.9955, 0.9782, 0.9794, 0.9999, 1.0288, 1.051, 1.0545, 1.0359, 1.0013,
            0.9639, 0.9395, 0.9383, 0.9594, 0.9915, 1.0198, 1.033, 1.027, 1.0066, 0.9836, 0.9725,
            0.9818, 1.0084, 1.0392, 1.0588, 1.0572, 1.0336, 0.9964, 0.9606, 0.9411, 0.9454, 0.9691,
            0.9992, 1.0217, 1.0274, 1.0153, 0.9925, 0.9723, 0.9681, 0.9851, 1.0166, 1.0478, 1.0641,
            1.0575, 1.0297,
        ],
        vec![
            0.9803, 0.9844, 0.9904, 0.9974, 1.0046, 1.0114, 1.0168, 1.0204, 1.0217, 1.0206, 1.0172,
            1.0119, 1.0053, 0.998, 0.991, 0.9849, 0.9806, 0.9785, 0.9788, 0.9816, 0.9865, 0.993,
            1.0002, 1.0074, 1.0137, 1.0184, 1.0212, 1.0216, 1.0196, 1.0154, 1.0095, 1.0025, 0.9952,
            0.9885, 0.983, 0.9795, 0.9783, 0.9796, 0.9833, 0.9889, 0.9957, 1.003, 1.0099, 1.0157,
            1.0198, 1.0216, 1.0211, 1.0182, 1.0133, 1.0069, 0.9997, 0.9925, 0.9862, 0.9814, 0.9787,
            0.9785, 0.9808, 0.9853, 0.9914, 0.9985, 1.0058, 1.0124, 1.0175, 1.0208, 1.0217, 1.0202,
            1.0165, 1.0109,
        ],
        vec![
            1.4281, 1.3523, 1.2424, 1.1102, 0.9702, 0.8381, 0.7293, 0.6571, 0.6305, 0.6526, 0.7209,
            0.8269, 0.9574, 1.0974, 1.231, 1.3435, 1.4228, 1.4611, 1.4544, 1.4033, 1.3132, 1.1933,
            1.0561, 0.9171, 0.7923, 0.6964, 0.6411, 0.6333, 0.674, 0.758, 0.8752, 1.0115, 1.1508,
            1.2777, 1.3786, 1.4428, 1.4639, 1.4397, 1.3727, 1.2696, 1.1414, 1.0018, 0.8663, 0.7509,
            0.6697, 0.6323, 0.6435, 0.7019, 0.8002, 0.9264, 1.0659, 1.2023, 1.3205, 1.4082, 1.4563,
            1.4598, 1.4186, 1.3366, 1.2223, 1.0877, 0.9479, 0.8186, 0.7149, 0.6496, 0.6308, 0.6607,
            0.7357, 0.8466,
        ],
        vec![
            1.427, 1.3446, 1.2399, 1.1172, 0.9763, 0.8337, 0.723, 0.6612, 0.6362, 0.6475, 0.7149,
            0.8319, 0.9649, 1.0955, 1.2236, 1.3426, 1.4298, 1.4655, 1.4494, 1.3959, 1.3142, 1.2015,
            1.0594, 0.9108, 0.7884, 0.7027, 0.6452, 0.6263, 0.6697, 0.7648, 0.8805, 1.0067, 1.1449,
            1.2807, 1.3863, 1.4437, 1.4564, 1.4344, 1.3771, 1.2772, 1.141, 0.9947, 0.8654, 0.7587,
            0.6717, 0.6242, 0.6414, 0.7095, 0.8026, 0.9198, 1.0627, 1.2086, 1.3271, 1.4054, 1.4482,
            1.458, 1.4253, 1.3419, 1.2183, 1.0811, 0.9503, 0.8268, 0.7145, 0.6414, 0.631, 0.6681,
            0.735, 0.8394,
        ],
        vec![
            1.7125, 1.5723, 1.3776, 1.1566, 0.9389, 0.7495, 0.6055, 0.5163, 0.4848, 0.511, 0.595,
            0.7342, 0.92, 1.136, 1.3579, 1.5563, 1.7025, 1.7748, 1.7621, 1.6661, 1.5019, 1.2937,
            1.0705, 0.8609, 0.6876, 0.5643, 0.4973, 0.4881, 0.5367, 0.6425, 0.8012, 1.0014, 1.2229,
            1.4389, 1.6203, 1.7402, 1.7802, 1.7343, 1.6095, 1.4247, 1.2074, 0.9866, 0.7887, 0.6334,
            0.5315, 0.4868, 0.5, 0.5711, 0.6981, 0.8745, 1.0859, 1.309, 1.515, 1.6752, 1.7657,
            1.7725, 1.6945, 1.5439, 1.343, 1.1205, 0.9059, 0.7229, 0.5873, 0.5073, 0.4851, 0.5207,
            0.6138, 0.7613,
        ],
        vec![
            1.7385, 1.6305, 1.3609, 1.1127, 0.9651, 0.8062, 0.6116, 0.4655, 0.4452, 0.5319, 0.6505,
            0.7564, 0.8744, 1.1073, 1.4133, 1.6055, 1.6569, 1.7247, 1.8002, 1.7067, 1.4643, 1.2643,
            1.1222, 0.9127, 0.6614, 0.4999, 0.4861, 0.5417, 0.5915, 0.6335, 0.7393, 0.991, 1.291,
            1.4758, 1.5675, 1.7096, 1.8276, 1.7538, 1.5556, 1.4122, 1.2747, 1.0252, 0.7406, 0.5784,
            0.5501, 0.5542, 0.5385, 0.5328, 0.6351, 0.8849, 1.1566, 1.3273, 1.4611, 1.6684, 1.8191,
            1.7697, 1.631, 1.5479, 1.4153, 1.14, 0.8498, 0.6941, 0.6288, 0.5659, 0.4932, 0.4649,
            0.5696, 0.7928,
        ],
        vec![
            0.8433, 0.8738, 0.9195, 0.9765, 1.0395, 1.1015, 1.1544, 1.1905, 1.204, 1.1927, 1.1586,
            1.1069, 1.0454, 0.9822, 0.9243, 0.8774, 0.8454, 0.8302, 0.8329, 0.8532, 0.8899, 0.9404,
            1.0005, 1.0641, 1.1235, 1.1707, 1.1986, 1.2025, 1.182, 1.1403, 1.0838, 1.0206, 0.9587,
            0.9047, 0.8632, 0.8374, 0.8291, 0.8387, 0.8656, 0.908, 0.9628, 1.0251, 1.088, 1.1437,
            1.1841, 1.2031, 1.1974, 1.168, 1.1197, 1.0598, 0.9962, 0.9365, 0.8869, 0.8512, 0.8321,
            0.8307, 0.8471, 0.8802, 0.928, 0.9864, 1.0498, 1.1109, 1.1616, 1.1943, 1.2038, 1.1887,
            1.1512, 1.0974,
        ],
        vec![
            0.815, 0.8506, 0.9041, 0.9719, 1.0476, 1.123, 1.1881, 1.2327, 1.2495, 1.2355, 1.1932,
            1.1296, 1.0547, 0.9786, 0.9099, 0.8548, 0.8175, 0.7999, 0.803, 0.8265, 0.8694, 0.9289,
            1.0006, 1.0774, 1.15, 1.2082, 1.2428, 1.2477, 1.2222, 1.1706, 1.1014, 1.0248, 0.9507,
            0.8867, 0.8381, 0.8083, 0.7986, 0.8097, 0.8409, 0.8907, 0.9556, 1.0301, 1.1065, 1.1749,
            1.2249, 1.2484, 1.2413, 1.2049, 1.1453, 1.0721, 0.9954, 0.9243, 0.8658, 0.8243, 0.8021,
            0.8005, 0.8194, 0.8581, 0.9142, 0.9837, 1.0601, 1.1345, 1.1969, 1.2375, 1.2493, 1.2305,
            1.1841, 1.118,
        ],
        vec![
            1.2456, 1.1985, 1.1304, 1.0488, 0.964, 0.8867, 0.826, 0.788, 0.7744, 0.7857, 0.8215,
            0.8803, 0.9564, 1.041, 1.1233, 1.193, 1.2423, 1.266, 1.2619, 1.2302, 1.1743, 1.0999,
            1.0158, 0.9325, 0.8608, 0.8085, 0.7798, 0.7759, 0.7967, 0.8417, 0.9081, 0.9888, 1.0737,
            1.1522, 1.2149, 1.2547, 1.2678, 1.2528, 1.2112, 1.1472, 1.0679, 0.9829, 0.9029, 0.8378,
            0.7944, 0.7753, 0.781, 0.8114, 0.8652, 0.938, 1.0217, 1.1055, 1.1788, 1.2332, 1.2631,
            1.2653, 1.2397, 1.1888, 1.1179, 1.0351, 0.9507, 0.8755, 0.8183, 0.7841, 0.7746, 0.7898,
            0.8295, 0.8916,
        ],
        vec![
            1.2456, 1.1985, 1.1304, 1.0488, 0.964, 0.8867, 0.826, 0.788, 0.7744, 0.7857, 0.8215,
            0.8803, 0.9564, 1.041, 1.1233, 1.193, 1.2423, 1.266, 1.2619, 1.2302, 1.1743, 1.0999,
            1.0158, 0.9325, 0.8608, 0.8085, 0.7798, 0.7759, 0.7967, 0.8417, 0.9081, 0.9888, 1.0737,
            1.1522, 1.2149, 1.2547, 1.2678, 1.2528, 1.2112, 1.1472, 1.0679, 0.9829, 0.9029, 0.8378,
            0.7944, 0.7753, 0.781, 0.8114, 0.8652, 0.938, 1.0217, 1.1055, 1.1788, 1.2332, 1.2631,
            1.2653, 1.2397, 1.1888, 1.1179, 1.0351, 0.9507, 0.8755, 0.8183, 0.7841, 0.7746, 0.7898,
            0.8295, 0.8916,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.9661, 0.9734, 0.9837, 0.9958, 1.0083, 1.0198, 1.029, 1.0351, 1.0373, 1.0355, 1.0297,
            1.0207, 1.0094, 0.9969, 0.9847, 0.9742, 0.9667, 0.963, 0.9636, 0.9685, 0.9771, 0.9882,
            1.0006, 1.0129, 1.0237, 1.0318, 1.0364, 1.0371, 1.0337, 1.0266, 1.0165, 1.0046, 0.9921,
            0.9804, 0.9709, 0.9647, 0.9627, 0.965, 0.9714, 0.9811, 0.9929, 1.0055, 1.0173, 1.0272,
            1.034, 1.0371, 1.0362, 1.0313, 1.023, 1.0121, 0.9998, 0.9874, 0.9764, 0.9681, 0.9634,
            0.9631, 0.9671, 0.9749, 0.9855, 0.9978, 1.0102, 1.0214, 1.0302, 1.0357, 1.0373, 1.0348,
            1.0285, 1.019,
        ],
        vec![
            1.131, 1.1124, 1.0826, 1.042, 0.9925, 0.9387, 0.888, 0.8508, 0.8362, 0.8484, 0.8839,
            0.9337, 0.9877, 1.0378, 1.0793, 1.1101, 1.1297, 1.1386, 1.1371, 1.1251, 1.1022, 1.0682,
            1.0238, 0.9718, 0.9181, 0.8715, 0.8421, 0.8378, 0.8598, 0.902, 0.9546, 1.0079, 1.0551,
            1.0925, 1.119, 1.1344, 1.1393, 1.1337, 1.1175, 1.0903, 1.0521, 1.0044, 0.9508, 0.8986,
            0.8575, 0.8372, 0.8433, 0.8743, 0.9217, 0.9755, 1.0271, 1.0709, 1.1041, 1.1262, 1.1375,
            1.1383, 1.1287, 1.1083, 1.0768, 1.0346, 0.984, 0.93, 0.8808, 0.8467, 0.8363, 0.8527,
            0.8912, 0.9424,
        ],
        vec![
            1.155, 1.1324, 1.0972, 1.0504, 0.9949, 0.9359, 0.8815, 0.8421, 0.8268, 0.8396, 0.8771,
            0.9305, 0.9895, 1.0456, 1.0934, 1.1297, 1.1534, 1.1643, 1.1624, 1.1477, 1.1203, 1.0804,
            1.0298, 0.972, 0.9137, 0.864, 0.8329, 0.8284, 0.8516, 0.8964, 0.9532, 1.012, 1.0653,
            1.1089, 1.1404, 1.1592, 1.1651, 1.1583, 1.1386, 1.1062, 1.0619, 1.008, 0.9491, 0.8928,
            0.8492, 0.8278, 0.8343, 0.8669, 0.9176, 0.9761, 1.0336, 1.0836, 1.1226, 1.1492, 1.163,
            1.164, 1.1522, 1.1276, 1.0904, 1.0419, 0.9854, 0.9265, 0.8739, 0.8378, 0.8269, 0.8441,
            0.8849, 0.9399,
        ],
        vec![
            0.7807, 0.8791, 0.9258, 0.9581, 1.0577, 1.18, 1.2209, 1.1908, 1.1958, 1.2459, 1.2354,
            1.1349, 1.041, 1.0119, 0.9673, 0.8527, 0.7366, 0.716, 0.7768, 0.8342, 0.8556, 0.9033,
            1.0288, 1.1488, 1.1781, 1.1642, 1.2055, 1.2665, 1.2443, 1.1497, 1.0895, 1.0781, 1.0166,
            0.8817, 0.7691, 0.7525, 0.7812, 0.7907, 0.7911, 0.8572, 0.9969, 1.1047, 1.126, 1.1374,
            1.2115, 1.274, 1.2412, 1.1623, 1.138, 1.1361, 1.0573, 0.9153, 0.8199, 0.8034, 0.7918,
            0.7535, 0.7399, 0.8215, 0.9605, 1.0491, 1.0682, 1.1111, 1.2109, 1.2676, 1.2283, 1.1747,
            1.1834, 1.1824,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            1.2456, 1.1985, 1.1304, 1.0488, 0.964, 0.8867, 0.826, 0.788, 0.7744, 0.7857, 0.8215,
            0.8803, 0.9564, 1.041, 1.1233, 1.193, 1.2423, 1.266, 1.2619, 1.2302, 1.1743, 1.0999,
            1.0158, 0.9325, 0.8608, 0.8085, 0.7798, 0.7759, 0.7967, 0.8417, 0.9081, 0.9888, 1.0737,
            1.1522, 1.2149, 1.2547, 1.2678, 1.2528, 1.2112, 1.1472, 1.0679, 0.9829, 0.9029, 0.8378,
            0.7944, 0.7753, 0.781, 0.8114, 0.8652, 0.938, 1.0217, 1.1055, 1.1788, 1.2332, 1.2631,
            1.2653, 1.2397, 1.1888, 1.1179, 1.0351, 0.9507, 0.8755, 0.8183, 0.7841, 0.7746, 0.7898,
            0.8295, 0.8916,
        ],
        vec![
            0.8826, 0.9063, 0.9405, 0.9817, 1.0254, 1.0665, 1.1005, 1.1229, 1.1312, 1.1243, 1.1031,
            1.07, 1.0293, 0.9857, 0.9441, 0.909, 0.8843, 0.8724, 0.8744, 0.8904, 0.9184, 0.9558,
            0.9986, 1.0419, 1.0808, 1.1107, 1.1279, 1.1304, 1.1177, 1.0915, 1.055, 1.0125, 0.9691,
            0.9295, 0.8981, 0.878, 0.8715, 0.879, 0.8999, 0.932, 0.972, 1.0155, 1.0577, 1.0937,
            1.119, 1.1307, 1.1272, 1.109, 1.0783, 1.039, 0.9955, 0.953, 0.9162, 0.8888, 0.8738,
            0.8727, 0.8856, 0.9111, 0.9468, 0.9887, 1.0323, 1.0726, 1.1049, 1.1253, 1.1312, 1.1218,
            1.0984, 1.0639,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            1.1, 0.7937, 1.2682, 1.3368, 0.9784, 0.7142, 0.8166, 0.929, 0.9063, 0.7815, 0.6943,
            0.8813, 1.1866, 1.2064, 0.8361, 0.9666, 1.5732, 1.5815, 0.9444, 0.9169, 1.4321, 1.3747,
            0.9117, 0.7446, 0.9286, 0.9784, 0.8638, 0.7135, 0.7102, 0.923, 1.1262, 1.0468, 0.7569,
            1.0864, 1.5911, 1.4497, 0.8105, 1.0863, 1.5637, 1.3614, 0.8317, 0.8337, 1.0516, 1.0094,
            0.8116, 0.6807, 0.7579, 0.9457, 1.0417, 0.8988, 0.7497, 1.1773, 1.5499, 1.2816, 0.747,
            1.2664, 1.6472, 1.2968, 0.7667, 0.9739, 1.1702, 1.0171, 0.7586, 0.6929, 0.8203, 0.9473,
            0.9444, 0.7817,
        ],
        vec![
            1.131, 1.1124, 1.0826, 1.042, 0.9925, 0.9387, 0.888, 0.8508, 0.8362, 0.8484, 0.8839,
            0.9337, 0.9877, 1.0378, 1.0793, 1.1101, 1.1297, 1.1386, 1.1371, 1.1251, 1.1022, 1.0682,
            1.0238, 0.9718, 0.9181, 0.8715, 0.8421, 0.8378, 0.8598, 0.902, 0.9546, 1.0079, 1.0551,
            1.0925, 1.119, 1.1344, 1.1393, 1.1337, 1.1175, 1.0903, 1.0521, 1.0044, 0.9508, 0.8986,
            0.8575, 0.8372, 0.8433, 0.8743, 0.9217, 0.9755, 1.0271, 1.0709, 1.1041, 1.1262, 1.1375,
            1.1383, 1.1287, 1.1083, 1.0768, 1.0346, 0.984, 0.93, 0.8808, 0.8467, 0.8363, 0.8527,
            0.8912, 0.9424,
        ],
        vec![
            1.1702, 1.1428, 1.101, 1.047, 0.9849, 0.9207, 0.8629, 0.8216, 0.8057, 0.819, 0.8582,
            0.915, 0.9789, 1.0415, 1.0965, 1.1395, 1.1683, 1.1818, 1.1794, 1.1613, 1.1282, 1.0814,
            1.0237, 0.9598, 0.897, 0.8444, 0.8121, 0.8074, 0.8315, 0.8786, 0.9394, 1.0038, 1.064,
            1.1146, 1.1524, 1.1754, 1.1828, 1.1743, 1.1503, 1.1115, 1.0601, 0.9994, 0.9349, 0.8748,
            0.829, 0.8068, 0.8135, 0.8475, 0.9011, 0.9643, 1.0279, 1.085, 1.1309, 1.1631, 1.1801,
            1.1813, 1.1668, 1.137, 1.093, 1.0374, 0.9745, 0.9107, 0.8549, 0.8171, 0.8059, 0.8237,
            0.8665, 0.925,
        ],
        vec![
            0.965, 0.9725, 0.9831, 0.9956, 1.0086, 1.0205, 1.03, 1.0363, 1.0386, 1.0367, 1.0308,
            1.0215, 1.0097, 0.9968, 0.9842, 0.9733, 0.9655, 0.9617, 0.9624, 0.9674, 0.9763, 0.9878,
            1.0007, 1.0134, 1.0245, 1.0329, 1.0377, 1.0384, 1.0348, 1.0275, 1.0171, 1.0048, 0.9918,
            0.9797, 0.9699, 0.9635, 0.9614, 0.9638, 0.9705, 0.9805, 0.9927, 1.0057, 1.0179, 1.0281,
            1.0352, 1.0384, 1.0375, 1.0324, 1.0238, 1.0125, 0.9998, 0.9869, 0.9756, 0.967, 0.9622,
            0.9618, 0.9659, 0.974, 0.985, 0.9977, 1.0106, 1.0222, 1.0313, 1.037, 1.0386, 1.036,
            1.0295, 1.0197,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.2888, 1.2313, 1.1495, 1.0538, 0.9566, 0.8697, 0.8026, 0.761, 0.7462, 0.7585, 0.7977,
            0.8626, 0.948, 1.0447, 1.1411, 1.2247, 1.2847, 1.314, 1.3089, 1.2699, 1.202, 1.1135,
            1.0157, 0.921, 0.8409, 0.7834, 0.7521, 0.7478, 0.7705, 0.8199, 0.8936, 0.9848, 1.0828,
            1.1755, 1.2511, 1.3, 1.3162, 1.2977, 1.2467, 1.1695, 1.0761, 0.9781, 0.8878, 0.8156,
            0.768, 0.7472, 0.7534, 0.7865, 0.8458, 0.9272, 1.0225, 1.1201, 1.2075, 1.2736, 1.3103,
            1.3131, 1.2815, 1.2195, 1.1347, 1.0379, 0.9415, 0.8573, 0.7941, 0.7567, 0.7464, 0.763,
            0.8065, 0.8751,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.1052, 1.0884, 1.0627, 1.0294, 0.991, 0.9514, 0.9161, 0.8912, 0.8817, 0.8897, 0.9133,
            0.9479, 0.9873, 1.026, 1.06, 1.0864, 1.104, 1.1122, 1.1108, 1.0998, 1.0795, 1.0507,
            1.015, 0.9755, 0.9369, 0.905, 0.8855, 0.8827, 0.8972, 0.9257, 0.9629, 1.0027, 1.0399,
            1.0712, 1.0943, 1.1083, 1.1128, 1.1077, 1.093, 1.0693, 1.0375, 0.9999, 0.9602, 0.9234,
            0.8957, 0.8824, 0.8864, 0.9068, 0.9394, 0.9782, 1.0176, 1.0529, 1.0812, 1.1008, 1.1112,
            1.1119, 1.1031, 1.0849, 1.0578, 1.0235, 0.9845, 0.9453, 0.9113, 0.8886, 0.8818, 0.8925,
            0.9183, 0.9541,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        ],
        vec![
            1.1702, 1.1428, 1.101, 1.047, 0.9849, 0.9207, 0.8629, 0.8216, 0.8057, 0.819, 0.8582,
            0.915, 0.9789, 1.0415, 1.0965, 1.1395, 1.1683, 1.1818, 1.1794, 1.1613, 1.1282, 1.0814,
            1.0237, 0.9598, 0.897, 0.8444, 0.8121, 0.8074, 0.8315, 0.8786, 0.9394, 1.0038, 1.064,
            1.1146, 1.1524, 1.1754, 1.1828, 1.1743, 1.1503, 1.1115, 1.0601, 0.9994, 0.9349, 0.8748,
            0.829, 0.8068, 0.8135, 0.8475, 0.9011, 0.9643, 1.0279, 1.085, 1.1309, 1.1631, 1.1801,
            1.1813, 1.1668, 1.137, 1.093, 1.0374, 0.9745, 0.9107, 0.8549, 0.8171, 0.8059, 0.8237,
            0.8665, 0.925,
        ],
        vec![
            1.1052, 1.0884, 1.0627, 1.0294, 0.991, 0.9514, 0.9161, 0.8912, 0.8817, 0.8897, 0.9133,
            0.9479, 0.9873, 1.026, 1.06, 1.0864, 1.104, 1.1122, 1.1108, 1.0998, 1.0795, 1.0507,
            1.015, 0.9755, 0.9369, 0.905, 0.8855, 0.8827, 0.8972, 0.9257, 0.9629, 1.0027, 1.0399,
            1.0712, 1.0943, 1.1083, 1.1128, 1.1077, 1.093, 1.0693, 1.0375, 0.9999, 0.9602, 0.9234,
            0.8957, 0.8824, 0.8864, 0.9068, 0.9394, 0.9782, 1.0176, 1.0529, 1.0812, 1.1008, 1.1112,
            1.1119, 1.1031, 1.0849, 1.0578, 1.0235, 0.9845, 0.9453, 0.9113, 0.8886, 0.8818, 0.8925,
            0.9183, 0.9541,
        ],
        vec![
            1.2888, 1.2313, 1.1495, 1.0538, 0.9566, 0.8697, 0.8026, 0.761, 0.7462, 0.7585, 0.7977,
            0.8626, 0.948, 1.0447, 1.1411, 1.2247, 1.2847, 1.314, 1.3089, 1.2699, 1.202, 1.1135,
            1.0157, 0.921, 0.8409, 0.7834, 0.7521, 0.7478, 0.7705, 0.8199, 0.8936, 0.9848, 1.0828,
            1.1755, 1.2511, 1.3, 1.3162, 1.2977, 1.2467, 1.1695, 1.0761, 0.9781, 0.8878, 0.8156,
            0.768, 0.7472, 0.7534, 0.7865, 0.8458, 0.9272, 1.0225, 1.1201, 1.2075, 1.2736, 1.3103,
            1.3131, 1.2815, 1.2195, 1.1347, 1.0379, 0.9415, 0.8573, 0.7941, 0.7567, 0.7464, 0.763,
            0.8065, 0.8751,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            1.2456, 1.1985, 1.1304, 1.0488, 0.964, 0.8867, 0.826, 0.788, 0.7744, 0.7857, 0.8215,
            0.8803, 0.9564, 1.041, 1.1233, 1.193, 1.2423, 1.266, 1.2619, 1.2302, 1.1743, 1.0999,
            1.0158, 0.9325, 0.8608, 0.8085, 0.7798, 0.7759, 0.7967, 0.8417, 0.9081, 0.9888, 1.0737,
            1.1522, 1.2149, 1.2547, 1.2678, 1.2528, 1.2112, 1.1472, 1.0679, 0.9829, 0.9029, 0.8378,
            0.7944, 0.7753, 0.781, 0.8114, 0.8652, 0.938, 1.0217, 1.1055, 1.1788, 1.2332, 1.2631,
            1.2653, 1.2397, 1.1888, 1.1179, 1.0351, 0.9507, 0.8755, 0.8183, 0.7841, 0.7746, 0.7898,
            0.8295, 0.8916,
        ],
        vec![
            1.155, 1.1324, 1.0972, 1.0504, 0.9949, 0.9359, 0.8815, 0.8421, 0.8268, 0.8396, 0.8771,
            0.9305, 0.9895, 1.0456, 1.0934, 1.1297, 1.1534, 1.1643, 1.1624, 1.1477, 1.1203, 1.0804,
            1.0298, 0.972, 0.9137, 0.864, 0.8329, 0.8284, 0.8516, 0.8964, 0.9532, 1.012, 1.0653,
            1.1089, 1.1404, 1.1592, 1.1651, 1.1583, 1.1386, 1.1062, 1.0619, 1.008, 0.9491, 0.8928,
            0.8492, 0.8278, 0.8343, 0.8669, 0.9176, 0.9761, 1.0336, 1.0836, 1.1226, 1.1492, 1.163,
            1.164, 1.1522, 1.1276, 1.0904, 1.0419, 0.9854, 0.9265, 0.8739, 0.8378, 0.8269, 0.8441,
            0.8849, 0.9399,
        ],
        vec![
            1.1702, 1.1428, 1.101, 1.047, 0.9849, 0.9207, 0.8629, 0.8216, 0.8057, 0.819, 0.8582,
            0.915, 0.9789, 1.0415, 1.0965, 1.1395, 1.1683, 1.1818, 1.1794, 1.1613, 1.1282, 1.0814,
            1.0237, 0.9598, 0.897, 0.8444, 0.8121, 0.8074, 0.8315, 0.8786, 0.9394, 1.0038, 1.064,
            1.1146, 1.1524, 1.1754, 1.1828, 1.1743, 1.1503, 1.1115, 1.0601, 0.9994, 0.9349, 0.8748,
            0.829, 0.8068, 0.8135, 0.8475, 0.9011, 0.9643, 1.0279, 1.085, 1.1309, 1.1631, 1.1801,
            1.1813, 1.1668, 1.137, 1.093, 1.0374, 0.9745, 0.9107, 0.8549, 0.8171, 0.8059, 0.8237,
            0.8665, 0.925,
        ],
        vec![
            1.155, 1.1324, 1.0972, 1.0504, 0.9949, 0.9359, 0.8815, 0.8421, 0.8268, 0.8396, 0.8771,
            0.9305, 0.9895, 1.0456, 1.0934, 1.1297, 1.1534, 1.1643, 1.1624, 1.1477, 1.1203, 1.0804,
            1.0298, 0.972, 0.9137, 0.864, 0.8329, 0.8284, 0.8516, 0.8964, 0.9532, 1.012, 1.0653,
            1.1089, 1.1404, 1.1592, 1.1651, 1.1583, 1.1386, 1.1062, 1.0619, 1.008, 0.9491, 0.8928,
            0.8492, 0.8278, 0.8343, 0.8669, 0.9176, 0.9761, 1.0336, 1.0836, 1.1226, 1.1492, 1.163,
            1.164, 1.1522, 1.1276, 1.0904, 1.0419, 0.9854, 0.9265, 0.8739, 0.8378, 0.8269, 0.8441,
            0.8849, 0.9399,
        ],
        vec![
            1.1702, 1.1428, 1.101, 1.047, 0.9849, 0.9207, 0.8629, 0.8216, 0.8057, 0.819, 0.8582,
            0.915, 0.9789, 1.0415, 1.0965, 1.1395, 1.1683, 1.1818, 1.1794, 1.1613, 1.1282, 1.0814,
            1.0237, 0.9598, 0.897, 0.8444, 0.8121, 0.8074, 0.8315, 0.8786, 0.9394, 1.0038, 1.064,
            1.1146, 1.1524, 1.1754, 1.1828, 1.1743, 1.1503, 1.1115, 1.0601, 0.9994, 0.9349, 0.8748,
            0.829, 0.8068, 0.8135, 0.8475, 0.9011, 0.9643, 1.0279, 1.085, 1.1309, 1.1631, 1.1801,
            1.1813, 1.1668, 1.137, 1.093, 1.0374, 0.9745, 0.9107, 0.8549, 0.8171, 0.8059, 0.8237,
            0.8665, 0.925,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.8249, 0.6275, 1.0849, 1.2625, 1.0308, 0.8372, 1.0471, 1.2642, 1.2605, 1.0673, 0.8964,
            1.0427, 1.2629, 1.1506, 0.7212, 0.7689, 1.1841, 1.1596, 0.6956, 0.6995, 1.164, 1.2194,
            0.8976, 0.8186, 1.1303, 1.289, 1.1909, 0.99, 0.9532, 1.1557, 1.2808, 1.0673, 0.6931,
            0.9058, 1.2348, 1.0763, 0.5931, 0.8082, 1.2186, 1.1419, 0.767, 0.8566, 1.2047, 1.2712,
            1.093, 0.9454, 1.0429, 1.2403, 1.2597, 0.9807, 0.7326, 1.0374, 1.2531, 0.9744, 0.5495,
            0.9293, 1.2434, 1.0366, 0.6657, 0.9358, 1.255, 1.2115, 0.9844, 0.9488, 1.1405, 1.2852,
            1.2045, 0.91,
        ],
        vec![
            0.8249, 0.6275, 1.0849, 1.2625, 1.0308, 0.8372, 1.0471, 1.2642, 1.2605, 1.0673, 0.8964,
            1.0427, 1.2629, 1.1506, 0.7212, 0.7689, 1.1841, 1.1596, 0.6956, 0.6995, 1.164, 1.2194,
            0.8976, 0.8186, 1.1303, 1.289, 1.1909, 0.99, 0.9532, 1.1557, 1.2808, 1.0673, 0.6931,
            0.9058, 1.2348, 1.0763, 0.5931, 0.8082, 1.2186, 1.1419, 0.767, 0.8566, 1.2047, 1.2712,
            1.093, 0.9454, 1.0429, 1.2403, 1.2597, 0.9807, 0.7326, 1.0374, 1.2531, 0.9744, 0.5495,
            0.9293, 1.2434, 1.0366, 0.6657, 0.9358, 1.255, 1.2115, 0.9844, 0.9488, 1.1405, 1.2852,
            1.2045, 0.91,
        ],
        vec![
            1.2456, 1.1985, 1.1304, 1.0488, 0.964, 0.8867, 0.826, 0.788, 0.7744, 0.7857, 0.8215,
            0.8803, 0.9564, 1.041, 1.1233, 1.193, 1.2423, 1.266, 1.2619, 1.2302, 1.1743, 1.0999,
            1.0158, 0.9325, 0.8608, 0.8085, 0.7798, 0.7759, 0.7967, 0.8417, 0.9081, 0.9888, 1.0737,
            1.1522, 1.2149, 1.2547, 1.2678, 1.2528, 1.2112, 1.1472, 1.0679, 0.9829, 0.9029, 0.8378,
            0.7944, 0.7753, 0.781, 0.8114, 0.8652, 0.938, 1.0217, 1.1055, 1.1788, 1.2332, 1.2631,
            1.2653, 1.2397, 1.1888, 1.1179, 1.0351, 0.9507, 0.8755, 0.8183, 0.7841, 0.7746, 0.7898,
            0.8295, 0.8916,
        ],
        vec![
            1.5515, 1.4365, 1.2777, 1.1, 0.9293, 0.7862, 0.6823, 0.6209, 0.5998, 0.6173, 0.6749,
            0.7749, 0.9147, 1.0836, 1.2618, 1.4234, 1.5433, 1.6028, 1.5923, 1.5134, 1.3789, 1.2099,
            1.0319, 0.8696, 0.7409, 0.6536, 0.6081, 0.602, 0.6347, 0.7085, 0.8246, 0.9777, 1.1529,
            1.3276, 1.4759, 1.5743, 1.6072, 1.5695, 1.467, 1.316, 1.1405, 0.9662, 0.8152, 0.702,
            0.6311, 0.6012, 0.6099, 0.6583, 0.7485, 0.8799, 1.0439, 1.2222, 1.3896, 1.5209, 1.5953,
            1.6009, 1.5368, 1.4132, 1.2496, 1.0713, 0.9039, 0.7666, 0.6696, 0.6148, 0.6, 0.6238,
            0.6881, 0.7949,
        ],
        vec![
            1.1, 0.7937, 1.2682, 1.3368, 0.9784, 0.7142, 0.8166, 0.929, 0.9063, 0.7815, 0.6943,
            0.8813, 1.1866, 1.2064, 0.8361, 0.9666, 1.5732, 1.5815, 0.9444, 0.9169, 1.4321, 1.3747,
            0.9117, 0.7446, 0.9286, 0.9784, 0.8638, 0.7135, 0.7102, 0.923, 1.1262, 1.0468, 0.7569,
            1.0864, 1.5911, 1.4497, 0.8105, 1.0863, 1.5637, 1.3614, 0.8317, 0.8337, 1.0516, 1.0094,
            0.8116, 0.6807, 0.7579, 0.9457, 1.0417, 0.8988, 0.7497, 1.1773, 1.5499, 1.2816, 0.747,
            1.2664, 1.6472, 1.2968, 0.7667, 0.9739, 1.1702, 1.0171, 0.7586, 0.6929, 0.8203, 0.9473,
            0.9444, 0.7817,
        ],
        vec![
            1.6053, 1.4758, 1.2993, 1.1052, 0.9221, 0.7711, 0.663, 0.5996, 0.5779, 0.5959, 0.6553,
            0.7593, 0.9066, 1.0875, 1.2818, 1.4611, 1.596, 1.6636, 1.6516, 1.5622, 1.4114, 1.2248,
            1.0318, 0.8589, 0.7238, 0.6333, 0.5865, 0.5802, 0.6138, 0.6901, 0.8114, 0.9737, 1.1627,
            1.3544, 1.52, 1.6312, 1.6686, 1.6257, 1.51, 1.3417, 1.1492, 0.9614, 0.8016, 0.6834,
            0.6102, 0.5793, 0.5884, 0.6382, 0.7318, 0.8698, 1.0448, 1.2383, 1.4234, 1.5707, 1.6551,
            1.6614, 1.5886, 1.4498, 1.2685, 1.0743, 0.8952, 0.7506, 0.6498, 0.5934, 0.5781, 0.6026,
            0.669, 0.7803,
        ],
        vec![
            1.2039, 1.1666, 1.1115, 1.0438, 0.9715, 0.904, 0.8501, 0.8159, 0.8037, 0.8139, 0.8461,
            0.8983, 0.9649, 1.0372, 1.1057, 1.1623, 1.2013, 1.2198, 1.2166, 1.1918, 1.1472, 1.0865,
            1.0159, 0.9442, 0.881, 0.8344, 0.8086, 0.805, 0.8238, 0.8641, 0.9228, 0.9929, 1.0647,
            1.1293, 1.1796, 1.211, 1.2211, 1.2095, 1.1767, 1.1253, 1.0599, 0.9878, 0.9183, 0.8606,
            0.8218, 0.8045, 0.8096, 0.837, 0.885, 0.949, 1.021, 1.0911, 1.1508, 1.1941, 1.2175,
            1.2192, 1.1992, 1.1589, 1.1013, 1.0322, 0.96, 0.8942, 0.8432, 0.8124, 0.8039, 0.8176,
            0.8532, 0.9083,
        ],
        vec![
            1.5515, 1.4365, 1.2777, 1.1, 0.9293, 0.7862, 0.6823, 0.6209, 0.5998, 0.6173, 0.6749,
            0.7749, 0.9147, 1.0836, 1.2618, 1.4234, 1.5433, 1.6028, 1.5923, 1.5134, 1.3789, 1.2099,
            1.0319, 0.8696, 0.7409, 0.6536, 0.6081, 0.602, 0.6347, 0.7085, 0.8246, 0.9777, 1.1529,
            1.3276, 1.4759, 1.5743, 1.6072, 1.5695, 1.467, 1.316, 1.1405, 0.9662, 0.8152, 0.702,
            0.6311, 0.6012, 0.6099, 0.6583, 0.7485, 0.8799, 1.0439, 1.2222, 1.3896, 1.5209, 1.5953,
            1.6009, 1.5368, 1.4132, 1.2496, 1.0713, 0.9039, 0.7666, 0.6696, 0.6148, 0.6, 0.6238,
            0.6881, 0.7949,
        ],
        vec![
            1.131, 1.1124, 1.0826, 1.042, 0.9925, 0.9387, 0.888, 0.8508, 0.8362, 0.8484, 0.8839,
            0.9337, 0.9877, 1.0378, 1.0793, 1.1101, 1.1297, 1.1386, 1.1371, 1.1251, 1.1022, 1.0682,
            1.0238, 0.9718, 0.9181, 0.8715, 0.8421, 0.8378, 0.8598, 0.902, 0.9546, 1.0079, 1.0551,
            1.0925, 1.119, 1.1344, 1.1393, 1.1337, 1.1175, 1.0903, 1.0521, 1.0044, 0.9508, 0.8986,
            0.8575, 0.8372, 0.8433, 0.8743, 0.9217, 0.9755, 1.0271, 1.0709, 1.1041, 1.1262, 1.1375,
            1.1383, 1.1287, 1.1083, 1.0768, 1.0346, 0.984, 0.93, 0.8808, 0.8467, 0.8363, 0.8527,
            0.8912, 0.9424,
        ],
        vec![
            0.8249, 0.6275, 1.0849, 1.2625, 1.0308, 0.8372, 1.0471, 1.2642, 1.2605, 1.0673, 0.8964,
            1.0427, 1.2629, 1.1506, 0.7212, 0.7689, 1.1841, 1.1596, 0.6956, 0.6995, 1.164, 1.2194,
            0.8976, 0.8186, 1.1303, 1.289, 1.1909, 0.99, 0.9532, 1.1557, 1.2808, 1.0673, 0.6931,
            0.9058, 1.2348, 1.0763, 0.5931, 0.8082, 1.2186, 1.1419, 0.767, 0.8566, 1.2047, 1.2712,
            1.093, 0.9454, 1.0429, 1.2403, 1.2597, 0.9807, 0.7326, 1.0374, 1.2531, 0.9744, 0.5495,
            0.9293, 1.2434, 1.0366, 0.6657, 0.9358, 1.255, 1.2115, 0.9844, 0.9488, 1.1405, 1.2852,
            1.2045, 0.91,
        ],
        vec![
            0.8535, 0.6446, 1.1033, 1.2685, 1.0229, 0.8212, 1.0174, 1.2208, 1.2146, 1.0303, 0.8704,
            1.0217, 1.2518, 1.1547, 0.7327, 0.7893, 1.2245, 1.2036, 0.7215, 0.722, 1.1915, 1.2345,
            0.8976, 0.8085, 1.1043, 1.249, 1.1485, 0.9542, 0.9218, 1.1257, 1.2603, 1.063, 0.699,
            0.9242, 1.2717, 1.1151, 0.6158, 0.8371, 1.2543, 1.1641, 0.7729, 0.8524, 1.1846, 1.2375,
            1.0567, 0.9111, 1.006, 1.2024, 1.2315, 0.9694, 0.7332, 1.0511, 1.2836, 1.0063, 0.5701,
            0.9645, 1.2854, 1.0634, 0.6757, 0.9383, 1.2429, 1.1863, 0.9553, 0.9157, 1.099, 1.2416,
            1.171, 0.8932,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.8831, 0.6623, 1.122, 1.2746, 1.015, 0.8055, 0.9886, 1.179, 1.1703, 0.9946, 0.8452,
            1.0012, 1.2407, 1.1589, 0.7443, 0.8102, 1.2664, 1.2492, 0.7484, 0.7453, 1.2196, 1.2498,
            0.8975, 0.7985, 1.0789, 1.2102, 1.1077, 0.9196, 0.8915, 1.0966, 1.2402, 1.0587, 0.7049,
            0.9429, 1.3097, 1.1554, 0.6393, 0.8671, 1.2911, 1.1868, 0.7787, 0.8482, 1.1647, 1.2047,
            1.0215, 0.878, 0.9704, 1.1656, 1.204, 0.9582, 0.7337, 1.065, 1.3148, 1.0392, 0.5914,
            1.0009, 1.3288, 1.0909, 0.6859, 0.9409, 1.2309, 1.1616, 0.9271, 0.8837, 1.059, 1.1994,
            1.1385, 0.8768,
        ],
        vec![
            1.0931, 1.0828, 1.0646, 1.0371, 1.0003, 0.957, 0.9139, 0.881, 0.8678, 0.8788, 0.9103,
            0.9529, 0.9965, 1.0341, 1.0625, 1.0814, 1.0924, 1.097, 1.0962, 1.0899, 1.0767, 1.0551,
            1.0239, 0.984, 0.9398, 0.8994, 0.8731, 0.8692, 0.889, 0.926, 0.9701, 1.012, 1.0462,
            1.0709, 1.0865, 1.0949, 1.0973, 1.0945, 1.0857, 1.0694, 1.0442, 1.0093, 0.967, 0.9231,
            0.887, 0.8687, 0.8743, 0.9019, 0.9428, 0.9869, 1.0263, 1.0569, 1.0779, 1.0905, 1.0965,
            1.0969, 1.0919, 1.0804, 1.0608, 1.0317, 0.9936, 0.9498, 0.9076, 0.8773, 0.868, 0.8827,
            0.9167, 0.9601,
        ],
        vec![
            1.0931, 1.0828, 1.0646, 1.0371, 1.0003, 0.957, 0.9139, 0.881, 0.8678, 0.8788, 0.9103,
            0.9529, 0.9965, 1.0341, 1.0625, 1.0814, 1.0924, 1.097, 1.0962, 1.0899, 1.0767, 1.0551,
            1.0239, 0.984, 0.9398, 0.8994, 0.8731, 0.8692, 0.889, 0.926, 0.9701, 1.012, 1.0462,
            1.0709, 1.0865, 1.0949, 1.0973, 1.0945, 1.0857, 1.0694, 1.0442, 1.0093, 0.967, 0.9231,
            0.887, 0.8687, 0.8743, 0.9019, 0.9428, 0.9869, 1.0263, 1.0569, 1.0779, 1.0905, 1.0965,
            1.0969, 1.0919, 1.0804, 1.0608, 1.0317, 0.9936, 0.9498, 0.9076, 0.8773, 0.868, 0.8827,
            0.9167, 0.9601,
        ],
        vec![
            1.0681, 1.0595, 1.045, 1.0245, 0.9987, 0.97, 0.9428, 0.9229, 0.9151, 0.9216, 0.9406,
            0.9673, 0.9961, 1.0223, 1.0434, 1.0584, 1.0676, 1.0716, 1.0709, 1.0654, 1.0546, 1.0378,
            1.0151, 0.9877, 0.959, 0.9339, 0.9182, 0.9159, 0.9277, 0.9503, 0.9785, 1.0068, 1.0312,
            1.0499, 1.0626, 1.0697, 1.0719, 1.0694, 1.0619, 1.0488, 1.0297, 1.0049, 0.9765, 0.9485,
            0.9265, 0.9156, 0.9189, 0.9354, 0.9609, 0.9897, 1.0168, 1.0392, 1.0555, 1.066, 1.0711,
            1.0715, 1.0671, 1.0575, 1.0421, 1.0207, 0.9941, 0.9654, 0.939, 0.9207, 0.9152, 0.9239,
            0.9445, 0.972,
        ],
        vec![
            1.3046, 1.2551, 1.1803, 1.0857, 0.9807, 0.878, 0.7913, 0.733, 0.7114, 0.7294, 0.7846,
            0.8691, 0.971, 1.0763, 1.1723, 1.2493, 1.3012, 1.3255, 1.3213, 1.2886, 1.2289, 1.1457,
            1.0457, 0.9398, 0.8417, 0.7649, 0.72, 0.7137, 0.7467, 0.8143, 0.9072, 1.0122, 1.1152,
            1.2047, 1.2725, 1.314, 1.3273, 1.312, 1.2686, 1.1991, 1.1084, 1.0048, 0.9002, 0.8087,
            0.7432, 0.7129, 0.7219, 0.7693, 0.848, 0.9471, 1.0529, 1.1521, 1.2339, 1.2918, 1.3225,
            1.3248, 1.2985, 1.2447, 1.1662, 1.0691, 0.9636, 0.8626, 0.7797, 0.7269, 0.7116, 0.7359,
            0.7965, 0.8848,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            1.0323, 1.0313, 1.0276, 1.0197, 1.0065, 0.9889, 0.9703, 0.9556, 0.9497, 0.9546, 0.9687,
            0.9872, 1.005, 1.0187, 1.0271, 1.0311, 1.0323, 1.0324, 1.0324, 1.0321, 1.0303, 1.0252,
            1.0152, 1.0, 0.9816, 0.9639, 0.9521, 0.9503, 0.9592, 0.9756, 0.9944, 1.0109, 1.0226,
            1.0291, 1.0318, 1.0324, 1.0324, 1.0324, 1.0317, 1.0288, 1.0219, 1.0099, 0.9931, 0.9743,
            0.9583, 0.9501, 0.9526, 0.965, 0.9829, 1.0012, 1.016, 1.0256, 1.0305, 1.0322, 1.0324,
            1.0324, 1.0323, 1.0309, 1.0267, 1.0179, 1.0039, 0.9859, 0.9675, 0.954, 0.9498, 0.9564,
            0.9715, 0.9902,
        ],
        vec![
            0.7973, 0.6108, 1.0668, 1.2565, 1.0388, 0.8536, 1.0776, 1.309, 1.3082, 1.1056, 0.9232,
            1.064, 1.2742, 1.1464, 0.71, 0.7491, 1.145, 1.1173, 0.6706, 0.6776, 1.1371, 1.2045,
            0.8977, 0.8288, 1.157, 1.3303, 1.2348, 1.0272, 0.9856, 1.1864, 1.3016, 1.0717, 0.6873,
            0.8878, 1.199, 1.0387, 0.5713, 0.7802, 1.1839, 1.12, 0.7613, 0.8609, 1.2252, 1.3058,
            1.1306, 0.981, 1.0812, 1.2794, 1.2885, 0.9922, 0.7321, 1.0239, 1.2234, 0.9435, 0.5297,
            0.8955, 1.2029, 1.0105, 0.6558, 0.9332, 1.2673, 1.2373, 1.0143, 0.983, 1.1837, 1.3304,
            1.2389, 0.927,
        ],
        vec![
            0.8535, 0.6446, 1.1033, 1.2685, 1.0229, 0.8212, 1.0174, 1.2208, 1.2146, 1.0303, 0.8704,
            1.0217, 1.2518, 1.1547, 0.7327, 0.7893, 1.2245, 1.2036, 0.7215, 0.722, 1.1915, 1.2345,
            0.8976, 0.8085, 1.1043, 1.249, 1.1485, 0.9542, 0.9218, 1.1257, 1.2603, 1.063, 0.699,
            0.9242, 1.2717, 1.1151, 0.6158, 0.8371, 1.2543, 1.1641, 0.7729, 0.8524, 1.1846, 1.2375,
            1.0567, 0.9111, 1.006, 1.2024, 1.2315, 0.9694, 0.7332, 1.0511, 1.2836, 1.0063, 0.5701,
            0.9645, 1.2854, 1.0634, 0.6757, 0.9383, 1.2429, 1.1863, 0.9553, 0.9157, 1.099, 1.2416,
            1.171, 0.8932,
        ],
        vec![
            0.8249, 0.6275, 1.0849, 1.2625, 1.0308, 0.8372, 1.0471, 1.2642, 1.2605, 1.0673, 0.8964,
            1.0427, 1.2629, 1.1506, 0.7212, 0.7689, 1.1841, 1.1596, 0.6956, 0.6995, 1.164, 1.2194,
            0.8976, 0.8186, 1.1303, 1.289, 1.1909, 0.99, 0.9532, 1.1557, 1.2808, 1.0673, 0.6931,
            0.9058, 1.2348, 1.0763, 0.5931, 0.8082, 1.2186, 1.1419, 0.767, 0.8566, 1.2047, 1.2712,
            1.093, 0.9454, 1.0429, 1.2403, 1.2597, 0.9807, 0.7326, 1.0374, 1.2531, 0.9744, 0.5495,
            0.9293, 1.2434, 1.0366, 0.6657, 0.9358, 1.255, 1.2115, 0.9844, 0.9488, 1.1405, 1.2852,
            1.2045, 0.91,
        ],
        vec![
            0.7973, 0.6108, 1.0668, 1.2565, 1.0388, 0.8536, 1.0776, 1.309, 1.3082, 1.1056, 0.9232,
            1.064, 1.2742, 1.1464, 0.71, 0.7491, 1.145, 1.1173, 0.6706, 0.6776, 1.1371, 1.2045,
            0.8977, 0.8288, 1.157, 1.3303, 1.2348, 1.0272, 0.9856, 1.1864, 1.3016, 1.0717, 0.6873,
            0.8878, 1.199, 1.0387, 0.5713, 0.7802, 1.1839, 1.12, 0.7613, 0.8609, 1.2252, 1.3058,
            1.1306, 0.981, 1.0812, 1.2794, 1.2885, 0.9922, 0.7321, 1.0239, 1.2234, 0.9435, 0.5297,
            0.8955, 1.2029, 1.0105, 0.6558, 0.9332, 1.2673, 1.2373, 1.0143, 0.983, 1.1837, 1.3304,
            1.2389, 0.927,
        ],
        vec![
            0.7973, 0.6108, 1.0668, 1.2565, 1.0388, 0.8536, 1.0776, 1.309, 1.3082, 1.1056, 0.9232,
            1.064, 1.2742, 1.1464, 0.71, 0.7491, 1.145, 1.1173, 0.6706, 0.6776, 1.1371, 1.2045,
            0.8977, 0.8288, 1.157, 1.3303, 1.2348, 1.0272, 0.9856, 1.1864, 1.3016, 1.0717, 0.6873,
            0.8878, 1.199, 1.0387, 0.5713, 0.7802, 1.1839, 1.12, 0.7613, 0.8609, 1.2252, 1.3058,
            1.1306, 0.981, 1.0812, 1.2794, 1.2885, 0.9922, 0.7321, 1.0239, 1.2234, 0.9435, 0.5297,
            0.8955, 1.2029, 1.0105, 0.6558, 0.9332, 1.2673, 1.2373, 1.0143, 0.983, 1.1837, 1.3304,
            1.2389, 0.927,
        ],
        vec![
            1.0564, 1.0539, 1.0469, 1.0322, 1.0081, 0.9757, 0.9405, 0.9122, 0.9006, 0.9103, 0.9375,
            0.9724, 1.0054, 1.0303, 1.0459, 1.0535, 1.0563, 1.057, 1.0569, 1.0558, 1.0519, 1.0422,
            1.024, 0.9963, 0.9619, 0.9282, 0.9053, 0.9019, 0.9192, 0.9506, 0.9858, 1.0162, 1.0374,
            1.0496, 1.055, 1.0567, 1.057, 1.0567, 1.0548, 1.049, 1.0363, 1.0143, 0.9835, 0.9482,
            0.9175, 0.9014, 0.9064, 0.9303, 0.9644, 0.9985, 1.0256, 1.0432, 1.0523, 1.056, 1.0569,
            1.0569, 1.0562, 1.0532, 1.0451, 1.0289, 1.0033, 0.97, 0.9352, 0.909, 0.9008, 0.9137,
            0.9429, 0.9781,
        ],
        vec![
            0.9977, 1.0038, 1.0105, 1.0148, 1.0143, 1.0082, 0.9986, 0.9895, 0.9856, 0.9889, 0.9976,
            1.0074, 1.0139, 1.015, 1.0111, 1.0045, 0.9982, 0.9947, 0.9954, 0.9999, 1.0065, 1.0126,
            1.0153, 1.0125, 1.0047, 0.9947, 0.9872, 0.986, 0.9918, 1.0016, 1.0105, 1.015, 1.014,
            1.0087, 1.0018, 0.9964, 0.9945, 0.9967, 1.0023, 1.0091, 1.0142, 1.0149, 1.01, 1.0009,
            0.9913, 0.9859, 0.9876, 0.9954, 1.0054, 1.0129, 1.0153, 1.0123, 1.006, 0.9994, 0.9952,
            0.9948, 0.9986, 1.0049, 1.0115, 1.0151, 1.0137, 1.0068, 0.9969, 0.9884, 0.9857, 0.99,
            0.9993, 1.0088,
        ],
        vec![
            1.0931, 1.0828, 1.0646, 1.0371, 1.0003, 0.957, 0.9139, 0.881, 0.8678, 0.8788, 0.9103,
            0.9529, 0.9965, 1.0341, 1.0625, 1.0814, 1.0924, 1.097, 1.0962, 1.0899, 1.0767, 1.0551,
            1.0239, 0.984, 0.9398, 0.8994, 0.8731, 0.8692, 0.889, 0.926, 0.9701, 1.012, 1.0462,
            1.0709, 1.0865, 1.0949, 1.0973, 1.0945, 1.0857, 1.0694, 1.0442, 1.0093, 0.967, 0.9231,
            0.887, 0.8687, 0.8743, 0.9019, 0.9428, 0.9869, 1.0263, 1.0569, 1.0779, 1.0905, 1.0965,
            1.0969, 1.0919, 1.0804, 1.0608, 1.0317, 0.9936, 0.9498, 0.9076, 0.8773, 0.868, 0.8827,
            0.9167, 0.9601,
        ],
        vec![
            1.4576, 1.3697, 1.2445, 1.0981, 0.9494, 0.8163, 0.7128, 0.6474, 0.624, 0.6435, 0.7051,
            0.8054, 0.9363, 1.0842, 1.2316, 1.3595, 1.4514, 1.4961, 1.4883, 1.4287, 1.3248, 1.1895,
            1.0398, 0.895, 0.7721, 0.6827, 0.6333, 0.6265, 0.6624, 0.7395, 0.853, 0.9926, 1.1425,
            1.2843, 1.4, 1.4748, 1.4994, 1.4712, 1.3932, 1.2751, 1.1321, 0.9824, 0.8441, 0.733,
            0.6586, 0.6255, 0.6353, 0.6877, 0.7796, 0.9045, 1.0503, 1.1995, 1.3332, 1.4344, 1.4906,
            1.4947, 1.4464, 1.3516, 1.2218, 1.0738, 0.9265, 0.7973, 0.6995, 0.6407, 0.6242, 0.6506,
            0.7188, 0.8247,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.8249, 0.6275, 1.0849, 1.2625, 1.0308, 0.8372, 1.0471, 1.2642, 1.2605, 1.0673, 0.8964,
            1.0427, 1.2629, 1.1506, 0.7212, 0.7689, 1.1841, 1.1596, 0.6956, 0.6995, 1.164, 1.2194,
            0.8976, 0.8186, 1.1303, 1.289, 1.1909, 0.99, 0.9532, 1.1557, 1.2808, 1.0673, 0.6931,
            0.9058, 1.2348, 1.0763, 0.5931, 0.8082, 1.2186, 1.1419, 0.767, 0.8566, 1.2047, 1.2712,
            1.093, 0.9454, 1.0429, 1.2403, 1.2597, 0.9807, 0.7326, 1.0374, 1.2531, 0.9744, 0.5495,
            0.9293, 1.2434, 1.0366, 0.6657, 0.9358, 1.255, 1.2115, 0.9844, 0.9488, 1.1405, 1.2852,
            1.2045, 0.91,
        ],
        vec![
            0.7705, 0.5945, 1.0491, 1.2506, 1.0469, 0.8702, 1.109, 1.3555, 1.3577, 1.1453, 0.9508,
            1.0859, 1.2855, 1.1423, 0.6989, 0.7297, 1.1072, 1.0765, 0.6465, 0.6564, 1.1109, 1.1898,
            0.8978, 0.8392, 1.1842, 1.3729, 1.2804, 1.0658, 1.0191, 1.218, 1.3227, 1.0761, 0.6816,
            0.8702, 1.1642, 1.0025, 0.5503, 0.7533, 1.1502, 1.0986, 0.7555, 0.8652, 1.2461, 1.3414,
            1.1694, 1.0179, 1.1209, 1.3198, 1.318, 1.0038, 0.7315, 1.0105, 1.1944, 0.9136, 0.5106,
            0.8629, 1.1636, 0.9851, 0.6461, 0.9307, 1.2797, 1.2636, 1.0451, 1.0186, 1.2284, 1.3772,
            1.2743, 0.9444,
        ],
        vec![
            0.7973, 0.6108, 1.0668, 1.2565, 1.0388, 0.8536, 1.0776, 1.309, 1.3082, 1.1056, 0.9232,
            1.064, 1.2742, 1.1464, 0.71, 0.7491, 1.145, 1.1173, 0.6706, 0.6776, 1.1371, 1.2045,
            0.8977, 0.8288, 1.157, 1.3303, 1.2348, 1.0272, 0.9856, 1.1864, 1.3016, 1.0717, 0.6873,
            0.8878, 1.199, 1.0387, 0.5713, 0.7802, 1.1839, 1.12, 0.7613, 0.8609, 1.2252, 1.3058,
            1.1306, 0.981, 1.0812, 1.2794, 1.2885, 0.9922, 0.7321, 1.0239, 1.2234, 0.9435, 0.5297,
            0.8955, 1.2029, 1.0105, 0.6558, 0.9332, 1.2673, 1.2373, 1.0143, 0.983, 1.1837, 1.3304,
            1.2389, 0.927,
        ],
        vec![
            1.1635, 1.1356, 1.093, 1.0389, 0.9791, 0.9216, 0.8749, 0.8449, 0.8341, 0.8431, 0.8713,
            0.9167, 0.9735, 1.0335, 1.0885, 1.1323, 1.1616, 1.1752, 1.1729, 1.1545, 1.1207, 1.0732,
            1.016, 0.956, 0.9018, 0.8611, 0.8384, 0.8353, 0.8518, 0.8871, 0.9378, 0.9969, 1.0558,
            1.1069, 1.1454, 1.1688, 1.1762, 1.1677, 1.1432, 1.1038, 1.0519, 0.9927, 0.9339, 0.8841,
            0.85, 0.8349, 0.8393, 0.8634, 0.9052, 0.9601, 1.0202, 1.0769, 1.1235, 1.1563, 1.1735,
            1.1748, 1.1601, 1.1297, 1.085, 1.0294, 0.9694, 0.9132, 0.8688, 0.8418, 0.8343, 0.8463,
            0.8776, 0.9253,
        ],
        vec![
            1.2039, 1.1666, 1.1115, 1.0438, 0.9715, 0.904, 0.8501, 0.8159, 0.8037, 0.8139, 0.8461,
            0.8983, 0.9649, 1.0372, 1.1057, 1.1623, 1.2013, 1.2198, 1.2166, 1.1918, 1.1472, 1.0865,
            1.0159, 0.9442, 0.881, 0.8344, 0.8086, 0.805, 0.8238, 0.8641, 0.9228, 0.9929, 1.0647,
            1.1293, 1.1796, 1.211, 1.2211, 1.2095, 1.1767, 1.1253, 1.0599, 0.9878, 0.9183, 0.8606,
            0.8218, 0.8045, 0.8096, 0.837, 0.885, 0.949, 1.021, 1.0911, 1.1508, 1.1941, 1.2175,
            1.2192, 1.1992, 1.1589, 1.1013, 1.0322, 0.96, 0.8942, 0.8432, 0.8124, 0.8039, 0.8176,
            0.8532, 0.9083,
        ],
        vec![
            0.9643, 0.9771, 0.9937, 1.01, 1.0222, 1.0279, 1.0277, 1.0246, 1.0229, 1.0244, 1.0274,
            1.0281, 1.023, 1.0114, 0.9953, 0.9785, 0.9652, 0.9584, 0.9596, 0.9686, 0.9833, 1.0003,
            1.0154, 1.0252, 1.0284, 1.0266, 1.0236, 1.0231, 1.0256, 1.0282, 1.0269, 1.0192, 1.0055,
            0.9887, 0.9728, 0.9617, 0.9579, 0.9622, 0.9738, 0.9898, 1.0066, 1.0199, 1.0272, 1.0281,
            1.0253, 1.023, 1.0238, 1.0268, 1.0284, 1.0247, 1.0145, 0.9991, 0.9822, 0.9678, 0.9593,
            0.9586, 0.966, 0.9796, 0.9964, 1.0123, 1.0236, 1.0282, 1.0272, 1.0242, 1.0229, 1.0248,
            1.0278, 1.0277,
        ],
        vec![
            0.9643, 0.9771, 0.9937, 1.01, 1.0222, 1.0279, 1.0277, 1.0246, 1.0229, 1.0244, 1.0274,
            1.0281, 1.023, 1.0114, 0.9953, 0.9785, 0.9652, 0.9584, 0.9596, 0.9686, 0.9833, 1.0003,
            1.0154, 1.0252, 1.0284, 1.0266, 1.0236, 1.0231, 1.0256, 1.0282, 1.0269, 1.0192, 1.0055,
            0.9887, 0.9728, 0.9617, 0.9579, 0.9622, 0.9738, 0.9898, 1.0066, 1.0199, 1.0272, 1.0281,
            1.0253, 1.023, 1.0238, 1.0268, 1.0284, 1.0247, 1.0145, 0.9991, 0.9822, 0.9678, 0.9593,
            0.9586, 0.966, 0.9796, 0.9964, 1.0123, 1.0236, 1.0282, 1.0272, 1.0242, 1.0229, 1.0248,
            1.0278, 1.0277,
        ],
        vec![
            0.9643, 0.9771, 0.9937, 1.01, 1.0222, 1.0279, 1.0277, 1.0246, 1.0229, 1.0244, 1.0274,
            1.0281, 1.023, 1.0114, 0.9953, 0.9785, 0.9652, 0.9584, 0.9596, 0.9686, 0.9833, 1.0003,
            1.0154, 1.0252, 1.0284, 1.0266, 1.0236, 1.0231, 1.0256, 1.0282, 1.0269, 1.0192, 1.0055,
            0.9887, 0.9728, 0.9617, 0.9579, 0.9622, 0.9738, 0.9898, 1.0066, 1.0199, 1.0272, 1.0281,
            1.0253, 1.023, 1.0238, 1.0268, 1.0284, 1.0247, 1.0145, 0.9991, 0.9822, 0.9678, 0.9593,
            0.9586, 0.966, 0.9796, 0.9964, 1.0123, 1.0236, 1.0282, 1.0272, 1.0242, 1.0229, 1.0248,
            1.0278, 1.0277,
        ],
        vec![
            0.9977, 1.0038, 1.0105, 1.0148, 1.0143, 1.0082, 0.9986, 0.9895, 0.9856, 0.9889, 0.9976,
            1.0074, 1.0139, 1.015, 1.0111, 1.0045, 0.9982, 0.9947, 0.9954, 0.9999, 1.0065, 1.0126,
            1.0153, 1.0125, 1.0047, 0.9947, 0.9872, 0.986, 0.9918, 1.0016, 1.0105, 1.015, 1.014,
            1.0087, 1.0018, 0.9964, 0.9945, 0.9967, 1.0023, 1.0091, 1.0142, 1.0149, 1.01, 1.0009,
            0.9913, 0.9859, 0.9876, 0.9954, 1.0054, 1.0129, 1.0153, 1.0123, 1.006, 0.9994, 0.9952,
            0.9948, 0.9986, 1.0049, 1.0115, 1.0151, 1.0137, 1.0068, 0.9969, 0.9884, 0.9857, 0.99,
            0.9993, 1.0088,
        ],
        vec![
            0.8433, 0.8738, 0.9195, 0.9765, 1.0395, 1.1015, 1.1544, 1.1905, 1.204, 1.1927, 1.1586,
            1.1069, 1.0454, 0.9822, 0.9243, 0.8774, 0.8454, 0.8302, 0.8329, 0.8532, 0.8899, 0.9404,
            1.0005, 1.0641, 1.1235, 1.1707, 1.1986, 1.2025, 1.182, 1.1403, 1.0838, 1.0206, 0.9587,
            0.9047, 0.8632, 0.8374, 0.8291, 0.8387, 0.8656, 0.908, 0.9628, 1.0251, 1.088, 1.1437,
            1.1841, 1.2031, 1.1974, 1.168, 1.1197, 1.0598, 0.9962, 0.9365, 0.8869, 0.8512, 0.8321,
            0.8307, 0.8471, 0.8802, 0.928, 0.9864, 1.0498, 1.1109, 1.1616, 1.1943, 1.2038, 1.1887,
            1.1512, 1.0974,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.7973, 0.6108, 1.0668, 1.2565, 1.0388, 0.8536, 1.0776, 1.309, 1.3082, 1.1056, 0.9232,
            1.064, 1.2742, 1.1464, 0.71, 0.7491, 1.145, 1.1173, 0.6706, 0.6776, 1.1371, 1.2045,
            0.8977, 0.8288, 1.157, 1.3303, 1.2348, 1.0272, 0.9856, 1.1864, 1.3016, 1.0717, 0.6873,
            0.8878, 1.199, 1.0387, 0.5713, 0.7802, 1.1839, 1.12, 0.7613, 0.8609, 1.2252, 1.3058,
            1.1306, 0.981, 1.0812, 1.2794, 1.2885, 0.9922, 0.7321, 1.0239, 1.2234, 0.9435, 0.5297,
            0.8955, 1.2029, 1.0105, 0.6558, 0.9332, 1.2673, 1.2373, 1.0143, 0.983, 1.1837, 1.3304,
            1.2389, 0.927,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            0.9643, 0.9771, 0.9937, 1.01, 1.0222, 1.0279, 1.0277, 1.0246, 1.0229, 1.0244, 1.0274,
            1.0281, 1.023, 1.0114, 0.9953, 0.9785, 0.9652, 0.9584, 0.9596, 0.9686, 0.9833, 1.0003,
            1.0154, 1.0252, 1.0284, 1.0266, 1.0236, 1.0231, 1.0256, 1.0282, 1.0269, 1.0192, 1.0055,
            0.9887, 0.9728, 0.9617, 0.9579, 0.9622, 0.9738, 0.9898, 1.0066, 1.0199, 1.0272, 1.0281,
            1.0253, 1.023, 1.0238, 1.0268, 1.0284, 1.0247, 1.0145, 0.9991, 0.9822, 0.9678, 0.9593,
            0.9586, 0.966, 0.9796, 0.9964, 1.0123, 1.0236, 1.0282, 1.0272, 1.0242, 1.0229, 1.0248,
            1.0278, 1.0277,
        ],
        vec![
            0.8433, 0.8738, 0.9195, 0.9765, 1.0395, 1.1015, 1.1544, 1.1905, 1.204, 1.1927, 1.1586,
            1.1069, 1.0454, 0.9822, 0.9243, 0.8774, 0.8454, 0.8302, 0.8329, 0.8532, 0.8899, 0.9404,
            1.0005, 1.0641, 1.1235, 1.1707, 1.1986, 1.2025, 1.182, 1.1403, 1.0838, 1.0206, 0.9587,
            0.9047, 0.8632, 0.8374, 0.8291, 0.8387, 0.8656, 0.908, 0.9628, 1.0251, 1.088, 1.1437,
            1.1841, 1.2031, 1.1974, 1.168, 1.1197, 1.0598, 0.9962, 0.9365, 0.8869, 0.8512, 0.8321,
            0.8307, 0.8471, 0.8802, 0.928, 0.9864, 1.0498, 1.1109, 1.1616, 1.1943, 1.2038, 1.1887,
            1.1512, 1.0974,
        ],
        vec![
            0.8433, 0.8738, 0.9195, 0.9765, 1.0395, 1.1015, 1.1544, 1.1905, 1.204, 1.1927, 1.1586,
            1.1069, 1.0454, 0.9822, 0.9243, 0.8774, 0.8454, 0.8302, 0.8329, 0.8532, 0.8899, 0.9404,
            1.0005, 1.0641, 1.1235, 1.1707, 1.1986, 1.2025, 1.182, 1.1403, 1.0838, 1.0206, 0.9587,
            0.9047, 0.8632, 0.8374, 0.8291, 0.8387, 0.8656, 0.908, 0.9628, 1.0251, 1.088, 1.1437,
            1.1841, 1.2031, 1.1974, 1.168, 1.1197, 1.0598, 0.9962, 0.9365, 0.8869, 0.8512, 0.8321,
            0.8307, 0.8471, 0.8802, 0.928, 0.9864, 1.0498, 1.1109, 1.1616, 1.1943, 1.2038, 1.1887,
            1.1512, 1.0974,
        ],
        vec![
            0.7705, 0.5945, 1.0491, 1.2506, 1.0469, 0.8702, 1.109, 1.3555, 1.3577, 1.1453, 0.9508,
            1.0859, 1.2855, 1.1423, 0.6989, 0.7297, 1.1072, 1.0765, 0.6465, 0.6564, 1.1109, 1.1898,
            0.8978, 0.8392, 1.1842, 1.3729, 1.2804, 1.0658, 1.0191, 1.218, 1.3227, 1.0761, 0.6816,
            0.8702, 1.1642, 1.0025, 0.5503, 0.7533, 1.1502, 1.0986, 0.7555, 0.8652, 1.2461, 1.3414,
            1.1694, 1.0179, 1.1209, 1.3198, 1.318, 1.0038, 0.7315, 1.0105, 1.1944, 0.9136, 0.5106,
            0.8629, 1.1636, 0.9851, 0.6461, 0.9307, 1.2797, 1.2636, 1.0451, 1.0186, 1.2284, 1.3772,
            1.2743, 0.9444,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.7349, 0.7821, 0.8514, 0.9361, 1.0274, 1.115, 1.1883, 1.2373, 1.2555, 1.2404, 1.1939,
            1.1225, 1.0358, 0.9444, 0.8587, 0.7877, 0.7382, 0.7146, 0.7187, 0.7503, 0.8067, 0.8827,
            0.9712, 1.0625, 1.1457, 1.2105, 1.2483, 1.2536, 1.2258, 1.1688, 1.0903, 1.0003, 0.91,
            0.8291, 0.7657, 0.7258, 0.7129, 0.7278, 0.7694, 0.8342, 0.916, 1.0067, 1.0962, 1.1736,
            1.2288, 1.2543, 1.2467, 1.2068, 1.1404, 1.0563, 0.9648, 0.8769, 0.802, 0.7473, 0.7175,
            0.7153, 0.7409, 0.7919, 0.8642, 0.9507, 1.0421, 1.1281, 1.198, 1.2425, 1.2553, 1.2349,
            1.1839, 1.1093,
        ],
        vec![
            1.1635, 1.1356, 1.093, 1.0389, 0.9791, 0.9216, 0.8749, 0.8449, 0.8341, 0.8431, 0.8713,
            0.9167, 0.9735, 1.0335, 1.0885, 1.1323, 1.1616, 1.1752, 1.1729, 1.1545, 1.1207, 1.0732,
            1.016, 0.956, 0.9018, 0.8611, 0.8384, 0.8353, 0.8518, 0.8871, 0.9378, 0.9969, 1.0558,
            1.1069, 1.1454, 1.1688, 1.1762, 1.1677, 1.1432, 1.1038, 1.0519, 0.9927, 0.9339, 0.8841,
            0.85, 0.8349, 0.8393, 0.8634, 0.9052, 0.9601, 1.0202, 1.0769, 1.1235, 1.1563, 1.1735,
            1.1748, 1.1601, 1.1297, 1.085, 1.0294, 0.9694, 0.9132, 0.8688, 0.8418, 0.8343, 0.8463,
            0.8776, 0.9253,
        ],
        vec![
            1.3694, 1.3059, 1.2121, 1.0962, 0.97, 0.8477, 0.7446, 0.675, 0.6492, 0.6707, 0.7366,
            0.8372, 0.9583, 1.0848, 1.2022, 1.2985, 1.365, 1.3966, 1.3911, 1.3487, 1.2728, 1.1694,
            1.0479, 0.9212, 0.8046, 0.7131, 0.6595, 0.6519, 0.6914, 0.772, 0.8824, 1.0076, 1.1321,
            1.2424, 1.328, 1.3816, 1.3989, 1.379, 1.3231, 1.2355, 1.1238, 0.9988, 0.8741, 0.7653,
            0.6872, 0.6509, 0.6618, 0.7183, 0.812, 0.9298, 1.0566, 1.1773, 1.279, 1.3528, 1.3927,
            1.3956, 1.3614, 1.2927, 1.1946, 1.0762, 0.9496, 0.8293, 0.7308, 0.6677, 0.6494, 0.6785,
            0.7508, 0.8557,
        ],
        vec![
            1.2456, 1.1985, 1.1304, 1.0488, 0.964, 0.8867, 0.826, 0.788, 0.7744, 0.7857, 0.8215,
            0.8803, 0.9564, 1.041, 1.1233, 1.193, 1.2423, 1.266, 1.2619, 1.2302, 1.1743, 1.0999,
            1.0158, 0.9325, 0.8608, 0.8085, 0.7798, 0.7759, 0.7967, 0.8417, 0.9081, 0.9888, 1.0737,
            1.1522, 1.2149, 1.2547, 1.2678, 1.2528, 1.2112, 1.1472, 1.0679, 0.9829, 0.9029, 0.8378,
            0.7944, 0.7753, 0.781, 0.8114, 0.8652, 0.938, 1.0217, 1.1055, 1.1788, 1.2332, 1.2631,
            1.2653, 1.2397, 1.1888, 1.1179, 1.0351, 0.9507, 0.8755, 0.8183, 0.7841, 0.7746, 0.7898,
            0.8295, 0.8916,
        ],
        vec![
            0.9665, 0.9734, 0.9833, 0.9953, 1.0078, 1.0195, 1.0291, 1.0355, 1.0378, 1.0359, 1.0299,
            1.0205, 1.0089, 0.9964, 0.9844, 0.9742, 0.967, 0.9635, 0.9641, 0.9687, 0.9769, 0.9878,
            1.0001, 1.0125, 1.0236, 1.032, 1.0369, 1.0376, 1.034, 1.0266, 1.0162, 1.0041, 0.9916,
            0.9802, 0.971, 0.9651, 0.9632, 0.9654, 0.9715, 0.9809, 0.9925, 1.005, 1.017, 1.0272,
            1.0344, 1.0377, 1.0367, 1.0315, 1.0229, 1.0117, 0.9992, 0.987, 0.9763, 0.9683, 0.9639,
            0.9636, 0.9674, 0.9748, 0.9852, 0.9973, 1.0098, 1.0212, 1.0304, 1.0361, 1.0378, 1.0352,
            1.0286, 1.0188,
        ],
        vec![
            0.9341, 0.9475, 0.967, 0.9905, 1.0156, 1.0394, 1.0591, 1.0722, 1.0771, 1.073, 1.0606,
            1.0414, 1.0179, 0.9928, 0.969, 0.949, 0.935, 0.9283, 0.9295, 0.9385, 0.9544, 0.9757,
            1.0002, 1.0252, 1.0477, 1.0651, 1.0751, 1.0766, 1.0692, 1.0539, 1.0327, 1.0082, 0.9833,
            0.9607, 0.9428, 0.9315, 0.9278, 0.932, 0.9439, 0.9621, 0.985, 1.0099, 1.0343, 1.0552,
            1.0699, 1.0768, 1.0747, 1.0641, 1.0463, 1.0235, 0.9985, 0.9741, 0.9531, 0.9376, 0.9291,
            0.9285, 0.9358, 0.9503, 0.9706, 0.9946, 1.0196, 1.0429, 1.0617, 1.0736, 1.077, 1.0716,
            1.0579, 1.0379,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            1.2039, 1.1666, 1.1115, 1.0438, 0.9715, 0.904, 0.8501, 0.8159, 0.8037, 0.8139, 0.8461,
            0.8983, 0.9649, 1.0372, 1.1057, 1.1623, 1.2013, 1.2198, 1.2166, 1.1918, 1.1472, 1.0865,
            1.0159, 0.9442, 0.881, 0.8344, 0.8086, 0.805, 0.8238, 0.8641, 0.9228, 0.9929, 1.0647,
            1.1293, 1.1796, 1.211, 1.2211, 1.2095, 1.1767, 1.1253, 1.0599, 0.9878, 0.9183, 0.8606,
            0.8218, 0.8045, 0.8096, 0.837, 0.885, 0.949, 1.021, 1.0911, 1.1508, 1.1941, 1.2175,
            1.2192, 1.1992, 1.1589, 1.1013, 1.0322, 0.96, 0.8942, 0.8432, 0.8124, 0.8039, 0.8176,
            0.8532, 0.9083,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            0.9977, 1.0038, 1.0105, 1.0148, 1.0143, 1.0082, 0.9986, 0.9895, 0.9856, 0.9889, 0.9976,
            1.0074, 1.0139, 1.015, 1.0111, 1.0045, 0.9982, 0.9947, 0.9954, 0.9999, 1.0065, 1.0126,
            1.0153, 1.0125, 1.0047, 0.9947, 0.9872, 0.986, 0.9918, 1.0016, 1.0105, 1.015, 1.014,
            1.0087, 1.0018, 0.9964, 0.9945, 0.9967, 1.0023, 1.0091, 1.0142, 1.0149, 1.01, 1.0009,
            0.9913, 0.9859, 0.9876, 0.9954, 1.0054, 1.0129, 1.0153, 1.0123, 1.006, 0.9994, 0.9952,
            0.9948, 0.9986, 1.0049, 1.0115, 1.0151, 1.0137, 1.0068, 0.9969, 0.9884, 0.9857, 0.99,
            0.9993, 1.0088,
        ],
        vec![
            1.0564, 1.0539, 1.0469, 1.0322, 1.0081, 0.9757, 0.9405, 0.9122, 0.9006, 0.9103, 0.9375,
            0.9724, 1.0054, 1.0303, 1.0459, 1.0535, 1.0563, 1.057, 1.0569, 1.0558, 1.0519, 1.0422,
            1.024, 0.9963, 0.9619, 0.9282, 0.9053, 0.9019, 0.9192, 0.9506, 0.9858, 1.0162, 1.0374,
            1.0496, 1.055, 1.0567, 1.057, 1.0567, 1.0548, 1.049, 1.0363, 1.0143, 0.9835, 0.9482,
            0.9175, 0.9014, 0.9064, 0.9303, 0.9644, 0.9985, 1.0256, 1.0432, 1.0523, 1.056, 1.0569,
            1.0569, 1.0562, 1.0532, 1.0451, 1.0289, 1.0033, 0.97, 0.9352, 0.909, 0.9008, 0.9137,
            0.9429, 0.9781,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
        vec![
            1.1635, 1.1356, 1.093, 1.0389, 0.9791, 0.9216, 0.8749, 0.8449, 0.8341, 0.8431, 0.8713,
            0.9167, 0.9735, 1.0335, 1.0885, 1.1323, 1.1616, 1.1752, 1.1729, 1.1545, 1.1207, 1.0732,
            1.016, 0.956, 0.9018, 0.8611, 0.8384, 0.8353, 0.8518, 0.8871, 0.9378, 0.9969, 1.0558,
            1.1069, 1.1454, 1.1688, 1.1762, 1.1677, 1.1432, 1.1038, 1.0519, 0.9927, 0.9339, 0.8841,
            0.85, 0.8349, 0.8393, 0.8634, 0.9052, 0.9601, 1.0202, 1.0769, 1.1235, 1.1563, 1.1735,
            1.1748, 1.1601, 1.1297, 1.085, 1.0294, 0.9694, 0.9132, 0.8688, 0.8418, 0.8343, 0.8463,
            0.8776, 0.9253,
        ],
        vec![
            1.2039, 1.1666, 1.1115, 1.0438, 0.9715, 0.904, 0.8501, 0.8159, 0.8037, 0.8139, 0.8461,
            0.8983, 0.9649, 1.0372, 1.1057, 1.1623, 1.2013, 1.2198, 1.2166, 1.1918, 1.1472, 1.0865,
            1.0159, 0.9442, 0.881, 0.8344, 0.8086, 0.805, 0.8238, 0.8641, 0.9228, 0.9929, 1.0647,
            1.1293, 1.1796, 1.211, 1.2211, 1.2095, 1.1767, 1.1253, 1.0599, 0.9878, 0.9183, 0.8606,
            0.8218, 0.8045, 0.8096, 0.837, 0.885, 0.949, 1.021, 1.0911, 1.1508, 1.1941, 1.2175,
            1.2192, 1.1992, 1.1589, 1.1013, 1.0322, 0.96, 0.8942, 0.8432, 0.8124, 0.8039, 0.8176,
            0.8532, 0.9083,
        ],
        vec![
            0.8725, 0.8977, 0.935, 0.9812, 1.0315, 1.0804, 1.1217, 1.1497, 1.1601, 1.1514, 1.1249,
            1.0846, 1.0361, 0.9857, 0.939, 0.9007, 0.8743, 0.8617, 0.8639, 0.8807, 0.9109, 0.952,
            1.0004, 1.051, 1.0977, 1.1344, 1.1559, 1.159, 1.1431, 1.1107, 1.0665, 1.0165, 0.9669,
            0.923, 0.8889, 0.8677, 0.8608, 0.8687, 0.8909, 0.9257, 0.9702, 1.02, 1.0698, 1.1134,
            1.1448, 1.1594, 1.155, 1.1323, 1.0947, 1.0475, 0.9969, 0.9489, 0.9084, 0.8791, 0.8633,
            0.8621, 0.8757, 0.903, 0.942, 0.9891, 1.0396, 1.0877, 1.1273, 1.1526, 1.16, 1.1483,
            1.1193, 1.0772,
        ],
        vec![
            1.7973, 2.0128, 1.4331, 0.9845, 1.5764, 1.887, 1.5583, 0.9654, 0.9746, 1.5158, 1.814,
            1.5646, 0.9924, 1.31, 1.9561, 1.8815, 1.1672, 1.22, 1.9271, 1.9367, 1.2424, 1.1131,
            1.7796, 1.9019, 1.3777, 0.8701, 1.2095, 1.6643, 1.7275, 1.3144, 0.924, 1.5022, 1.9999,
            1.7279, 1.032, 1.4076, 2.011, 1.814, 1.0825, 1.3041, 1.9266, 1.8429, 1.1815, 0.9517,
            1.461, 1.7402, 1.5651, 1.0595, 1.0, 1.6686, 1.9767, 1.532, 0.9849, 1.5963, 2.0447,
            1.652, 0.9952, 1.507, 2.0104, 1.7194, 1.0204, 1.1607, 1.6744, 1.7347, 1.3457, 0.8794,
            1.1779, 1.7865,
        ],
        vec![
            1.1635, 1.1356, 1.093, 1.0389, 0.9791, 0.9216, 0.8749, 0.8449, 0.8341, 0.8431, 0.8713,
            0.9167, 0.9735, 1.0335, 1.0885, 1.1323, 1.1616, 1.1752, 1.1729, 1.1545, 1.1207, 1.0732,
            1.016, 0.956, 0.9018, 0.8611, 0.8384, 0.8353, 0.8518, 0.8871, 0.9378, 0.9969, 1.0558,
            1.1069, 1.1454, 1.1688, 1.1762, 1.1677, 1.1432, 1.1038, 1.0519, 0.9927, 0.9339, 0.8841,
            0.85, 0.8349, 0.8393, 0.8634, 0.9052, 0.9601, 1.0202, 1.0769, 1.1235, 1.1563, 1.1735,
            1.1748, 1.1601, 1.1297, 1.085, 1.0294, 0.9694, 0.9132, 0.8688, 0.8418, 0.8343, 0.8463,
            0.8776, 0.9253,
        ],
        vec![
            0.9028, 0.9223, 0.9509, 0.9858, 1.0235, 1.0597, 1.09, 1.1103, 1.1178, 1.1115, 1.0923,
            1.0628, 1.027, 0.9893, 0.9539, 0.9246, 0.9041, 0.8944, 0.8961, 0.9091, 0.9324, 0.9638,
            1.0003, 1.038, 1.0724, 1.0992, 1.1148, 1.117, 1.1055, 1.0819, 1.0495, 1.0123, 0.975,
            0.9416, 0.9155, 0.899, 0.8937, 0.8998, 0.917, 0.9438, 0.9775, 1.015, 1.0519, 1.0839,
            1.1067, 1.1173, 1.1141, 1.0977, 1.0702, 1.0354, 0.9977, 0.9614, 0.9305, 0.9079, 0.8956,
            0.8947, 0.9052, 0.9263, 0.9562, 0.9918, 1.0296, 1.0651, 1.094, 1.1124, 1.1177, 1.1093,
            1.0882, 1.0573,
        ],
    ];
    Database::new(
        1970,
        68,
        names.iter().map(ToString::to_string).collect(),
        speeds,
        equilibrium,
        node_factors,
    )
}
/// Import NAVO reference stations, matching each named term against the database.
fn process_navo(db: &mut Database, text: &str) -> Result<usize, String> {
    let mut lines = text.lines();
    let mut count = 0;
    while let Some(name_line) = lines.next() {
        if name_line.trim().is_empty() {
            continue;
        }
        let (_, name) = name_line.split_at(
            name_line
                .char_indices()
                .nth(1)
                .map(|p| p.0)
                .unwrap_or(name_line.len()),
        );
        let mut station = db.default_station(1);
        station.name = name.trim().to_owned();
        let header = lines.next().ok_or("Truncated NAVO station header")?;
        let fields: Vec<&str> = header.split_whitespace().collect();
        if fields.len() < 9 {
            return Err(format!("Invalid NAVO header for {}", station.name));
        }
        let latitude = number::<i32>(fields[1])?;
        let longitude = number::<i32>(fields[2])?;
        /// The last two digits are minutes of arc. Apply the sign to the complete angle.
        fn coordinate(value: i32) -> Result<f64, String> {
            let magnitude = i64::from(value).abs();
            if magnitude % 100 >= 60 {
                return Err("Invalid NAVO coordinate minutes".into());
            }
            let angle = (magnitude / 100) as f64 + (magnitude % 100) as f64 / 60.0;
            Ok(if value < 0 { -angle } else { angle })
        }
        station.latitude = coordinate(latitude)?;
        station.longitude = coordinate(longitude)?;
        station.datum_offset = number::<f64>(fields[4])?;
        let year = number::<u32>(fields[7])?;
        let constituents = number::<usize>(fields[8])?;
        if constituents > 10000 {
            return Err("Excessive NAVO constituent count".into());
        }
        station.last_date_on_station = year
            .checked_mul(10000)
            .and_then(|v| v.checked_add(601))
            .ok_or("NAVO year overflow")?;
        station.comments = format!("Year of data : {year}");
        // Each row contains up to four triples of name, amplitude and phase.
        let mut done = 0;
        while done < constituents {
            let row = lines.next().ok_or("Truncated NAVO constituent data")?;
            let values: Vec<&str> = row.split_whitespace().collect();
            let amount = (constituents - done).min(4);
            if values.len() < amount * 3 {
                return Err(format!("Invalid NAVO constituent row for {}", station.name));
            }
            for k in 0..amount {
                let constituent = values[k * 3];
                let amplitude = number::<f64>(values[k * 3 + 1])?;
                let epoch = number::<f64>(values[k * 3 + 2])?;
                let Some(index) = db.constituents.iter().position(|v| v == constituent) else {
                    eprintln!("Ignoring unknown constituent : {constituent}");
                    continue;
                };
                // The NAVO phase sentinel denotes a missing constituent epoch.
                if epoch == 999.9_f64 {
                    continue;
                }
                (station.amplitude[index], station.epoch[index]) =
                    harmonic(amplitude, epoch, "Non-finite NAVO harmonic value")?;
            }
            done += amount;
        }
        // NAVO records use meters, GMT and the mean lower low water datum.
        station.restriction = 1;
        station.confidence = 10;
        station.level_units = db
            .level_units
            .iter()
            .position(|v| v == "meters")
            .ok_or("Missing meters level unit")?;
        station.tzfile = lookup(&mut db.tzfiles, "GMT0");
        station.datum = db
            .datums
            .iter()
            .position(|v| v == "Mean Lower Low Water")
            .ok_or("Missing default datum")?;
        station.source = "IHO/NAVO ihbtides file".into();
        station.direction_units = 0;
        station.min_direction = 0;
        station.max_direction = 0;
        db.validate_station(&station)?;
        db.stations.push(station);
        count += 1;
    }
    Ok(count)
}
