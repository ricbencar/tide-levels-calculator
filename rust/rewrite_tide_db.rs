// ============================================================================
// rewrite_tide_db.rs
//
// Read an existing TCD database (version 1 or 2) and rewrite its station
// records into a newly encoded version 2 database.
//
// The embedded reader checks the header checksum and decodes constituent tables,
// lookup values and scaled, bit-packed station fields. Reference stations are
// processed before subordinate stations so their links can be rebuilt in the output.
// Coordinates retain five decimal places. Other fields follow legacy rounding,
// metadata transformations and subordinate-name limits; it is not a lossless copy.
// The version 2 writer rebuilds the binary tables, record layout and checksum.
// Existing version 2 outputs can receive appended records, and legacy zone names
// are retained. If no input path is supplied, harmonics.tcd beside the executable
// is used as the source database.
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
//   rustc --edition=2021 --target x86_64-pc-windows-gnu -C linker=gcc -C opt-level=3 -C codegen-units=1 -C lto=fat -C target-cpu=native -C prefer-dynamic=no -C panic=unwind -C strip=symbols "rewrite_tide_db.rs" -o "rewrite_tide_db.exe"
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
//     rewrite_tide_db.rs -o rewrite_tide_db
// ============================================================================

mod tcd {
    use std::{collections::BTreeMap, fs, path::Path};

    /// Type 1 supplies harmonics. Type 2 identifies a reference station and its corrections.
    #[derive(Clone, Default)]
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
    fn latin1(bytes: &[u8]) -> String {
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
    pub(super) fn clip(s: &str) -> &str {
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

use std::path::{Path, PathBuf};
use tcd::Database;
fn table_value(table: &[String], index: usize) -> &str {
    table.get(index).map(String::as_str).unwrap_or("Unknown")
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
/// Remap the source label into the destination table, reusing existing entries.
fn add_lookup(table: &mut Vec<String>, value: &str) -> usize {
    let value = tcd::clip(value);
    if let Some(i) = table.iter().position(|v| v == value) {
        i
    } else {
        table.push(value.to_string());
        table.len() - 1
    }
}
/// Reproduce the decimal rounding of a text export followed by a fresh import.
fn fixed_text(v: f64, precision: usize) -> f64 {
    format!("{v:.precision$}").parse().unwrap_or(v)
}
/// Match the legacy attribute reader, which stops at the first double quote.
fn xml_value(s: &str) -> &str {
    s.split('"').next().unwrap_or("")
}
/// Rebuild station records using the legacy text and XML conversion rules.
/// Return the destination, the number appended and any recoverable diagnostics.
fn rewrite_database(
    input: &Database,
    existing: Option<Database>,
) -> Result<(Database, usize, Vec<String>), String> {
    let mut out = if let Some(d) = existing {
        if d.major_rev < 2 {
            return Err(
                "Existing output database is read-only version 1; select a new output file".into(),
            );
        }
        // Appending is safe only when the existing tables match at export precision.
        if d.constituents != input.constituents
            || d.start_year != input.start_year
            || d.number_of_years != input.number_of_years
            || d.speeds.len() != input.speeds.len()
            || d.speeds
                .iter()
                .zip(&input.speeds)
                .any(|(a, b)| (a - fixed_text(*b, 7)).abs() > 5.1e-8)
            || d.equilibrium.iter().zip(&input.equilibrium).any(|(a, b)| {
                a.iter()
                    .zip(b)
                    .any(|(actual, source)| (*actual - fixed_text(*source, 2)).abs() > 1e-9)
            })
            || d.node_factors
                .iter()
                .zip(&input.node_factors)
                .any(|(a, b)| {
                    a.iter()
                        .zip(b)
                        .any(|(actual, source)| (*actual - fixed_text(*source, 4)).abs() > 1e-9)
                })
        {
            return Err("Existing database has incompatible constituent definitions".into());
        }
        d
    } else {
        Database::new(
            input.start_year,
            input.number_of_years,
            input.constituents.clone(),
            input.speeds.iter().map(|&v| fixed_text(v, 7)).collect(),
            input
                .equilibrium
                .iter()
                .map(|r| r.iter().map(|&v| fixed_text(v, 2)).collect())
                .collect(),
            input
                .node_factors
                .iter()
                .map(|r| r.iter().map(|&v| fixed_text(v, 4)).collect())
                .collect(),
        )?
    };
    let degrees_true = out
        .dir_units
        .iter()
        .position(|v| v == "degrees true")
        .unwrap_or(0);
    let mut written = 0;
    let mut diagnostics = Vec::new();
    let mut pending_comments = String::new();
    // Record the new indices as references are appended. The second pass can
    // then resolve subordinates regardless of their original position.
    let mut reference_index: Vec<Option<usize>> = vec![None; input.stations.len()];
    for kind in [1, 2] {
        for (original_index, original) in input
            .stations
            .iter()
            .enumerate()
            .filter(|(_, s)| s.record_type == kind)
        {
            if kind == 2 {
                if !original.comments.is_empty() {
                    pending_comments.push_str(
                        original
                            .comments
                            .strip_suffix('\n')
                            .unwrap_or(&original.comments),
                    );
                    pending_comments.push('\n');
                }
                let mut name = original.name.replace('"', "'");
                if original.legalese != 0 {
                    name.push_str(" - ");
                    name.push_str(table_value(&input.legaleses, original.legalese));
                }
                // Include the surrounding XML markup in the legacy station name limit.
                if 26 + xml_value(&name).chars().count() >= 90 {
                    continue;
                }
            }
            add_lookup(&mut out.restrictions, "Non-commercial use only");
            let mut s = original.clone();
            s.direction_units = degrees_true;
            s.latitude = fixed_text(s.latitude, 5);
            s.longitude = fixed_text(s.longitude, 5);
            s.xfields.clear();
            s.legalese = 0;
            if original.legalese != 0 {
                s.name.push_str(" - ");
                s.name
                    .push_str(table_value(&input.legaleses, original.legalese));
            }
            let level = table_value(&input.level_units, original.level_units);
            s.country = add_lookup(
                &mut out.countries,
                table_value(&input.countries, original.country),
            );
            s.tzfile = add_lookup(
                &mut out.tzfiles,
                table_value(&input.tzfiles, original.tzfile),
            );
            s.restriction = add_lookup(
                &mut out.restrictions,
                table_value(&input.restrictions, original.restriction),
            );
            if kind == 1 {
                if s.name.chars().count() >= 89 {
                    return Err(format!(
                        "Name '{}' exceeds the text migration limit of 88 characters",
                        s.name
                    ));
                }
                s.level_units = out
                    .level_units
                    .iter()
                    .position(|v| v == level)
                    .ok_or_else(|| format!("Invalid level units for record - {}", s.name))?;
                s.datum = add_lookup(&mut out.datums, table_value(&input.datums, original.datum));
                s.datum_offset = fixed_text(s.datum_offset, 4);
                s.reference_station = -1;
                for (a, e) in s.amplitude.iter_mut().zip(&mut s.epoch) {
                    *a = fixed_text(*a, 4);
                    *e = fixed_text(*e, 2);
                    if *a < 0.0 {
                        *a = -*a;
                        *e += 180.0;
                    }
                    *e = e.rem_euclid(360.0);
                }
                s.flood_begins = 2560;
                s.ebb_begins = 2560;
            } else {
                s.name = original.name.replace('"', "'");
                if original.legalese != 0 {
                    s.name.push_str(" - ");
                    s.name
                        .push_str(table_value(&input.legaleses, original.legalese));
                }
                s.name = xml_value(&s.name).to_string();
                let ref_name = input
                    .stations
                    .get(original.reference_station as usize)
                    .map(|s| xml_value(&s.name))
                    .unwrap_or("Unknown");
                // A skipped reference has no output index.
                // Report its dependent station and move on.
                let Some(reference) = usize::try_from(original.reference_station)
                    .ok()
                    .and_then(|index| reference_index.get(index))
                    .copied()
                    .flatten()
                else {
                    diagnostics.push(format!(
                        "Can't find reference station {ref_name} for station {}",
                        s.name
                    ));
                    continue;
                };
                s.reference_station = reference as i32;
                s.level_units = out.stations[reference].level_units;
                s.comments = std::mem::take(&mut pending_comments);
                s.country = add_lookup(
                    &mut out.countries,
                    xml_value(table_value(&input.countries, original.country)),
                );
                s.tzfile = add_lookup(
                    &mut out.tzfiles,
                    xml_value(table_value(&input.tzfiles, original.tzfile)),
                );
                s.restriction = add_lookup(
                    &mut out.restrictions,
                    xml_value(table_value(&input.restrictions, original.restriction)),
                );
                s.source = xml_value(&s.source).to_string();
                s.notes = xml_value(&s.notes.replace('\n', " ")).to_string();
                s.station_id = xml_value(&s.station_id).to_string();
                s.station_id_context = xml_value(&s.station_id_context).to_string();
                // Multipliers are dimensionless. Only additive
                // corrections require explicit level units.
                if s.min_level_add != 0.0 || s.max_level_add != 0.0 {
                    s.level_units = out
                        .level_units
                        .iter()
                        .position(|v| v == level)
                        .ok_or("Invalid subordinate level units")?;
                }
                for v in [
                    &mut s.min_level_add,
                    &mut s.max_level_add,
                    &mut s.min_level_multiply,
                    &mut s.max_level_multiply,
                ] {
                    *v = fixed_text(*v, 3);
                }
                if s.min_direction != 361 || s.max_direction != 361 {
                    s.direction_units = out
                        .dir_units
                        .iter()
                        .position(|v| v == table_value(&input.dir_units, original.direction_units))
                        .unwrap_or(s.direction_units);
                }
                if s.min_direction != 361 {
                    s.min_direction %= 360;
                }
                if s.max_direction != 361 {
                    s.max_direction %= 360;
                }
                // Clear reference-only fields before validating the subordinate record.
                s.datum_offset = 0.0;
                s.datum = 0;
                s.zone_offset = 0;
                s.expiration_date = 0;
                s.months_on_station = 0;
                s.last_date_on_station = 0;
                s.confidence = 0;
                s.amplitude.fill(0.0);
                s.epoch.fill(0.0);
            }
            out.validate_station(&s)?;
            if kind == 1 {
                reference_index[original_index] = Some(out.stations.len());
            }
            out.stations.push(s);
            written += 1;
        }
    }
    Ok((out, written, diagnostics))
}
/// Reject an in-place rewrite and load any existing destination before appending.
fn run_rewrite(args: &[std::ffi::OsString]) -> Result<(), String> {
    let (input, mut output) = match args.len() {
        2 => (default_database()?, PathBuf::from(&args[1])),
        n if n >= 3 => (PathBuf::from(&args[1]), PathBuf::from(&args[2])),
        _ => {
            println!("Usage: rewrite_tide_db infile outfile");
            return Ok(());
        }
    };
    if !output
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("tcd"))
    {
        output = appended(&output, ".tcd");
    }
    let (input_db, input_path) = open_database(&input)?;
    if output.exists() {
        let source = std::fs::canonicalize(&input_path)
            .map_err(|e| format!("{}: {e}", input_path.display()))?;
        let destination =
            std::fs::canonicalize(&output).map_err(|e| format!("{}: {e}", output.display()))?;
        if source == destination {
            return Err("Input and output databases must be different files".into());
        }
    }
    let existing = if output.exists() {
        Some(Database::read(&output)?)
    } else {
        None
    };
    let (out, count, diagnostics) = rewrite_database(&input_db, existing)?;
    for message in diagnostics {
        eprintln!("{message}");
    }
    out.write(&output)?;
    eprintln!("{count} records written");
    Ok(())
}

fn main() {
    let a: Vec<_> = std::env::args_os().collect();
    if let Err(e) = run_rewrite(&a) {
        eprintln!("{e}");
        std::process::exit(-1);
    }
}
