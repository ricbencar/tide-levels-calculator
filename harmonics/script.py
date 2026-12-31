#!/usr/bin/env python3
"""Merge the two local TCD 2.2 databases. Run with Python 3.10 or later.

Read portugal.tcd and world.tcd beside this script. Write harmonics.tcd
in the same directory after validating the result. Both input files stay
unchanged.

One case-insensitive name identifies each constituent. Portugal supplies
the spelling, speed, equilibrium arguments and nodal factors of shared
constituents. Only years present in both databases are written. Station
measurements and corrections stay in their original packed integer form.
Run python script.py on Windows or python3 script.py on Linux. The bundled
restore_tide_db.exe (Windows) or restore_tide_db (Linux) verifies the staged output.
"""

from __future__ import annotations

import io
import os
import shutil
import subprocess
import sys
import zlib
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

FOLDER = Path(__file__).resolve().parent
WORLD = FOLDER / "world.tcd"
OUTPUT = FOLDER / "harmonics.tcd"
PORTUGAL = FOLDER / "portugal.tcd"

END = b"[END OF ASCII HEADER DATA]"
# The binary lookup tables occur in this order, independently of header order.
COUNTS = {
    "LEVEL UNIT": "LEVEL UNIT TYPES",
    "DIRECTION UNIT": "DIRECTION UNIT TYPES",
    "RESTRICTION": "RESTRICTION TYPES",
    "TZFILE": "TZFILES",
    "COUNTRY": "COUNTRIES",
    "DATUM": "DATUM TYPES",
    "LEGALESE": "LEGALESE TYPES",
    "CONSTITUENT": "CONSTITUENTS",
}
ARRAYS = ("SPEED", "EQUILIBRIUM", "NODE")


def slots(header, key):
    if key in ("LEVEL UNIT", "DIRECTION UNIT", "CONSTITUENT"):
        return header[COUNTS[key]]
    return 1 << header[key + " BITS"]


def unpack(stream, count, bits, offset):
    """Read an MSB-first array. Each array starts at a byte boundary."""
    size = (count * bits + 7) // 8
    block = stream.read(size)
    if len(block) != size:
        raise ValueError("Truncated harmonic array")
    result = []
    value = used = 0
    for byte in block:
        value = (value << 8) | byte
        used += 8
        while used >= bits and len(result) < count:
            used -= bits
            result.append((value >> used) + offset)
            value &= (1 << used) - 1
    return result


def pack(values, bits, offset):
    out = bytearray()
    value = used = 0
    for number in values:
        delta = number - offset
        if not 0 <= delta < (1 << bits):
            raise ValueError("Harmonic value exceeds the selected bit width")
        value = (value << bits) | delta
        used += bits
        while used >= 8:
            used -= 8
            out.append(value >> used)
            value &= (1 << used) - 1
    if used:
        out.append(value << (8 - used))
    return out


@dataclass
class Database:
    header: dict[str, int | str]
    tables: dict[str, list[str]]
    arrays: dict[str, list[int]]
    records: list[bytes]

    @classmethod
    def read(cls, data):
        text, marker, _ = data.partition(END)
        if not marker:
            raise ValueError("Missing TCD header terminator")
        h = {}
        for line in text.decode("ascii").splitlines():
            field, value = line.split(" = ", 1)
            key = field.strip("[]")
            if key in h:
                raise ValueError(f"Duplicate TCD header field {key}")
            h[key] = int(value) if value.lstrip("-").isdigit() else value

        size = h["HEADER SIZE"]
        version = h["MAJOR REV"], h["MINOR REV"]
        layout = h["RECORD SIZE BITS"], h["RECORD TYPE BITS"]
        if version != (2, 2) or layout != (16, 4):
            raise ValueError("Expected TCD 2.2 with 16-bit record lengths")
        if not len(text) + len(END) <= size <= len(data) - 4 or h["END OF FILE"] != len(data):
            raise ValueError("Invalid TCD file or header size")
        if zlib.crc32(data[:size]) != int.from_bytes(data[size:size + 4], "big"):
            raise ValueError("Invalid TCD header checksum")
        if any(not 1 <= v <= 32 for k, v in h.items() if k.endswith(" BITS")):
            raise ValueError("Invalid TCD field width")

        stream = io.BytesIO(data)
        stream.seek(size + 4)
        tables = {}
        for key, field in COUNTS.items():
            n, width, capacity = h[field], h[key + " SIZE"], slots(h, key)
            if not 0 < n <= capacity or width <= 0 or capacity * width > len(data):
                raise ValueError(f"Invalid {key} table size")
            block = stream.read(capacity * width)
            if len(block) != capacity * width:
                raise ValueError(f"Truncated {key} table")
            tables[key] = [
                block[i:i + width].partition(b"\0")[0].decode("latin-1")
                for i in range(0, n * width, width)
            ]
            if capacity > n and not block[n * width:].startswith(b"__END__"):
                raise ValueError(f"Missing terminator for {key}")
        names = tables["CONSTITUENT"]
        if any(not name.strip() for name in names):
            raise ValueError("Empty constituent name")

        arrays = {}
        for key in ARRAYS:
            count = len(names) * (1 if key == "SPEED" else h["NUMBER OF YEARS"])
            if count <= 0:
                raise ValueError("Empty TCD harmonic array")
            arrays[key] = unpack(stream, count, h[key + " BITS"], h[key + " OFFSET"])

        records = []
        for _ in range(h["NUMBER OF RECORDS"]):
            prefix = stream.read(2)
            length = int.from_bytes(prefix, "big")
            if length <= 2:
                raise ValueError("Invalid station length")
            record = prefix + stream.read(length - 2)
            if len(record) != length:
                raise ValueError("Truncated station record")
            records.append(record)
        if stream.tell() != len(data) or not records:
            raise ValueError("Invalid TCD station count")
        return cls(h, tables, arrays, records)

    def encode(self):
        """Pack all arrays using their integer precision and rebuild the header CRC."""
        h = self.header
        body = bytearray()
        for key, items in self.tables.items():
            width, capacity = h[key + " SIZE"], slots(h, key)
            entries = items if capacity == len(items) else [*items, "__END__"]
            if len(entries) > capacity or any(len(s) >= width for s in entries):
                raise ValueError(f"Insufficient space for {key} table")
            for item in entries:
                body.extend(item.encode("latin-1").ljust(width, b"\0"))
            body.extend(bytes((capacity - len(entries)) * width))

        for key, values in self.arrays.items():
            low, high = min(values), max(values)
            h[key + " OFFSET"] = low
            bits = max(h[key + " BITS"], (high - low).bit_length())
            h[key + " BITS"] = bits
            body.extend(pack(values, bits, low))
        for record in self.records:
            body.extend(record)

        size = h["HEADER SIZE"]
        h["END OF FILE"] = size + 4 + len(body)
        lines = "".join(f"[{key}] = {value}\n" for key, value in h.items())
        header = lines.encode("ascii") + END + b"\n"
        if len(header) > size:
            raise ValueError("TCD ASCII header does not fit")
        header = header.ljust(size, b"\0")
        return header + zlib.crc32(header).to_bytes(4, "big") + body


class Record:
    """Edit only packed indices in a station record, preserving all other bits."""

    def __init__(self, data, header):
        self.value = int.from_bytes(data, "big")
        self.left = 8 * len(data)
        self.header = header

    def take(self, bits):
        self.left -= bits
        if self.left < 0:
            raise ValueError("Station field extends beyond its record")
        return (self.value >> self.left) & ((1 << bits) - 1)

    def field(self, key):
        return self.take(self.header[key + " BITS"])

    def text(self):
        # Strings are NUL-terminated but need not start on a byte boundary.
        count, padding = divmod(self.left, 8)
        block = ((self.value >> padding) & ((1 << (count * 8)) - 1)).to_bytes(count, "big")
        end = block.find(b"\0")
        if end < 0:
            raise ValueError("Unterminated station text")
        self.left -= (end + 1) * 8
        return block[:end].decode("latin-1")

    def remap(self, key, indices):
        old = self.field(key)
        if old >= len(indices):
            raise ValueError(f"Invalid {key} index {old}")
        new = indices[old]
        if new >= 1 << self.header[key + " BITS"]:
            raise ValueError(f"New {key} index exceeds its field width")
        self.value ^= (old ^ new) << self.left
        return new


def stations(db, tables, base, names):
    """Translate the station and lookup references into the merged numbering."""
    maps = {}
    for key, items in db.tables.items():
        normalize = str.casefold if key == "CONSTITUENT" else str
        index = {normalize(s): i for i, s in enumerate(tables[key])}
        maps[key] = [index[normalize(s)] for s in items]

    station_ids = range(base, base + len(db.records))
    main = set()
    links = set()
    h = db.header
    for number, data in enumerate(db.records, start=base):
        r = Record(data, h)
        r.field("RECORD SIZE")
        kind = r.field("RECORD TYPE")
        r.field("LATITUDE")
        r.field("LONGITUDE")
        r.remap("TZFILE", maps["TZFILE"])
        name = r.text()
        if name.casefold() in names:
            raise ValueError(f"Duplicate station name: {name}")
        names.add(name.casefold())
        if kind == 1:
            if r.field("STATION") != (1 << h["STATION BITS"]) - 1:
                raise ValueError(f"Invalid reference marker for {name}")
            main.add(number)
        elif kind == 2:
            links.add(r.remap("STATION", station_ids))
        else:
            raise ValueError(f"Unknown station type {kind} for {name}")
        r.remap("COUNTRY", maps["COUNTRY"])
        r.text()  # Source
        r.remap("RESTRICTION", maps["RESTRICTION"])
        r.text()  # Comments
        r.text()  # Notes
        r.remap("LEGALESE", maps["LEGALESE"])
        r.text()  # Station ID context
        r.text()  # Station ID
        r.field("DATE")
        r.text()  # Extra fields
        r.remap("DIRECTION UNIT", maps["DIRECTION UNIT"])
        r.take(2 * h["DIRECTION BITS"])
        r.remap("LEVEL UNIT", maps["LEVEL UNIT"])

        if kind == 1:
            r.field("DATUM OFFSET")
            r.remap("DATUM", maps["DATUM"])
            for key in ("TIME", "DATE", "MONTHS ON STATION", "DATE", "CONFIDENCE VALUE"):
                r.field(key)
            seen = set()
            for _ in range(r.field("CONSTITUENT")):
                index = r.remap("CONSTITUENT", maps["CONSTITUENT"])
                if index in seen:
                    raise ValueError(f"Duplicate constituent in {name}")
                seen.add(index)
                r.take(h["AMPLITUDE BITS"] + h["EPOCH BITS"])
        else:
            # High/low corrections and the two slack-water times are unchanged.
            r.take(4 * h["TIME BITS"] + 2 * (h["LEVEL ADD BITS"] + h["LEVEL MULTIPLY BITS"]))
        if r.left >= 8:
            raise ValueError(f"Unexpected data at end of station {name}")
        yield r.value.to_bytes(len(data), "big")
    if not links <= main:
        raise ValueError("A subordinate station does not point to a reference station")


def merge(world, portugal):
    """Preserve station data while combining the two astronomical tables."""
    h = world.header.copy()
    array_widths = {a + " BITS" for a in ARRAYS}
    for key, value in h.items():
        if key.endswith((" BITS", " SCALE")) and key not in array_widths:
            if portugal.header[key] != value:
                raise ValueError(f"Incompatible input formats for {key}")

    start = max(db.header["START YEAR"] for db in (world, portugal))
    end = min(db.header["START YEAR"] + db.header["NUMBER OF YEARS"] for db in (world, portugal))
    if end <= start:
        raise ValueError("The databases have no common years")
    years = end - start
    h["START YEAR"], h["NUMBER OF YEARS"] = start, years

    # The first definition wins. Both Sa and SA point at the same row.
    # Preserve the Portuguese constituent order for unchanged summation.
    selected = {}
    for db in (portugal, world):
        for i, name in enumerate(db.tables["CONSTITUENT"]):
            selected.setdefault(name.casefold(), (db, i, name))
    if len(selected) > min(255, (1 << h["CONSTITUENT BITS"]) - 1):
        raise ValueError("Constituent count exceeds the TCD writer limit")

    tables = {}
    for key, count in COUNTS.items():
        if key == "CONSTITUENT":
            items = [name for _, _, name in selected.values()]
        else:
            items = list(dict.fromkeys(world.tables[key] + portugal.tables[key]))
        tables[key] = items
        h[count] = len(items)

    arrays = {key: [] for key in ARRAYS}
    for db, i, _ in selected.values():
        arrays["SPEED"].append(db.arrays["SPEED"][i])
        first = i * db.header["NUMBER OF YEARS"] + start - db.header["START YEAR"]
        for key in ("EQUILIBRIUM", "NODE"):
            arrays[key].extend(db.arrays[key][first:first + years])

    h["NUMBER OF RECORDS"] = len(world.records) + len(portugal.records)
    if h["NUMBER OF RECORDS"] > 1 << (h["STATION BITS"] - 1):
        raise ValueError("Station count exceeds the signed reference field")
    names = set()
    records = list(stations(world, tables, 0, names))
    records.extend(stations(portugal, tables, len(world.records), names))
    h["LAST MODIFIED"] = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    return Database(h, tables, arrays, records)


def verify(path, expected, restore):
    """Check all packed values and have the project's independent reader open the file."""
    if Database.read(path.read_bytes()) != expected:
        raise ValueError("The staged TCD did not pass the binary read-back check")

    export = path.with_suffix("")
    if sys.platform == "linux" and not os.access(restore, os.X_OK):
        # ZIP extraction can drop execute permissions. Use a private executable copy.
        restore = Path(shutil.copyfile(restore, path.parent / restore.name))
        restore.chmod(0o700)
    result = subprocess.run(
        [restore, path.name, export.name], cwd=path.parent, capture_output=True, check=False
    )
    if result.returncode:
        reason = (result.stderr or result.stdout).decode(errors="replace").strip()
        raise ValueError(f"{restore.name} failed: {reason}")

    names = expected.tables["CONSTITUENT"]
    if len(set(map(str.casefold, names))) != len(names):
        raise ValueError("Duplicate constituent in merged output")
    with export.with_suffix(".txt").open(encoding="latin-1") as file:
        rows = (line for line in file if line.strip() and not line.startswith("#"))
        if int(next(rows, "0")) != len(names):
            raise ValueError("Restored constituent count does not match")
        for name in names:
            if next(rows, "").split()[:1] != [name]:
                raise ValueError(f"Restored constituent order differs at {name}")
        references = sum(line.startswith("# BEGIN HOT COMMENTS") for line in file)

    xml = export.with_suffix(".xml")
    subordinates = xml.read_bytes().count(b"<subordinatestation ") if xml.exists() else 0
    expected_refs = sum(record[2] >> 4 == 1 for record in expected.records)
    if references != expected_refs or references + subordinates != len(expected.records):
        raise ValueError("Restored station counts do not match")
    return references, subordinates


def publish(path, destination):
    """Keep the destination permissions and replace a complete file at once."""
    if sys.platform == "linux":
        if destination.exists():
            shutil.copymode(destination, path)
        path.replace(destination)
        return
    with NamedTemporaryFile(dir=destination.parent, delete=False) as pending:
        temp = Path(pending.name)
        try:
            pending.write(path.read_bytes())
        except BaseException:
            pending.close()
            temp.unlink(missing_ok=True)
            raise
    try:
        temp.replace(destination)
    finally:
        temp.unlink(missing_ok=True)


def main():
    if sys.platform == "win32":
        restore = FOLDER / "restore_tide_db.exe"
    elif sys.platform == "linux":
        restore = FOLDER / "restore_tide_db"
    else:
        raise ValueError(f"No bundled verification tool for {sys.platform}. Use Windows or Linux.")
    if not restore.is_file():
        raise FileNotFoundError(f"Missing verification tool: {restore}")
    world = Database.read(WORLD.read_bytes())
    portugal = Database.read(PORTUGAL.read_bytes())
    merged = merge(world, portugal)
    h = merged.header

    # Stage on the destination volume. Keep any existing output intact
    # until both the binary read-back and the independent export succeed.
    with TemporaryDirectory(prefix="merge-", dir=FOLDER) as folder:
        candidate = Path(folder) / OUTPUT.name
        candidate.write_bytes(merged.encode())
        references, subordinates = verify(candidate, merged, restore)
        changed = True
        if OUTPUT.exists():
            # A rerun with identical inputs should leave the timestamp alone.
            try:
                prior = Database.read(OUTPUT.read_bytes())
            except (ValueError, KeyError):
                pass  # Replace a damaged output with the verified candidate.
            else:
                prior.header["LAST MODIFIED"] = h["LAST MODIFIED"]
                changed = prior != merged
        for ext in (".txt", ".xml"):
            export = candidate.with_suffix(ext)
            if export.exists():
                publish(export, OUTPUT.with_suffix(ext))
        if changed:
            publish(candidate, OUTPUT)

    shared = (
        len(world.tables["CONSTITUENT"]) + len(portugal.tables["CONSTITUENT"])
        - h["CONSTITUENTS"]
    )
    print(f"{'Created' if changed else 'Verified'} {OUTPUT}")
    print(f"{h['NUMBER OF RECORDS']:,} stations ({references:,} reference, {subordinates:,} subordinate)")
    print(f"{h['CONSTITUENTS']} unique constituents, {shared} shared names using Portugal's definitions")
    print(f"Years: {h['START YEAR']} to {h['START YEAR'] + h['NUMBER OF YEARS'] - 1}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as error:
        sys.exit(f"Merge failed: {error}")
