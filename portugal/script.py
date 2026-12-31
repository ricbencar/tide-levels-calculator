#!/usr/bin/env python3
"""Build the Portugal XTide database in the current working directory.

Run python script.py (Windows) or python3 script.py (Linux) in the directory
containing constants.txt, offsets.xml and congen_input.txt. The build uses the
native congen, build_tide_db and restore_tide_db executables beside this script
and writes portugal.tcd, portugal.txt and portugal.xml to the working directory.
"""
import argparse
import hashlib
import math
import os
from pathlib import Path
import re
import shlex
import struct
import unicodedata
import shutil
import subprocess
import sys
import tempfile
import zlib
import xml.etree.ElementTree as ET


START_YEAR = 1700
END_YEAR = 2100
OUTPUT = "portugal.tcd"
REQUIRED_MAIN = {"Albufeira, Algarve, Portugal", "Nazare, Portugal", "Sagres, Algarve, Portugal"}

DATUM = "ZH"


def station_key(name):
    # The historic files use both "Ponte cais" and "Ponte Cais".
    text = unicodedata.normalize("NFD", " ".join(name.casefold().split()))
    return "".join(c for c in text if not unicodedata.combining(c))


def check_position(name, latitude, longitude):
    if not (-90 <= latitude <= 90 and -180 <= longitude <= 180):
        raise ValueError(f"Invalid coordinates for {name}")


def required_file(root, name):
    path = root / name
    if not path.is_file():
        raise FileNotFoundError(f"Required file missing: {path}")
    return path


def bundled_tool(name, work):
    root = Path(__file__).resolve().parent
    if sys.platform == "win32":
        return required_file(root, name + ".exe")
    if sys.platform != "linux":
        raise RuntimeError(f"No bundled {name} executable for {sys.platform}. Use Windows or Linux.")
    tool = required_file(root, name)
    if not os.access(tool, os.X_OK):
        # ZIP archives can lose execute bits. Run a private copy in that case.
        tool = Path(shutil.copyfile(tool, work / name))
        tool.chmod(0o700)
    return tool


def data_lines(raw):
    """Read the legacy Latin-1 text format without changing the source bytes."""
    return [
        line.strip()
        for line in raw.decode("latin-1").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]


def validate_congen(raw):
    """Validate the generated constituent list and both annual tables."""
    tokens = iter(" ".join(data_lines(raw)).split())
    try:
        count = int(next(tokens))
        if not 1 <= count <= 255:
            raise ValueError(f"Invalid constituent count: {count}")
        names = []
        for _ in range(count):
            name = next(tokens)
            speed = float(next(tokens))
            if not math.isfinite(speed) or speed < 0:
                raise ValueError(f"Invalid speed for {name}")
            names.append(name)
        if len(set(names)) != count:
            raise ValueError("Duplicate constituent identifiers")
        first = int(next(tokens))
        if first != START_YEAR:
            raise ValueError(f"Unexpected start year: {first}")
        years = END_YEAR - START_YEAR + 1
        for label in ("equilibrium arguments", "node factors"):
            if int(next(tokens)) != years:
                raise ValueError(f"Incorrect year count for {label}")
            for name in names:
                if next(tokens) != name:
                    raise ValueError(f"Incorrect {label} order at {name}")
                for _ in range(years):
                    value = float(next(tokens))
                    if not math.isfinite(value):
                        raise ValueError(f"Invalid {label} for {name}")
                    if label == "node factors" and value <= 0:
                        raise ValueError(f"Non-positive node factor for {name}")
                    if label == "equilibrium arguments" and not 0 <= value <= 360:
                        raise ValueError(f"Invalid equilibrium angle for {name}")
            if next(tokens) != "*END*":
                raise ValueError(f"Missing *END* after {label}")
        if next(tokens, None) is not None:
            raise ValueError("Unexpected content after the annual tables")
    except StopIteration as exc:
        raise ValueError("Truncated congen output") from exc
    if not raw.endswith((b"\n", b"\r")):
        raise ValueError("Congen output has no final line ending; unsafe to concatenate")
    return names


def validate_constants(raw, names):
    """Verify positional alignment; never rewrite or repair constants.txt."""
    blocks = raw.decode("latin-1").split("# BEGIN HOT COMMENTS")[1:]
    lines = data_lines(raw)
    size = 3 + len(names)
    if not lines or len(lines) % size:
        raise ValueError("constants.txt does not contain complete station blocks")
    if len(blocks) != len(lines) // size:
        raise ValueError("Expected one metadata block per reference station")
    stations = []
    for i, block in zip(range(0, len(lines), size), blocks):
        station = lines[i]
        if re.findall(r"^# datum:[ \t]*(\S+)[ \t]*\r?$", block, re.M) != [DATUM]:
            raise ValueError(f"Expected datum {DATUM} at {station}")
        fields = re.findall(r"^# !(latitude|longitude):[ \t]*(\S+)", block, re.M)
        coords = dict(fields)
        if len(fields) != 2 or len(coords) != 2:
            raise ValueError(f"Missing or duplicate coordinates for {station}")
        check_position(station, float(coords["latitude"]), float(coords["longitude"]))
        stations.append(station)
        datum = lines[i + 2].split()
        if len(datum) != 2 or datum[1] != "meters" or not math.isfinite(float(datum[0])):
            raise ValueError(f"Invalid datum at {station}")
        for name, line in zip(names, lines[i + 3:i + size]):
            parts = line.split()
            if len(parts) != 3 or parts[0] not in (name, "x"):
                raise ValueError(
                    f"Constituent order mismatch at {station}: "
                    f"expected {name} or x, found {line!r}"
                )
            amp, phase = map(float, parts[1:])
            if not (math.isfinite(amp) and amp >= 0 and 0 <= phase <= 360):
                raise ValueError(f"Invalid harmonic constant at {station}: {line}")
            if parts[0] == "x" and (amp != 0 or phase != 0):
                raise ValueError(f"Non-zero placeholder at {station}: {line}")
        if station in REQUIRED_MAIN and not any(
                row.split()[0] == "M2" and float(row.split()[1]) > 0
                for row in lines[i + 3:i + size]):
            raise ValueError(f"Missing M2 harmonic for {station}")
    if REQUIRED_MAIN.difference(stations):
        raise ValueError(f"Missing main stations: {sorted(REQUIRED_MAIN.difference(stations))}")
    if len(set(map(station_key, stations))) != len(stations):
        raise ValueError("Duplicate reference station names in constants.txt")
    return stations


def validate_offsets(raw, reference_stations):
    """Check station identity, reference links and high/low corrections."""
    document = ET.fromstring(raw)
    if document.tag != "document":
        raise ValueError("Expected <document> root in offsets XML")
    references = set(reference_stations)
    seen = set(map(station_key, references))
    links = {}
    for station in document:
        if station.tag != "subordinatestation":
            raise ValueError(f"Unexpected offsets element: {station.tag}")
        name = station.get("name", "").strip()
        reference = station.get("reference")
        if not name or station_key(name) in seen:
            raise ValueError(f"Missing, duplicate or already main station: {name}")
        if reference not in references:
            raise ValueError(f"Unknown reference station for {name}: {reference}")
        seen.add(station_key(name))
        check_position(name, float(station.attrib["latitude"]), float(station.attrib["longitude"]))
        for event in ("max", "min"):
            group = station.find(f"offsets/{event}")
            if group is None or sorted(e.tag for e in group) != ["leveladd", "levelmultiply", "timeadd"]:
                raise ValueError(f"Incomplete or duplicate {event} offsets for {name}")
            time = group.find("timeadd").get("value", "")
            if not re.fullmatch(r"[+-]\d{2}:[0-5]\d", time):
                raise ValueError(f"Invalid {event} time offset for {name}: {time}")
            add = group.find("leveladd")
            factor = float(group.find("levelmultiply").attrib["value"])
            if (not math.isfinite(factor) or factor <= 0 or add.get("units") != "meters"
                    or not math.isfinite(float(add.attrib["value"]))):
                raise ValueError(f"Invalid {event} level offsets for {name}")
        links[name] = reference
    return links


def validate_tcd(path, constituents, stations, links):
    """Check the newly generated TCD header, size, date range and checksum."""
    data = path.read_bytes()
    marker = b"[END OF ASCII HEADER DATA]"
    end = data.find(marker)
    if end < 0:
        raise ValueError("TCD ASCII header terminator is missing")
    header = {}
    for line in data[:end].decode("ascii").splitlines():
        key, value = line.split("=", 1)
        header[key.strip().strip("[]")] = value.strip()
    size = int(header["HEADER SIZE"])
    if size <= end + len(marker) or len(data) < size + 4:
        raise ValueError("Truncated or invalid TCD header")
    checksum = struct.unpack_from(">I", data, size)[0]
    if zlib.crc32(data[:size]) & 0xFFFFFFFF != checksum:
        raise ValueError("TCD header checksum mismatch")
    expected = {
        "MAJOR REV": 2,
        "START YEAR": START_YEAR,
        "NUMBER OF YEARS": END_YEAR - START_YEAR + 1,
        "CONSTITUENTS": constituents,
        "END OF FILE": len(data),
    }
    for key, value in expected.items():
        if int(header[key]) != value:
            raise ValueError(f"TCD {key}: expected {value}, got {header[key]}")
    records = int(header["NUMBER OF RECORDS"])
    expected_records = len(stations) + len(links)
    if records != expected_records:
        raise ValueError(f"TCD contains {records} records; expected {expected_records}")
    validate_station_headers(data, header, stations, links)
    return records


def validate_station_headers(data, header, stations, links):
    """Read TCD v2 packed station headers using the layout in build_tide_db.rs."""
    def number(key):
        return int(header[key])

    # Skip fixed-width string tables, then three byte-aligned packed arrays.
    pos = number("HEADER SIZE") + 4
    for key in ("LEVEL UNIT", "DIRECTION UNIT"):
        pos += number(key + " TYPES") * number(key + " SIZE")
    for key in ("RESTRICTION", "TZFILE", "COUNTRY", "DATUM", "LEGALESE"):
        if key == "DATUM":
            datum_start = pos
        pos += (1 << number(key + " BITS")) * number(key + " SIZE")
    n = number("CONSTITUENTS")
    pos += n * number("CONSTITUENT SIZE")
    for key in ("SPEED", "EQUILIBRIUM", "NODE"):
        count = n if key == "SPEED" else n * number("NUMBER OF YEARS")
        pos += (count * number(key + " BITS") + 7) // 8

    indexes = {name: i for i, name in enumerate(stations)}
    for name in [*stations, *links]:
        size = int.from_bytes(data[pos:pos + 2], "big")
        if size == 0 or pos + size > len(data):
            raise ValueError(f"Truncated station record for {name}")
        record = int.from_bytes(data[pos:pos + size], "big")
        remaining = size * 8

        def take(bits):
            nonlocal remaining
            remaining -= bits
            if remaining < 0:
                raise ValueError(f"Invalid station header for {name}")
            return (record >> remaining) & ((1 << bits) - 1)

        def text_field():
            return bytes(iter(lambda: take(8), 0)).decode("latin-1")

        take(number("RECORD SIZE BITS"))
        kind = take(number("RECORD TYPE BITS"))
        take(number("LATITUDE BITS") + number("LONGITUDE BITS") + number("TZFILE BITS"))
        actual = text_field()
        bits = number("STATION BITS")
        parent = take(bits)
        expected = (1, (1 << bits) - 1) if name in indexes else (2, indexes[links[name]])
        if actual != name or (kind, parent) != expected:
            raise ValueError(f"Incorrect TCD station name, type or reference for {name}: "
                             f"{actual!r}, {kind}, {parent}")
        if kind == 1:
            # Follow the TCD v2 metadata fields to the datum lookup index.
            take(number("COUNTRY BITS"))
            text_field()  # Source
            take(number("RESTRICTION BITS"))
            text_field()  # Comments
            text_field()  # Notes
            take(number("LEGALESE BITS"))
            text_field()  # Station ID context
            text_field()  # Station ID
            take(number("DATE BITS"))
            text_field()  # Extra fields
            take(number("DIRECTION UNIT BITS") + 2 * number("DIRECTION BITS"))
            take(number("LEVEL UNIT BITS") + number("DATUM OFFSET BITS"))
            width = number("DATUM SIZE")
            start = datum_start + take(number("DATUM BITS")) * width
            datum = data[start:start + width].split(b"\0", 1)[0].decode("latin-1")
            if datum != DATUM:
                raise ValueError(f"Incorrect TCD datum at {name}: {datum!r}")
        pos += size
    if pos != len(data):
        raise ValueError("Unexpected trailing TCD record data")


def run_command(args, cwd, stdin=None, stdout=None):
    """Execute directly, without CMD, Bash or shell redirection."""
    args = [str(a) for a in args]
    print("> " + (subprocess.list2cmdline(args) if os.name == "nt" else shlex.join(args)), flush=True)
    subprocess.run(
        args,
        cwd=cwd,
        stdin=stdin,
        stdout=stdout,
        check=True,
    )


def publish_file(source, destination):
    """Atomically publish with the destination folder's Windows permissions."""
    if os.name != "nt":
        os.replace(source, destination)
        return

    # A rename on the same volume retains the private build directory's ACL.
    # Create the replacement beside the destination so it inherits local access.
    pending = tempfile.NamedTemporaryFile(dir=destination.parent, prefix=".publish-",
                                          suffix=".tmp", delete=False)
    try:
        with pending, source.open("rb") as stream:
            shutil.copyfileobj(stream, pending, length=1024 * 1024)
        os.replace(pending.name, destination)
    finally:
        Path(pending.name).unlink(missing_ok=True)


def build():
    root = Path.cwd()
    constants = required_file(root, "constants.txt")
    offsets = required_file(root, "offsets.xml")
    definition = required_file(root, "congen_input.txt")
    print(f"Using {constants} and {offsets}", flush=True)
    original = constants.read_bytes()
    offsets_bytes = offsets.read_bytes()
    digest = hashlib.sha256(original).hexdigest()

    # Build on the same volume as the destination, allowing each completed
    # output to be published via os.replace. Never remove the old database
    # before the new database has been built and validated.
    with tempfile.TemporaryDirectory(prefix=".portugal-build-", dir=root) as tmp:
        work = Path(tmp)
        congen = bundled_tool("congen", work)
        builder = bundled_tool("build_tide_db", work)
        restore = bundled_tool("restore_tide_db", work)
        generated = work / "congen_output.txt"
        combined = work / "portugal.txt"
        database = work / OUTPUT

        print(f"[1/5] Generating constituent data: {START_YEAR}-{END_YEAR}", flush=True)
        with definition.open("rb") as source, generated.open("wb") as target:
            # The final -a2 selects the midpoint epoch for constituent speeds.
            run_command(
                [congen, "-b", START_YEAR, "-e", END_YEAR, "-a1", "-a2"],
                cwd=work, stdin=source, stdout=target,
            )
        generated_bytes = generated.read_bytes()
        names = validate_congen(generated_bytes)
        stations = validate_constants(original, names)
        links = validate_offsets(offsets_bytes, stations)
        print(f"      {len(names)} constituents; {len(stations)} reference stations; "
              f"{len(links)} subordinate stations from {offsets.name}.")

        print("[2/5] Combining constituent data and station harmonics", flush=True)
        combined.write_bytes(generated_bytes + original)
        staged_offsets = work / "offsets.xml"
        staged_offsets.write_bytes(offsets_bytes)

        print("[3/5] Building the Portugal TCD database", flush=True)
        run_command([builder, database, combined, staged_offsets], cwd=work)
        print("[4/5] Checking TCD station types, ZH datums and reference links", flush=True)
        records = validate_tcd(database, len(names), stations, links)

        print("[5/5] Exporting and publishing the validated database", flush=True)
        run_command([restore, database.name, "portugal"], cwd=work)

        # Detect a concurrent edit to the source before publishing results.
        if constants.read_bytes() != original or offsets.read_bytes() != offsets_bytes:
            raise RuntimeError("Constants or offsets changed during the build; run again")

        for export in ("portugal.txt", "portugal.xml"):
            publish_file(work / export, root / export)
        publish_file(database, root / OUTPUT)

    print("\nDatabase build completed successfully.")
    print(f"Prediction years : {START_YEAR}-{END_YEAR} ({END_YEAR - START_YEAR + 1})")
    print(f"Constituents     : {len(names)}")
    print(f"Reference stations: {len(stations)}")
    print(f"Subordinate stations: {records - len(stations)}")
    print(f"Total stations   : {records}")
    print(f"constants.txt SHA-256 (unchanged): {digest}")
    print("Intermediate files removed.")
    path = root / OUTPUT
    print(f"\nOutput: {path.name} ({path.stat().st_size:,} bytes)")
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    try:
        build()
    except subprocess.CalledProcessError as exc:
        print(
            f"\nERROR: {Path(exc.cmd[0]).name} exited with code {exc.returncode}. "
            "No new outputs were published.",
            file=sys.stderr,
        )
        return 1
    except (OSError, ValueError, KeyError, RuntimeError, ET.ParseError) as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("\nBuild interrupted.", file=sys.stderr)
        return 130
    return 0


if __name__ == "__main__":
    sys.exit(main())
