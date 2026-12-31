#!/usr/bin/env python3
"""Analyse pressure-corrected Cascais observations and generate harmonic constants.

Windows usage: python script.py
Linux usage: python3 script.py
All input paths are relative to this script. Only the Python standard library
and the bundled x86-64 Harmgen for your platform are required. Input: harmgen_levels.txt,
with two whitespace-separated columns: signed Unix UTC seconds and level (m ZH).
Observations are already pressure-corrected; no further pressure correction or
ZH datum conversion is applied. Native irregular timestamps and gaps are kept.
The existing linear detrending and target mean of 2.30 m ZH are retained, using
actual elapsed time rather than row positions. All observations have equal weight.
Harmgen must support irregular timestamps and gaps. The input file is read-only.
"""

import csv
import math
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timedelta
from pathlib import Path


# Configuration ---------------------------------------------------------------
ROOT = Path(__file__).resolve().parent
INPUT_LEVELS = "harmgen_levels.txt"
CONSTITUENT_FILE = "congen_9yrs.txt"
CONSTITUENT_ORDER = "constants-175.txt"
MEAN_LEVEL = 2.30  # metres above ZH; the required prediction datum
MIN_AMPLITUDE = 0.00  # original exemplo_cascais.sh setting, in metres
STATION_NAME = "Cascais, Portugal"
COUNTRY = "Portugal"
TIMEZONE = ":Europe/Lisbon"
RESTRICTION = "Non-commercial use only"  # retained from the example
# ZH is not established to be MLLW or LAT by the supplied files. Use a valid
# generic legacy datum label; the numerical vertical reference is explicitly ZH.
DATUM_KIND = "ZH"
CONFIDENCE = 10  # metadata retained from the example, not a statistical score
# WGS84 geographic station coordinates (decimal degrees, east positive).
LATITUDE = 38.69319444
LONGITUDE = -9.41530555

EPOCH = datetime(1970, 1, 1)
SECONDS_PER_YEAR = 365.2425 * 86400
SQL_BLOCK = "copy tempconstants (name, amp, phase) from stdin CSV;"

# Header of the harmonic-constants template. Text is preserved verbatim.
HARMONIC_HEADER = """#
# Harmonic constants.
#
# First line:  name of location
# Second line:  time meridian [whitespace] tzfile
# Third line:  DATUM [whitespace] units
# Remaining lines:  identifier [whitespace] amplitude [whitespace] epoch
#
# The DATUM is the mean lower low water or equivalent constant for
# calibrating the tide height.
#
# The time meridian takes the format [-]HH:MM and is hours east of
# Greenwich.  For most data sets calibrated to Local Standard Time,
# this is your time zone displacement in the _winter_.  Do not include
# Daylight Savings Time!  If a data set is calibrated to GMT / UTC,
# the meridian should be set to 0:00.
#
# The tzfile is a reference to a file in the zoneinfo directory as
# described in the man page for tzset.
#
# Epoch is "modified" or "adapted" epoch in degrees, also known as
# Kappa Prime.
#
# The constituent identifiers are for readability only.  XTide assumes
# that they are in the same order as defined above.
#
# These data sets are distributed in the hope that they will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
#
#
"""


def progress(message):
    print(message, flush=True)


def stamp(seconds):
    return (EPOCH + timedelta(seconds=seconds)).strftime("%Y-%m-%d %H:%M:%S")


def read_levels(path):
    """Validate two-column native observations without filling gaps or resampling."""
    data = []
    previous = None
    with path.open("r", encoding="utf-8-sig") as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                fields = line.split()
                if len(fields) != 2:
                    raise ValueError("Expected Unix UTC seconds and level in metres (no header).")
                seconds = int(fields[0])
                stamp(seconds)  # Reject timestamps outside the supported calendar.
                level = float(fields[1])
                if not math.isfinite(level):
                    raise ValueError("Level must be finite.")
                if previous is not None and seconds <= previous:
                    raise ValueError("Timestamps must be strictly increasing and unique.")
            except (ValueError, OverflowError) as exc:
                raise ValueError(f"{path.name}, line {line_no}: {exc}") from exc
            data.append((seconds, level))
            previous = seconds
    if len(data) < 2:
        raise ValueError("At least two valid observations are required.")
    return data


def detrend(data, target_mean):
    """Equal-observation OLS using actual elapsed seconds, including gaps.

    z_d[i] = z[i] - mean(z) - slope * (t[i] - mean(t)) + target_mean.
    Returned slopes are metres per second. No timestamps or gaps are changed.
    """
    n = len(data)
    if n < 2 or not math.isfinite(target_mean):
        raise ValueError("Invalid detrending inputs.")
    origin = data[0][0]
    mid = math.fsum(t - origin for t, _ in data) / n
    mean = math.fsum(z for _, z in data) / n
    denominator = math.fsum((t - origin - mid) ** 2 for t, _ in data)
    if denominator <= 0:
        raise ValueError("Detrending requires distinct timestamps.")
    slope = math.fsum((t - origin - mid) * (z - mean) for t, z in data) / denominator
    values = [z - mean - slope * (t - origin - mid) + target_mean for t, z in data]
    # Remove floating-point roundoff from the mean and verify the residual slope.
    recenter = target_mean - math.fsum(values) / n
    values = [z + recenter for z in values]
    result_mean = math.fsum(values) / n
    residual_slope = math.fsum((t - origin - mid) * (z - result_mean)
                               for (t, _), z in zip(data, values)) / denominator
    if not math.isclose(result_mean, target_mean, rel_tol=0.0, abs_tol=1e-10):
        raise ValueError("Detrending failed the target-mean check.")
    if abs(residual_slope) * (data[-1][0] - origin) > 1e-8:
        raise ValueError("Detrending failed the residual-slope check.")
    return values, mean, slope, residual_slope


def write_detrended(data, values, csv_path, text_path):
    """Write a readable CSV and the exact two-column format Harmgen requires."""
    with csv_path.open("w", encoding="ascii", newline="") as csv_stream, \
            text_path.open("w", encoding="ascii", newline="\n") as text_stream:
        writer = csv.writer(csv_stream, lineterminator="\n")
        writer.writerow(("datetime", "level"))
        for (seconds, _), value in zip(data, values):
            number = f"{value:.12f}"
            writer.writerow((stamp(seconds), number))
            text_stream.write(f"{seconds} {number}\n")


def read_constituent_order(path):
    names = []
    for line_no, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 2 or not math.isfinite(float(fields[1])):
            raise ValueError(f"{path.name}, line {line_no}: expected constituent and speed.")
        names.append(fields[0])
    if len(names) != 175 or len(set(names)) != len(names):
        raise ValueError(f"{path.name}: expected exactly 175 distinct constituent names.")
    return names


def active_constituents(path):
    names = []
    # This legacy file can contain ISO-8859-1 comments (e.g. degree signs).
    for line in path.read_text(encoding="latin-1").splitlines():
        fields = line.split()
        if len(fields) >= 2 and not fields[0].startswith("#") and fields[1] in ("Basic", "Compound", "Doodson"):
            names.append(fields[0])
    if not names or len(set(names)) != len(names):
        raise ValueError(f"{path.name}: no active constituents or duplicate names.")
    return names


def run_harmgen(exe, definition, observations, sql_path, work, log_path, comments):
    if sys.platform == "linux" and not os.access(exe, os.X_OK):
        # ZIP extraction can drop execute permissions. Run a private executable copy.
        exe = Path(shutil.copyfile(exe, work / exe.name))
        exe.chmod(0o700)
    command = [str(exe), "--name", STATION_NAME, "--country", COUNTRY,
               "--timezone", TIMEZONE, "--units", "meters", "--datum", DATUM_KIND,
               "--datum_override", f"{MEAN_LEVEL:.4f}",
               "--minamplitude", f"{MIN_AMPLITUDE:.8f}",
               "--restriction", RESTRICTION, "--comments", comments]
    command.extend(("--coordinates", f"{LATITUDE:.8f}", f"{LONGITUDE:.8f}"))
    command.extend((str(definition), str(observations), str(sql_path)))
    progress("Running Harmgen harmonic least-squares analysis...")
    progress("Command: " + (subprocess.list2cmdline(command) if os.name == "nt" else shlex.join(command)))
    progress("Harmgen's full-record least-squares calculation can require substantial RAM.")
    # No shell, no Bash, no SQL server, no timeout on the numerical solve.
    # Work in a private directory: the Rust binary writes oct_input/oct_output.
    with log_path.open("wb") as log:
        try:
            completed = subprocess.run(command, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=False)
        except OSError as exc:
            raise RuntimeError(f"Could not start {exe.name}: {exc}") from exc
    if completed.returncode != 0:
        tail = log_path.read_bytes()[-12000:].decode("latin-1", errors="replace").strip()
        raise RuntimeError(f"Harmgen failed (exit code {completed.returncode}).\n"
                           f"Log: {log_path}\n{tail}")
    if not sql_path.is_file() or not sql_path.stat().st_size:
        raise RuntimeError("Harmgen returned without producing a nonempty SQL file.")


def read_harmonic_sql(path, names, active):
    """Read only the COPY block, not the station metadata or arbitrary SQL."""
    constants = {}
    in_block = False
    ended = False
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if not in_block:
            if line.casefold() == SQL_BLOCK.casefold():
                in_block = True
            continue
        if line == r"\.":
            ended = True
            break
        if not line:
            continue
        fields = next(csv.reader([line], skipinitialspace=True))
        if len(fields) != 3:
            raise ValueError(f"Invalid Harmgen constituent row: {line}")
        name, amplitude, phase = (x.strip() for x in fields)
        if name in constants or name not in names or name not in active:
            raise ValueError(f"Unexpected or duplicate constituent: {name}")
        a, p = float(amplitude), float(phase)
        if not (math.isfinite(a) and a >= 0 and math.isfinite(p) and 0 <= p <= 360):
            raise ValueError(f"Invalid amplitude or phase for {name}: {line}")
        constants[name] = (amplitude, "0.00000000000" if p == 360 else phase)
    if not in_block or not ended or not constants:
        raise ValueError("Harmgen SQL has no complete, nonempty constituent COPY block.")
    return constants


def render_output(names, constants):
    """XTide harmonic-constants template with 175 ordered constituent slots."""
    lines = ["# BEGIN HOT COMMENTS", f"# country: {COUNTRY}",
             f"# restriction: {RESTRICTION}", f"# datum: {DATUM_KIND}",
             f"# confidence: {CONFIDENCE}", "# !units: meters",
             f"# !longitude: {LONGITUDE:.8f}", f"# !latitude: {LATITUDE:.8f}",
             STATION_NAME, f"+00:00 {TIMEZONE}", f"{MEAN_LEVEL:.4f} meters"]
    for name in names:
        if name in constants:
            amplitude, phase = constants[name]
            lines.append(f"{name:<16} {amplitude} {phase}")
        else:
            lines.append("x 0 0")
    lines.extend(["#"] * 10)
    return HARMONIC_HEADER + "\n".join(lines) + "\n"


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


def main():
    source = ROOT / INPUT_LEVELS
    definition = ROOT / CONSTITUENT_FILE
    order_file = ROOT / CONSTITUENT_ORDER
    if sys.platform == "win32":
        exe = ROOT / "harmgen.exe"
    elif sys.platform == "linux":
        exe = ROOT / "harmgen"
    else:
        raise RuntimeError(f"No bundled Harmgen executable for {sys.platform}. Use Windows or Linux.")
    for path in (source, definition, order_file, exe):
        if not path.is_file():
            raise FileNotFoundError(f"Required input not found: {path}")
    if not (math.isfinite(LATITUDE) and math.isfinite(LONGITUDE)
            and -90 <= LATITUDE <= 90 and -180 <= LONGITUDE <= 180):
        raise ValueError("Invalid station coordinates.")
    if not math.isfinite(MEAN_LEVEL) or not math.isfinite(MIN_AMPLITUDE) or MIN_AMPLITUDE < 0:
        raise ValueError("Invalid mean level or minimum amplitude.")
    names = read_constituent_order(order_file)
    active = active_constituents(definition)
    if not set(active).issubset(names):
        raise ValueError("The Harmgen definition contains constituents outside constants-175.txt.")

    progress(f"Reading {source.name}...")
    data = read_levels(source)
    values, original_mean, slope, residual_slope = detrend(data, MEAN_LEVEL)
    n = len(data)
    first, last = data[0][0], data[-1][0]
    trend_mm_year = slope * SECONDS_PER_YEAR * 1000
    total_change = slope * (last - first)
    mean_after = math.fsum(values) / n
    progress(f"Period: {stamp(first)} to {stamp(last)} UTC")
    progress(f"Native observation records: {n:,}")
    progress(f"Original mean level: {original_mean:.6f} m ZH")
    progress(f"Removed linear trend: {trend_mm_year:+.6f} mm/year")
    progress(f"Detrended mean level: {mean_after:.6f} m ZH")
    progress(f"Active constituents: {len(active)}; legacy output slots: {len(names)}")
    matrix_gib = n * (2 * len(active) + 1) * 8 / 1024**3
    progress(f"Estimated Harmgen design matrix alone: {matrix_gib:.2f} GiB.")

    results = ROOT / "results_sql"
    waterlevels = ROOT / "waterlevels"
    results.mkdir(exist_ok=True)
    waterlevels.mkdir(exist_ok=True)
    log_path = results / "cascais.harmgen.log"
    final_csv = ROOT / f"{source.stem}-detrended.csv"
    final_text = waterlevels / "cascais.detrended.txt"
    final_sql = results / "cascais.uhslc.sql"
    final_output = ROOT / "cascais.output"
    final_report = ROOT / "cascais.report.txt"

    comments = (f"Source: {source.name}; UTC native pressure-corrected observations in metres ZH; irregular spacing and gaps preserved. "
                f"Linear least-squares trend removed ({trend_mm_year:+.6f} mm/year); "
                f"detrended mean and exported prediction datum set to {MEAN_LEVEL:.4f} m ZH. "
                "Observed input only; no predicted gap fills or additional pressure correction.")
    with tempfile.TemporaryDirectory(prefix=".cascais-harmgen-", dir=ROOT) as temp:
        work = Path(temp)
        detrended_csv = work / final_csv.name
        observation_file = work / final_text.name
        sql_path = work / final_sql.name
        output_path = work / final_output.name
        report_path = work / final_report.name
        progress("Writing detrended CSV and signed Unix timestamp series...")
        write_detrended(data, values, detrended_csv, observation_file)
        # Release the Python data before launching the memory-intensive solver.
        original_min = min(z for _, z in data)
        original_max = max(z for _, z in data)
        detrended_min, detrended_max = min(values), max(values)
        del data, values
        run_harmgen(exe, definition, observation_file, sql_path, work, log_path, comments)
        constants = read_harmonic_sql(sql_path, set(names), set(active))
        output_path.write_text(render_output(names, constants), encoding="ascii", newline="\n")
        fitted_intercept = "Not available"
        oct_output = work / "oct_output"
        if oct_output.is_file():
            with oct_output.open(encoding="ascii") as stream:
                intercept = float(stream.readline().strip())
            if not math.isfinite(intercept):
                raise ValueError("Harmgen returned a nonfinite fitted intercept.")
            fitted_intercept = f"{intercept:.12f} m ZH"
        report = [
            "CASCAIS — HARMONIC ANALYSIS", "",
            f"Input: {source.name}",
            f"Period: {stamp(first)} to {stamp(last)} UTC",
            f"Native input observations: {n:,}",
            f"Original mean: {original_mean:.12f} m ZH",
            f"Original range: {original_min:.6f} to {original_max:.6f} m ZH",
            f"Removed trend: {trend_mm_year:+.9f} mm/year (365.2425 days/year)",
            f"Fitted trend change across the record: {total_change:+.9f} m",
            f"Detrended mean: {mean_after:.12f} m ZH",
            f"Detrended range: {detrended_min:.6f} to {detrended_max:.6f} m ZH",
            f"Residual linear trend: {residual_slope * SECONDS_PER_YEAR * 1000:+.12g} mm/year",
            f"Unconstrained Harmgen fitted intercept: {fitted_intercept}",
            f"Fixed exported mean level: {MEAN_LEVEL:.4f} m ZH",
            f"Constituent definitions: {CONSTITUENT_FILE}",
            f"Active constituents attempted: {len(active)}",
            f"Constituents retained by Harmgen: {len(constants)}",
            f"Legacy constituent slots: {len(names)}",
            f"Empty slots: {len(names) - len(constants)}",
            f"Minimum amplitude option: {MIN_AMPLITUDE:.8f} m",
            "Harmgen also applies its internal minimum amplitude of 0.00005 m.",
            "No --force flag: Harmgen's Rayleigh-resolution check is retained.",
            f"Legacy datum label: {DATUM_KIND}; numerical datum is ZH.",
            f"Coordinates (WGS84): {LATITUDE:.8f} N, {abs(LONGITUDE):.8f} W",
            "All accepted observations have equal weight; native timestamps and gaps are preserved.",
            "The original pressure-corrected input is unchanged; no additional pressure correction or ZH conversion is applied.",
            "Detrending uses actual elapsed seconds; no resampling, interpolation or moving-average filter is applied.",
            "The mean-level override is applied to output, not imposed on the least-squares fit.",
            "", "Generated files:",
            str(final_output.relative_to(ROOT)), str(final_sql.relative_to(ROOT)),
            str(final_csv.relative_to(ROOT)), str(final_text.relative_to(ROOT)),
            str(log_path.relative_to(ROOT)), str(final_report.relative_to(ROOT)),
        ]
        report_path.write_text("\n".join(report) + "\n", encoding="utf-8")
        # Validate before replacing existing final files. Publish .output last.
        for staged, destination in ((detrended_csv, final_csv), (observation_file, final_text),
                                    (sql_path, final_sql), (report_path, final_report),
                                    (output_path, final_output)):
            publish_file(staged, destination)
    progress(f"Retained constituents: {len(constants)}/{len(active)}")
    progress(f"Output mean level: {MEAN_LEVEL:.4f} meters ZH")
    progress(f"Created: {final_output}")
    progress(f"Report: {final_report}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr, flush=True)
        sys.exit(1)
    except KeyboardInterrupt:
        print("\nCancelled.", file=sys.stderr, flush=True)
        sys.exit(130)
