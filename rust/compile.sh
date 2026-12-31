#!/bin/sh
# Build the standalone Rust command-line programs on Linux and macOS.
# Run "sh compile.sh" on the platform you want to build for.
set -eu

CDPATH= cd -- "$(dirname "$0")"
divider='============================================================'
stage=''
found=0
built=0
published=0
failed=0

finish() {
    status=$?
    trap - EXIT
    if [ "$status" -ne 0 ] && [ "$failed" -eq 0 ]; then
        failed=1
    fi
    if [ -n "$stage" ] && ! rm -rf "$stage"; then
        printf 'ERROR: Could not remove temporary directory "%s".\n' "$stage" >&2
        failed=$((failed + 1))
    fi
    printf '\n%s\nBUILD SUMMARY\n' "$divider"
    printf 'Sources found:         %d\n' "$found"
    printf 'Strict builds passed:  %d\n' "$built"
    printf 'Executables installed: %d\n' "$published"
    printf 'Errors:                %d\n%s\n' "$failed" "$divider"
    if [ "$failed" -ne 0 ] || [ "$published" -ne "$found" ]; then
        echo "ERROR: BUILD NOT COMPLETELY SUCCESSFUL. See diagnostics above." >&2
        exit 1
    fi
    printf 'SUCCESS: ALL %d RUST SOURCES COMPILED AND LINKED WITHOUT WARNINGS.\n' "$published"
    echo "SUCCESS: ALL EXECUTABLES WERE INSTALLED."
}
trap finish EXIT
trap 'exit 1' HUP INT TERM

printf '%s\nSTRICT RUST PRODUCTION BUILD - COMMAND-LINE TOOLS\n%s\n' "$divider" "$divider"
printf 'Directory: "%s"\n' "$PWD"
compiler=$(command -v rustc) || { echo "ERROR: Rust compiler not found." >&2; exit 1; }
printf 'Compiler: "%s"\n' "$compiler"
rustc --version
target_cfg=$(rustc --print cfg)
case "$target_cfg" in
    *'target_os="linux"'*) linker_warnings=-Wl,--fatal-warnings ;;
    *'target_os="macos"'*) linker_warnings=-Wl,-fatal_warnings ;;
    *) echo "This script requires a Linux or macOS Rust toolchain." >&2; exit 1 ;;
esac
echo "Rust compiler warnings: fatal (-D warnings)"
printf 'Linker warnings:        fatal (%s)\n%s\n' "${linker_warnings#-Wl,}" "$divider"

set -- --edition=2021 -D warnings -C "link-arg=$linker_warnings" \
    -C opt-level=3 -C codegen-units=1 -C lto=fat -C target-cpu=native \
    -C prefer-dynamic=no -C panic=unwind -C strip=symbols
case "$target_cfg" in
    *'target_arch="x86"'*|*'target_arch="x86_64"'*) set -- "$@" -C target-feature=-fma ;;
esac

stage=$(mktemp -d ./.rust-build.XXXXXXXX)

for source in ./*.rs; do
    [ -f "$source" ] || continue
    [ "$source" != ./tide_editor.rs ] || continue
    name=${source#./}
    binary=${name%.rs}
    found=$((found + 1))
    printf '\n[BUILD] "%s"\n' "$name"
    if [ -d "./$binary" ]; then
        printf '[FAILED] "%s" - executable destination is a directory.\n' "$name" >&2
    elif rustc "$@" "$source" -o "$stage/$binary"; then
        if [ -f "$stage/$binary" ] && [ -x "$stage/$binary" ]; then
            printf '[OK] "%s" - compiled without warnings.\n' "$name"
            built=$((built + 1))
            continue
        fi
        printf '[FAILED] "%s" - executable was not produced.\n' "$name" >&2
    else
        printf '[FAILED] "%s" - rustc exit code %d.\n' "$name" "$?" >&2
    fi
    failed=$((failed + 1))
done

if [ "$found" -eq 0 ]; then
    echo "ERROR: No Rust command-line sources found." >&2
    exit 1
fi
if [ "$failed" -ne 0 ]; then
    echo "ERROR: Compilation failed. All previous production executables remain unchanged." >&2
    exit 1
fi

printf '\nAll %d sources passed strict compilation. Publishing executables...\n' "$built"
for binary in "$stage"/*; do
    name=${binary##*/}
    if [ ! -d "./$name" ] && mv -f "$binary" "./$name"; then
        published=$((published + 1))
        printf '[OK] "%s/%s"\n' "$PWD" "$name"
    else
        failed=$((failed + 1))
        printf '[FAILED] "%s" - executable could not be installed.\n' "$name" >&2
    fi
done
