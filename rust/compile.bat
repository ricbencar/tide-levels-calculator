@echo off
setlocal EnableExtensions DisableDelayedExpansion
rem Compile every standalone .rs source in this directory.
rem MSYS2 UCRT64 can be overridden with UCRT64_BIN or RUST_UCRT64_BIN.
set "ERRORLEVEL="
if not defined UCRT64_BIN if defined RUST_UCRT64_BIN set "UCRT64_BIN=%RUST_UCRT64_BIN%"
if not defined UCRT64_BIN set "UCRT64_BIN=C:\msys64\ucrt64\bin"

if not exist "%UCRT64_BIN%\rustc.exe" (
    echo ERROR: Rust compiler not found: "%UCRT64_BIN%\rustc.exe". >&2
    exit /b 1
)
if not exist "%UCRT64_BIN%\gcc.exe" (
    echo ERROR: GNU linker not found: "%UCRT64_BIN%\gcc.exe". >&2
    exit /b 1
)
set "PATH=%UCRT64_BIN%;%PATH%"
pushd "%~dp0"
if errorlevel 1 (
    echo ERROR: Cannot open the Rust source directory. >&2
    exit /b 1
)

set "STAGE=%CD%\.rust-build-%RANDOM%-%RANDOM%"
md "%STAGE%" 2>nul
if errorlevel 1 (
    echo ERROR: Cannot create the temporary build directory. >&2
    popd
    exit /b 1
)
set /a found=0, built=0, published=0, failed=0 >nul
set "cleanup_failed=0"

echo ============================================================
echo STRICT RUST PRODUCTION BUILD - ALL .rs FILES
echo Rust compiler warnings: fatal  ^(-D warnings^)
echo GNU linker warnings:   fatal  ^(--fatal-warnings^)
echo ============================================================
echo Directory: "%CD%"
echo Toolchain: "%UCRT64_BIN%"
"%UCRT64_BIN%\rustc.exe" --version
if errorlevel 1 (
    echo ERROR: Cannot execute the Rust compiler. >&2
    set /a failed+=1 >nul
    goto :finish
)
"%UCRT64_BIN%\gcc.exe" --version >nul 2>nul
if errorlevel 1 (
    echo ERROR: Cannot execute the GNU linker. >&2
    set /a failed+=1 >nul
    goto :finish
)

rem Use one sorted source list for both compilation and installation.
dir /b /a-d /o:n "*.rs" >"%STAGE%\sources.txt" 2>nul

rem First pass: compile everything without touching production executables.
for /f "usebackq eol=| delims=" %%F in ("%STAGE%\sources.txt") do (
    set "SOURCE=%%~fF"
    call :build
)

if %found% EQU 0 (
    echo ERROR: No .rs sources found in the batch file's directory. >&2
    set /a failed+=1 >nul
    goto :finish
)
if %failed% NEQ 0 (
    echo.
    echo ERROR: Compilation failed. All previous production executables remain unchanged. >&2
    goto :finish
)

rem Second pass: install outputs only when ALL sources built without warnings.
echo.
echo All %built% sources passed strict compilation. Publishing executables...
for /f "usebackq eol=| delims=" %%F in ("%STAGE%\sources.txt") do (
    set "SOURCE=%%~fF"
    call :publish
)

:finish
rd /s /q "%STAGE%" >nul 2>&1
if exist "%STAGE%\" (
    echo WARNING: Could not remove temporary directory "%STAGE%". >&2
    set "cleanup_failed=1"
)
popd

echo.
echo ============================================================
echo BUILD SUMMARY
echo Sources found:        %found%
echo Strict builds passed: %built%
echo Executables installed:%published%
echo Errors:               %failed%
echo ============================================================
if %failed% NEQ 0 (
    echo ERROR: BUILD NOT COMPLETELY SUCCESSFUL. >&2
    echo Check compiler or installation diagnostics above. >&2
    exit /b 1
)
if "%cleanup_failed%"=="1" (
    echo ERROR: Compilations passed but temporary build cleanup failed. >&2
    exit /b 1
)
if %published% NEQ %found% (
    echo ERROR: Not all compiled executables were installed. >&2
    exit /b 1
)
echo SUCCESS: ALL %published% RUST SOURCES COMPILED AND LINKED WITHOUT WARNINGS.
echo SUCCESS: ALL EXECUTABLES WERE INSTALLED.
exit /b 0

:build
set /a found+=1 >nul
for %%I in ("%SOURCE%") do (
    set "SOURCE_NAME=%%~nxI"
    set "TEMP_EXE=%STAGE%\%%~nI.exe"
)
echo.
echo [BUILD] "%SOURCE_NAME%"
"%UCRT64_BIN%\rustc.exe" --edition=2021 -D warnings --target x86_64-pc-windows-gnu -C linker=gcc -C link-arg=-Wl,--fatal-warnings -C opt-level=3 -C codegen-units=1 -C lto=fat -C target-cpu=native -C target-feature=-fma -C prefer-dynamic=no -C panic=unwind -C strip=symbols "%SOURCE%" -o "%TEMP_EXE%"
set "RUST_STATUS=%ERRORLEVEL%"
if not "%RUST_STATUS%"=="0" (
    echo [FAILED] "%SOURCE_NAME%" - rustc exit code %RUST_STATUS%. >&2
    set /a failed+=1 >nul
    exit /b 0
)
if not exist "%TEMP_EXE%" (
    echo [FAILED] "%SOURCE_NAME%" - executable was not produced. >&2
    set /a failed+=1 >nul
    exit /b 0
)
set /a built+=1 >nul
echo [OK] "%SOURCE_NAME%" - compiled without warnings.
exit /b 0

:publish
for %%I in ("%SOURCE%") do (
    set "SOURCE_NAME=%%~nxI"
    set "TEMP_EXE=%STAGE%\%%~nI.exe"
    set "EXE=%%~dpnI.exe"
)
if exist "%EXE%\" (
    echo [FAILED] "%SOURCE_NAME%" - executable destination is a directory. >&2
    set /a failed+=1 >nul
    exit /b 0
)
if not exist "%TEMP_EXE%" (
    echo [FAILED] "%SOURCE_NAME%" - staged executable missing. >&2
    set /a failed+=1 >nul
    exit /b 0
)
move /y "%TEMP_EXE%" "%EXE%" >nul
if errorlevel 1 (
    echo [FAILED] "%SOURCE_NAME%" - executable could not be installed. >&2
    echo WARNING: Close any running instance and rerun compile.bat. >&2
    set /a failed+=1 >nul
    exit /b 0
)
set /a published+=1 >nul
echo [OK] "%EXE%"
exit /b 0
