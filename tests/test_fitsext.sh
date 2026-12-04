#!/bin/sh
# Test SLEEFITS with the extension given in the file name ("file.fits[EXT]",
# by number counted from 0 or by name) through fitsext_driver (see the
# driver source for the files it writes and the meaning of OFFSET).

# "make check" runs the tests from the build directory of tests/, where the
# driver is built; when the script is run by hand from another directory,
# look for the driver next to the script (in-tree builds)
if [ -x ./fitsext_driver ]; then
    driver=./fitsext_driver
else
    driver=$(dirname "$0")/fitsext_driver
fi
if [ ! -x "$driver" ]; then
    echo "FAIL: $driver not found (run \"make check\" first)"
    exit 1
fi

mef=tmp_fitsext_mef.fits
single=tmp_fitsext_single.fits
status=0

# ok_case FILESPEC OFFSET: the image F + OFFSET must be read without
# asking (stdin is empty, so a question ends the driver with an error)
ok_case() {
    out=$("$driver" "$1" "$2" </dev/null 2>&1)
    st=$?
    printf '%s\n' "$out"
    if [ $st -ne 0 ] || ! printf '%s\n' "$out" | grep -q 'Summary: .* 0 failures'; then
        echo "FAIL: $1"
        status=1
    else
        echo "PASS: $1"
    fi
}

# fail_case FILESPEC MESSAGE: SLEEFITS must stop (no summary line) after
# printing MESSAGE
fail_case() {
    out=$("$driver" "$1" 0 </dev/null 2>&1)
    printf '%s\n' "$out"
    if printf '%s\n' "$out" | grep -q 'Summary:'; then
        echo "FAIL: $1 (the file was read)"
        status=1
    elif ! printf '%s\n' "$out" | grep -qF -- "$2"; then
        echo "FAIL: $1 (message not found: $2)"
        status=1
    else
        echo "PASS: $1"
    fi
}

ok_case "$mef[SCI]" 0
ok_case "$mef[median]" 1000
ok_case "$mef[ Median ]" 1000
ok_case "$mef[1]" 0
ok_case "$mef[2]" 1000
ok_case "$single[0]" 2000
ok_case "$single[PRIMARY]" 2000
ok_case "$single" 2000

fail_case "$mef[4]" "=> extension \"4\" does not exist in file \"$mef\""
fail_case "$mef[NOPE]" "=> extension \"NOPE\" does not exist in file \"$mef\""
fail_case "$mef[]" "=> extension \"\" does not exist in file \"$mef\""
fail_case "$mef[-1]" "=> extension \"-1\" does not exist in file \"$mef\""
fail_case "$single[1]" "=> extension \"1\" does not exist in file \"$single\""
fail_case "$mef[0]" "=> extension \"0\" of file \"$mef\" is not an image"
fail_case "$mef[TAB]" "=> extension \"TAB\" of file \"$mef\" is not an image"
fail_case "tmp_fitsext_missing.fits[1]" \
    "the file \"tmp_fitsext_missing.fits\" does not exist"

rm -f "$mef" "$single"
exit $status
