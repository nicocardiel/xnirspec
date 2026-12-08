#!/bin/sh
# Test PCUT (buttons 16 and 17 of the main program) in the modes 'all' and
# 'manual' of button 15 through pcut_driver (see the driver source for the
# image and the expected results). In the 'manual' mode each answer (first
# and last row or column, in this order, plus the answers that are
# rejected) is a line of stdin; an empty line takes the default value.

# "make check" runs the tests from the build directory of tests/, where the
# driver is built; when the script is run by hand from another directory,
# look for the driver next to the script (in-tree builds)
if [ -x ./pcut_driver ]; then
    driver=./pcut_driver
else
    driver=$(dirname "$0")/pcut_driver
fi
if [ ! -x "$driver" ]; then
    echo "FAIL: $driver not found (run \"make check\" first)"
    exit 1
fi

status=0

# run_case NAME ANSWER... (each ANSWER is a line of stdin; "" = default)
run_case() {
    name=$1
    shift
    if [ $# -gt 0 ]; then
        out=$(printf '%s\n' "$@" | "$driver" "$name" 2>&1)
    else
        out=$("$driver" "$name" 2>&1 < /dev/null)
    fi
    st=$?
    printf '%s\n' "$out"
    # a mismatched sequence of answers may end the program before the
    # checks, so the summary line must be present
    if [ $st -eq 0 ] && \
       printf '%s\n' "$out" | grep -q 'Summary: .* 0 failures$'; then
        echo "PASS: case $name"
    else
        echo "FAIL: case $name"
        status=1
    fi
}

run_case x_all
run_case x_default "" ""
run_case x_set     1 2
run_case x_retry   0 11 6 5 ""
run_case x_lastdef 9 ""
run_case y_all
run_case y_default "" ""
run_case y_set     18 20
run_case y_retry   21 abc 3 2 3

exit $status
