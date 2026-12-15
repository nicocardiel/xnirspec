#!/bin/sh
# Test READ2I through read2i_driver.
#
# Input lines: empty (-> default value); answers that do not contain
# exactly two integers, all rejected: a single number (it used to end the
# program with a runtime "End of file" error), empty values (",5", "5,",
# "5,,7"), three numbers and a repeat count ("2*7"); two numbers; an answer
# with invalid characters (rejected); two numbers separated by blanks; two
# numbers with signs and blanks around the comma.

# "make check" runs the tests from the build directory of tests/, where the
# driver is built; when the script is run by hand from another directory,
# look for the driver next to the script (in-tree builds)
if [ -x ./read2i_driver ]; then
    driver=./read2i_driver
else
    driver=$(dirname "$0")/read2i_driver
fi
if [ ! -x "$driver" ]; then
    echo "FAIL: $driver not found (run \"make check\" first)"
    exit 1
fi

out=$(printf '\n%s\n%s\n%s\n%s\n%s\n%s\n%s\n%s\n%s\n%s\n' \
      '17' ',5' '5,' '5,,7' '5 7 9' '2*7' '17,42' '3,x' '-5   8' \
      ' +3 , -4 ' | \
      "$driver" 2>&1) || { echo "FAIL: read2i_driver exited with error"; \
                           printf '%s\n' "$out"; exit 1; }

expected='RESULT:1,200|
RESULT:17,42|
RESULT:-5,8|
RESULT:3,-4|'

# the prompts are written without a newline, so RESULT: is not at the
# beginning of the line
got=$(printf '%s\n' "$out" | grep -o 'RESULT:[^|]*|')
nstrict=$(printf '%s\n' "$out" | grep -c 'ERROR: exactly two integer numbers')
ninvalid=$(printf '%s\n' "$out" | grep -c 'ERROR: invalid character')

status=0
if [ "$got" = "$expected" ]; then
    echo "PASS: values returned by READ2I"
else
    echo "FAIL: values returned by READ2I"
    echo "--- got:"; printf '%s\n' "$got"
    echo "--- expected:"; printf '%s\n' "$expected"
    echo "--- output:"; printf '%s\n' "$out"
    status=1
fi
if [ "$nstrict" -eq 6 ]; then
    echo "PASS: answers without exactly two integers rejected"
else
    echo "FAIL: $nstrict answers without exactly two integers rejected (expected 6)"
    status=1
fi
if [ "$ninvalid" -eq 1 ]; then
    echo "PASS: invalid answer rejected once"
else
    echo "FAIL: invalid answer rejected $ninvalid times (expected 1)"
    status=1
fi
exit $status
