#!/bin/sh
# Test STATISTIC through statistic_driver (see the driver for the test
# images and boxes):
# - positions of the minimum and maximum when they are at the first pixel of
#   the box (they used to be reported at (1,1));
# - boxes with fewer than 20 pixels (the quantiles used to read PIXEL(0),
#   ending the program with a segmentation fault);
# - a single selected pixel (mask or BG-FG range) that is not the first
#   pixel of the box (its value used to be taken from the first pixel of
#   the box, and nothing was printed).

# "make check" runs the tests from the build directory of tests/, where the
# driver is built; when the script is run by hand from another directory,
# look for the driver next to the script (in-tree builds)
if [ -x ./statistic_driver ]; then
    driver=./statistic_driver
else
    driver=$(dirname "$0")/statistic_driver
fi
if [ ! -x "$driver" ]; then
    echo "FAIL: $driver not found (run \"make check\" first)"
    exit 1
fi

out=$("$driver" 2>&1)
if [ $? -ne 0 ] || ! printf '%s\n' "$out" | grep -q '^DONE$'; then
    echo "FAIL: statistic_driver did not finish"
    printf '%s\n' "$out"
    exit 1
fi
echo "PASS: statistic_driver finished"

status=0

# output of STATISTIC for case $1
section() {
    printf '%s\n' "$out" | awk -v c="CASE:$1" '$0==c{f=1;next} /^CASE:/{f=0} f'
}

# check_pos CASE LABEL "X Y": position printed in the line LABEL
check_pos() {
    got=$(section "$1" | grep "$2" | awk '{print $(NF-1), $NF}')
    if [ "$got" = "$3" ]; then
        echo "PASS: $1: $2 ($3)"
    else
        echo "FAIL: $1: $2: got ($got), expected ($3)"
        status=1
    fi
}

# check_value CASE LABEL VALUE: last number printed in the line LABEL
check_value() {
    got=$(section "$1" | grep "$2" | awk '{print $NF}')
    if printf '%s\n' "$got" | awk -v e="$3" '{d=$1-e; exit !(NR==1 && d<1e-3 && d>-1e-3)}'; then
        echo "PASS: $1: $2 ($3)"
    else
        echo "FAIL: $1: $2: got ($got), expected ($3)"
        status=1
    fi
}

# check_result CASE "FMEAN FMIN FMAX"
check_result() {
    got=$(printf '%s\n' "$out" | grep "^RESULT:$1:" | sed "s/^RESULT:$1://")
    if printf '%s\n' "$got" | awk -v e="$2" '{split(e,v," "); ok=1;
            for(k=1;k<=3;k++){d=$k-v[k]; if(d>1e-3||d<-1e-3) ok=0}; exit !ok}'; then
        echo "PASS: $1: FMEAN, FMIN, FMAX ($2)"
    else
        echo "FAIL: $1: FMEAN, FMIN, FMAX: got ($got), expected ($2)"
        status=1
    fi
}

check_pos min_first 'Minimum, at' '50 20'
check_pos min_first 'Maximum, at' '60 30'
check_result min_first '25055 20050 30060'
check_pos max_first 'Minimum, at' '60 30'
check_pos max_first 'Maximum, at' '50 20'
check_result max_first '-25055 -30060 -20050'
check_pos small_box 'Minimum, at' '50 20'
check_value small_box 'Q 02.50' 20050
check_value small_box 'Median' 21051
check_value small_box 'Q 97.50' 22052
check_pos mask_single 'Value, at' '51 21'
check_result mask_single '7.5 7.5 7.5'
check_pos bgfg_single 'Value, at' '51 21'
check_result bgfg_single '21051 21051 21051'

exit $status
