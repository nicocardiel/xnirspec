#!/bin/sh
# Test the command-line options of xnirspec (-h, --help, -v, --version and
# unknown options). They are processed before opening PGPLOT, so no display
# is needed.

# "make check" runs the tests from the build directory of tests/, where
# ../src/xnirspec has already been built; when the script is run by hand
# from another directory, look for it relative to the script (in-tree
# builds)
if [ -x ../src/xnirspec ]; then
    prog=../src/xnirspec
else
    prog=$(dirname "$0")/../src/xnirspec
fi
if [ ! -x "$prog" ]; then
    echo "FAIL: $prog not found (run \"make\" first)"
    exit 1
fi

status=0

# check_case NAME EXPECTED_STATUS PATTERN ARG...: run xnirspec with ARG...
# (stdin empty) and check the exit status and that PATTERN (grep basic
# regular expression) is found in the output
check_case() {
    name=$1
    expected=$2
    pattern=$3
    shift 3
    out=$("$prog" "$@" </dev/null 2>&1)
    st=$?
    printf '%s\n' "$out"
    if [ $st -ne "$expected" ]; then
        echo "FAIL: $name (exit status $st, expected $expected)"
        status=1
    elif ! printf '%s\n' "$out" | grep -q -- "$pattern"; then
        echo "FAIL: $name (not found: $pattern)"
        status=1
    elif printf '%s\n' "$out" | grep -q 'Welcome to xnirspec'; then
        echo "FAIL: $name (the program did not stop)"
        status=1
    else
        echo "PASS: $name"
    fi
}

check_case '-v' 0 '^xnirspec version [0-9]' -v
check_case '--version' 0 '^xnirspec version [0-9]' --version
check_case '--version before a file' 0 '^xnirspec version [0-9]' \
    --version image.fits
check_case '-h' 0 '^Usage: xnirspec' -h
check_case '--help' 0 '^Usage: xnirspec' --help
check_case '--help: extension number' 0 'file.fits\[N\]' --help
check_case '--help: extension name' 0 'file.fits\[NAME\]' --help
check_case '--help after a file' 0 '^Usage: xnirspec' image.fits --help
check_case 'unknown option' 1 '^FATAL ERROR: unknown option --foo' --foo

# -v output is a single line
nlines=$("$prog" -v </dev/null 2>&1 | wc -l)
if [ "$nlines" -ne 1 ]; then
    echo "FAIL: -v prints $nlines lines (expected 1)"
    status=1
else
    echo "PASS: -v prints a single line"
fi

exit $status
