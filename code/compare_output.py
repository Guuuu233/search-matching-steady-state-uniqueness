"""Compares the output of a program with the stored output.   python3 -I compare_output.py [--verdict] NEW STORED
Prints "same" if the files are identical, "same up to rounding" if the words agree and every number agrees to one unit of its last
printed digit, and "different" otherwise (exit code 1).
With --verdict only the last lines are compared, up to the first " | ", and the exit code depends on nothing else.  This is the rule for
the certificates: what counts there is the exit code of the program and its conclusion; optimized constants, numbers of boxes and bounds
may depend on the version and the threads of the BLAS library."""
import sys, re
from decimal import Decimal
NUMBER = re.compile(r'(?<![\w.])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?![\w.])')


def close(a, b):
    a, b = Decimal(a), Decimal(b)
    return abs(a - b) <= max(Decimal(1).scaleb(x.as_tuple().exponent) for x in (a, b)) * ('.' in str(a) or 'E' in str(a))


def compare(new, old):
    if new == old:
        return 'same'
    if NUMBER.sub('#', new) == NUMBER.sub('#', old) and all(close(*p) for p in zip(NUMBER.findall(new), NUMBER.findall(old))):
        return 'same up to rounding'
    return 'different'


def verdict(text):
    return (text.strip().split('\n') or [''])[-1].split(' | ')[0]


if __name__ == '__main__':
    only = sys.argv[1] == '--verdict'
    new, old = [open(f, errors='replace').read() for f in sys.argv[-2:]]
    result = compare(new, old)
    if only:
        ok = verdict(new) == verdict(old) != ''
        print(('verdict same, output ' if ok else 'VERDICT DIFFERENT, output ') + result)
    else:
        ok = result != 'different'
        print(result if ok else 'DIFFERENT')
    sys.exit(0 if ok else 1)
