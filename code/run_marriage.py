"""Section 6: runs certify_marriage.py on the 40 blocks that cover a_max from .30 to .62 (with the widowed) or .57 (without)
and r/delta in [0,2].

  python3 -I run_marriage.py DIR [NPROC]            DIR must be new or empty
  python3 -I run_marriage.py --resume DIR [NPROC]   continue an interrupted run in DIR

For every block DIR/blocks/ gets the output (.out), the messages (.err) and a record (.json) with the arguments, the exit code
and the SHA-256 of the output and of the programs.  With --resume a block is kept only if its record says exit code 0 and all
hashes agree; the others are run again.  DIR/summary.txt is written at the end, in a fixed order.
Exit code: 0 only if all 40 blocks are verified, 1 if any is not, 2 if the arguments are refused.
"""
import sys, os, json, hashlib, subprocess, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ['certify_marriage.py', 'certify_logistic.py', 'logistic_cells.txt']
BANDS = [(0, .05), (.05, .1), (.1, .15), (.15, .2), (.2, .3), (.3, .4), (.4, .6), (.6, .8), (.8, 1.2), (1.2, 2)]
BLOCKS = [(pool, a0, a1, q0, q1) for pool, top in (('excl', .57), ('incl', .62)) for q0, q1 in BANDS for a0, a1 in ((.30, .44), (.44, top))]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main(argv):
    resume = argv[:1] == ['--resume']
    argv = argv[1:] if resume else argv
    if not 1 <= len(argv) <= 2 or argv[0].startswith('-') or (len(argv) == 2 and not argv[1].isdigit()):
        print(__doc__, file=sys.stderr)
        return 2
    out, nproc = os.path.abspath(argv[0]), int(argv[1]) if len(argv) == 2 else 3
    if os.path.exists(out) and (not os.path.isdir(out) or (os.listdir(out) and not resume)):
        print('refused: %s is not a new or empty directory (use --resume to continue a run)' % out, file=sys.stderr)
        return 2
    d = os.path.join(out, 'blocks')
    os.makedirs(d, exist_ok=True)
    code = {f: sha(open(os.path.join(HERE, f), 'rb').read()) for f in FILES}

    def name(b):
        return '%s_a%.2f-%.2f_q%.2f-%.2f' % b

    def kept(b):
        try:
            r = json.load(open(os.path.join(d, name(b) + '.json')))
            data = open(os.path.join(d, name(b) + '.out'), 'rb').read()
        except (OSError, ValueError):
            return None
        return r if r.get('exit') == 0 and r.get('code') == code and r.get('output_sha256') == sha(data) and good(b, data) else None

    def good(b, data):
        head = '%s a_max in [%g,%g], r/delta in [%g,%g]: VERIFIED |' % b
        return data.decode().startswith(head) and data.count(b'\n') == 1

    def one(b):
        r = kept(b) if resume else None
        if r is None:
            t = time.time()
            p = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'certify_marriage.py'), *map(str, b)],
                               capture_output=True, env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))
            open(os.path.join(d, name(b) + '.out'), 'wb').write(p.stdout)
            open(os.path.join(d, name(b) + '.err'), 'wb').write(p.stderr)
            r = dict(arguments=list(b), exit=p.returncode, output_sha256=sha(p.stdout), code=code, seconds=round(time.time() - t))
            tmp = os.path.join(d, name(b) + '.tmp')
            json.dump(r, open(tmp, 'w'), indent=1)
            os.replace(tmp, os.path.join(d, name(b) + '.json'))
        data = open(os.path.join(d, name(b) + '.out'), 'rb').read()
        ok = r['exit'] == 0 and good(b, data)
        print(name(b), 'exit', r['exit'], 'ok' if ok else 'FAILED', file=sys.stderr, flush=True)
        return ok, r['exit'], sha(data), (data.decode().strip() or 'no output')

    with ThreadPoolExecutor(nproc) as pool:
        res = list(pool.map(one, BLOCKS))
    n = sum(ok for ok, *_ in res)
    with open(os.path.join(out, 'summary.txt'), 'w') as f:
        for (ok, exit_code, h, line) in res:
            f.write('exit=%d sha256=%s %s\n' % (exit_code, h, line))
        last = '%d of %d blocks verified: %s' % (n, len(BLOCKS), 'ALL VERIFIED' if n == len(BLOCKS) else 'NOT ALL VERIFIED')
        f.write(last + '\n')
    print(last)
    return 0 if n == len(BLOCKS) == 40 else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
