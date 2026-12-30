#!/usr/bin/env python3
"""MinTx CLI stand-in for build and scheduler tests."""
import gzip
import os
import json
import sys
from pathlib import Path

args = sys.argv[1:]
def value(flag):
    return args[args.index(flag) + 1]

digest = "a" * 64
if args == ['--version']:
    print('mintx 0.7.9')
elif args[0] == 'db':
    print(f"mintx: completeness {value('--lineage')} 2026-05-22 markers=2 sha256={digest}")
elif args[0] == 'assemble':
    work = Path.cwd().parents[1]
    if work.parent.name != "mintx":  # Node-local scratch under the scheduler wrapper.
        work, = Path(__file__).parent.glob("results/*/work/mintx/*_" + value("-i"))
    with (work / "events.jsonl").open("a") as handle:
        print(json.dumps({"args": args, "species": work.name}), file=handle)
    if os.getenv("FAKE_MINTX_FAIL_ASSEMBLY"):
        raise SystemExit(1)
    if '--sra-cache' in args:
        import hashlib
        run = value('-i')
        lite = '--sra-lite' in args
        if not lite and os.getenv('FAKE_MINTX_NO_FULL'):
            print(f'Error: could not obtain {run} in {value("--sra-cache")}\n'
                  f'Caused by:\n    no available public read source for {run}', file=sys.stderr)
            raise SystemExit(1)
        cache = Path(value('--sra-cache')) / run
        cache.mkdir(parents=True, exist_ok=True)
        file = cache / (run + ('.sralite' if lite else '.sra'))
        file.write_bytes(b'lite' if lite else b'full')
        (cache / (file.name + '.verified')).write_text('4 ' + hashlib.md5(file.read_bytes()).hexdigest() + '\n')
    warning = os.getenv("FAKE_MINTX_EM_LIMIT")
    print(f"mintx quant: 4000 of 5000 fragments assigned, {12000 if warning else 82} EM iterations", file=sys.stderr)
    if warning:
        print("warning: EM reached its iteration limit before convergence", file=sys.stderr)
    Path(value('--representatives')).write_text('>tx1\nATG' + 'GTT' * 110 + 'TAA\n')
    Path(value('--representative-quant')).write_text("Name\tTPM\tRepresentativeTPM\ntx1\t1000000\t600000\n")
    Path(value('--report')).write_text("input_records\t10000\ninput_bases\t1000000\n")
elif args[0] == 'completeness':
    if os.getenv('FAKE_MINTX_FAIL_BUSCO'):
        raise SystemExit(1)
    low = bool(os.getenv('FAKE_MINTX_LOW_BUSCO'))
    missing = 2 if low else int(bool(os.getenv('FAKE_MINTX_HALF_BUSCO')))
    with gzip.open(value('-i'), 'rt') as f:
        name = next(f).strip()[1:]
    Path(value('-o')).write_text('set\testimator\tsource_sha256\tlineage\ttranscripts\tS\tD\tF\tM\tn\n'
        f"full\tmintx-completeness-v4-estimate\t{digest}\t{value('--lineage')}\t1\t{2-missing}\t0\t0\t{missing}\t2\n")
    Path(value('--marker-out')).write_text('marker_id\tfull_status\tfull_hit_ids\tfull_score\n' +
                                           ("M1\tM\t\t\n" if low else f"M1\tS\t{name}\t150\n") +
                                           ("M2\tM\t\t\n" if missing else f"M2\tS\t{name}\t150\n"))
else:
    raise SystemExit(2)
