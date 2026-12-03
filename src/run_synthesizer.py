"""Command-line entry point for the standalone single-process FTQC mapper."""
import argparse
import contextlib
import json
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent


def main(argv=None):
    parser = argparse.ArgumentParser(description='Synthesize an FTQC circuit in one process.')
    parser.add_argument('--qasm', type=Path, default=BASE / 'examples/prepz_gate.qasmf')
    parser.add_argument('--qchip', type=Path, default=BASE / 'examples/qchip_5x6.json')
    parser.add_argument('--mapping', type=Path, help='Optional fixed initial qubit mapping JSON.')
    parser.add_argument('--output', default='results/result.json', help='Output JSON path, or - for stdout.')
    parser.add_argument('--cost', choices=('nnc', 'lap'), default='nnc')
    parser.add_argument('--iterations', type=int, default=1)
    parser.add_argument('--criterion', choices=('number_locations', 'circuit_depth', 'number_gates'),
                        default='number_locations')
    parser.add_argument('--moveback', action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument('--lap-depth', type=int, default=1)
    parser.add_argument('--timeout', type=float, default=10, help='Cooperative per-traversal timeout in seconds.')
    args = parser.parse_args(argv)
    if args.iterations < 1 or args.lap_depth < 0 or args.timeout <= 0:
        parser.error('--iterations and --timeout must be positive; --lap-depth must be nonnegative.')
    try:
        import ftsynthesizer as ftsynthesizer
        # Keep stdout valid JSON when --output=-, while showing synthesis diagnostics on stderr.
        with contextlib.redirect_stdout(sys.stderr):
            result = ftsynthesizer.manage_synthesize(
                args.qasm, args.qchip, qubit_table=args.mapping,
                synthesis_option={
                    'cost': args.cost, 'iteration': args.iterations,
                    'optimal_criterion': args.criterion, 'moveback': args.moveback,
                    'lap_depth': args.lap_depth, 'decay_factor': .01,
                    'prob_best_swap': .99, 'traversal_timeout': args.timeout,
                },
            )
        payload = json.dumps(result, indent=2, ensure_ascii=False) + '\n'
        if args.output == '-':
            sys.stdout.write(payload)
        else:
            output = Path(args.output)
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text(payload, encoding='utf-8')
            print('Saved: {}'.format(output.resolve()), file=sys.stderr)
        return 0
    except (OSError, ValueError, RuntimeError) as exc:
        print('SABRE failed: {}'.format(exc), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
