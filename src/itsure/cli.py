"""The itsure command."""

import argparse
import os
import sys
import tempfile

from . import Problem, __version__


def tell(text):
    print(text, file=sys.stderr, flush=True)


def error_rate(text):
    try:
        rate = float(text[:-1]) / 100 if text.endswith("%") else float(text)
    except ValueError:
        rate = -1
    if not 0 < rate <= 0.5:
        raise argparse.ArgumentTypeError(f"{text} is not an error rate. Use for example 0.10 or 10% (at most 0.5)")
    return rate


def whole(least):
    def check(text):
        if not text.isdigit() or int(text) < least:
            raise argparse.ArgumentTypeError(f"{text} is not a whole number of {least} or more")
        return int(text)
    return check


def run_identify(args):
    from .identify import identify, record_path, summary
    record = identify(args.sequences, args.reference, args.output, rank=args.rank,
                      error_rate=args.error_rate, most=args.candidates, threads=args.threads,
                      force=args.force, say=tell)
    print(summary(record))
    print(f"\nTable: {args.output}\nRun record: {record_path(args.output)}")


def run_build(args):
    from .reference import build
    build(args.unite, args.output, name=args.name, as_paper=args.as_paper, seed=args.seed,
          threads=args.threads, force=args.force, say=tell)
    print(f"Reference: {args.output}")


def run_demo(args):
    from .demo import run
    from .identify import summary
    with tempfile.TemporaryDirectory(prefix="itsure_demo_") as tmp:
        record, examples = run(args.keep or tmp, threads=args.threads, say=tell)
        print("\n" + summary(record) + "\n\nOne of each:")
        for r in examples:
            print(f"  {r['sequence']:32} {r['outcome']:11} "
                  + (f"{r['rank']} {r['name']}" if r["name"] else f"best match only {r['best_identity'] or 0}%"))
    if args.keep:
        print(f"\nThe files are in {args.keep}")
    print("\nITSure works.")


def parser():
    from .search import default_threads
    p = argparse.ArgumentParser(
        prog="itsure", description="Identify fungal ITS2 sequences at an error rate you choose.")
    p.add_argument("--version", action="version", version=f"ITSure {__version__}")
    commands = p.add_subparsers(title="commands", metavar="", required=True)

    def command(name, action, text):
        c = commands.add_parser(name, help=text, description=text[0].upper() + text[1:] + ".")
        c.set_defaults(run=action)
        c.add_argument("--threads", type=whole(1), default=default_threads(), metavar="N",
                       help="threads for vsearch (default: all, %(default)s here)")
        return c

    c = command("identify", run_identify, "name your ITS2 sequences, or say why they cannot be named")
    c.add_argument("sequences", help="FASTA of fungal ITS2 sequences, cut with ITSxRust or ITSx (may be gzipped)")
    c.add_argument("-r", "--reference", required=True, metavar="FOLDER", help="reference made with itsure build")
    c.add_argument("-o", "--output", required=True, metavar="TABLE", help="results table to write (.tsv)")
    c.add_argument("--rank", choices=("genus", "species", "family"), default="genus",
                   help="rank to identify to (default: genus)")
    c.add_argument("--error-rate", type=error_rate, default=0.10, metavar="RATE",
                   help="how often a decision may be wrong, such as 0.10 or 10%% (default: 0.10)")
    c.add_argument("--candidates", type=whole(0), default=10, metavar="N",
                   help="how many candidates to list per sequence, 0 for all (default: 10)")
    c.add_argument("--force", action="store_true", help="run even if the sequences do not look cut to ITS2")

    c = command("build", run_build, "make a reference from a UNITE FASTA file")
    c.add_argument("unite", help="UNITE FASTA for Fungi, already cut to ITS2 with ITSx (may be gzipped)")
    c.add_argument("-o", "--output", required=True, metavar="FOLDER", help="reference folder to make")
    c.add_argument("--name", help="what to call it in results, such as 'UNITE 10.0' (default: the folder name)")
    c.add_argument("--as-paper", action="store_true",
                   help="calibrate as in the paper, with one random species per genus. Faster, and needed to "
                        "repeat its results")
    c.add_argument("--seed", type=whole(0), metavar="N",
                   help="with --as-paper: make other random choices than those of the paper")
    c.add_argument("--force", action="store_true", help="replace an existing reference")

    c = command("demo", run_demo, "try ITSure on a small made-up example")
    c.add_argument("--keep", metavar="FOLDER", help="keep the example's files here")
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        args.run(args)
    except Problem as e:
        tell(f"itsure: {e}")
        return 1
    except KeyboardInterrupt:
        return 130
    except BrokenPipeError:
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        return 1
    return 0
