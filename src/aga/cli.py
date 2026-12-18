"""Command line entry point: ``uv run aga <stage>``."""

from __future__ import annotations

import argparse


def main() -> None:
    parser = argparse.ArgumentParser(prog="aga", description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)

    p = sub.add_parser("acquire", help="fetch declared sources into S3 and the manifest")
    p.add_argument("source_ids", nargs="*", help="limit to these source ids, in this order")
    p.add_argument("--jobs", type=int, default=4, help="files fetched at once")

    p = sub.add_parser("normalize", help="build normalized GRCh38 Parquet tables")
    p.add_argument("tables", nargs="*", help="limit to these tables")
    p.add_argument("--force", action="store_true", help="rebuild even if cached")

    p = sub.add_parser("loci", help="collapse association signals into loci")
    p.add_argument("--window-kb", type=int, default=None)

    for stage in ("normalize", "loci"):
        sub.choices[stage].add_argument(
            "--no-mirror", action="store_true", help="do not copy the outputs to S3"
        )
    sub.add_parser(
        "evidence",
        help="gene-level evidence tables and the candidate list",
    )
    p = sub.add_parser("report", help="build the offline dashboard reports/dashboard.html")
    p.add_argument("--no-chembl", action="store_true", help="leave out the share-alike layer")
    sub.add_parser("check", help="parsing consistency and allele check, Yap vs Pan-UKB")
    sub.add_parser("push", help="copy derived tables to S3 (done automatically after stages)")
    sub.add_parser("pull", help="restore derived tables from S3 into the local cache")

    args = parser.parse_args()
    if args.stage == "acquire":
        from aga.acquire import acquire

        acquire(args.source_ids or None, jobs=args.jobs)
    elif args.stage == "normalize":
        from aga.normalize import run

        run(args.tables or None, force=args.force)
    elif args.stage == "loci":
        from aga.loci import run

        run(window_kb=args.window_kb)
    elif args.stage == "evidence":
        from aga import evidence

        evidence.run()
    elif args.stage == "report":
        from aga import report

        report.run(include_chembl=not args.no_chembl)
    elif args.stage == "check":
        from aga.consistency import run

        run()
    elif args.stage == "pull":
        from aga.mirror import pull

        pull()
    if args.stage == "push" or (args.stage in ("normalize", "loci") and not args.no_mirror):
        from aga.mirror import push

        push()
