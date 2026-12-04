#!/usr/bin/env python3
"""Stand-in for hal2fasta in the stage 3 tutorial example.

Step 8d reads genome bases from the Progressive Cactus HAL file with
`hal2fasta HAL GENOME --sequence SEQ --start START --length LENGTH`. The 23-genome HAL is about 5 GB, so the
tutorial cannot ship it. Instead, `hal2fasta_calls.jsonl` records every query that step 8d made, with the
output of the real hal2fasta, when the example was run on the full HAL (LINGUA v1.3.0, 2026-12-04). This script
answers the same queries from that record and stops with an error on any query that was not recorded, so it cannot
make up a base.

Usage, from run_stage3.sh:  HAL=<hal2fasta_calls.jsonl> HAL2FASTA=<this script> bash run_stage3.sh ...
"""
import json
import sys


def main():
    if len(sys.argv) < 3:
        sys.exit("usage: hal2fasta_replay.py RECORD.jsonl GENOME --sequence SEQ --start START --length LENGTH")
    record, query = sys.argv[1], sys.argv[2:]
    with open(record) as fh:
        for line in fh:
            call = json.loads(line)
            if call["args"] == query:
                sys.stdout.write(call["out"])
                sys.exit(call["rc"])
    sys.exit(f"hal2fasta_replay.py: query not in {record}: {' '.join(query)} "
             "(this record covers only the seven tutorial loci; real runs need the HAL file and hal2fasta)")


if __name__ == "__main__":
    main()
