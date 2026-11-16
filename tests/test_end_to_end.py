"""End-to-end test on the demo: three junctions with a known answer."""

import csv
import shutil
from pathlib import Path

import pytest

from rna_mhscan.cli import main

DEMO = Path(__file__).resolve().parents[1] / "demo"

pytestmark = pytest.mark.skipif(
    shutil.which("samtools") is None or shutil.which("bwa") is None,
    reason="samtools and bwa are required for the end-to-end test",
)


def test_demo(tmp_path):
    rc = main(["run", "-s", str(DEMO / "samplesheet.csv"), "-r", str(DEMO / "ref" / "demo_ref.fa"),
               "-o", str(tmp_path), "-t", "2"])
    assert rc == 0
    with open(tmp_path / "rna-mhscan_results.tsv") as fh:
        got = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    one = got["DEMO1_MMEJpos_GAGTG"]      # K562-like: one copy of GAGTG retained
    assert (one["mmej_call"], one["mh_seq"], one["tandem_dup_flag"]) == ("MMEJ+", "GAGTG", "no")
    two = got["DEMO2_tandem_AGG"]         # AGG-AGG: both copies retained
    assert (two["mmej_call"], two["mh_seq"], two["tandem_dup_flag"]) == ("MMEJ-", "AGG", "yes")
    three = got["DEMO3_blunt"]            # nothing shared
    assert (three["mmej_call"], three["mh_length"]) == ("MMEJ-", "0")

    with open(DEMO / "expected_output" / "rna-mhscan_results.tsv") as fh:
        expected = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert got == expected
